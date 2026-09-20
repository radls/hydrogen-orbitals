// Local JSON HTTP API for the hydrogenic / H₂ C++ core
// (CR-003 / CR-009 / CR-010 / CR-011 / CR-004).
// Binds 127.0.0.1 only. No auth. Single-threaded (sampling uses process-global state).
// Multi-electron Z=2…8 uses Slater-type Z_eff — not exact multi-e.

#include "wavefunction.hpp"

#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <signal.h>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

extern "C" {
float hydro_last_absmax(void);
int hydro_cloud(int n, int l, int m, int real_mode, int square, int Z, int npoints,
                unsigned int seed, float* out_xyz, float* out_aux);
int hydro_shell(int n, int l, int m, int real_mode, int square, int Z, int grid,
                float iso_frac, int max_points, float* out_xyz, float* out_aux);
void hydro_slice(int n, int l, int m, int real_mode, int square, int Z, int plane,
                 int width, int height, float* out);
int h2_cloud(double R, int bonding, int square, int npoints, unsigned int seed,
             float* out_xyz, float* out_aux);
int h2_shell(double R, int bonding, int square, int grid, float iso_frac,
             int max_points, float* out_xyz, float* out_aux);
void h2_slice(double R, int bonding, int square, int plane, int width, int height,
              double extent, float* out);
}

namespace {

constexpr const char* kApiVersion = "0.4.0-api";
constexpr const char* kApiName = "hydrogen-orbitals";
constexpr int kDefaultPort = 8787;
constexpr int kCloudCap = 2000;
constexpr int kDefaultNpoints = 500;
constexpr int kMaxRequestBytes = 65536;
constexpr int kNMax = 8;  // matches hydro::valid_nlm
constexpr int kUiNMax = 3;  // visualizer nlm selects
constexpr int kSliceDimCap = 128;
constexpr int kShellGridMax = 96;
constexpr int kShellGridDefault = 32;
constexpr int kUiNpointsDefault = 22000;
constexpr int kUiNpointsMin = 1000;
constexpr int kUiNpointsMax = 120000;

struct NamedOrbital {
  int n;
  int l;
  int m;
  const char* id;
  const char* name;
};

// Matches app.js ORBITALS (UI grid). Names are UTF-8 as in the UI.
constexpr NamedOrbital kOrbitals[] = {
    {1, 0, 0, "1s", "1s"},
    {2, 0, 0, "2s", "2s"},
    {2, 1, 0, "2pz", "2p_z"},
    {2, 1, 1, "2px", "2p_x"},
    {2, 1, -1, "2py", "2p_y"},
    {3, 0, 0, "3s", "3s"},
    {3, 1, 0, "3pz", "3p_z"},
    {3, 1, 1, "3px", "3p_x"},
    {3, 1, -1, "3py", "3p_y"},
    {3, 2, 0, "3dz2", "3d_z²"},
    {3, 2, 1, "3dxz", "3d_xz"},
    {3, 2, -1, "3dyz", "3d_yz"},
    {3, 2, 2, "3dx2y2", "3d_x²−y²"},
    {3, 2, -2, "3dxy", "3d_xy"},
};

struct HttpError {
  int status;
  std::string message;
};

using Query = std::map<std::string, std::string>;

static int hex_val(char c) {
  if (c >= '0' && c <= '9') return c - '0';
  if (c >= 'a' && c <= 'f') return c - 'a' + 10;
  if (c >= 'A' && c <= 'F') return c - 'A' + 10;
  return -1;
}

static std::string url_decode(std::string_view in) {
  std::string out;
  out.reserve(in.size());
  for (size_t i = 0; i < in.size(); ++i) {
    if (in[i] == '%' && i + 2 < in.size()) {
      const int hi = hex_val(in[i + 1]);
      const int lo = hex_val(in[i + 2]);
      if (hi >= 0 && lo >= 0) {
        out.push_back(static_cast<char>((hi << 4) | lo));
        i += 2;
        continue;
      }
    }
    out.push_back(in[i] == '+' ? ' ' : in[i]);
  }
  return out;
}

static Query parse_query(std::string_view qs) {
  Query q;
  size_t i = 0;
  while (i < qs.size()) {
    size_t amp = qs.find('&', i);
    if (amp == std::string_view::npos) amp = qs.size();
    const std::string_view pair = qs.substr(i, amp - i);
    const size_t eq = pair.find('=');
    std::string key, val;
    if (eq == std::string_view::npos) {
      key = url_decode(pair);
    } else {
      key = url_decode(pair.substr(0, eq));
      val = url_decode(pair.substr(eq + 1));
    }
    if (!key.empty()) q[key] = val;
    i = amp + 1;
  }
  return q;
}

static std::string json_escape(std::string_view s) {
  std::string o;
  o.reserve(s.size() + 8);
  for (unsigned char c : s) {
    switch (c) {
      case '"':
        o += "\\\"";
        break;
      case '\\':
        o += "\\\\";
        break;
      case '\n':
        o += "\\n";
        break;
      case '\r':
        o += "\\r";
        break;
      case '\t':
        o += "\\t";
        break;
      default:
        if (c < 0x20) {
          char buf[8];
          std::snprintf(buf, sizeof(buf), "\\u%04x", c);
          o += buf;
        } else {
          o.push_back(static_cast<char>(c));
        }
    }
  }
  return o;
}

static void append_num(std::string& s, double v) {
  if (!std::isfinite(v)) {
    s += "null";
    return;
  }
  if (v == 0.0) {
    s += "0";
    return;
  }
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.12g", v);
  s += buf;
}

static std::string json_error(const std::string& msg) {
  return std::string("{\"error\":\"") + json_escape(msg) + "\"}";
}

static const std::string& require(const Query& q, const char* key) {
  const auto it = q.find(key);
  if (it == q.end() || it->second.empty()) {
    throw HttpError{400, std::string("missing parameter ") + key};
  }
  return it->second;
}

static long long parse_ll(const std::string& s, const char* key) {
  if (s.empty()) throw HttpError{400, std::string("invalid ") + key};
  char* end = nullptr;
  errno = 0;
  const long long v = std::strtoll(s.c_str(), &end, 10);
  if (errno != 0 || end == s.c_str() || *end != '\0') {
    throw HttpError{400, std::string("invalid ") + key + " (expected integer)"};
  }
  return v;
}

static int parse_int(const Query& q, const char* key) {
  const long long v = parse_ll(require(q, key), key);
  if (v < static_cast<long long>(INT32_MIN) || v > static_cast<long long>(INT32_MAX)) {
    throw HttpError{400, std::string("invalid ") + key};
  }
  return static_cast<int>(v);
}

static int parse_int_opt(const Query& q, const char* key, int def) {
  const auto it = q.find(key);
  if (it == q.end() || it->second.empty()) return def;
  const long long v = parse_ll(it->second, key);
  if (v < static_cast<long long>(INT32_MIN) || v > static_cast<long long>(INT32_MAX)) {
    throw HttpError{400, std::string("invalid ") + key};
  }
  return static_cast<int>(v);
}

static int parse_boolish(const std::string& s, const char* key, int def_if_empty) {
  if (s.empty()) return def_if_empty;
  if (s == "1" || s == "true" || s == "TRUE" || s == "yes" || s == "on") return 1;
  if (s == "0" || s == "false" || s == "FALSE" || s == "no" || s == "off") return 0;
  throw HttpError{400, std::string("invalid ") + key + " (expected 0 or 1)"};
}

static int parse_flag_opt(const Query& q, const char* key, int def) {
  const auto it = q.find(key);
  if (it == q.end()) return def;
  return parse_boolish(it->second, key, def);
}

static const std::string* qget(const Query& q, const char* key) {
  const auto it = q.find(key);
  if (it == q.end() || it->second.empty()) return nullptr;
  return &it->second;
}

static bool qhas(const Query& q, const char* key) { return q.find(key) != q.end(); }

static double parse_double(const std::string& s, const char* key) {
  if (s.empty()) throw HttpError{400, std::string("invalid ") + key};
  char* end = nullptr;
  errno = 0;
  const double v = std::strtod(s.c_str(), &end);
  if (errno != 0 || end == s.c_str() || *end != '\0' || !std::isfinite(v)) {
    throw HttpError{400, std::string("invalid ") + key + " (expected finite number)"};
  }
  return v;
}

static double parse_double_req(const Query& q, const char* key) {
  return parse_double(require(q, key), key);
}

static double parse_double_opt(const Query& q, const char* key, double def) {
  const auto it = q.find(key);
  if (it == q.end() || it->second.empty()) return def;
  return parse_double(it->second, key);
}

static double clampd(double v, double lo, double hi) {
  return std::min(hi, std::max(lo, v));
}

static int clampi(int v, int lo, int hi) {
  return std::min(hi, std::max(lo, v));
}

static double R_from_h2t(double t) {
  t = clampd(t, 0.0, 1.0);
  const double s = t * t * (3.0 - 2.0 * t);
  return hydro::kH2Rfar + (hydro::kH2Req - hydro::kH2Rfar) * s;
}

static double h2t_from_R(double R) {
  const double denom = hydro::kH2Req - hydro::kH2Rfar;
  double s = (R - hydro::kH2Rfar) / denom;
  s = clampd(s, 0.0, 1.0);
  if (s <= 0.0) return 0.0;
  if (s >= 1.0) return 1.0;
  double lo = 0.0, hi = 1.0;
  for (int i = 0; i < 48; ++i) {
    const double mid = 0.5 * (lo + hi);
    const double sm = mid * mid * (3.0 - 2.0 * mid);
    if (sm < s) lo = mid;
    else hi = mid;
  }
  return 0.5 * (lo + hi);
}

static Query parse_json_object(std::string_view s) {
  Query q;
  size_t i = 0;
  auto skip = [&]() {
    while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) ++i;
  };
  auto parse_string = [&]() -> std::string {
    if (i >= s.size() || s[i] != '"') throw HttpError{400, "expected JSON string"};
    ++i;
    std::string out;
    while (i < s.size()) {
      const char c = s[i++];
      if (c == '"') return out;
      if (c == '\\') {
        if (i >= s.size()) throw HttpError{400, "bad JSON escape"};
        const char e = s[i++];
        switch (e) {
          case '"':
          case '\\':
          case '/':
            out.push_back(e);
            break;
          case 'n':
            out.push_back('\n');
            break;
          case 'r':
            out.push_back('\r');
            break;
          case 't':
            out.push_back('\t');
            break;
          case 'u':
            if (i + 4 > s.size()) throw HttpError{400, "bad JSON unicode escape"};
            i += 4;
            out.push_back('?');
            break;
          default:
            throw HttpError{400, "bad JSON escape"};
        }
      } else {
        out.push_back(c);
      }
    }
    throw HttpError{400, "unterminated JSON string"};
  };

  skip();
  if (i >= s.size() || s[i] != '{') throw HttpError{400, "expected JSON object"};
  ++i;
  skip();
  if (i < s.size() && s[i] == '}') return q;

  for (;;) {
    skip();
    const std::string key = parse_string();
    skip();
    if (i >= s.size() || s[i] != ':') throw HttpError{400, "expected ':' in JSON"};
    ++i;
    skip();
    if (i >= s.size()) throw HttpError{400, "truncated JSON"};
    bool store = true;
    std::string val;
    const char c = s[i];
    if (c == '"') {
      val = parse_string();
    } else if (c == 't' || c == 'f') {
      if (s.size() - i >= 4 && s.substr(i, 4) == "true") {
        val = "1";
        i += 4;
      } else if (s.size() - i >= 5 && s.substr(i, 5) == "false") {
        val = "0";
        i += 5;
      } else {
        throw HttpError{400, "invalid JSON literal"};
      }
    } else if (c == 'n') {
      if (s.size() - i >= 4 && s.substr(i, 4) == "null") {
        store = false;
        i += 4;
      } else {
        throw HttpError{400, "invalid JSON literal"};
      }
    } else if (c == '-' || c == '+' || (c >= '0' && c <= '9')) {
      const size_t start = i;
      if (s[i] == '+' || s[i] == '-') ++i;
      while (i < s.size() && ((s[i] >= '0' && s[i] <= '9') || s[i] == '.' || s[i] == 'e' ||
                              s[i] == 'E' || s[i] == '+' || s[i] == '-')) {
        ++i;
      }
      const std::string num(s.substr(start, i - start));
      char* end = nullptr;
      errno = 0;
      const double dv = std::strtod(num.c_str(), &end);
      if (errno != 0 || end != num.c_str() + num.size() || !std::isfinite(dv)) {
        throw HttpError{400, "invalid JSON number"};
      }
      const double r = std::round(dv);
      if (std::fabs(dv - r) < 1e-12 && std::fabs(r) < 1e15) {
        val = std::to_string(static_cast<long long>(r));
      } else {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.12g", dv);
        val = buf;
      }
    } else if (c == '{' || c == '[') {
      throw HttpError{400, "nested JSON not supported"};
    } else {
      throw HttpError{400, "invalid JSON value"};
    }
    if (store && !key.empty()) q[key] = val;
    skip();
    if (i >= s.size()) throw HttpError{400, "truncated JSON"};
    if (s[i] == ',') {
      ++i;
      continue;
    }
    if (s[i] == '}') break;
    throw HttpError{400, "expected ',' or '}' in JSON"};
  }
  return q;
}

static Query parse_json_or_form(std::string_view body) {
  size_t i = 0;
  while (i < body.size() && (body[i] == ' ' || body[i] == '\t' || body[i] == '\n' || body[i] == '\r')) {
    ++i;
  }
  if (i >= body.size()) return {};
  if (body[i] == '{') return parse_json_object(body.substr(i));
  return parse_query(body);
}

static void merge_query(Query& dst, const Query& src) {
  for (const auto& kv : src) dst[kv.first] = kv.second;
}

static unsigned int parse_seed_opt(const Query& q) {
  const auto it = q.find("seed");
  if (it == q.end() || it->second.empty()) return 0;
  const long long v = parse_ll(it->second, "seed");
  if (v < 0 || v > static_cast<long long>(UINT32_MAX)) {
    throw HttpError{400, "invalid seed"};
  }
  return static_cast<unsigned int>(v);
}

static int parse_npoints(const Query& q, long long* requested_out) {
  const auto it = q.find("npoints");
  long long requested = kDefaultNpoints;
  if (it != q.end() && !it->second.empty()) {
    requested = parse_ll(it->second, "npoints");
  }
  if (requested < 1) throw HttpError{400, "npoints must be a positive integer"};
  if (requested_out) *requested_out = requested;
  if (requested > kCloudCap) return kCloudCap;
  return static_cast<int>(requested);
}

static void require_n(int n) {
  if (n < 1 || n > kNMax) {
    throw HttpError{400, "invalid n (expected integer 1..8)"};
  }
}

static void require_nlm(int n, int l, int m) {
  if (!hydro::valid_nlm(n, l, m)) {
    throw HttpError{400, "invalid n,l,m"};
  }
}

static void require_nl(int n, int l) {
  require_n(n);
  if (l < 0 || l >= n) {
    throw HttpError{400, "invalid l (expected 0 <= l < n)"};
  }
}

static int parse_Z(const Query& q) {
  const std::string* el = qget(q, "element");
  const bool have_z = qhas(q, "Z") && qget(q, "Z");
  int Z_from_el = 0;
  int Z_from_z = 0;
  if (el) {
    const hydro::Element* e = hydro::element_by_symbol_or_name(el->c_str());
    if (!e) throw HttpError{400, "unknown element (expected H..O or Z=1..8)"};
    Z_from_el = e->Z;
  }
  if (have_z) {
    Z_from_z = parse_int(q, "Z");
    if (!hydro::valid_Z(Z_from_z)) {
      throw HttpError{400, "invalid Z (expected integer 1..8)"};
    }
  }
  if (Z_from_el && Z_from_z && Z_from_el != Z_from_z) {
    throw HttpError{400, "Z and element disagree"};
  }
  if (Z_from_el) return Z_from_el;
  if (Z_from_z) return Z_from_z;
  return 1;
}

static void require_Z_nl(int Z, int n, int l) {
  if (!hydro::valid_Z(Z)) throw HttpError{400, "invalid Z (expected integer 1..8)"};
  require_nl(n, l);
}

static void append_atom_meta(std::string& s, int Z, int n, int l) {
  const hydro::Element* e = hydro::element_by_Z(Z);
  const double zeff = hydro::zeff_for(Z, n, l);
  s += "\"Z\":";
  s += std::to_string(Z);
  s += ",\"element\":\"";
  s += json_escape(e ? e->symbol : "?");
  s += "\",\"Z_eff\":";
  append_num(s, zeff);
  s += ",\"note\":\"";
  s += json_escape(hydro::kZeffNote);
  s += "\"";
}

static double require_R(const Query& q, bool allow_zero) {
  const double R = parse_double_req(q, "R");
  if (allow_zero) {
    if (R < 0.0 || R > 40.0) throw HttpError{400, "invalid R (expected 0 <= R <= 40)"};
  } else {
    if (!(R > 0.0) || R > 40.0) throw HttpError{400, "invalid R (expected 0 < R <= 40)"};
  }
  return R;
}

static std::string handle_health() {
  std::string s = "{\"ok\":true,\"version\":\"";
  s += kApiVersion;
  s += "\",\"name\":\"";
  s += kApiName;
  s += "\"}";
  return s;
}

static std::string handle_modes() {
  return "{\"modes\":[\"atom\",\"h2\"],"
         "\"descriptions\":{"
         "\"atom\":\"Hydrogenic atomic orbitals as |ψ_nlm|² (or |ψ|) with Slater-type Z_eff for Z=1…8 (H–O), n≤3. hydrogenic Z_eff approx — not exact multi-e.\","
         "\"h2\":\"H₂ LCAO-MO illustration (H only, Z=1): σ_g bonding / σ_u* antibonding from 1s AOs. Not full CI. Element picker forced H.\""
         "}}";
}

static std::string handle_elements() {
  std::string s = "{\"elements\":[";
  bool first = true;
  for (const hydro::Element& e : hydro::kElements) {
    if (!first) s += ',';
    first = false;
    s += "{\"Z\":";
    s += std::to_string(e.Z);
    s += ",\"symbol\":\"";
    s += json_escape(e.symbol);
    s += "\",\"name\":\"";
    s += json_escape(e.name);
    s += "\"}";
  }
  s += "],\"note\":\"";
  s += json_escape(hydro::kZeffNoteLong);
  s += "\"}";
  return s;
}

static std::string handle_zeff(const Query& q) {
  const int Z = parse_Z(q);
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  require_Z_nl(Z, n, l);
  if (n > hydro::kNMax) {
    throw HttpError{400, "invalid n (Z_eff table covers n=1..3)"};
  }
  const double zeff = hydro::zeff_for(Z, n, l);
  const hydro::Element* e = hydro::element_by_Z(Z);
  std::string s = "{\"Z\":";
  s += std::to_string(Z);
  s += ",\"n\":";
  s += std::to_string(n);
  s += ",\"l\":";
  s += std::to_string(l);
  s += ",\"Z_eff\":";
  append_num(s, zeff);
  s += ",\"element\":\"";
  s += json_escape(e ? e->symbol : "?");
  s += "\",\"note\":\"";
  s += json_escape(hydro::kZeffNoteLong);
  s += "\"}";
  return s;
}

static std::string handle_orbitals() {
  std::string s = "{\"orbitals\":[";
  bool first = true;
  for (const NamedOrbital& o : kOrbitals) {
    if (!first) s += ',';
    first = false;
    s += "{\"n\":";
    s += std::to_string(o.n);
    s += ",\"l\":";
    s += std::to_string(o.l);
    s += ",\"m\":";
    s += std::to_string(o.m);
    s += ",\"id\":\"";
    s += json_escape(o.id);
    s += "\",\"name\":\"";
    s += json_escape(o.name);
    s += "\"}";
  }
  s += "]}";
  return s;
}

static std::string handle_energy(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int_opt(q, "l", 0);
  const int Z = parse_Z(q);
  require_Z_nl(Z, n, l);
  const double zeff = hydro::zeff_for(Z, n, l);
  std::string s = "{\"n\":";
  s += std::to_string(n);
  s += ",\"l\":";
  s += std::to_string(l);
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += ",\"hartree\":";
  append_num(s, hydro::energy_hartree(n, zeff));
  s += ",\"eV\":";
  append_num(s, hydro::energy_eV(n, zeff));
  s += "}";
  return s;
}

static std::string handle_rmax(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int Z = parse_Z(q);
  require_Z_nl(Z, n, l);
  const double zeff = hydro::zeff_for(Z, n, l);
  std::string s = "{\"n\":";
  s += std::to_string(n);
  s += ",\"l\":";
  s += std::to_string(l);
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += ",\"rmax_a0\":";
  append_num(s, hydro::rmax_for(n, l, zeff));
  s += "}";
  return s;
}

static std::string handle_expect_r(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int Z = parse_Z(q);
  require_Z_nl(Z, n, l);
  const double zeff = hydro::zeff_for(Z, n, l);
  std::string s = "{\"n\":";
  s += std::to_string(n);
  s += ",\"l\":";
  s += std::to_string(l);
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += ",\"expect_r_a0\":";
  append_num(s, hydro::expect_r(n, l, zeff));
  s += "}";
  return s;
}

static std::string handle_psi(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int m = parse_int(q, "m");
  const int Z = parse_Z(q);
  const int real_mode = parse_flag_opt(q, "real", 1);
  const double x = parse_double_req(q, "x");
  const double y = parse_double_req(q, "y");
  const double z = parse_double_req(q, "z");
  require_nlm(n, l, m);
  if (!hydro::valid_Z(Z)) throw HttpError{400, "invalid Z (expected integer 1..8)"};
  const double zeff = hydro::zeff_for(Z, n, l);
  const hydro::Psi p = hydro::psi_at(n, l, m, real_mode, x, y, z, zeff);
  std::string s = "{\"re\":";
  append_num(s, p.re);
  s += ",\"im\":";
  append_num(s, real_mode ? 0.0 : p.im);
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += "}";
  return s;
}

static std::string handle_density(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int m = parse_int(q, "m");
  const int Z = parse_Z(q);
  const int real_mode = parse_flag_opt(q, "real", 1);
  const int square = parse_flag_opt(q, "square", 1);
  const double x = parse_double_req(q, "x");
  const double y = parse_double_req(q, "y");
  const double z = parse_double_req(q, "z");
  require_nlm(n, l, m);
  if (!hydro::valid_Z(Z)) throw HttpError{400, "invalid Z (expected integer 1..8)"};
  const double zeff = hydro::zeff_for(Z, n, l);
  const double mag2 = hydro::psi2_at(n, l, m, real_mode, x, y, z, zeff);
  const double value = square ? mag2 : std::sqrt(mag2);
  std::string s = "{\"value\":";
  append_num(s, value);
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += "}";
  return s;
}

static std::string points_json(int count, long long requested, const float* xyz,
                              const float* aux) {
  std::string s;
  s.reserve(static_cast<size_t>(count) * 48 + 64);
  s += "{\"count\":";
  s += std::to_string(count);
  s += ",\"npoints_requested\":";
  s += std::to_string(requested);
  s += ",\"points\":[";
  for (int i = 0; i < count; ++i) {
    if (i) s += ',';
    s += '[';
    append_num(s, xyz[3 * i + 0]);
    s += ',';
    append_num(s, xyz[3 * i + 1]);
    s += ',';
    append_num(s, xyz[3 * i + 2]);
    s += ',';
    append_num(s, aux[i]);
    s += ']';
  }
  s += "]";
  return s;
}

static std::string handle_cloud(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int m = parse_int(q, "m");
  const int Z = parse_Z(q);
  const int real_mode = parse_flag_opt(q, "real", 1);
  const int square = parse_flag_opt(q, "square", 1);
  long long requested = kDefaultNpoints;
  const int npoints = parse_npoints(q, &requested);
  const unsigned int seed = parse_seed_opt(q);
  require_nlm(n, l, m);
  if (!hydro::valid_Z(Z)) throw HttpError{400, "invalid Z (expected integer 1..8)"};
  std::vector<float> xyz(static_cast<size_t>(npoints) * 3);
  std::vector<float> aux(static_cast<size_t>(npoints));
  const int count =
      hydro_cloud(n, l, m, real_mode, square, Z, npoints, seed, xyz.data(), aux.data());
  std::string s = points_json(count, requested, xyz.data(), aux.data());
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += "}";
  return s;
}

static std::string handle_h2_constants() {
  std::string s = "{\"R_eq\":";
  append_num(s, hydro::kH2Req);
  s += ",\"R_far\":";
  append_num(s, hydro::kH2Rfar);
  s += "}";
  return s;
}

static std::string handle_h2_overlap(const Query& q) {
  const double R = require_R(q, true);
  std::string s = "{\"R\":";
  append_num(s, R);
  s += ",\"S\":";
  append_num(s, hydro::h2_overlap_1s(R));
  s += "}";
  return s;
}

static std::string handle_h2_psi2(const Query& q) {
  const double R = require_R(q, false);
  const int bonding = parse_flag_opt(q, "bonding", 1);
  const double x = parse_double_req(q, "x");
  const double y = parse_double_req(q, "y");
  const double z = parse_double_req(q, "z");
  std::string s = "{\"psi2\":";
  append_num(s, hydro::h2_psi2_at(R, bonding, x, y, z));
  s += "}";
  return s;
}

static std::string handle_h2_cloud(const Query& q) {
  const double R = require_R(q, false);
  const int bonding = parse_flag_opt(q, "bonding", 1);
  const int square = parse_flag_opt(q, "square", 1);
  long long requested = kDefaultNpoints;
  const int npoints = parse_npoints(q, &requested);
  const unsigned int seed = parse_seed_opt(q);
  std::vector<float> xyz(static_cast<size_t>(npoints) * 3);
  std::vector<float> aux(static_cast<size_t>(npoints));
  const int count =
      h2_cloud(R, bonding, square, npoints, seed, xyz.data(), aux.data());
  std::string s = points_json(count, requested, xyz.data(), aux.data());
  s += ",\"nuclei\":[[0,0,";
  append_num(s, -0.5 * R);
  s += "],[0,0,";
  append_num(s, 0.5 * R);
  s += "]]}";
  return s;
}

static int parse_plane(const Query& q) {
  const auto it = q.find("plane");
  if (it == q.end() || it->second.empty()) return 1;  // xz, UI default
  const std::string& p = it->second;
  if (p == "xy" || p == "XY") return 0;
  if (p == "xz" || p == "XZ") return 1;
  if (p == "yz" || p == "YZ") return 2;
  const int v = static_cast<int>(parse_ll(p, "plane"));
  if (v < 0 || v > 2) throw HttpError{400, "invalid plane (expected 0=xy, 1=xz, 2=yz)"};
  return v;
}

static int parse_dim(const Query& q, const char* key, int def) {
  const int v = parse_int_opt(q, key, def);
  if (v < 1) throw HttpError{400, std::string(key) + " must be a positive integer"};
  return std::min(v, kSliceDimCap);
}

static int parse_grid(const Query& q) {
  const int g = parse_int_opt(q, "grid", kShellGridDefault);
  if (g < 1) throw HttpError{400, "grid must be a positive integer"};
  return clampi(g, 16, kShellGridMax);
}

static float parse_iso_frac(const Query& q) {
  double v = parse_double_opt(q, "iso", 0.08);
  if (v > 1.0 && v <= 100.0) v *= 0.01;
  if (!(v > 0.0) || v > 1.0) {
    throw HttpError{400, "invalid iso (expected 0 < iso <= 1, or percent 1..100)"};
  }
  return static_cast<float>(v);
}

static int parse_max_points(const Query& q, long long* requested_out) {
  const auto it_mp = q.find("max_points");
  const auto it_np = q.find("npoints");
  long long requested = kDefaultNpoints;
  if (it_mp != q.end() && !it_mp->second.empty()) {
    requested = parse_ll(it_mp->second, "max_points");
  } else if (it_np != q.end() && !it_np->second.empty()) {
    requested = parse_ll(it_np->second, "npoints");
  }
  if (requested < 1) throw HttpError{400, "max_points must be a positive integer"};
  if (requested_out) *requested_out = requested;
  if (requested > kCloudCap) return kCloudCap;
  return static_cast<int>(requested);
}

static std::string slice_json(int width, int height, float absmax, const float* values) {
  const int n = width * height;
  std::string s;
  s.reserve(static_cast<size_t>(n) * 16 + 64);
  s += "{\"width\":";
  s += std::to_string(width);
  s += ",\"height\":";
  s += std::to_string(height);
  s += ",\"absmax\":";
  append_num(s, absmax);
  s += ",\"values\":[";
  for (int i = 0; i < n; ++i) {
    if (i) s += ',';
    append_num(s, values[i]);
  }
  s += "]}";
  return s;
}

static std::string handle_slice(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int m = parse_int(q, "m");
  const int Z = parse_Z(q);
  const int real_mode = parse_flag_opt(q, "real", 1);
  const int square = parse_flag_opt(q, "square", 1);
  const int plane = parse_plane(q);
  const int width = parse_dim(q, "width", 64);
  const int height = parse_dim(q, "height", 64);
  require_nlm(n, l, m);
  if (!hydro::valid_Z(Z)) throw HttpError{400, "invalid Z (expected integer 1..8)"};
  std::vector<float> values(static_cast<size_t>(width) * static_cast<size_t>(height));
  hydro_slice(n, l, m, real_mode, square, Z, plane, width, height, values.data());
  std::string s = slice_json(width, height, hydro_last_absmax(), values.data());
  s.pop_back();  // drop closing }
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += "}";
  return s;
}

static std::string handle_shell(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int m = parse_int(q, "m");
  const int Z = parse_Z(q);
  const int real_mode = parse_flag_opt(q, "real", 1);
  const int square = parse_flag_opt(q, "square", 1);
  const int grid = parse_grid(q);
  const float iso = parse_iso_frac(q);
  long long requested = kDefaultNpoints;
  const int max_points = parse_max_points(q, &requested);
  require_nlm(n, l, m);
  if (!hydro::valid_Z(Z)) throw HttpError{400, "invalid Z (expected integer 1..8)"};
  std::vector<float> xyz(static_cast<size_t>(max_points) * 3);
  std::vector<float> aux(static_cast<size_t>(max_points));
  const int count = hydro_shell(n, l, m, real_mode, square, Z, grid, iso, max_points,
                                xyz.data(), aux.data());
  std::string s = points_json(count, requested, xyz.data(), aux.data());
  s += ",";
  append_atom_meta(s, Z, n, l);
  s += "}";
  return s;
}

static std::string handle_h2_slice(const Query& q) {
  const double R = require_R(q, false);
  const int bonding = parse_flag_opt(q, "bonding", 1);
  const int square = parse_flag_opt(q, "square", 1);
  const int plane = parse_plane(q);
  const int width = parse_dim(q, "width", 64);
  const int height = parse_dim(q, "height", 64);
  double extent = parse_double_opt(q, "extent", 0.0);
  if (!(extent > 0.0) || !std::isfinite(extent)) extent = hydro::h2_rmax_for(R);
  std::vector<float> values(static_cast<size_t>(width) * static_cast<size_t>(height));
  h2_slice(R, bonding, square, plane, width, height, extent, values.data());
  return slice_json(width, height, hydro_last_absmax(), values.data());
}

static std::string handle_h2_shell(const Query& q) {
  const double R = require_R(q, false);
  const int bonding = parse_flag_opt(q, "bonding", 1);
  const int square = parse_flag_opt(q, "square", 1);
  const int grid = parse_grid(q);
  const float iso = parse_iso_frac(q);
  long long requested = kDefaultNpoints;
  const int max_points = parse_max_points(q, &requested);
  std::vector<float> xyz(static_cast<size_t>(max_points) * 3);
  std::vector<float> aux(static_cast<size_t>(max_points));
  const int count =
      h2_shell(R, bonding, square, grid, iso, max_points, xyz.data(), aux.data());
  std::string s = points_json(count, requested, xyz.data(), aux.data());
  s += ",\"nuclei\":[[0,0,";
  append_num(s, -0.5 * R);
  s += "],[0,0,";
  append_num(s, 0.5 * R);
  s += "]]}";
  return s;
}

struct UiState {
  std::string mode = "atom";
  int Z = 1;
  int n = 2;
  int l = 1;
  int m = 0;
  int real = 1;
  int bonding = 1;
  double R = hydro::kH2Rfar;
  double h2t = 0.0;
  std::string vis = "cloud";
  int square = 1;
  int npoints = kUiNpointsDefault;
  double iso = 0.08;
  int reset_camera = 0;
  int rev = 0;
};

static UiState g_desired;
static UiState g_applied;
static bool g_reset_camera_served = false;

static void append_ui_fields(std::string& s, const UiState& u) {
  const hydro::Element* e = hydro::element_by_Z(u.Z);
  const double zeff = hydro::zeff_for(u.Z, u.n, u.l);
  s += "\"mode\":\"";
  s += json_escape(u.mode);
  s += "\",\"Z\":";
  s += std::to_string(u.Z);
  s += ",\"element\":\"";
  s += json_escape(e ? e->symbol : "H");
  s += "\",\"Z_eff\":";
  append_num(s, zeff);
  s += ",\"n\":";
  s += std::to_string(u.n);
  s += ",\"l\":";
  s += std::to_string(u.l);
  s += ",\"m\":";
  s += std::to_string(u.m);
  s += ",\"real\":";
  s += std::to_string(u.real);
  s += ",\"bonding\":";
  s += std::to_string(u.bonding);
  s += ",\"R\":";
  append_num(s, u.R);
  s += ",\"h2t\":";
  append_num(s, u.h2t);
  s += ",\"vis\":\"";
  s += json_escape(u.vis);
  s += "\",\"square\":";
  s += std::to_string(u.square);
  s += ",\"npoints\":";
  s += std::to_string(u.npoints);
  s += ",\"iso\":";
  append_num(s, u.iso);
  s += ",\"reset_camera\":";
  s += u.reset_camera ? "true" : "false";
  s += ",\"rev\":";
  s += std::to_string(u.rev);
}

static std::string ui_state_json() {
  std::string s = "{\"rev\":";
  s += std::to_string(g_desired.rev);
  s += ",\"desired\":{";
  append_ui_fields(s, g_desired);
  s += "},\"applied\":{";
  append_ui_fields(s, g_applied);
  s += "}}";
  return s;
}

static std::string handle_ui_state() {
  // Auto-clear one-shot reset_camera on the poll *after* it has been served.
  if (g_desired.reset_camera && g_reset_camera_served) {
    g_desired.reset_camera = 0;
  }
  const std::string s = ui_state_json();
  if (g_desired.reset_camera) g_reset_camera_served = true;
  return s;
}

static void clamp_ui_nlm(UiState& u) {
  u.n = clampi(u.n, 1, kUiNMax);
  if (u.l < 0) u.l = 0;
  if (u.l >= u.n) u.l = u.n - 1;
  if (u.m < -u.l) u.m = -u.l;
  if (u.m > u.l) u.m = u.l;
}

static std::string handle_ui_set(const Query& q) {
  UiState next = g_desired;
  bool any = false;

  if (const std::string* v = qget(q, "mode")) {
    if (*v != "atom" && *v != "h2") throw HttpError{400, "invalid mode (expected atom or h2)"};
    next.mode = *v;
    any = true;
  }
  if (qhas(q, "Z") || qget(q, "element")) {
    next.Z = parse_Z(q);
    any = true;
  }
  if (qhas(q, "n")) {
    next.n = parse_int(q, "n");
    any = true;
  }
  if (qhas(q, "l")) {
    next.l = parse_int(q, "l");
    any = true;
  }
  if (qhas(q, "m")) {
    next.m = parse_int(q, "m");
    any = true;
  }
  if (qhas(q, "real")) {
    next.real = parse_flag_opt(q, "real", next.real);
    any = true;
  }
  if (qhas(q, "bonding")) {
    next.bonding = parse_flag_opt(q, "bonding", next.bonding);
    any = true;
  }
  if (qhas(q, "square")) {
    next.square = parse_flag_opt(q, "square", next.square);
    any = true;
  }
  if (const std::string* v = qget(q, "vis")) {
    if (*v != "cloud" && *v != "shell") {
      throw HttpError{400, "invalid vis (expected cloud or shell)"};
    }
    next.vis = *v;
    any = true;
  }
  if (qhas(q, "npoints")) {
    const int np = parse_int(q, "npoints");
    if (np < 1) throw HttpError{400, "npoints must be a positive integer"};
    next.npoints = clampi(np, kUiNpointsMin, kUiNpointsMax);
    any = true;
  }
  if (qhas(q, "iso")) {
    double iso = parse_double_req(q, "iso");
    if (iso > 1.0 && iso <= 100.0) iso *= 0.01;
    if (!(iso >= 0.0) || iso > 1.0) throw HttpError{400, "invalid iso (expected 0..1, or percent 1..100)"};
    next.iso = iso;
    any = true;
  }
  if (qhas(q, "h2t")) {
    double t = parse_double_req(q, "h2t");
    if (t > 1.0 && t <= 1000.0) t *= 0.001;
    if (!(t >= 0.0) || t > 1.0) throw HttpError{400, "invalid h2t (expected 0..1)"};
    next.h2t = t;
    next.R = R_from_h2t(t);
    any = true;
  }
  if (qhas(q, "R")) {
    const double R = parse_double_req(q, "R");
    if (!(R >= 0.0) || R > 40.0) throw HttpError{400, "invalid R (expected 0 <= R <= 40)"};
    next.R = R;
    next.h2t = h2t_from_R(R);
    any = true;
  }
  if (qhas(q, "reset_camera")) {
    next.reset_camera = parse_flag_opt(q, "reset_camera", 1);
    any = true;
  }

  if (!any) throw HttpError{400, "no UI fields to set"};

  clamp_ui_nlm(next);
  if (next.mode == "h2") next.Z = 1;  // H₂ is H-only LCAO (Z=1)
  if (!hydro::valid_Z(next.Z)) next.Z = 1;
  if (!hydro::valid_nlm(next.n, next.l, next.m)) {
    throw HttpError{400, "invalid n,l,m"};
  }

  next.rev = g_desired.rev + 1;
  if (next.reset_camera) g_reset_camera_served = false;
  g_desired = next;
  return ui_state_json();
}

static std::string handle_ui_ack(const Query& q) {
  const int rev = parse_int(q, "rev");
  if (rev < 0) throw HttpError{400, "invalid rev"};
  g_applied.rev = rev;
  if (rev >= g_desired.rev) {
    g_applied = g_desired;
    g_applied.reset_camera = 0;
    g_applied.rev = g_desired.rev;
    g_desired.reset_camera = 0;
    g_reset_camera_served = false;
  }
  return ui_state_json();
}

static bool is_ui_write(const std::string& path) {
  return path == "/v0/ui/set" || path == "/v0/ui/ack";
}

static std::string dispatch(const std::string& method, const std::string& path, const Query& q) {
  if (method == "POST" && !is_ui_write(path)) {
    throw HttpError{405, "method not allowed"};
  }
  if (path == "/health") return handle_health();
  if (path == "/v0/modes") return handle_modes();
  if (path == "/v0/orbitals") return handle_orbitals();
  if (path == "/v0/elements") return handle_elements();
  if (path == "/v0/zeff") return handle_zeff(q);
  if (path == "/v0/energy") return handle_energy(q);
  if (path == "/v0/rmax") return handle_rmax(q);
  if (path == "/v0/expect_r") return handle_expect_r(q);
  if (path == "/v0/psi") return handle_psi(q);
  if (path == "/v0/density") return handle_density(q);
  if (path == "/v0/cloud") return handle_cloud(q);
  if (path == "/v0/slice") return handle_slice(q);
  if (path == "/v0/shell" || path == "/v0/isosurface") return handle_shell(q);
  if (path == "/v0/h2/constants") return handle_h2_constants();
  if (path == "/v0/h2/overlap") return handle_h2_overlap(q);
  if (path == "/v0/h2/psi2") return handle_h2_psi2(q);
  if (path == "/v0/h2/cloud") return handle_h2_cloud(q);
  if (path == "/v0/h2/slice") return handle_h2_slice(q);
  if (path == "/v0/h2/shell" || path == "/v0/h2/isosurface") return handle_h2_shell(q);
  if (path == "/v0/ui/state") return handle_ui_state();
  if (path == "/v0/ui/set") return handle_ui_set(q);
  if (path == "/v0/ui/ack") return handle_ui_ack(q);
  throw HttpError{404, "not found"};
}

static const char* status_text(int code) {
  switch (code) {
    case 200:
      return "OK";
    case 204:
      return "No Content";
    case 400:
      return "Bad Request";
    case 404:
      return "Not Found";
    case 405:
      return "Method Not Allowed";
    case 413:
      return "Payload Too Large";
    default:
      return "Error";
  }
}

static bool write_all(int fd, const char* p, size_t n) {
  while (n) {
    const ssize_t w = ::send(fd, p, n, 0);
    if (w < 0) {
      if (errno == EINTR) continue;
      return false;
    }
    if (w == 0) return false;
    p += static_cast<size_t>(w);
    n -= static_cast<size_t>(w);
  }
  return true;
}

static void send_response(int fd, int status, const std::string& body, bool has_body) {
  std::ostringstream hdr;
  hdr << "HTTP/1.1 " << status << ' ' << status_text(status) << "\r\n"
      << "Content-Type: application/json; charset=utf-8\r\n"
      << "Access-Control-Allow-Origin: *\r\n"
      << "Access-Control-Allow-Methods: GET, POST, OPTIONS\r\n"
      << "Access-Control-Allow-Headers: *\r\n"
      << "Cache-Control: no-store\r\n"
      << "Connection: close\r\n";
  if (has_body) {
    hdr << "Content-Length: " << body.size() << "\r\n\r\n";
  } else {
    hdr << "Content-Length: 0\r\n\r\n";
  }
  const std::string h = hdr.str();
  write_all(fd, h.data(), h.size());
  if (has_body && !body.empty()) write_all(fd, body.data(), body.size());
}

static size_t header_block_end(const std::string& buf) {
  const size_t crlf = buf.find("\r\n\r\n");
  if (crlf != std::string::npos) return crlf + 4;
  const size_t lf = buf.find("\n\n");
  if (lf != std::string::npos) return lf + 2;
  return std::string::npos;
}

static bool starts_with_ci(std::string_view line, std::string_view prefix) {
  if (line.size() < prefix.size()) return false;
  for (size_t i = 0; i < prefix.size(); ++i) {
    const unsigned char a = static_cast<unsigned char>(line[i]);
    const unsigned char b = static_cast<unsigned char>(prefix[i]);
    if (std::tolower(a) != std::tolower(b)) return false;
  }
  return true;
}

static long long header_content_length(std::string_view headers) {
  size_t i = 0;
  while (i < headers.size()) {
    size_t nl = headers.find('\n', i);
    if (nl == std::string_view::npos) nl = headers.size();
    std::string_view line = headers.substr(i, nl - i);
    if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
    if (starts_with_ci(line, "content-length:")) {
      std::string_view rest = line.substr(15);
      while (!rest.empty() && (rest.front() == ' ' || rest.front() == '\t')) rest.remove_prefix(1);
      while (!rest.empty() && (rest.back() == ' ' || rest.back() == '\t')) rest.remove_suffix(1);
      if (rest.empty()) return -1;
      return parse_ll(std::string(rest), "Content-Length");
    }
    i = nl + 1;
  }
  return -1;
}

static bool read_request(int fd, std::string& buf) {
  char tmp[1024];
  long long clen = -1;
  size_t hdr_end = std::string::npos;
  while (buf.size() < static_cast<size_t>(kMaxRequestBytes)) {
    if (hdr_end == std::string::npos) {
      hdr_end = header_block_end(buf);
      if (hdr_end != std::string::npos) {
        try {
          clen = header_content_length(std::string_view(buf.data(), hdr_end));
        } catch (const HttpError&) {
          clen = -1;
        }
        if (clen < 0) return true;
        if (clen > static_cast<long long>(kMaxRequestBytes)) return false;
      }
    }
    if (hdr_end != std::string::npos && clen >= 0 &&
        buf.size() >= hdr_end + static_cast<size_t>(clen)) {
      return true;
    }
    const ssize_t r = ::recv(fd, tmp, sizeof(tmp), 0);
    if (r < 0) {
      if (errno == EINTR) continue;
      return false;
    }
    if (r == 0) break;
    buf.append(tmp, tmp + r);
  }
  hdr_end = header_block_end(buf);
  if (hdr_end == std::string::npos) return false;
  if (clen < 0) {
    try {
      clen = header_content_length(std::string_view(buf.data(), hdr_end));
    } catch (const HttpError&) {
      clen = -1;
    }
  }
  if (clen < 0) return true;
  return buf.size() >= hdr_end + static_cast<size_t>(clen);
}

static std::string normalize_path(std::string p) {
  // Strip scheme://host if a client sent an absolute URI.
  const auto scheme = p.find("://");
  if (scheme != std::string::npos) {
    const auto slash = p.find('/', scheme + 3);
    p = (slash == std::string::npos) ? "/" : p.substr(slash);
  }
  if (p.empty()) p = "/";
  if (p.size() > 1 && p.back() == '/') p.pop_back();
  return p;
}

static void handle_client(int fd) {
  std::string buf;
  if (!read_request(fd, buf)) {
    if (buf.size() >= static_cast<size_t>(kMaxRequestBytes)) {
      send_response(fd, 413, json_error("request too large"), true);
    }
    return;
  }
  const size_t line_end = buf.find('\n');
  if (line_end == std::string::npos) {
    send_response(fd, 400, json_error("malformed request"), true);
    return;
  }
  std::string line = buf.substr(0, line_end);
  if (!line.empty() && line.back() == '\r') line.pop_back();

  std::string method, target, version;
  {
    std::istringstream ls(line);
    ls >> method >> target >> version;
  }
  if (method.empty() || target.empty()) {
    send_response(fd, 400, json_error("malformed request"), true);
    return;
  }
  if (method == "OPTIONS") {
    send_response(fd, 204, "", false);
    return;
  }
  if (method != "GET" && method != "POST") {
    send_response(fd, 405, json_error("method not allowed"), true);
    return;
  }

  std::string path = target;
  std::string qs;
  const auto qpos = target.find('?');
  if (qpos != std::string::npos) {
    path = target.substr(0, qpos);
    qs = target.substr(qpos + 1);
  }
  path = url_decode(path);
  path = normalize_path(path);

  const size_t hdr_end = header_block_end(buf);
  std::string req_body;
  if (hdr_end != std::string::npos) {
    long long clen = -1;
    try {
      clen = header_content_length(std::string_view(buf.data(), hdr_end));
    } catch (const HttpError&) {
      clen = -1;
    }
    if (clen > 0) {
      const size_t avail = buf.size() - hdr_end;
      req_body = buf.substr(hdr_end, static_cast<size_t>(std::min<long long>(clen, avail)));
    } else if (clen < 0 && method == "POST" && buf.size() > hdr_end) {
      req_body = buf.substr(hdr_end);
    }
  }

  try {
    Query q = parse_query(qs);
    if (method == "POST" && !req_body.empty()) {
      merge_query(q, parse_json_or_form(req_body));
    }
    const std::string body = dispatch(method, path, q);
    send_response(fd, 200, body, true);
  } catch (const HttpError& e) {
    send_response(fd, e.status, json_error(e.message), true);
  } catch (const std::exception& e) {
    send_response(fd, 500, json_error(e.what()), true);
  }
}

static int parse_port(const char* s) {
  const long long v = parse_ll(s, "port");
  if (v < 1 || v > 65535) throw HttpError{400, "port must be 1..65535"};
  return static_cast<int>(v);
}

static void usage(const char* argv0) {
  std::fprintf(stderr,
               "Usage: %s [--port 8787]\n"
               "  Local JSON API for the hydrogenic / H₂ C++ core + UI drive.\n"
               "  Binds 127.0.0.1 only. No authentication.\n"
               "  GET and POST /v0/ui/set, POST /v0/ui/ack. See docs/AI_API.md.\n",
               argv0);
}

}  // namespace

int main(int argc, char** argv) {
  int port = kDefaultPort;
  try {
    for (int i = 1; i < argc; ++i) {
      const std::string a = argv[i];
      if (a == "--help" || a == "-h") {
        usage(argv[0]);
        return 0;
      }
      if (a == "--port") {
        if (i + 1 >= argc) {
          usage(argv[0]);
          return 2;
        }
        port = parse_port(argv[++i]);
      } else if (a.rfind("--port=", 0) == 0) {
        port = parse_port(a.c_str() + 7);
      } else {
        std::fprintf(stderr, "unknown argument: %s\n", a.c_str());
        usage(argv[0]);
        return 2;
      }
    }
  } catch (const HttpError& e) {
    std::fprintf(stderr, "%s\n", e.message.c_str());
    return 2;
  }

  ::signal(SIGPIPE, SIG_IGN);

  const int srv = ::socket(AF_INET, SOCK_STREAM, 0);
  if (srv < 0) {
    std::perror("socket");
    return 1;
  }
  int yes = 1;
  ::setsockopt(srv, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof(yes));

  sockaddr_in addr{};
  addr.sin_family = AF_INET;
  addr.sin_port = htons(static_cast<uint16_t>(port));
  if (::inet_pton(AF_INET, "127.0.0.1", &addr.sin_addr) != 1) {
    std::fprintf(stderr, "inet_pton failed\n");
    ::close(srv);
    return 1;
  }
  if (::bind(srv, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)) < 0) {
    std::perror("bind");
    ::close(srv);
    return 1;
  }
  if (::listen(srv, 16) < 0) {
    std::perror("listen");
    ::close(srv);
    return 1;
  }

  std::printf("ho-api %s listening on http://127.0.0.1:%d  (local only, no auth)\n",
              kApiVersion, port);
  std::fflush(stdout);

  for (;;) {
    sockaddr_in cli{};
    socklen_t clen = sizeof(cli);
    const int fd = ::accept(srv, reinterpret_cast<sockaddr*>(&cli), &clen);
    if (fd < 0) {
      if (errno == EINTR) continue;
      std::perror("accept");
      break;
    }
    handle_client(fd);
    ::close(fd);
  }
  ::close(srv);
  return 1;
}
