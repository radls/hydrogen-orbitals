// Local JSON HTTP API for the hydrogenic / H₂ C++ core (CR-003).
// Binds 127.0.0.1 only. No auth. Single-threaded (sampling uses process-global state).

#include "wavefunction.hpp"

#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>

#include <algorithm>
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
int hydro_cloud(int n, int l, int m, int real_mode, int square, int npoints,
                unsigned int seed, float* out_xyz, float* out_aux);
int h2_cloud(double R, int bonding, int square, int npoints, unsigned int seed,
             float* out_xyz, float* out_aux);
}

namespace {

constexpr const char* kApiVersion = "0.3.0-api";
constexpr const char* kApiName = "hydrogen-orbitals";
constexpr int kDefaultPort = 8787;
constexpr int kCloudCap = 2000;
constexpr int kDefaultNpoints = 500;
constexpr int kMaxRequestBytes = 16384;
constexpr int kNMax = 8;  // matches hydro::valid_nlm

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

static int parse_flag_opt(const Query& q, const char* key, int def) {
  const int v = parse_int_opt(q, key, def);
  if (v != 0 && v != 1) {
    throw HttpError{400, std::string("invalid ") + key + " (expected 0 or 1)"};
  }
  return v;
}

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
         "\"atom\":\"Hydrogenic atomic orbitals as |ψ_nlm|² (or |ψ|). UI covers n≤3.\","
         "\"h2\":\"H₂ LCAO-MO illustration: σ_g bonding / σ_u* antibonding from 1s AOs. Not full CI.\""
         "}}";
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
  require_n(n);
  std::string s = "{\"n\":";
  s += std::to_string(n);
  s += ",\"hartree\":";
  append_num(s, hydro::energy_hartree(n));
  s += ",\"eV\":";
  append_num(s, hydro::energy_eV(n));
  s += "}";
  return s;
}

static std::string handle_rmax(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  require_nl(n, l);
  std::string s = "{\"n\":";
  s += std::to_string(n);
  s += ",\"l\":";
  s += std::to_string(l);
  s += ",\"rmax_a0\":";
  append_num(s, hydro::rmax_for(n, l));
  s += "}";
  return s;
}

static std::string handle_psi(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int m = parse_int(q, "m");
  const int real_mode = parse_flag_opt(q, "real", 1);
  const double x = parse_double_req(q, "x");
  const double y = parse_double_req(q, "y");
  const double z = parse_double_req(q, "z");
  require_nlm(n, l, m);
  const hydro::Psi p = hydro::psi_at(n, l, m, real_mode, x, y, z);
  std::string s = "{\"re\":";
  append_num(s, p.re);
  s += ",\"im\":";
  append_num(s, real_mode ? 0.0 : p.im);
  s += "}";
  return s;
}

static std::string handle_density(const Query& q) {
  const int n = parse_int(q, "n");
  const int l = parse_int(q, "l");
  const int m = parse_int(q, "m");
  const int real_mode = parse_flag_opt(q, "real", 1);
  const int square = parse_flag_opt(q, "square", 1);
  const double x = parse_double_req(q, "x");
  const double y = parse_double_req(q, "y");
  const double z = parse_double_req(q, "z");
  require_nlm(n, l, m);
  const double mag2 = hydro::psi2_at(n, l, m, real_mode, x, y, z);
  const double value = square ? mag2 : std::sqrt(mag2);
  std::string s = "{\"value\":";
  append_num(s, value);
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
  const int real_mode = parse_flag_opt(q, "real", 1);
  const int square = parse_flag_opt(q, "square", 1);
  long long requested = kDefaultNpoints;
  const int npoints = parse_npoints(q, &requested);
  const unsigned int seed = parse_seed_opt(q);
  require_nlm(n, l, m);
  std::vector<float> xyz(static_cast<size_t>(npoints) * 3);
  std::vector<float> aux(static_cast<size_t>(npoints));
  const int count =
      hydro_cloud(n, l, m, real_mode, square, npoints, seed, xyz.data(), aux.data());
  std::string s = points_json(count, requested, xyz.data(), aux.data());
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

static std::string dispatch(const std::string& path, const Query& q) {
  if (path == "/health") return handle_health();
  if (path == "/v0/modes") return handle_modes();
  if (path == "/v0/orbitals") return handle_orbitals();
  if (path == "/v0/energy") return handle_energy(q);
  if (path == "/v0/rmax") return handle_rmax(q);
  if (path == "/v0/psi") return handle_psi(q);
  if (path == "/v0/density") return handle_density(q);
  if (path == "/v0/cloud") return handle_cloud(q);
  if (path == "/v0/h2/constants") return handle_h2_constants();
  if (path == "/v0/h2/overlap") return handle_h2_overlap(q);
  if (path == "/v0/h2/psi2") return handle_h2_psi2(q);
  if (path == "/v0/h2/cloud") return handle_h2_cloud(q);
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
      << "Access-Control-Allow-Methods: GET, OPTIONS\r\n"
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

static bool read_request(int fd, std::string& buf) {
  char tmp[1024];
  while (buf.size() < static_cast<size_t>(kMaxRequestBytes)) {
    const ssize_t r = ::recv(fd, tmp, sizeof(tmp), 0);
    if (r < 0) {
      if (errno == EINTR) continue;
      return false;
    }
    if (r == 0) break;
    buf.append(tmp, tmp + r);
    if (buf.find("\r\n\r\n") != std::string::npos) return true;
    if (buf.find("\n\n") != std::string::npos) return true;
  }
  return buf.find("\r\n\r\n") != std::string::npos || buf.find("\n\n") != std::string::npos;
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
  if (method != "GET") {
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
  try {
    const Query q = parse_query(qs);
    const std::string body = dispatch(path, q);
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
               "  Local JSON API for the hydrogenic / H₂ C++ core.\n"
               "  Binds 127.0.0.1 only. No authentication.\n"
               "  See docs/AI_API.md.\n",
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
