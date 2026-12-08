#!/usr/bin/env python3
import glob
import re
import sys
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
FAILS = []


def ok(name):
    print(f"ok {name}")


def fail(name, detail):
    FAILS.append(name)
    print(f"FAIL {name}: {detail}")


def read(rel):
    return (ROOT / rel).read_text(encoding="utf-8")


def strip_cpp_comments(text):
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c in '"\'':
            j = i + 1
            while j < n and text[j] != c:
                j += 2 if text[j] == "\\" else 1
            out.append(text[i:j + 1])
            i = j + 1
        elif text.startswith("//", i):
            j = text.find("\n", i)
            i = n if j < 0 else j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
            out.append(" ")
        else:
            out.append(c)
            i += 1
    return "".join(out)


def route_paths(api):
    return re.findall(r'\bpath\s*==\s*"([^"]+)"', strip_cpp_comments(api))


def check_routes():
    name = "routes"
    api = read("src/api.cpp")
    doc = read("docs/AI_API.md")
    dispatched = route_paths(api)
    mentioned = re.findall(r"(?:/health|/v0/[A-Za-z0-9_/-]+)", doc)
    mentioned = list(dict.fromkeys(mentioned))
    missing = [p for p in dispatched if p not in mentioned]
    extra = [p for p in mentioned if p not in dispatched]
    if missing or extra:
        detail = []
        if missing:
            detail.append("api.cpp dispatches " + ", ".join(missing) + " not listed in docs/AI_API.md")
        if extra:
            detail.append("docs/AI_API.md lists " + ", ".join(extra) + " not dispatched in src/api.cpp")
        fail(name, "; ".join(detail))
    else:
        ok(name)


def wasm_section(doc):
    lines = doc.splitlines()
    start = None
    for i, line in enumerate(lines):
        if line.startswith("## WASM"):
            start = i + 1
            break
    if start is None:
        return None
    end = len(lines)
    for j in range(start, len(lines)):
        if lines[j].startswith("## "):
            end = j
            break
    return "\n".join(lines[start:end])


def check_exports():
    name = "exports"
    mk = read("Makefile")
    doc = read("docs/AI_API.md")
    m = re.search(r"EXPORTS\s*=\s*\[(.*?)\]", mk, re.S)
    if not m:
        fail(name, "Makefile has no EXPORTS list")
        return
    exported = [n[1:] if n.startswith("_") else n for n in re.findall(r'"(_[^"]+)"', m.group(1))]
    exported = [n for n in exported if n not in ("malloc", "free")]
    section = wasm_section(doc)
    if section is None:
        fail(name, "docs/AI_API.md has no WASM cwrap section")
        return
    table = []
    for line in section.splitlines():
        if not line.strip().startswith("|"):
            continue
        table.extend(re.findall(r"`([^`]+)`", line))
    norm = []
    for raw in table:
        tok = raw.strip()
        if tok.startswith("_"):
            tok = tok[1:]
        norm.append(tok)
    missing = [n for n in exported if n not in norm]
    extra = [n for n in norm if n not in exported]
    if missing or extra:
        detail = []
        if missing:
            detail.append("Makefile EXPORTS missing from cwrap table: " + ", ".join(missing))
        if extra:
            detail.append("cwrap table names not exported: " + ", ".join(extra))
        fail(name, "; ".join(detail))
    else:
        ok(name)


def zeff_rows_hpp(text):
    m = re.search(r"kZeffTable\s*\[[^\]]+\]\s*\[\d+\]\s*=\s*\{(.*?)\};", text, re.S)
    if not m:
        return None
    rows = []
    for brace in re.findall(r"\{([^{}]+)\}", m.group(1)):
        nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", brace)]
        if nums:
            rows.append(nums)
    return rows


def zeff_rows_js(text):
    m = re.search(r"ZEFF_TABLE\s*=\s*\{(.*?)\};", text, re.S)
    if not m:
        return None
    rows = []
    for key, brace in re.findall(r"(\d+)\s*:\s*\[([^\]]+)\]", m.group(1)):
        rows.append((int(key), [float(x) for x in re.findall(r"\d+(?:\.\d+)?", brace)]))
    rows.sort()
    return [r for _, r in rows]


def check_zeff():
    name = "zeff"
    hpp = zeff_rows_hpp(read("src/wavefunction.hpp"))
    js = zeff_rows_js(read("app.js"))
    if hpp is None or js is None:
        fail(name, "could not parse kZeffTable or ZEFF_TABLE")
        return
    flat_h = [v for row in hpp for v in row]
    flat_j = [v for row in js for v in row]
    if len(flat_h) != 48 or len(flat_j) != 48:
        fail(name, f"expected 48 values, wavefunction.hpp has {len(flat_h)}, app.js has {len(flat_j)}")
        return
    for i, (a, b) in enumerate(zip(flat_h, flat_j)):
        if abs(a - b) > 1e-9:
            fail(name, f"value {i} (Z={i // 6 + 1} col {i % 6}) hpp {a} != app.js {b}")
            return
    ok(name)


def orbital_ids_cpp(text):
    m = re.search(r"kOrbitals\[\]\s*=\s*\{(.*?)\};", text, re.S)
    if not m:
        return None
    return re.findall(r'\{\s*\d+\s*,\s*-?\d+\s*,\s*-?\d+\s*,\s*"([^"]+)"', m.group(1))


def orbital_ids_js(text):
    m = re.search(r"ORBITALS\s*=\s*\[(.*?)\];", text, re.S)
    if not m:
        return None
    return re.findall(r'id:\s*"([^"]+)"', m.group(1))


def check_orbitals():
    name = "orbitals"
    cpp = orbital_ids_cpp(read("src/api.cpp"))
    js = orbital_ids_js(read("app.js"))
    if cpp is None or js is None:
        fail(name, "could not parse kOrbitals or ORBITALS")
        return
    if cpp != js:
        fail(name, f"id list mismatch api.cpp {cpp} != app.js {js}")
        return
    ok(name)


def candidate_paths(text):
    found = []
    for m in re.finditer(r"\[[^\]]*\]\(([^)\s]+)", text):
        found.append(m.group(1).strip())
    for m in re.finditer(r"`([^`]+)`", text):
        inner = m.group(1).strip()
        if re.match(r"^(?:\./|\.\./)*(?:docs|src|shots)/", inner):
            found.append(inner)
        else:
            found.extend(re.findall(r"(?:docs|src|shots)/[A-Za-z0-9_.*+/-]+", inner))
    out = []
    for raw in found:
        p = raw.split("#", 1)[0].split("?", 1)[0].strip()
        if not p or p.startswith(("http://", "https://", "mailto:")):
            continue
        while p.startswith("./"):
            p = p[2:]
        if re.match(r"^(?:docs|src|shots)/", p):
            out.append(p)
    return out


def check_links():
    name = "links"
    files = [Path("README.md")] + sorted(Path(ROOT / "docs").glob("*.md"))
    missing = []
    for f in files:
        rel = f.relative_to(ROOT).as_posix() if f.is_absolute() else str(f)
        text_path = f if f.is_absolute() else ROOT / f
        text = text_path.read_text(encoding="utf-8")
        label = text_path.relative_to(ROOT).as_posix()
        for p in candidate_paths(text):
            if "*" in p or "?" in p:
                hits = glob.glob(str(ROOT / p))
                if not hits:
                    missing.append(f"{label}: {p}")
            elif not (ROOT / p).exists():
                missing.append(f"{label}: {p}")
    if missing:
        fail(name, "missing " + ", ".join(missing))
    else:
        ok(name)


def check_version():
    name = "version"
    html = read("index.html")
    js = read("app.js")
    sm = re.search(r'<span class="ver">\s*([^<]+?)\s*</span>', html)
    am = re.search(r'const ASSET_VER\s*=\s*"([^"]+)"', js)
    if not sm or not am:
        fail(name, "missing <span class=\"ver\"> or ASSET_VER")
        return
    span = sm.group(1).strip()
    span_ver = span[1:] if span.startswith("v") else span
    asset = am.group(1)
    caches = re.findall(r"\?v=([^\"'\s>]+)", html)
    if span_ver != asset:
        fail(name, f"index.html ver {span} != ASSET_VER {asset}")
        return
    bad = [c for c in caches if c != asset]
    if not caches or bad:
        fail(name, f"index.html ?v= {caches or '(none)'} != ASSET_VER {asset}")
        return
    ok(name)


def main():
    check_routes()
    check_exports()
    check_zeff()
    check_orbitals()
    check_links()
    check_version()
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
