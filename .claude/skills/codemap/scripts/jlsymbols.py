#!/usr/bin/env python3
"""Index of Julia definitions in every package of the BoseGas2D workspace (*/src and */test).

  jlsymbols.py                  all definitions:  file:line  kind  name
  jlsymbols.py mpo terms        names matching any regex (case-insensitive)
  jlsymbols.py --exports        exported API of each package
  jlsymbols.py --callers NAME   lines that use NAME (word match), definitions excluded
"""
import glob
import os
import re
import sys

WS = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
DEF = re.compile(r"^\s*(?:(function|struct|mutable struct|abstract type|const|macro)\s+([^\s(={<]+)"
                 r"|([A-Za-z_][\w!]*)(?:\{[^}]*\})?\([^=]*\)\s*(?:where\b.*?)?=(?!=))")


def files(include_tests=False):
    pats = ["*/src/**/*.jl"] + (["*/test/**/*.jl"] if include_tests else [])
    out = []
    for p in pats:
        out += glob.glob(os.path.join(WS, p), recursive=True)
    return sorted(out)


def defs():
    for f in files():
        for i, line in enumerate(open(f, errors="replace"), 1):
            m = DEF.match(line)
            if m:
                kind, name = (m.group(1), m.group(2)) if m.group(1) else ("def", m.group(3))
                if name and name != "end":
                    yield os.path.relpath(f, WS), i, kind, name.split(".")[-1]


def main(argv):
    if argv[:1] == ["--exports"]:
        for f in files():
            for i, line in enumerate(open(f, errors="replace"), 1):
                if re.match(r"^\s*export\s", line):
                    print(f"{os.path.relpath(f, WS)}:{i}  {line.strip()}")
        return
    if argv[:1] == ["--callers"] and len(argv) > 1:
        name = re.escape(argv[1])
        for f in files(include_tests=True):
            for i, line in enumerate(open(f, errors="replace"), 1):
                if re.search(rf"(?<![\w.]){name}\b", line) and not DEF.match(line):
                    print(f"{os.path.relpath(f, WS)}:{i}  {line.strip()[:120]}")
        return
    rx = [re.compile(p, re.I) for p in argv] or [re.compile(".")]
    seen = set()
    for f, i, kind, name in defs():
        if any(r.search(name) for r in rx) and (f, name, kind) not in seen:
            seen.add((f, name, kind))
            print(f"{f + ':' + str(i):<34} {kind:<8} {name}")


if __name__ == "__main__":
    main(sys.argv[1:])
