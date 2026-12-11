#!/usr/bin/env python3
"""Literature helper for BoseGas2D: arXiv search, metadata, PDF and LaTeX source download,
citation graph (Semantic Scholar). Standard library only.

  arxiv.py search "wavelet matrix product states" [-n 10] [--cat cond-mat.quant-gas] [--since 2020]
  arxiv.py info 2606.23823 [1512.03318 ...]
  arxiv.py get 2606.23823            # PDF   -> $KNOWLEDGE/papers/<id>_<slug>.pdf
  arxiv.py src 2606.23823            # LaTeX -> $KNOWLEDGE/papers/src/<id>/  (grep the formulas)
  arxiv.py cites 1512.03318 [-n 30]  # papers citing it, most cited first
  arxiv.py refs 1512.03318 [-n 50]   # its references
  arxiv.py s2 "Mora Castin two-dimensional Bose gas beyond Bogoliubov"   # Semantic Scholar search
                                     # (finds journal papers without an arXiv id too)

S2_API_KEY (optional) lifts the Semantic Scholar rate limit.
KNOWLEDGE defaults to <workspace>/../knowledge (override with BOSEGAS_KNOWLEDGE).
"""
import argparse
import io
import json
import os
import re
import sys
import tarfile
import gzip
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

UA = "BoseGas2D-literature-script/0.1 (research; stdlib urllib)"
ATOM = {"a": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}
HERE = os.path.dirname(os.path.abspath(__file__))
WORKSPACE = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
KNOWLEDGE = os.environ.get("BOSEGAS_KNOWLEDGE", os.path.join(os.path.dirname(WORKSPACE), "knowledge"))
S2 = "https://api.semanticscholar.org/graph/v1"
S2_FIELDS = "title,year,authors,citationCount,externalIds,venue"


def ssl_context():
    # python.org builds on macOS ship without root certificates: fall back to certifi or the system bundle
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        pass
    for cafile in ("/etc/ssl/cert.pem", "/etc/ssl/certs/ca-certificates.crt"):
        if os.path.exists(cafile):
            return ssl.create_default_context(cafile=cafile)
    return ssl.create_default_context()


CTX = ssl_context()


def fetch(url, retries=3):
    for k in range(retries):
        try:
            headers = {"User-Agent": UA}
            if url.startswith(S2) and os.environ.get("S2_API_KEY"):
                headers["x-api-key"] = os.environ["S2_API_KEY"]
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=60, context=CTX) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and k < retries - 1:  # rate limited (Semantic Scholar without key)
                time.sleep(5 * (k + 1))
                continue
            if e.code == 429:
                sys.exit("rate limited (HTTP 429). Semantic Scholar's shared pool is busy: wait a minute, "
                         "set S2_API_KEY, or use `search` (arXiv) / WebSearch instead.")
            if e.code == 404:
                sys.exit(f"not found (HTTP 404): {url}")
            raise
    raise RuntimeError("unreachable")


def norm_id(s):
    s = s.strip()
    s = re.sub(r"^(arxiv:|https?://arxiv\.org/(abs|pdf)/)", "", s, flags=re.I)
    return re.sub(r"(\.pdf)$", "", s)


def short_authors(names, k=3):
    return ", ".join(names[:k]) + (" et al." if len(names) > k else "")


def parse_atom(xml):
    root = ET.fromstring(xml)
    out = []
    for e in root.findall("a:entry", ATOM):
        aid = e.findtext("a:id", "", ATOM).rsplit("/abs/", 1)[-1]
        out.append({
            "id": aid,
            "title": " ".join(e.findtext("a:title", "", ATOM).split()),
            "authors": [a.findtext("a:name", "", ATOM) for a in e.findall("a:author", ATOM)],
            "published": e.findtext("a:published", "", ATOM)[:10],
            "updated": e.findtext("a:updated", "", ATOM)[:10],
            "summary": " ".join(e.findtext("a:summary", "", ATOM).split()),
            "primary": prim.get("term", "") if (prim := e.find("arxiv:primary_category", ATOM)) is not None else "",
            "journal": e.findtext("arxiv:journal_ref", "", ATOM),
            "doi": e.findtext("arxiv:doi", "", ATOM),
        })
    return out


def show(entries, abstract_chars):
    for p in entries:
        print(f"[{p['id']}] {p['title']}")
        meta = f"    {short_authors(p['authors'])} · {p['published']} · {p['primary']}"
        if p.get("journal"):
            meta += f" · {p['journal']}"
        print(meta)
        if abstract_chars:
            s = p["summary"]
            print("    " + (s[:abstract_chars] + ("…" if len(s) > abstract_chars else "")))
        print()


def cmd_search(a):
    q = a.query
    # plain words -> all: terms ANDed; advanced arXiv syntax (ti:, au:, abs:, AND/OR) passes through
    if not re.search(r"\b(ti|au|abs|cat|all|co|jr):|\bAND\b|\bOR\b", q):
        q = " AND ".join(f"all:{w}" for w in q.split())
    if a.cat:
        q = f"({q}) AND cat:{a.cat}"
    params = {"search_query": q, "start": 0, "max_results": a.n * (3 if a.since else 1),
              "sortBy": "submittedDate" if a.recent else "relevance", "sortOrder": "descending"}
    entries = parse_atom(fetch("https://export.arxiv.org/api/query?" + urllib.parse.urlencode(params)))
    if a.since:
        entries = [e for e in entries if int(e["published"][:4]) >= a.since]
    entries = entries[: a.n]
    if a.json:
        print(json.dumps(entries, indent=1, ensure_ascii=False))
    else:
        show(entries, a.abstract)
        if not entries:
            print("no result; try fewer words, an au:/ti: query, or `s2`.")


def cmd_info(a):
    ids = ",".join(norm_id(i) for i in a.ids)
    entries = parse_atom(fetch("https://export.arxiv.org/api/query?" +
                               urllib.parse.urlencode({"id_list": ids, "max_results": len(a.ids)})))
    if a.json:
        print(json.dumps(entries, indent=1, ensure_ascii=False))
        return
    show(entries, 100000)
    for p in entries:
        print(bibtex(p))


def bibtex(p):
    first = (p["authors"][0].split()[-1] if p["authors"] else "anon")
    key = re.sub(r"\W", "", first) + p["published"][:4] + re.sub(r"\W", "", p["title"].split()[0]).lower()
    lines = [f"@article{{{key},", f"  title = {{{p['title']}}},",
             f"  author = {{{' and '.join(p['authors'])}}},", f"  year = {{{p['published'][:4]}}},",
             f"  eprint = {{{p['id']}}},", "  archivePrefix = {arXiv},"]
    if p.get("doi"):
        lines.append(f"  doi = {{{p['doi']}}},")
    if p.get("journal"):
        lines.append(f"  journal = {{{p['journal']}}},")
    return "\n".join(lines) + "\n}\n"


def slug(title, k=6):
    return "_".join(re.sub(r"[^a-z0-9 ]", "", title.lower()).split()[:k])


def cmd_get(a):
    os.makedirs(os.path.join(KNOWLEDGE, "papers"), exist_ok=True)
    for i in map(norm_id, a.ids):
        p = parse_atom(fetch("https://export.arxiv.org/api/query?id_list=" + i))
        name = f"{i.replace('/', '_')}_{slug(p[0]['title']) if p else 'paper'}.pdf"
        path = os.path.join(KNOWLEDGE, "papers", name)
        if os.path.exists(path):
            print(f"already there: {path}")
            continue
        data = fetch(f"https://arxiv.org/pdf/{i}")
        if not data.startswith(b"%PDF"):
            sys.exit(f"{i}: did not get a PDF")
        with open(path, "wb") as f:
            f.write(data)
        print(f"saved {path} ({len(data) // 1024} KiB)")


def cmd_src(a):
    for i in map(norm_id, a.ids):
        dest = os.path.join(KNOWLEDGE, "papers", "src", i.replace("/", "_"))
        if os.path.isdir(dest) and os.listdir(dest):
            print(f"already there: {dest}")
            continue
        os.makedirs(dest, exist_ok=True)
        data = fetch(f"https://arxiv.org/e-print/{i}")
        try:  # usually a gzipped tar; sometimes a single gzipped .tex
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as t:
                members = [m for m in t.getmembers() if m.isfile()]
                t.extractall(dest, members=members, filter="data")  # untrusted: never execute
        except tarfile.ReadError:
            try:
                data = gzip.decompress(data)
            except OSError:
                pass
            with open(os.path.join(dest, "main.tex"), "wb") as f:
                f.write(data)
        tex = [os.path.relpath(os.path.join(r, f), dest) for r, _, fs in os.walk(dest)
               for f in fs if f.endswith((".tex", ".bbl"))]
        print(f"{i}: source in {dest}\n  " + "\n  ".join(sorted(tex)))


def s2_line(p, cites=None):
    ext = p.get("externalIds") or {}
    tag = ext.get("ArXiv") or ext.get("DOI") or p.get("paperId", "")[:10]
    au = short_authors([x["name"] for x in (p.get("authors") or [])])
    return f"[{tag}] {p.get('title')} · {au} · {p.get('year')} · {p.get('venue') or ''} · cited {p.get('citationCount')}"


def cmd_graph(a, which):
    pid = f"arXiv:{norm_id(a.id)}" if not a.id.startswith(("DOI:", "CorpusId:")) else a.id
    url = f"{S2}/paper/{urllib.parse.quote(pid)}/{which}?fields={S2_FIELDS}&limit=1000"
    rows = json.loads(fetch(url)).get("data", [])
    key = "citingPaper" if which == "citations" else "citedPaper"
    papers = [r[key] for r in rows if r.get(key) and r[key].get("title")]
    papers.sort(key=lambda p: -(p.get("citationCount") or 0))
    for p in papers[: a.n]:
        print(s2_line(p))


def cmd_s2(a):
    url = f"{S2}/paper/search?" + urllib.parse.urlencode({"query": a.query, "limit": a.n, "fields": S2_FIELDS})
    for p in json.loads(fetch(url)).get("data", []):
        print(s2_line(p))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("search"); s.add_argument("query"); s.add_argument("-n", type=int, default=10)
    s.add_argument("--cat"); s.add_argument("--since", type=int); s.add_argument("--recent", action="store_true")
    s.add_argument("--abstract", type=int, default=300, help="abstract chars to print (0 = none)")
    s.add_argument("--json", action="store_true")
    s = sub.add_parser("info"); s.add_argument("ids", nargs="+"); s.add_argument("--json", action="store_true")
    s = sub.add_parser("get"); s.add_argument("ids", nargs="+")
    s = sub.add_parser("src"); s.add_argument("ids", nargs="+")
    for name in ("cites", "refs"):
        s = sub.add_parser(name); s.add_argument("id"); s.add_argument("-n", type=int, default=30)
    s = sub.add_parser("s2"); s.add_argument("query"); s.add_argument("-n", type=int, default=10)
    a = ap.parse_args()
    {"search": cmd_search, "info": cmd_info, "get": cmd_get, "src": cmd_src, "s2": cmd_s2,
     "cites": lambda a: cmd_graph(a, "citations"), "refs": lambda a: cmd_graph(a, "references")}[a.cmd](a)


if __name__ == "__main__":
    main()
