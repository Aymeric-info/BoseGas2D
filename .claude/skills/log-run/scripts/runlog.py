#!/usr/bin/env python3
"""Run ledger for BoseGas2D: one JSON line per run in <workspace>/runs/ledger.jsonl (committed).

  runlog.py add --step E1 --algo wMPS --note "c0(r) series" --params mu=1 c=5.90 r=2 chi=32 \
                --results E=-0.23066 err=1.2e-4 [--file out.log] [--tag baseline]
  runlog.py add --from-stdout out.log --step E1 --algo wMPS
        # reads every line `RUNLOG key=value key=value ...` printed by the Julia script;
        # keys listed in --param-keys (default below) go to params, the others to results
  runlog.py list [-n 20] [--step E1] [--where r=3] [--cols mu,c,r,E]
  runlog.py show <id>

Each entry also records the time, and the git commit (+dirty flag) of the workspace and of every
submodule, so that any number can be traced back to the exact code that produced it.
"""
import argparse
import datetime as dt
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WS = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
LEDGER = os.path.join(WS, "runs", "ledger.jsonl")
PARAM_KEYS = {"mu", "μ", "a", "Ly", "L_y", "M", "r", "wavelet", "d0", "d_0", "dk", "d_k", "chi", "χ",
              "recipe", "c", "kappa", "κ", "cutoff", "D", "L", "N", "alg", "tol", "maxiter", "seed",
              "threads", "symmetry", "order", "eta", "η"}


def parse_value(v):
    for f in (int, float):
        try:
            return f(v)
        except ValueError:
            pass
    return {"true": True, "false": False}.get(v.lower(), v)


def kv(items):
    out = {}
    for it in items or []:
        if "=" not in it:
            sys.exit(f"expected key=value, got {it!r}")
        k, v = it.split("=", 1)
        out[k] = parse_value(v)
    return out


def git_state(path):
    try:
        h = subprocess.run(["git", "-C", path, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", path, "status", "--porcelain", "--untracked-files=no"],
                                    capture_output=True, text=True).stdout.strip())
        return h + ("+dirty" if dirty else "") if h else None
    except OSError:
        return None


def code_versions():
    v = {"workspace": git_state(WS)}
    gm = os.path.join(WS, ".gitmodules")
    if os.path.exists(gm):
        for p in re.findall(r"path\s*=\s*(\S+)", open(gm).read()):
            if os.path.exists(os.path.join(WS, p, ".git")):
                v[p] = git_state(os.path.join(WS, p))
    return v


def load():
    if not os.path.exists(LEDGER):
        return []
    with open(LEDGER) as f:
        return [json.loads(l) for l in f if l.strip()]


def cmd_add(a):
    params, results = kv(a.params), kv(a.results)
    if a.from_stdout:
        keys = set(a.param_keys.split(",")) if a.param_keys else PARAM_KEYS
        for line in open(a.from_stdout, errors="replace"):
            if line.startswith("RUNLOG "):
                for k, v in kv(line.split()[1:]).items():
                    (params if k in keys else results)[k] = v
        if not params and not results:
            sys.exit(f"no `RUNLOG key=value` line in {a.from_stdout}")
    entries = load()
    now = dt.datetime.now().astimezone()
    base = f"{now:%Y%m%d-%H%M%S}-{(a.step or a.algo or 'run').replace(' ', '_')}"
    taken = {x["id"] for x in entries}
    rid, k = base, 1
    while rid in taken:
        k += 1
        rid = f"{base}-{k}"
    e = {"id": rid, "time": now.isoformat(timespec="seconds"), "step": a.step, "algo": a.algo,
         "tags": a.tag or [], "note": a.note, "params": params, "results": results,
         "files": a.file or [], "code": code_versions()}
    os.makedirs(os.path.dirname(LEDGER), exist_ok=True)
    with open(LEDGER, "a") as f:
        f.write(json.dumps(e, ensure_ascii=False) + "\n")
    print(f"logged {rid} ({len(entries) + 1} runs in {os.path.relpath(LEDGER, WS)})")


def matches(e, a):
    if a.step and e.get("step") != a.step:
        return False
    for k, v in kv(a.where).items():
        if {**e.get("params", {}), **e.get("results", {})}.get(k) != v:
            return False
    return True


def cmd_list(a):
    es = [e for e in load() if matches(e, a)][-a.n:]
    if not es:
        print("no run logged yet" if not load() else "no match")
        return
    for e in es:
        merged = {**e.get("params", {}), **e.get("results", {})}
        if a.cols:
            merged = {k: merged.get(k) for k in a.cols.split(",")}
        body = " ".join(f"{k}={v}" for k, v in merged.items())
        print(f"{e['id']}  {e.get('step') or '-'}  {body}" + (f"  # {e['note']}" if e.get("note") else ""))


def cmd_show(a):
    for e in load():
        if e["id"].startswith(a.id):
            print(json.dumps(e, indent=2, ensure_ascii=False))
            return
    sys.exit(f"no run {a.id}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("add")
    s.add_argument("--step"); s.add_argument("--algo"); s.add_argument("--note")
    s.add_argument("--params", nargs="*"); s.add_argument("--results", nargs="*")
    s.add_argument("--from-stdout"); s.add_argument("--param-keys")
    s.add_argument("--file", action="append"); s.add_argument("--tag", action="append")
    s = sub.add_parser("list")
    s.add_argument("-n", type=int, default=20); s.add_argument("--step"); s.add_argument("--where", nargs="*")
    s.add_argument("--cols")
    s = sub.add_parser("show"); s.add_argument("id")
    a = ap.parse_args()
    {"add": cmd_add, "list": cmd_list, "show": cmd_show}[a.cmd](a)


if __name__ == "__main__":
    main()
