#!/bin/bash
# PostToolUse (Edit|Write|MultiEdit): parse-check an edited .jl file (no code is executed, ~0.2 s).
# On a syntax error, exit 2 so that the message goes back to Claude immediately.
input=$(cat)
file=$(printf '%s' "$input" | python3 -c 'import json,sys; d=json.load(sys.stdin); print((d.get("tool_input") or {}).get("file_path",""))' 2>/dev/null)
[[ "$file" == *.jl && -f "$file" ]] || exit 0
command -v julia >/dev/null || exit 0
out=$(julia --startup-file=no --history-file=no -e '
ex = Meta.parseall(read(ARGS[1], String); filename=ARGS[1])
bad = [a for a in ex.args if a isa Expr && a.head in (:error, :incomplete)]
isempty(bad) && exit(0)
for b in bad
    e = b.args[1]
    println(e isa Exception ? sprint(showerror, e) : string(e))
end
exit(1)' "$file" 2>&1)
if [[ $? -ne 0 ]]; then
  echo "Julia syntax error in $file (parse only, nothing was run):" >&2
  echo "$out" | head -30 >&2
  exit 2
fi
exit 0
