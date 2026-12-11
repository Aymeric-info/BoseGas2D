---
name: retro
description: End-of-session retrospective that improves the Claude setup of this repo - turns corrections, surprises and repeated work from the session into durable edits of CLAUDE.md, .claude/rules, skills, the concept map, or the design notes. Use when the user says "retro", "what did we learn", "update the setup", or at the end of a long working session.
disable-model-invocation: true
---

# Retrospective: make the next session better

Go through this session and collect:
1. **Corrections** the user made to you (convention, method, wording, workflow).
2. **Surprises**: a test that failed for a non-obvious reason, a wrong assumption about MPSKit or
   wMPS, a sign or factor bug, an API name that differs in the pinned version.
3. **Repeated work**: commands you typed several times, files you had to rediscover, a search that
   took several tries.
4. **Drift**: code planned as "(to write, Ek)" in `.claude/skills/codemap/concepts.md` that now
   exists; notes in `docs/` now contradicted by a test; numbers newly verified.

For each item, choose the narrowest durable home:
| kind | home |
|---|---|
| pitfall about Julia, MPSKit, TensorKit, wMPS | `.claude/rules/gotchas.md` (one line, with the symptom) |
| convention or rule about the physics | the relevant `docs/0x` note (if the user agrees) or `docs/09` |
| a new notion ↔ code link | `.claude/skills/codemap/concepts.md` |
| a repeated command sequence | a script in the relevant skill's `scripts/`, or a new skill |
| a workflow preference of the user | `CLAUDE.md` "Working with Claude here" |

Then show the proposed edits as a short list (file, one line each) and apply them after the user
confirms. Keep `CLAUDE.md` under ~150 lines: move detail into rules or skills instead of growing it.
Delete lines that turned out to be wrong rather than adding contradicting ones.

$ARGUMENTS
