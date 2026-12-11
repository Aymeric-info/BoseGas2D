---
paths:
  - "docs/**"
---

# Design notes

- They are a briefing, not a spec: implementation choices are free unless marked **must**.
  When a note and a test disagree, the test wins, and the note gets fixed or the contradiction goes
  to `docs/09_open_points.md`.
- Keep the status labels exact: **verified** (two independent codes or an exact result),
  **derived**, **estimate**, **conjecture**, **read only**. Upgrade a label only with the evidence
  (test name, run id from `runs/ledger.jsonl`).
- Every numerical target lives in `docs/07_reference_values.md` and nowhere else; other notes refer
  to it. Never change a reference value without the user's agreement and a source.
- Notes are concise English, with Unicode math (µ, Γ4, ψ†, ≈), and refer to each other by number
  (`02`, `05`). The French source PDFs are in `../knowledge/` (`Passage_2D_*.pdf`).
- New references go to `docs/bibliography.md` (see `/papers`).
