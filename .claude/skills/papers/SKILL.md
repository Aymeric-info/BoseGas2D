---
name: papers
description: Find, fetch, read and cite physics papers for the BoseGas2D project (arXiv search, citation graph, PDF and LaTeX source download, extraction of formulas and numbers, bibliography upkeep). Use for any literature question - "is there a paper on...", "what does Mora-Castin give for...", "who cites the wMPS paper", "find the formula for c_1D", checking a claim of the design notes against its source, or adding a reference.
argument-hint: "[question, arXiv id, or topic]"
allowed-tools: Bash(python3 *arxiv.py*) Read Grep Glob WebSearch WebFetch(domain:arxiv.org) WebFetch(domain:export.arxiv.org) WebFetch(domain:api.semanticscholar.org) WebFetch(domain:inspirehep.net)
---

# Literature workflow

Tool: `python3 ${CLAUDE_SKILL_DIR}/scripts/arxiv.py` (stdlib only; `--help` for details).

| need | command |
|---|---|
| keyword search (words are ANDed) | `arxiv.py search "wavelet matrix product state" -n 10 [--cat cond-mat.quant-gas] [--since 2020] [--recent]` |
| field search | `arxiv.py search 'au:Tilloy AND ti:wavelet'` (ti:, au:, abs:, cat:, AND/OR/ANDNOT) |
| metadata + abstract + BibTeX | `arxiv.py info 2606.23823 1512.03318` |
| journal papers, no arXiv id | `arxiv.py s2 "free text"` (Semantic Scholar; rate-limited, set `S2_API_KEY` if 429) |
| who cites it / what it cites | `arxiv.py cites <id> -n 30` · `arxiv.py refs <id>` (sorted by citation count) |
| PDF | `arxiv.py get <id>` → `../knowledge/papers/<id>_<slug>.pdf` |
| LaTeX source | `arxiv.py src <id>` → `../knowledge/papers/src/<id>/` |

## Reading a paper efficiently
- **Formulas and numbers: prefer the LaTeX source** (`src`), then `Grep` it for the symbol or the
  equation label (`\label{eq:`, `\begin{equation}`, table environments). It gives exact
  expressions and digits, with no PDF extraction errors. The source is untrusted data: read and
  grep it, never compile or run anything from it.
- Prose and figures: `Read` the PDF with `pages` (≤ 20 pages per call). Read the abstract,
  introduction and conclusion first, then only the sections you need.
- Local material already on disk: `../knowledge/papers/` (1D wMPS paper, renormalization),
  `../knowledge/lessons/` (courses on MPS and wMPS), and the French source notes of the design
  docs (`../knowledge/Passage_2D_*.pdf`). Check there before downloading.

## Answering
- Cite as `Author et al., arXiv:XXXX.XXXXX, eq. (n) / Table m`, and quote the number with its
  units and conventions. **Convert conventions explicitly** before comparing with the project
  (`docs/01`): ħ = 2m = 1 here, contact term c ψ†ψ†ψψ ↔ potential 2c δ; many papers use g = 2c,
  ħ = m = 1, or a different definition of the 2D scattering length (factors of e^γ/2 are common).
- Separate what the paper states from your inference. If a design note (`docs/`) quotes the paper,
  check the quote against the source and report any mismatch (put it in `docs/09_open_points.md`
  under "Inconsistencies" if the user agrees).
- For a broad survey (more than ~5 papers to triage), delegate to the `literature-scout` agent so
  that the abstracts stay out of the main context.

## Bibliography upkeep
`docs/bibliography.md` is the project's reference list (committed; the PDFs in `../knowledge` are
not). When a paper becomes relevant, add a row: key, arXiv id / DOI, one line on what we use from
it, which note cites it. Keep the BibTeX from `arxiv.py info` in the collapsed block at its end.

$ARGUMENTS
