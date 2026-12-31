---
date: 2026-12-31
status: settled
---

# Documentation on the site

Tony asked for MathKit's documentation to be pages of its site, as in the other kits. It takes effect when he merges it. Until then the links led to GitHub.

- `tools/docs.mjs` makes `docs/` of the site from the guides, in the frame of the shared pages. Pandoc does the Markdown and turns formulas in
  LaTeX into MathML, as in EMKit. It is the one thing that the site needs besides Node and git, and the library and its other tests do without it.
- A new guide needs no entry in the code. It stands under the subject of its row in [the map](../../../docs/subjects.md), and under "More guides" without one.
- The build stops at a link that leads nowhere, and a test follows every link inside the site.
