---
date: 2026-12-31
status: settled
---

# Public site

The labs of MathKit are online at <https://tonyxtyan.github.io/MathKit/>. Tony asked on 31 December 2026 for every public repository to have its
own pages, and this takes effect when he merges it. That ends the wait in [Pages before the first lab](2026-12-29-pages.md).

- `.github/workflows/pages.yml` builds the site with `tools/site.mjs` and publishes it after every change of `main`. So a merge
  is also what puts a lab online. It checks the pages before it builds them, and afterwards that the new front page is the one online. While
  Pages is off in the settings it builds the site, says so and publishes nothing.
- **Pictures are on `assets-only`, never on a branch of code.** `media/labs/<name>.webp` is a lab's picture, `media/labs/<name>.mp4` its clip, and
  `assets-only.lock` names the commit. A test fails if a picture or film is committed.
- **The cards move, as in the other kits.** The shared page of a kit without a builder of its own has no place for clips yet, so
  `tools/site.mjs` and `tools/cards.js` put them in, as in CMKit. When it has one, both can go back to the shared page.
- **Code and proofs come first, then the labs, and no list of topics.** That is how the front page and the README open, because Tony said that
  the kits are for writing the subject down in code covered by Lean proofs, and that a description should not restrict what goes in.
- The row of kits at the bottom of every kit's pages leads to MathKit's code until `kits.json` on `labs-shared` has the address of this site.
