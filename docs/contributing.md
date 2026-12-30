# Working on MathKit

MathKit is a general mathematics kit whose first material comes from mathematical physics. Read the
[README](../README.md) and the [subject map](subjects.md) first. Build something new only when Tony asks for it.

The shared repository, UI, documentation and build conventions are still being settled. Until they are, add no
architecture and no dependency pins beyond this skeleton.

## Where things go

- File by mathematical subject, so that a mathematician finds a thing where they expect it: `js/<subject>/`,
  `tests/<subject>/` and one entry point for each subject in `package.json`. Never make a folder for a use or for
  a field of physics.
- Use the subjects of the map. Make a folder only when something goes in it, then link it in the map. Check a
  classification code against the official list before you write it down.
- Add each entry to the table of uses in the map, with the fields that use it.
- A calculation that is physics goes in the kit for that physics.
- Reusable proofs go in the `physlib_*` library for their subject. For mathematical physics that is
  [physlib_MathematicalPhysics](https://github.com/TonyXTYan/physlib_MathematicalPhysics). If no library fits,
  ask Tony. Proofs about an algorithm of this kit go in a `lean/` folder here.

## Mathematics and tests

- Run `npm test` from the root with Node 22 or later. Keep the tests runnable without sibling checkouts.
- Back every number with a derivation or an independent check, such as a closed form or a second method.
  Record the tolerance. Mark a claim that was argued but not tested as inferred.
- State the definition, normalisation, branch and domain wherever texts differ. Refuse input that a function
  can't handle. A proof over the reals gives no bound on floating-point error.
- Keep mathematics apart from drawing. Add or update tests when behaviour changes.
- Wolfram tools may be an extra, never a requirement. The kit builds, tests and runs without them, and
  whatever comes from them needs an independent check or a label that says it has none.

## Adding a lab

1. Make `labs/<name>/` with `lab.json`, `lab.html`, `lab.js` and `picture.svg` or `picture.webp`. The top of
   [`tools/pages/site.mjs`](../tools/pages/site.mjs) says what goes in each.
2. Add its title, area, level, tags and related labs under `labs` in [`kit.json`](../kit.json). Its `area` is a subject of the
   [map](subjects.md), and the tag `physics` says that physics uses it.
   With the first lab, take `soon` out and let `can` and `use` say what the kit can do now.
3. Run `npm test`. It fails for a lab without an entry, an entry without a lab, or a missing file.

The front page, the page around the lab, its links to the documentation and to Lean, and the related labs are built
from these.

## Changes and records

- `main` is Tony's. Work on a branch such as `claude/<topic>-<yyyy-mm-dd>` or `codex/<topic>` and open a pull
  request. He says when it is merged. Keep changes focused and ask before hard-to-reverse choices.
- Write in British English. Lasting documentation goes in the README or `docs/`. Call an interactive page a lab.
- What MathKit says about itself is in [`kit.json`](../kit.json), and in no other place. Its own pages are made from it, and so is the
  [page of all kits](https://tonyxtyan.github.io/PhysicsKits/), which says that labs are on the way until MathKit has a public site. When Tony
  opens one, its address goes into `kits.json` on `labs-shared`, and PhysicsKits and the kits take that.
- Pages: the site isn't published yet. Its look is shared by all the kits and kept on the branch `labs-shared` of
  [TonyXTYan.github.io](https://github.com/TonyXTYan/TonyXTYan.github.io). `tools/pages/` is a copy of it at one commit.
  Change it there, then run `node tools/pages/take.mjs CHECKOUT COMMIT`. Don't copy the pages of a sibling kit.
- Pictures, video and other large files go on a detached `assets-only` branch that is never merged into `main`.
- Start with the index, `.ai/memory/MEMORY.md`, and open only what the task needs. Open questions stay in
  `.ai/memory/project_<topic>.md`. When Tony asks for or accepts a decision, record it with its reason in
  `.ai/memory/results/<yyyy-mm-dd>-<topic>.md`, with `date` and `status: settled` in the front matter, and
  add its line to the index.
- Move a superseded decision to `.ai/memory/deprecated/` with a dated note that links the replacement and
  says why. Never delete one. Session notes worth keeping go in `.ai/sessions/<yyyy-mm-dd>-<tool>-<topic>/`.
- Everything here is public. Keep private project names, local paths, credentials and unpublished data out
  of files, commits and pull requests.
