# Exact periodic layered scalar homogenization — partial #53

Authorized Phase 2 mathematical backend; current main exact 8305d4b12411369bdd72d2cf9403cb0dc15796db. Distinct from #123 advection layer, #122/#158 constant coefficient finite elements, #157 constant coefficient collocation and #161 nonlinear evolution. No unmerged dependency.
- Exact one-dimensional positive periodic piecewise-constant scalar coefficient on [0,1], two or three integer-width layers and bounded conductivities, 1–64 periods, constant forcing and Dirichlet data.
- Integrate linear elliptic flux and reciprocal resistance/moment exactly, piecewise solution and harmonic effective coefficient; interface flux continuity and conditional uniform O(1/N) resistance-primitive bound.
- Actual JS/Rust both/Python/Julia, independent SymPy/Fraction, Lean and Wolfram source. Estimate40–55min before start.
- Draft only, no production UI, Pages, promotion, merge, main or Codex. No general homogenization theorem.