# Finite-rank integral operators — partial #22

Authorized staged backend continuation Interactive Maths Phase 1. Current main exact 8305d4b12411369bdd72d2cf9403cb0dc15796db; distinct from #107 finite Legendre polynomial projection, #142 numerical least-squares and #143 spectral matrix routines, #163 nodal integral solves. No unmerged API dependencies.

- Exact bounded shifted-Legendre coordinate kernel K(x,y)=Σ Cij Li(x)Lj(y), integer matrix and coefficient vectors, Hilbert weights 1/(2i+1), exact kernel action/adjoint, self-adjoint check, HS norm square and bound, orthogonal Galerkin cut Pm K Pm and exact residual/tail action certificate.
- Exact finite identities and characteristics including dual pairing, weighted Cauchy–Schwarz slack, monotone HS truncation and bounded action error. Not arbitrary compactness/infinite-dimensional spectral theorem or numerical eigensolver.
- Actual JS/Rust default+2021/Python/Julia, independent SymPy exact polynomial integrations, Lean reference/proofs and Wolfram source where runtime unavailable. Estimate40–50min before start. Keep draft, no main/merge/promotion/UI/Pages/Codex.