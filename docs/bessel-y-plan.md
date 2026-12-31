# Bessel Y singular branch — partial #40

Authorized continuation of Interactive Maths Phase 1 backend, stacked on exact Bessel J draft #169 (d3fff66ee4584e06ca14f87b34a402ca2fef674b). No overlapping claim found. Keep this draft until Tony's review; do not promote, merge, or publish UI/Pages.

- Real positive x in [2^-30,8], integer |n|≤16; explicit origin exclusion and positive branch.
- Bounded finite singular Laurent polynomial and logarithmic/harmonic regular series with differentiated jets; J and its jet reused directly from #169.
- Numerical JY Wronskian and ODE diagnostics, conservative cancellation indicators, no rigorous floating certification, no claim of global root enumeration, asymptotic/complex orders or Y at origin.
- Exact rational coefficient/recurrence and characteristic proofs; independent mpmath/SciPy references and cross-port fixtures, actual JS/Rust default+2021/Python/Julia/Lean, Wolfram source-only if runtime absent.
- Estimate 40–55 min before start; persist through test/review.