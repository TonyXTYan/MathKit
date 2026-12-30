# Polynomial calculus and quadrature

Draft backend group. Covers selected reusable parts of #28, #32, #33 and #34; it does not claim completion of those labs or #30. Existing gradient, Hessian and Newton APIs remain the authority for their current domains. This work is backend-only; no Pages or lab UI change.

Planned algorithms: Horner evaluation of the polynomial and its first two derivatives, derivative and zero-constant antiderivative coefficients, definite polynomial integral, divided-difference interpolation and composite trapezoid/Simpson quadrature. Explicit finite-input checks, bounded work and signed integration limits; numerical conditioning and rounding caveats. Shared cross-language fixtures and independent exact symbolic references. Lean algorithm/characteristic evidence linked only after checking. Tests and remaining obligations will be recorded here before handoff.
