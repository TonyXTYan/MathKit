# Linear solver differentiation — partial #74

Authorized Phase 2 backend, explicit stack on exact reviewed #142 8578c8758f9654e4c04ebde750e63a5b9e50729a, actual stable pivoted LU reused. Distinct from #147 closed smooth expression graph (solver differentiation not implemented).
- Bounded nonsingular real Ax=b, forward directional tangent A dx=db−dA x, transpose-adjoint A^T λ=g, gradients wrt b and A for fixed scalar output g^T x, bounded directional Hessian via adjoint derivative if safe.
- Practical conditioning/backward-error and cancellation/underresolution guards; clear no arbitrary solver AD or universal FP guarantee.
- Actual JS/Rust both/Python/Julia, independent high-precision exact stored input and finite-difference reference, meaningful Lean algebra; Wolfram source-only if runtime absent. Estimated 45–60min.
- Keep draft. #142 first in merge ordering; no promotion, merge, main, production UI/Pages or Codex.