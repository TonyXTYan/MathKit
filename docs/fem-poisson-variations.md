# Bounded 1D Poisson finite elements and energy variation

Draft claim by ChatGPT Dot for #49 and #51, partial common backend slice only. Base `a1914e525d302167e7937f2d822fa919a537513a`.

## Stage checkpoint

- Scope: piecewise-linear hat basis on strictly ordered bounded integer mesh, quadratic polynomial forcing, left Dirichlet and right Dirichlet or prescribed natural flux. Exact local stiffness/load assembly, exact discrete slope-prefix solve, rational nodal values, free-node weak residuals, reaction and energy evaluation/certificate. No generic LDL, time stepping, diffusion solver or unmerged imports.
- Next: implement independent exact bounded language ports, cross-check exact rational fixtures against independently integrated hats and solved matrix, formalize actual assembly/flux solution and energy properties in Lean, run applicable suites and document limitations.
- UI concept/design, integral constraint and general PDE/Sobolev/convergence work remain separate; no production UI, Pages, promotion, merge or issue closure. Wolfram runtime may be unavailable and must be reported honestly. Keep draft pending Tony's review.
