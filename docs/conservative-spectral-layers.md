# Conservative transport, modal aliasing and boundary layers

Draft claim by ChatGPT Dot for #50/#52/#53, partial coordinated backend slice. Base `a1914e525d302167e7937f2d822fa919a537513a`.

- Exact bounded periodic Rusanov finite-volume Burgers one-step reference (rational common-denominator state/CFL, conservative fluxes, mass, range, variation/entropy diagnostics). Distinct from #112's signed linear donor-cell, existing diffusion #11/#14 and FEM #122.
- Exact finite Fourier modal product/convolution and grid alias certificate (not another DFT/FFT); demonstrate sampled nonlinear quadratic products and safe padding for retained modes, independent of #102.
- Analytic 1D advection-diffusion steady boundary layer and exact mesh-resolution diagnostic; no duplicate diffusion time-stepper or generic solver. Stable evaluation, explicit underflow and limits.
- Next implement/test JS/Python/Rust/Julia, Wolfram source + fail-closed runner, independent exact and high-precision references, Lean actual conservation/monotone stencil/alias and mesh arithmetic identities under explicit assumptions. General nonlinear PDE entropy/convergence, reaction diffusion, spectral PDE solver, homogenization and full UI remain separate. No merge, promotion, main or Pages; draft pending review.
