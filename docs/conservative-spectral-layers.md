# Conservative transport, modal aliasing and boundary layers

Partial coordinated backend for #50 (nonlinear PDE), #52 (spectral PDE) and #53 (multiscale). These are deliberately bounded mathematical references for later interactive labs, not broad general-purpose PDE solvers. No UI, production Pages, or unmerged dependencies are included.

## Exact periodic finite-volume Burgers

For the conservation law `u_t + (u²/2)_x = 0`, `burgersRusanovStep(a,s,p,q)` advances an equal-cell periodic array `u_i=a_i/s` once, with `λ=Δt/Δx=p/q` and global propagation bound `M=max_i |u_i|`. It computes one interface flux shared by neighbouring cells:

```
F(l,r) = (l²+r²)/4 − M(r−l)/2
u_i' = u_i − λ(F(u_i,u_{i+1}) − F(u_{i−1},u_i))
```

The input is 2–128 integer numerators, `1≤s,q≤64`, `0≤p≤64`, `|a_i|≤8s`, and exact CFL `p max|a_i|≤q s`. Return fields are canonical reduced rational strings (integer if denominator one): `maxSpeed`, `courant`, `fluxes`, `next`, `massBefore/After`, `entropyBefore/After` (sum of u²/2), and `totalVariationBefore/After` (periodic sum of adjacent absolute differences). These sums omit the common cell width; they are discrete diagnostics, not continuum functionals. A conservation and range certificate is checked exactly. A next step can require denominators beyond the input bound: this is a one-step reference, not an automatic repeated integrator.

For fixed common M and CFL, the update is monotone on [-M,M]. Periodic flux cancellation conserves mass. Lean models the actual rational flux, scaled integer stencil, periodic step, monotonicity/range and L1 contraction, and hence a discrete absolute-value entropy inequality relative to a constant within the interval. This does not claim continuum convergence, general TVD/entropy theorem for an independently recomputed M, or exact physical shock resolution. Quadratic entropy and TV nonincrease are independently checked for the fixture cases.

Bounded capacity: the scaled integer flux numerator magnitude is below 2²¹; the next numerator magnitude is below 2²⁹ even before the range check; sums, squared sums and rational reduction fit signed 128-bit by a wide margin. JavaScript uses BigInt, Python/Wolfram arbitrary precision, Rust/Julia 128-bit integers. No fixed-width overflows occur within the input contract.

## Exact finite modal product and aliasing

`spectralProductAlias(a,b,N)` receives two arrays of odd equal length 2K+1 (K=0..8), in mode order -K..K. Each coefficient is [real,imaginary] with integer components in [-16,16]. The grid N must be in [2K+1,64]. Finite convolution gives the exact product coefficient `c_m=Σ_{j+l=m} a_j b_l` at -2K..2K. A sampled grid folds every coefficient with `m≡k mod N` into retained mode k. Output includes `band`, `grid`, `full`, `retained`, `aliased`, `difference=aliased-retained`, `collisionCount` (geometric off-mode matches, including zero coefficients), `safePadding=(N>3K)`, and `aliasFree` (actual data-specific equality). These last two flags are not interchangeable.

Example: K=1 and both inputs `[[0,0],[0,0],[1,0]]`; their exact product is mode +2, which aliases into retained -1 at N=3. N=4 prevents all retained collisions. Lean proves finite convolution support and folding identity for both components when N>3K, including a kernel-decided single-mode alias. Coefficient arithmetic is small: even an unnecessarily loose 33×17×512 bound is <2¹⁹. This is distinct from DFT/FFT implementations (#102); it is a nonlinear product/dealiasing reference, not a spectral time-stepper.

## Analytic steady boundary layer and mesh diagnostic

For `εu''−u'=0` on [0,1], u(0)=0, u(1)=1, `boundaryLayerProfile(p,q,n)` uses 1≤p≤q≤1024, ε=p/q and 2≤n≤4096 equal cells. It evaluates

```
u(x) = exp(−(1−x)/ε) · (−expm1(−x/ε))/(−expm1(−1/ε)).
```

The expression avoids overflow at small ε; integer mesh ratios form the exponents without subtracting nearly equal floating x from one. Output `epsilon`, `layerStart=1−ε`, `cellsPerLayer=nε` are exact rational strings, `fullCells=floor(nε)` is an integer, and `samples` contains n+1 binary64 values, exact prescribed endpoints. The layer start defines the final one-epsilon interval, not a sharp physical boundary. A real tail can underflow to zero; subnormal relative accuracy is not guaranteed. Lean proves the exact rational surrogate's scaled identity, endpoints, bounds for valid factors, and integer mesh floor inequalities, not transcendental evaluations or a differential-equation proof. Wolfram evaluates the analytic formula at higher precision before conversion; runtime is not available here.

This distinct steady problem does not duplicate existing periodic diffusion/time stepping or #112 linear donor-cell and wave modes or #122 exact FEM. Future work includes nonlinear time marches, entropy/convergence and shock tracking, spectral PDE stepping, and homogenization/true multiscale solvers.

## Verification and interfaces

JavaScript is exported from the existing numerical-analysis index; Python, Rust, Julia and Wolfram have matching named functions in source conventions. Independent `symbolic/conservative_spectral.py` uses Fraction finite-volume flux, SymPy polynomial multiplication/remainder modulo z^N−1, and 100-digit mpmath to create the shared fixtures. Its 55 finite-volume, 51 modal and 12 layer cases compare 8,495 analytic sample values independently; other port runners verify exact diagnostics and selected precision checkpoints, monotonic samples, endpoints and guard cases. Wolfram test source uses a success-true-only process exit, but no runtime test claim is made.

GPU/SIMD are not supplied: these are small bounded reference/certificate kernels rather than measured high-throughput solvers. Any optimized later kernel should preserve exact diagnostics or publish a bounded numerical-error contract, parity tests, benchmark and fallback. These references are intended for plotting shocks, alias leakage and mesh under-resolution in a later draft UI.
