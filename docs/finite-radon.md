# Finite Radon, Fourier slices and ridge inversion

Bounded synthetic mathematical backend for #94. Two deliberately distinct
models: exact **modular finite torus** line projections with an exact discrete
inverse, plus analytic Euclidean uniform-disk chord. Not a Euclidean
pixel-overlap renderer, continuous filtered backprojection (FBP), arbitrary
angles, medical/clinical interpretation, CT scanner or full inverse imaging
lab. Euclidean FBP, arbitrary partial-angle inversion and resolution
studies remain later work. No UI/Pages deployment.

[JavaScript](../js/analysis/finite-radon.js),
[Python](../python/finite_radon.py), [Rust](../rust/finite_radon.rs),
[Julia](../julia/finite_radon.jl), [Wolfram](../wolfram/FiniteRadon.wl),
[Lean](../lean/FiniteRadon.lean).

## Modular prime-grid model

Let p∈{2,3,5,7}, with coordinates x,y in {0,…,p−1} and flatten pixel
index i=y*p+x (row-major). Direction m=0,…,p−1 labels modular lines
y−m*x=b mod p; direction m=p is vertical x=b. Every ray includes p
points with weight 1. Lines wrap periodically; these are not geometric
Euclidean straight-through square image rays. Direction labels are not
equally spaced physical angles. Signed integer pixel values are allowed.

`radonForward(p,image,directions)` accepts p² exact integer pixels
between −10⁴ and 10⁴ and a nonempty list of distinct directions in
0…p. Returns one p-bin projection row per requested direction,
in the caller's ordering. Each bin is the sum of matching pixels.
`radonAdjoint(p,rays,directions)` accepts the same direction ordering
and one p-bin row per direction, each ray integer within ±10⁶.
Adjoint at a pixel is the sum of its matching bin from each direction
(no averaging or geometric weights). For real finite arrays,
⟨A f,g⟩=⟨f,Aᵀg⟩ exactly, even for a subset. This backprojection is
not FBP; the algebraic inversion below exploits the finite geometry.

The example p=3, image [1,2,3,4,5,6,7,8,9], directions [0,1,2,3] yields
[[6,15,24],[15,15,15],[15,15,15],[12,15,18]]. A single horizontal
projection cannot distinguish impulses at adjacent x coordinates on
the same row: limited directions lose information. Missing directions
are allowed for forward/adjoint, but full reconstruction rejects
missing or additional rows, not silently padding them.

## Exact finite Fourier slice correspondence

Using the unnormalised DFT convention exp(−2πi exponent/p), projection
direction m and frequency k∈0…p−1 give image frequency (−km,k) modulo p;
vertical direction gives (k,0). In `radonSlice(p,image,direction,k)`
we return this exact modular frequency plus two p-element integer
coefficient vectors `projectionBuckets` and `imageBuckets`, where
coefficient b multiplies the p-th root of unity exp(−2πi b/p).
The first groups by k times the ray bin; the second directly groups
pixel phases. The coefficient vectors must agree exactly, not just
after evaluating complex exponentials. To obtain a normalised 1D/2D
DFT compare the appropriate normalisation factors separately.
No dependency on the radix-2 FFT or other unmerged drafts: p is not
generally a power of two and the exact coefficient representation is a
different reference. This proves the finite modular analogue, not the
continuous Euclidean Fourier slice theorem.

## All-directions exact/ridge reconstruction

For every ordered pair of distinct pixels there is exactly one shared
modular ray, and each pixel belongs to p+1 rays. Unlike Euclidean FBP,
this gives a simple exact Gram matrix AᵀA=pI+J (J all-ones N×N, N=p²).
`radonReconstruct(p,rays,ridge=0)` accepts all p+1 rows in **canonical
direction order [0,…,p]**, each p bins ±10⁶, and integer λ=ridge in
0…100. With b=Aᵀy, a=p+λ, T=Σ bᵢ, returns

```
numeratorsᵢ=(a+N)bᵢ−T,
denominator=a(a+N)>0,
x̂ᵢ=numeratorsᵢ/denominator.
```

These solve (AᵀA+λI)x̂=Aᵀy, uniquely because a>0. The returned
`normalResidual` is the actual integer verification of the
scaled normal equation a*numeratorᵢ+Σnumerators−denominator*bᵢ.
`backprojection` is b. The solution may be fractional or negative;
no clipping or clinical meaning. For exact consistent full data and
λ=0, reconstruction is exact. For noisy/inconsistent data λ=0
returns the least squares solution (not necessarily exact input
projections); λ>0 minimises ||Ax−y||²+λ||x||² and imposes bias.
In consistent data the mean-zero component is multiplied by
p/(p+λ), the constant component by (p+N)/(p+N+λ).
No arbitrary-angle or limited-angle inverse and no spatial regulariser
is claimed.

A scoped error bound for full unregularised reconstruction: if every
ray measurement has additive error magnitude ≤δ, the selected p+1
errors through one pixel sum to S, and unselected p²−1 errors sum
to U. The pixel error is (pS−U)/(p(p+1)). Therefore
|x̂ᵢ−xᵢ|≤(2p−1)δ/p for every pixel. This is tight: all selected
errors +δ and unselected −δ attain it. It is a finite deterministic
sup norm bound, not a claim about Euclidean FBP noise or regularised
inversion error for arbitrary data.

Arithmetic is safe: forward output magnitude ≤7×10⁴,
backprojection ≤8×10⁶, totalBack ≤49×8×10⁶. a≤107,
a+N≤156, denominator≤16692; numerator magnitudes ≤1.64×10⁹
and residual intermediate magnitudes <4×10¹¹, within safe exact
binary64 integers and i64. Julia validates signed/unsigned types
before integer conversion; booleans, malformed shapes and duplicate
directions are rejected. No floating arithmetic except the disk chord.

## Uniform Euclidean disk reference

`radonDisk(radius,offset,scale)` gives the physical line integral of
a unit-density disk of radius R=radius/scale at signed normal offset
s=offset/scale. The radius and scale are positive integers ≤10000,
offset integer ±10000. A chord is 2√(R²−s²) inside the disk, zero
at tangency or outside. `chordSquared` is an exact unreduced rational
[numerator,denominator]: 4(radius−|offset|)(radius+|offset|)/scale²
inside, or zero otherwise. `chord` is the only rounded floating result,
evaluated as 2√product/scale to avoid subtracting nearly equal rounded
squares. This separate analytical reference does not claim that the
modular grid approximates an isotropic Euclidean disk.

## Evidence and limits

The independent [SymPy reference](../symbolic/finite_radon.py) enumerates
each line by parametrisation to construct exact incidence matrices,
checks AᵀA=pI+J for all supported p, compares projection and adjoint
by matrix multiplication, full normal-equation inversion using exact
matrix inverses (not the target formula), and exact polynomial phase
coefficients modulo z^p−1 for every supported direction/frequency.
68 forward/adjoint cases, 104 slices, 340 full ridge solves
(68 noisy unregularised checks), 56 disk comparisons, four tight
noise examples; 156 portable fixtures. Includes limited-direction
nullspace examples, signed/zero/impulse/maximum synthetic fields,
arbitrary inconsistent rays, exact and noisy images, tangency and
near-boundary disk inputs. Tests require the exact corpus count and
cannot pass silently with empty fixtures.

Lean establishes finite dot/adjoint identity, actual modular ray
overlap and slice phase identities on supported primes by kernel
evaluation, coefficient bucket correspondence, exact full normal
operator pI+J, normal-equation reconstruction certificate and
noiseless inverse, conditional deterministic noise bound and disk
chord squared identity. No arbitrary-prime theorem, convergence
to continuous Radon/FBP, or floating sqrt accuracy certificate.
The disk numeric fixture tolerance is 2×10⁻¹⁴ times the reference
chord magnitude (nonzero), zero exactly. GPU/SIMD not applicable
to this tiny (≤49 pixels) exact algebraic reference; no acceleration
claim. Wolfram source fixture runner uses ReportSucceeded; actual
runtime unavailable.

### Executed checks

* `npm test`: 72 passed (2 new).
* `python -m unittest discover -s tests -p 'test_*.py'`: 35 passed (2 new).
* `rustc --test rust/<module>.rs` for every standalone module, default
  and explicit 2021 editions: 30 tests passed per edition.
* Julia 1.11.7 all `tests/*.jl`: 595 assertions (240 new).
* Lean 4.36.0 all modules compile; 35 new theorem axiom reports, only
  standard propext/Classical.choice/Quot.sound or none, no sorryAx.
  Geometry and phase enumeration checks are kernel decisions with no
  additional axioms. The interrupted audit was rerun on identical source.
* `python symbolic/finite_radon.py` independent exact and analytic
  checks passed. Wolfram source only, delimiter structure checked.
