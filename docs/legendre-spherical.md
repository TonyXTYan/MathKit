# Legendre and spherical harmonics, Gauss–Legendre quadrature

Partial #40/#88, standalone at the verified main revision. Ordinary and associated
Legendre, complex spherical harmonics, and Gaussian quadrature. Distinct from
#107 shifted exact Legendre projection and #111 Hermite/Laguerre; existing
elliptic API untouched. No Bessel/Airy/generalized functions or high-order
recurrence stability claim. No production UI, Pages, merge or promotion.
Union special-functions barrel and subject map with other reviewed drafts
during aggregate integration.

## Ordinary and associated modes

Degree integer l=0..16, azimuthal integer −l≤m≤l. Validate signed, narrow and
unsigned Julia orders before conversion to Int; all scalar numeric values
are finite and within explicit domains. JS number, Rust f64, Python int/float
within domain; Julia/Wolfram accepted wider real values convert to binary64
after range check, refusing a nonzero value disappearing into zero. No complex
x or analytic continuation. Ordinary and associated argument x∈[−1,1].
`legendreCoefficients(l)`: exact ascending numerator coefficients for common
denominator 2^l. Numerator at degree l−2k:
(-1)^k binomial(l,k) binomial(2l−2k,l), zero otherwise. JS BigInt/Rust i128/
Python int/Julia BigInt/WL exact. `legendreJet(l,x)`: P_l(x), first and second
x derivative via the actual three-term recurrence and differentiated product
terms. O(l), two previous jets. P0=1, P1=x.
`associatedLegendre(l,m,x)` includes Condon–Shortley (-1)^m convention
for nonnegative m, P_m^m=product[-(2k−1)s], s=sqrt((1−x)(1+x)).
Then P_{m+1}^m=(2m+1)xP_m^m and three-term upward recurrence. For negative
order P_l^{-m}=(-1)^m (l−m)!/(l+m)! P_l^m (m positive). Returns value and
**polar derivative d/dθ at θ=acos x**, not d/dx; differentiated recurrence
uses dc/dθ=−s, ds/dθ=c. This avoids singular d/dx at endpoints. Factorial
ratio via bounded sequential division. Near a root relative error may be
large; ordinary derivatives and raw associated amplitudes are numeric,
not exact rational or rigorously rounded certificates.

## Normalized complex spherical harmonics

`sphericalHarmonic(l,m,theta,phi)`, θ∈[0,π], φ∈[−2π,2π] radians.
Compute associated recurrence directly from c=cos θ and s=sin θ, rather than
derive s from rounded cos θ near the poles. Normalize
N=sqrt((2l+1)/(4π)*(l−|m|)!/(l+|m|)!). Y_l^m=N P_l^m(cosθ)e^{imφ}
for m≥0. Negative m uses Y_l^{-k}=(-1)^k conjugate(Y_l^k).
Return real/imag pair, theta and phi derivatives (∂φY=i m Y), signed radial
amplitude a, normalization, |Y|² and log |Y|². At poles dθ is a coordinate
direction with φ dependence, not a unique Cartesian direction.

**Angle token convention:** exact binary64 θ=0 or the designated machine π
token are ideal poles, with exact sin=0 and cos=±1. Exact φ tokens kπ/2 for
integer k=−4..4 are ideal cardinal phases; evaluate m k modulo 4 rather than
floating trigonometry. All other angles use trigonometry at the stored
binary64 value. This is an intentional preset convention, not an assertion
machine π equals mathematical π or that adjacent angles share a preset.
For m≠0 and nonpole θ, require sinθ≥2^-60 (conservative supported range).
m=0 allows entire θ domain. Refuse tiny nonzero unsupported angles rather
than silently return a pole. If nonzero amplitude has |Y|² rounding to zero,
return null for |Y|², finite log power. Exact zero amplitude returns |Y|²=0,
log null. Positive subnormal |Y|² can be heavily quantized; prefer logarithmic
diagnostic. No uniform relative error guarantee near a polynomial or phase
zero or subnormal power. Derivatives are actual angular recurrence, not
numerical differences.

## Gauss rule

`gaussLegendre(n)`: order integer n=1..16. Build roots along degrees from
1..n by interlacing sign brackets from previous roots and exact endpoints.
At most 80 bisection iterations per bracket; stop on rounded midpoint
stagnation or exact computed zero, select endpoint with smallest evaluated
absolute residual. Mirror positive nodes and make odd center exactly zero.
Weights 2/((1−r)(1+r)[P'_n(r)]²). Check sorted interior nodes, positive
weights, root residual max≤2e−13, all moment residual max through degree
2n−1≤2e−12, return diagnostics. These are machine-sign brackets and
practical residual checks, **not** outward-rounded root enclosures.
Theoretical degree 2n−1 applies to exact Gauss nodes and weights; finite
numeric test results do not prove exact machine quadrature. Bounded
root construction O(n³) arithmetic times iteration cap; O(n) nodes/weights
storage. Scalar recurrence is small; larger batched angular/field grids
may suit hardware kernels, no SIMD/GPU implementation or speed claim
for this bounded first slice.

## Validation

JS `js/special-functions/legendre-spherical.js` and barrel, Python
`python.legendre_spherical`, Rust `rust/legendre_spherical.rs` default
standalone and 2021, Julia `julia/legendre_spherical.jl`, WL
`wolfram/LegendreSpherical.wl` source runner with true-only ReportSucceeded
exit. Independent exact SymPy polynomial coefficient/derivative and
100-digit mpmath spherical and Gauss oracle plus SciPy roots/weights:
785 shared fixtures, all l,m, poles, near-poles, negative orders, cardinal
angles, tiny and subnormal squared power, all n1..16. Default
`python symbolic/legendre_spherical.py` read-only verification, `--write`
regenerates. Actual n16 Gauss ordinary orthogonality l,k≤15 (256 checks)
and normalized spherical diagonal angular integral all l≤15,m (256 checks)
per executable port. WL runtime absent/unrun; no claim of execution.

Lean `lean/LegendreSpherical.lean`: actual exact rational Legendre jet state,
recurrence and all-degree parity, exact coefficient formula with bounded
coefficientwise recurrence and differential-equation checks (not point
samples), polar product/associated recurrence and m≥2 pole behavior, exact
phase magnitude/orthogonal phi derivative/negative conjugation identities
under exact unit-phase assumptions, exact low-order polynomial orthogonality
moment check (l,m≤6), finite quadrature moment checker iff conditions and
conditional exactness on polynomials, exact one-point rule. Does not claim
a general formal orthogonality/associated normalization theorem, arbitrary
sqrt/trig correctness, exact interlacing on rounded values or floating error
proof.
