# Exact sl₂ representations and Clifford spin algebra

Partial coordinated backend for #59 (Lie algebras and representations) and #62 (Clifford/spinors/geometric algebra). A common exact spin-algebra reference, complementary to #108 finite groups, #121 general tensor contractions, and #125 gauge holonomy. No unmerged APIs. Not arbitrary Lie groups, SU(3), Lorentz/Poincaré representations, general matrix exponentials, continuous rotations/rotors or arbitrary spinors. No UI or production Pages.

## Polynomial highest-weight representation

`sl2Representation(m)` accepts an **integer** highest weight m=0..12, corresponding to spin j=m/2. In the unnormalized homogeneous polynomial basis e_k=x^(m−k)y^k, k=0..m:

```
H e_k = (m−2k)e_k
E e_k = k e_(k−1)
F e_k = (m−k) e_(k+1)
[H,E]=2E, [H,F]=−2F, [E,F]=H.
```

Return highestWeight, dimension=m+1, weights (H diagonal), raising and lowering (column coefficient arrays, targets k−1 and k+1 respectively; coefficient zero at their out-of-range boundary), metricDiagonal (exact rational string 1/binomial(m,k)), commutatorDiagonal (EF−FE), and casimirDiagonal for H²+2(EF+FE)=m(m+2)I. These are sparse generator descriptions, not dense matrices. The positive Gram metric makes E and F adjoint to one another: k g_(k−1)=(m−k+1)g_k. Physical angular momentum in units ℏ=1 uses Jz=H/2, J+=E, J−=F, Jx=(E+F)/2 and Jy=(E−F)/(2i), with J²=Casimir/4=j(j+1). Conversion to the usual orthonormal basis involves square roots and is outside this exact integer/rational kernel. For m=1 one gets the fundamental spin-1/2 weights +1,−1 in H; for m=0 the trivial one-dimensional rep.

## Explicit tensor-product decomposition

`sl2TensorDecomposition(m,n)` accepts integers 0..6. Tensor basis e_i⊗e_j has zero-based flat index i(n+1)+j, i=0..m,j=0..n. The actual coproduct action E=E_m⊗I+I⊗E_n and similarly F,H acts directly on this basis. For each k=0..min(m,n), highest weight L=m+n−2k, choose a highest vector

```
v_k = Σ_(i=0)^k (−1)^i binomial(k,i) e_i ⊗ e_(k−i).
```

The adjacent terms in E v_k cancel. Lowering tower w_r=F^r v_k for r=0..L is generated exactly, **not normalized Clebsch–Gordan coefficients**. Each summand contains highestWeight, casimir=L(L+2), tower (a list of sparse vectors, each list of [flatIndex, integerCoefficient] in ascending index order; the first is the highest vector). Return dimension=(m+1)(n+1) and summands in descending highest weight. Runtime checks every vector is nonzero, has H weight L−2r, E w_r=r(L−r+1)w_(r−1) with zero when r=0, and F w_L=0. Tower count is L+1 and sum of counts equals the tensor dimension. Distinct nonnegative L give distinct Casimir eigenvalues; the independent oracle verifies the assembled full basis has exact full rank, explicitly checks every Casimir eigenvector and computes highest-weight vectors by an independent exact nullspace, rather than just mirroring coefficient recurrence.

For two spin-1/2 representations m=n=1 the two towers have highest weights 2 and 0 (spin-1 triplet and spin-0 singlet); for m=n=0 there is one trivial summand. These are finite polynomial representations of sl₂, related to SU(2) spin with the stated metric, not a general unitary Lie-group exponentiation or character theory.

## Clifford product and Pauli representation

`cliffordProduct(signature,a,b)` accepts explicit nondegenerate diagonal signs ±1, length d=1..4; each operand has exactly 2^d integer coefficients in [-16,16]. Blade mask i encodes increasing generator indices present in its binary bits; scalar mask 0. The convention e_i²=signature_i, e_i e_j=−e_j e_i for i≠j determines the ordered product. Compute result blade mask i XOR j; sign is (−1) to the inversion count (left factor index greater than a right index) times the metric sign for each common bit. Sum signed coefficient products. Reversion of a grade r blade multiplies by (−1)^(r(r−1)/2. Returns product, reverseA/B, reverseProduct, normA=A reverse(A) and normB=B reverse(B) **as full multivectors**; these products need not be scalar (A=1+e₁ in positive signature gives 2+2e₁). Runtime checks reverse(AB)=reverse(B)reverse(A). No implied normalization, arbitrary inverse, rotor, Hodge dual or Lorentz-transform routine.

For signature [1,1,1] only, also return pauliRepresentation of left, right, product and independent matrixProduct. Map e₁,e₂,e₃ to the conventional σx,σy,σz matrices; build ordered blade matrix by multiplying in increasing bit order. Values are 2×2 matrices flattened row-major, exact complex entries [real,imag] using Gaussian integer arithmetic. This realizes Cl(3,0) as M₂(C) over the reals; independent oracle checks real-basis rank 8, exact product homomorphism, and reversion corresponding to Hermitian adjoint for real coefficients. Other signatures return null (not silently mapped with wrong signs). Runtime compares P(AB) with P(A)P(B). E.g. e₁e₂ maps to iσz and e₂e₁ to −iσz; negative-signature e₁²=−1. Pauli generators are the spin-1/2 matrix bridge, not a claim all Clifford multivectors represent normalized spin states.

## Limits and exactness

JavaScript exports from the algebra package; Python/Rust/Julia use snake_case, Wolfram PascalCase. Named result fields preserve the conventions above; Rust provides typed structs. Inputs must be integers in bounds, Boolean or noninteger inputs rejected, Julia checks types and ranges before converting Int64 (including narrow/unsigned/BigInt and typemin). Python/Wolfram use unbounded integers; JL/Rust use signed i64. JS safe integers exact within caps: binomial ≤924 (multiplicative recurrence intermediate ≤12·924), highest vector ℓ₁ ≤2^k≤64. Each lower application to a vector of fixed total index k+r has nonnegative column-sum m+n−k−r≤12. Thus ℓ₁ of every tower ≤64·12! =30,656,102,400 (<2³⁵); multiplying by E or the maximum ladder factor ≤42 stays <2⁴¹. Clifford output coefficient ≤16·16²=4096, all bilinear sums, reversion and Pauli mapping/matrix products far below 2⁵³. No floating tolerance, overflow, GPU/SIMD or performance claim in these tiny reference workloads; later batching needs actual parity, benchmarks and fallback. Returned coefficients may exceed the input bound, so no unrestricted closure API for repeated multivector products.

## Independent and formal evidence

`symbolic/sl2_clifford.py` derives matrix generators by differentiating homogeneous polynomials, checks Lie brackets, Casimir and Gram adjoint, extracts tensor highest vectors by exact SymPy matrix nullspace and checks complete basis rank for all admissible m,n. Independently reduces ordered Clifford generator words using adjacent rewriting instead of bit-parity formula, verifies every allowed signature's generators, checks all 4,680 blade pairs and 69,904 associative triples, and verifies Pauli real-basis rank, exact complex product and reversion-adjoint. Shared 122 fixtures are 13 representation cases, all 49 tensor pairs, 60 Clifford/Pauli cases including mixed signatures, sparse blade signs, zeros and maximal coefficients. Runtime suites replay full outputs and guards. Wolfram exact source includes scoped Catch/Throw for loop errors and success-true-only ReportSucceeded runner; runtime unavailable.

Lean formalizes exact single-rep generator/weight/commutator/Casimir, binomial and Gram recurrence, signed highest-vector cancellation, actual tensor raise/lower/H action on zero-extended lattice, support, highest seed, tower weight/raising/nonzero and decomposition dimension count. Clifford proof models actual inversion/signature parity, bilinearity over XOR and cocycle giving associative signed blade products; finite multivector coefficient sum is bilinear. Pauli proof uses actual Gaussian-integer matrix multiplication, kernel-decides every 8×8 Euclidean blade pair and reversion-adjoint on every blade. These are exact component and certificate proofs, not a complete theorem that every implementation loop is verified, all representation decomposition theory, arbitrary Clifford spinors, or general unitary integration. Independence and full rank validated by separate exact oracle.

Reproduction commands from repository root:

```sh
python3 -B symbolic/sl2_clifford.py
npm test
python3 -B -m unittest discover -s tests -p 'test_*.py'
rustc --test rust/sl2_clifford.rs -o /tmp/mathkit-spin-tests
/tmp/mathkit-spin-tests
rustc --edition=2021 --test rust/sl2_clifford.rs -o /tmp/mathkit-spin-tests-2021
/tmp/mathkit-spin-tests-2021
julia --startup-file=no tests/sl2_clifford.jl
lean lean/Sl2Clifford.lean
# Only with a licensed Wolfram runtime:
wolframscript -file tests/sl2_clifford.wl
```

Complete local JS, Python, both Rust editions, and Julia tests were executed. Hosted exact-head CI is a separate gate.

Observed local validation: JS72, Python35, Rust30 per edition (default and explicit 2021, 60 executions), Julia523 (168 new). All nine Lean files compiled; 40 new named theorems checked with `#print axioms` (standard axioms only, no sorryAx). The finite Pauli certificates use kernel `decide` on integer matrix entries, not an external computation axiom. Wolfram source and test runner were not executed.
