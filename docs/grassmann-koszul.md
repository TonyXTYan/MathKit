# Exact Grassmann algebra and Koszul chain references

Partial coordinated backend for #64 (category/homological algebra) and #97 (graded algebra/supergeometry). This is a bounded common graded exterior algebra, its Koszul contraction chain complex over Q, and a composable class of monomial-generator chain maps. It is distinct from the nondegenerate Clifford product (#127), differential forms (#124), simplicial F₂ homology (#126) and generic matrix RREF (#101). No unmerged imports, arbitrary category theorem, general supermanifold, UI or production Pages.

## Exterior algebra, graded commutator and Berezin coefficient

`grassmannAlgebra(covector,left,right)` has d=1..4 Grassmann variables θ₀,...,θ_(d−1); covector v and both operand coefficient vectors are bounded integers [-16,16] and operands have length 2^d. Each component uses its numeric blade-mask index m, scalar index 0, increasing generator order. θ_i²=0 and θ_i θ_j=−θ_j θ_i for i≠j. This is an exterior algebra with integer coefficients (equivalently the integral-coefficient slice of the rational algebra), **not** a Clifford signature with generator squares ±1. For overlapping masks product is zero; otherwise the union mask has sign (−1)^(number of inversions between left and right generator orders). There is no implicit cyclic or geometric coordinate meaning.

For degree r=popcount(mask), parity is r mod 2. Return product, gradedSwapped (the sum of (-1)^(rs) B_s A_r across all homogeneous components of A,B), gradedCommutator=product−gradedSwapped (zero in Grassmann algebra). This works for mixed-parity inputs by bilinear graded-component extension, not a single sign assigned to a nonhomogeneous vector.

The left contraction differential of degree −1 is δ_v(θ_i1 ... θ_ik)=Σ_j (−1)^(j−1) v_(i_j) θ_i1 ... omit θ_i_j ... θ_ik. Return dLeft,dRight,dProduct, leibnizRhs=(δA)B+parity(A)δB, dSquaredLeft/dSquaredRight. Runtime checks equality of graded Leibniz terms and δ²=0, exact (no tolerance). Berezin array contains the top coefficient of A,B,AB,δA,δB in that order. We choose the sequential integration orientation with coefficient of θ₀θ₁...θ_(d−1) equal to the Berezin integral; other orderings may change sign. The top coefficient of every contraction is zero. This is coefficient extraction, not arbitrary odd-coordinate substitutions, Berezinian/superdeterminants or analytic integration.

Examples: θ₀θ₁ has positive top coefficient in d=2, reversing the order gives minus; θ₀²=0. With v=[1,2], δ(θ₀θ₁)=θ₁−2θ₀. Returned coefficients may exceed input bounds, so no unrestricted closed algebra API for iterative products.

## Explicit Koszul chain complex over Q

`koszulComplex(v)` gives grades[k] (increasing numeric masks with popcount k), dimensions[k]=binomial(d,k), sparse differential columns, ranks[k] of δ_k:Λ^k→Λ^(k−1), betti[k], exact and Euler sum. Degree index k runs 0..d, with δ₀=δ_(d+1)=0. Each differential[k][column] lists [targetMask, signedIntegerCoefficient], sorted ascending target mask (not row number; use the corresponding grade list for row position). Empty columns are zero. The runtime checks δ²=0 on every blade.

If v=0 every differential is zero, ranks all zero, Betti equal dimensions, no pivot or homotopy (null). Otherwise choose the first index p with v_p≠0, return pivot (zero-based variable index), homotopyScale=v_p and homotopyNumerators[k][column]=the sparse column of left multiplication θ_p∧:Λ^k→Λ^(k+1), including empty top-grade columns. The actual contracting homotopy is h=(θ_p∧)/v_p and every blade satisfies δh+hδ=I, checked as integer-scaled equality δ(θ_p∧)+(θ_p∧)δ=v_p I. Consequently the complex is exact over **Q** (and characteristic-zero fields where v_p invertible). This does **not** assert exactness over Z if v_p is a nonunit. The returned homotopy denominator is signed, and numerator signs preserve the specified orientation.

Explicit ranks for nonzero v: rank δ_k=binomial(d−1,k−1) for k≥1, rank δ₀=0. This is not a general RREF solver. The columns indexed by masks containing p project onto independent complementary target masks with coefficients ±v_p, giving the lower rank bound. Exactness via the homotopy gives rank δ_k+rank δ_(k+1)=dim Λ^k, yielding the formula inductively. All Betti vanish; Euler is zero (d≥1). For v=[0,-2], the signed homotopyScale=-2 and homotopy numerator inserts θ₁. For zero v in d=2 the Betti vector is [1,2,1].

## Composable monomial-generator chain maps

`koszulChainComposition(source,middle,target,first,second)` takes three covectors v,w,u of the same d and two d-item generator-map arrays, with item [targetIndex, multiplier] for source variable i. Indices 0..d−1 and integer multipliers -4..4. Arrows may repeat target variables and may send generators to zero, so they are not necessarily invertible permutations. An arrow f sends θ_i→a_i θ_(p_i) and acts multiplicatively; repeated target variables kill the corresponding exterior blade. Scalar blade always maps to scalar with coefficient 1. For f:(Λ,δ_v)→(Λ,δ_w), exact compatibility requires v_i=a_i w_(p_i). Likewise for g with middle and target. Incompatible maps are rejected, not silently projected.

Return firstBladeMap, secondBladeMap, compositeGenerators (g∘f maps i to [target index, product of signed multipliers]), compositeBladeMap built directly from those generators, sequentialBladeMap evaluated as g(f(blade)), and commuting=true after exact validation. All blade maps are arrays indexed by source mask, with [targetMask, signedIntegerCoefficient], canonical zero [0,0]. Zero generator images preserve their declared target-index metadata in compositeGenerators but zero *blade* images are canonical. The runtime checks chain maps δ_w f=fδ_v, δ_u g=gδ_w, δ_u(gf)=(gf)δ_v and direct vs sequential equality for every basis blade. This is a restricted finite linear category-style composition and commuting-square witness, not a generic category/functor/naturality theorem checker or arbitrary exterior-power matrix backend. Any compatible integer monomial arrows are valid over Q; composition multipliers can reach ±16 (outside direct-input arrow bounds).

## Exact bounds and evidence

JS exports the algebra package; Python/Rust/Julia snake_case; Wolfram PascalCase. Named fields are consistent (typed Rust results); zero-based mask and pivot conventions apply in every language. Shape/integer checks reject Boolean, fractional, unsafe or oversized values before arithmetic, including Julia signed/unsigned/narrow/BigInt guards. d≤4 implies at most 16 basis blades. Product coefficient magnitudes are conservatively ≤16·16²=4096; derivative coefficients ≤4·16·16=1024, dProduct ≤4·16·4096=262144, graded-Leibniz right side ≤2·16·1024·16=524288. Monomial image coefficient ≤4⁴=256 for one arrow and ≤16⁴=65536 for two, exact map/differential sums well below JS 2⁵³ and signed i64. No numeric tolerance or GPU/SIMD claim: these are tiny exact reference kernels, not measured large sparse-linear-algebra workloads. Future batch acceleration needs parity, actual benchmark and fallback.

`symbolic/grassmann_koszul.py` independently performs exterior word insertion and deletion, compares all 340 bounded basis pairs and 4,680 associative triples, and 346 contraction/creation basis-index pairs including anticommutation and pivot identity. It independently constructs rational SymPy differential matrices, ranks and homotopies, and monomial exterior-power maps from determinant minors (not the runtime insertion algorithm), checking actual commuting-square and composite matrices. Shared exact fixtures: 40 graded algebra, 40 Koszul complex, 40 composition cases including zero/nonzero signed pivot, nilpotence and orientation, collapsing/repeated target/zero arrows, and maximum coefficients. All executable language suites test full outputs and guards.

Lean models actual inversion sign parity and its XOR bilinearity/cocycle, signed zero-overlap exterior blade product, exact finite basis associativity/square-zero/graded commutation, contraction square/anticommutation, contraction/creation anticommutator, graded Leibniz and top coefficient of bounded contraction by kernel-decision on the full supported mask range. Weighted contraction², homotopy and Leibniz identities hold for arbitrary integral covector coefficients, with shorter d by zero-extension. Pivot-projection and finite basis rank-count relation, plus rational scaled homotopy exactness identity, justify the explicit rank certificate. Actual monomial blade-map model and per-basis finite sum checker prove the correspondence between checked basis maps and arbitrary linear combinations; this is not a complete verified algorithm for every outer runtime loop or arbitrary chain complexes. Independent exact SymPy ranks and matrix identities cover the bounded runtime. Wolfram source uses tagged Catch/Throw in loops and a success-true-only ReportSucceeded test runner; runtime unavailable, no execution claim.

Reproduction commands (toolchains on PATH):

```sh
python3 -B symbolic/grassmann_koszul.py
npm test
python3 -B -m unittest discover -s tests -p 'test_*.py'
rustc --test rust/grassmann_koszul.rs -o /tmp/mathkit-koszul-tests
/tmp/mathkit-koszul-tests
rustc --edition=2021 --test rust/grassmann_koszul.rs -o /tmp/mathkit-koszul-tests-2021
/tmp/mathkit-koszul-tests-2021
julia --startup-file=no tests/grassmann_koszul.jl
lean lean/GrassmannKoszul.lean
# Only with a licensed Wolfram runtime:
wolframscript -file tests/grassmann_koszul.wl
```

Observed local validation: JS72, Python35, Rust30 per edition (60 executions), Julia515 (160 new). Hosted exact-head CI separate. No general category/supergeometry, arbitrary short/exact sequence or resolution, graded Lie/supermatrix, persistence, or physical superfield theory claim.

Lean evidence: all nine repository Lean files compiled; 32 new named theorems checked via `#print axioms`, using only standard Lean axioms (no sorryAx or native computation axiom). Finite basis, rank-count and contraction identities were checked by kernel reduction over the declared mask/index ranges. Wolfram test source is unexecuted.
