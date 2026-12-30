# Exact finite tensor and operator reference

Partial backend for #63, #65 and #84. Finite real matrices, not a general complex quantum simulator. No UI or Pages changes.

## Contract

- Nonempty rectangular rows, dimensions 1–8 and exact integer entries in [-16,16], no Boolean or string coercion. Outputs are row-major nested rows. Outputs may exceed the input bounds and cannot automatically be reused as fresh inputs.
- `exactTensorContract(A,B)` contracts the inner index (matrix product), rejecting incompatible shapes. `exactTensorKronecker` uses paired row/column indices, second factor fastest; maximum shape 64×64.
- `exactOperatorCommutator` requires equal square dimensions; returns AB−BA and both operand traces. The commutator has zero trace.
- `exactBipartiteReduction(A)` models a pure real state with coefficients A and squared norm D=ΣA² (zero state rejected). Returns reduced-state numerators AAᵀ and AᵀA, common denominator D, purity numerator Tr((AAᵀ)²) and denominator D². Both reductions are PSD and have trace one after normalization.
- `exactRealKrausChannel(A,K,s)` accepts 1–8 rectangular integer numerator matrices with common output dimension and input dimension equal to A's row count; 1≤s≤16384 integer. Kraus operators are Kᵢ/√s. Reject unless ΣKᵢᵀKᵢ=sI entrywise. Return completeness, factors Fᵢ=KᵢA, output Gram numerator ΣFᵢFᵢᵀ and denominator sD. This is a real trace-preserving channel on the left reduced density matrix of the supplied pure state. No arbitrary mixed-state API, postselection or complex phases.

Exact bounds: matrix product entries ≤2048, squared norm ≤16384, purity numerator bounded by 64×2048²=268435456, transformed factors ≤2048, output Gram entries ≤8×8×2048²=268435456, denominator ≤16384²=268435456. All intermediate integers below 2^53; JS arithmetic exact here, other ports use bounded integers. Matrix contraction takes O(mkn), Kronecker O(mp nq); Kraus cost bounded by explicit count/dimensions. Scalar CPU reference; GPU/SIMD inappropriate for small bounded exact fixtures and unmeasured.

## Proof correspondence

Lean implements structurally recursive finite sum with Fin indices and exact Rat, matrix contraction, trace, transpose, Gram, commutator, paired-index Kronecker, Kraus Gram and completeness. Kernel checks finite-sum swap/linearity/nonnegativity; contraction associativity and transpose, mixed Kronecker product, PSD Gram quadratic forms, cyclic trace/equal reduced traces, zero commutator trace, Kraus output PSD and trace preservation given exact runtime entrywise completeness. Type-indexed shape safety and termination by structural recursion. Mathematical reference under input bounds, not a proof of JS array validation or compiler execution. General complex/infinite operator algebras, unrestricted tensor networks, Choi matrices, Schmidt/SVD truncation, spectral, entropy/fidelity and hardware acceleration remain future work.

## Verification

Independent SymPy exact fixtures include full density outer-product direct partial trace, Kronecker and matrix products, rectangular replacement and random signed-permutation channels. Run `python3 symbolic/exact_tensors.py`, `npm test`, `python3 -m unittest discover -s tests -p 'test_*.py'`, `rustc --test rust/exact_tensors.rs -o /tmp/exact-tensors && /tmp/exact-tensors`, `julia --startup-file=no tests/exact_tensors.jl`, `lean lean/ExactTensors.lean`. Wolfram source and fixture runner `wolframscript -file tests/exact_tensors.wl` included, runtime unavailable and unrun.
