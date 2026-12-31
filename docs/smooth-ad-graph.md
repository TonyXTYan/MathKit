# Smooth real expression graph: first and second directional AD

Partial #28/#30/#74 backend depth. Independent main-based numeric API, no unmerged production import. #116 is an exact integer polynomial DAG and interval enclosure (last-output APIs); #99 polynomial jets and #104 exact multivariate calculus remain distinct. Compare small polynomial examples against immutable #116 in scratch; no duplicated exact arithmetic or interval/RREF solver. No arbitrary expression text evaluation, implicit solver differentiation, UI, or Pages.

## API
JS smoothGraph(nodes, inputs, outputs, direction, weights) from numerical-analysis; Python, Rust, Julia smooth_graph; Wolfram SmoothGraph. Node triple [opcode,a,b]; **zero-based** variable and node indices, earlier nodes only. 1–128 nodes, 1–16 real variables, 1–16 output occurrences, matched direction and weight lengths. Repeated output indices and shared or repeated input nodes are allowed. All nodes validated/evaluated, including unreachable ones. Acyclic by construction, no strings/program execution, recursion through user input, side effects, or custom operators.

| op | meaning | a | b |
|--:|---|---|---|
| 0 | real constant | value | 0 |
| 1 | input | variable index | 0 |
| 2/3/4 | + / - / × | earlier node | earlier node |
| 5 | negation | earlier node | 0 |
| 6 | division | earlier numerator | earlier denominator |
| 7/8 | sin / cos | earlier node (radians) | 0 |
| 9 | exp | earlier node | 0 |
| 10/11 | log / sqrt | earlier node, strictly positive | 0 |
| 12 | integer power | earlier base | exponent -8..8 |

Power zero is the constant 1 including zero base, negative exponents require nonzero. Sqrt at zero is rejected as nondifferentiable even if some composite has a derivative. No general abs/min/max, branching, noninteger power, complex operations, or arbitrary solver differentiation. Inputs converted to binary64 with finite/range/type checks (JS numeric integers, Rust typed f64 row and usize outputs with exact integer validation, Python/Julia/Wolfram typed discrete integer fields). Trig argument magnitude <=2^20, exp <=230 absolute. All computed nonzero accepted scalars/intermediates have magnitude 1e-250..1e100, zero allowed. Division by zero, underflow including a nonzero product rounded to zero, overflow, and out-of-range local derivative/term throw/refuse. This is conservative: an oversized intermediate product is rejected even if later cancellation would give a small result or its direction is unused. It does not certify relative accuracy under catastrophic cancellation. Node primals are sequential rounded evaluations; e.g. (1e100+1)-1e100 loses 1, unlike exact integer/rational arithmetic. Compensated local/adjoint accumulation handles many summed contributions (e.g., repeated output weights [1e100,1,-1e100]) but does not reconstruct information lost at earlier primal operations or rounded products. Binary64, not exact symbolic differentiation; no interval/FP error enclosure.

Given outputs F(x), direction v and fixed cotangent w, return outputValues F, jvp Jv, directionalSecond per-output vᵀ H_i v; vjp Jᵀw, hvp H_(wᵀF)v, weightedValue wᵀF, weightedDirectionalSecond Σ w_i vᵀH_i v. Per-node trace values, tangent, second, adjoints and tangentAdjoints. Rust snake_case fields. Obtain full Jacobian/Hessian columns by unit directions/weights, not dense matrices always. No optimizer or Hessian symmetry asserted in machine roundoff.

For local f(a,b), store [value,p=f_a,q=f_b,h=f_aa,k=f_ab,l=f_bb] with unary q=k=l=0. Forward recurrence d=p d_a+q d_b, dd=p dd_a+q dd_b+h d_a²+2k d_a d_b+l d_b². Reverse seed each selected output with its weight, add contributions when edges or output indices repeat. Propagate λ_a+=λ_i p, dλ_a+=dλ_i p+λ_i(h d_a+k d_b), corresponding b rule. Input-node contributions scatter to physical variable indices. Each node visited once forward and backward, at most two operand edges and bounded contributions, so O(nodes+inputs+output occurrences) scalar operations and retained trace memory; multiple full columns require multiple calls. No GPU/SIMD gain claim on this small dependent tape; batching independent field samples can be a later optimized path with genuine measurements.

## Formal correspondence
Lean typed finite Tape snoc requires backward Fin operands, finite input indices, conditional local Rule values/derivatives on differentiable domains. applyRule and forward faithfully model the directional recurrence, reverse uses dual cotangent (λ,dλ) coefficients and exact additive scatter; reverse_adjoint proves full dual contraction, including repeated operand updates, and jvp_vjp/hvp_directional_second prove respective scalar duality. Exact polynomial multiplication and quotient derivative identity under nonzero denominator; local derivative rule correctness for sin/cos/log/etc assumed from their mathematical calculus, not formalized real-analysis proof. cost_nodes proves structural node traversal count; no proof of FP accuracy, arbitrary solver derivatives or transcendental correctness. Cross-check real numeric ports with independent SymPy exact-stored binary rational expressions and symbolic Hessians at valid points, high-precision finite differences only smooth interior example. Wolfram source and runner shipped, no runtime available. Keep draft until owner review.
