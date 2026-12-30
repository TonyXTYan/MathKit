# Exact graph differentiation and validated interval enclosures

Backend slice for #74 and #75 (both **partial**). This is an inspectable polynomial arithmetic tape; not a source-code interpreter or a general-purpose floating-point AD engine. No UI/Pages changes.

## Public contract

JavaScript exports `exactGraphForward`, `exactGraphReverse`, `exactGraphIntervals`, `exactGraphRootBracket`, `exactGraphIntegralBounds` from `@tonyxtyan/mathkit/numerical-analysis`. The Python, Rust, Julia and Wolfram source names are the corresponding snake/camel case versions; Rust exposes typed result structs and interval arrays. Each graph is 1–128 topologically ordered triples `[op,a,b]` with zero-based references. Output is the last node.

| Opcode | Meaning | Operands |
| --- | --- | --- |
| 0 | exact integer constant | a = constant, b = 0 |
| 1 | input coordinate | a = index (0–15), b = 0 |
| 2 | addition | a,b prior nodes |
| 3 | subtraction | a,b prior nodes |
| 4 | multiplication | a,b prior nodes |
| 5 | negation | a prior node, b = 0 |

The input dimension is 1–16; the root and integral functions require a univariate graph. All externally supplied scalars and computed intermediates are exact integers in [−(2^53−1), 2^53−1]; no coercion from strings or booleans. JS uses BigInt for each checked integer operation and then returns exact safe Numbers; Python uses unbounded ints with bound checks; Rust and Julia use widened i128/Int128 operations; Wolfram uses exact integers (source-only, not executed). The Julia port normalizes validated narrow/unsigned integer values before indexing and arithmetic. Rust uses typed i64 arrays. Rejection on any out-of-range intermediate is intentional, even where cancellation might restore an in-range final result. Forward and reverse sweeps may fail independently on different intermediate gradients/adjoints. No FP outward rounding is claimed; the bound is exact integer arithmetic under explicit domain restrictions.

`forward` returns every node value and gradient, final value and gradient. Its reference recurrence is the product rule (a'b+ab'), add/subtract/negate and unit coordinate seeds. `reverse` performs a primal sweep, sets last adjoint=1, traverses backwards, accumulates contributions at operand nodes and input coordinates (including repeated operand and repeated input nodes). Returns every node value and accumulated adjoint, final value and gradient. Work O(nodes × variables) for full forward trace; reverse O(nodes+variables), including primal sweep. Storage O(nodes × variables) vs O(nodes+variables). These are operation counts for the imperative ports, not benchmarked asymptotic runtime or Lean evaluator memoization.

Intervals use integer lower and upper endpoints to enclose real input coordinates and propagate exact interval addition, subtraction, negation and four-corner multiplication. Intermediate interval bounds are checked, even if the true range is much tighter. Dependency loss is intentional: x−x on [0,1] conservatively gives [−1,1], not [0,0]. Point intervals return the exact polynomial value. There is no arbitrary user code evaluation, division, transcendental or branch-dependent op.

`rootBracket` returns both exact endpoint values, the enclosure, whether an endpoint is zero or the signs differ, and whether the entire enclosure excludes zero. By continuity of polynomial functions and IVT, a sign bracket proves at least one real root in the closed interval; not uniqueness, and false bracket does not prove absence. Exclusion is a separate guaranteed condition. The formal Lean proof is over exact rational interval containment and zero exclusion; extension to real polynomial functions and IVT is stated mathematically, not claimed as a Lean proof.

`integralBounds` takes 2–129 strictly increasing integer partition points and sums exact widths times interval lower/upper bounds. This is a lower/upper rectangle sum enclosure for the real polynomial integral, by pointwise containment and monotonicity of integration; no quadrature error tolerance or convergence guarantee is inferred. Negative-oriented intervals, fractional endpoints, arbitrary precision and outward floating arithmetic are future work.

## Evidence

`symbolic/exact_graph.py` independently constructs symbolic expressions in SymPy, differentiates each node with respect to every coordinate and the final expression with respect to each replaced node (adjoints), verifies exact interval corner bounds and rational sample containment, and checks exact symbolic integrals and endpoint values. Shared TSV has 100 seeded/repeated-operand/dead-node/constant cases; 6,558 rational node probes; 54 exact integral/bracket checks. Regeneration is deterministic (`--write`); checks include range, malformed nodes, invalid references, duplicate operand, zero adjoint, derivative-only overflow, interval multiplication and width overflow. No sampling is presented as a proof.

`lean/ExactGraph.lean` uses Lean 4.36.0 + Std. A typed topological tape restricts references to prior nodes by Fin; polymorphic node evaluator commutes with semantic expansion. The forward proof identifies each dual's primal and formal derivative (with explicit polynomial h² remainder). Reverse contraction proof handles arbitrary cotangent seed via exact pairing and local adjoint bumps, including repeated operands; final one-hot seed yields the same symbolic derivative. Interval arithmetic and full tape containment are proven for rational values; zero exclusion, weighted rectangle scaling and sum containment are proven. Structural termination and node-count theorem are explicit; functional Lean model is a semantic reference, not an optimized runtime nor machine overflow theorem. Ports reject values outside common safe domain and are cross-checked independently.

See `tests/numerical-analysis/exact-graph.test.mjs`, `tests/test_exact_graph.py`, `rust/exact_graph.rs`, `tests/exact_graph.jl`, and `tests/exact_graph.wl`. Wolfram executable absent in this environment: source and fixtures are not an executed claim. GPU/SIMD deferred: this bounded, dependent, exact integer tape is scalar; no verified acceleration or hardware claims.

Remaining #74: vector outputs/JVP/VJP public forms, Hessian, checkpointing and gradients through solvers, wider operation vocabulary and visual graph interaction. Remaining #75: certified rational/floating outward rounding, interval division and transcendental domain guards, refinement/root isolation and integral accuracy, arbitrary precision and explicit numerical conditioning cases. The present certificates do not replace those obligations.

### Executed local gate

On the exact checkout based on `a1914e525d302167e7937f2d822fa919a537513a`, Node 24.24.0 `npm test`: 73/73; Python 3.12.16 `python3 -m unittest discover -s tests -p 'test_*.py'`: 36/36; Rust 1.101.0 `rustc --test rust/<file>.rs` for each file: 31/31 across 9 modules; Julia 1.11.7 `julia --startup-file=no tests/<file>.jl` across all tests: 722/722 (367 new); `python3 symbolic/exact_graph.py` independent SymPy 1.14 fixture checks as above. All nine Lean files compile separately, including the new 30 named theorem axiom audit (no `sorryAx`, no errors/warnings). `git diff --check` passed; Wolfram brackets statically balanced, not runtime tested.

Illustrative single-thread Node CPU timing for a 128-node, 16-variable tape (16 coordinate nodes, remaining nodes alternate bounded products and additions; all inputs 1 or interval [−1,1]): 100 warm-ups and median of five 250-call batches, forward 0.3701 ms, reverse 0.0571 ms, interval 0.0780 ms per call. Includes validation and returned traces; not hardware-comparable or a GPU/SIMD result.
