# Exact reducible finite Markov chains

Part of #38, a **backend partial**. This draft explicitly depends on the exact
linear systems draft #101 (`dot/exact-linear-systems`, reviewed head
`b9f3d299f53ef4ef19eb93ce4bfd433f268a0770`). Land that dependency first;
retarget and rerun integration before any promotion. No production UI. The probability subject/barrel is registered for standalone
CI. During combined integration, union its export with the existing #100
probability barrel and registry (do not overwrite those exports).

## Interface and exact domain

- JS: `js/probability/reducible-markov.js` exports `reducibleMarkov`,
  `absorbingWalk`, `exactMarkovPrefix`.
- Python: `python.reducible_markov` (snake case), Rust:
  `rust/reducible_markov.rs`, Julia: `julia/reducible_markov.jl`
  (`ReducibleMarkov`, Julia matrices), Wolfram: `wolfram/ReducibleMarkov.wl`.
- Square integer weight matrix, 1–6 states, entries 0–16, each row sum
  positive (≤96). Initial nonnegative integer weights with positive sum,
  default uniform for decomposition. Returned states/indices zero based,
  exact canonical rational strings (no machine-number approximation).
- Reject malformed and out-of-domain inputs. Rust rational arithmetic
  cross-cancels and uses checked i128 operations. Finite prefix requires
  1–8 steps, with common row-denominator L=lcm(row sums) and
  initial weight sum × L^steps × steps ≤ 2^110; refusal precedes propagation.
  This conservative shared cap is intentional, not a proof of maximal range.
- `absorbingWalk(states,left,right,start)`: 2–6 states, positive left/right
  weights 1–16, integer start; endpoint self-loops, not reflecting walls.

## Algorithm and certificates

Rows normalize as Pij=Wij/si, si=sum_j Wij. Reflexive Floyd–Warshall computes
reachability, independently matched to deterministic breadth-first path witnesses,
including empty-step self reachability. Mutual reachability yields SCCs ordered
by minimum state index. Closed means no positive outgoing edge outside the class.
For closed classes, BFS depth d yields period gcd of d(u)+1−d(v) over all
positive internal edges. Transient SCC periods are deliberately null. Each
closed class stationary basis vector is positive only on that class and exactly
normalized. Solve for vi=πi/si with integer equations and normalization using
the inherited Gauss–Jordan system, requiring full rank and no kernel.

For transient indices T, solve (diag(s)−W_TT)h_c = sum of weights to closed class c;
boundary values are unit vectors. The same coefficient matrix solves expected
time to *enter any closed class*, with right side s and zero boundary. It is not
the expected time to hit an arbitrary state. Verify exact row mass, harmonic
residual, positivity iff reachable, and time residual. Initial distribution μ
gives class mass α=μH, and stationary mixture Σα_c π_c. Check exact stationarity
and normalization. Solve count is number of closed classes plus number of closed
classes+1 if there are any transient states. Floyd and class solves are bounded
O(n³) and O((C+1)n³) respectively in arithmetic operations; bit costs separate.
No assertion of general arbitrary precision scalability.

## Stationarity is not pointwise convergence

The stationary mixture is the finite-chain Cesàro limiting distribution under
the usual finite stochastic-chain theorem. The flag
`pointwiseConvergenceGuaranteed` is sufficient only: every closed class with
positive absorption mass is aperiodic. False does not prove nonconvergence
(e.g. a balanced initial phase in a period-2 chain). No claim of a general
pointwise convergence rate or full formal Markov convergence theorem.

For S,A,B,C: S→A with probability 1/4 or absorbing C with 3/4; A↔B deterministic.
From S, raw distributions alternate after the first step:
(0,1/4,0,3/4) and (0,0,1/4,3/4). Cesàro limit is (0,1/8,1/8,3/4).
From C, δ_C stays fixed. Change A/B to 1/4 hold+3/4 switch: same limiting mixture,
now ordinary convergence, with total variation distance (1/8)(1/2)^(n−1) for
n≥1. A stationary distribution that stays put need not be where an arbitrary
initial distribution ends up. `exactMarkovPrefix` returns distributions n=0..k
and distinguishes the initial-inclusive mean n=0..k−1 from post-step n=1..k.

## Validation and scope

Independent SymPy reference solves the normalized rational equations rather than
the scaled integer systems, enumerates all simple cycles for period, and uses
exact matrix powers for 65 deterministic fixtures. Default invocation verifies
without writing; `--write` regenerates. JS/Python/Rust/Julia execute shared
fixtures; Rust both standalone default edition and explicit 2021. Wolfram
source runner uses `ReportSucceeded` (runtime unavailable in this environment).
Lean actual finite path-closure algorithm with path-witness soundness, closure
preservation, step/add/scale reference, conditioned harmonic/time equations,
stationary mixtures and mass identities, edge-depth telescoping and kernel-checked
periodic example. No blanket proof of SCC completeness, general convergence,
uniqueness from arbitrary invalid input, or floating arithmetic. Tiny exact
branching kernels are CPU-oriented; SIMD/GPU are not asserted or benchmarked.
