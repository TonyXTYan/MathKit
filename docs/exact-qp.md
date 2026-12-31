# Exact bounded convex box and simplex quadratic programs

Partial #76/#30, exact #101 RREF dependency at
`b9f3d299f53ef4ef19eb93ce4bfd433f268a0770` (`dot/exact-linear-systems`).
Land/review dependency then retarget and rerun aggregate integration; union
numerical-analysis barrel and subject-map additions. No other unmerged
imports. Distinct from #135 max-flow, #104 polynomial jets, #147 AD and
#142 unconstrained least squares. No production UI or general nonlinear
solver/optimal control/scalability claim.

## Exact input and objective

Minimize F(x)=1/2 xᵀQx+bᵀx. Q is n×n symmetric integer, n=1..5, entries
in −16..16; b in −64..64. Require positive exact Gershgorin row margin
γ=min_i(Qii−Σ_{j≠i}|Qij|)>0. This suffices for strict positive definiteness,
not a necessary condition: a valid SPD matrix outside this sufficient
domain is rejected, not called indefinite or infeasible. The bound
dᵀQd≥γ||d||² follows by adding the diagonal margin and pair squares
|Qij|(di+sgn(Qij)dj)². No floating arithmetic or numerical condition threshold.

- Box lo,hi integer from −8..8, same shape. Reversed bound yields explicit
  infeasible status and first offending zero-based index. Fixed bounds
  lo=hi allowed.
- Simplex x≥0, Σx=mass with integer mass from −16..16. Negative mass is
  infeasible (exact contradiction), zero mass unique x=0 and a nonunique
  multiplier. Malformed/out-of-scope data instead reject.
- `certificateValid:true` on an infeasible result means the exact feasible-set
  contradiction was checked, not that a minimizer exists. On optimal result
  it means all exact primal/dual/stationarity checks pass.

Public `boxQuadraticCertificate` and `simplexQuadraticCertificate` accept
candidate rational **canonical strings** (e.g. "-1/3", "0", "4"), never
machine numbers; malformed or noncanonical strings ("2/4", "-0") reject.
Candidate coordinate magnitude ≤64, optional simplex multiplier magnitude
≤10,000, individual numerator ≤10¹³ in magnitude, denominator≤10⁹,
combined denominator LCM for candidate and supplied multiplier ≤10⁹.
These conservative shared caps precede exact arithmetic; within shape and
magnitude, a feasible-but-nonoptimal or infeasible candidate returns
`certificateValid:false`, never a false pass. Letting λ be omitted derives
it from the first positive coordinate or, if none, −min gradient. Rust
uses checked rational arithmetic with cross-cancellation, no unchecked i128
large products. Internal exact linear solves stay within #101 dimension≤6
and coefficient/RHS limits: box RHS ≤64+4×16×8=576 (even without using
strict margin), simplex bordered system n+1≤6 and RHS≤64/16; determinants
and normalized denominators are well inside the shared rational cap for this
strict diagonal domain.

## Active-set enumeration and KKT signs

Box: enumerate free/lower/upper for movable coordinates in deterministic
base-3 order, lowest coordinate least-significant digit, fixed coordinates
do not contribute a digit. Solve free equations Q_FF x_F =
−b_F−Q_FA x_A using inherited exact RREF; require unique solution. Check
g=Qx+b, primal bounds, μL,μU≥0, g−μL+μU=0, μL_i(x_i−lo_i)=0,
μU_i(hi_i−x_i)=0. Multipliers determined by active-bound gradient sign:
at lower use max(g,0), at upper use max(−g,0), at fixed allow both but
choose this deterministic split. Stop on first exact KKT match. Enumerated
`searchPattern` may label a zero-gradient boundary free; `activeState`
reports geometric boundary/fixed/free from exact final values.

Simplex: for positive mass enumerate nonempty candidate supports by ascending
bitmask. Solve actual bordered free system [Q_FF,1;1ᵀ,0][x_F,λ]=[−b_F,mass],
outside support x=0. Check x≥0, sum=mass, μ=g+λ≥0 and μ_i x_i=0.
Multiplier convention uses Lagrangian F+λ(Σx−mass)−μᵀx.
Search support may contain a zero at a degenerate boundary; `activeState`
reports actual positive/zero (negative only in an infeasible public candidate).
For mass=0, x=0, choose λ=−min_i b_i (smallest admissible), μ=b+λ; no
linear solve, one trivial candidate. Public check may also accept other
valid multipliers. Exact objective, quadratic and linear energies, x, g,
multipliers, margin and search counts returned as strings/integers. Distinct
search patterns do not imply distinct minimizers.

For any feasible y, exact KKT yields g(x)·(y−x)≥0. Exact symmetric objective
expansion F(y)−F(x)=g(x)·(y−x)+1/2 (y−x)ᵀQ(y−x) proves global minimum
and uniqueness for positive definite Q. No claim of general nonconvex KKT
sufficiency. Feasible compact box/simplex has a unique optimum under these
hypotheses, active-set enumeration includes it. Search ≤3^n (box) or
2^n−1 (positive simplex), each candidate requires at most one O(n³) exact
linear solve, plus certificate; exact bit costs separate. Tiny scalar
reference, not an iterative/scalable solver or device acceleration benchmark.

## Reproduction and proof scope

JS `js/numerical-analysis/exact-qp.js`, Python `python.exact_qp`, Rust
`rust/exact_qp.rs` (default standalone and 2021), Julia
`julia/exact_qp.jl` (matrix inputs, checked scalar integer conversion),
Wolfram `wolfram/ExactQP.wl` source runner uses ReportSucceeded. Two
shared fixture files: `python symbolic/exact_qp.py` independently uses
SymPy rational inverse/equality solve and all-face enumeration, exact
gradient/dual/objective checks and SciPy constrained-objective comparison;
default read-only verification, `--write` regenerates. 61 cases cover
n1..5, fixed/reversed bounds, zero/negative mass, active-degenerate,
signed off-diagonal, near margin and cap, and replay/forged candidate tests.
Wolfram runtime absent/unrun, no GPU/SIMD speed or supported hardware claim.

Lean `lean/ExactQP.lean`: actual finite indexed gradient/objective/sum
algorithm, symmetry and exact quadratic expansion, Boolean box/simplex KKT
checkers iff exact predicates, variational inequality, conditional global
minimum and uniqueness under explicit positive-form premise, exact
Gershgorin pair-square identities and strict positivity given the full
finite square-decomposition identity, pattern counts and kernel-checked
examples. The pair identity is proved; the general indexed decomposition
identity from an arbitrary supplied matrix is an explicit hypothesis of the
square certificate theorem, not falsely asserted to have been fully
formalized. No arbitrary parser/active-set completeness mechanization or
general numerical/FP theorem.
