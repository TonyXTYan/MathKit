# Finite category, functor and universal product checker

Partial original #64 backend. Independent from existing graded/Koszul chain and Smith normal-form homology drafts. No external or unmerged runtime dependency. This is exhaustive finite table verification, not general infinite category theory or a generic diagram inference engine.

## Schema and category law validation

A category is `{objectCount, arrows, identities, composition}` where object indices are 0…objectCount−1, 0–8 objects, 0–32 arrows. Each arrow is a pair [source,target] (parallel arrows allowed). Arrow indices 0…m−1. `identities[o]` is a designated arrow index, or null for a missing identity. `composition[g][f]` is **g∘f** (first f then g), both axes length m; null iff target(f)≠source(g). Rust uses typed Option; Python None, Julia nothing, Wolfram Null. Empty category has zero objects/arrows and empty vectors/table and is valid. Integer inputs checked before conversion, booleans/sparse/malformed/out-of-range rejected. Dedicated invalid shape errors, not logical counterexamples; Wolfram returns $Failed.

`checkFiniteCategory` returns {valid:true,witness:null} or {valid:false,witness:{kind,indices}}. Deterministic law order:
1. objects in index order, identityMissing/identityEndpoint;
2. composition[g][f] in g,f ascending order, compositionMissing/Unexpected/Endpoint;
3. each arrow index, leftIdentity then rightIdentity;
4. composable triples h,g,f ascending, associativity.

Closure checks endpoint correctness, not just presence. Identity and associativity checks then access only defined, validated composites. Witness indices identify the relevant object/arrow(s), and observed unequal composites where available. No random sampling. For m≤32, category checks O(m³) bounded inspections; at most 32³=32768 triples, no performance claim.

## Functor and naturality

`checkFiniteFunctor(C,D,F)`: F={objects,arrows} maps complete source object and arrow index lists into the target. Validate source/target category first (witness prefix source./target.), then map shape; for well-shaped functor check every arrow endpoint, designated identity and every composable pair in order. The naturality checker verifies two functors with same C,D first (leftFunctor./rightFunctor. failure prefix). Components α indexed by C objects, αx:F(x)→G(x); for every arrow f:x→y compare G(f)∘αx with αy∘F(f) exactly. Failure gives first square or endpoint witness. Valid result additionally reports componentwise invertibility: search all target arrows for inverse b with b∘a=id(source a), a∘b=id(target a); all components invertible iff natural isomorphism in these valid finite categories. Return exact inverse arrow list, null for a valid noniso; empty transformation vacuously isomorphic. No generic equivalence/classification/adjunction theorem.

`checkParallelPaths(C,start,left,right)`: arrow lists in chronological order, length≤64, empty path designated identity. Accumulate current composite and target object; noncomposable step, different endpoints, distinct composites produce different witnesses. Success returns equal composite arrow index. Multiple arrows between same endpoints need not be equal.

## Finite universal product property

`checkFiniteProductCone(C,a,b,p,pA,pB)`: projections pA:p→a, pB:p→b must have exact specified endpoints. For every pair f:x→a,g:x→b in arrow-index order with common source x, exhaustively enumerate h:x→p with pA∘h=f and pB∘h=g. Return every unique mediator certificate [x,f,g,h], or first failure [x,f,g,count,...candidateArrowIndices] where count is zero or multiple. No hidden choice of mediator. This checks precisely the universal property of the supplied finite cone, not that arbitrary products exist or that the first attempted candidate is optimal. The proof of uniqueness is by exact finite enumeration.

## Evidence, tests and limits

Independent exact Python oracle from actual category obligations and constructed finite posets, cyclic monoids/groups, S3 permutation category, finite-function category (sets of sizes zero, one, two), invalid tables and unital nonassociative magmas, functors, conjugated natural isomorphisms and nonisos, paths, finite product uniqueness and failure. Cross-port deterministic witness fixtures. Exact Lean first-failure soundness/no-failure iff all obligations, category shape/identities/composition/units/associativity, directed composition functor, naturality square, inverse certificate, finite mediator membership/uniqueness with projection obligations, path recurrence and kernel-decided concrete table. The checker algebra works under validated finite-table hypotheses; no guarantee for arbitrary infinite categories, no general category equivalence or categorical proof search or broad complexity/performance claim. Small scalar branching loops, no GPU/SIMD path or measured speed claim.

Reproduce:
- node --test tests/algebra/finite-category.test.mjs
- python -m unittest discover -s tests -p test_finite_category.py
- rustc --edition=2015 --test rust/finite_category.rs -o /tmp/category && /tmp/category (also edition2021)
- julia --startup-file=no tests/finite_category.jl
- python symbolic/finite_category.py (read-only default; --write regenerates)
- lean lean/FiniteCategory.lean
- wolframscript -file tests/finite_category.wl (source-only, licensed runtime unavailable/unrun; ReportSucceeded success-only runner)

No UI, production Pages, promotion, merge or issue closure. Union algebra export/registry with existing drafts during future integration.
