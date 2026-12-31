# Exact GF(2) persistent simplicial homology

Partial #57 backend. Explicit dependency on the existing #126 simplicial homology draft (merge that parent first). No UI or production activation. Input consists of at most 32 pairs `[simplex, level]`, each simplex one to three distinct integer labels 0–31, levels integers −1000…1000. Repeated generators are allowed; a face inherits its earliest generating cofacet level. Each generated simplex has an explicit birth; order by level, dimension, then ascending lexicographic vertex list. Reject more than 120 global simplices. All returned chain indices are zero-based global indices, not grade-local indices. Empty input valid.

Actual static parent provides oriented signed boundaries and certifies integer boundary squared zero. Reduce signs modulo 2, then perform highest-pivot column addition over GF(2); companion columns begin as identity and follow every column operation. Strict pivot descent bounds additions by N per column, hence ≤N² XOR operations for N simplices (mask width capped at 120; output support/verification additionally bounded). No floating-point arithmetic. GPU/SIMD not used: small sequential pivot decisions and bitmask operations, no benchmark claim.

Returned boundaryColumns, reducedColumns and companionColumns satisfy D·V=R exactly, with each V_j supported at or before j and leading j. No nonzero R_j shares a pivot. A birth is a zero reduced column, and a pivot i pairs with its death column j; require i<j and dimension increase one. Finite bar uses reduced **death boundary** R_j as its representative (not arbitrary birth companion V_i), and V_j as bounding witness. Infinite bar uses V_i as a cycle, checked nonboundary against the final pivot basis. Representatives need not minimize support and are not unique; ordering fixes one choice. Level ties produce explicit ephemeral bars with empty half-open interval [b,b), excluded from all Betti counts. Finite bars use [b,d), infinite [b,∞). The active counts at each filtration level are independently checked by calling #126's actual static Betti computation. Zero-based witness coordinates include only valid filtration support.

The independent SymPy GF(2) reference builds lower/upper matrices directly by face inclusion; uses nullspaces and ranks to check all pairs a≤b: rank(Z_k(X_a)+B_k(X_b))−rank(B_k(X_b)) equals the number of intervals covering a through b. Independent oracle verifies rank invariants, not uniqueness of representatives; deterministic exact fixture strings preserve all interval indices and witness supports across languages. Lean directly formalizes bitmask chain combination, pivot descent, finite descending scan, companion preservation, finite witness checker and half-open endpoint identities. It is a scoped algebra/checker proof, **not** a complete formal persistent module decomposition theorem or generalized topology theorem.

Run from repository root:

- `node --test tests/topology/persistent-homology.test.mjs`
- `python -m unittest discover -s tests -p test_persistent_homology.py`
- `rustc --edition=2015 --test rust/persistent_homology.rs -o /tmp/persistence && /tmp/persistence` (also edition 2021)
- `julia --startup-file=no tests/persistent_homology.jl`
- `python symbolic/persistent_homology.py` (read-only default; explicit --write to regenerate)
- `lean lean/PersistentHomology.lean`
- `wolframscript -file tests/persistent_homology.wl` source runner provided; runtime unavailable here, not asserted passing.

No continuous-space inference, arbitrary coefficient rings, cohomology, persistence stability/bottleneck theorem, optimal representative or production UI claim.
