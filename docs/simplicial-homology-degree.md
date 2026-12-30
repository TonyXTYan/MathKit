# Exact finite simplicial homology and circle degree

Partial coordinated backend for #57 (algebraic topology/persistent homology) and #89 (differential topology/Morse/degree). Finite simplicial homology of bounded abstract complexes and an exact signed degree of a simplicial edge map into a circle. No unmerged APIs, generic numeric RREF (#101) or differential forms (#124) dependency. Persistent barcodes, cohomology, higher-dimensional complexes, Morse functions, arbitrary continuous degree and transversality are future work, not claimed implemented.

## Simplicial complex, orientation and field

`simplicialHomology(facets)` accepts 0..32 generating simplices of length 1..3 with distinct integer vertex labels 0..31, in any order. The empty list is the empty complex (ordinary unreduced homology, all Betti zero). An empty simplex is not an input facet. Redundant or repeated generating simplices are harmless, but repeated vertices within one simplex are invalid. The backend generates all nonempty faces, deduplicates them and sorts each simplex ascending, then sorts the simplices lexicographically within their dimensions. Thus the output is independent of facet ordering and input orientation. It does **not** check embedding, geometric intersections, manifoldness, orientability or whether a given triangle is physically degenerate. Orient each ascending edge [a,b] as a→b and each ascending triangle [a,b,c] with that order.

`simplices` contains three arrays of 0-, 1-, 2-simplices. `boundaryMatrices` contains two sparse column matrices D₁:C₁→C₀ and D₂:C₂→C₁: each outer array is a list of domain columns in the corresponding simplex order, each column lists [rowIndex, sign] in ascending row index, and absent entries are zero. D₀ and D₃ are zero maps. Rows and chain support indices are zero-based, even in Julia/Wolfram; vertex label is distinguished from the index in the sorted 0-simplex list. Boundary construction uses the integer alternating face-deletion signs: ∂[a,b]=[b]−[a], ∂[a,b,c]=[b,c]−[a,c]+[a,b]. The runtime checks exact integer D₁D₂=0 for every triangle column.

Homology is over **F₂** only: after reducing the signs modulo 2, XOR is addition. No characteristic-zero or integer-torsion claims. Betti numbers over other fields can differ (e.g. the six-vertex triangulated projective-plane example). Column elimination operates on bit masks. Visit each column in canonical order; scan pivots from highest index to lowest, XOR an existing pivot column whenever its leading bit is set, or insert a nonzero remainder at the first unoccupied set bit. Simultaneously XOR original-column companion masks to track exact preimages (starting with the corresponding one-bit unit mask). A zero remainder yields an explicit kernel cycle; independent original columns give an image basis. For each degree k:
- cycleBasis[k] is a basis of ker D_k (supports of companion masks producing zero).
- boundaryBasis[k] is an independent image basis of D_{k+1} (supports of original independent image columns).
- homologyRepresentatives[k] is obtained by starting a fresh pivot set with that boundary basis and scanning the cycle basis; keep each original cycle whose remainder adds an independent pivot. Thus classes are selected as concrete representative cycles modulo boundaries. These deterministic supports are not asserted minimal, shortest, geometrically nice or unique under relabeling.
- ranks = [rank D₁, rank D₂]; betti = [V−r₁,E−r₁−r₂,F−r₂]. euler = V−E+F. Runtime checks representative count and Euler consistency exactly, and independent reference verifies the full cycle and quotient certificates.

Examples: 3 isolated vertices have (3,0,0); a triangle boundary has (1,1,0); a filled triangle has (1,0,0); the tetrahedral surface has (1,0,1); the 3×3 periodic triangulated torus fixture has (1,2,1). The backend has no implicit tetrahedra; four triangle faces describe a shell, not a filled solid.

## Restricted simplicial degree on a target circle

`simplicialCircleDegree(N,path)` uses a target N-cycle, 3≤N≤32, vertices labeled 0..N−1 and positively oriented edges i→(i+1) mod N. The path consists of 2..257 vertex labels, explicitly closed by a repeated final label equal to the first. Each consecutive pair must be adjacent in the target graph or the same label (collapsed source edge); other jumps and open paths are rejected. This represents a simplicial map from an oriented subdivided circle/closed edge path into the target circle, with degenerate constant traversals allowed. It is not inferred from arbitrary sampled points, ambiguous angle unwrap, planar winding, smooth maps between general manifolds or numerical degree.

Return steps (−1,0,+1 per source edge), edgeCoefficients (signed integer coefficient for each target oriented edge), degree, collapsedEdges, netSteps. The pushforward integral 1-chain is closed: all edge coefficients equal the integer degree. The runtime verifies that the net sum of signed steps equals N·degree and all edge coefficients equal degree. Thus positive circuit degree+1, negative circuit −1, cancellation/retracing degree0, same-vertex map degree0, and repeated positive target circuits degree equal to number of traversals. The target edge N−1→0 is a wrap, not an arbitrary jump; N≥3 removes the two-vertex oriented-edge ambiguity. Degree uses **Z**, distinct from the F₂ homology above.

## Exact limits, interface and evidence

JS exports the topology package; Python/Rust/Julia use snake_case names, Wolfram PascalCase. Rust outputs typed named structs, JS/Python/Julia/Wolfram named objects. All integer validation is before arithmetic (including Julia narrowing and signed/unsigned extremes); Boolean labels are invalid. At most 32 vertices, 96 edges and 32 triangles can be generated. All chain masks use ≤96 bits, so u128 Rust and UInt128 Julia shifts are within bounds, JS BigInt/Python integers/Wolfram exact integers are unbounded. Integer boundary entries and degree counts are tiny (at most 256 source edges), no numerical tolerance. Empty ranges are handled without sentinel output chains; fixture serialization uses '-' only for an empty group, not an API field. Complexity bounded by descending pivot scans over ≤96 bits and each ≤96-column matrix; no actual GPU/SIMD path or performance claim. Optimized batch reduction could be separate later with real parity and throughput evidence.

Independent `symbolic/simplicial_homology.py` reconstructs integer incidence independently using alternating deletion relations, computes exact matrix ranks via SymPy DomainMatrix over GF(2), checks D₁D₂=0 and all returned cycle/boundary/quotient basis membership, independence and spanning by independent ranks. The 60 homology fixtures store deterministic algorithm basis choices only after independent certificate verification (not independently chosen identical bases). It checks ordering invariance and known examples, including a >64-bit edge-chain case. Another 60 fixtures use an independent exact integer target boundary matrix and signed pushforward chain; reversal parity is tested. All ports compare full deterministic serialized outputs and invalid input cases.

Lean models the actual integer boundary² identity and bitmask combination, linearity in XOR, original-column unit masks, descending pivot scan and companion relation, zero result dependent-chain certificate and nonzero leading pivot, span preservation through XOR of existing pivots, companion highest-bit/independence properties and Euler cancellation under exact rank hypotheses. For circle degree it models actual mod-N step and wrap correction, path prefix sums and endpoint, exact signed target-edge pushforward, per-vertex boundary/chain-map identity, telescoping closed path and equality of all target edge coefficients to the degree. This is exact finite component/certificate reasoning; it is not a full formal proof of all implementation orchestration, arbitrary homology invariance, barcode correctness or continuous topological invariants.

Reproduction commands from repository root:

```sh
python3 -B symbolic/simplicial_homology.py
npm test
python3 -B -m unittest discover -s tests -p 'test_*.py'
rustc --test rust/simplicial_homology.rs -o /tmp/mathkit-topology-tests
/tmp/mathkit-topology-tests
rustc --edition=2021 --test rust/simplicial_homology.rs -o /tmp/mathkit-topology-tests-2021
/tmp/mathkit-topology-tests-2021
julia --startup-file=no tests/simplicial_homology.jl
lean lean/SimplicialHomology.lean
# Wolfram source runner, only if a runtime is available:
wolframscript -file tests/simplicial_homology.wl
```

Full JS, Python, default and 2021 standalone Rust suites, and Julia suites were executed. Exact-head hosted CI is a separate gate. Wolfram test source uses a success-true-only ReportSucceeded exit; runtime unavailable, no execution claim.

Observed local validation: 72 JS, 35 Python, 30 Rust executions per edition (default plus explicit 2021; 60 total), 517 Julia assertions (162 new). All nine Lean files compiled; 32 new named theorems checked via `#print axioms` with standard Lean axioms only (no sorryAx). Wolfram source uses explicit Break for pivot placement and scoped Catch/Throw for failure paths rather than assuming Return escapes a loop, consistent with [documented Return behavior](https://reference.wolfram.com/language/ref/Return.html).
