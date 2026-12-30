# Exact finite permutation groups and modular rings

Partial backend for finite symmetry (#21) and small finite modular
algebra (#61). No continuous Lie groups, representation theory,
Galois/field extensions, general rings/modules or cryptographic
applications. Does not depend on any other draft. All examples are exact.

## Permutations and group operations

Use the `@tonyxtyan/mathkit/algebra-number-theory` JavaScript subject
entry point. A permutation p on n points is the array [p(0),...,p(n−1)],
with n∈[1,5], distinct integer images from 0 to n−1. Compose p∘q
by applying q first: `permutationCompose(p,q)[i] = p[q[i]]`.
`permutationInverse(p)` swaps the image/preimage correspondence.
Malformed length, sparse array, duplicate/out-of-range images are
rejected, rather than interpreting an invalid map as a symmetry.

```js
import { finitePermutationGroup, finitePermutationSubgroup, checkFiniteGroupTable }
  from '@tonyxtyan/mathkit/algebra-number-theory';
const generators = [[1,2,0], [1,0,2]];  // three-cycle and swap
const group = finitePermutationGroup(3, generators);
group.elements.length; // 6 (S3)
group.abelian;          // false
checkFiniteGroupTable(group.table, group.identity, group.inverses); // true
finitePermutationSubgroup(3, generators, [0,1,3]).quotientTable;
// [[0,1],[1,0]]: S3/A3 ≅ C2
```

Generate the finite group by starting with identity (index 0),
breadth-first: for each discovered element in order, multiply on the
right by each supplied generator in order, append a product only
if not seen. Empty generators give the trivial subgroup; duplicate
valid generators do not alter reachability. At most 12 generators;
n!≤120 distinct permutations, so the enumeration terminates with
at most 120 queue visits. A finite submonoid of permutations
containing identity is a group (positive powers of any element
eventually cycle at identity, providing its inverse). The backend
also looks up every product and inverse in the result; missing
closure or inverse is a hard error.

`finitePermutationGroup` returns:
- degree, ordered elements and complete `table[i][j]` giving the
  index of elements[i]∘elements[j], identity index, inverse indices.
- abelian flag (all pair products commute).
- point orbits of the natural action on {0,...,n−1}, and conjugacy
  classes of group elements (g x g⁻¹). Each class contains sorted
  indices, classes ordered by smallest index; no duplicates.

`checkFiniteGroupTable(table,identityIndex,inverses)` accepts any
well-shaped nonempty square table (order≤120) of bounded indices,
and exhaustive two-sided identity/inverse and associativity checks.
Returns false for a well-shaped violation, not a corrected table.
Malformed table entries/shapes throw. Associativity is an exact
O(order³) check with at most 120³ triple comparisons; no sampling.

## Subgroups, cosets and quotient

`finitePermutationSubgroup(n,generators,subset)` accepts distinct
valid group-element indices in the same deterministic enumeration.
It recomputes the group rather than trusting caller-supplied tables.
A subgroup must include identity and be closed under multiplication
and inverses. An in-range subset failing these tests returns
isSubgroup=false and empty cosets, quotient=null; an invalid index
or duplicate throws. For a valid subgroup:
- left cosets gH and right cosets Hg are each partitions, their
  contents sorted and ordered by minimum group-element index.
- normal iff every h∈H and g∈G satisfy g h g⁻¹∈H.
- quotient table iff normal, with the minimum-index representative
  of each left coset; product indices point to the containing left
  coset. The subgroup itself is the first coset, so quotient
  identity is 0. Representative independence is a theorem, not a
  numerical visual convention.

No full subgroup lattice, abstract group isomorphism classifier,
presentations, characters or general quotient ring construction.
Continuous SO/SU groups and their matrix representations belong to
a later group; existing 3D rotation API remains untouched.

## Finite modular ring arithmetic

For integer modulus m∈[2,64], residues are the canonical representatives
0,...,m−1, and integer inputs ∈[-10^6,10^6] are normalised to those
residues. `modularArithmetic(m,a,b)` returns the canonical a,b, sum,
product, additive negative of a, gcd(a,m), and multiplicative inverse
of a if present (null/None/nothing otherwise).
`exactGcd(a,b)` uses the Euclidean remainder algorithm on absolute
inputs and gcd(0,0)=0. `finiteModularRing(m)` returns full addition
and multiplication tables, the inverse array, sorted units and a
field flag. Inverses are exact bounded exhaustive search over
0,...,m−1. At most 64 candidates per element. In a field every
nonzero residue must have a multiplicative inverse; the flag
checks exactly this, not a floating primality heuristic. All 63
supported moduli's classifications and unit lists are independently
checked against SymPy modular inverse, gcd, totient and primality.
Composite examples exhibit zero-divisors and nonunits. The scope is
small educational Z/mZ only; no large primes or crypto.

## Formal evidence

`lean/FiniteAlgebra.lean` defines the finite-function composition
algorithm, inverse checker and its exact property/uniqueness and
composition/action laws; exhaustive indexed group, subgroup and
normality checkers and their exact soundness/completeness; coset,
conjugacy and orbit membership; orbit equivalence under the action
law; conjugation action and conjugacy equivalence; coset overlap
implies equality, normal left/right coset equality, and normal quotient
representative-independence; modular ring closure and laws,
exhaustive inverse soundness/completeness and uniqueness, exact
field property checker, Euclidean algorithm with decreasing
remainder and gcd correctness/divisibility.

The Lean finite closure algorithm uses bounded rounds over the
finite index universe (filtering to deduplicate); the runtime ports
use FIFO discovery order, not the exact same list order. Both start
at identity and add only right-products by generators. Lean proves
round-membership soundness, a closed set contains every generated
word, closed-round membership exactness, and a cardinality bound:
an open round strictly increases the size, hence after at most
the universe cardinality rounds closure holds. It also proves generated products closed under multiplication,
finite power collision and positive power equal to identity,
generated inverse closure, and that the final closed round is
a subgroup when group laws hold. The port group table is built from valid permutations and
tested exhaustively; the generic Lean table checker certifies the
same operations over finite indices. The inverse/permutation
validation layer is a finite-function specification; the
language-specific array parsers, BFS ordering, sorting and hashing
are not mechanically verified Lean code. The S3 table/action,
noncommutation, generated order, A3 normality, transposition
nonnormality, non-subgroup rejection, prime/composite field
examples and inverse/nonunit examples are compiled `by decide`
with the pinned Lean runtime. No blanket abstract-group or
general field theorem, nor a proof of the signed input normaliser
or gcd-unit iff theorem in Lean (this latter property is exhaustively
checked for supported moduli instead).

## Tests and resource bounds

- `npm test`, `python3 -m unittest discover -s tests -p 'test_*.py'`
- `rustc --test rust/finite_algebra.rs -o /tmp/algebra-test && /tmp/algebra-test`
- `julia --startup-file=no tests/finite_algebra.jl`
- `python3 symbolic/finite_algebra.py` (optional independent SymPy,
  not a normal Python test dependency).
- `lean lean/FiniteAlgebra.lean`
- Optional `wolframscript -file tests/finite_algebra.wl`: supplied
  but unrun (runtime unavailable).

225 shared independent SymPy cases include permutation composition
and inversion, cyclic/dihedral/Klein/nonabelian A4/S4/S5 and trivial
groups, independent Schreier–Sims group enumeration, conjugacy/orbit
sets, cosets/quotient representative independence and normality,
full modular ring tables for representative m, all supported
modular unit sets/field flags and Euclidean gcd cases.
Tests additionally reject malformed and nonassociative tables,
check every group table's identity/inverse/associativity, and
exercise noncommutation and normal versus nonnormal subgroups.
The bounded educational enumeration is tiny, branch-heavy
and exact integer work. GPU/SIMD N/A here; larger batched finite
algebra needs separate measured kernels, no acceleration claim.
No production UI/Pages; future visual and accessibility work
remains review-gated.
