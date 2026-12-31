# Exact finite group representations and character certificates

Partial #21/#59. Explicit stack on #108, `dot/finite-algebra` exact
`4a77be52860dc1ca7603f0ced17b53f0a980746e`. Reuses its actual
`checkFiniteGroupTable` (snake case in Python/Rust/Julia; WL global checker)
and exact permutation-group convention. Land/review #108 before retargeting
and rerunning combined integration. No unmerged other dependencies.
Union the algebra-number-theory barrel and map with other drafts rather than
overwrite. Distinct from #127 continuous sl2 and Clifford representation
reference. No UI, production Pages, or issue closure.

## Domain and convention

Group table order 1..24, arbitrary zero-based identity index, inverse list;
operation `table[a][b]` is a·b (for permutations, b first). Inherited checker
verifies identity, inverse, associativity and closure. Snapshot bounded table
indices and shapes before use; malformed/non-group input rejects. Representation
is an array of one square matrix per element, same dimension 1..8; each complex
entry a pair of Gaussian integers, components −16..16, checked before
conversion. Julia uses nested vectors of rows, pair vectors or tuples.
A representation is a homomorphism to GL(d,C): verify identity matrix and
**every entry** of every ordered product ρ(a)ρ(b)=ρ(ab), including inverse
products. Invertibility follows from the group law; unitarity is not imposed,
because even a finite group can have a nonorthonormal representation basis.
No arbitrary floating or symbolic coefficients, no arbitrary irrep finder.

Return full character χ(g)=tr ρ(g), ordered conjugacy classes (ascending
minimum index), class character values and membership kernel (identity matrix
preimage). Faithful iff kernel contains only identity. Verify χ constant over
conjugacy and χ(g⁻¹)=conj χ(g). Norm uses
`<χ,ψ> = (1/|G|) Σ_g conj(χ(g)) ψ(g)`, conjugate **first** argument.
Characters are exact Gaussian-integer pairs. Inner product matrix entries are
exact rational-string pairs, not floats. For valid finite complex
representations, character norm is an integer ≥1; norm 1 means irreducible
over C (not necessarily real irreducibility), using the finite-group complex
character theorem. In a different basis, matrix entries may differ while
characters are identical; this certifier does not construct intertwining maps.

## Complete candidate family and decomposition

Candidate list 1..|G| valid representations, target representation optional.
Check every pairwise inner product exactly; orthonormal means identity. A
complete irreducible character family is reported only if orthonormal,
sum of dimensions squared = |G|, and family length equals number of conjugacy
classes. This invokes finite-group semisimplicity and standard character
orthogonality/completeness over C, with finite order and true homomorphisms
already checked. An incomplete, duplicated or reducible candidate set may be
a valid input and returns complete=false (orthonormal separately); decomposition
fields are null, not claimed partially/exactly solved. In particular Gaussian
integer matrices do not realize all irreps in this basis/domain (e.g. C3
nontrivial 1D primitive cube roots), so an incomplete family is not an error
or a claim of inexistence.

For a complete family, regular character is |G| at its arbitrary identity,
zero elsewhere: the permutation of G by left multiplication has no fixed
points for nonidentity. Compute each multiplicity via the character inner
product, exactly nonnegative integer, verify it equals the irrep dimension
for regular character and independently reconstruct every entry of it.
For supplied target, compute multiplicities and independently reconstruct
character plus dimension Σ m_i d_i. This certifies character-level
decomposition, not new invariant subspace vectors or a matrix similarity
transform. `certificateValid` means all checks required by that result
passed; it does not mean an incomplete candidate family is complete.
`productEntriesChecked` = n²d², `scalarProducts` = n²d³ complex scalar
multiplication count for the homomorphism verification. Inherited group check
O(n³), conjugacy O(n²), character inner products O(r² n), representation checks
O(n² d³) each. Exact integer complex arithmetic under bounds: product terms,
traces and inner sums comfortably under 2^53, signed integer machine
capacity. Not a generalized overflow proof for unbounded input.

## Reproduction and evidence

JS `js/algebra-number-theory/finite-characters.js` exports
`finiteRepresentation` and `finiteCharacterDecomposition`. Python
`python.finite_characters`, Rust `rust/finite_characters.rs` (default
standalone and 2021), Julia `julia/finite_characters.jl`, Wolfram
`wolfram/FiniteCharacters.wl` (source runner with ReportSucceeded).
Independent `python symbolic/finite_characters.py` read-only verifies 48
deterministic SymPy exact cases (explicit group operations, full representation
multiplication, complex character inner products), `--write` regenerates.
Cases span cyclic groups with incomplete roots, D4/D6, S3/S4, A4, Q8, C4×C4,
random element/irrep order including nonzero identity, nonunitary integral
bases, direct sums, incomplete/duplicate/reducible candidate families.
Wolfram source only, runtime absent; not asserted passing.

Lean `lean/FiniteCharacters.lean`: actual explicit complex pair operations,
recursive finite sum and index-safe matrix reference, trace cyclicity, actual
exhaustive representation checker iff matrix laws, conditional conjugacy
invariance and faithful-kernel implication, character sesquilinear inner
product/reference reconstruction, orthonormal and reconstruction checker
soundness/completeness, coefficient extraction, finite structural count,
kernel-checked C4 example. Finite complex semisimplicity and full character
classification are stated standard mathematical hypotheses, not formalized
here; exact finite checks and conditional theorems are distinct from host
parser proof/general irrep existence. Tiny bounded branch-heavy integer
reference; scalar CPU, no SIMD/GPU speedup claims or unrun device paths.
