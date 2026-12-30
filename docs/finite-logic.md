# Finite logic and exact counterexample certificates

Partial backend for #41 (Proof & Counterexample Studio), not a complete proof
editor. The real-analysis tolerance machinery in #23 is separate. No page,
external translation model, arbitrary Lean execution, or remote service is
implemented.

## Exact controlled English

The input is **not unrestricted English**. This deliberately small grammar
has an unambiguous parse, every variable is bound by an explicit finite
domain, every binary connective is parenthesised, and unsupported text fails
instead of being silently translated. The supported grammar is:

```text
term      := canonical integer | x | y | z | w
formula   := term equals term
           | term is less than term
           | term is at most term
           | not ( formula )
           | ( formula and formula )
           | ( formula or formula )
           | ( formula implies formula )
           | for every variable in { integer-list }: formula
           | there exists variable in { integer-list }: formula
```

A domain is an ordered list of zero to eight **distinct** integers; its
mathematical membership is set-like, while the stated order fixes
certificate order. The integer range is [-999999, 999999], no plus sign,
leading zero, negative zero, decimal, free variable or shadowed variable.
ASCII, case-sensitive text, canonical explicit grammar, whitespace may
vary. Input: at most 2048 characters, 256 tokens, nesting depth 12 (root
depth zero), and at most 8192 full-traversal formula nodes. A quantifier's
body is exactly the following formula; a binary connective's parentheses
are mandatory. For example:

- `for every x in {0,1}: there exists y in {0,1}: x equals y` is true.
- `there exists y in {0,1}: for every x in {0,1}: x equals y` is false.
- `(for every x in {0,1}: x equals 0 implies 0 equals 1)` means
  `((∀ x∈{0,1}, x=0) → 0=1)`, not
  `∀ x∈{0,1}, (x=0 → 0=1)`. To request the latter, put the implication's
  parentheses after the colon: `for every x in {0,1}: (x equals 0 implies 0 equals 1)`.
- Empty universal is true and empty existential false. Negation and
  implication use classical two-valued logic.

## API and evidence

```js
import { analyseFiniteStatement, checkFiniteCertificate }
  from '@tonyxtyan/mathkit/combinatorics-order-logic';
const statement = 'for every x in {1,2}: x is less than 2';
const result = analyseFiniteStatement(statement);
// notation: ∀ x ∈ {1, 2}, (x < 2)
result.certificate.cases[1]; // {value: 2, proof: {truth:false, operands:[2,2]}}
checkFiniteCertificate(statement, result.certificate); // true
```

Only the source-based analyse entry point is the supported renderer; do not render manually constructed/unvalidated AST data. The result includes a tagged AST, canonical English (round-trips), notation
with scopes visible (the entire quantified operand is parenthesised inside a binary connective), executable **generated** Lean Bool expression,
full recursive exact certificate, and evidence label. AST tags are
`int,var,eq,lt,le,not,and,or,implies,all,any`. Terms contain value or variable;
binary nodes contain two children; quantifiers contain variable, domain
and child. Certificate leaves contain truth and two compared operands,
connectives contain truth plus child certificates, and quantifiers contain
truth, variable and all ordered `{value,proof}` cases. All cases are evaluated
instead of stopping at the first decisive witness, so a visual learner
can inspect the entire finite model. The checker recomputes a bounded
certificate and compares its exact structure (including membership,
operands, truth values and complete ordered coverage); candidates are data,
not code. In JavaScript the supported certificate values are plain JSON-like objects and ordinary arrays, not class instances. A false universal has at least one false case; a true existential
has at least one true case. Nested proof evidence must preserve the
entire quantifier context; a failed existential with multiple cases
cannot be refuted by just one false case.

Lean text consists only of statically chosen Bool connectives,
`List Int.all/any`, `decide` on typed integer relations and whitelisted
bound names (`v_x`, etc.). No arbitrary user string becomes Lean source.
No runtime Lean checker or sandbox for arbitrary code is supplied; the
returned expression is **generated, not automatically kernel-checked**.
The checked-in Lean fixture expressions have actually been compiled using
`by decide`, including both true and false statements. They are not claims
that unrestricted user prose is formally understood. A finite
counterexample may inform a broader argument, but a true finite model is
not a proof over all integers or reals. Infinite quantifier inputs are
rejected, not sampled.

## Formal correspondence

`lean/FiniteLogic.lean` defines exact integer terms, de Bruijn formula AST,
executable evaluation and independent proposition semantics. A named
variable is represented by the distance to its binder, zero at the newest
binder. The compiled evaluator and recursive certificate algorithm prove
truth/refutation equivalence to the proposition, including vacuous
quantification; exact witness and counterexample soundness and
completeness over explicit membership; accepted encoded certificate truth;
De Morgan and contraposition. The Lean encoding uses integer tags, arity,
operands and child data; names are implicit in binding indices. The
encoding comparison is executable, its root-truth soundness is proved,
but full encoding injectivity is not asserted. The ports compare full
certificate structures directly. Term lookup defaults to zero for an
out-of-scope de Bruijn index in the bare Lean model; the named parsers
reject free variables and prevent this case. Parser and string-renderer
semantic preservation for all inputs has **not** been formally established;
round-trip, matched golden strings and compiled generated examples are
separate test gates.

The full traversal cost is 1 per atom, 1+child cost per negation,
1+left+right per binary connective, 1+domain-size×child cost per quantifier.
All runtime ports compute this exact bound before enumeration; Lean
defines the same positive recurrence and its recursive functions
terminate (structural recursion or decreasing size-of certificate proof).
No CPU time guarantee from this recurrence. Exact bounded integer
comparisons have no floating-point round-off. GPU/SIMD is unnecessary for
this bounded branch-heavy educational reference; larger finite searching,
if required, needs a separate measured design rather than claiming
accelerated proofs.

## Validation

- `npm test` and `python3 -m unittest discover -s tests -p 'test_*.py'`
- `rustc --test rust/finite_logic.rs -o /tmp/logic-test && /tmp/logic-test`
- `julia --startup-file=no tests/finite_logic.jl`
- `python3 symbolic/finite_logic.py` (optional SymPy oracle dependency,
  not required by ordinary Python unit tests).
- `lean lean/FiniteLogic.lean` and `lean lean/FiniteLogicExamples.lean`.
- Optional `wolframscript -file tests/finite_logic.wl` (runtime unavailable
  during this implementation; supplied port and fixtures not executed).

Shared fixtures contain quantifier order, scope, negation, implication,
empty domain and rejected ambiguity/unsafe input. The independent SymPy
oracle expands exact integer relations and Boolean operators over 100
models, including a 4681-node large traversal; full certificate
contents are compared in JS, Rust, Python and Julia. Wolfram Language
reference code and tests are provided, not asserted as verified.
Remaining: proof-step editor, induction, infinite-domain proof and
rational witnesses, quantifier-rich real-analysis examples, isolated Lean
checker architecture with resource controls and actionable errors,
formal parser/render preservation, interactive visual prototypes,
accessibility, and final user review. No production UI or Pages changes.
