# Bounded constructive propositional proof checker

Partial original #41 backend complement to #106 finite controlled-English quantifier/model checker. This module is a **proof-term checker**, not an arbitrary natural-language parser or arbitrary Lean code execution service. No unmerged runtime dependency. No production UI/editor, remote model, user-supplied theorem names or tactics.

## Fixed grammar and exact derivation

Formula JSON trees: ["atom",i], i=0…7 (P0…P7); ["false"]; ["and",A,B], ["or",A,B], ["imp",A,B]. Negation is implication to False, not a separate classical rule. The fixed canonical English and logic notation are generated from the AST. No raw text is ever interpolated as a symbol, Lean identifier or tactic. Rust uses equivalent typed enums; other ports fixed arrays/lists. JavaScript accepts dense plain array data properties, no accessor evaluation or arbitrary object coercion; callers should supply serialized JSON values, not host language proxy objects.

Initial hypothesis list has at most16 entries, index0 first listed. Each introduced hypothesis is prepended at index0, so existing hypotheses shift by one; scoped branch does not escape. Derivation trees:

- ["assume",index]: exact context lookup, index0…47 syntactically but out-of-scope proof fails.
- ["impI",A,p]: derive B under new A, discharge and return A→B.
- ["impE",functionProof,argumentProof]: first derive implication A→B, then exact argument A.
- ["andI",p,q], ["andL",p], ["andR",p]: conjunction intro/projections.
- ["orL",p,B], ["orR",A,p]: derive selected alternative, explicitly supply other formula.
- ["orE",disjunctionProof,leftBranch,rightBranch]: under fresh A and B respectively, derive same result; branches have separate scoped assumptions.
- ["falseE",A,p]: from exact False derive A (constructive explosion).

Budget: depth≤32, ≤128 proof nodes, ≤512 formula nodes across input, ≤256 nodes and depth≤32 per authoritative derived formula, generated term/declaration ≤65536 characters. Shape/type/range or resource-limit errors are distinct from a well-formed rejected proof; Wolfram returns $Failed for malformed/unsupported resource path. No unbounded search or arbitrary symbolic evaluator; structural recursion only.

`checkPropositionalProof(hypotheses,goal,derivation)` processes children left-to-right, exact structural formula equality; expected/actual formula and zero-based proof-tree child-index path in first rule violation (root []). Syntax validation before rule checking, so malformed unreachable subtrees refuse too. A valid derivation of a different formula reports goalMismatch. Valid result contains postorder derivation steps with rule, scoped context depth, exact formula and notation. Invalid result no accepted steps or Lean source, explicit witness (assumptionOutOfScope, expectedImplication, argumentMismatch, expectedConjunction, expectedDisjunction, branchMismatch, expectedFalse, goalMismatch).

## Safe generated Lean

Only on acceptance, fixed theorem name `checkedProof`, exactly eight explicit Prop parameters P0…P7, explicit fixed hypothesis names h0…, closed term constructed from `fun`, application, And.intro/left/right, Or.inl/inr/elim, False.elim and typed subterms. No user-provided source fragments, tactics, external calls, file/network access, arbitrary code interpreter or browser Lean runtime. Terms are rendered data for later review; actual local kernel validation used generated repository fixtures only (115 accepted theorems in isolated fixed namespaces, deliberately corrupted fixed example rejected with type mismatch). Repeated theorem name intended as one declaration or distinct fixed namespace per fixture. No proof of the renderer preserving syntax for every possible host language object; the formal checker soundness is for the datatype/semantic model. No user-side executable sandbox or richer natural-English/Lean parser is claimed.

## Separate Boolean counterexamples

`propositionalCounterexample(hypotheses,goal)` enumerates all 256 Boolean assignments to the eight atoms in mask order, returns first assignment with all hypotheses true and goal false, or no witness and classicallyValid=true. This latter result is **not** a constructive proof. Excluded middle has no Boolean counterexample but is not a primitive deduction rule. A failed proof does not mean the proposition is false; an actual counterexample disproves classical entailment. No infinite-domain or predicate logic quantification in this module; related #106 handles its explicit finite quantifiers.

## Tests and formal scope

Independent structural rule oracle, exact 256-bit truth tables and SymPy satisfiability crosschecks. Deterministic step/witness/Lean terms across JS/Python/Rust/Julia, safe fixed generated Lean fixtures actually elaborated. Lean recursive proof checker and arbitrary Prop semantics, soundness by structural induction with context discharge/branch cases, exact Boolean semantics, counterexample search soundness and no-hit over supported mask domain, accepted proof incompatibility with counterexample, node count/termination. This is constructive soundness, **not completeness** of proof search, nor a general classical theorem generator, arbitrary proof assistant extension, real/infinite quantifier calculus, or formal parser/renderer proof.

Run node --test tests/combinatorics-order-logic/propositional-proof.test.mjs; python -m unittest discover -s tests -p test_propositional_proof.py; rustc --edition=2015 --test rust/propositional_proof.rs -o /tmp/prop && /tmp/prop (also explicit2021); julia --startup-file=no tests/propositional_proof.jl; python symbolic/propositional_proof.py (read-only default, explicit --write regenerates fixtures and generated Lean source); lean lean/PropositionalProof.lean; lean lean/GeneratedPropositional.lean. Wolfram source: wolframscript -file tests/propositional_proof.wl (runtime unavailable/unrun, ReportSucceeded source runner). No GPU/SIMD or speed claim for small bounded structural branching and 256 assignments. Registry export/subject union with #106 at eventual integration. No production UI/Pages, merge, promotion or issue closure.
