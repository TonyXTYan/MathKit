# MathKit

MathKit is for mathematics, filed by its own subjects, and begins with the mathematics that physics
uses. It solves differential equations step by step and measures the error, and it finds how fast
nearby paths drift apart and where motion repeats. It also has elliptic integrals, Fourier curves
and rotations.

> **Status:** Early. The JavaScript, Python, Rust and Julia suites have been run; the Wolfram Language version remains unrun. The shared repository, documentation and build architecture of PhysicsKits and PhysLib Extensions is still being reorganized, so other structure waits until the shared conventions settle.

## First lab

[When diffusion grows](docs/diffusion.md) explores the periodic heat equation.
Build the unpublished pages with `node tools/site.mjs OUT` and serve `OUT/` over HTTP.
Open `lab/diffusion/` to start. The [contributor guide](docs/contributing.md#adding-a-lab) explains how to add a lab.

## Planned scope

- Linear algebra, geometry and vector calculus
- Fourier and Laplace transforms, special functions, ODEs and PDEs
- Probability, numerical analysis, and mathematical visualisation

MathKit may supply reusable numerical methods to the PhysicsKits, but no shared dependency is established yet.

## Find something

MathKit is filed by mathematical subject, and its first material comes from mathematical physics. The
[subject map](docs/subjects.md) follows the headings of the Mathematics Subject Classification and Mathlib. A second
table there goes by use, for readers who come from physics or another field.

Use the [ODE solvers](docs/ode.md) to step a vector system or compare integration errors.
Choose [adaptive integration](docs/adaptive.md) for local error control or
[symplectic steps](docs/symplectic.md) for separable Hamiltonians.
Use [dense solves, derivatives and implicit steps](docs/implicit.md) for coupled or stiff systems.
[Compare integrators](docs/benchmark.md) or [analyse sampled dynamics](docs/diagnostics.md)
with tangent growth, bifurcation sweeps, Poincaré sections and recurrence statistics.
Explore [Lissajous curves and Fourier epicycles](docs/oscillations.md) or evaluate [complete elliptic integrals](docs/elliptic.md).
[Polynomial calculus, interpolation and quadrature](docs/polynomial-calculus.md) supplies exact-reference test functions and scalar approximation algorithms.
The guides include JavaScript, Python, Rust, Julia and Wolfram Language examples or entry points,
with symbolic checks in SymPy and algorithm proofs in Lean.

## Try it

Node 22 or later, with nothing to install. Run the tests with `npm test`, or from the repository root:

```js
import { rotationMatrix } from './js/linear-algebra/index.js';
import { ellipticK, ellipticE } from './js/special-functions/index.js';

rotationMatrix([0, 0, Math.PI / 2]); // a quarter turn about z, as rows
ellipticK(0.5); // ≈ 1.6857503548
ellipticE(0.5); // ≈ 1.4674622093
```

## Complete elliptic integrals

Both functions take the real **modulus** `k` in [−1, 1]. If a reference gives the parameter `m = k²`,
pass `Math.sqrt(m)` for `0 ≤ m ≤ 1`. The integrals run from 0 to π/2 on the positive square-root branch.

| Function | Integrand | At k = 0 | At k = ±1 |
| --- | --- | --- | --- |
| `ellipticK(k)` | 1 / √(1 − k² sin² θ) | π/2 | +∞ |
| `ellipticE(k)` | √(1 − k² sin² θ) | π/2 | 1 |

If the complementary modulus `k′ = √(1 − k²)` is known, `ellipticKFromComplement(kPrime)` computes
the same K directly for `0 ≤ k′ ≤ 1`. For instance, when `k = sin(A/2)` and A is just below π,
`sin(A/2)` can round to 1 while `cos(A/2)` still resolves the distance from the singularity.
The three functions throw `RangeError` for non-finite or out-of-domain inputs.

The [implementation](js/special-functions/elliptic.js) uses the
[arithmetic–geometric mean](https://dlmf.nist.gov/19.8#i) of 1 and k′.

## Related projects

- [PhysicsKits](https://github.com/TonyXTYan/PhysicsKits)
- [PhysLib Extensions](https://github.com/TonyXTYan/physlib_Extensions)
- [PhysLib](https://github.com/leanprover-community/physlib)
- [physlib_MathematicalPhysics](https://github.com/TonyXTYan/physlib_MathematicalPhysics), a Lean library for
  mathematical physics. It covers that field only, while MathKit computes and covers mathematics in general

Notes for contributors: [docs/contributing.md](docs/contributing.md). Still to be decided:
[open questions](.ai/memory/project_open-questions.md). Released under the [MIT licence](LICENSE).
