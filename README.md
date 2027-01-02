# MathKit

MathKit is mathematics, digitised: written as code, backed by Lean proofs, and filed by mathematical
subject. It begins with the mathematics that physics uses.

> **Status:** Early. The JavaScript, Python and Rust versions are tested; the Julia and Wolfram ones have not been run yet. The shared repository, documentation and build architecture of PhysicsKits and PhysLib Extensions is still being reorganized, so other structure waits until the shared conventions settle.

## Labs

- [When diffusion grows](docs/diffusion.md): paint with heat, push the time step too far and save the picture.
- [A network reads your digit](docs/digit-network.md): draw a digit, follow it through a small neural network number by number, and train one of your own.

They run at <https://tonyxtyan.github.io/MathKit/>. To see a change first, build the pages with `node tools/site.mjs OUT`, which
needs [pandoc](https://pandoc.org/), and serve `OUT/` over HTTP. The [contributor guide](docs/contributing.md#adding-a-lab) explains how to add a lab.

## Planned scope

- Linear algebra, geometry and vector calculus
- Fourier and Laplace transforms, special functions, ODEs and PDEs
- Probability, numerical analysis, and mathematical visualisation

MathKit may supply reusable numerical methods to the PhysicsKits, but no shared dependency is established yet.

## Find something

MathKit is filed by mathematical subject, and its first material comes from mathematical physics. The
[subject map](docs/subjects.md) follows the headings of the Mathematics Subject Classification and Mathlib. A second
table there goes by use, for readers who come from physics or another field.

The guides below are also [pages of the site](https://tonyxtyan.github.io/MathKit/docs/).

Use the [ODE solvers](docs/ode.md) to step a vector system or compare integration errors.
Choose [adaptive integration](docs/adaptive.md) for local error control or
[symplectic steps](docs/symplectic.md) for separable Hamiltonians.
Use [dense solves, derivatives and implicit steps](docs/implicit.md) for coupled or stiff systems.
[Compare integrators](docs/benchmark.md) or [analyse sampled dynamics](docs/diagnostics.md)
with tangent growth, bifurcation sweeps, Poincaré sections and recurrence statistics.
[Read handwritten digits with a small network](docs/digit-network.md), with its [weights, gradients and training](docs/digit-classifier-depth.md).
Explore [Lissajous curves and Fourier epicycles](docs/oscillations.md) or evaluate [complete elliptic integrals](docs/elliptic.md).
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
[open questions](.ai/memory/project_open-questions.md). Released under the [MIT licence](LICENSE), except for
`data/digits/`, which comes from the Optical Recognition of Handwritten Digits set by E. Alpaydin and C. Kaynak and is under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): see [docs/digit-network.md](docs/digit-network.md).
