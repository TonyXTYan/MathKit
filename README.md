# MathKit

Interactive mathematics, from mathematical methods for physics to general pure and applied mathematics.

> **Status:** Just started. There is one small module, for rotations in three dimensions, with its tests. There are no labs yet. The shared repository, UI, documentation and build architecture of PhysicsKits and PhysLib Extensions is being reorganized, so more structure waits until the shared conventions settle.

## Planned scope

- Linear algebra, geometry and vector calculus
- Fourier and Laplace transforms, special functions, ODEs and PDEs
- Probability, numerical analysis, and mathematical visualization

MathKit may supply reusable numerical methods to the PhysicsKits, but no shared dependency is established yet.

## Find something

MathKit is filed by mathematical subject, and its first material comes from mathematical physics. The
[subject map](docs/subjects.md) follows the headings of the Mathematics Subject Classification and Mathlib. A second
table there goes by use, for readers who come from physics or another field.

## Try it

Node 22 or later, with nothing to install. Run the tests with `npm test`, or from the repository root:

```js
import { rotationMatrix } from './js/linear-algebra/index.js';

rotationMatrix([0, 0, Math.PI / 2]); // a quarter turn about z, as rows
```

## Related projects

- [PhysicsKits](https://github.com/TonyXTYan/PhysicsKits)
- [PhysLib Extensions](https://github.com/TonyXTYan/physlib_Extensions)
- [PhysLib](https://github.com/leanprover-community/physlib)
- [physlib_MathematicalPhysics](https://github.com/TonyXTYan/physlib_MathematicalPhysics), a Lean library for
  mathematical physics. It covers that field only, while MathKit computes and covers mathematics in general

Notes for contributors: [docs/contributing.md](docs/contributing.md). Still to be decided:
[open questions](.ai/memory/project_open-questions.md). Released under the [MIT licence](LICENSE).
