# Subject map

MathKit is filed by mathematical subject. What a thing is used for in physics or elsewhere is a tag in the
[second table](#find-by-use), never a folder.

## Find by subject

The codes are the two-digit classes of the
[Mathematics Subject Classification 2020](https://msc2020.org/), and the last column names the closest folders of
[Mathlib](https://github.com/leanprover-community/mathlib4/tree/master/Mathlib). An empty subject is a place to file
things and says nothing about what comes next.

| Subject | MSC 2020 | Here | Mathlib |
| --- | --- | --- | --- |
| Linear algebra | 15 | [`linear-algebra`](../js/linear-algebra/) | `LinearAlgebra` |
| Algebra and number theory | 08–20 without 15 | empty | `Algebra`, `RingTheory`, `GroupTheory`, `NumberTheory`, `AlgebraicGeometry` |
| Lie groups and topological groups | 22 | empty | `Geometry`, `Topology` |
| Analysis: real, complex, harmonic and functional | 26–32, 40–47 | [`analysis`](../js/analysis/) | `Analysis`, `MeasureTheory` |
| Special functions | 33 | [`special-functions`](../js/special-functions/) | `Analysis` |
| Differential equations | 34, 35 | empty | `Analysis` |
| Dynamical systems | 37, 39 | [`dynamical-systems`](../js/dynamical-systems/) | `Dynamics` |
| Calculus of variations and optimisation | 49, 90 | empty | `Analysis` |
| Geometry and topology | 51–58 | empty | `Geometry`, `Topology`, `AlgebraicTopology` |
| Probability and statistics | 60, 62 | [`probability`](../js/probability/) | `Probability` |
| Numerical analysis | 65 | [`numerical-analysis`](../js/numerical-analysis/) | |
| Combinatorics, order and logic | 03–06 | empty | `Combinatorics`, `Order`, `Logic` |

## Find by use

| Entry | Subject | Used for |
| --- | --- | --- |
| [`crossProductMatrix`, `rotationMatrix`](../js/linear-algebra/rotation.js) | Linear algebra | Rigid bodies, angular velocity, changes of frame, computer graphics |
| [`ellipticK`, `ellipticKFromComplement`, `ellipticE`](../js/special-functions/elliptic.js) | Special functions | Nonlinear pendulum periods, perimeters of ellipses |
| [`lissajous`, `fourierCoefficients`, `fourierPoint`](../js/analysis/fourier.js) | Harmonic analysis | Frequency ratios, Fourier epicycles, periodic signal reconstruction |
| [`midpointStep`, `rk4Step`](../js/numerical-analysis/ode.js) | Numerical analysis | [Time integration](ode.md) of coupled oscillators, orbital motion and other systems of ODEs |
| [`eulerStep`, `heunStep`, `ralstonStep`, `integrateAdaptive`](../js/numerical-analysis/adaptive.js) | Numerical analysis | [Fixed and adaptive explicit integration](adaptive.md) of non-stiff systems |
| [`periodicDiffusion`, `diffusionGain`, `eulerDiffusion`](../js/numerical-analysis/diffusion.js) | Numerical analysis | [Explicit step limits](diffusion.md) for heat conduction and diffusion |
| [Symplectic Euler, Verlet, Ruth and Yoshida steps](../js/numerical-analysis/symplectic.js) | Numerical analysis | [Separable Hamiltonian dynamics](symplectic.md), particle motion and oscillators |
| [`solveLinear`](../js/linear-algebra/dense.js) | Linear algebra | [Dense systems](implicit.md), coupled equations and equilibrium calculations |
| [Gradients, Jacobians, Hessians, Newton and implicit steps](../js/numerical-analysis/implicit.js) | Numerical analysis | [Differentiation, root finding and stiff systems](implicit.md) |
| [`benchmarkSolver`, `stabilityResponse`, `convergenceOrder`, `symplecticDefect`](../js/numerical-analysis/benchmark.js) | Numerical analysis | [Integrator comparisons and stability](benchmark.md) |
| [Lyapunov growth, bifurcation sweeps, period checks, Poincaré sections and recurrence](../js/dynamical-systems/diagnostics.js) | Dynamical systems | [Analysis of maps and sampled flows](diagnostics.md) |
| [`digitForward`, `digitBatchGradient`, `DigitEditor`](../js/probability/digits.js) | Probability and statistics | [Small classifiers](digit-classifier-depth.md) whose every number can be looked at and changed |
| [`scanDots`](../js/probability/ink.js), [`DigitLearner`](../js/probability/learn.js) | Probability and statistics | [Reading drawn digits](digit-network.md), and learning to |
| [Gaussian/Poisson inference and inspectable softmax](inference-softmax.md) | Probability and statistics | Noisy measurement estimation and categorical classifier layers |

See [two experiments with periodic curves](oscillations.md) for worked examples.
