---
date: 2026-12-29
status: settled
---

# Time integrators

Tony requested Phase I of the backend expansion so that different numerical
methods can be compared on the same equations. Extend the existing numerical
analysis entry point with explicit steps, adaptive integration and symplectic
splittings for separable systems. Keep the computations independent of any
physics kit. SymPy and Lean check algorithm properties in exact arithmetic.
