# Complete elliptic integrals

For a real modulus $k$ in $[-1, 1]$ the integrals of the first and second kind are

```math
K(k) = \int_0^{\pi/2} \frac{d\theta}{\sqrt{1 - k^2 \sin^2\theta}} , \qquad
E(k) = \int_0^{\pi/2} \sqrt{1 - k^2 \sin^2\theta} \, d\theta .
```

Both take the positive square root, and both give $\pi/2$ at zero. At either endpoint $K$ diverges to $+\infty$ and $E$ is 1.

| Implementation | First kind | Second kind | First kind from $q = \sqrt{1 - k^2}$ |
| --- | --- | --- | --- |
| [JavaScript](../js/special-functions/elliptic.js) | `ellipticK` | `ellipticE` | `ellipticKFromComplement` |
| [Python](../python/elliptic.py), [Rust](../rust/elliptic.rs), [Julia](../julia/elliptic.jl) and [SymPy](../symbolic/elliptic.py) | `elliptic_k` | `elliptic_e` | `elliptic_k_from_complement` |
| [Wolfram Language](../wolfram/Elliptic.wl) | `CompleteK` | `CompleteE` | `KFromComplement` |

Each function takes one argument. Supply $q$ in $[0, 1]$ to the last column.
For instance, near $A = \pi$, $\sin(A/2)$ can round to 1 while $q = \cos(A/2)$
still resolves the distance from the singularity. In Python, from the repository root,

```python
from math import cos, pi
from python.elliptic import elliptic_k_from_complement

angle = pi - 1e-10
K = elliptic_k_from_complement(cos(angle / 2))
```

The JavaScript, Python, Rust and Julia implementations use double precision.
Load the Julia module with `include("julia/elliptic.jl")` then `using .Elliptic`.
Out-of-domain or non-finite inputs raise exceptions in JavaScript, Python and Julia.
Rust returns `Result<f64, &'static str>`. Wolfram Language returns `$Failed`.

## How the calculation works

Start with $a = 1$, $b = q$, $r = (1 + q^2)/2$ and weight $w = 1$. Each iteration
subtracts $w((a - b)/2)^2$ from $r$, replaces $(a, b)$ by $((a + b)/2, \sqrt{ab})$
and doubles $w$. The [arithmetic–geometric mean identities](https://dlmf.nist.gov/19.8#i)
give $K = \pi/(2M)$ for the common limit $M$ of $a$ and $b$, and $E/K$ is the limit of $r$.
The code stops when $\lvert a - b\rvert \le 2^{-52} a$ and takes the average for $M$. It handles
$q = 0$ separately and skips the $r$ corrections for $K$.

The system functions in SymPy and Wolfram Language take a parameter $m = k^2$.
Load `symbolic.elliptic` in Python or `Get["wolfram/Elliptic.wl"]` in Wolfram
Language for the modulus convention. Symbolic variables in SymPy must satisfy
the domains above. The symbolic formula for $q$ uses $m = 1 - q^2$. For small
numerical $q$, that parameter can round to 1 during evaluation. Reflecting
$\theta$ about $\pi/4$ rewrites the denominator as $q\sqrt{1 - (1 - 1/q^2) \sin^2 \theta}$.
For $0 < q < 1/2$ the numerical arguments in SymPy and exact arguments in
Wolfram Language therefore use the parameter $1 - 1/q^2$ and divide the result
by $q$. Machine inputs in Wolfram Language use the mean iteration directly.

## Checks

Run each suite independently from the repository root.

```sh
npm test
python3 -m unittest discover -s tests -p 'test_elliptic.py'
rustc --test rust/elliptic.rs -o /tmp/mathkit-elliptic && /tmp/mathkit-elliptic
julia --startup-file=no tests/elliptic.jl
wolframscript -file tests/elliptic.wl
python3 symbolic/elliptic.py
lean lean/Elliptic.lean
```

The double-precision tests compare against 1,024-panel midpoint quadrature
through $\lvert k\rvert = 0.999$ within $10^{-14}$ relative error. Near $\lvert k\rvert = 1$ they use the
[expansions at the singularity](https://dlmf.nist.gov/19.12). With $z = \log(4/q)$
the first terms are $K \approx z + q^2(z - 1)/4$ and $E \approx 1 + q^2(z - 1/2)/2$.
The tolerance is $3 \times 10^{-15}$ relative for $K$ and about $3 \times 10^{-15}$ absolute for $E$.
For $q \le 10^{-12}$ the tests use $\log 4 - \log q$ alone for $K$ and a relative tolerance
of $2 \times 10^{-15}$. Wolfram tests use $10^{-13}$ relative tolerance for numerical values.
SymPy checks the derivatives and compares the transformed expression with
the conventional parameter and the logarithmic limit.

[Lean](../lean/Elliptic.lean) proves the factored complement identity and
shows that each mean iteration at least halves the gap for non-negative
ordered inputs. It also proves by induction that the running $r$ plus the
weighted differences of squares of successive mean pairs equals its initial
value. These checks cover exact arithmetic. They leave the integral identities,
convergence to the integrals and floating-point error outside the proof.
