# Two experiments with periodic curves

Run the examples from the MathKit root. Each point represents the complex number $x + iy$.

## When does the knot close?

Compare the ratios 3:2 and 6:4. Both produce the same path. The second traces it twice
in one unit of time. For positive integer frequencies $p$ and $q$ the two oscillators first
repeat together after $1/\gcd(p,q)$ cycles. A crossing alone does not establish a repeat.

```js
import { lissajous } from './js/analysis/index.js';

const curve = t => lissajous(t, 3, 2, 0.4);
const samples = Array.from({ length: 32 }, (_, j) => curve(j / 32));
```

The coordinates are $\sin(2\pi pt + \text{phase})$ and $\sin(2\pi qt)$. Try equal frequencies and vary
the phase in radians from zero to $\pi/2$ to turn a diagonal line into a circle.

## How many epicycles does it take?

Continue with the samples above. Keep the largest coefficients first and measure
the error at a time between samples.

```js
import { fourierCoefficients, fourierPoint } from './js/analysis/index.js';

const terms = fourierCoefficients(samples);
const radius = z => Math.hypot(z.x, z.y);
terms.sort((a, b) => radius(b) - radius(a));
const target = curve(0.37);
const errors = [1, 2, 3, 4].map(n => {
  const z = fourierPoint(terms.slice(0, n), 0.37);
  return Math.hypot(z.x - target.x, z.y - target.y);
});
```

Each sine splits into two counter-rotating exponentials, so four terms ($\pm 2$ and $\pm 3$)
suffice here. For other paths use equally spaced times and omit the duplicate endpoint.
The direct transform takes quadratic time and suits short sequences. It divides by the
sample count on analysis and sums without scaling on synthesis. Bin zero is the mean.
The even Nyquist bin rotates in the positive direction. Frequencies separated by the
sample count agree at every sample, so interpolation between samples can be ambiguous.

## Using the same curves in other languages

For $N$ samples $z_j$ at times $j/N$, the coefficient of frequency $k$ and the
reconstructed point at time $t$ in cycles are

```math
c_k = \frac{1}{N} \sum_j z_j \exp(-2\pi i k j/N) , \qquad z(t) = \sum_k c_k \exp(2\pi i k t) .
```

A positive frequency turns anticlockwise. The output
follows bin order with frequencies in $(-N/2, N/2]$. For example, four samples
give frequencies $0$, $1$, $2$ and $-1$ in that order. An empty set of terms gives
the origin.

The functions take `(t, p, q, phase)`, `(samples)` and `(terms, t)` respectively.
A point is the pair `(x, y)`. A term is the triple `(k, x, y)` where $x$ and $y$
are the real and imaginary parts of $c_k$.

| Language | How to load | Functions and data |
| --- | --- | --- |
| [Python](../python/fourier.py) | `from python.fourier import lissajous, fourier_coefficients, fourier_point` | Pass pairs or triples in a list. Results use tuples. |
| [Rust](../rust/fourier.rs) | Include as a module. | `lissajous`, `fourier_coefficients`, `fourier_point`. Use slices of tuples with `i64` frequencies and `f64` coordinates. Returns `Result<_, &'static str>`. |
| [Julia](../julia/fourier.jl) | `include("julia/fourier.jl")` then `using .Fourier` | `lissajous`, `fourier_coefficients`, `fourier_point`. Use vectors of tuples. |
| [Wolfram Language](../wolfram/Fourier.wl) | `Get["wolfram/Fourier.wl"]` | `Lissajous`, `FourierCoefficients`, `FourierPoint`. Use lists for pairs and triples. Exact inputs retain exact arithmetic. |
| [SymPy](../symbolic/fourier.py) | `from symbolic.fourier import lissajous, fourier_coefficients, fourier_point` | The Python calling convention with real symbols and exact integers or rationals. |

Use integer frequencies of magnitude below $2^{53}$. A negative frequency reverses
the corresponding oscillator. Phase defaults to zero except in Rust, where it
is required. Supply at least one sample and finite real coordinates, times and
phase. Invalid data raise exceptions in Python and Julia, return `Err` in Rust
and `$Failed` in Wolfram Language. In double precision, very large times can
lose their fractional part, and multiplying by a large frequency magnifies
timing errors.

For example, four samples equally spaced clockwise around the unit circle
give $c_{-1} = 1$ with every other coefficient zero. At $t = 1/8$ the point is
$(\sqrt{2}/2, -\sqrt{2}/2)$.

```python
from python.fourier import fourier_coefficients, fourier_point

terms = fourier_coefficients([(1, 0), (0, -1), (-1, 0), (0, 1)])
point = fourier_point(terms[-1:], 1/8)
```

## Checks

Run each suite independently from the repository root.

```sh
npm test
python3 -m unittest discover -s tests -p 'test_fourier.py'
rustc --test rust/fourier.rs -o /tmp/mathkit-fourier-tests && /tmp/mathkit-fourier-tests
julia --startup-file=no tests/fourier.jl
wolframscript -file tests/fourier.wl
python3 symbolic/fourier.py
lean lean/Fourier.lean
```

The numerical checks reconstruct samples for $N = 1, 7$ and 12 and verify
Parseval's identity $\sum_k \lvert c_k\rvert^2 = (1/N) \sum_j \lvert z_j\rvert^2$ with absolute tolerance $10^{-13}$.
The two-sample signal $(1, 0), (-1, 0)$ fixes the interpolation convention.
At $t = 1/4$ the positive Nyquist rotation gives $(0, 1)$. SymPy checks exact
inversion at $N = 1, 3$ and 4 for arbitrary real coordinates.

[Lean](../lean/Fourier.lean) checks closure given periodicity under the
two phase advances, the signed bin range and the positive Nyquist choice.
Its inversion theorem assumes the sample phase ratios are roots of
unity of order $N$, equal to one only for matching indices, with $N$ nonzero in the field.
These exact identities give no bound on floating-point error.
