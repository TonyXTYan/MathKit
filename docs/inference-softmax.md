# Noisy measurement inference and inspectable softmax

**Since 2 January 2027** some of what this page calls missing is there: networks with a hidden layer and their training, a canvas to draw digits on, and a
[lab](digit-network.md) with its own guide. The rest is Dot's record of 31 December 2026, and holds for the functions that it describes.

Partial implementation of #17 (noisy measurement inference) and #24
(digit classifier). This is a bounded, reproducible statistical backend;
it is not a general ML framework, a real handwritten digit recogniser,
an optimizer for arbitrary neural nets or a published UI. The synthetic
classification experiment is explicitly separate from real handwriting.

## Gaussian and Poisson mean models

The JavaScript entry point is `@tonyxtyan/mathkit/probability`.
Samples are 1–4096 independent observations from the chosen model.
Gaussian observations and mean μ are finite and within ±10^6, with
known σ in [10^−6,10^6]. `gaussianMeanLikelihood(samples,mu,sigma)`
returns count, sample mean estimate, log-likelihood, score (derivative
with respect to μ), Fisher information I and standard error of the mean:

    ℓ(μ) = −n log(σ√(2π)) − Σ_i (x_i−μ)^2/(2σ²)
    score = Σ_i (x_i−μ)/σ²
    μ_hat = Σ_i x_i/n, I(μ)=n/σ², SE=σ/√n.

The log-likelihood is computed on standardized residuals, not by
subtracting raw large squares. Nonoverlapping expansions preserve the signed sum for the mean. The score is evaluated as the equivalent exact numerator Σxᵢ−nμ divided by σ², not as a sum of individually rounded residuals. Squared residuals use an expanded scalar sum. `gaussianMeanFit` evaluates at the
sample estimate and returns the 95% interval μ_hat±1.959963984540054 SE.
For independent Gaussian observations with known σ this is a
normal-theory confidence interval with nominal 95% coverage (not a
predictive interval for a new observation, not valid automatically
when σ is estimated or noise correlated). The true mathematical
score is zero at the exact mean; its finite binary64 evaluation
can be nonzero when that mean is rounded.

Poisson observations must be integer counts in [0,4096].
`poissonMeanLikelihood(samples,lambda)` supports μ=λ=0 as a boundary
and positive λ∈[10^−6,10^6], evaluating

    ℓ(λ)=Σ_i(k_i log λ−λ−log(k_i!))
    score=Σ_i k_i/λ−n, I(λ)=n/λ, SE=√(λ/n).

The interior score uses the equivalent (Σkᵢ−nλ)/λ with a product residual, so a stored mean near the exact MLE need not report a false zero. The factorial logs are tabulated once up to the largest count via a
finite sum, not huge factorials. `poissonMeanFit` evaluates at
λ_hat=Σ_i k_i/n; its interior SE is the plug-in value. At λ=0,
all-zero observations have log-likelihood 0 and status zero-boundary;
a positive observed count is impossible-at-zero, represented by
null log-likelihood (mathematically −∞), not a finite fabricated
value. Both boundary cases have null score, Fisher and SE; interior
regularity/normal-error approximations do not apply. No generic
Poisson confidence interval or small-count coverage is asserted.

## Inspectable layer and stable categorical loss

`denseLayer(weights,bias,input,activation='linear'|'relu')`
returns a snapshot of input, exact computed affine preactivation,
and activation vector. Weight matrix is rows (output units) ×
columns (input features); 1–16 outputs and 1–64 features.
Weights/bias finite ±1000; input finite ±10^6. The dot sums, including bias, retain product residuals in a nonoverlapping expansion. Multiple layers can be composed by passing
the previous activation to the next one within declared bounds.
All outputs are snapshots rather than a decorative approximation;
the input matrices are not mutated by a layer or training step.

```js
import { denseLayer, stableSoftmax, softmaxCrossEntropy }
  from '@tonyxtyan/mathkit/probability';
const h = denseLayer([[1,2],[-1,0]], [0,1], [2,3], 'relu');
// preActivation [8,-1]; activation [8,0]
const out = denseLayer([[.5,2],[-.5,1]], [0,1], h.activation);
// activation [4,-3]
stableSoftmax(out.activation).prediction; // 0
softmaxCrossEntropy([1000,-1000], 1).loss; // 2000, finite
```

Stable softmax accepts 2–16 logits within ±10^12. It subtracts
m=max logits before exponentiation, with positive denominator
Σ exp(z_i−m)≥1. Returns probabilities, log probabilities,
prediction (smallest zero-based index for ties), maxLogit and
logNormalizerOffset. The log probabilities are computed directly
from shifted logits minus log denominator, not log of potentially
underflowed probabilities. The log denominator uses log1p of the sum of exponentials excluding one maximal term, so a confident prediction can retain a nonzero loss even when p_y rounds to 1. Cross-entropy for one class y returns loss −log p_y and gradient p−onehot(y). The target component is computed as minus the sum of other probabilities, avoiding subtraction from 1.
Logits are not calibrated class probabilities and the synthetic
accuracy is not measured generalisation to real handwritten data.

## Linear softmax training reference

`linearSoftmaxBatch(W,b,X,Y)` computes mean categorical loss,
accuracy, mean weight/bias gradients, prediction count, safe rate.
Shapes: K=2–16 classes, d=1–64 features, n=1–512 examples,
feature vectors within ±1000, labels integers in [0,K−1].
Cross-entropy is convex in this affine parameterisation; no matrix
inverse is needed, and rank deficiency does not invalidate the
gradient (unique minimizer is not asserted). Batch weight/bias gradient accumulators use signed product expansions before averaging.

The exact reference update is

    W_kj <- W_kj − η mean_i[(p_ik−onehot(y_i)_k) x_ij]
    b_k  <- b_k  − η mean_i[p_ik−onehot(y_i)_k].

Include bias as a constant-one feature: x̃_i=(x_i,1). For the
softmax Hessian in logit space, the quadratic form is
Var_p(v)=Σ p_k v_k²−(Σ p_k v_k)² ≤ Σ v_k².
Cauchy yields a bound for the affine parameter direction, hence
L ≤ mean_i ||x̃_i||² for the batch loss; we use the upper bound
L_bound=mean_i(1+||x_i||²) >0. The reported safeRate=1/L_bound.
`linearSoftmaxStep` enforces 0<η≤safeRate, returns new bounded
weights/bias and previous batch metrics. Under exact differentiable
loss, the Hessian bound/descent lemma gives
loss_next≤loss_old−(η/2)||gradient||² for this step.
This is not a guarantee about finite binary64 rounding, convergence
to a unique solution, arbitrary multilayer training or accuracy.

## Reproducible synthetic digits (not handwriting)

`tests/synthetic-digits.tsv` is original generated **seven-segment**
5×7 binary glyphs, 35 features, labels zero–nine. Source generator:
`symbolic/inference_softmax.py`. The patterns are explicitly
constructed from seven horizontal/vertical segments; train consists
of ten clean prototypes and three deterministic distinct single-bit
perturbations per class (40 examples). Held-out consists of four
other deterministic single-bit perturbations per class (40).
Pixel vectors are globally disjoint across train/held-out even for
different labels; the generator avoids ambiguous duplicate patterns.
No external digit dataset, no pretrained download, no provenance
or license uncertainty, no real handwritten-generalisation claim.

Tests actually train ten affine outputs with softmax from all-zero
weights/bias for 180 deterministic full-batch steps, η=0.0679245283
(90% of the conservative safe rate). NumPy independent model's
training mean loss from 2.30258509 to 0.76371033; training accuracy
40/40, held-out 39/40 (one synthetic 9 predicted as 3), held-out loss 0.89893636. These are **only
synthetic one-bit-perturbed seven-segment glyphs**. The held-out
set is not used in updates or step selection; no external validation
set, model selection or real handwriting data. Matching weights,
bias, loss checkpoints, train and held-out predictions are
checked in all four executable language reference tests.
Layer snapshots can be re-evaluated with modified inputs/weights
and original parameters remain unchanged; the future UI must
provide actual reversible editing, activation interventions,
undo/redo, reset, guided walkthrough and visual comparison.
Multilayer inference primitives exist; neural-network training,
handwritten canvas and calibration remain unimplemented.

## Proofs and independent tests

`lean/InferenceSoftmax.lean` provides exact rational finite
sum/mean/centered-SSE algorithms, Gaussian minimum and score
identity, Gaussian/Poisson Fisher and variance identities under
explicit model moment assumptions, positive/negative interior
Poisson score and zero-boundary log term, normalized weights and
shift-scale invariance, onehot/logit gradient, conditional log/exp
derivative identity, affine arithmetic and batch gradient
direction, covariance nonnegativity and upper bound, finite
Cauchy–Schwarz, augmented feature-norm batch Hessian bound,
safe-rate identity and conditional descent, exact Poisson numerator, anchored denominator and target-gradient complement identities. Standard calculus
exp/log differentiation and statistical model moments are
stated hypotheses; no formal binary64 or elementary distribution
coverage proof, no general neural-network generalization theorem.

`symbolic/inference_softmax.py` independently checks Gaussian,
Poisson and softmax derivatives using SymPy, computes likelihoods
with mpmath high precision including LogGamma for count factorials,
and independently trains/checks gradients with NumPy. Its rerun compares
numerical reference values within tolerance (different BLAS rounding is
permitted), while synthetic pixel vectors match byte-for-byte. The fixed
51 cases cover Gaussian/Poisson boundary, small/large scale and
saturation, cross entropy, affine shape and rank-deficient batch.
Independent seeded NumPy Gaussian simulation (seed 20261230, 20,000
trials, n=24, μ=1.25, σ=2) measured 95% interval coverage **0.95005**
and empirical/theoretical SE ratio **1.00126**. This is a test of that
known model, not a new production RNG path or a guarantee for other
likelihoods. The earlier finite-probability sampling draft is
independent; a later integration can reuse that RNG.

Strict independent exact stored-input and 450-digit cancellation checks include score cancellation under all sample permutations, a near-MLE Poisson numerator, an affine product residual of −2⁻⁵⁴, cancelling batch gradients and correct-class loss/gradient at gaps 40, 100 and 700. The four machine ports scale both factors by 2¹²⁸ before product transforms to protect relevant small products, then round the reduced expansion; WL instead recovers the exact stored machine rational with `SetPrecision[N[x, MachinePrecision], Infinity]` before exact cancellation-sensitive arithmetic; `Rationalize[x,0]` does not guarantee recovery of the bits (source-only; includes dedicated binary64 rational fixtures). No claim is made of correctly rounded transcendental values, universal relative accuracy for ill-conditioned/subnormal answers, or an exact floating-point proof. Ordinary parity tolerance 2×10^−10 max(1,|reference|), plus explicit
scale-aware score tolerance for rounded Gaussian mean fit;
finite differences for unsaturated classifier tested to 10^−8.
Full commands:
- `npm test`; `python3 -m unittest discover -s tests -p 'test_*.py'`
- `rustc --test rust/inference_softmax.rs -o /tmp/inference-test && /tmp/inference-test`
- `julia --startup-file=no tests/inference_softmax.jl`
- `python3 symbolic/inference_softmax.py` (optional NumPy/SymPy/mpmath;
  independent checks, not normal test dependencies).
- `lean lean/InferenceSoftmax.lean`
- Optional `wolframscript -file tests/inference_softmax.wl` supplied
  but runtime absent and **unrun**.

Corrected local informational CPU median: 327.43 ms for the 180-step synthetic training reference, Node 24.24.0, AMD EPYC 9V74, seven measured runs after warm-up (304.95–502.66 ms). This is a local observation, not a cross-platform performance comparison. No GPU/SIMD speedup claim; this tiny
bounded educational model is cheap on CPU. Larger batched matrices,
real handwriting/image datasets and trained neural-network paths
would warrant validated SIMD/WebGPU kernels and measured parity.
Remaining #17: seeded production observation generation, uncertainty
coverage for other models, bootstrap/Bayesian, correlated noise;
#24: real handwriting validation, richer model/hidden training
and full interactive editor/controls/accessibility. No Pages activation.
