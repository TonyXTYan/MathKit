// Complete Legendre elliptic integrals on the real branch, with modulus k (parameter m = k²).

function complement(k) {
  if (!Number.isFinite(k) || Math.abs(k) > 1) throw new RangeError('Expected a modulus in [−1, 1]');
  // Factoring 1 − k² preserves the distance from the singularity near either endpoint.
  return Math.sqrt((1 - k) * (1 + k));
}

// Gauss's arithmetic–geometric mean M(1, k′), DLMF §19.8(i).
// K = π/(2M), E/K = 1 − k²/2 − Σ_{n≥0} 2ⁿ ((aₙ − bₙ)/2)².
function complete(kPrime, secondKind = false) {
  if (kPrime === 0) return secondKind ? 1 : Infinity;
  let a = 1;
  let b = kPrime;
  let ratio = secondKind ? (1 + kPrime * kPrime) / 2 : 1;
  for (let weight = 1; Math.abs(a - b) > Number.EPSILON * a; weight *= 2) {
    if (secondKind) ratio -= weight * ((a - b) / 2) ** 2;
    [a, b] = [(a + b) / 2, Math.sqrt(a * b)];
  }
  return Math.PI * ratio / (a + b);
}

/** K(k) = ∫₀^{π/2} (1 − k² sin² θ)^(−1/2) dθ for |k| ≤ 1, with K(±1) = +∞. */
export function ellipticK(k) {
  return complete(complement(k));
}

/** E(k) = ∫₀^{π/2} √(1 − k² sin² θ) dθ for |k| ≤ 1, with E(±1) = 1. */
export function ellipticE(k) {
  return complete(complement(k), true);
}

/**
 * K(k) given the complementary modulus k′ = √(1 − k²) in [0, 1]. Returns +∞ at k′ = 0.
 * Use this when k′ is known directly and k would round to one.
 */
export function ellipticKFromComplement(kPrime) {
  if (!Number.isFinite(kPrime) || kPrime < 0 || kPrime > 1) {
    throw new RangeError('Expected a complementary modulus in [0, 1]');
  }
  return complete(kPrime);
}
