//! Complete real elliptic integrals in the modulus convention. See docs/elliptic.md.

fn complement(k: f64) -> Result<f64, &'static str> {
    if !(-1.0..=1.0).contains(&k) {
        return Err("Expected a modulus in [-1, 1]");
    }
    Ok(((1.0 - k) * (1.0 + k)).sqrt())
}

// Arithmetic–geometric mean and the E/K correction, DLMF §19.8(i).
fn complete(k_prime: f64, second_kind: bool) -> f64 {
    if k_prime == 0.0 {
        return if second_kind { 1.0 } else { f64::INFINITY };
    }
    let (mut a, mut b, mut weight) = (1.0, k_prime, 1.0);
    let mut ratio = if second_kind {
        (1.0 + b * b) / 2.0
    } else {
        1.0
    };
    while (a - b).abs() > f64::EPSILON * a {
        if second_kind {
            ratio -= weight * ((a - b) / 2.0).powi(2);
        }
        (a, b) = ((a + b) / 2.0, (a * b).sqrt());
        weight *= 2.0;
    }
    std::f64::consts::PI * ratio / (a + b)
}

/// First kind, K(k), for |k| ≤ 1. Returns +∞ at either endpoint.
pub fn elliptic_k(k: f64) -> Result<f64, &'static str> {
    Ok(complete(complement(k)?, false))
}

/// Second kind, E(k), for |k| ≤ 1. Returns 1 at either endpoint.
pub fn elliptic_e(k: f64) -> Result<f64, &'static str> {
    Ok(complete(complement(k)?, true))
}

/// K(k) from k′ = √(1 − k²) in [0, 1], even when k would round to one.
pub fn elliptic_k_from_complement(k_prime: f64) -> Result<f64, &'static str> {
    if !(0.0..=1.0).contains(&k_prime) {
        return Err("Expected a complementary modulus in [0, 1]");
    }
    Ok(complete(k_prime, false))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    fn near(x: f64, y: f64, tolerance: f64) {
        assert!((x - y).abs() <= tolerance * y.abs(), "{} != {}", x, y);
    }

    #[test]
    fn endpoints() {
        assert_eq!(elliptic_k(0.0), Ok(FRAC_PI_2));
        assert_eq!(elliptic_e(0.0), Ok(FRAC_PI_2));
        assert_eq!(elliptic_k_from_complement(1.0), Ok(FRAC_PI_2));
        assert_eq!(elliptic_k_from_complement(0.0), Ok(f64::INFINITY));
        for k in [-1.0, 1.0] {
            assert_eq!(elliptic_k(k), Ok(f64::INFINITY));
            assert_eq!(elliptic_e(k), Ok(1.0));
        }
    }

    #[test]
    fn midpoint_quadrature() {
        let n = 1024;
        let h = FRAC_PI_2 / n as f64;
        for k in [0.125, 0.5, 0.9, 0.99, 0.999] {
            let (mut first, mut second) = (0.0, 0.0);
            for i in 0..n {
                let root = (1.0 - (k * ((i as f64 + 0.5) * h).sin()).powi(2)).sqrt();
                first += 1.0 / root;
                second += root;
            }
            for x in [k, -k] {
                near(elliptic_k(x).unwrap(), h * first, 1e-14);
                near(elliptic_e(x).unwrap(), h * second, 1e-14);
            }
            let q = (1.0 - k * k).sqrt();
            near(elliptic_k_from_complement(q).unwrap(), h * first, 1e-14);
        }
    }

    #[test]
    fn singularity() {
        // DLMF §19.12 to first order in r = k′².
        for power in [30, 40, 53] {
            let d = 2.0_f64.powi(-power);
            let r = 2.0 * d - d * d;
            let z = (4.0 / r.sqrt()).ln();
            near(elliptic_k(1.0 - d).unwrap(), z + r * (z - 1.0) / 4.0, 3e-15);
            near(
                elliptic_e(1.0 - d).unwrap(),
                1.0 + r * (z - 0.5) / 2.0,
                3e-15,
            );
        }
        for q in [1e-12, 1e-120, 1e-300, f64::from_bits(1)] {
            let z = 4.0_f64.ln() - q.ln();
            near(elliptic_k_from_complement(q).unwrap(), z, 2e-15);
        }
    }

    #[test]
    fn invalid() {
        for f in [elliptic_k, elliptic_e, elliptic_k_from_complement] {
            for x in [
                1.0 + f64::EPSILON,
                -2.0,
                f64::NAN,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ] {
                assert!(f(x).is_err());
            }
        }
        assert!(elliptic_k_from_complement(-f64::from_bits(1)).is_err());
    }
}
