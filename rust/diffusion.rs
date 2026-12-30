//! Centred periodic diffusion with constant scalar diffusivity. See docs/diffusion.md.

pub struct Spectrum {
    sizes: Vec<usize>,
    weights: Vec<f64>,
    pub fastest: Vec<usize>,
    pub max_rate: f64,
    pub max_step: f64,
}

fn positive(x: f64) -> Result<f64, &'static str> {
    (x.is_finite() && x > 0.0)
        .then_some(x)
        .ok_or("Expected a finite positive scale")
}

fn rate(sizes: &[usize], weights: &[f64], mode: &[usize]) -> Result<f64, &'static str> {
    if sizes.len() != mode.len() {
        return Err("Wrong mode dimension");
    }
    let mut sum = 0.0;
    for ((&n, &w), &k) in sizes.iter().zip(weights).zip(mode) {
        if k >= n {
            return Err("Mode outside the grid");
        }
        if k > 0 {
            let angle = std::f64::consts::PI * (k.min(n - k) as f64 / n as f64);
            sum += positive(w * (4.0 * angle.sin().powi(2)))?;
        }
    }
    sum.is_finite().then_some(sum).ok_or("Decay rate overflows")
}

impl Spectrum {
    /// Decay rate of a mode indexed from zero on each axis.
    pub fn rate(&self, mode: &[usize]) -> Result<f64, &'static str> {
        rate(&self.sizes, &self.weights, mode)
    }
}

/// Spectrum and sharp modal forward Euler step limit on a rectangular grid.
pub fn periodic_diffusion(
    shape: &[usize],
    spacing: &[f64],
    diffusivity: f64,
) -> Result<Spectrum, &'static str> {
    positive(diffusivity)?;
    if shape.is_empty() || shape.len() != spacing.len() {
        return Err("Specify one spacing per periodic axis");
    }
    if shape.iter().any(|&n| n < 2 || n as u64 >= (1_u64 << 53)) {
        return Err("Expected 2 to 2^53 - 1 cells per axis");
    }
    let weights: Vec<f64> = spacing
        .iter()
        .map(|&h| {
            positive(h)?;
            positive(diffusivity / h / h)
        })
        .collect::<Result<_, _>>()?;
    let fastest: Vec<usize> = shape.iter().map(|n| n / 2).collect();
    let max_rate = rate(shape, &weights, &fastest)?;
    Ok(Spectrum {
        sizes: shape.to_vec(),
        weights,
        fastest,
        max_rate,
        max_step: positive(2.0 / max_rate)?,
    })
}

/// Signed Fourier amplitude multiplier for one Euler step.
pub fn diffusion_gain(rate: f64, step: f64) -> Result<f64, &'static str> {
    let product = rate * step;
    if !(rate >= 0.0 && step >= 0.0 && product.is_finite()) {
        return Err("Expected a non-negative rate and step with a finite product");
    }
    Ok(1.0 - product)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_modes_of_a_mixed_grid() {
        let g = periodic_diffusion(&[5, 4], &[1.0, 0.5], 1.0).unwrap();
        let mut maximum = 0.0_f64;
        for k in 0..5 {
            for j in 0..4 {
                let stencil =
                    |k, n| 2.0 - 2.0 * (std::f64::consts::TAU * k as f64 / n as f64).cos();
                let r = stencil(k, 5) + 4.0 * stencil(j, 4);
                assert!((g.rate(&[k, j]).unwrap() - r).abs() < 3e-14);
                maximum = maximum.max(r);
            }
        }
        assert!((maximum - g.max_rate).abs() < 3e-14);
        assert!(diffusion_gain(maximum, g.max_step * 1.00001).unwrap() < -1.0);
    }

    #[test]
    fn extreme_scales() {
        let odd = periodic_diffusion(&[3], &[1.0], 5e307).unwrap();
        assert!((odd.max_rate / 1.5e308 - 1.0).abs() < 2e-15);
        assert_eq!(odd.rate(&[1]), odd.rate(&[2]));
        let gain = diffusion_gain(odd.max_rate, odd.max_step).unwrap();
        assert!((gain + 1.0).abs() < 2e-15);
        for scale in [1e-200, 1e200] {
            let even = periodic_diffusion(&[2], &[scale], scale).unwrap();
            assert!((even.max_step / (scale / 2.0) - 1.0).abs() < 2e-15);
        }
    }

    #[test]
    fn edge_and_invalid_inputs() {
        let g = periodic_diffusion(&[8, 6], &[1.0, 1.0], 1.0).unwrap();
        assert_eq!(g.fastest, [4, 3]);
        assert_eq!(g.max_step, 0.25);
        assert_eq!(
            diffusion_gain(g.rate(&[0, 0]).unwrap(), g.max_step),
            Ok(1.0)
        );
        assert_eq!(diffusion_gain(g.max_rate, g.max_step), Ok(-1.0));
        assert!(g.rate(&[8, 0]).is_err());
        assert!(g.rate(&[0]).is_err());
        assert!(periodic_diffusion(&[1], &[1.0], 1.0).is_err());
        assert!(periodic_diffusion(&[2], &[0.0], 1.0).is_err());
        assert!(diffusion_gain(4.0, 1e308).is_err());
    }
}
