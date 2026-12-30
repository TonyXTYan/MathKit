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
        max_step: Method::Euler.step_limit(max_rate)?,
    })
}

/// Explicit time integration for one decaying Fourier mode.
#[derive(Clone, Copy, Debug)]
pub enum Method {
    Euler,
    Heun,
    Rk4,
}

impl Method {
    /// Largest stable modal step for the maximum decay rate on the grid.
    pub fn step_limit(self, max_rate: f64) -> Result<f64, &'static str> {
        let radius = match self {
            Self::Euler | Self::Heun => 2.0,
            // Real root of x³ - 4x² + 12x - 24.
            Self::Rk4 => 2.785293563405282,
        };
        positive(radius / positive(max_rate)?)
    }

    /// Signed Fourier amplitude multiplier for one explicit step.
    pub fn gain(self, rate: f64, step: f64) -> Result<f64, &'static str> {
        let x = rate * step;
        if !(rate >= 0.0 && step >= 0.0 && x.is_finite()) {
            return Err("Expected a non-negative rate and step with a finite product");
        }
        match self {
            Self::Euler => Ok(1.0 - x),
            Self::Heun => positive(1.0 + x * (x / 2.0 - 1.0)),
            Self::Rk4 => positive(1.0 + x * (x * (0.5 + x * ((x - 4.0) / 24.0)) - 1.0)),
        }
    }
}

/// Signed Fourier amplitude multiplier for one Euler step.
pub fn diffusion_gain(rate: f64, step: f64) -> Result<f64, &'static str> {
    Method::Euler.gain(rate, step)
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
    fn runge_kutta_steps() {
        for n in [2, 3, 5, 8, 13] {
            let g = periodic_diffusion(&[n], &[0.5], 1.3).unwrap();
            let r = g.max_rate;
            assert_eq!(Method::Heun.step_limit(r), Ok(g.max_step));
            for m in [Method::Heun, Method::Rk4] {
                let dt = m.step_limit(r).unwrap();
                assert_eq!(m.gain(0.0, dt), Ok(1.0));
                assert!((m.gain(r, dt).unwrap() - 1.0).abs() < 3e-15);
                assert!(m.gain(r, 0.999 * dt).unwrap() < 1.0);
                assert!(m.gain(r, 1.001 * dt).unwrap() > 1.0);
                for k in 0..n {
                    let u = m.gain(g.rate(&[k]).unwrap(), dt).unwrap();
                    assert!(0.0 < u && u <= 1.0 + 3e-15);
                }
                assert!(m.gain(1e200, 1.0).is_err());
                assert!(m.step_limit(0.0).is_err());
                assert!(m.step_limit(f64::INFINITY).is_err());
            }
        }
        assert_eq!(Method::Heun.gain(1.0, 1.0), Ok(0.5));
        assert_eq!(Method::Rk4.gain(1.0, 1.0), Ok(0.375));
        let large = Method::Rk4.gain(2e77, 1.0).unwrap();
        assert!((large / (1e308 / 1.5) - 1.0).abs() < 2e-15);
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
