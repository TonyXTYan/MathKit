//! Fixed steps for the real vector system y′ = f(t, y). See docs/ode.md.

type StepResult = Result<Vec<f64>, &'static str>;

fn validate(values: &[f64], size: usize) -> Result<(), &'static str> {
    if values.len() != size || size == 0 {
        return Err("Expected a non-empty vector with the same length as the state");
    }
    if !values.iter().all(|v| v.is_finite()) {
        return Err("Expected finite numbers throughout the step");
    }
    Ok(())
}

fn step(
    mut f: impl FnMut(f64, &[f64]) -> Vec<f64>,
    t: f64,
    y: &[f64],
    h: f64,
    fourth_order: bool,
) -> StepResult {
    validate(y, y.len())?;
    let end = t + h;
    if !t.is_finite() || !h.is_finite() || !end.is_finite() {
        return Err("Expected finite step and times");
    }
    if h == 0.0 {
        return Ok(y.to_vec());
    }
    let mid = t + h / 2.0;
    if mid == t || mid == end {
        return Err("Time step is too small to resolve its midpoint");
    }

    let mut slope = |time, point: &[f64]| -> StepResult {
        let k = f(time, point);
        validate(&k, y.len())?;
        Ok(k)
    };
    let shift = |dt: f64, k: &[f64]| -> StepResult {
        let point: Vec<_> = y.iter().zip(k).map(|(x, v)| x + dt * v).collect();
        validate(&point, y.len())?;
        Ok(point)
    };
    let k1 = slope(t, y)?;
    let k2 = slope(mid, &shift(h / 2.0, &k1)?)?;
    if !fourth_order {
        return shift(h, &k2);
    }

    let k3 = slope(mid, &shift(h / 2.0, &k2)?)?;
    let k4 = slope(end, &shift(h, &k3)?)?;
    let mean: Vec<_> = (0..y.len())
        .map(|i| k1[i] / 6.0 + k2[i] / 3.0 + k3[i] / 3.0 + k4[i] / 6.0)
        .collect();
    shift(h, &mean)
}

/// Advance y from t to t + h by the explicit midpoint method (order two).
pub fn midpoint_step(
    f: impl FnMut(f64, &[f64]) -> Vec<f64>,
    t: f64,
    y: &[f64],
    h: f64,
) -> StepResult {
    step(f, t, y, h, false)
}

/// Advance y from t to t + h by classical Runge–Kutta (order four).
pub fn rk4_step(f: impl FnMut(f64, &[f64]) -> Vec<f64>, t: f64, y: &[f64], h: f64) -> StepResult {
    step(f, t, y, h, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    type Method = fn(fn(f64, &[f64]) -> Vec<f64>, f64, &[f64], f64) -> StepResult;
    const METHODS: [Method; 2] = [midpoint_step, rk4_step];

    fn oscillator(t: f64, y: &[f64]) -> Vec<f64> {
        vec![y[1], t - y[0]]
    }

    fn error(advance: Method, n: usize) -> f64 {
        let mut y = vec![1.0, 0.0];
        let h = 1.0 / n as f64;
        for i in 0..n {
            y = advance(oscillator, i as f64 * h, &y, h).unwrap();
        }
        // x″ + x = t, with x(0) = 1 and x′(0) = 0.
        let (s, c) = 1.0_f64.sin_cos();
        (y[0] - (1.0 + c - s)).hypot(y[1] - (1.0 - s - c))
    }

    #[test]
    fn forced_oscillator() {
        for (advance, ratio, reference, bound) in [
            (METHODS[0], 4.0, [0.995, -0.095], 6e-4),
            (METHODS[1], 16.0, [0.9951708333333333, -0.0948375], 8e-8),
        ] {
            let y = advance(oscillator, 0.0, &[1.0, 0.0], 0.1).unwrap();
            assert!((y[0] - reference[0]).hypot(y[1] - reference[1]) < 1e-15);
            let fine = error(advance, 20);
            assert!(fine < bound);
            assert!((error(advance, 10) / fine / ratio - 1.0).abs() < 0.01);
        }
    }

    #[test]
    fn backwards_and_zero_steps() {
        for (advance, bound) in [(METHODS[0], 3e-4), (METHODS[1], 2e-8)] {
            let mut y = vec![1.0];
            for i in 0..20 {
                y = advance(|_, p| vec![p[0].powi(2)], -(i as f64) / 20.0, &y, -0.05).unwrap();
            }
            assert!((y[0] - 0.5).abs() < bound); // y(t) = 1/(1−t)
            assert_eq!(advance(|_, _| unreachable!(), 0.0, &y, 0.0).unwrap(), y);
        }
    }

    #[test]
    fn invalid_data_and_overflow() {
        for advance in METHODS {
            assert!(advance(oscillator, 0.0, &[], 1.0).is_err());
            assert!(advance(oscillator, 0.0, &[f64::NAN, 0.0], 1.0).is_err());
            assert!(advance(|_, _| vec![1.0, 2.0], 0.0, &[1.0], 1.0).is_err());
            assert!(advance(|t, _| vec![1.0 / (0.5 - t)], 0.0, &[1.0], 1.0).is_err());
            assert!(advance(|_, _| vec![f64::MAX], 0.0, &[1.0], 4.0).is_err());
            assert!(advance(oscillator, f64::NAN, &[1.0, 0.0], 1.0).is_err());
            assert!(advance(oscillator, 0.0, &[1.0, 0.0], f64::INFINITY).is_err());
            assert!(advance(oscillator, 1e20, &[1.0, 0.0], 1.0).is_err());
        }
    }
}
