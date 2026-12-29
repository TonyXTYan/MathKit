//! Fixed-grid comparisons. A step accepts a borrowed right-hand side.
//! Adapt generic steps with |f,t,y,h| ode::rk4_step(f,t,y,h).
use std::time::Instant;

type Checked<T> = Result<T, &'static str>;
pub type Field<'a> = dyn FnMut(f64, &[f64]) -> Vec<f64> + 'a;
type Observer<'a> = dyn FnMut(&[f64]) -> Vec<f64> + 'a;
fn finite(x: f64) -> Checked<f64> {
    x.is_finite().then_some(x).ok_or("Expected finite values")
}
fn check(v: &[f64], n: usize) -> Checked<()> {
    if n == 0 || v.len() != n || v.iter().any(|x| !x.is_finite()) {
        return Err("Invalid vector");
    }
    Ok(())
}
fn dist(a: &[f64], b: &[f64]) -> Checked<f64> {
    finite(a.iter().zip(b).fold(0.0, |s, (x, y)| s.hypot(x - y)))
}

#[derive(Debug)]
pub struct Response {
    pub real: f64,
    pub imag: f64,
    pub gain: f64,
}
pub fn stability_response(
    mut step: impl FnMut(&mut Field<'_>, f64, &[f64], f64) -> Checked<Vec<f64>>,
    re: f64,
    im: f64,
) -> Checked<Response> {
    finite(re)?;
    finite(im)?;
    let mut field = |_: f64, x: &[f64]| vec![re * x[0] - im * x[1], im * x[0] + re * x[1]];
    let out = step(&mut field, 0., &[1., 0.], 1.)?;
    check(&out, 2)?;
    Ok(Response {
        real: out[0],
        imag: out[1],
        gain: finite(out[0].hypot(out[1]))?,
    })
}

pub fn convergence_order(coarse: f64, fine: f64, ratio: f64) -> Checked<f64> {
    if finite(coarse)? <= 0. || finite(fine)? <= 0. || finite(ratio)? <= 1. {
        return Err("Invalid refinement data");
    }
    finite((coarse.ln() - fine.ln()) / ratio.ln())
}

/// Frobenius norm of MᵀJM − J, grouped (q,p) ordering.
pub fn symplectic_defect(a: &[Vec<f64>]) -> Checked<f64> {
    let n = a.len();
    let d = n / 2;
    if n == 0 || n % 2 != 0 {
        return Err("Expected even order");
    }
    for row in a {
        check(row, n)?;
    }
    let mut err = 0.0_f64;
    for i in 0..n {
        for j in i + 1..n {
            let value = (0..d)
                .map(|k| a[k][i] * a[d + k][j] - a[d + k][i] * a[k][j])
                .sum::<f64>();
            err = err.hypot(value - if j == i + d { 1. } else { 0. });
        }
    }
    finite(std::f64::consts::SQRT_2 * err)
}

#[derive(Debug)]
pub struct Report {
    pub state: Vec<f64>,
    pub error: f64,
    pub relative_error: Option<f64>,
    pub peak_drift: Vec<f64>,
    pub evaluations: usize,
    pub seconds: f64,
    pub reverse_error: Option<f64>,
}

pub fn benchmark_solver(
    mut step: impl FnMut(&mut Field<'_>, f64, &[f64], f64) -> Checked<Vec<f64>>,
    mut f: impl FnMut(f64, &[f64]) -> Vec<f64>,
    t: f64,
    initial: &[f64],
    target: f64,
    steps: usize,
    exact: &[f64],
    mut observe: Option<&mut Observer<'_>>,
    reverse: bool,
) -> Checked<Report> {
    let n = initial.len();
    check(initial, n)?;
    check(exact, n)?;
    let h = finite((finite(target)? - finite(t)?) / steps as f64)?;
    if t + h == t || target - h == target {
        return Err("Unresolvable step");
    }
    let mut state = initial.to_vec();
    let base = if let Some(obs) = &mut observe {
        let b = obs(initial);
        check(&b, b.len())?;
        b
    } else {
        vec![]
    };
    let mut peak_drift = vec![0.0_f64; base.len()];
    let mut evaluations = 0;
    let mut counted = |s: f64, x: &[f64]| {
        evaluations += 1;
        f(s, x)
    };
    let start = Instant::now();
    for i in 0..steps {
        state = step(&mut counted, finite(t + i as f64 * h)?, &state, h)?;
        check(&state, n)?;
        if let Some(obs) = &mut observe {
            let values = obs(&state);
            check(&values, base.len())?;
            for (j, &x) in values.iter().enumerate() {
                peak_drift[j] = peak_drift[j].max(finite((x - base[j]).abs())?);
            }
        }
    }
    let seconds = start.elapsed().as_secs_f64();
    let error = dist(&state, exact)?;
    let size = finite(exact.iter().copied().fold(0.0, f64::hypot))?;
    let relative_error = if size == 0. {
        None
    } else {
        Some(finite(error / size)?)
    };
    let reverse_error = if reverse {
        let mut back = state.clone();
        for i in 0..steps {
            back = step(&mut f, finite(target - i as f64 * h)?, &back, -h)?;
            check(&back, n)?;
        }
        Some(dist(&back, initial)?)
    } else {
        None
    };
    Ok(Report {
        state,
        error,
        relative_error,
        peak_drift,
        evaluations,
        seconds,
        reverse_error,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn euler(f: &mut Field<'_>, t: f64, y: &[f64], h: f64) -> Checked<Vec<f64>> {
        Ok(f(t, y).iter().zip(y).map(|(a, b)| a * h + b).collect())
    }
    #[test]
    fn response() {
        let z = stability_response(euler, -1., 2.).unwrap();
        assert_eq!((z.real, z.imag, z.gain), (0., 2., 2.));
        assert!((convergence_order(0.04, 0.01, 2.).unwrap() - 2.).abs() < 1e-12);
        assert_eq!(
            symplectic_defect(&[vec![1., 3.], vec![0., 1.]]).unwrap(),
            0.
        );
        assert!(symplectic_defect(&[vec![1.]]).is_err());
        assert!(convergence_order(0., 1., 2.).is_err());
    }
    #[test]
    fn euler_oscillator() {
        let b = benchmark_solver(
            euler,
            |_, y| vec![y[1], -y[0]],
            0.,
            &[1., 0.],
            1.,
            2,
            &[1f64.cos(), -1f64.sin()],
            Some(&mut |y| vec![y[0] * y[0] + y[1] * y[1]]),
            true,
        )
        .unwrap();
        assert_eq!(b.evaluations, 2);
        assert_eq!(b.state, [0.75, -1.]);
        assert_eq!(b.peak_drift, [0.5625]);
        assert_eq!(b.reverse_error, Some(0.5625));
    }
}
