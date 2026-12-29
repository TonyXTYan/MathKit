//! Explicit vector methods for y′ = f(t, y). See docs/adaptive.md.
type Checked<T> = Result<T, &'static str>;
type Vector = Vec<f64>;
type Row = &'static [f64];

struct Tableau {
    c: Row,
    a: &'static [Row],
    high: Row,
    low: Row,
}
const EULER: Tableau = Tableau {
    c: &[0.0],
    a: &[&[]],
    high: &[1.0],
    low: &[],
};

const HEUN: Tableau = Tableau {
    c: &[0.0, 1.0],
    a: &[&[], &[1.0]],
    high: &[1.0 / 2.0, 1.0 / 2.0],
    low: &[],
};

const RALSTON: Tableau = Tableau {
    c: &[0.0, 2.0 / 3.0],
    a: &[&[], &[2.0 / 3.0]],
    high: &[1.0 / 4.0, 3.0 / 4.0],
    low: &[],
};

const DOPRI5: Tableau = Tableau {
    c: &[0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0],
    a: &[
        &[],
        &[1.0 / 5.0],
        &[3.0 / 40.0, 9.0 / 40.0],
        &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
        &[
            19372.0 / 6561.0,
            -25360.0 / 2187.0,
            64448.0 / 6561.0,
            -212.0 / 729.0,
        ],
        &[
            9017.0 / 3168.0,
            -355.0 / 33.0,
            46732.0 / 5247.0,
            49.0 / 176.0,
            -5103.0 / 18656.0,
        ],
        &[
            35.0 / 384.0,
            0.0,
            500.0 / 1113.0,
            125.0 / 192.0,
            -2187.0 / 6784.0,
            11.0 / 84.0,
        ],
    ],
    high: &[
        35.0 / 384.0,
        0.0,
        500.0 / 1113.0,
        125.0 / 192.0,
        -2187.0 / 6784.0,
        11.0 / 84.0,
        0.0,
    ],
    low: &[
        5179.0 / 57600.0,
        0.0,
        7571.0 / 16695.0,
        393.0 / 640.0,
        -92097.0 / 339200.0,
        187.0 / 2100.0,
        1.0 / 40.0,
    ],
};

const RKF45: Tableau = Tableau {
    c: &[0.0, 1.0 / 4.0, 3.0 / 8.0, 12.0 / 13.0, 1.0, 1.0 / 2.0],
    a: &[
        &[],
        &[1.0 / 4.0],
        &[3.0 / 32.0, 9.0 / 32.0],
        &[1932.0 / 2197.0, -7200.0 / 2197.0, 7296.0 / 2197.0],
        &[439.0 / 216.0, -8.0, 3680.0 / 513.0, -845.0 / 4104.0],
        &[
            -8.0 / 27.0,
            2.0,
            -3544.0 / 2565.0,
            1859.0 / 4104.0,
            -11.0 / 40.0,
        ],
    ],
    high: &[
        16.0 / 135.0,
        0.0,
        6656.0 / 12825.0,
        28561.0 / 56430.0,
        -9.0 / 50.0,
        2.0 / 55.0,
    ],
    low: &[
        25.0 / 216.0,
        0.0,
        1408.0 / 2565.0,
        2197.0 / 4104.0,
        -1.0 / 5.0,
        0.0,
    ],
};

#[derive(Debug, Copy, Clone)]
pub enum Method {
    Dopri5,
    Rkf45,
    Bs,
}

#[derive(Debug, Copy, Clone)]
pub struct Options {
    pub method: Method,
    pub initial_step: Option<f64>,
    pub atol: f64,
    pub rtol: f64,
    pub max_steps: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            method: Method::Dopri5,
            initial_step: None,
            atol: 1e-9,
            rtol: 1e-6,
            max_steps: 10000,
        }
    }
}

#[derive(Debug)]
pub struct Solution {
    pub time: f64,
    pub state: Vec<f64>,
    pub accepted: usize,
    pub rejected: usize,
}

fn finite(x: f64) -> Checked<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err("Expected finite numbers throughout the step")
    }
}

fn check(x: &[f64], n: usize) -> Checked<()> {
    if n == 0 || n != x.len() || !x.iter().all(|v| v.is_finite()) {
        return Err("Expected a non-empty finite vector matching the state");
    }
    Ok(())
}

fn stage_time(t: f64, h: f64, end: f64, c: f64) -> Checked<f64> {
    if c == 0.0 {
        return Ok(t);
    }
    if c == 1.0 {
        return Ok(end);
    }
    let s = finite(t + c * h)?;
    if s == t || s == end {
        return Err("Step cannot resolve an interior stage");
    }
    Ok(s)
}

fn shifted(y: &[f64], z: &[f64]) -> Checked<Vector> {
    y.iter().zip(z).map(|(x, v)| finite(x + v)).collect()
}

fn rk(
    f: &mut impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
    end: f64,
    table: &Tableau,
) -> Checked<(Vector, Vector)> {
    let mut slopes = Vec::new();
    let increment = |row: &[f64], k: &[Vector]| -> Checked<Vector> {
        (0..y.len())
            .map(|i| finite(h * row.iter().zip(k).map(|(a, v)| a * v[i]).sum::<f64>()))
            .collect()
    };
    for (&c, row) in table.c.iter().zip(table.a) {
        let time = stage_time(t, h, end, c)?;
        let point = shifted(y, &increment(row, &slopes)?)?;
        let v = f(time, &point);
        check(&v, y.len())?;
        slopes.push(v);
    }
    let state = shifted(y, &increment(table.high, &slopes)?)?;
    let error = if table.low.is_empty() {
        vec![]
    } else {
        let diff: Vector = table
            .high
            .iter()
            .zip(table.low)
            .map(|(a, b)| a - b)
            .collect();
        increment(&diff, &slopes)?
    };
    Ok((state, error))
}

fn fixed(
    mut f: impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
    table: &Tableau,
) -> Checked<Vector> {
    check(y, y.len())?;
    let end = finite(finite(t)? + finite(h)?)?;
    if h == 0.0 {
        return Ok(y.to_vec());
    }
    if end == t {
        return Err("Step cannot advance time");
    }
    Ok(rk(&mut f, t, y, h, end, table)?.0)
}

pub fn euler_step(
    f: impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
) -> Checked<Vector> {
    fixed(f, t, y, h, &EULER)
}

pub fn heun_step(
    f: impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
) -> Checked<Vector> {
    fixed(f, t, y, h, &HEUN)
}

pub fn ralston_step(
    f: impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
) -> Checked<Vector> {
    fixed(f, t, y, h, &RALSTON)
}

// Fixed-depth Bulirsch–Stoer on increments to retain small differences.
fn extrapolate(
    f: &mut impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
    end: f64,
) -> Checked<(Vector, Vector)> {
    let first = f(t, y);
    check(&first, y.len())?;
    let mut midpoint = |n: usize| -> Checked<Vector> {
        let d = h / n as f64;
        let mut left = vec![0.0; y.len()];
        let mut right: Vector = first.iter().map(|v| d * v).collect();
        for j in 1..n {
            let time = stage_time(t, h, end, j as f64 / n as f64)?;
            let slope = f(time, &shifted(y, &right)?);
            check(&slope, y.len())?;
            for (v, k) in left.iter_mut().zip(slope) {
                *v += 2.0 * d * k;
            }
            std::mem::swap(&mut left, &mut right);
        }
        let last = f(end, &shifted(y, &right)?);
        check(&last, y.len())?;
        Ok((0..y.len())
            .map(|i| left[i] / 2.0 + right[i] / 2.0 + d * last[i] / 2.0)
            .collect())
    };
    let (a, b, c) = (midpoint(2)?, midpoint(4)?, midpoint(6)?);
    let mut error = Vec::with_capacity(y.len());
    let mut state = Vec::with_capacity(y.len());
    for i in 0..y.len() {
        let low = c[i] + (c[i] - b[i]) * 4.0 / 5.0;
        let delta = finite((low - (b[i] + (b[i] - a[i]) / 3.0)) / 8.0)?;
        error.push(delta);
        state.push(finite(y[i] + (low + delta))?);
    }
    Ok((state, error))
}

/// Integrate to target in either direction. initial_step is a positive magnitude.
pub fn integrate_adaptive(
    mut f: impl FnMut(f64, &[f64]) -> Vector,
    mut t: f64,
    state: &[f64],
    target: f64,
    options: Options,
) -> Checked<Solution> {
    let Options {
        method,
        initial_step,
        atol,
        rtol,
        max_steps,
    } = options;
    check(state, state.len())?;
    let mut y = state.to_vec();
    let span = finite(finite(target)? - finite(t)?)?;
    let mut size = finite(initial_step.unwrap_or(span.abs()))?;
    if finite(atol)? <= 0.0
        || finite(rtol)? < 0.0
        || max_steps == 0
        || (initial_step.is_some() && size <= 0.0)
    {
        return Err("Invalid tolerances or step limits");
    }
    let (mut accepted, mut rejected) = (0, 0);
    while t != target {
        if accepted + rejected >= max_steps {
            return Err("Step attempt limit exceeded");
        }
        let remaining = target - t;
        let h = size.min(remaining.abs()).copysign(span);
        let end = if h == remaining { target } else { t + h };
        if end == t {
            return Err("Step cannot advance time");
        }
        let (next, error) = match method {
            Method::Dopri5 => rk(&mut f, t, &y, h, end, &DOPRI5)?,
            Method::Rkf45 => rk(&mut f, t, &y, h, end, &RKF45)?,
            Method::Bs => extrapolate(&mut f, t, &y, h, end)?,
        };
        let mut norm = 0.0_f64;
        for i in 0..y.len() {
            let scale = finite(atol + rtol * y[i].abs().max(next[i].abs()))?;
            norm = norm.max(error[i].abs() / scale);
        }
        if norm <= 1.0 {
            t = end;
            y = next;
            accepted += 1;
        } else {
            rejected += 1;
        }
        let factor = if norm == 0.0 {
            5.0
        } else {
            (0.9 * norm.powf(-0.2)).clamp(0.2, 5.0)
        };
        size = h.abs() * factor;
    }
    Ok(Solution {
        time: target,
        state: y,
        accepted,
        rejected,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const METHODS: [Method; 3] = [Method::Dopri5, Method::Rkf45, Method::Bs];

    fn field(t: f64, y: &[f64]) -> Vector {
        vec![y[1], t - y[0]]
    }

    #[test]
    fn fixed_forcing() {
        fn quadratic(t: f64, _: &[f64]) -> Vector {
            vec![t * t, 2.0]
        }
        let y = &[0., 0.];
        assert_eq!(euler_step(quadratic, 0., y, 1.).unwrap(), [0., 2.]);
        assert_eq!(heun_step(quadratic, 0., y, 1.).unwrap(), [0.5, 2.]);
        assert!((ralston_step(quadratic, 0., y, 1.).unwrap()[0] - 1. / 3.).abs() < 1e-15);
        assert_eq!(heun_step(|_, _| unreachable!(), 0., y, 0.).unwrap(), *y);
        assert!(ralston_step(|_, _| vec![], 0., y, 1.).is_err());
        assert!(euler_step(field, 1e30, y, 1.).is_err());
    }

    #[test]
    fn amplification() {
        // Stability polynomial tails at z=1 from symbolic/adaptive.py.
        for (method, tail) in [
            (Method::Dopri5, 1. / 600.),
            (Method::Rkf45, 1. / 2080.),
            (Method::Bs, 1. / 720. + 1. / 8640.),
        ] {
            let opts = Options {
                method,
                atol: 1.,
                rtol: 0.,
                ..Options::default()
            };
            let r = integrate_adaptive(|_, y| y.to_vec(), 0., &[1.], 1., opts).unwrap();
            assert_eq!((r.accepted, r.rejected), (1, 0));
            assert!((r.state[0] - (163. / 60. + tail)).abs() < 3e-15);
        }
    }

    #[test]
    fn driven_oscillator() {
        let (s, c) = 1.0_f64.sin_cos();
        for method in METHODS {
            let opts = Options {
                method,
                atol: 1e-12,
                rtol: 1e-10,
                initial_step: Some(2.),
                ..Options::default()
            };
            let r = integrate_adaptive(field, 0., &[1., 0.], 1., opts).unwrap();
            assert!(r.time == 1. && r.accepted > 1 && r.rejected > 0);
            assert!((r.state[0] - (1. + c - s)).hypot(r.state[1] - (1. - s - c)) < 1e-10);
            let b = integrate_adaptive(field, 1., &r.state, 0., opts).unwrap();
            assert_eq!(b.time, 0.);
            assert!((b.state[0] - 1.).hypot(b.state[1]) < 1e-10);
            let limit = Options {
                max_steps: 1,
                ..opts
            };
            assert!(integrate_adaptive(field, 0., &[1., 0.], 1., limit).is_err());
        }
    }

    #[test]
    fn clipping_and_invalid_data() {
        let y = &[1., 0.];
        for method in METHODS {
            let opts = Options {
                method,
                initial_step: Some(0.3),
                ..Options::default()
            };
            let r = integrate_adaptive(|t, _| vec![t * t, 1.], 0., &[0., 0.], 1., opts).unwrap();
            assert!(r.time == 1. && r.accepted == 2);
            assert!((r.state[0] - 1. / 3.).hypot(r.state[1] - 1.) < 1e-14);
            for bad in [vec![], vec![f64::NAN, 1.], vec![0.]] {
                assert!(integrate_adaptive(|_, _| bad.clone(), 0., y, 1., opts).is_err());
            }
        }
        let base = Options::default();
        let empty = integrate_adaptive(|_, _| unreachable!(), 0., y, 0., base).unwrap();
        assert_eq!(empty.accepted, 0);
        for opts in [
            Options { atol: 0., ..base },
            Options { rtol: -1., ..base },
            Options {
                initial_step: Some(0.),
                ..base
            },
            Options {
                initial_step: Some(1e-30),
                ..base
            },
            Options {
                max_steps: 0,
                ..base
            },
        ] {
            assert!(integrate_adaptive(field, 1., y, 2., opts).is_err());
        }
    }
}
