//! Finite-data diagnostics for sampled maps and flows. See docs/diagnostics.md.
type Checked<T> = Result<T, &'static str>;

fn finite(x: f64) -> Checked<f64> {
    x.is_finite().then_some(x).ok_or("Expected finite values")
}
fn check(v: &[f64], n: usize) -> Checked<()> {
    if n == 0 || v.len() != n || v.iter().any(|x| !x.is_finite()) {
        return Err("Invalid vector");
    }
    Ok(())
}
fn trajectory(points: &[Vec<f64>]) -> Checked<usize> {
    if points.len() < 2 {
        return Err("Need at least two samples");
    }
    let n = points[0].len();
    for v in points {
        check(v, n)?;
    }
    Ok(n)
}

#[derive(Debug)]
pub struct Growth {
    pub state: Vec<f64>,
    pub direction: Vec<f64>,
    pub exponent: f64,
}
fn normalise(v: &mut [f64]) -> Checked<f64> {
    let length = finite(v.iter().copied().fold(0.0, f64::hypot))?;
    if length == 0.0 {
        return Err("Tangent direction collapsed");
    }
    for x in v {
        *x /= length;
    }
    Ok(length.ln())
}
/// Iterate the map and its tangent action, renormalising after every step.
pub fn lyapunov(
    mut map: impl FnMut(&[f64]) -> Vec<f64>,
    mut tangent: impl FnMut(&[f64], &[f64]) -> Vec<f64>,
    initial: &[f64],
    direction: &[f64],
    steps: usize,
    dt: f64,
    burn: usize,
) -> Checked<Growth> {
    let n = initial.len();
    check(initial, n)?;
    check(direction, n)?;
    if steps == 0 || finite(dt)? <= 0. {
        return Err("Invalid duration");
    }
    let mut x = initial.to_vec();
    let mut u = direction.to_vec();
    normalise(&mut u)?;
    let mut growth = 0.;
    for i in 0..steps.checked_add(burn).ok_or("Invalid count")? {
        u = tangent(&x, &u);
        check(&u, n)?;
        let g = normalise(&mut u)?;
        x = map(&x);
        check(&x, n)?;
        if i >= burn {
            growth += g;
        }
    }
    Ok(Growth {
        state: x,
        direction: u,
        exponent: finite(growth / steps as f64 / dt)?,
    })
}

pub fn bifurcation_sweep(
    mut map: impl FnMut(f64, f64) -> f64,
    parameters: &[f64],
    x0: f64,
    burn: usize,
    keep: usize,
) -> Checked<Vec<Vec<f64>>> {
    check(parameters, parameters.len())?;
    if keep == 0 {
        return Err("Need samples");
    }
    let count = burn.checked_add(keep).ok_or("Invalid count")?;
    parameters
        .iter()
        .map(|&p| {
            let mut row = Vec::new();
            let mut x = finite(x0)?;
            for i in 0..count {
                x = finite(map(p, x))?;
                if i >= burn {
                    row.push(x);
                }
            }
            Ok(row)
        })
        .collect()
}

pub fn detect_period(values: &[f64], max_period: usize, tolerance: f64) -> Checked<usize> {
    let n = values.len();
    check(values, n)?;
    if finite(tolerance)? < 0. || max_period == 0 {
        return Err("Invalid tolerance or lag limit");
    }
    for lag in 1..=max_period.min(n / 3) {
        if (n - 2 * lag..n).all(|i| (values[i] - values[i - lag]).abs() <= tolerance) {
            return Ok(lag);
        }
    }
    Ok(0)
}

/// Piecewise linear crossings, excluding the start and including the end.
pub fn poincare_section(
    points: &[Vec<f64>],
    axis: usize,
    level: f64,
    direction: i8,
) -> Checked<Vec<Vec<f64>>> {
    if axis >= trajectory(points)? || !(-1..=1).contains(&direction) {
        return Err("Invalid section");
    }
    finite(level)?;
    let mut hits = Vec::new();
    for pair in points.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        if (a[axis] < level && level <= b[axis] && direction >= 0)
            || (b[axis] <= level && level < a[axis] && direction <= 0)
        {
            let s = (level - a[axis]) / finite(b[axis] - a[axis])?;
            let mut row = a
                .iter()
                .zip(b)
                .map(|(x, y)| finite((1. - s) * x + s * y))
                .collect::<Checked<Vec<_>>>()?;
            row[axis] = level;
            hits.push(row);
        }
    }
    Ok(hits)
}

#[derive(Debug)]
pub struct Recurrence {
    pub pairs: usize,
    pub inner: usize,
    pub outer: usize,
    pub dimension: Option<f64>,
}
pub fn recurrence_stats(
    points: &[Vec<f64>],
    small: f64,
    large: f64,
    skip: usize,
) -> Checked<Recurrence> {
    trajectory(points)?;
    if finite(small)? <= 0. || finite(large)? <= small || skip >= points.len() - 1 {
        return Err("Invalid radii or exclusion window");
    }
    let width = large.ln() - small.ln();
    if width <= 0. {
        return Err("Indistinguishable log radii");
    }
    let (mut pairs, mut inner, mut outer) = (0, 0, 0);
    for (i, a) in points.iter().enumerate() {
        for b in points.iter().skip(i + skip + 1) {
            let d = finite(a.iter().zip(b).fold(0.0_f64, |s, (x, y)| s.hypot(x - y)))?;
            pairs += 1;
            if d <= small {
                inner += 1;
            }
            if d <= large {
                outer += 1;
            }
        }
    }
    let dimension = if inner == 0 {
        None
    } else {
        Some((outer as f64 / inner as f64).ln() / width)
    };
    Ok(Recurrence {
        pairs,
        inner,
        outer,
        dimension,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tangent_growth() {
        let x = lyapunov(
            |x| vec![2. * x[0]],
            |_, u| vec![2. * u[0]],
            &[0.],
            &[3.],
            1200,
            2.,
            3,
        )
        .unwrap();
        assert!((x.exponent - 2f64.ln() / 2.).abs() < 1e-12);
        assert_eq!(x.direction, [1.]);
        assert!(lyapunov(|x| x.to_vec(), |_, _| vec![0.], &[1.], &[1.], 4, 1., 0).is_err());
    }
    #[test]
    fn samples() {
        let z = bifurcation_sweep(|p, x| p * x, &[1., -1.], 2., 3, 6).unwrap();
        assert_eq!(detect_period(&z[0], 3, 0.).unwrap(), 1);
        assert_eq!(detect_period(&z[1], 3, 0.).unwrap(), 2);
        let hits = poincare_section(
            &[vec![-1., 0.], vec![0., 1.], vec![1., 2.], vec![-1., 4.]],
            0,
            0.,
            0,
        )
        .unwrap();
        assert_eq!(hits, [vec![0., 1.], vec![0., 3.]]);
        let r = recurrence_stats(&[vec![0.], vec![1.], vec![2.], vec![3.]], 1., 2., 0).unwrap();
        assert_eq!((r.pairs, r.inner, r.outer), (6, 3, 5));
        assert!((r.dimension.unwrap() - (5f64 / 3.).log2()).abs() < 1e-12);
    }
}
