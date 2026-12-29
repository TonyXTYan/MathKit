//! Small dense systems, centred differences and implicit vector steps. See docs/implicit.md.
type Checked<T> = Result<T, &'static str>;
type Vector = Vec<f64>;
type Matrix = Vec<Vector>;

fn finite(x: f64) -> Checked<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err("Expected finite numbers throughout")
    }
}
fn check(x: &[f64], n: usize) -> Checked<()> {
    if n == 0 || x.len() != n || !x.iter().all(|v| v.is_finite()) {
        return Err("Expected a finite non-empty vector of the required length");
    }
    Ok(())
}
fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0, f64::max)
}

/// Solve A x = b by row scaling and partial pivoting.
pub fn solve_linear(matrix: &[Vector], rhs: &[f64]) -> Checked<Vector> {
    let n = rhs.len();
    check(rhs, n)?;
    if matrix.len() != n {
        return Err("Expected a square matrix");
    }
    let mut a = matrix.to_vec();
    for (row, b) in a.iter_mut().zip(rhs) {
        check(row, n)?;
        let scale = norm(row);
        if scale == 0.0 {
            return Err("Singular system");
        }
        for v in row.iter_mut() {
            *v /= scale;
        }
        row.push(finite(b / scale)?);
    }
    for k in 0..n {
        let mut pivot = k;
        for i in k + 1..n {
            if a[i][k].abs() > a[pivot][k].abs() {
                pivot = i;
            }
        }
        a.swap(pivot, k);
        if a[k][k].abs() <= n as f64 * f64::EPSILON {
            return Err("Numerically singular system");
        }
        for i in k + 1..n {
            let factor = a[i][k] / a[k][k];
            for j in k + 1..=n {
                a[i][j] = finite(a[i][j] - factor * a[k][j])?;
            }
        }
    }
    let mut x = vec![0.; n];
    for i in (0..n).rev() {
        let mut v = a[i][n];
        for j in i + 1..n {
            v -= a[i][j] * x[j];
        }
        x[i] = finite(v / a[i][i])?;
    }
    Ok(x)
}

fn offset(x: &[f64], i: usize, delta: f64) -> Checked<Vector> {
    let mut y = x.to_vec();
    y[i] = finite(y[i] + delta)?;
    Ok(y)
}

fn derivatives(
    f: &mut impl FnMut(&[f64]) -> Checked<Vector>,
    x: &[f64],
    rows: usize,
) -> Checked<Matrix> {
    let mut jac = vec![vec![0.; x.len()]; rows];
    for (j, v) in x.iter().enumerate() {
        let h = f64::EPSILON.cbrt() * v.abs().max(1.);
        let span = (v + h) - (v - h);
        let a = f(&offset(x, j, h)?)?;
        let b = f(&offset(x, j, -h)?)?;
        check(&a, rows)?;
        check(&b, rows)?;
        for i in 0..rows {
            jac[i][j] = finite((a[i] - b[i]) / span)?;
        }
    }
    Ok(jac)
}

/// Rows are output components and columns are input coordinates.
pub fn jacobian(mut f: impl FnMut(&[f64]) -> Vector, x: &[f64]) -> Checked<Matrix> {
    check(x, x.len())?;
    let value = f(x);
    check(&value, value.len())?;
    derivatives(&mut |p| Ok(f(p)), x, value.len())
}

pub fn gradient(mut f: impl FnMut(&[f64]) -> f64, x: &[f64]) -> Checked<Vector> {
    Ok(jacobian(|p| vec![f(p)], x)?.remove(0))
}

/// Three-point diagonal and four-corner mixed second differences.
pub fn hessian(mut f: impl FnMut(&[f64]) -> f64, x: &[f64]) -> Checked<Matrix> {
    let n = x.len();
    check(x, n)?;
    let centre = finite(f(x))?;
    let width = |v: f64| f64::EPSILON.sqrt().sqrt() * v.abs().max(1.);
    let mut result = vec![vec![0.; n]; n];
    for i in 0..n {
        let h = width(x[i]);
        let a = offset(x, i, h)?;
        let b = offset(x, i, -h)?;
        let span = a[i] - b[i];
        result[i][i] = finite(
            2. * ((f(&a) - centre) / (a[i] - x[i]) - (centre - f(&b)) / (x[i] - b[i])) / span,
        )?;
        for j in 0..i {
            let d = width(x[j]);
            let mut slope = |p: &[f64]| -> Checked<f64> {
                let v = f(&offset(p, j, d)?) - f(&offset(p, j, -d)?);
                finite(v / ((x[j] + d) - (x[j] - d)))
            };
            result[i][j] = finite((slope(&a)? - slope(&b)?) / span)?;
            result[j][i] = result[i][j];
        }
    }
    Ok(result)
}

#[derive(Clone, Copy, Debug)]
pub struct NewtonOptions {
    pub tolerance: f64,
    pub max_iterations: usize,
}
impl Default for NewtonOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-12,
            max_iterations: 32,
        }
    }
}

#[derive(Debug)]
pub struct NewtonResult {
    pub root: Vector,
    pub residual: f64,
    pub iterations: usize,
}

/// Solve F(x) = 0 with a bound on the infinity norm of F.
pub fn newton_solve(
    mut f: impl FnMut(&[f64]) -> Vector,
    initial: &[f64],
    options: NewtonOptions,
) -> Checked<NewtonResult> {
    newton(|p| Ok(f(p)), initial, options, false)
}

fn newton(
    mut f: impl FnMut(&[f64]) -> Checked<Vector>,
    initial: &[f64],
    options: NewtonOptions,
    relative: bool,
) -> Checked<NewtonResult> {
    let n = initial.len();
    check(initial, n)?;
    if finite(options.tolerance)? <= 0. || options.max_iterations == 0 {
        return Err("Expected positive tolerance and iteration limit");
    }
    let mut root = initial.to_vec();
    let mut r = f(&root)?;
    check(&r, n)?;
    for iterations in 0..=options.max_iterations {
        let residual = norm(&r);
        let unit = if relative {
            norm(initial).max(norm(&root))
        } else {
            1.
        };
        if residual <= options.tolerance * unit {
            return Ok(NewtonResult {
                root,
                residual,
                iterations,
            });
        }
        if iterations == options.max_iterations {
            break;
        }
        let delta = solve_linear(&derivatives(&mut f, &root, n)?, &r)?;
        let mut scale = 1.;
        loop {
            let trial: Vector = root
                .iter()
                .zip(&delta)
                .map(|(x, d)| x - scale * d)
                .collect();
            check(&trial, n)?;
            let next = f(&trial)?;
            check(&next, n)?;
            if norm(&next) < residual {
                root = trial;
                r = next;
                break;
            }
            if scale <= 2.0_f64.powi(-24) {
                return Err("Newton residual failed to decrease");
            }
            scale /= 2.;
        }
    }
    Err("Newton iteration limit exceeded")
}

#[derive(Clone, Copy)]
enum Scheme<'a> {
    Backward,
    Midpoint,
    Trapezoidal,
    Gauss,
    Radau,
    Bdf(&'a [f64]),
}

fn implicit(
    method: Scheme,
    mut f: impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
) -> Checked<Vector> {
    let n = y.len();
    check(y, n)?;
    if let Scheme::Bdf(old) = method {
        check(old, n)?;
    }
    let end = finite(finite(t)? + finite(h)?)?;
    if h == 0. {
        return Ok(y.to_vec());
    }
    if end == t {
        return Err("Step cannot advance time");
    }
    // Stage times, stage weights and optional output weights. Eliminate known stages.
    let d = 3.0_f64.sqrt() / 6.;
    let mut base = y.to_vec();
    let (c, a, b): (&[f64], &[&[f64]], &[f64]) = match method {
        Scheme::Backward => (&[1.], &[&[1.]], &[]),
        Scheme::Midpoint => (&[0.5], &[&[0.5]], &[1.]),
        Scheme::Trapezoidal => {
            let start = f(t, y);
            check(&start, n)?;
            for i in 0..n {
                base[i] = finite(y[i] + h / 2. * start[i])?;
            }
            (&[1.], &[&[0.5]], &[])
        }
        Scheme::Gauss => (
            &[0.5 - d, 0.5 + d],
            &[&[0.25, 0.25 - d], &[0.25 + d, 0.25]],
            &[0.5, 0.5],
        ),
        Scheme::Radau => (
            &[1. / 3., 1.],
            &[&[5. / 12., -1. / 12.], &[3. / 4., 1. / 4.]],
            &[],
        ),
        Scheme::Bdf(old) => {
            for i in 0..n {
                base[i] = finite(y[i] + (y[i] - old[i]) / 3.)?;
            }
            (&[1.], &[&[2. / 3.]], &[])
        }
    };
    let mut times = Vec::new();
    for &v in c {
        let s = if v == 1. { end } else { finite(t + v * h)? };
        if v != 1. && (s == t || s == end) {
            return Err("Step cannot resolve an interior stage");
        }
        times.push(s);
    }
    let mut rates = |z: &[f64]| -> Checked<Matrix> {
        times
            .iter()
            .zip(z.chunks_exact(n))
            .map(|(&time, p)| {
                let v = f(time, p);
                check(&v, n)?;
                Ok(v)
            })
            .collect()
    };
    let change = |row: &[f64], k: &[Vector], i: usize| {
        h * row.iter().zip(k).map(|(w, v)| w * v[i]).sum::<f64>()
    };
    let residual = |z: &[f64]| -> Checked<Vector> {
        let k = rates(z)?;
        let mut r = Vec::with_capacity(z.len());
        for (j, row) in a.iter().enumerate() {
            for i in 0..n {
                r.push(z[j * n + i] - base[i] - change(row, &k, i));
            }
        }
        Ok(r)
    };
    let root = newton(residual, &y.repeat(c.len()), NewtonOptions::default(), true)?.root;
    if b.is_empty() {
        return Ok(root[root.len() - n..].to_vec());
    }
    let k = rates(&root)?;
    (0..n).map(|i| finite(y[i] + change(b, &k, i))).collect()
}

macro_rules! method {
    ($name:ident, $scheme:ident) => {
        pub fn $name(
            f: impl FnMut(f64, &[f64]) -> Vector,
            t: f64,
            y: &[f64],
            h: f64,
        ) -> Checked<Vector> {
            implicit(Scheme::$scheme, f, t, y, h)
        }
    };
}
method!(backward_euler_step, Backward);
method!(implicit_midpoint_step, Midpoint);
method!(trapezoidal_step, Trapezoidal);
method!(gauss_legendre4_step, Gauss);
method!(radau_iia3_step, Radau);

pub fn bdf2_step(
    f: impl FnMut(f64, &[f64]) -> Vector,
    t: f64,
    y: &[f64],
    h: f64,
    previous: &[f64],
) -> Checked<Vector> {
    implicit(Scheme::Bdf(previous), f, t, y, h)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scaled_pivoting() {
        let x = solve_linear(&[vec![0., 2e-120], vec![1e120, 2e120]], &[4e-120, 7e120]).unwrap();
        assert!((x[0] - 3.).hypot(x[1] - 2.) < 1e-14);
        for row in [vec![2., 4.], vec![1.], vec![f64::NAN, 1.]] {
            assert!(solve_linear(&[vec![1., 2.], row], &[1., 2.]).is_err());
        }
    }

    #[test]
    fn centred_differences() {
        let phi = |p: &[f64]| p[0] * p[1] * p[1];
        let g = gradient(phi, &[2., 3.]).unwrap();
        assert!((g[0] - 9.).hypot(g[1] - 12.) < 1e-8);
        let h = hessian(phi, &[2., 3.]).unwrap();
        for (v, x) in h.iter().flatten().zip([0., 6., 6., 4.]) {
            assert!((v - x).abs() < 1e-6);
        }
        let j = jacobian(|p| vec![p[0].powi(2), p[0].powi(3)], &[2.]).unwrap();
        assert!((j[0][0] - 4.).hypot(j[1][0] - 12.) < 1e-8);
        assert!(hessian(|_| f64::INFINITY, &[0.]).is_err());
    }

    #[test]
    fn damping_and_failure() {
        let options = NewtonOptions::default();
        let f = |p: &[f64]| vec![p[0] * p[0] + p[1] - 6., p[0] - p[1]];
        let r = newton_solve(f, &[1., 1.], options).unwrap();
        assert!(r.residual <= 1e-12 && r.iterations > 0);
        assert!((r.root[0] - 2.).hypot(r.root[1] - 2.) < 1e-11);
        let s = newton_solve(|x| vec![x[0] * x[0] - 2.], &[0.01], options).unwrap();
        assert!((s.root[0] - 2_f64.sqrt()).abs() < 1e-11);
        assert!(newton_solve(|x| vec![x[0] * x[0] + 1.], &[0.], options).is_err());
        let limit = NewtonOptions {
            max_iterations: 1,
            ..options
        };
        assert!(newton_solve(f, &[1., 1.], limit).is_err());
    }

    #[test]
    fn stiff_scalar_and_forcing() {
        type Field = fn(f64, &[f64]) -> Vector;
        type Step = fn(Field, f64, &[f64], f64) -> Checked<Vector>;
        let methods: [Step; 5] = [
            backward_euler_step,
            implicit_midpoint_step,
            trapezoidal_step,
            gauss_legendre4_step,
            radau_iia3_step,
        ];
        let expected = [
            1. / 101.,
            -49. / 51.,
            -49. / 51.,
            9412. / 10612.,
            -194. / 10406.,
        ];
        let decay = |_: f64, y: &[f64]| vec![-1000. * y[0]];
        let force = |t: f64, _: &[f64]| vec![2. * t];
        for (i, step) in methods.iter().enumerate() {
            for x in [1., 1e-20] {
                let z = step(decay, 0., &[x], 0.1).unwrap()[0];
                assert!((z / x - expected[i]).abs() < 1e-10);
            }
            let exact = if i == 0 { 2. } else { 1. };
            assert!((step(force, 0., &[0.], -1.).unwrap()[0] - exact).abs() < 1e-10);
            assert_eq!(step(decay, 0., &[1.], 0.).unwrap(), [1.]);
            assert!(step(|_, _| vec![], 0., &[1.], 1.).is_err());
        }
        assert!((bdf2_step(decay, 0., &[1.], 0.1, &[2.]).unwrap()[0] - 2. / 203.).abs() < 1e-10);
        assert!((bdf2_step(force, 0., &[0.], -1., &[1.]).unwrap()[0] - 1.).abs() < 1e-10);
        assert!(bdf2_step(decay, 0., &[1.], 1., &[]).is_err());
    }
}
