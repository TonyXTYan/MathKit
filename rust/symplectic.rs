//! Separable systems q′ = drift(p), p′ = kick(q). See docs/symplectic.md.
use std::sync::OnceLock;

#[derive(Debug, Clone, PartialEq)]
pub struct State {
    pub q: Vec<f64>,
    pub p: Vec<f64>,
}

#[derive(Clone, Copy)]
enum Stage {
    D,
    K,
}
use self::Stage::{D, K};
type Stages = [(Stage, f64)];

fn validate(values: &[f64], n: usize) -> Result<(), &'static str> {
    if n == 0 || values.len() != n {
        return Err("Expected non-empty vectors of equal length");
    }
    if !values.iter().all(|x| x.is_finite()) {
        return Err("Expected finite numbers throughout the step");
    }
    Ok(())
}

fn step(
    stages: &Stages,
    mut drift: impl FnMut(&[f64]) -> Vec<f64>,
    mut kick: impl FnMut(&[f64]) -> Vec<f64>,
    q: &[f64],
    p: &[f64],
    h: f64,
) -> Result<State, &'static str> {
    let n = q.len();
    validate(q, n)?;
    validate(p, n)?;
    let (mut q, mut p) = (q.to_vec(), p.to_vec());
    if h == 0.0 {
        return Ok(State { q, p });
    }
    for &(kind, weight) in stages {
        let dt = weight * h;
        if !dt.is_finite() || dt == 0.0 {
            return Err("Expected a non-zero finite stage length");
        }
        let (target, rate) = match kind {
            D => (&mut q, drift(&p)),
            K => (&mut p, kick(&q)),
        };
        validate(&rate, n)?;
        for (x, v) in target.iter_mut().zip(rate) {
            *x += dt * v;
        }
        validate(target, n)?;
    }
    Ok(State { q, p })
}

// Compose velocity Verlet substeps, combining neighbouring half kicks.
fn yoshida(power: i32) -> Vec<(Stage, f64)> {
    let mut weights = vec![1.0];
    for r in (3..=power).step_by(2) {
        let a = 1.0 / (2.0 - 2_f64.powf(1.0 / f64::from(r)));
        weights = [a, 1.0 - 2.0 * a, a]
            .iter()
            .flat_map(|s| weights.iter().map(move |w| s * w))
            .collect();
    }
    let mut stages = Vec::new();
    let mut previous = 0.0;
    for w in weights {
        stages.push((K, (previous + w) / 2.0));
        stages.push((D, w));
        previous = w;
    }
    stages.push((K, previous / 2.0));
    stages
}

static FOURTH: OnceLock<Vec<(Stage, f64)>> = OnceLock::new();
static SIXTH: OnceLock<Vec<(Stage, f64)>> = OnceLock::new();
const RUTH: &Stages = &[
    (K, 7. / 24.),
    (D, 2. / 3.),
    (K, 3. / 4.),
    (D, -2. / 3.),
    (K, -1. / 24.),
    (D, 1.),
];

macro_rules! method {
    ($name:ident, $stages:expr) => {
        pub fn $name(
            drift: impl FnMut(&[f64]) -> Vec<f64>,
            kick: impl FnMut(&[f64]) -> Vec<f64>,
            q: &[f64],
            p: &[f64],
            h: f64,
        ) -> Result<State, &'static str> {
            step($stages, drift, kick, q, p, h)
        }
    };
}

method!(symplectic_euler_kick_step, &[(K, 1.), (D, 1.)]);
method!(symplectic_euler_drift_step, &[(D, 1.), (K, 1.)]);
method!(position_verlet_step, &[(D, 0.5), (K, 1.), (D, 0.5)]);
method!(velocity_verlet_step, &[(K, 0.5), (D, 1.), (K, 0.5)]);
method!(ruth3_step, RUTH);
method!(yoshida4_step, FOURTH.get_or_init(|| yoshida(3)));
method!(yoshida6_step, SIXTH.get_or_init(|| yoshida(5)));

#[cfg(test)]
mod tests {
    use super::*;

    type Field = fn(&[f64]) -> Vec<f64>;
    type Method = fn(Field, Field, &[f64], &[f64], f64) -> Result<State, &'static str>;
    const METHODS: [(Method, i32, f64); 7] = [
        (symplectic_euler_kick_step, 1, 0.04),
        (symplectic_euler_drift_step, 1, 0.04),
        (velocity_verlet_step, 2, 5e-4),
        (position_verlet_step, 2, 5e-4),
        (ruth3_step, 3, 6e-6),
        (yoshida4_step, 4, 5e-7),
        (yoshida6_step, 6, 3e-10),
    ];

    fn id(x: &[f64]) -> Vec<f64> {
        x.to_vec()
    }

    #[test]
    fn orderings() {
        for ((step, _, _), (q, p)) in
            METHODS
                .iter()
                .zip([(0.96, -0.2), (1., -0.2), (0.98, -0.198), (0.98, -0.2)])
        {
            let s = step(id, |z| vec![-z[0]], &[1.], &[0.], 0.2).unwrap();
            assert!((s.q[0] - q).hypot(s.p[0] - p) < 1e-13);
        }
    }

    #[test]
    fn orders() {
        // H = exp(p) + exp(q), q = t − log(cosh t), p = −t − log(cosh t).
        fn error(step: Method, n: usize) -> f64 {
            let mut state = State {
                q: vec![0.],
                p: vec![0.],
            };
            for _ in 0..n {
                state = step(
                    |z| vec![z[0].exp()],
                    |z| vec![-z[0].exp()],
                    &state.q,
                    &state.p,
                    1. / n as f64,
                )
                .unwrap();
            }
            let a = 1_f64.cosh().ln();
            (state.q[0] - (1. - a)).hypot(state.p[0] - (-1. - a))
        }
        for (step, order, bound) in METHODS {
            let fine = error(step, 20);
            assert!(fine < bound);
            assert!((error(step, 10) / fine / 2_f64.powi(order) - 1.).abs() < 0.03);
        }
    }

    #[test]
    fn reversibility() {
        fn kick(q: &[f64]) -> Vec<f64> {
            q.iter().map(|v| -v.powi(3)).collect()
        }
        for (step, order, _) in METHODS {
            if order % 2 != 0 {
                continue;
            }
            let q = [1., 2.];
            let p = [0.3, 0.5];
            let s = step(id, kick, &q, &p, 0.1).unwrap();
            let back = step(id, kick, &s.q, &s.p, -0.1).unwrap();
            for i in 0..2 {
                assert!((q[i] - back.q[i]).hypot(p[i] - back.p[i]) < 1e-13);
            }
        }
    }

    #[test]
    fn zero_and_invalid() {
        for (step, _, _) in METHODS {
            let z = step(|_| unreachable!(), |_| unreachable!(), &[1.], &[0.], 0.).unwrap();
            assert_eq!(
                z,
                State {
                    q: vec![1.],
                    p: vec![0.]
                }
            );
            assert!(step(id, id, &[], &[], 0.).is_err());
            assert!(step(id, id, &[0.], &[1., 2.], 0.).is_err());
            assert!(step(id, id, &[f64::NAN], &[1.], 0.).is_err());
            assert!(step(id, id, &[0.], &[1.], f64::INFINITY).is_err());
            assert!(step(id, |_| vec![], &[0.], &[1.], 0.1).is_err());
            assert!(step(|_| vec![f64::NAN], id, &[0.], &[1.], 0.1).is_err());
            assert!(step(id, id, &[1e308], &[1e308], 10.).is_err());
        }
    }
}
