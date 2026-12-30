//! Periodic planar signals. Time in cycles, phase in radians. See docs/oscillations.md.

pub type Point = (f64, f64);
pub type Term = (i64, f64, f64);

fn finite(x: f64) -> Result<f64, &'static str> {
    x.is_finite()
        .then_some(x)
        .ok_or("Expected a finite real number")
}

fn angle(k: i64, t: f64) -> Result<f64, &'static str> {
    if k.unsigned_abs() >= 1 << 53 {
        return Err("Expected an integer frequency of magnitude below 2^53");
    }
    // A large k t is rounded before its whole turns come off, so add back the rounding error.
    let (k, t) = (k as f64, t.fract());
    let product = k * t;
    Ok(std::f64::consts::TAU * (product.fract() + k.mul_add(t, -product)))
}

/// Evaluate the two oscillators at t cycles, with phase in radians.
pub fn lissajous(t: f64, p: i64, q: i64, phase: f64) -> Result<Point, &'static str> {
    finite(t)?;
    Ok(((angle(p, t)? + finite(phase)?).sin(), angle(q, t)?.sin()))
}

fn compensated_push(sum:&mut f64, correction:&mut f64, v:f64){
    let t=*sum+v;
    *correction+=if sum.abs()>=v.abs(){(*sum-t)+v}else{(v-t)+*sum};
    *sum=t;
}
fn root_pair(index:i128,n:i128)->(f64,f64){
    let r=index.rem_euclid(n);
    if r==0{return (1.,0.)}
    if 2*r==n{return (-1.,0.)}
    if 4*r==n{return (0.,1.)}
    if 4*r==3*n{return (0.,-1.)}
    let a=std::f64::consts::TAU*(if 2*r>n{r-n}else{r}) as f64/n as f64;
    let (s,c)=a.sin_cos();(c,s)
}

/// Direct normalised complex DFT, with positive Nyquist frequency.
pub fn fourier_coefficients(samples: &[Point]) -> Result<Vec<Term>, &'static str> {
    let n = samples.len() as i64;
    if n == 0 {
        return Err("Expected at least one sample");
    }
    for &(x, y) in samples {
        finite(x)?;
        finite(y)?;
    }
    let mut terms = Vec::with_capacity(samples.len());
    for bin in 0..n {
        let k = if bin <= n / 2 { bin } else { bin - n };
        let (mut x,mut y,mut xc,mut yc)=(0.,0.,0.,0.);
        for (j, &(u,v)) in samples.iter().enumerate() {
            let(c,s)=root_pair(k as i128*j as i128,n as i128);
            compensated_push(&mut x,&mut xc,u*c);
            compensated_push(&mut x,&mut xc,v*s);
            compensated_push(&mut y,&mut yc,v*c);
            compensated_push(&mut y,&mut yc,-u*s);
        }
        terms.push((k,finite((x+xc)/n as f64)?,finite((y+yc)/n as f64)?));
    }
    Ok(terms)
}

/// Sum the supplied rotating vectors at t cycles.
pub fn fourier_point(terms: &[Term], t: f64) -> Result<Point, &'static str> {
    finite(t)?;
    let (mut x, mut y) = (0.0, 0.0);
    for &(k, u, v) in terms {
        let (s, c) = angle(k, t)?.sin_cos();
        x += u * c - v * s;
        y += v * c + u * s;
    }
    Ok((finite(x)?, finite(y)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(a: Point, b: Point) {
        assert!((a.0 - b.0).hypot(a.1 - b.1) < 1e-13);
    }

    #[test]
    fn orientation_and_nyquist() {
        let terms = fourier_coefficients(&[(1., 0.), (0., -1.), (-1., 0.), (0., 1.)]).unwrap();
        assert_eq!(terms.iter().map(|t| t.0).collect::<Vec<_>>(), [0, 1, 2, -1]);
        for &(k, x, y) in &terms {
            near((x, y), (if k == -1 { 1. } else { 0. }, 0.));
        }
        let a = std::f64::consts::FRAC_1_SQRT_2;
        near(fourier_point(&terms[3..], 0.125).unwrap(), (a, -a));
        let nyquist = fourier_coefficients(&[(1., 0.), (-1., 0.)]).unwrap();
        near(fourier_point(&nyquist, 0.25).unwrap(), (0., 1.));
        assert_eq!(fourier_point(&[], -0.5).unwrap(), (0., 0.));
    }

    #[test]
    fn reconstruction_and_parseval() {
        for n in [1, 7, 12] {
            let samples: Vec<_> = (0..n)
                .map(|j| (j as f64 / n as f64, (j as f64).cos()))
                .collect();
            let terms = fourier_coefficients(&samples).unwrap();
            let power = terms.iter().map(|(_, x, y)| x * x + y * y).sum::<f64>();
            let mean = samples.iter().map(|(x, y)| x * x + y * y).sum::<f64>() / n as f64;
            assert!((power - mean).abs() < 1e-13);
            for (j, &sample) in samples.iter().enumerate() {
                near(fourier_point(&terms, j as f64 / n as f64).unwrap(), sample);
            }
        }
    }

    #[test]
    fn lissajous_between_samples() {
        near(lissajous(-0.25, 1, -1, 0.).unwrap(), (-1., 1.));
        near(
            lissajous(0., 1, 1, std::f64::consts::FRAC_PI_2).unwrap(),
            (1., 0.),
        );
        let curve = |t| lissajous(t, 3, 2, 0.4).unwrap();
        let samples: Vec<_> = (0..16).map(|j| curve(j as f64 / 16.)).collect();
        let mut terms = fourier_coefficients(&samples).unwrap();
        terms.retain(|(_, x, y)| x * x + y * y > 1e-20);
        assert_eq!(
            terms.iter().map(|t| t.0).collect::<Vec<_>>(),
            [2, 3, -3, -2]
        );
        near(fourier_point(&terms, 0.37).unwrap(), curve(0.37));
    }

    #[test]
    fn large_frequencies_keep_their_phase() {
        // (2^53 - 1) 3/4 is a quarter turn over a whole number.
        let k = (1 << 53) - 1;
        near(fourier_point(&[(k, 1., 0.)], 0.75).unwrap(), (0., 1.));
        near(fourier_point(&[(-k, 1., 0.)], 0.75).unwrap(), (0., -1.));
        near(lissajous(0.75, k, 1, 0.).unwrap(), (1., -1.));
    }

    #[test]
    fn invalid_inputs() {
        assert!(fourier_coefficients(&[]).is_err());
        assert!(fourier_coefficients(&[(f64::NAN, 0.)]).is_err());
        assert!(fourier_coefficients(&[(1e308, 0.); 2]).is_err());
        assert!(lissajous(0., 1 << 53, 1, 0.).is_err());
        assert!(fourier_point(&[(i64::MIN, 1., 0.)], 0.).is_err());
        assert!(fourier_point(&[], f64::INFINITY).is_err());
        assert!(fourier_point(&[(1, 0., f64::NAN)], 0.).is_err());
    }
}
