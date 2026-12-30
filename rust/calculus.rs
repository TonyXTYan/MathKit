//! Polynomial calculus, Newton interpolation and fixed-grid quadrature.

type CalcResult<T> = Result<T, &'static str>;

fn finite(x: f64) -> CalcResult<f64> {
    x.is_finite().then_some(x).ok_or("Expected finite real numbers throughout")
}
fn vector(a: &[f64]) -> CalcResult<()> {
    if a.is_empty() { return Err("Expected a non-empty array"); }
    for &x in a { finite(x)?; }
    Ok(())
}

pub fn polynomial_value(a: &[f64], x: f64) -> CalcResult<f64> {
    vector(a)?; finite(x)?;
    let mut p = 0.0;
    for &c in a.iter().rev() { p = finite(x*p+c)?; }
    Ok(p)
}

/// Returns (value, first derivative, second derivative).
pub fn polynomial_jet(a: &[f64], x: f64) -> CalcResult<(f64,f64,f64)> {
    vector(a)?; finite(x)?;
    let (mut value, mut first, mut second) = (0.0,0.0,0.0);
    for &c in a.iter().rev() {
        second = finite(x*second+2.0*first)?;
        first = finite(x*first+value)?;
        value = finite(x*value+c)?;
    }
    Ok((value,first,second))
}

pub fn derivative_coefficients(a: &[f64]) -> CalcResult<Vec<f64>> {
    vector(a)?;
    if a.len() == 1 { return Ok(vec![0.0]); }
    a.iter().enumerate().skip(1).map(|(i,&v)| finite(i as f64*v)).collect()
}
pub fn antiderivative_coefficients(a: &[f64]) -> CalcResult<Vec<f64>> {
    vector(a)?;
    let mut c = Vec::with_capacity(a.len()+1);
    c.push(0.0);
    for (i,&v) in a.iter().enumerate() {
        let q = v/(i+1) as f64;
        if i > 0 && v != 0.0 && q.abs() < f64::MIN_POSITIVE {
            return Err("Primitive coefficient is under-resolved");
        }
        c.push(q);
    }
    Ok(c)
}
pub fn polynomial_integral(a: &[f64], lo: f64, hi: f64) -> CalcResult<f64> {
    vector(a)?; finite(lo)?; finite(hi)?;
    if lo == hi { return Ok(0.0); }
    let width = finite(hi-lo)?;
    let c = antiderivative_coefficients(a)?;
    let (mut p,mut q) = (0.0,0.0);
    for i in (0..c.len()).rev() {
        q = finite(lo*q+p)?;
        if i > 0 { p = finite(hi*p+c[i])?; }
    }
    finite(width*q)
}

fn nodes(x: &[f64]) -> CalcResult<()> {
    vector(x)?;
    if x.len() > 512 { return Err("Expected at most 512 distinct interpolation nodes"); }
    for i in 0..x.len() {
        if x[..i].contains(&x[i]) { return Err("Expected distinct interpolation nodes"); }
    }
    Ok(())
}
pub fn newton_coefficients(x: &[f64], y: &[f64]) -> CalcResult<Vec<f64>> {
    nodes(x)?; vector(y)?;
    if x.len() != y.len() { return Err("Expected one value per node"); }
    let mut c = y.to_vec();
    for order in 1..x.len() {
        for i in (order..x.len()).rev() {
            let span = finite(x[i]-x[i-order])?;
            c[i] = finite((c[i]-c[i-1])/span)?;
        }
    }
    Ok(c)
}
pub fn evaluate_newton(x: &[f64], c: &[f64], t: f64) -> CalcResult<f64> {
    nodes(x)?; vector(c)?; finite(t)?;
    if x.len() != c.len() { return Err("Expected one coefficient per node"); }
    let mut p = c[c.len()-1];
    for i in (0..c.len()-1).rev() { p = finite(p*finite(t-x[i])?+c[i])?; }
    Ok(p)
}

fn quadrature(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64, n: usize, simpson: bool) -> CalcResult<f64> {
    finite(lo)?; finite(hi)?;
    if n == 0 || n > 1_000_000 || (simpson && n%2 != 0) {
        return Err("Expected 1–1000000 panels (even for Simpson)");
    }
    if lo == hi { return Ok(0.0); }
    let sign = if lo < hi { 1.0 } else { std::mem::swap(&mut lo,&mut hi); -1.0 };
    let width = finite(hi-lo)?;
    let h = width/n as f64;
    if h == 0.0 { return Err("Grid spacing is unresolved"); }
    let (mut total,mut correction,mut previous) = (0.0,0.0,lo);
    for i in 0..=n {
        let x = if i == n { hi } else { finite(lo+i as f64*h)? };
        if i > 0 && !(x > previous && x <= hi && ((x-previous)/h-1.0).abs() <= 1e-8) {
            return Err("Grid spacing is unresolved or materially unequal");
        }
        previous = x;
        let w = if simpson {
            (if i == 0 || i == n {1.0} else if i%2 != 0 {4.0} else {2.0})/(3.0*n as f64)
        } else {
            (if i == 0 || i == n {0.5} else {1.0})/n as f64
        };
        let value = finite(f(x))?;
        let weighted = finite(w*value)?;
        if value != 0.0 && weighted.abs() < f64::MIN_POSITIVE {
            return Err("Weighted quadrature term is under-resolved");
        }
        let term = finite(weighted-correction)?;
        let next = finite(total+term)?;
        correction = finite((next-total)-term)?;
        total = next;
    }
    finite(sign*(width*total))
}
pub fn trapezoid(f: impl Fn(f64) -> f64, lo: f64, hi: f64, n: usize) -> CalcResult<f64> {
    quadrature(f,lo,hi,n,false)
}
pub fn simpson(f: impl Fn(f64) -> f64, lo: f64, hi: f64, n: usize) -> CalcResult<f64> {
    quadrature(f,lo,hi,n,true)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn near(a:f64,b:f64) { assert!((a-b).abs()<=1e-12*b.abs().max(1.0),"{} != {}",a,b); }
    fn vec_near(a:&[f64],b:&[f64]) { assert_eq!(a.len(),b.len()); for (&x,&y) in a.iter().zip(b){near(x,y);} }
    fn num(t:&str)->f64 { t.parse().unwrap() }
    fn nums(t:&str)->Vec<f64> { t.split(',').map(num).collect() }

    #[test]
    fn shared_fixtures() {
        for line in include_str!("../tests/calculus-fixtures.tsv").lines() {
            if line.is_empty() || line.starts_with('#') { continue; }
            let r:Vec<_>=line.split('\t').collect();
            match r[0] {
                "poly"=>{
                    let c=nums(r[1]);let x=num(r[2]);let a=num(r[3]);let b=num(r[4]);
                    let (v,d,e)=polynomial_jet(&c,x).unwrap();vec_near(&[v,d,e],&[num(r[5]),num(r[6]),num(r[7])]);
                    near(polynomial_value(&c,x).unwrap(),v);
                    let dc=derivative_coefficients(&c).unwrap();
                    near(polynomial_value(&dc,x).unwrap(),d);
                    near(polynomial_value(&derivative_coefficients(&dc).unwrap(),x).unwrap(),e);
                    vec_near(&derivative_coefficients(&antiderivative_coefficients(&c).unwrap()).unwrap(),&c);
                    near(polynomial_integral(&c,a,b).unwrap(),num(r[8]));
                    near(polynomial_integral(&c,b,a).unwrap(),-num(r[8]));
                },
                "interp"=>{
                    let x=nums(r[1]);let y=nums(r[2]);let c=newton_coefficients(&x,&y).unwrap();
                    vec_near(&c,&nums(r[4]));near(evaluate_newton(&x,&c,num(r[3])).unwrap(),num(r[5]));
                    for (&t,&v) in x.iter().zip(&y) {near(evaluate_newton(&x,&c,t).unwrap(),v);}
                },
                "quad"=>{
                    let c=nums(r[1]);let a=num(r[2]);let b=num(r[3]);let n=r[4].parse().unwrap();
                    let f=|x|polynomial_value(&c,x).unwrap();
                    near(trapezoid(f,a,b,n).unwrap(),num(r[5]));near(simpson(f,a,b,n).unwrap(),num(r[6]));
                },
                _=>panic!("Unexpected fixture"),
            }
        }
    }
    #[test]
    fn refinement_and_scale() {
        let e1=trapezoid(|x|x*x,0.0,1.0,8).unwrap()-1.0/3.0;
        let e2=trapezoid(|x|x*x,0.0,1.0,16).unwrap()-1.0/3.0; near(e1/e2,4.0);
        let e1=simpson(|x|x.powi(4),0.0,1.0,8).unwrap()-1.0/5.0;
        let e2=simpson(|x|x.powi(4),0.0,1.0,16).unwrap()-1.0/5.0;near(e1/e2,16.0);
        assert_eq!(polynomial_integral(&[1.0],1e16,1e16+2.0).unwrap(),2.0);
        assert_eq!(derivative_coefficients(&[2.0]).unwrap(),vec![0.0]);
        assert_eq!(trapezoid(|_|panic!("zero width"),3.0,3.0,1).unwrap(),0.0);
        near(trapezoid(|_|1e308,0.0,0.1,100).unwrap(),1e307);
    }
    #[test]
    fn under_resolved_grid_and_scale() {
        let (a,b) = (1e16,1e16+6.0);
        let min = f64::from_bits(1);
        let shifted = |x| x-1e16;
        let tiny = |_| f64::from_bits(1);
        let normal = |_| f64::MIN_POSITIVE;
        let affine = |x| 1.0+x;
        let zero = |_| 0.0;
        type Rule = fn(fn(f64)->f64,f64,f64,usize)->CalcResult<f64>;
        let rules: [Rule;2] = [|f,a,b,n| trapezoid(f,a,b,n), |f,a,b,n| simpson(f,a,b,n)];
        for rule in rules {
            assert_eq!(rule(shifted,a,b,2),Err("Grid spacing is unresolved or materially unequal"));
            assert_eq!(rule(shifted,b,a,2),Err("Grid spacing is unresolved or materially unequal"));
            assert_eq!(rule(tiny,0.0,1e308,8),Err("Weighted quadrature term is under-resolved"));
            assert_eq!(rule(normal,1e308,0.0,8),Err("Weighted quadrature term is under-resolved"));
            near(rule(affine,0.0,1.0,10000).unwrap(),1.5);
            near(rule(affine,1.0,0.0,10000).unwrap(),-1.5);
            assert_eq!(rule(zero,0.0,1e308,8).unwrap(),0.0);
        }
        for v in [min,3.0*min,-min,-3.0*min] {
            assert_eq!(antiderivative_coefficients(&[0.0,v]),Err("Primitive coefficient is under-resolved"));
            assert_eq!(polynomial_integral(&[0.0,v],0.0,1e162),Err("Primitive coefficient is under-resolved"));
            assert_eq!(polynomial_integral(&[0.0,v],1e162,0.0),Err("Primitive coefficient is under-resolved"));
        }
        assert_eq!(antiderivative_coefficients(&[min,0.0]).unwrap(),vec![0.0,min,0.0]);
        assert_eq!(polynomial_integral(&[0.0,min],1.0,1.0).unwrap(),0.0);
    }
    #[test]
    fn invalid() {
        assert!(polynomial_jet(&[],1.0).is_err());assert!(polynomial_jet(&[f64::NAN],1.0).is_err());
        assert!(polynomial_value(&[1e308,1e308],2.0).is_err());
        assert!(polynomial_integral(&[1.0],-1e308,1e308).is_err());
        assert!(newton_coefficients(&[0.0,-0.0],&[1.0,2.0]).is_err());
        assert!(newton_coefficients(&[0.0],&[1.0,2.0]).is_err());
        assert!(newton_coefficients(&[-1e308,1e308],&[1.0,2.0]).is_err());
        assert!(evaluate_newton(&[0.0,1.0],&[1.0],0.0).is_err());
        assert!(simpson(|x|x,0.0,1.0,1).is_err());assert!(simpson(|x|x,0.0,1.0,1000001).is_err());
        assert!(trapezoid(|x|x,1e16,1e16+2.0,2).is_err());
        assert!(trapezoid(|_|f64::INFINITY,0.0,1.0,1).is_err());
        assert!(simpson(|_|1e308,0.0,2.0,2).is_err());
    }
}
