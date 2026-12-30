//! Physicists' Hermite and ordinary Laguerre reference, n <= 12.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Family { Hermite, Laguerre }
fn validate(n: usize)->Result<(), &'static str>{
    if n <=12 {Ok(())} else {Err("Expected order 0..12")}
}
fn factors(f: Family,k:i64)->(i64,i64,i64){
    match f {Family::Hermite=>(0,2,2*k),Family::Laguerre=>(2*k+1,-1,k*k)}
}
fn factorial(n:usize)->i64{(1..=n as i64).product()}
pub fn orthogonal_coefficients(f:Family,n:usize)->Result<Vec<i64>, &'static str>{
    validate(n)?;
    let (mut prev,mut p)=(vec![],vec![1]);
    for k in 0..n {
        let (a,b,c)=factors(f,k as i64);
        let next:Vec<i64>=(0..k+2).map(|j|a*p.get(j).copied().unwrap_or(0)+b*j.checked_sub(1).and_then(|i|p.get(i)).copied().unwrap_or(0)-c*prev.get(j).copied().unwrap_or(0)).collect();
        if next.iter().any(|v|v.abs()>9007199254740991){return Err("Coefficient not exactly representable");}
        (prev,p)=(p,next);
    }
    Ok(p)
}
pub fn orthogonal_jet(f:Family,n:usize,x:f64)->Result<[f64;3], &'static str>{
    validate(n)?;
    if !(match f {Family::Hermite=>(-8.0..=8.0).contains(&x),Family::Laguerre=>(0.0..=32.0).contains(&x)}){return Err("Expected finite x in allowed domain");}
    let (mut prev,mut p)=([0.;3],[1.,0.,0.]);
    for k in 0..n{
        let (a,b,c)=factors(f,k as i64);
        let (a,b,c)=(a as f64,b as f64,c as f64);
        let z=a+b*x;
        (prev,p)=(p,[z*p[0]-c*prev[0],z*p[1]+b*p[0]-c*prev[1],z*p[2]+2.*b*p[1]-c*prev[2]]);
    }
    let scale=if f==Family::Hermite {1.} else {factorial(n) as f64};
    Ok(p.map(|v|v/scale))
}
pub fn orthogonal_norm_squared(f:Family,n:usize)->Result<f64,&'static str>{
    validate(n)?;
    Ok(if f==Family::Hermite{2_f64.powi(n as i32)*factorial(n) as f64*std::f64::consts::PI.sqrt()}else{1.})
}
pub fn orthogonal_mode(f:Family,n:usize,x:f64)->Result<f64,&'static str>{
    Ok(orthogonal_jet(f,n,x)?[0]*(if f==Family::Hermite{-x*x/2.}else{-x/2.}).exp()/orthogonal_norm_squared(f,n)?.sqrt())
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]
    fn independent_reference(){
        for line in include_str!("../tests/special-functions/orthogonal-fixtures.tsv").lines(){
            let a:Vec<_>=line.split('\t').collect();
            let f=if a[0]=="hermite"{Family::Hermite}else{Family::Laguerre};
            let n=a[1].parse::<usize>().unwrap();
            let x=a[2].parse::<f64>().unwrap();
            let c:Vec<_>=a[3].split(',').map(|v|v.parse::<i64>().unwrap()).collect();
            let r:Vec<_>=a[4..].iter().map(|v|v.parse::<f64>().unwrap()).collect();
            assert_eq!(orthogonal_coefficients(f,n).unwrap(),c);
            let got=orthogonal_jet(f,n,x).unwrap();
            for i in 0..3{assert!((got[i]-r[i]).abs()<=r[i+3],"{}",line);}
            assert!((orthogonal_norm_squared(f,n).unwrap()-r[6]).abs()<=2e-15*r[6]);
            assert!((orthogonal_mode(f,n,x).unwrap()-r[7]).abs()<=r[8]);
        }
    }
    #[test]
    fn domains(){
        for f in [Family::Hermite,Family::Laguerre]{
            assert!(orthogonal_jet(f,13,1.).is_err());
            for x in [f64::INFINITY,f64::NAN,33.,-9.]{
                assert!(orthogonal_jet(f,2,x).is_err());
            }
        }
        assert!(orthogonal_jet(Family::Laguerre,2,-f64::from_bits(1)).is_err());
    }
}
