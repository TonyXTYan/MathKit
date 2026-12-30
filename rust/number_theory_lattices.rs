//! Exact bounded continued fractions and Gauss reduced planar lattice.
pub fn continued_fraction(a:i64,b:i64)->Result<Vec<[i64;5]>,&'static str>{
    if !(-1_000_000..=1_000_000).contains(&a)||!(1..=1_000_000).contains(&b){return Err("bad rational")}
    let(mut n,mut d,mut p0,mut p1,mut q0,mut q1)=(a,b,0,1,1,0);
    let mut rows=vec![];
    while d!=0{let k=n.div_euclid(d);let r=n.rem_euclid(d);let p=k*p1+p0;let q=k*q1+q0;rows.push([k,p,q,(a*q-b*p).abs(),b*q]);n=d;d=r;p0=p1;p1=p;q0=q1;q1=q;}
    Ok(rows)
}
pub type V=[i64;2];
fn det(a:V,b:V)->i64{a[0]*b[1]-a[1]*b[0]}
fn dot(a:V,b:V)->i64{a[0]*b[0]+a[1]*b[1]}
fn norm(a:V)->i64{dot(a,a)}
#[derive(Debug,PartialEq,Eq)]
pub struct Reduced{pub basis:[V;2],pub transform:[V;2],pub determinant:i64,pub reciprocal_numerators:[V;2],pub reciprocal_denominator:i64,pub steps:usize}
pub fn reduce_lattice(a:V,b:V)->Result<Reduced,&'static str>{
    if a.iter().chain(b.iter()).any(|x|!(-10_000..=10_000).contains(x)){return Err("bad lattice coordinates")}
    let determinant=det(a,b);if determinant==0{return Err("dependent basis")}
    let(mut u,mut v)=(a,b);
    for steps in 0..=128{
        if norm(v)<norm(u){std::mem::swap(&mut u,&mut v)}
        let s=norm(u);let d=dot(u,v);
        if 2*d.abs()<=s{
            let coeff=|w| [det(w,b)/determinant,det(a,w)/determinant];
            let dd=det(u,v);let sign=dd.signum();
            return Ok(Reduced{basis:[u,v],transform:[coeff(u),coeff(v)],determinant:dd,reciprocal_numerators:[[sign*v[1],-sign*v[0]],[-sign*u[1],sign*u[0]]],reciprocal_denominator:dd.abs(),steps})
        }
        if steps==128{break}
        let k=(2*d+s).div_euclid(2*s);let w=[v[0]-k*u[0],v[1]-k*u[1]];
        if norm(w)>=norm(v){return Err("non-decreasing Gauss step")}
        v=w;
    }Err("Gauss step budget exhausted")
}
