//! Exact bounded reference certificates. i128 is ample: every projected
//! coefficient has magnitude < 10^14, so 25 products weighted by 2520
//! have magnitude < 10^33, below i128::MAX (~1.7e38).
type Res<T>=Result<T,&'static str>;
const QMAX:i128=1_000_000;
const NMAX:i128=1_000_000_000_000;
pub const SCALE:i128=2520;
const BASIS:[[i128;5];5]=[[1,0,0,0,0],[-1,2,0,0,0],[1,-6,6,0,0],[-1,12,-30,20,0],[1,-20,90,-140,70]];
fn bounded(n:i128,lo:i128,hi:i128)->Res<i128>{if n<lo||n>hi{Err("integer outside supported bounds")}else{Ok(n)}}
fn tolerance(p:i128,q:i128)->Res<(i128,i128)>{Ok((bounded(p,1,QMAX)?,bounded(q,1,QMAX)?))}
#[derive(Clone,Copy,Debug)]
pub enum Sequence{Reciprocal,HalfGeometric}
fn accepted(kind:Sequence,p:i128,q:i128,n:i128)->bool{
    match kind{Sequence::Reciprocal=>p*(n+1)>q,Sequence::HalfGeometric=>n>=20||p*(1i128<<n)>q}
}
pub fn sequence_witness(kind:Sequence,p:i128,q:i128)->Res<i128>{
    let (p,q)=tolerance(p,q)?;
    match kind{Sequence::Reciprocal=>Ok(q/p),Sequence::HalfGeometric=>{let mut n=0;while !accepted(kind,p,q,n){n+=1}Ok(n)}}
}
pub fn check_sequence_witness(kind:Sequence,p:i128,q:i128,n:i128)->Res<bool>{
    let (p,q)=tolerance(p,q)?;Ok(accepted(kind,p,q,bounded(n,0,NMAX)?))
}
pub fn quadratic_delta(a:i128,b:i128,c:i128,p:i128,q:i128)->Res<(i128,i128)>{
    let (a,b,c)=(bounded(a,-1000,1000)?,bounded(b,-1000,1000)?,bounded(c,-1000,1000)?);
    let (p,q)=tolerance(p,q)?;let l=a.abs()*(2*c.abs()+1)+b.abs();let den=q*(l+1);
    Ok(if p>=den{(1,1)}else{(p,den)})
}
pub fn pointwise_power_witness(a:i128,b:i128,p:i128,q:i128)->Res<(i128,i128)>{
    let b=bounded(b,1,QMAX)?;let a=bounded(a,0,b)?;let(p,q)=tolerance(p,q)?;
    if a==b{return Ok((1,0))}
    let (num,den)=(b*q,(b-a)*p);Ok((0,(num+den-1)/den))
}
pub fn nonuniform_power_witness(n:i128)->Res<((i128,i128),(i128,i128))>{
    let n=bounded(n,1,QMAX)?;Ok(((2*n-1,2*n),(1,2)))
}
fn coefficients(v:&[i128])->Res<[i128;5]>{
    if v.is_empty()||v.len()>5{return Err("one to five integer coefficients")}
    let mut a=[0;5];for(i,x)in v.iter().enumerate(){a[i]=bounded(*x,-1000,1000)?}Ok(a)
}
fn dot(a:&[i128;5],b:&[i128;5])->i128{
    let mut s=0;for i in 0..5{for j in 0..5{s+=a[i]*b[j]*(SCALE/(i+j+1) as i128)}}s
}
pub fn polynomial_inner_product_scaled(a:&[i128],b:&[i128])->Res<i128>{Ok(dot(&coefficients(a)?,&coefficients(b)?))}
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct Projection{
    pub scale:i128,pub basis_coefficients_scaled:Vec<i128>,pub projected_scaled:[i128;5],
    pub residual_scaled:[i128;5],pub norm_squared_scaled:i128,pub projection_norm_squared_scaled:i128,
    pub residual_norm_squared_scaled:i128,pub residual_inner_products_scaled:Vec<i128>,
}
pub fn finite_legendre_projection(input:&[i128],count:usize)->Res<Projection>{
    if count>5{return Err("basis count in [0,5]")}
    let a=coefficients(input)?;
    let c:Vec<i128>=(0..count).map(|k|(2*k+1)as i128*dot(&a,&BASIS[k])).collect();
    let p=std::array::from_fn(|i|(0..count).map(|k|c[k]*BASIS[k][i]).sum());
    let r=std::array::from_fn(|i|SCALE*a[i]-p[i]);
    Ok(Projection{scale:SCALE,basis_coefficients_scaled:c,projected_scaled:p,residual_scaled:r,
        norm_squared_scaled:SCALE*SCALE*dot(&a,&a),projection_norm_squared_scaled:dot(&p,&p),
        residual_norm_squared_scaled:dot(&r,&r),residual_inner_products_scaled:BASIS[..count].iter().map(|b|dot(&r,b)).collect()})
}
pub fn check_quadratic_delta(a:i128,b:i128,c:i128,p:i128,q:i128,num:i128,den:i128)->Res<bool>{
    let (a,b,c)=(bounded(a,-1000,1000)?,bounded(b,-1000,1000)?,bounded(c,-1000,1000)?);
    let(p,q)=tolerance(p,q)?;let(num,den)=(bounded(num,1,10_000_000_000_000)?,bounded(den,1,10_000_000_000_000)?);
    let l=a.abs()*(2*c.abs()+1)+b.abs();
    Ok(num<=den&&q*l*num<=p*den)
}
pub fn check_pointwise_power_witness(a:i128,b:i128,p:i128,q:i128,n:i128)->Res<bool>{
    let b=bounded(b,1,QMAX)?;let a=bounded(a,0,b)?;let(p,q)=tolerance(p,q)?;let n=bounded(n,0,NMAX)?;
    Ok(a==b||q*b<p*(b+n*(b-a)))
}
#[cfg(test)]
mod tests{
    use super::*;
    fn csv(xs:&[i128])->String{xs.iter().map(i128::to_string).collect::<Vec<_>>().join(",")}
    fn vals(s:&str)->Vec<i128>{if s.is_empty(){vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
    #[test]fn parity(){
        for l in include_str!("../tests/analysis-certificates.tsv").lines(){
            let s:Vec<_>=l.split('\t').collect();
            let v=vals(s[1]);
            let got=match s[0]{
                "reciprocal"|"half-geometric"=>{let k=if s[0]=="reciprocal"{Sequence::Reciprocal}else{Sequence::HalfGeometric};let n=sequence_witness(k,v[0],v[1]).unwrap();
                    assert!(check_sequence_witness(k,v[0],v[1],n).unwrap());if n>0{assert!(!check_sequence_witness(k,v[0],v[1],n-1).unwrap())}n.to_string()},
                "delta"=>{let (a,b)=quadratic_delta(v[0],v[1],v[2],v[3],v[4]).unwrap();assert!(check_quadratic_delta(v[0],v[1],v[2],v[3],v[4],a,b).unwrap());csv(&[a,b])},
                "pointwise"=>{let(a,b)=pointwise_power_witness(v[0],v[1],v[2],v[3]).unwrap();assert!(check_pointwise_power_witness(v[0],v[1],v[2],v[3],b).unwrap());csv(&[a,b])},
                "nonuniform"=>{let((a,b),(c,d))=nonuniform_power_witness(v[0]).unwrap();csv(&[a,b,c,d])},
                "inner"=>polynomial_inner_product_scaled(&v,&vals(s[2])).unwrap().to_string(),
                "projection"=>{let k=s[2].parse().unwrap();let p=finite_legendre_projection(&v,k).unwrap();
                    assert_eq!(p.norm_squared_scaled,p.projection_norm_squared_scaled+p.residual_norm_squared_scaled);
                    assert!(p.residual_inner_products_scaled.iter().all(|z|*z==0));
                    [csv(&p.basis_coefficients_scaled),csv(&p.projected_scaled),csv(&p.residual_scaled),
                    csv(&[p.norm_squared_scaled,p.projection_norm_squared_scaled,p.residual_norm_squared_scaled]),
                    csv(&p.residual_inner_products_scaled)].join(";")},
                _=>panic!("unknown fixture")
            };
            assert_eq!(got,s[3],"{l}");
        }
    }
    #[test]fn invalid(){
        assert!(!check_quadratic_delta(0,2,0,1,4,1,1).unwrap());
        assert!(!check_pointwise_power_witness(1,2,1,10,0).unwrap());
        assert!(sequence_witness(Sequence::Reciprocal,0,1).is_err());
        assert!(check_sequence_witness(Sequence::HalfGeometric,1,2,-1).is_err());
        assert!(quadratic_delta(1001,0,0,1,2).is_err());
        assert!(pointwise_power_witness(2,1,1,2).is_err());
        assert!(nonuniform_power_witness(0).is_err());
        assert!(finite_legendre_projection(&[],1).is_err());
        assert!(finite_legendre_projection(&[1001],1).is_err());
        assert!(finite_legendre_projection(&[0],6).is_err());
    }
}
