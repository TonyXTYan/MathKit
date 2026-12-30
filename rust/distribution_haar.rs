//! Exact bounded polynomial pairings and integer Haar. i128 bounds documented.
type Res<T>=Result<T,&'static str>;
type Rational=[i128;2];
fn integer(v:i64,lo:i64,hi:i64)->Res<i64>{if (lo..=hi).contains(&v){Ok(v)}else{Err("Integer outside domain")}}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{(a,b)=(b,a%b);}a}
fn rational(a:i128,b:i128)->Rational{let g=gcd(a,b);[a/g,b/g]}
fn polynomial(c:&[i64])->Res<Vec<i128>>{
    if !(1..=7).contains(&c.len()){return Err("Expected degree 0..6");}
    c.iter().map(|&v|integer(v,-1000,1000).map(|x|x as i128)).collect()
}
fn point(a:i64,d:i64)->Res<i128>{integer(d,1,1024)?;Ok(integer(a,-4*d,4*d)? as i128)}
fn derive(mut p:Vec<i128>,order:usize)->Res<Vec<i128>>{
    if order>6{return Err("Expected derivative 0..6");}
    for _ in 0..order{p=p.iter().enumerate().skip(1).map(|(i,v)|i as i128*v).collect();}
    Ok(p)
}
fn choose(n:usize,k:usize)->i128{(1..=k).fold(1_i128,|r,i|r*(n-i+1) as i128/i as i128)}
fn common(d:i128)->i128{420*d.pow(6)}
fn evalnum(p:&[i128],a:i128,d:i128)->i128{
    p.iter().enumerate().map(|(j,v)|420*v*a.pow(j as u32)*d.pow((6-j) as u32)).sum()
}
pub fn polynomial_delta_pair(c:&[i64],a:i64,den:i64,order:usize)->Res<Rational>{
    let p=derive(polynomial(c)?,order)?;let x=point(a,den)?;let d=den as i128;
    Ok(rational((-1_i128).pow(order as u32)*evalnum(&p,x,d),common(d)))
}
#[derive(Debug,PartialEq,Eq)]
pub struct BoxPair{pub pair:Rational,pub delta:Rational,pub error:Rational,pub bound:Rational}
pub fn polynomial_box_pair(c:&[i64],a:i64,width:i64,den:i64,order:usize)->Res<BoxPair>{
    let p=derive(polynomial(c)?,order)?;let x=point(a,den)?;let h=integer(width,1,den)? as i128;let d=den as i128;let dd=common(d);
    let sign=(-1_i128).pow(order as u32);let delta=sign*evalnum(&p,x,d);
    let mut total=0_i128;
    for (j,v) in p.iter().enumerate(){for k in (0..=j).step_by(2){
        total+=v*choose(j,k)*x.pow((j-k) as u32)*h.pow(k as u32)*d.pow((6-j) as u32)*(420/(k+1) as i128);
    }}
    total*=sign;
    let second:i128=p.iter().enumerate().skip(2).map(|(j,v)|v.abs()*(j*(j-1)) as i128*5_i128.pow((j-2) as u32)).sum();
    let error=(total-delta).abs();let bn=h*h*second;let bd=6*d*d;
    if error*bd>bn*dd{return Err("Internal mollification bound failure");}
    Ok(BoxPair{pair:rational(total,dd),delta:rational(delta,dd),error:rational(error,dd),bound:rational(bn,bd)})
}
#[derive(Debug,PartialEq,Eq)]
pub struct WeakJump{pub negative_integral:Rational,pub jump:Rational,pub boundary:Rational}
pub fn polynomial_weak_jump(c:&[i64],lo:i64,a:i64,hi:i64,den:i64,left:i64,right:i64)->Res<WeakJump>{
    let p=polynomial(c)?;let (l,x,r)=(point(lo,den)?,point(a,den)?,point(hi,den)?);
    if !(l<x&&x<r){return Err("Expected ordered interval/jump");}
    let (left,right)=(integer(left,-1000,1000)? as i128,integer(right,-1000,1000)? as i128);
    let d=den as i128;let dd=common(d);
    let jump=(right-left)*evalnum(&p,x,d);let boundary=left*evalnum(&p,l,d)-right*evalnum(&p,r,d);
    Ok(WeakJump{negative_integral:rational(jump+boundary,dd),jump:rational(jump,dd),boundary:rational(boundary,dd)})
}
fn length(a:&[i64])->Res<usize>{let n=a.len();if !n.is_power_of_two()||n>1024{Err("Expected power-of-two length 1..1024")}else{Ok(n)}}
fn coefficients(a:&[i64])->Res<usize>{
    let n=length(a)?;integer(a[0],-(n as i64)*1000000,n as i64*1000000)?;let mut k=1;
    while k<n{let limit=(n/k) as i64*1000000;for &v in &a[k..2*k]{integer(v,-limit,limit)?;}k*=2;}
    Ok(n)
}
pub fn finite_haar_analyze(values:&[i64])->Res<Vec<i64>>{
    length(values)?;for &v in values{integer(v,-1000000,1000000)?;}
    let mut p=values.to_vec();let mut levels=vec![];
    while p.len()>1{
        levels.push(p.chunks_exact(2).map(|x|x[0]-x[1]).collect::<Vec<_>>());
        p=p.chunks_exact(2).map(|x|x[0]+x[1]).collect();
    }
    p.extend(levels.into_iter().rev().flatten());
    Ok(p)
}
pub fn finite_haar_synthesize(c:&[i64])->Res<(i64,Vec<i64>)>{
    let n=coefficients(c)?;let mut p=vec![c[0]];let mut k=1;
    while k<n{let mut next=Vec::with_capacity(2*k);for i in 0..k{let d=k as i64*c[k+i];next.extend([p[i]+d,p[i]-d]);}p=next;k*=2;}
    Ok((n as i64,p))
}
pub fn finite_haar_energy(c:&[i64])->Res<i128>{
    let n=coefficients(c)?;let mut energy=(c[0] as i128).pow(2);let mut k=1;
    while k<n{for &v in &c[k..2*k]{energy+=k as i128*(v as i128).pow(2);}k*=2;}
    Ok(energy)
}
#[derive(Debug,PartialEq,Eq)]
pub struct Threshold{pub coefficients:Vec<i64>,pub removed:i64,pub removed_energy:i128}
pub fn finite_haar_threshold(c:&[i64],threshold:i64)->Res<Threshold>{
    let n=coefficients(c)?;let t=integer(threshold,0,32000000)? as i128;let mut c=c.to_vec();let mut k=1;let(mut removed,mut removed_energy)=(0,0_i128);
    while k<n{for v in &mut c[k..2*k]{let square=(*v as i128).pow(2);if square<t*t*(n/k) as i128{if *v!=0{removed+=1;removed_energy+=k as i128*square;}*v=0;}}k*=2;}
    Ok(Threshold{coefficients:c,removed,removed_energy})
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn independent_fixtures(){
        for line in include_str!("../tests/analysis/distribution-haar-fixtures.tsv").lines(){
            let f:Vec<_>=line.split('\t').collect();let a:Vec<i64>=f[1].split(',').map(|x|x.parse().unwrap()).collect();let want:Vec<i128>=f[2].split(',').map(|x|x.parse().unwrap()).collect();
            let mut got:Vec<i128>=vec![];
            match f[0]{
                "delta"=>got.extend(polynomial_delta_pair(&a[3..],a[0],a[1],a[2] as usize).unwrap()),
                "box"=>{let r=polynomial_box_pair(&a[4..],a[0],a[1],a[2],a[3] as usize).unwrap();got.extend(r.pair);got.extend(r.delta);got.extend(r.error);got.extend(r.bound);},
                "jump"=>{let r=polynomial_weak_jump(&a[6..],a[0],a[1],a[2],a[3],a[4],a[5]).unwrap();got.extend(r.negative_integral);got.extend(r.jump);got.extend(r.boundary);},
                "haar"=>{let c=finite_haar_analyze(&a).unwrap();got.extend(c.iter().map(|&v|v as i128));got.push(finite_haar_energy(&c).unwrap());got.extend(finite_haar_synthesize(&c).unwrap().1.into_iter().map(|v|v as i128));},
                "threshold"=>{let r=finite_haar_threshold(&a[1..],a[0]).unwrap();got.extend(r.coefficients.iter().map(|&v|v as i128));got.extend([r.removed as i128,r.removed_energy]);got.extend(finite_haar_synthesize(&r.coefficients).unwrap().1.into_iter().map(|v|v as i128));},
                _=>{let (n,p)=finite_haar_synthesize(&a).unwrap();got.push(n as i128);got.extend(p.into_iter().map(|v|v as i128));got.push(finite_haar_energy(&a).unwrap());}
            }
            assert_eq!(got,want,"{}",line.chars().take(200).collect::<String>());
        }
    }
    #[test]fn domains(){
        assert_eq!(polynomial_delta_pair(&[0,1],0,1,1).unwrap(),[-1,1]);
        assert_eq!(polynomial_box_pair(&[0,0,1],0,1,2,0).unwrap(),BoxPair{pair:[1,12],delta:[0,1],error:[1,12],bound:[1,12]});
        assert_eq!(polynomial_weak_jump(&[1],-1,0,1,1,0,1).unwrap(),WeakJump{negative_integral:[0,1],jump:[1,1],boundary:[-1,1]});
        assert_eq!(finite_haar_threshold(&[0,2,0,0],1).unwrap(),Threshold{coefficients:vec![0,2,0,0],removed:0,removed_energy:0});
        assert_eq!(finite_haar_synthesize(&[1,0]).unwrap(),(2,vec![1,1]));
        assert!(polynomial_delta_pair(&[],0,1,0).is_err());assert!(polynomial_delta_pair(&[1001],0,1,0).is_err());
        assert!(polynomial_delta_pair(&[1],0,0,0).is_err());assert!(polynomial_delta_pair(&[1],5,1,0).is_err());
        assert!(polynomial_delta_pair(&[1],0,1,7).is_err());assert!(polynomial_box_pair(&[1],0,0,1,0).is_err());
        assert!(polynomial_box_pair(&[1],0,2,1,0).is_err());assert!(polynomial_weak_jump(&[0],0,0,1,1,0,1).is_err());
        assert!(finite_haar_analyze(&[1,2,3]).is_err());assert!(finite_haar_analyze(&[1000001]).is_err());
        assert!(finite_haar_synthesize(&[0,2000001]).is_err());assert!(finite_haar_threshold(&[1],-1).is_err());
        assert!(finite_haar_threshold(&[1],32000001).is_err());
    }
}
