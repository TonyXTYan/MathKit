//! Exact bounded open Toda and one-soliton KdV reference.
type Matrix=Vec<Vec<i64>>;
fn integer(x:i64,cap:i64)->bool{(-cap..=cap).contains(&x)}
fn matrix<F:Fn(usize,usize)->i64>(n:usize,f:F)->Matrix{(0..n).map(|i|(0..n).map(|j|f(i,j)).collect()).collect()}
fn mul(a:&Matrix,b:&Matrix)->Matrix{matrix(a.len(),|i,j|a[i].iter().enumerate().map(|(k,x)|x*b[k][j]).sum())}
fn trace(a:&Matrix)->i64{a.iter().enumerate().map(|(i,r)|r[i]).sum()}
#[derive(Debug,PartialEq,Eq)]pub struct Toda{pub l:Matrix,pub b:Matrix,pub ldot:Matrix,pub adot:Vec<i64>,pub bdot:Vec<i64>,pub scale:i64,pub derivative_scale:i64,pub moments:Vec<[i64;5]>,pub determinant:[i64;4]}
pub fn toda_lax(a:&[i64],b:&[i64],scale:i64)->Result<Toda,&'static str>{
    let n=b.len();if !(2..=4).contains(&n)||a.len()!=n-1||a.iter().chain(b).any(|x|!integer(*x,100))||!integer(scale,100)||scale<=0{return Err("bad Toda coordinates")}
    let l=matrix(n,|i,j|if i==j{b[i]}else if i.abs_diff(j)==1{a[i.min(j)]}else{0});
    let bm=matrix(n,|i,j|if j==i+1{a[i]}else if i==j+1{-a[j]}else{0});
    let bl=mul(&bm,&l);let lb=mul(&l,&bm);let ldot=matrix(n,|i,j|bl[i][j]-lb[i][j]);
    let adot=(0..n-1).map(|i|ldot[i][i+1]).collect::<Vec<_>>();let bdot=(0..n).map(|i|ldot[i][i]).collect::<Vec<_>>();
    let mut p=matrix(n,|i,j|if i==j{1}else{0});let mut moments=vec![];
    for m in 1..=n{let q=mul(&p,&l);moments.push([m as i64,trace(&q),scale.pow(m as u32),m as i64*trace(&mul(&p,&ldot)),scale.pow(m as u32+1)]);p=q;}
    let(mut old,mut cur,mut olddot,mut curdot)=(1,b[0],0,bdot[0]);
    for i in 1..n{let next=b[i]*cur-a[i-1]*a[i-1]*old;let nextdot=bdot[i]*cur+b[i]*curdot-2*a[i-1]*adot[i-1]*old-a[i-1]*a[i-1]*olddot;old=cur;cur=next;olddot=curdot;curdot=nextdot;}
    Ok(Toda{l,b:bm,ldot,adot,bdot,scale,derivative_scale:scale*scale,moments,determinant:[cur,scale.pow(n as u32),curdot,scale.pow(n as u32+1)]})
}
pub type Rat=[i64;2];
#[derive(Debug,PartialEq,Eq)]pub struct Kdv{pub u:Rat,pub ux:Rat,pub uxx:Rat,pub uxxx:Rat,pub ut:Rat,pub nonlinear:Rat,pub residual:Rat,pub speed:Rat,pub mass:Rat,pub l2:Rat,pub hamiltonian:Rat}
pub fn kdv_soliton(p:i64,q:i64,s:i64)->Result<Kdv,&'static str>{
    if !integer(p,20)||p<=0||!integer(q,20)||!integer(s,20)||s<=0||q.abs()>s{return Err("bad KdV tanh-coordinate")}
    let z=q*q;let w=s*s-z;let p5=p.pow(5);let u=2*p*p*w;let ux=-4*p.pow(3)*q*w;let uxx=-4*p.pow(4)*w*(s*s-3*z);let ut=16*p5*q*w;let uxxx=16*p5*q*w*(2*s*s-3*z);let nonlinear=-48*p5*q*w*w;
    Ok(Kdv{u:[u,s.pow(4)],ux:[ux,s.pow(6)],uxx:[uxx,s.pow(8)],uxxx:[uxxx,s.pow(10)],ut:[ut,s.pow(8)],nonlinear:[nonlinear,s.pow(10)],residual:[ut*s*s+uxxx+nonlinear,s.pow(10)],speed:[4*p*p,s*s],mass:[4*p,s],l2:[16*p.pow(3),3*s.pow(3)],hamiltonian:[-32*p5,5*s.pow(5)]})
}
#[cfg(test)]mod tests{
    use super::*;
    fn arr(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    fn rows(a:&[i64],n:usize)->Matrix{a.chunks_exact(n).map(|r|r.to_vec()).collect()}
    #[test]fn fixtures(){for line in include_str!("../tests/fixtures/integrable.txt").lines(){
        let p=line.split('|').collect::<Vec<_>>();
        if p[0]=="toda"{
            let a=arr(p[1]);let b=arr(p[2]);let s=p[3].parse::<i64>().unwrap();let n=b.len();let d=arr(p[10]);let moments=arr(p[9]).chunks_exact(5).map(|r|[r[0],r[1],r[2],r[3],r[4]]).collect();
            assert_eq!(toda_lax(&a,&b,s).unwrap(),Toda{l:rows(&arr(p[4]),n),b:rows(&arr(p[5]),n),ldot:rows(&arr(p[6]),n),adot:arr(p[7]),bdot:arr(p[8]),scale:s,derivative_scale:s*s,moments,determinant:[d[0],d[1],d[2],d[3]]});
        }else{
            let a=arr(p[4]);let r=|i:usize|[a[2*i],a[2*i+1]];
            assert_eq!(kdv_soliton(p[1].parse().unwrap(),p[2].parse().unwrap(),p[3].parse().unwrap()).unwrap(),Kdv{u:r(0),ux:r(1),uxx:r(2),uxxx:r(3),ut:r(4),nonlinear:r(5),residual:r(6),speed:r(7),mass:r(8),l2:r(9),hamiltonian:r(10)});
        }
    }}
    #[test]fn guards(){
        assert!(toda_lax(&[],&[0],1).is_err());assert!(toda_lax(&[0],&[0,0],0).is_err());assert!(toda_lax(&[i64::MIN],&[0,0],1).is_err());
        for &(p,q,s) in &[(0,0,1),(1,2,1),(1,0,0),(21,0,1),(1,0,21),(1,i64::MIN,1)]{assert!(kdv_soliton(p,q,s).is_err())}
        assert_eq!(toda_lax(&[0],&[0,1],1).unwrap().determinant,[0,1,0,1]);assert_eq!(kdv_soliton(1,1,1).unwrap().u,[0,1]);
    }
}
