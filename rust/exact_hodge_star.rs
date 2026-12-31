//! Exact Hodge star and metric pairing on the reviewed Grassmann parent.
#[allow(dead_code)]
#[path="grassmann_koszul.rs"]mod grassmann;
use self::grassmann::grassmann_algebra;
type Res<T>=Result<T,String>;
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Basis{pub mask:usize,pub complement:usize,pub sign:i64,pub metric_sign:i64}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct HodgeStar{pub star:Vec<i64>,pub star_squared:Vec<i64>,pub star_squared_sign:i64,pub grade:usize,pub dual_grade:usize,pub negative_directions:usize,pub basis:Vec<Basis>,pub certificate_valid:bool}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct MetricPairing{pub metric_inner:i64,pub wedge_top:i64,pub expected_top:i64,pub wedge_product:Vec<i64>,pub star_right:Vec<i64>,pub certificate_valid:bool}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct FourDecompose{pub star:Vec<i64>,pub self_dual_numerator:Vec<i64>,pub anti_self_dual_numerator:Vec<i64>,pub denominator:i64,pub self_star:Vec<i64>,pub anti_star:Vec<i64>,pub dot_numerators:i64,pub norm_squared:i64,pub self_norm_numerator:i64,pub anti_norm_numerator:i64,pub norm_denominator:i64,pub certificate_valid:bool}
struct Setup{sig:Vec<i64>,d:usize,n:usize,o:i64,k:usize,q:usize,basis:Vec<Basis>,sign:i64}
fn unit(x:i64)->Res<i64>{if x==-1||x==1{Ok(x)}else{Err("signature/orientation +/-1".into())}}
fn setup(sig:&[i64],o:i64,k:usize)->Res<Setup>{
 if !(1..=4).contains(&sig.len())||k>sig.len(){return Err("bounded dimension/grade".into())}
 let sig=sig.iter().map(|&x|unit(x)).collect::<Res<Vec<_>>>()?;let d=sig.len();let n=1usize<<d;let o=unit(o)?;let q=sig.iter().filter(|&&x|x<0).count();let mut basis=Vec::new();
 for m in 0..n{if m.count_ones() as usize!=k{continue}let complement=(n-1)^m;let mut metric=1;let mut inversions=0;
 for i in 0..d{if m&(1<<i)!=0{metric*=sig[i];for j in 0..i{if complement&(1<<j)!=0{inversions+=1}}}}
 basis.push(Basis{mask:m,complement,sign:o*metric*if inversions%2!=0{-1}else{1},metric_sign:metric});}
 Ok(Setup{sig,d,n,o,k,q,basis,sign:if (k*(d-k)+q)%2!=0{-1}else{1}})
}
fn coeff(a:&[i64],g:&Setup)->Res<()>{if a.len()!=g.n||a.iter().enumerate().any(|(m,&x)|!(-16..=16).contains(&x)||(x!=0&&m.count_ones()as usize!=g.k)){Err("bounded homogeneous coefficient vector".into())}else{Ok(())}}
fn apply(a:&[i64],g:&Setup)->Vec<i64>{let mut out=vec![0;g.n];for b in &g.basis{out[b.complement]=a[b.mask]*b.sign;}out}
fn inner(a:&[i64],b:&[i64],g:&Setup)->i64{g.basis.iter().map(|z|z.metric_sign*a[z.mask]*b[z.mask]).sum()}
pub fn hodge_star(signature:&[i64],orientation:i64,grade:usize,a:&[i64])->Res<HodgeStar>{
 let g=setup(signature,orientation,grade)?;coeff(a,&g)?;let dual=setup(&g.sig,g.o,g.d-g.k)?;let star=apply(a,&g);let square=apply(&star,&dual);
 if square!=a.iter().map(|x|g.sign*x).collect::<Vec<_>>(){return Err("Hodge square invariant".into())}
 Ok(HodgeStar{star,star_squared:square,star_squared_sign:g.sign,grade:g.k,dual_grade:g.d-g.k,negative_directions:g.q,basis:g.basis,certificate_valid:true})
}
pub fn hodge_metric_pairing(signature:&[i64],orientation:i64,grade:usize,a:&[i64],b:&[i64])->Res<MetricPairing>{
 let g=setup(signature,orientation,grade)?;coeff(a,&g)?;coeff(b,&g)?;let star_right=apply(b,&g);let metric=inner(a,b,&g);let wedge=grassmann_algebra(&vec![0;g.d],a,&star_right)?.product;let top=wedge[g.n-1];let expected=g.o*metric;
 if top!=expected||wedge[..g.n-1].iter().any(|&v|v!=0){return Err("metric wedge-star invariant".into())}
 Ok(MetricPairing{metric_inner:metric,wedge_top:top,expected_top:expected,wedge_product:wedge,star_right,certificate_valid:true})
}
pub fn hodge_four_decompose(orientation:i64,a:&[i64])->Res<FourDecompose>{
 let g=setup(&[1;4],orientation,2)?;coeff(a,&g)?;let star=apply(a,&g);let p=a.iter().zip(&star).map(|(&x,&y)|x+y).collect::<Vec<_>>();let m=a.iter().zip(&star).map(|(&x,&y)|x-y).collect::<Vec<_>>();
 let ps=apply(&p,&g);let ms=apply(&m,&g);let dot=inner(&p,&m,&g);let norm=inner(a,a,&g);let pn=inner(&p,&p,&g);let mn=inner(&m,&m,&g);
 if ps!=p||ms!=m.iter().map(|x|-x).collect::<Vec<_>>()||p.iter().zip(&m).zip(a).any(|((&x,&y),&z)|x+y!=2*z)||dot!=0||pn+mn!=4*norm{return Err("duality invariant".into())}
 Ok(FourDecompose{star,self_dual_numerator:p,anti_self_dual_numerator:m,denominator:2,self_star:ps,anti_star:ms,dot_numerators:dot,norm_squared:norm,self_norm_numerator:pn,anti_norm_numerator:mn,norm_denominator:4,certificate_valid:true})
}
#[cfg(test)]mod tests{
 use super::*;
 fn vals(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 #[test]fn exact_fixtures(){for l in include_str!("../tests/fixtures/exact-hodge-star.tsv").lines(){let f:Vec<_>=l.split('|').collect();
 if f[0]=="s"{let sig=vals(f[1]);let o=f[2].parse().unwrap();let k=f[3].parse().unwrap();let a=vals(f[4]);let b=vals(f[5]);let v=hodge_star(&sig,o,k,&a).unwrap();let p=hodge_metric_pairing(&sig,o,k,&a,&b).unwrap();
 assert_eq!(v.star,vals(f[6]),"{}",l);assert_eq!(v.star_squared,vals(f[7]));assert_eq!(v.star_squared_sign,f[8].parse::<i64>().unwrap());assert_eq!(p.metric_inner,f[9].parse::<i64>().unwrap());assert_eq!(p.wedge_top,f[10].parse::<i64>().unwrap());assert_eq!(p.expected_top,p.wedge_top);assert_eq!(v.basis.iter().map(|z|vec![z.mask as i64,z.complement as i64,z.sign,z.metric_sign]).collect::<Vec<_>>(),f[11].split(';').map(vals).collect::<Vec<_>>());assert!(p.wedge_product[..p.wedge_product.len()-1].iter().all(|&x|x==0));
 }else{let v=hodge_four_decompose(f[1].parse().unwrap(),&vals(f[2])).unwrap();assert_eq!(v.star,vals(f[3]));assert_eq!(v.self_dual_numerator,vals(f[4]));assert_eq!(v.anti_self_dual_numerator,vals(f[5]));assert_eq!(v.norm_squared,f[6].parse::<i64>().unwrap());assert_eq!(v.self_norm_numerator,f[7].parse::<i64>().unwrap());assert_eq!(v.anti_norm_numerator,f[8].parse::<i64>().unwrap());assert_eq!(v.denominator,2);assert_eq!(v.norm_denominator,4);assert_eq!(v.dot_numerators,0);}
 }}
 #[test]fn guards(){let mut a=vec![0;16];a[3]=1;assert_eq!(hodge_star(&[-1,1,1,1],1,2,&a).unwrap().star_squared_sign,-1);assert_eq!(hodge_star(&[-1,1,1,1],1,2,&a).unwrap().star[12],-1);assert_eq!(hodge_metric_pairing(&[-1,1,1,1],-1,2,&a,&a).unwrap().wedge_top,1);
 let b=[0,1,0,0];assert!(hodge_star(&[],1,0,&[1]).is_err());assert!(hodge_star(&[0,1],1,1,&b).is_err());assert!(hodge_star(&[1,1],0,1,&b).is_err());assert!(hodge_star(&[1,1],1,usize::MAX,&b).is_err());assert!(hodge_star(&[1,1],1,0,&b).is_err());assert!(hodge_star(&[1,1],1,1,&[0,i64::MIN,0,0]).is_err());assert!(hodge_four_decompose(1,&b).is_err());}
}
