//! Exact bounded finite metric and atomic measure reference.
use std::collections::{BTreeMap,BTreeSet};
type Res<T> = Result<T,&'static str>;
const CAP:i64=1_000_000;
fn int(x:i64,lo:i64,hi:i64)->Res<i64>{if (lo..=hi).contains(&x){Ok(x)}else{Err("Integer outside finite reference domain")}}
fn vec(x:&[i64],n:usize,lo:i64,hi:i64)->Res<()>{
    if x.len()!=n{return Err("Invalid finite array shape");}
    for &a in x{int(a,lo,hi)?;}Ok(())
}
fn metric(n:usize,d:&[i64])->Res<()>{if !(1..=64).contains(&n){return Err("Invalid dimension");}vec(d,n*n,0,CAP)}
fn failure(n:usize,d:&[i64])->[i64;4]{
    for i in 0..n{if d[i*n+i]!=0{return [1,i as i64,i as i64,-1];}}
    for i in 0..n{for j in i+1..n{
        if d[i*n+j]==0||d[j*n+i]==0{return [2,i as i64,j as i64,-1];}
        if d[i*n+j]!=d[j*n+i]{return [3,i as i64,j as i64,-1];}
    }}
    for i in 0..n{for j in 0..n{for k in 0..n{
        if d[i*n+k]>d[i*n+j]+d[j*n+k]{return [4,i as i64,j as i64,k as i64];}
    }}}
    [0,-1,-1,-1]
}
pub fn finite_metric_check(n:usize,d:&[i64])->Res<[i64;4]>{metric(n,d)?;Ok(failure(n,d))}
fn checked_metric(n:usize,d:&[i64])->Res<()>{metric(n,d)?;if failure(n,d)[0]!=0{Err("Distance matrix violates metric axioms")}else{Ok(())}}
fn ratio(num:i64,den:i64,positive:bool)->Res<()>{int(num,if positive{1}else{0},CAP)?;int(den,1,CAP)?;Ok(())}
pub fn finite_metric_ball(n:usize,d:&[i64],center:usize,num:i64,den:i64,closed:bool)->Res<Vec<i64>>{
    checked_metric(n,d)?;if center>=n{return Err("Invalid center");}ratio(num,den,false)?;
    Ok((0..n).filter(|&j|if closed{den*d[center*n+j]<=num}else{den*d[center*n+j]<num}).map(|j|j as i64).collect())
}
#[derive(Debug,PartialEq,Eq)]
pub struct Contraction{pub valid:bool,pub witness:Vec<i64>,pub fixed:Option<i64>,pub orbit:Vec<i64>,pub distances:Vec<i64>}
pub fn finite_metric_contraction(n:usize,d:&[i64],f:&[i64],start:usize,num:i64,den:i64)->Res<Contraction>{
    checked_metric(n,d)?;vec(f,n,0,n as i64-1)?;if start>=n{return Err("Invalid start");}ratio(num,den,false)?;
    if num>=den{return Err("Expected strict contraction");}
    for i in 0..n{for j in 0..n{
        if den*d[f[i] as usize*n+f[j] as usize]>num*d[i*n+j]{
            return Ok(Contraction{valid:false,witness:vec![i as i64,j as i64],fixed:None,orbit:vec![],distances:vec![]});
        }
    }}
    let mut orbit=vec![start as i64];let mut x=start;
    for _ in 0..d[start*n+f[start] as usize]+1{
        let next=f[x] as usize;
        if next==x{
            let distances=orbit.iter().map(|&j|d[j as usize*n+x]).collect();
            return Ok(Contraction{valid:true,witness:vec![],fixed:Some(x as i64),orbit,distances});
        }
        orbit.push(next as i64);x=next;
    }
    Err("Internal contraction certificate failure")
}
pub fn finite_metric_cauchy_tail(n:usize,d:&[i64],s:&[i64],num:i64,den:i64)->Res<(i64,Vec<i64>)>{
    checked_metric(n,d)?;ratio(num,den,true)?;let m=s.len();if !(1..=128).contains(&m){return Err("Invalid sequence length");}
    vec(s,m,0,n as i64-1)?;let mut diameters=vec![0;m];let mut first=m as i64;
    for i in (0..m).rev(){let mut v=if i+1<m{diameters[i+1]}else{0};
        for j in i+1..m{v=v.max(d[s[i] as usize*n+s[j] as usize]);}
        diameters[i]=v;if den*v<num{first=i as i64;}
    }
    Ok((first,diameters))
}
fn weights(a:&[i64],cap:i64,max:usize)->Res<()>{if !(1..=max).contains(&a.len()){return Err("Invalid weights length");}vec(a,a.len(),0,cap)}
fn indices(s:&[i64],n:usize)->Res<()>{
    if s.len()>n{return Err("Invalid subset");}
    vec(s,s.len(),0,n as i64-1)?;
    if s.iter().collect::<BTreeSet<_>>().len()!=s.len(){return Err("Repeated atom in subset");}Ok(())
}
pub fn finite_atomic_measure(w:&[i64],subset:&[i64])->Res<i64>{weights(w,CAP,64)?;indices(subset,w.len())?;Ok(subset.iter().map(|&j|w[j as usize]).sum())}
#[derive(Debug,PartialEq,Eq)]
pub struct Level{pub value:i64,pub mass:i64,pub indices:Vec<i64>}
#[derive(Debug,PartialEq,Eq)]
pub struct Integral{pub mass:i64,pub integral:i64,pub l1:i64,pub levels:Vec<Level>}
pub fn finite_atomic_integral(w:&[i64],v:&[i64],subset:&[i64])->Res<Integral>{
    weights(w,CAP,64)?;vec(v,w.len(),-CAP,CAP)?;indices(subset,w.len())?;
    let(mut mass,mut integral,mut l1)=(0,0,0);let mut levels=BTreeMap::<i64,Level>::new();
    for &index in subset{let j=index as usize;
        mass+=w[j];integral+=w[j]*v[j];l1+=w[j]*v[j].abs();
        let level=levels.entry(v[j]).or_insert(Level{value:v[j],mass:0,indices:vec![]});level.mass+=w[j];level.indices.push(index);
    }
    let levels=levels.into_values().map(|mut level|{level.indices.sort_unstable();level}).collect();
    Ok(Integral{mass,integral,l1,levels})
}
#[derive(Debug,PartialEq,Eq)]
pub struct Deviation{pub bad_mass:i64,pub l1:i64,pub essential_max:i64,pub pointwise_max:i64,pub bad:Vec<i64>}
pub fn finite_atomic_deviation(w:&[i64],r:&[i64],v:&[i64],num:i64,den:i64)->Res<Deviation>{
    weights(w,CAP,64)?;vec(r,w.len(),-CAP,CAP)?;vec(v,w.len(),-CAP,CAP)?;ratio(num,den,true)?;
    let(mut bad_mass,mut l1,mut essential_max,mut pointwise_max)=(0,0,0,0);let mut bad=vec![];
    for j in 0..w.len(){let diff=(v[j]-r[j]).abs();if den*diff>=num{bad_mass+=w[j];bad.push(j as i64);}
        l1+=w[j]*diff;pointwise_max=pointwise_max.max(diff);if w[j]>0{essential_max=essential_max.max(diff);}
    }
    Ok(Deviation{bad_mass,l1,essential_max,pointwise_max,bad})
}
pub fn finite_observed_tail_below(v:&[i64],threshold:i64)->Res<i64>{
    let m=v.len();if !(1..=128).contains(&m){return Err("Invalid sequence length");}
    vec(v,m,0,1_000_000_000_000_000)?;int(threshold,1,1_000_000_000_000_001)?;
    let mut first=m as i64;for i in (0..m).rev(){if v[i]>=threshold{break;}first=i as i64;}Ok(first)
}
#[derive(Debug,PartialEq,Eq)]
pub struct ProductIntegral{pub direct:i64,pub row_total:i64,pub col_total:i64,pub rows:Vec<i64>,pub columns:Vec<i64>}
pub fn finite_atomic_product_integral(a:&[i64],b:&[i64],v:&[i64])->Res<ProductIntegral>{
    weights(a,1000,32)?;weights(b,1000,32)?;let(n,m)=(a.len(),b.len());vec(v,n*m,-CAP,CAP)?;
    let(mut rows,mut columns)=(vec![0;n],vec![0;m]);let mut direct=0;
    for i in 0..n{for j in 0..m{let x=v[i*m+j];direct+=a[i]*b[j]*x;rows[i]+=b[j]*x;columns[j]+=a[i]*x;}}
    let row_total=rows.iter().zip(a).map(|(x,w)|x*w).sum();
    let col_total=columns.iter().zip(b).map(|(x,w)|x*w).sum();
    Ok(ProductIntegral{direct,row_total,col_total,rows,columns})
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn exact_fixtures(){
        for line in include_str!("../tests/analysis/finite-metric-measure-fixtures.tsv").lines(){
            let f:Vec<_>=line.split('\t').collect();let parse=|s:&str|if s.is_empty(){vec![]}else{s.split(',').map(|v|v.parse::<i64>().unwrap()).collect::<Vec<_>>()};
            let(a,want)=(parse(f[1]),parse(f[2]));let n=a[0] as usize;let n2=if f[0]=="contract"||f[0]=="cauchy"{n*n}else{0};
            let got=match f[0]{
                "metric"=>finite_metric_check(n,&a[1..]).unwrap().to_vec(),
                "ball"=>finite_metric_ball(n,&a[5..],a[1] as usize,a[2],a[3],a[4]!=0).unwrap(),
                "contract"=>{let r=finite_metric_contraction(n,&a[4..4+n2],&a[4+n2..],a[1] as usize,a[2],a[3]).unwrap();let mut b=vec![r.valid as i64,r.fixed.unwrap_or(-1),r.witness.len() as i64];b.extend(r.witness);b.push(r.orbit.len() as i64);b.extend(r.orbit);b.extend(r.distances);b},
                "cauchy"=>{let(first,ds)=finite_metric_cauchy_tail(n,&a[4..4+n2],&a[4+n2..],a[1],a[2]).unwrap();let mut b=vec![first];b.extend(ds);b},
                "measure"=>vec![finite_atomic_measure(&a[1..1+n],&a[1+n..]).unwrap()],
                "integral"=>{let r=finite_atomic_integral(&a[2..2+n],&a[2+n..2+2*n],&a[2+2*n..]).unwrap();let mut b=vec![r.mass,r.integral,r.l1,r.levels.len() as i64];for l in r.levels{b.extend([l.value,l.mass,l.indices.len() as i64]);b.extend(l.indices);}b},
                "deviation"=>{let r=finite_atomic_deviation(&a[3..3+n],&a[3+n..3+2*n],&a[3+2*n..],a[1],a[2]).unwrap();let mut b=vec![r.bad_mass,r.l1,r.essential_max,r.pointwise_max];b.extend(r.bad);b},
                "product"=>{let m=a[1] as usize;let r=finite_atomic_product_integral(&a[2..2+n],&a[2+n..2+n+m],&a[2+n+m..]).unwrap();let mut b=vec![r.direct,r.row_total,r.col_total];b.extend(r.rows);b.extend(r.columns);b},
                _=>vec![finite_observed_tail_below(&a[1..],a[0]).unwrap()]
            };
            assert_eq!(got,want,"{}",line);
        }
    }
    #[test]fn invalid(){
        let d=[0,1,1,0];
        assert!(finite_metric_check(0,&[]).is_err());
        assert!(finite_metric_check(2,&[0,-1,1,0]).is_err());
        assert!(finite_metric_ball(2,&[0;4],0,1,1,false).is_err());
        assert!(finite_metric_ball(2,&d,0,1,0,false).is_err());
        assert!(finite_metric_contraction(2,&d,&[0,1],0,1,1).is_err());
        assert!(finite_metric_contraction(2,&d,&[0,2],0,0,1).is_err());
        assert!(finite_metric_cauchy_tail(2,&d,&[],1,1).is_err());
        assert!(finite_atomic_measure(&[1,1],&[0,0]).is_err());
        assert!(finite_atomic_integral(&[1],&[1000001],&[0]).is_err());
        assert!(finite_atomic_deviation(&[1],&[0],&[1],0,1).is_err());
        assert!(finite_atomic_product_integral(&[1001],&[1],&[1]).is_err());
        assert!(finite_observed_tail_below(&[1],0).is_err());
        assert_eq!(finite_metric_ball(2,&d,0,1,1,false).unwrap(),vec![0]);
        assert_eq!(finite_metric_ball(2,&d,0,1,1,true).unwrap(),vec![0,1]);
        assert_eq!(finite_atomic_deviation(&[0],&[0],&[1],1,1).unwrap(),Deviation{bad_mass:0,l1:0,essential_max:0,pointwise_max:1,bad:vec![0]});
        assert_eq!(finite_observed_tail_below(&[2,1,2],2).unwrap(),3);
    }
}
