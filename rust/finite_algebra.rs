//! Bounded exact finite permutation groups, zero-based array convention.
use std::collections::{HashMap,HashSet};
type Res<T>=Result<T,&'static str>;
fn degree(n:usize)->Res<usize>{if (1..=5).contains(&n){Ok(n)}else{Err("degree bound")}}
fn perm(p:&[usize],n:usize)->Res<Vec<usize>>{
    if p.len()!=n||p.iter().any(|i|*i>=n)||p.iter().collect::<HashSet<_>>().len()!=n{Err("invalid permutation")}else{Ok(p.to_vec())}
}
fn compose(p:&[usize],q:&[usize])->Vec<usize>{q.iter().map(|i|p[*i]).collect()}
fn inverse(p:&[usize])->Vec<usize>{let mut a=vec![0;p.len()];for(i,j)in p.iter().enumerate(){a[*j]=i}a}
pub fn permutation_compose(p:&[usize],q:&[usize])->Res<Vec<usize>>{let n=degree(p.len())?;Ok(compose(&perm(p,n)?,&perm(q,n)?))}
pub fn permutation_inverse(p:&[usize])->Res<Vec<usize>>{Ok(inverse(&perm(p,degree(p.len())?)?))}
fn partition(n:usize,cls:impl Fn(usize)->Vec<usize>)->Vec<Vec<usize>>{
    let mut seen=vec![false;n];let mut out=Vec::new();
    for i in 0..n{if !seen[i]{let mut c=cls(i);c.sort_unstable();c.dedup();for j in &c{seen[*j]=true}out.push(c)}}out
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Group{
    pub degree:usize,pub elements:Vec<Vec<usize>>,pub table:Vec<Vec<usize>>,pub identity:usize,
    pub inverses:Vec<usize>,pub orbits:Vec<Vec<usize>>,pub conjugacy_classes:Vec<Vec<usize>>,pub abelian:bool,
}
pub fn finite_permutation_group(n:usize,generators:&[Vec<usize>])->Res<Group>{
    let n=degree(n)?;if generators.len()>12{return Err("generator bound")}
    let gs:Vec<_>=generators.iter().map(|g|perm(g,n)).collect::<Res<_>>()?;
    let identity:Vec<_>=(0..n).collect();let mut elements=vec![identity.clone()];let mut lookup=HashMap::from([(identity,0)]);
    let mut i=0;while i<elements.len(){
        for g in &gs{let q=compose(&elements[i],g);if !lookup.contains_key(&q){
            if elements.len()>=120{return Err("closure bound")}
            lookup.insert(q.clone(),elements.len());elements.push(q);
        }}i+=1
    }
    let table:Vec<Vec<_>>=elements.iter().map(|p|elements.iter().map(|q|lookup[&compose(p,q)]).collect()).collect();
    let inverses:Vec<_>=elements.iter().map(|p|lookup[&inverse(p)]).collect();let size=elements.len();
    let orbits=partition(n,|i|elements.iter().map(|p|p[i]).collect());
    let conjugacy_classes=partition(size,|i|(0..size).map(|g|table[table[g][i]][inverses[g]]).collect());
    let abelian=(0..size).all(|i|(0..size).all(|j|table[i][j]==table[j][i]));
    Ok(Group{degree:n,elements,table,identity:0,inverses,orbits,conjugacy_classes,abelian})
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Subgroup{
    pub is_subgroup:bool,pub normal:bool,pub left_cosets:Vec<Vec<usize>>,pub right_cosets:Vec<Vec<usize>>,pub quotient_table:Option<Vec<Vec<usize>>>,
}
pub fn finite_permutation_subgroup(n:usize,generators:&[Vec<usize>],subset:&[usize])->Res<Subgroup>{
    let g=finite_permutation_group(n,generators)?;let t=&g.table;let inv=&g.inverses;let size=t.len();
    if subset.len()>size||subset.iter().any(|i|*i>=size){return Err("subgroup index")}
    let h:HashSet<_>=subset.iter().copied().collect();if h.len()!=subset.len(){return Err("duplicate subgroup index")}
    let is_subgroup=h.contains(&0)&&subset.iter().all(|i|h.contains(&inv[*i])&&subset.iter().all(|j|h.contains(&t[*i][*j])));
    if !is_subgroup{return Ok(Subgroup{is_subgroup:false,normal:false,left_cosets:vec![],right_cosets:vec![],quotient_table:None})}
    let left_cosets=partition(size,|g|subset.iter().map(|i|t[g][*i]).collect());
    let right_cosets=partition(size,|g|subset.iter().map(|i|t[*i][g]).collect());
    let normal=subset.iter().all(|i|(0..size).all(|g|h.contains(&t[t[g][*i]][inv[g]])));
    let quotient_table=if normal{
        let mut idx=vec![0;size];for(i,c)in left_cosets.iter().enumerate(){for j in c{idx[*j]=i}}
        Some(left_cosets.iter().map(|c|left_cosets.iter().map(|d|idx[t[c[0]][d[0]]]).collect()).collect())
    }else{None};
    Ok(Subgroup{is_subgroup,normal,left_cosets,right_cosets,quotient_table})
}
fn bounded_input(x:i64)->Res<i64>{if (-1_000_000..=1_000_000).contains(&x){Ok(x)}else{Err("input bound")}}
pub fn exact_gcd(a:i64,b:i64)->Res<i64>{let(mut a,mut b)=(bounded_input(a)?.abs(),bounded_input(b)?.abs());while b!=0{(a,b)=(b,a%b)}Ok(a)}
fn modulus(m:i64)->Res<i64>{if (2..=64).contains(&m){Ok(m)}else{Err("modulus bound")}}
fn inverse_mod(a:i64,m:i64)->Option<i64>{(0..m).find(|b|a*b%m==1)}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct ModularArithmetic{pub a:i64,pub b:i64,pub sum:i64,pub product:i64,pub negative:i64,pub gcd:i64,pub inverse:Option<i64>}
pub fn modular_arithmetic(m:i64,a:i64,b:i64)->Res<ModularArithmetic>{
    let m=modulus(m)?;let(a,b)=(bounded_input(a)?.rem_euclid(m),bounded_input(b)?.rem_euclid(m));
    Ok(ModularArithmetic{a,b,sum:(a+b)%m,product:a*b%m,negative:(-a).rem_euclid(m),gcd:exact_gcd(a,m)?,inverse:inverse_mod(a,m)})
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct ModularRing{pub modulus:i64,pub add:Vec<Vec<i64>>,pub multiply:Vec<Vec<i64>>,pub inverses:Vec<Option<i64>>,pub units:Vec<i64>,pub field:bool}
pub fn finite_modular_ring(m:i64)->Res<ModularRing>{
    let m=modulus(m)?;let inv:Vec<_>=(0..m).map(|a|inverse_mod(a,m)).collect();
    let units=(0..m).filter(|a|inv[*a as usize].is_some()).collect();let field=inv[1..].iter().all(|v|v.is_some());
    Ok(ModularRing{modulus:m,add:(0..m).map(|a|(0..m).map(|b|(a+b)%m).collect()).collect(),
        multiply:(0..m).map(|a|(0..m).map(|b|a*b%m).collect()).collect(),inverses:inv,units,field})
}

pub fn check_finite_group_table(t:&[Vec<usize>],e:usize,inv:&[usize])->Res<bool>{
    let n=t.len();
    if !(1..=120).contains(&n)||e>=n||inv.len()!=n||inv.iter().any(|x|*x>=n)||
       t.iter().any(|r|r.len()!=n||r.iter().any(|x|*x>=n)){return Err("malformed finite table")}
    for a in 0..n{
        if t[e][a]!=a||t[a][e]!=a||t[inv[a]][a]!=e||t[a][inv[a]]!=e{return Ok(false)}
        for b in 0..n{for c in 0..n{
            if t[t[a][b]][c]!=t[a][t[b][c]]{return Ok(false)}
        }}
    }
    Ok(true)
}
#[cfg(test)]
mod tests{
    use super::*;
    fn vals(s:&str)->Vec<usize>{if s.is_empty(){vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
    fn csv<T:ToString>(v:&[T])->String{v.iter().map(ToString::to_string).collect::<Vec<_>>().join(",")}
    fn mat<T:ToString>(v:&[Vec<T>])->String{v.iter().map(|r|csv(r)).collect::<Vec<_>>().join(":")}
    fn opt(x:Option<i64>)->String{x.map(|n|n.to_string()).unwrap_or("-".to_owned())}
    fn truth(x:bool)->String{if x{"1"}else{"0"}.to_owned()}
    fn group_args(s:&str)->(usize,Vec<Vec<usize>>){
        let(n,g)=s.split_once(';').unwrap();(n.parse().unwrap(),if g.is_empty(){vec![]}else{g.split(':').map(vals).collect()})
    }
    #[test]fn oracle(){
        for l in include_str!("../tests/finite-algebra.tsv").lines(){
            let s:Vec<_>=l.split('\t').collect();let(k,a,b,want)=(s[0],s[1],s[2],s[3]);
            let got=match k{
                "group"=>{let(n,gs)=group_args(a);let g=finite_permutation_group(n,&gs).unwrap();assert!(check_finite_group_table(&g.table,g.identity,&g.inverses).unwrap());
                    [mat(&g.elements),mat(&g.table),csv(&g.inverses),mat(&g.orbits),mat(&g.conjugacy_classes),truth(g.abelian)].join("~")},
                "subgroup"=>{let(n,gs)=group_args(a);let h=finite_permutation_subgroup(n,&gs,&vals(b)).unwrap();
                    [truth(h.is_subgroup),truth(h.normal),mat(&h.left_cosets),mat(&h.right_cosets),h.quotient_table.map(|q|mat(&q)).unwrap_or("-".to_owned())].join("~")},
                "compose"=>csv(&permutation_compose(&vals(a),&vals(b)).unwrap()),
                "inverse"=>csv(&permutation_inverse(&vals(a)).unwrap()),
                "ring"=>{let r=finite_modular_ring(a.parse().unwrap()).unwrap();
                    [mat(&r.add),mat(&r.multiply),csv(&r.inverses.iter().map(|x|opt(*x)).collect::<Vec<_>>()),csv(&r.units),truth(r.field)].join("~")},
                "ring-summary"=>{let r=finite_modular_ring(a.parse().unwrap()).unwrap();
                    assert!(r.inverses.iter().enumerate().all(|(i,x)|x.is_some()==(exact_gcd(i as i64,r.modulus).unwrap()==1)));
                    [csv(&r.inverses.iter().map(|x|opt(*x)).collect::<Vec<_>>()),csv(&r.units),truth(r.field)].join("~")},
                "mod"=>{let v:Vec<i64>=a.split(',').map(|x|x.parse().unwrap()).collect();let r=modular_arithmetic(v[0],v[1],v[2]).unwrap();
                    format!("{},{},{},{},{},{},{}",r.a,r.b,r.sum,r.product,r.negative,r.gcd,opt(r.inverse))},
                "gcd"=>{let v:Vec<i64>=a.split(',').map(|x|x.parse().unwrap()).collect();exact_gcd(v[0],v[1]).unwrap().to_string()},
                _=>panic!("unknown fixture")
            };
            assert_eq!(got,want,"{k} {a} {b}");
        }
    }
    #[test]fn malformed(){
        assert!(permutation_inverse(&[0,0]).is_err());
        assert!(finite_permutation_group(2,&vec![vec![0,1];13]).is_err());
        assert!(finite_permutation_subgroup(2,&[vec![1,0]],&[0,0]).is_err());
        assert!(finite_permutation_subgroup(2,&[vec![1,0]],&[2]).is_err());
        assert!(modular_arithmetic(1,0,0).is_err());
        assert!(finite_modular_ring(65).is_err());
        assert!(exact_gcd(1_000_001,0).is_err());
        assert!(check_finite_group_table(&[vec![0,1],vec![1,2]],0,&[0,1]).is_err());
        assert!(!check_finite_group_table(&[vec![0,1,2],vec![1,0,1],vec![2,2,0]],0,&[0,1,2]).unwrap());
        assert!(!check_finite_group_table(&[vec![0,1],vec![1,0]],1,&[0,1]).unwrap());
    }
}
