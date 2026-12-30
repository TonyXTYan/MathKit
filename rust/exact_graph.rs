// Bounded exact polynomial DAG. i128 intermediates guard the common safe-integer domain.
const LIMIT:i128=9007199254740991;
type R<T>=Result<T,&'static str>;
pub type Node=[i64;3];
pub type Interval=[i64;2];
fn narrow(x:i128)->R<i64>{if x.abs()>LIMIT{Err("safe integer exceeded")}else{Ok(x as i64)}}
fn valid(x:i64)->R<i64>{narrow(x as i128)}
fn add(a:i64,b:i64)->R<i64>{narrow(a as i128+b as i128)}
fn sub(a:i64,b:i64)->R<i64>{narrow(a as i128-b as i128)}
fn mul(a:i64,b:i64)->R<i64>{narrow(a as i128*b as i128)}
fn neg(a:i64)->R<i64>{narrow(-(a as i128))}
fn validate(g:&[Node],n:usize)->R<()>{
    if n==0||n>16||g.is_empty()||g.len()>128{return Err("invalid graph or variable size")}
    for(i,&[op,a,b])in g.iter().enumerate(){
        valid(op)?;valid(a)?;valid(b)?;
        if !(0..=5).contains(&op)||(op==0&&b!=0)||(op==1&&(a<0||a>=n as i64||b!=0))||
            (op>=2&&(a<0||a>=i as i64||(if op==5{b!=0}else{b<0||b>=i as i64}))){
            return Err("invalid opcode or forward reference")
        }
    }
    Ok(())
}
fn primal(op:i64,a:i64,b:i64)->R<i64>{match op{2=>add(a,b),3=>sub(a,b),4=>mul(a,b),_=>neg(a)}}
fn values(g:&[Node],x:&[i64])->R<Vec<i64>>{
    validate(g,x.len())?;for &a in x{valid(a)?;}
    let mut v=Vec::with_capacity(g.len());
    for &[op,a,b]in g{v.push(match op{0=>a,1=>x[a as usize],_=>primal(op,v[a as usize],v[b as usize])?});}
    Ok(v)
}
#[derive(Debug,PartialEq)]pub struct Forward{pub values:Vec<i64>,pub gradients:Vec<Vec<i64>>,pub value:i64,pub gradient:Vec<i64>}
pub fn exact_graph_forward(g:&[Node],x:&[i64])->R<Forward>{
    let v=values(g,x)?;let mut d:Vec<Vec<i64>>=Vec::with_capacity(g.len());
    for &[op,a,b]in g{
        let mut row=Vec::with_capacity(x.len());
        for j in 0..x.len(){
            row.push(match op{0=>0,1=>i64::from(a as usize==j),2=>add(d[a as usize][j],d[b as usize][j])?,3=>sub(d[a as usize][j],d[b as usize][j])?,
            4=>add(mul(d[a as usize][j],v[b as usize])?,mul(v[a as usize],d[b as usize][j])?)?,_=>neg(d[a as usize][j])?});
        }
        d.push(row)
    }
    Ok(Forward{value:*v.last().unwrap(),gradient:d.last().unwrap().clone(),values:v,gradients:d})
}
#[derive(Debug,PartialEq)]pub struct Reverse{pub values:Vec<i64>,pub adjoints:Vec<i64>,pub value:i64,pub gradient:Vec<i64>}
pub fn exact_graph_reverse(g:&[Node],x:&[i64])->R<Reverse>{
    let v=values(g,x)?;let mut d=vec![0;g.len()];d[g.len()-1]=1;let mut grad=vec![0;x.len()];
    for(i,&[op,a,b])in g.iter().enumerate().rev(){
        let z=d[i];if z==0||op==0{continue}let (a,b)=(a as usize,b as usize);
        match op{
            1=>grad[a]=add(grad[a],z)?,
            2=>{d[a]=add(d[a],z)?;d[b]=add(d[b],z)?;},
            3=>{d[a]=add(d[a],z)?;d[b]=sub(d[b],z)?;},
            4=>{d[a]=add(d[a],mul(z,v[b])?)?;d[b]=add(d[b],mul(z,v[a])?)?;},
            _=>d[a]=sub(d[a],z)?,
        }
    }
    Ok(Reverse{value:*v.last().unwrap(),values:v,adjoints:d,gradient:grad})
}
fn interval(op:i64,[l,u]:Interval,[v,w]:Interval)->R<Interval>{
    Ok(match op{2=>[add(l,v)?,add(u,w)?],3=>[sub(l,w)?,sub(u,v)?],4=>{
        let p=[mul(l,v)?,mul(l,w)?,mul(u,v)?,mul(u,w)?];[*p.iter().min().unwrap(),*p.iter().max().unwrap()]},_=>[neg(u)?,neg(l)?]})
}
pub fn exact_graph_intervals(g:&[Node],x:&[Interval])->R<Vec<Interval>>{
    validate(g,x.len())?;for &[l,u]in x{valid(l)?;valid(u)?;if l>u{return Err("reversed interval")}}
    let mut out=Vec::with_capacity(g.len());
    for &[op,a,b]in g{out.push(match op{0=>[a,a],1=>x[a as usize],_=>interval(op,out[a as usize],out[b as usize])?})}
    Ok(out)
}
#[derive(Debug,PartialEq)]pub struct RootBracket{pub endpoint_values:Interval,pub bracket:bool,pub excluded:bool,pub interval:Interval}
pub fn exact_graph_root_bracket(g:&[Node],l:i64,u:i64)->R<RootBracket>{
    let range=*exact_graph_intervals(g,&[[l,u]])?.last().unwrap();
    let a=exact_graph_intervals(g,&[[l,l]])?.last().unwrap()[0];let b=exact_graph_intervals(g,&[[u,u]])?.last().unwrap()[0];
    Ok(RootBracket{endpoint_values:[a,b],bracket:a==0||b==0||(a<0&&b>0)||(a>0&&b<0),excluded:range[0]>0||range[1]<0,interval:range})
}
pub fn exact_graph_integral_bounds(g:&[Node],p:&[i64])->R<Interval>{
    if p.len()<2||p.len()>129{return Err("invalid partition")}for &x in p{valid(x)?;}
    let(mut lo,mut hi)=(0,0);
    for w in p.windows(2){if w[0]>=w[1]{return Err("partition must strictly increase")}
        let width=sub(w[1],w[0])?;let [l,u]=*exact_graph_intervals(g,&[[w[0],w[1]]])?.last().unwrap();
        lo=add(lo,mul(width,l)?)?;hi=add(hi,mul(width,u)?)?;
    }Ok([lo,hi])
}
#[cfg(test)]
mod tests{
    use super::*;
    use std::convert::TryInto;
    fn seq(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    #[test]fn symbolic_fixtures(){
        let data=include_str!("../tests/fixtures/exact-graph.tsv");assert_eq!(data.lines().count(),100);
        for line in data.lines(){let s:Vec<_>=line.split('\t').collect();
            let g:Vec<Node>=s[0].split(';').map(|r|seq(r).try_into().unwrap()).collect();
            let x=seq(s[1]);let b:Vec<Interval>=seq(s[2]).chunks(2).map(|p|p.try_into().unwrap()).collect();
            let v=seq(s[3]);let d:Vec<Vec<i64>>=seq(s[4]).chunks(x.len()).map(|p|p.to_vec()).collect();
            let a=seq(s[5]);let r:Vec<Interval>=seq(s[6]).chunks(2).map(|p|p.try_into().unwrap()).collect();
            assert_eq!(exact_graph_forward(&g,&x).unwrap(),Forward{values:v.clone(),gradients:d.clone(),value:*v.last().unwrap(),gradient:d.last().unwrap().clone()});
            assert_eq!(exact_graph_reverse(&g,&x).unwrap(),Reverse{values:v.clone(),adjoints:a,value:*v.last().unwrap(),gradient:d.last().unwrap().clone()});
            assert_eq!(exact_graph_intervals(&g,&b).unwrap(),r);
        }
    }
    #[test]fn brackets_and_integrals(){
        let g=[[1,0,0],[4,0,0],[0,2,0],[3,1,2]];
        assert_eq!(exact_graph_root_bracket(&g,1,2).unwrap(),RootBracket{endpoint_values:[-1,2],bracket:true,excluded:false,interval:[-1,2]});
        assert_eq!(exact_graph_root_bracket(&g,2,3).unwrap(),RootBracket{endpoint_values:[2,7],bracket:false,excluded:true,interval:[2,7]});
        assert_eq!(exact_graph_root_bracket(&g,-2,2).unwrap(),RootBracket{endpoint_values:[2,2],bracket:false,excluded:false,interval:[-6,2]});
        assert_eq!(exact_graph_integral_bounds(&g,&[0,1,2]).unwrap(),[-3,1]);
        assert!(exact_graph_root_bracket(&[[1,0,0],[3,0,0]],0,0).unwrap().bracket);
    }
    #[test]fn invalid(){
        let m=LIMIT as i64;
        for g in [vec![],vec![[2,0,0]],vec![[1,1,0]],vec![[0,1,1]],vec![[5,0,0]],vec![[0,0,0],[5,0,1]],vec![[6,0,0]],vec![[0,m+1,0]],vec![[0,0,0],[2,-1,0]],vec![[0,0,0];129]]{
            assert!(exact_graph_forward(&g,&[1]).is_err());assert!(exact_graph_reverse(&g,&[1]).is_err());assert!(exact_graph_intervals(&g,&[[0,1]]).is_err());
        }
        assert!(exact_graph_forward(&[[0,1,0]],&[]).is_err());assert!(exact_graph_forward(&[[0,1,0]],&[m+1]).is_err());
        assert!(exact_graph_intervals(&[[1,0,0]],&[[2,1]]).is_err());assert!(exact_graph_intervals(&[[1,0,0]],&[[0,m+1]]).is_err());
        let g=[[0,m,0],[0,1,0],[2,0,1]];
        assert!(exact_graph_forward(&g,&[0]).is_err());assert!(exact_graph_reverse(&g,&[0]).is_err());assert!(exact_graph_intervals(&g,&[[0,1]]).is_err());
        let g=[[1,0,0],[0,m,0],[4,0,1],[2,2,2]];
        assert!(exact_graph_forward(&g,&[0]).is_err());assert!(exact_graph_reverse(&g,&[0]).is_err());
        assert!(exact_graph_intervals(&[[1,0,0],[4,0,0]],&[[-m,m]]).is_err());
        assert!(exact_graph_integral_bounds(&[[0,1,0]],&[0,0]).is_err());assert!(exact_graph_integral_bounds(&[[0,1,0]],&[-m,m]).is_err());
    }
}
