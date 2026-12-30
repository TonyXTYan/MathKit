//! Finite probability, deterministic reference sampling and row-stochastic chains.
#[allow(dead_code)]
#[path="implicit.rs"]
mod implicit;
type Checked<T>=Result<T,&'static str>;
const MAX_SUPPORT:usize=4096;
const MAX_STATES:usize=128;
const MAX_DRAWS:usize=1_000_000;
const TOL:f64=1e-12;
const RNG_MOD:f64=4294967296.0;

fn finite(x:f64)->Checked<f64>{x.is_finite().then_some(x).ok_or("Expected finite real numbers")}
fn vector(a:&[f64],limit:usize)->Checked<()>{
    if a.is_empty()||a.len()>limit||a.iter().any(|x|!x.is_finite()){Err("Invalid finite vector")}else{Ok(())}
}
fn count(n:usize,max:usize)->Checked<usize>{(n<=max).then_some(n).ok_or("Invalid count")}
fn sum(a:impl IntoIterator<Item=f64>)->Checked<f64>{
    let(mut s,mut c)=(0.,0.);
    for x in a {let y=finite(x-c)?;let t=finite(s+y)?;c=finite((t-s)-y)?;s=t;}
    Ok(s)
}
fn normalize(w:&[f64])->Checked<Vec<f64>>{
    vector(w,MAX_SUPPORT)?;
    let scale=w.iter().copied().fold(0.,f64::max);
    if scale==0.||w.iter().any(|&x|x<0.) {return Err("Expected nonnegative weights with positive total");}
    let z:Vec<_>=w.iter().map(|x|x/scale).collect();
    let total=sum(z.iter().copied())?;
    let p:Vec<_>=z.iter().map(|x|x/total).collect();
    if p.iter().zip(w).any(|(&x,&v)|x<f64::MIN_POSITIVE&&v>0.){return Err("Positive weight is under-resolved");}
    Ok(p)
}
fn cdf(p:&[f64])->Vec<f64>{
    let(mut s,mut c,mut prev):(f64,f64,f64)=(0.,0.,0.);
    let last=p.iter().rposition(|&x|x>0.).unwrap();
    p.iter().enumerate().map(|(i,&x)|{
        if i>=last{prev=1.;}
        else if x!=0.{let y=x-c;let t=s+y;c=(t-s)-y;s=t;prev=prev.max(s.min(1.));}
        prev
    }).collect()
}
fn pmf(s:&[f64],w:&[f64])->Checked<Vec<f64>>{
    vector(s,MAX_SUPPORT)?;let p=normalize(w)?;
    if s.len()!=p.len()||s.windows(2).any(|x|x[0]>=x[1]){return Err("Support must be strictly increasing, one weight per point");}
    Ok(p)
}
pub fn finite_pmf(s:&[f64],w:&[f64])->Checked<Vec<f64>>{pmf(s,w)}
pub fn finite_cdf(s:&[f64],w:&[f64])->Checked<Vec<f64>>{Ok(cdf(&pmf(s,w)?))}
pub fn cdf_at(s:&[f64],w:&[f64],x:f64)->Checked<f64>{
    let p=pmf(s,w)?;finite(x)?;
    Ok(match s.iter().position(|&v|v>x){Some(0)=>0.,None=>1.,Some(i)=>cdf(&p)[i-1]})
}
pub fn quantile(s:&[f64],w:&[f64],u:f64)->Checked<f64>{
    let p=pmf(s,w)?;finite(u)?;
    if !(0.0..=1.0).contains(&u){return Err("Expected quantile in [0,1]");}
    Ok(if u==0.{s[p.iter().position(|&x|x>0.).unwrap()]}
       else if u==1.{s[p.iter().rposition(|&x|x>0.).unwrap()]}
       else{s[cdf(&p).iter().position(|&v|v>=u).unwrap()]})
}
fn midpoint(lo:f64,hi:f64)->f64{
    let span=hi-lo;
    if span.is_finite(){lo+span/2.}else{lo/2.+hi/2.}
}
fn checked_variance(v:f64,spread:bool)->Checked<f64>{
    if spread&&v<f64::MIN_POSITIVE{Err("Variance is under-resolved")}else{Ok(v)}
}
pub fn finite_moments(s:&[f64],w:&[f64])->Checked<(f64,f64)>{
    let p=pmf(s,w)?;
    let lo=s[p.iter().position(|&q|q>0.).unwrap()];
    let hi=s[p.iter().rposition(|&q|q>0.).unwrap()];
    let origin=midpoint(lo,hi);
    let d=s.iter().zip(&p).map(|(&x,&q)|if q==0.{Ok(0.)}else{finite(x-origin)})
        .collect::<Checked<Vec<_>>>()?;
    let shifted_mean=sum(d.iter().zip(&p).map(|(x,q)|x*q))?;
    let terms=d.iter().zip(&p).map(|(&x,&q)|{
        if q==0.{Ok(0.)}else{let a=q.sqrt()*finite(x-shifted_mean)?;finite(a*a)}
    }).collect::<Checked<Vec<_>>>()?;
    Ok((sum(s.iter().zip(&p).map(|(x,q)|x*q))?,checked_variance(sum(terms)?,lo!=hi)?))
}
pub fn sample_statistics(values:&[f64])->Checked<(usize,f64,Option<f64>,Option<f64>)>{
    vector(values,MAX_DRAWS)?;
    let n=values.len();
    let lo=values.iter().copied().fold(f64::INFINITY,f64::min);
    let hi=values.iter().copied().fold(f64::NEG_INFINITY,f64::max);
    let origin=midpoint(lo,hi);
    let d=values.iter().map(|&x|finite(x-origin)).collect::<Checked<Vec<_>>>()?;
    let shifted_mean=sum(d.iter().map(|x|x/n as f64))?;
    let mean=finite(origin+shifted_mean)?;
    if n==1{return Ok((n,mean,None,None));}
    let scale=1./((n-1) as f64).sqrt();
    let terms=d.iter().map(|&x|{let a=scale*finite(x-shifted_mean)?;finite(a*a)})
        .collect::<Checked<Vec<_>>>()?;
    let v=checked_variance(sum(terms)?,lo!=hi)?;
    Ok((n,mean,Some(v),Some(v.sqrt()/(n as f64).sqrt())))
}
pub fn next_seed(seed:u32)->u32{seed.wrapping_mul(1664525).wrapping_add(1013904223)}
fn sample_index(edges:&[f64],u:f64)->usize{
    let(mut lo,mut hi)=(0,edges.len());
    while lo<hi{let m=(lo+hi)/2;if edges[m]>u{hi=m;}else{lo=m+1;}}lo
}
pub fn seeded_samples(s:&[f64],w:&[f64],mut seed:u32,n:usize)->Checked<(Vec<f64>,u32)>{
    let edges=cdf(&pmf(s,w)?);count(n,MAX_DRAWS)?;
    let values=(0..n).map(|_|{seed=next_seed(seed);s[sample_index(&edges,seed as f64/RNG_MOD)]}).collect();
    Ok((values,seed))
}
pub fn binomial_pmf(n:usize,p:f64)->Checked<(Vec<usize>,Vec<f64>)>{
    count(n,512)?;finite(p)?;
    if !(0.0..=1.0).contains(&p){return Err("Expected probability in [0,1]");}
    let support=(0..=n).collect();let mut w=vec![0.;n+1];
    if p==0.||p==1.{w[if p==0.{0}else{n}]=1.;return Ok((support,w));}
    let mode=n.min(((n+1) as f64*p).floor() as usize);w[mode]=1.;
    for i in (1..=mode).rev(){w[i-1]=finite(w[i]*(i as f64/(n-i+1) as f64)*((1.-p)/p))?;}
    for i in mode..n{w[i+1]=finite(w[i]*((n-i) as f64/(i+1) as f64)*(p/(1.-p)))?;}
    if w.contains(&0.){return Err("Positive binomial probability underflows");}
    Ok((support,normalize(&w)?))
}
fn probability(a:&[f64],n:usize)->Checked<Vec<f64>>{
    vector(a,MAX_STATES)?;
    if a.len()!=n||a.iter().any(|&x|!(0.0..=1.0).contains(&x))||(sum(a.iter().copied())?-1.).abs()>TOL{
        return Err("Expected a normalized probability vector");
    }
    normalize(a)
}
fn matrix(p:&[Vec<f64>])->Checked<Vec<Vec<f64>>>{
    if p.is_empty()||p.len()>MAX_STATES{return Err("Invalid transition matrix size");}
    p.iter().map(|row|probability(row,p.len())).collect()
}
fn step(p:&[Vec<f64>],v:&[f64])->Checked<Vec<f64>>{
    let out=(0..v.len()).map(|j|sum(v.iter().enumerate().map(|(i,&x)|x*p[i][j]))).collect::<Checked<Vec<_>>>()?;
    normalize(&out)
}
pub fn markov_step(p:&[Vec<f64>],v:&[f64])->Checked<Vec<f64>>{
    let m=matrix(p)?;step(&m,&probability(v,m.len())?)
}
pub fn markov_propagate(p:&[Vec<f64>],v:&[f64],n:usize)->Checked<Vec<f64>>{
    let m=matrix(p)?;let mut v=probability(v,m.len())?;count(n,10000)?;
    if n*m.len()*m.len()>20_000_000{return Err("Propagation work limit exceeded");}
    for _ in 0..n{v=step(&m,&v)?;}Ok(v)
}
pub fn markov_path(p:&[Vec<f64>],mut start:usize,mut seed:u32,n:usize)->Checked<(Vec<usize>,u32)>{
    let m=matrix(p)?;count(start,m.len()-1)?;count(n,MAX_DRAWS)?;
    let edges:Vec<_>=m.iter().map(|row|cdf(row)).collect();
    let mut states=vec![start];
    for _ in 0..n{seed=next_seed(seed);start=sample_index(&edges[start],seed as f64/RNG_MOD);states.push(start);}
    Ok((states,seed))
}
fn distances(p:&[Vec<f64>],start:usize,reverse:bool)->Vec<isize>{
    let mut d=vec![-1;p.len()];d[start]=0;let mut queue=vec![start];let mut i=0;
    while i<queue.len(){let u=queue[i];i+=1;
        for v in 0..p.len(){if d[v]<0&&(if reverse{p[v][u]}else{p[u][v]})>0.{d[v]=d[u]+1;queue.push(v);}}}
    d
}
fn gcd(mut a:usize,mut b:usize)->usize{while b!=0{let r=a%b;a=b;b=r;}a}
fn classify(p:&[Vec<f64>])->(bool,Option<usize>,Option<bool>){
    let d=distances(p,0,false);
    if d.contains(&-1)||distances(p,0,true).contains(&-1){return (false,None,None);}
    let mut period=0;
    for (i,row) in p.iter().enumerate(){for(j,&x)in row.iter().enumerate(){if x>0.{period=gcd(period,(d[i]+1-d[j]).unsigned_abs());}}}
    (true,Some(period),Some(period==1))
}
pub fn classify_markov(p:&[Vec<f64>])->Checked<(bool,Option<usize>,Option<bool>)>{Ok(classify(&matrix(p)?))}
fn off_diagonal(p:&[Vec<f64>],i:usize)->Checked<f64>{sum(p[i].iter().enumerate().filter(|&(j,_)|j!=i).map(|(_,&x)|x))}
pub fn stationary_distribution(p:&[Vec<f64>])->Checked<Vec<f64>>{
    let m=matrix(p)?;let n=m.len();
    if !classify(&m).0{return Err("Stationary solver requires an irreducible chain");}
    let mut a=vec![vec![0.;n];n];let mut b=vec![0.;n];
    for i in 0..n{for j in 0..n{a[i][j]=if i==j{-off_diagonal(&m,i)?}else{m[j][i]};}}
    a[n-1]=vec![1.;n];b[n-1]=1.;
    let raw=implicit::solve_linear(&a,&b)?;
    if raw.iter().any(|&x|x<=0.||x>1.+TOL){return Err("Unresolved stationary solution");}
    let v=normalize(&raw)?;
    if step(&m,&v)?.iter().zip(&v).any(|(x,y)|(x-y).abs()>1e-10){return Err("Unresolved stationary residual");}
    Ok(v)
}
pub fn hitting_times(p:&[Vec<f64>],target:usize)->Checked<Vec<Option<f64>>>{
    let m=matrix(p)?;let n=m.len();count(target,n-1)?;
    let mut bad:Vec<_>=distances(&m,target,true).iter().map(|&d|d<0).collect();
    loop{
        let mut changed=false;
        for i in 0..n{if i!=target&&!bad[i]&&m[i].iter().enumerate().any(|(j,&x)|x>0.&&bad[j]){bad[i]=true;changed=true;}}
        if !changed{break;}
    }
    let good:Vec<_>=(0..n).filter(|&i|i!=target&&!bad[i]).collect();
    let mut out=vec![None;n];out[target]=Some(0.);
    if good.is_empty(){return Ok(out);}
    let a=good.iter().map(|&i|good.iter().map(|&j|if i==j{off_diagonal(&m,i)}else{Ok(-m[i][j])}).collect())
        .collect::<Checked<Vec<Vec<f64>>>>()?;
    let h=implicit::solve_linear(&a,&vec![1.;good.len()])?;
    if h.iter().any(|&x|x<1.-TOL){return Err("Unresolved hitting-time solution");}
    for (&i,&x) in good.iter().zip(&h){out[i]=Some(x.max(1.));}
    for &i in &good{
        let terms=m[i].iter().enumerate().map(|(j,&x)|{
            if x==0.||i==j{Ok(0.)}else{
                let a=out[i].ok_or("Unresolved finite state")?;let b=out[j].ok_or("Unresolved finite successor")?;
                finite(x*finite(a-b)?)
            }}).collect::<Checked<Vec<_>>>()?;
        if (sum(terms.iter().copied())?-1.).abs()>1e-8*sum(terms.iter().map(|x|x.abs()))?.max(1.){return Err("Unresolved hitting-time residual");}
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn num(x:&str)->f64{x.parse().unwrap()}
    fn nums(x:&str)->Vec<f64>{x.split(',').map(num).collect()}
    fn mat(x:&str)->Vec<Vec<f64>>{x.split(';').map(nums).collect()}
    fn nullable(x:&str)->Vec<Option<f64>>{x.split(',').map(|v|if v=="null"{None}else{Some(num(v))}).collect()}
    fn near(a:f64,b:f64){assert!((a-b).abs()<=1e-12*b.abs().max(1.),"{} != {}",a,b);}
    fn vec_near(a:&[f64],b:&[f64]){assert_eq!(a.len(),b.len());for(&x,&y)in a.iter().zip(b){near(x,y);}}
    fn opt_near(a:Option<f64>,b:Option<f64>){match(a,b){(Some(x),Some(y))=>near(x,y),(None,None)=>(),_=>panic!("Optional mismatch")}}
    #[test]
    fn shared_fixtures(){
        for line in include_str!("../tests/probability-fixtures.tsv").lines(){
            if line.is_empty()||line.starts_with('#'){continue;}
            let r:Vec<_>=line.split('\t').collect();
            match r[0]{
                "pmf"=>{
                    let s=nums(r[1]);let w=nums(r[2]);vec_near(&finite_pmf(&s,&w).unwrap(),&nums(r[3]));
                    vec_near(&finite_cdf(&s,&w).unwrap(),&nums(r[4]));let(m,v)=finite_moments(&s,&w).unwrap();
                    near(m,num(r[5]));near(v,num(r[6]));near(cdf_at(&s,&w,num(r[7])).unwrap(),num(r[8]));
                    near(quantile(&s,&w,num(r[9])).unwrap(),num(r[10]));
                },
                "sample"=>{
                    let(v,seed)=seeded_samples(&nums(r[1]),&nums(r[2]),r[3].parse().unwrap(),r[4].parse().unwrap()).unwrap();
                    assert_eq!(v,nums(r[5]));assert_eq!(seed,r[6].parse::<u32>().unwrap());
                },
                "bin"=>{
                    let n:usize=r[1].parse().unwrap();let(s,p)=binomial_pmf(n,num(r[2])).unwrap();
                    assert_eq!(s,(0..=n).collect::<Vec<_>>());vec_near(&p,&nums(r[3]));
                },
                "chain"=>{
                    let m=mat(r[1]);let p=nums(r[2]);vec_near(&markov_propagate(&m,&p,r[3].parse().unwrap()).unwrap(),&nums(r[4]));
                    let period=r[5].parse::<usize>().ok();
                    assert_eq!(classify_markov(&m).unwrap(),(period.is_some(),period,period.map(|k|k==1)));
                    if r[6]=="null"{assert!(stationary_distribution(&m).is_err());}
                    else{let q=stationary_distribution(&m).unwrap();vec_near(&q,&nums(r[6]));vec_near(&markov_step(&m,&q).unwrap(),&q);}
                    let got=hitting_times(&m,r[7].parse().unwrap()).unwrap();let expected=nullable(r[8]);
                    assert_eq!(got.len(),expected.len());for(a,b)in got.into_iter().zip(expected){opt_near(a,b);}
                },
                "path"=>{
                    let(got,end)=markov_path(&mat(r[1]),r[2].parse().unwrap(),r[3].parse().unwrap(),r[4].parse().unwrap()).unwrap();
                    let expected:Vec<usize>=r[5].split(',').map(|x|x.parse().unwrap()).collect();
                    assert_eq!(got,expected);assert_eq!(end,r[6].parse::<u32>().unwrap());
                },
                "stats"=>{
                    let(n,m,v,e)=sample_statistics(&nums(r[1])).unwrap();
                    assert_eq!(n,r[2].parse::<usize>().unwrap());near(m,num(r[3]));
                    opt_near(v,nullable(r[4])[0]);opt_near(e,nullable(r[5])[0]);
                },
                _=>panic!("Unknown fixture"),
            }
        }
    }
    #[test]
    fn uncertainty_scale_and_rare_transition(){
        vec_near(&finite_pmf(&[0.,1.],&[1e308,1e308]).unwrap(),&[0.5,0.5]);
        let(m,v)=finite_moments(&[-1e150,1e150],&[1.,1.]).unwrap();near(m,0.);near(v,1e300);
        let(s,p)=binomial_pmf(100,0.4).unwrap();let xs:Vec<_>=s.iter().map(|&x|x as f64).collect();let(m,v)=finite_moments(&xs,&p).unwrap();near(m,40.);near(v,24.);
        let(values,seed)=seeded_samples(&[0.,1.],&[1.,3.],42,20000).unwrap();assert_eq!(values.iter().sum::<f64>(),14979.);assert_eq!(seed,3974182858);
        let(n,m,v,e)=sample_statistics(&values).unwrap();assert!((m-0.75).abs()<=5.0*(0.75*0.25/n as f64).sqrt());near(e.unwrap(),(v.unwrap()/n as f64).sqrt());
        let m=vec![vec![0.8,0.2],vec![0.3,0.7]];vec_near(&markov_propagate(&m,&[1.,0.],100).unwrap(),&[0.6,0.4]);
        let h=hitting_times(&[vec![1.,1e-20],vec![0.,1.]],1).unwrap();near(h[0].unwrap(),1e20);near(h[1].unwrap(),0.);
        assert_eq!(quantile(&[0.,1.],&[1.,1e-16],1.).unwrap(),1.);
        assert_eq!(seeded_samples(&[0.,1.],&[1.,0.],7,0).unwrap(),(vec![],7));
    }
    #[test]
    fn centred_moments_and_under_resolution(){
        let(a,b)=(1e16,1e16+2.);
        near(finite_moments(&[a,b],&[1.,1.]).unwrap().1,1.);
        near(finite_moments(&[a,b],&[1.,3.]).unwrap().1,0.75);
        near(finite_moments(&[-1e308,a,b,1e308],&[0.,1.,1.,0.]).unwrap().1,1.);
        for values in [[a,b],[b,a]] {
            let(_,_,v,e)=sample_statistics(&values).unwrap();
            near(v.unwrap(),2.);near(e.unwrap(),1.);
        }
        let(_,_,v,e)=sample_statistics(&[a,a]).unwrap();assert_eq!((v,e),(Some(0.),Some(0.)));
        let(m,v)=finite_moments(&[0.,1e150],&[1.,1e-20]).unwrap();
        assert!((m/1e130-1.).abs()<1e-12);near(v,1e280);
        for tiny in [f64::from_bits(1),f64::from_bits(3)] {
            assert!(finite_pmf(&[0.,1.],&[2.,tiny]).is_err());
            assert!(finite_moments(&[0.,1e162],&[2.,tiny]).is_err());
        }
        assert!(binomial_pmf(1,f64::from_bits(1)).is_err());
        assert!(finite_moments(&[0.,1e-162],&[1.,1.]).is_err());
        assert!(sample_statistics(&[0.,1e-162]).is_err());
    }
    #[test]
    fn invalid(){
        assert!(finite_pmf(&[0.,0.],&[1.,1.]).is_err());
        assert!(finite_pmf(&[1.,0.],&[1.,1.]).is_err());
        assert!(finite_pmf(&[0.,1.],&[0.,0.]).is_err());
        assert!(finite_pmf(&[0.,1.],&[-1.,1.]).is_err());
        assert!(finite_pmf(&[0.,1.],&[f64::NAN,1.]).is_err());
        assert!(finite_pmf(&[0.,1.],&[f64::from_bits(1),1e308]).is_err());
        assert!(finite_moments(&[-1e308,1e308],&[1.,1.]).is_err());
        assert!(quantile(&[1.],&[1.],1.1).is_err());
        assert!(seeded_samples(&[1.],&[1.],1,1000001).is_err());
        assert!(sample_statistics(&[]).is_err());
        assert!(binomial_pmf(513,0.5).is_err());
        assert!(binomial_pmf(5,1.1).is_err());
        assert!(markov_step(&[vec![0.1,0.2],vec![0.3,0.7]],&[1.,0.]).is_err());
        assert!(markov_step(&[vec![1.,0.],vec![0.,1.]],&[1.,1.]).is_err());
        assert!(markov_step(&[vec![1.,0.],vec![0.]],&[1.,0.]).is_err());
        assert!(markov_step(&[vec![1.,0.],vec![0.,-1.]],&[1.,0.]).is_err());
        assert!(markov_propagate(&[vec![1.]],&[1.],10001).is_err());
        assert!(markov_path(&[vec![1.]],1,0,1).is_err());
        assert!(hitting_times(&[vec![1.]],1).is_err());
    }
}
