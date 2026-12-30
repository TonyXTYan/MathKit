//! Bounded analytic solution and stable finite-difference kernels.
type Res<T> = Result<T,&'static str>;
fn bounded(x:f64,lo:f64,hi:f64)->Res<f64>{if (lo..=hi).contains(&x){Ok(x)}else{Err("Value outside reference domain")}}
fn sum_terms(a:&[f64])->f64{
    let (mut sum,mut correction)=(0_f64,0_f64);
    for &x in a{let next=sum+x;correction+=if sum.abs()>=x.abs(){(sum-next)+x}else{(x-next)+sum};sum=next;}
    sum+correction
}
fn scaled_terms<const N:usize>(weights:[f64;N],values:[f64;N])->f64{
    let m=values.iter().fold(0_f64,|a,v|a.max(v.abs()));let k=if m>0.&&m<2_f64.powi(-970){2_f64.powi(52)}else{1.};
    let terms: [f64;N]=std::array::from_fn(|i|values[i]*k*weights[i]);sum_terms(&terms)/k
}
// Bounded stored-input expansions, common scale 2^192.
fn grow(e:Vec<f64>,x:f64)->Vec<f64>{
    let mut q=x;let mut out=Vec::new();
    for v in e{let t=q+v;let b=t-q;let lo=(q-(t-b))+(v-b);if lo!=0.{out.push(lo)}q=t;}
    if q!=0.{out.push(q)}out
}
fn expanded(terms:&[&[f64]])->f64{
    let mut e=Vec::new();
    for factors in terms{
        if factors.iter().any(|x|*x==0.){continue}
        let mut a:Vec<_>=factors.iter().map(|x|x*2_f64.powi(32)).collect();a.sort_by(|x,y|y.abs().total_cmp(&x.abs()));
        let mut part=vec![a[0]];
        for &b in &a[1..]{let mut next=Vec::new();for x in part{let p=x*b;next=grow(grow(next,x.mul_add(b,-p)),p);}part=next;}
        let pad=2_f64.powi(32*(6-a.len() as i32));for x in part{e=grow(e,x*pad);}
    }
    e.iter().sum::<f64>()*2_f64.powi(-192)
}
fn precise_weighted<const N:usize>(weights:[f64;N],values:[f64;N],terms:&[&[f64]])->f64{
    let r=scaled_terms(weights,values);let m=values.iter().fold(0_f64,|a,v|a.max(v.abs()));
    if m>=2_f64.powi(-970)&&r.abs()>=0.125*m{r}else{expanded(terms)}
}
fn near_damping(x:f64,v:f64,o:f64,g:f64,t:f64,q:f64)->[f64;2]{
    let z2=(q*t).powi(2)*if o>=g{-1.}else{1.};let(mut cd,mut sd,mut a,mut b)=(0.,0.,1.,1.);
    for k in 1..=8{a*=z2/((2*k-1)*(2*k))as f64;b*=z2/((2*k)*(2*k+1))as f64;cd+=a;sd+=b;}
    let pos=expanded(&[&[x],&[v,t],&[g,x,t],&[cd,x],&[sd,v,t],&[sd,g,x,t]]);
    let vel=expanded(&[&[v],&[-1.,g,v,t],&[-1.,o,o,x,t],&[cd,v],&[-1.,sd,g,v,t],&[-1.,sd,o,o,x,t]]);
    let e=(-g*t).exp();[e*pos,e*vel]
}
fn overdamped(x:f64,v:f64,o:f64,g:f64,t:f64,q:f64)->[f64;2]{
    if x==0.&&v==0.{return [0.,0.]}
    let slow=-o*o/(g+q);let fast=-g-q;
    let scale=2_f64.powi(-(-1022).max(x.abs().max(v.abs()).log2().floor()as i32));let (xx,vv)=(x*scale,v*scale);
    let mut a=expanded(&[&[vv],&[-1.,fast,xx]]);let mut b=expanded(&[&[vv],&[-1.,slow,xx]]);
    let residual=expanded(&[&[vv,vv],&[2.,g,xx,vv],&[o,o,xx,xx]]);
    if a.abs()<b.abs()&&b!=0.{a=residual/b;}else if a!=0.{b=residual/a;}
    let decay=|amplitude:f64,z:f64|{let e=(z/2.).exp();(amplitude*e)*e};
    let aa=(a/(2.*q))/scale;let bb=(-b/(2.*q))/scale;
    [expanded(&[&[decay(aa,slow*t)],&[decay(bb,fast*t)]]),
     expanded(&[&[decay(slow*aa,slow*t)],&[decay(fast*bb,fast*t)]])]
}
fn dim(n:usize,lo:usize,hi:usize)->Res<()>{if (lo..=hi).contains(&n){Ok(())}else{Err("Invalid grid dimension")}}
fn state(a:&[f64],n:usize)->Res<()>{dim(n,3,16384)?;if a.len()!=n{return Err("Invalid grid");}for v in a{bounded(*v,-1e100,1e100)?;}Ok(())}
pub fn logistic_reference(x:f64,r:f64,t:f64)->Res<f64>{
    bounded(x,0.,1.)?;bounded(r,-16.,16.)?;bounded(t,0.,32.)?;
    if x==0.||x==1.||r==0.||t==0.{return Ok(x);}
    let z=x.ln()-(-x).ln_1p()+r*t;
    Ok(if z>=0.{1./(1.+(-z).exp())}else{let e=z.exp();e/(1.+e)})
}
fn sinc(z:f64)->f64{if z.abs()<1e-4{1.-z*z/6.+z.powi(4)/120.}else{z.sin()/z}}
pub fn damped_oscillator_reference(x:f64,v:f64,omega:f64,gamma:f64,t:f64)->Res<[f64;2]>{
    bounded(x,-1e50,1e50)?;bounded(v,-1e50,1e50)?;bounded(omega,2_f64.powi(-20),16.)?;bounded(gamma,0.,16.)?;bounded(t,0.,32.)?;
    if t==0.{return Ok([x,v]);}
    let q=((omega-gamma).abs()*(omega+gamma)).sqrt();
    let z0=q*t;
    if z0<0.05{return Ok(near_damping(x,v,omega,gamma,t,q));}
    if omega<gamma{return Ok(overdamped(x,v,omega,gamma,t,q));}
    let z=q*t;let e=(-gamma*t).exp();let cc=e*z.cos();let ss=e*t*sinc(z);
    Ok([expanded(&[&[x,cc],&[x,gamma,ss],&[v,ss]]),
        expanded(&[&[v,cc],&[-1.,v,gamma,ss],&[-1.,omega,omega,x,ss]])])
}
pub fn upwind_transport(p:&[f64],c:f64)->Res<Vec<f64>>{
    let n=p.len();state(p,n)?;dim(n,3,4096)?;bounded(c,-1.,1.)?;let a=c.abs();
    Ok(p.iter().enumerate().map(|(i,&u)|{let d=p[(i+if c>=0.{n-1}else{1})%n];if u==d||a==0.{u}else if a==1.{d}else{precise_weighted([1.-a,a],[u,d],&[&[u],&[-1.,a,u],&[a,d]])}}).collect())
}
#[derive(Clone,Copy,PartialEq,Debug)]pub enum Boundary{Fixed,Periodic}
fn wave_state(p:&[f64],n:usize,b:Boundary)->Res<()>{
    state(p,n)?;dim(n,3,4096)?;
    if b==Boundary::Fixed&&(p[0]!=0.||p[n-1]!=0.){return Err("Fixed endpoints must be zero");}Ok(())
}
fn weight(c:f64)->Res<(f64,f64)>{bounded(c,0.,1.)?;let s=c*c;if c>0.&&s<2_f64.powi(-1021){Err("Under-resolved squared Courant number")}else{Ok((s,(1.-c)*(1.+c)))}}
pub fn wave_start(p:&[f64],v:&[f64],c:f64,b:Boundary)->Res<Vec<f64>>{
    let n=p.len();wave_state(p,n,b)?;wave_state(v,n,b)?;let (s,m)=weight(c)?;
    Ok(p.iter().enumerate().map(|(i,&u)|if b==Boundary::Fixed&&(i==0||i==n-1){0.}else{precise_weighted([m,1.,0.5*s,0.5*s],[u,v[i],p[(i+n-1)%n],p[(i+1)%n]],&[&[u],&[v[i]],&[-1.,c,c,u],&[0.5,c,c,p[(i+n-1)%n]],&[0.5,c,c,p[(i+1)%n]]])}).collect())
}
pub fn wave_step(old:&[f64],p:&[f64],c:f64,b:Boundary)->Res<Vec<f64>>{
    let n=p.len();wave_state(p,n,b)?;wave_state(old,n,b)?;let (s,m)=weight(c)?;
    Ok(p.iter().enumerate().map(|(i,&u)|if b==Boundary::Fixed&&(i==0||i==n-1){0.}else{precise_weighted([2.*m,-1.,s,s],[u,old[i],p[(i+n-1)%n],p[(i+1)%n]],&[&[2.,u],&[-1.,old[i]],&[-2.,c,c,u],&[c,c,p[(i+n-1)%n]],&[c,c,p[(i+1)%n]]])}).collect())
}
pub fn laplace_jacobi(p:&[f64],rows:usize,cols:usize)->Res<(Vec<f64>,f64)>{
    dim(rows,3,128)?;dim(cols,3,128)?;state(p,rows*cols)?;let mut out=p.to_vec();let mut residual=0_f64;
    for i in 1..rows-1{for j in 1..cols-1{let k=i*cols+j;let v=sum_terms(&[p[k-1],p[k+1],p[k-cols],p[k+cols]])/4.;out[k]=v;residual=residual.max((v-p[k]).abs());}}
    Ok((out,residual))
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn fixtures(){
        for line in include_str!("../tests/numerical-analysis/ode-pde-fixtures.tsv").lines(){
            let f:Vec<_>=line.split('\t').collect();let parse=|s:&str|s.split(',').map(|v|v.parse::<f64>().unwrap()).collect::<Vec<_>>();
            let (a,want,tol)=(parse(f[1]),parse(f[2]),parse(f[3]));
            let got=match f[0]{
                "logistic"=>vec![logistic_reference(a[0],a[1],a[2]).unwrap()],
                "oscillator"=>damped_oscillator_reference(a[0],a[1],a[2],a[3],a[4]).unwrap().to_vec(),
                "transport"=>upwind_transport(&a[1..],a[0]).unwrap(),
                "laplace"=>{let (mut p,r)=laplace_jacobi(&a[2..],a[0] as usize,a[1] as usize).unwrap();p.push(r);p},
                op=>{let b=if a[0]==0.{Boundary::Fixed}else{Boundary::Periodic};let n=a[2] as usize;let old=&a[3..3+n];let p=&a[3+n..];
                    if op=="start"{wave_start(p,old,a[1],b).unwrap()}else{wave_step(old,p,a[1],b).unwrap()}}
            };
            assert_eq!(got.len(),want.len());
            for i in 0..got.len(){assert!((got[i]-want[i]).abs()<=tol[i],"{} {:?}",line,got);}
        }
    }
    #[test]fn domains(){
        let p=[0.,1.,2.,3.,0.];
        assert_eq!(upwind_transport(&p,1.).unwrap(),vec![0.,0.,1.,2.,3.]);
        assert_eq!(upwind_transport(&p,-1.).unwrap(),vec![1.,2.,3.,0.,0.]);
        assert_eq!(wave_step(&p,&p,0.,Boundary::Fixed).unwrap(),p);
        assert_eq!(wave_start(&[2.;3],&[0.;3],1.,Boundary::Periodic).unwrap(),[2.;3]);
        let h:Vec<_>=(0..5).flat_map(|i|(0..7).map(move|j|(i*i-j*j) as f64)).collect();
        assert_eq!(laplace_jacobi(&h,5,7).unwrap(),(h,0.));
        for c in [f64::NAN,f64::INFINITY,1.0000001,-1.0000001]{assert!(upwind_transport(&p,c).is_err());}
        for c in [f64::NAN,f64::INFINITY,1.0000001,-1.,f64::from_bits(1)]{assert!(wave_step(&p,&p,c,Boundary::Fixed).is_err());}
        assert!(wave_step(&[1.,2.,3.],&[1.,2.,3.],0.5,Boundary::Fixed).is_err());
        assert!(wave_start(&p,&[0.,1.,0.],0.5,Boundary::Fixed).is_err());
        assert!(laplace_jacobi(&p,3,3).is_err());
        assert!(logistic_reference(-0.1,1.,1.).is_err());
        assert!(damped_oscillator_reference(1.,0.,0.,1.,1.).is_err());
    }
}
#[cfg(test)]
#[path="ode.rs"]
mod existing_ode;
#[cfg(test)]
#[test]
fn existing_rk4_convergence(){
    let cases: [(Vec<f64>,Vec<f64>,fn(f64,&[f64])->Vec<f64>);2]=[
        (vec![0.2],vec![logistic_reference(0.2,1.3,2.).unwrap()],|_,y|vec![1.3*y[0]*(1.-y[0])]),
        (vec![1.,0.5],damped_oscillator_reference(1.,0.5,2.,0.4,2.).unwrap().to_vec(),|_,y|vec![y[1],-0.8*y[1]-4.*y[0]])
    ];
    for (initial,reference,rhs) in cases{
        let mut last=None;
        for n in [16,32,64]{
            let mut y=initial.clone();let h=2./n as f64;
            for i in 0..n{y=existing_ode::rk4_step(rhs,i as f64*h,&y,h).unwrap();}
            let err=y.iter().zip(&reference).map(|(a,b)|(a-b).powi(2)).sum::<f64>().sqrt();
            if let Some(previous)=last{assert!((12.0..20.0).contains(&(previous/err)));}
            last=Some(err);
        }
    }
}
