//! Exact finite prime-grid Radon transform; not Euclidean filtered backprojection.
fn prime(p:usize)->bool{[2,3,5,7].contains(&p)}
fn valid(x:i64,cap:i64)->bool{(-cap..=cap).contains(&x)}
fn dirs(p:usize,d:&[usize])->Result<(),&'static str>{
    if !prime(p)||d.is_empty()||d.len()>p+1||d.iter().enumerate().any(|(i,x)|*x>p||d[..i].contains(x)){return Err("bad finite Radon directions")}Ok(())
}
fn bin(p:usize,d:usize,x:usize,y:usize)->usize{if d==p{x}else{(y+p-(d*x)%p)%p}}
pub fn radon_forward(p:usize,image:&[i64],directions:&[usize])->Result<Vec<Vec<i64>>,&'static str>{
    dirs(p,directions)?;
    if image.len()!=p*p||image.iter().any(|x|!valid(*x,10000)){return Err("bad finite image")}
    Ok(directions.iter().map(|&d|{let mut row=vec![0;p];for(i,v)in image.iter().enumerate(){row[bin(p,d,i%p,i/p)]+=v;}row}).collect())
}
pub fn radon_adjoint(p:usize,rays:&[Vec<i64>],directions:&[usize])->Result<Vec<i64>,&'static str>{
    dirs(p,directions)?;
    if rays.len()!=directions.len()||rays.iter().any(|r|r.len()!=p||r.iter().any(|x|!valid(*x,1_000_000))){return Err("bad finite projections")}
    Ok((0..p*p).map(|i|directions.iter().enumerate().map(|(j,&d)|rays[j][bin(p,d,i%p,i/p)]).sum()).collect())
}
#[derive(Debug,PartialEq,Eq)]pub struct Slice{pub frequency:[usize;2],pub projection_buckets:Vec<i64>,pub image_buckets:Vec<i64>}
pub fn radon_slice(p:usize,image:&[i64],direction:usize,k:usize)->Result<Slice,&'static str>{
    dirs(p,&[direction])?;if k>=p{return Err("bad slice frequency")}
    let projection=radon_forward(p,image,&[direction])?;let frequency=if direction==p{[k,0]}else{[(p-(k*direction)%p)%p,k]};
    let mut pb=vec![0;p];let mut ib=vec![0;p];for(b,v)in projection[0].iter().enumerate(){pb[(k*b)%p]+=v}
    for(i,v)in image.iter().enumerate(){ib[(frequency[0]*(i%p)+frequency[1]*(i/p))%p]+=v}
    Ok(Slice{frequency,projection_buckets:pb,image_buckets:ib})
}
#[derive(Debug,PartialEq,Eq)]pub struct Reconstruction{pub numerators:Vec<i64>,pub denominator:i64,pub normal_residual:Vec<i64>,pub backprojection:Vec<i64>}
pub fn radon_reconstruct(p:usize,rays:&[Vec<i64>],ridge:i64)->Result<Reconstruction,&'static str>{
    if !prime(p)||!(0..=100).contains(&ridge){return Err("bad finite reconstruction")}
    let backprojection=radon_adjoint(p,rays,&(0..=p).collect::<Vec<_>>())?;let a=p as i64+ridge;let n=(p*p) as i64;
    let total:i64=backprojection.iter().sum();let denominator=a*(a+n);let numerators=backprojection.iter().map(|v|(a+n)*v-total).collect::<Vec<_>>();let total_n:i64=numerators.iter().sum();
    let normal_residual=numerators.iter().zip(&backprojection).map(|(v,b)|a*v+total_n-denominator*b).collect();
    Ok(Reconstruction{numerators,denominator,normal_residual,backprojection})
}
#[derive(Debug,PartialEq)]pub struct Disk{pub chord_squared:[i64;2],pub chord:f64}
pub fn radon_disk(radius:i64,offset:i64,scale:i64)->Result<Disk,&'static str>{
    if !(1..=10000).contains(&radius)||!valid(offset,10000)||!(1..=10000).contains(&scale){return Err("bad uniform disk")}
    let s=offset.abs();let product=if s>=radius{0}else{(radius-s)*(radius+s)};
    Ok(Disk{chord_squared:[4*product,scale*scale],chord:2.*(product as f64).sqrt()/scale as f64})
}
#[cfg(test)]mod tests{
    use super::*;
    fn arr(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    fn rows(a:&[i64],n:usize)->Vec<Vec<i64>>{a.chunks_exact(n).map(|x|x.to_vec()).collect()}
    #[test]fn fixtures(){
        let mut cases=0;
        for f in std::fs::read_dir("tests/fixtures").unwrap(){
            let f=f.unwrap().path();if !f.file_name().unwrap().to_string_lossy().starts_with("finite-radon-"){continue}
            for line in std::fs::read_to_string(f).unwrap().lines(){
                cases+=1;let q=line.split('|').collect::<Vec<_>>();let p=q[1].parse::<usize>().unwrap();
                match q[0]{"fa"=>{let d=arr(q[2]).iter().map(|x|*x as usize).collect::<Vec<_>>();assert_eq!(radon_forward(p,&arr(q[3]),&d).unwrap(),rows(&arr(q[5]),p));assert_eq!(radon_adjoint(p,&rows(&arr(q[4]),p),&d).unwrap(),arr(q[6]));},
                    "slice"=>{let f=arr(q[5]);assert_eq!(radon_slice(p,&arr(q[2]),q[3].parse().unwrap(),q[4].parse().unwrap()).unwrap(),Slice{frequency:[f[0] as usize,f[1] as usize],projection_buckets:arr(q[6]),image_buckets:arr(q[6])});},
                    "rec"=>assert_eq!(radon_reconstruct(p,&rows(&arr(q[3]),p),q[2].parse().unwrap()).unwrap(),Reconstruction{numerators:arr(q[4]),denominator:q[5].parse().unwrap(),backprojection:arr(q[6]),normal_residual:arr(q[7])}),
                    _=>{let g=radon_disk(p as i64,q[2].parse().unwrap(),q[3].parse().unwrap()).unwrap();let a=arr(q[4]);assert_eq!(g.chord_squared,[a[0],a[1]]);let c=q[5].parse::<f64>().unwrap();assert!((g.chord-c).abs()<=2e-14*c.max(1e-300));}}
            }
        }
        assert_eq!(cases,156);
    }
    #[test]fn guards(){
        assert!(radon_forward(usize::MAX,&[],&[0]).is_err());assert!(radon_forward(2,&[0,0,0,0],&[0,0]).is_err());assert!(radon_forward(2,&[0,0,0,i64::MIN],&[0]).is_err());
        assert!(radon_adjoint(2,&[vec![0,1000001]],&[0]).is_err());assert!(radon_reconstruct(2,&[vec![0,0]],0).is_err());assert!(radon_slice(2,&[0,0,0,0],0,2).is_err());assert!(radon_disk(0,0,1).is_err());
        assert_eq!(radon_disk(9,-9,1).unwrap(),Disk{chord_squared:[0,1],chord:0.});
        for p in [2usize,3,5,7].iter().copied(){let mut x=vec![0;p*p];let mut y=x.clone();x[0]=1;y[1]=1;assert_eq!(radon_forward(p,&x,&[0]),radon_forward(p,&y,&[0]));let mut row=vec![-1;p];row[0]=1;let g=radon_reconstruct(p,&vec![row;p+1],0).unwrap();assert_eq!(g.numerators[0]*p as i64,(2*p as i64-1)*g.denominator);}
    }
}
