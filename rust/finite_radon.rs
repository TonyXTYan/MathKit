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
