//! Euclidean parallel-beam reference using the exact parent radix2 FFT.
// The parent scalar convenience wrapper is unused here; dispatch uses with_backend.
#[allow(dead_code)]
#[path="radix2_fft.rs"]mod fft;
pub use self::fft::{Backend,simd_available};
use self::fft::radix2_fft_with_backend;
use std::f64::consts::{PI,SQRT_2};
type Res<T>=Result<T,&'static str>;
#[derive(Debug,Clone)]pub struct Sinogram{pub projections:Vec<Vec<f64>>,pub detectors:Vec<f64>,pub angles:Vec<f64>,pub detector_spacing:f64,pub angle_step:f64,pub angle_span:f64,pub full_angle:bool,pub near_tangent_count:usize}
#[derive(Debug,Clone)]pub struct Filtered{pub filtered:Vec<f64>,pub fft_length:usize,pub detector_spacing:f64,pub max_frequency:f64,pub frequency_weights:Vec<f64>,pub max_imaginary:f64,pub roundoff_indicator:f64,pub fft_backend:&'static str}
#[derive(Debug,Clone)]pub struct Reconstruction{pub image:Vec<Vec<f64>>,pub grid:Vec<f64>,pub filtered_projections:Vec<Vec<f64>>,pub detectors:Vec<f64>,pub angles:Vec<f64>,pub angle_span:f64,pub angle_step:f64,pub full_angle:bool,pub detector_spacing:f64,pub fft_length:usize,pub filter:&'static str,pub padding:usize,pub max_imaginary:f64,pub roundoff_indicator:f64,pub relative_resolved:Vec<Vec<bool>>,pub fft_backend:&'static str,pub fft_calls:usize}
const EPS:f64=f64::EPSILON;
fn real(x:f64,a:f64,b:f64)->Res<f64>{if !x.is_finite()||x<a||x>b{Err("bounded finite real")}else{Ok(x)}}
fn count(n:usize)->Res<usize>{if !(8..=256).contains(&n)||!n.is_power_of_two(){Err("detector power of two")}else{Ok(n)}}
fn sample(x:f64)->Res<f64>{let x=real(x,-1e60,1e60)?;if x!=0.&&x.abs()<1e-100{Err("sample under-resolution")}else{Ok(x)}}
fn sum<I:IntoIterator<Item=f64>>(xs:I)->f64{let mut s:f64=0.;let mut c=0.;for v in xs{let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t}s+c}
fn maxabs(xs:&[f64])->f64{xs.iter().fold(0.,|a,&b|a.max(b.abs()))}
struct Geometry{n:usize,m:usize,h:f64,span:f64,spacing:f64,step:f64,detectors:Vec<f64>,angles:Vec<f64>,cs:Vec<f64>,ss:Vec<f64>}
fn geometry(n:usize,m:usize,h:f64,span:f64)->Res<Geometry>{
 let n=count(n)?;if !(2..=128).contains(&m){return Err("angle count")}
 let h=real(h,1e-3,1e3)?;let span=real(span,PI/16.,PI)?;let spacing=2.*h/n as f64;let step=span/m as f64;
 let detectors=(0..n).map(|j|(j as f64-(n-1) as f64/2.)*spacing).collect();let angles=(0..m).map(|j|(j as f64+0.5)*step).collect::<Vec<_>>();
 let(cs,ss)=angles.iter().enumerate().map(|(j,&a)|if span==PI&&2*j+1==m{(0.,1.)}else{(a.cos(),a.sin())}).unzip();
 Ok(Geometry{n,m,h,span,spacing,step,detectors,angles,cs,ss})
}
pub fn disk_parallel_sinogram(disks:&[[f64;4]],detectors:usize,angles:usize,half_range:f64,angle_span:f64)->Res<Sinogram>{
 let g=geometry(detectors,angles,half_range,angle_span)?;if disks.len()>16{return Err("at most 16 disks")}
 for &[x,y,r,a] in disks{real(x,-g.h,g.h)?;real(y,-g.h,g.h)?;real(r,g.h/1024.,g.h)?;real(a,-1e50,1e50)?;if x.hypot(y)+r>0.8*g.h{return Err("disk outside bounded field")}if a!=0.&&a.abs()<1e-50{return Err("disk amplitude under-resolution")}}
 let mut near=0;let mut projections=Vec::new();
 for (&c,&s) in g.cs.iter().zip(&g.ss){let mut row=Vec::new();for &t in &g.detectors{
 let v=sum(disks.iter().map(|&[x,y,r,a]|{let d=sum([t,-x*c,-y*s].iter().copied()).abs();let gap=r-d;if gap.abs()<=64.*EPS*g.h{near+=1}if gap<=0.{0.}else{2.*a*(gap*(r+d)).sqrt()}}));row.push(sample(v)?);}
 projections.push(row)}
 Ok(Sinogram{projections,detectors:g.detectors,angles:g.angles,detector_spacing:g.spacing,angle_step:g.step,angle_span:g.span,full_angle:g.span==PI,near_tangent_count:near})
}
fn filter_args(h:f64,filter:&str,padding:usize)->Res<(f64,&'static str)>{let h=real(h,1e-3,1e3)?;if padding!=2&&padding!=4{return Err("padding 2 or 4")}let f=match filter{"ramp"=>"ramp","hann"=>"hann",_=>return Err("ramp or hann")};Ok((h,f))}
pub fn ramp_filtered_projection(row:&[f64],half_range:f64,filter:&str,padding:usize)->Res<Filtered>{ramp_filtered_projection_with_backend(row,half_range,filter,padding,Backend::Scalar)}
pub fn ramp_filtered_projection_with_backend(row:&[f64],half_range:f64,filter:&str,padding:usize,mode:Backend)->Res<Filtered>{
 let n=count(row.len())?;let(h,f)=filter_args(half_range,filter,padding)?;for &v in row{sample(v)?;}
 let p=n*padding;let spacing=2.*h/n as f64;let max_frequency=1./(2.*spacing);
 let padded=(0..p).map(|i|[if i<n{row[i]}else{0.},0.]).collect::<Vec<_>>();let spectrum=radix2_fft_with_backend(&padded,false,mode)?;
 let frequency_weights=(0..p).map(|k|{let b=k.min(p-k);let ramp=b as f64/(p as f64*spacing);if f=="hann"{ramp*if b==p/2{0.}else{0.5*(1.+(2.*PI*b as f64/p as f64).cos())}}else{ramp}}).collect::<Vec<_>>();
 let weighted=spectrum.values.iter().zip(&frequency_weights).map(|(v,&w)|[v[0]*w,v[1]*w]).collect::<Vec<_>>();let inverse=radix2_fft_with_backend(&weighted,true,mode)?;
 let filtered=inverse.values[..n].iter().map(|v|v[0]).collect::<Vec<_>>();let max_imaginary=inverse.values.iter().fold(0f64,|a,v|a.max(v[1].abs()));let roundoff_indicator=128.*EPS*(1.+(p as f64).log2())*maxabs(row)*max_frequency*(p as f64).sqrt();
 if !max_imaginary.is_finite()||max_imaginary>roundoff_indicator||filtered.iter().any(|x|!x.is_finite())||spectrum.backend!=inverse.backend{return Err("filter residue unresolved")}
 Ok(Filtered{filtered,fft_length:p,detector_spacing:spacing,max_frequency,frequency_weights,max_imaginary,roundoff_indicator,fft_backend:inverse.backend})
}
fn interp(r:&[f64],u:f64)->Res<f64>{let n=r.len();if u<0.||u>(n-1) as f64{return Err("pixel outside sampled detector interval")}if u==(n-1)as f64{return Ok(r[n-1])}let j=u.floor() as usize;let f=u-j as f64;Ok((1.-f)*r[j]+f*r[j+1])}
pub fn parallel_filtered_backprojection(projections:&[Vec<f64>],half_range:f64,image_size:usize,image_half_extent:f64,angle_span:f64,filter:&str,padding:usize)->Res<Reconstruction>{
 parallel_filtered_backprojection_with_backend(projections,half_range,image_size,image_half_extent,angle_span,filter,padding,Backend::Scalar)
}
pub fn parallel_filtered_backprojection_with_backend(projections:&[Vec<f64>],half_range:f64,image_size:usize,image_half_extent:f64,angle_span:f64,filter:&str,padding:usize,mode:Backend)->Res<Reconstruction>{
 if projections.is_empty(){return Err("sinogram shape")}let g=geometry(projections[0].len(),projections.len(),half_range,angle_span)?;let n=image_size;if !(8..=128).contains(&n){return Err("image size")}let extent=real(image_half_extent,g.h/1024.,g.h)?;
 if extent*(1.-1./n as f64)*SQRT_2>*g.detectors.last().unwrap()*(1.-64.*EPS){return Err("image grid outside sampled detector field")}
 let(_,f)=filter_args(g.h,filter,padding)?;let mut rs=Vec::new();for row in projections{if row.len()!=g.n{return Err("rectangular sinogram")}rs.push(ramp_filtered_projection_with_backend(row,g.h,f,padding,mode)?);}
 let grid=(0..n).map(|j|(j as f64-(n-1) as f64/2.)*(2.*extent/n as f64)).collect::<Vec<_>>();let mut image=Vec::new();
 for &y in &grid{let mut row=Vec::with_capacity(n);for &x in &grid{let mut s:f64=0.;let mut c=0.;
  for i in 0..g.m{let u=sum([x*g.cs[i],y*g.ss[i]].iter().copied())/g.spacing+(g.n-1)as f64/2.;let v=interp(&rs[i].filtered,u)?;let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t;}
  row.push(g.step*(s+c));}image.push(row)}
 let roundoff_indicator=g.step*sum(rs.iter().map(|r|r.roundoff_indicator+128.*EPS*g.n as f64*maxabs(&r.filtered)));let max_imaginary=rs.iter().fold(0f64,|a,r|a.max(r.max_imaginary));
 if !roundoff_indicator.is_finite()||image.iter().flatten().any(|v|!v.is_finite()){return Err("reconstruction unresolved")}
 let relative_resolved=image.iter().map(|r|r.iter().map(|v|v.abs()>1024.*roundoff_indicator).collect()).collect();let fft_length=rs[0].fft_length;let fft_backend=rs[0].fft_backend;
 if rs.iter().any(|r|r.fft_backend!=fft_backend){return Err("inconsistent FFT backend")}
 Ok(Reconstruction{image,grid,filtered_projections:rs.into_iter().map(|r|r.filtered).collect(),detectors:g.detectors,angles:g.angles,angle_span:g.span,angle_step:g.step,full_angle:g.span==PI,detector_spacing:g.spacing,fft_length,filter:f,padding,max_imaginary,roundoff_indicator,relative_resolved,fft_backend,fft_calls:2*g.m})
}
#[cfg(test)]mod tests{
 use super::*;use std::convert::TryInto;
 fn vals(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn matrix(x:&[f64],n:usize)->Vec<Vec<f64>>{x.chunks(n).map(|r|r.to_vec()).collect()}
 fn flat(x:&[Vec<f64>])->Vec<f64>{x.iter().flatten().copied().collect()}
 fn compare(a:&[f64],b:&[f64],label:&str,indicator:f64){assert_eq!(a.len(),b.len());let scale=maxabs(b);for (&x,&y) in a.iter().zip(b){assert!((x-y).abs()<=2e-12*scale,"{} {} vs {}",label,x,y);assert!((x-y).abs()<=indicator,"{} indicator",label)}}
 #[test]fn analytic_numpy_fixtures(){for l in include_str!("../tests/fixtures/euclidean-fbp.tsv").lines(){let f:Vec<_>=l.split('|').collect();
 match f[0]{
 "d"=>{let ds=f[5].split(';').map(|q|vals(q).try_into().unwrap()).collect::<Vec<[f64;4]>>();let v=disk_parallel_sinogram(&ds,f[1].parse().unwrap(),f[2].parse().unwrap(),f[3].parse().unwrap(),f[4].parse().unwrap()).unwrap();compare(&flat(&v.projections),&vals(f[6]),"disk",f64::INFINITY);}
 "f"=>{let v=ramp_filtered_projection(&vals(f[1]),f[2].parse().unwrap(),f[3],f[4].parse().unwrap()).unwrap();compare(&v.filtered,&vals(f[5]),"filter",v.roundoff_indicator);compare(&v.frequency_weights,&vals(f[6]),"weights",f64::INFINITY);assert!(v.max_imaginary<=v.roundoff_indicator);}
 "b"=>{let rows=matrix(&vals(f[9]),f[1].parse().unwrap());let v=parallel_filtered_backprojection(&rows,f[3].parse().unwrap(),f[4].parse().unwrap(),f[5].parse().unwrap(),f[6].parse().unwrap(),f[7],f[8].parse().unwrap()).unwrap();
 compare(&flat(&v.filtered_projections),&vals(f[10]),"filtered rows",f64::INFINITY);compare(&flat(&v.image),&vals(f[11]),"fbp",v.roundoff_indicator);assert_eq!(v.relative_resolved,v.image.iter().map(|r|r.iter().map(|x|x.abs()>1024.*v.roundoff_indicator).collect::<Vec<_>>()).collect::<Vec<_>>());assert_eq!(v.full_angle,f[6].parse::<f64>().unwrap()==PI);}
 _=>panic!("invalid fixture")
 }}}
 #[test]fn guards(){let v=disk_parallel_sinogram(&[[0.,0.,0.125,1.]],8,3,1.,PI).unwrap();assert!(flat(&v.projections).iter().all(|&x|x==0.));assert_eq!(v.near_tangent_count,6);
 let q=disk_parallel_sinogram(&[[0.,0.,0.4,1e50],[0.,0.,0.4,-1e50],[0.,0.,0.4,1e-50]],16,4,1.,PI).unwrap();let r=disk_parallel_sinogram(&[[0.,0.,0.4,1e-50]],16,4,1.,PI).unwrap();assert_eq!(q.projections,r.projections);
 let z=parallel_filtered_backprojection(&vec![vec![0.;8];3],1.,8,0.4,PI,"ramp",2).unwrap();assert!(flat(&z.image).iter().all(|&x|x==0.));assert_eq!(z.roundoff_indicator,0.);
 assert!(disk_parallel_sinogram(&[[0.8,0.,0.2,1.]],8,3,1.,PI).is_err());assert!(disk_parallel_sinogram(&[],usize::MAX,3,1.,PI).is_err());assert!(ramp_filtered_projection(&[1e-101,0.,0.,0.,0.,0.,0.,0.],1.,"ramp",2).is_err());assert!(ramp_filtered_projection(&[0.;8],1.,"bad",2).is_err());assert!(parallel_filtered_backprojection(&[vec![0.;8],vec![0.;16]],1.,8,0.4,PI,"ramp",2).is_err());assert!(parallel_filtered_backprojection(&vec![vec![0.;8];2],1.,128,1.,PI,"ramp",2).is_err());}
 #[test]fn actual_fbp_avx_parity(){let q=disk_parallel_sinogram(&[[0.1,-0.1,0.3,1.],[-0.2,0.1,0.15,-0.5]],64,32,1.,PI).unwrap();let sc=parallel_filtered_backprojection_with_backend(&q.projections,1.,32,0.5,PI,"hann",4,Backend::Scalar).unwrap();let au=parallel_filtered_backprojection_with_backend(&q.projections,1.,32,0.5,PI,"hann",4,Backend::Auto).unwrap();assert_eq!(sc.fft_backend,"scalar");assert_eq!(au.fft_calls,64);compare(&flat(&au.image),&flat(&sc.image),"auto FFT parity",f64::INFINITY);if simd_available(){assert_eq!(au.fft_backend,"avx");let av=parallel_filtered_backprojection_with_backend(&q.projections,1.,32,0.5,PI,"hann",4,Backend::Simd).unwrap();assert_eq!(av.fft_backend,"avx");compare(&flat(&av.image),&flat(&sc.image),"AVX FFT parity",f64::INFINITY);}else{assert_eq!(au.fft_backend,"scalar");assert!(parallel_filtered_backprojection_with_backend(&q.projections,1.,32,0.5,PI,"hann",4,Backend::Simd).is_err());}}
}
