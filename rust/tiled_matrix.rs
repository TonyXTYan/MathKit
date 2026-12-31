// Deterministic tiled matrix multiply and tree/accurate scans, real AVX2/FMA dispatch.
type Checked<T>=Result<T,&'static str>;
const MIN:f64=3.4395525670743494e-136; // 2^-450
const MAX:f64=2.9073548971824276e135; // 2^450
fn scalar(x:f64)->Checked<f64>{if !x.is_finite()||x.abs()>MAX||(x!=0.&&x.abs()<MIN){Err("Outside safe product domain")}else{Ok(if x==0.{0.}else{x})}}
fn count(x:usize,l:usize,h:usize)->Checked<usize>{if x>=l&&x<=h{Ok(x)}else{Err("Invalid bounded dimension")}}
fn vector(x:&[f64],n:usize)->Checked<Vec<f64>>{if x.len()!=n{return Err("Invalid vector shape");}x.iter().map(|&v|scalar(v)).collect()}
#[inline(always)]fn pair(a:f64,b:f64)->(f64,f64){let p=a*b;(p,a.mul_add(b,-p))}
#[inline(always)]fn accum(s:&mut f64,c:&mut f64,v:f64){let t=*s+v;*c+=if s.abs()>=v.abs(){(*s-t)+v}else{(v-t)+*s};*s=t;}
fn add_expansion(xs:&mut Vec<f64>,mut v:f64){let mut j=0;for k in 0..xs.len(){let mut y=xs[k];if v.abs()<y.abs(){std::mem::swap(&mut v,&mut y);}let h=v+y;let l=y-(h-v);if l!=0.{xs[j]=l;j+=1;}v=h;}xs.truncate(j);xs.push(v);}
fn expansion_value(xs:&[f64])->f64{let(mut s,mut c)=(0.,0.);for &v in xs{accum(&mut s,&mut c,v);}let v=s+c;if v==0.{0.}else{v}}
fn exact_dot(a:&[f64],b:&[f64],k:usize,n:usize,i:usize,j:usize)->f64{let mut e=Vec::new();for h in 0..k{let(p,q)=pair(a[i*k+h],b[h*n+j]);add_expansion(&mut e,p);add_expansion(&mut e,q);}expansion_value(&e)}
#[inline(always)]
fn scalar_kernel(a:&[f64],b:&[f64],m:usize,k:usize,n:usize,tile:usize,s:&mut[f64],c:&mut[f64],mass:&mut[f64]){
 for ii in (0..m).step_by(tile){for jj in (0..n).step_by(tile){for kk in (0..k).step_by(tile){
  for i in ii..(ii+tile).min(m){for h in kk..(kk+tile).min(k){let av=a[i*k+h];for j in jj..(jj+tile).min(n){
   let o=i*n+j;let(p,e)=pair(av,b[h*n+j]);accum(&mut s[o],&mut c[o],p);accum(&mut s[o],&mut c[o],e);mass[o]+=p.abs();
  }}}
 }}}
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="fma")]
unsafe fn scalar_fma(a:&[f64],b:&[f64],m:usize,k:usize,n:usize,tile:usize,s:&mut[f64],c:&mut[f64],mass:&mut[f64]){scalar_kernel(a,b,m,k,n,tile,s,c,mass)}
#[cfg(target_arch="x86_64")]
mod simd{
 use std::arch::x86_64::*;
 use super::{pair,accum};
 #[target_feature(enable="avx2,fma")]
 unsafe fn vabs(x:__m256d)->__m256d{_mm256_andnot_pd(_mm256_set1_pd(-0.),x)}
 #[target_feature(enable="avx2,fma")]
 unsafe fn add(s:__m256d,c:__m256d,v:__m256d)->(__m256d,__m256d){
  let t=_mm256_add_pd(s,v);
  let mask=_mm256_cmp_pd::<{_CMP_GE_OQ}>(vabs(s),vabs(v));
  let l=_mm256_add_pd(_mm256_sub_pd(s,t),v);
  let r=_mm256_add_pd(_mm256_sub_pd(v,t),s);
  (t,_mm256_add_pd(c,_mm256_blendv_pd(r,l,mask)))
 }
 #[target_feature(enable="avx2,fma")]
 pub unsafe fn kernel(a:&[f64],b:&[f64],m:usize,k:usize,n:usize,tile:usize,s:&mut[f64],c:&mut[f64],mass:&mut[f64]){
  // All loads/stores stay inside a validated row tile; non-multiple-of-four tails scalar.
  for ii in (0..m).step_by(tile){for jj in (0..n).step_by(tile){for kk in (0..k).step_by(tile){
   for i in ii..(ii+tile).min(m){for h in kk..(kk+tile).min(k){let av=a[i*k+h];let va=_mm256_set1_pd(av);let end=(jj+tile).min(n);let mut j=jj;
    while j+4<=end{
     let o=i*n+j;let vb=_mm256_loadu_pd(b.as_ptr().add(h*n+j));
     let p=_mm256_mul_pd(va,vb);let e=_mm256_fmsub_pd(va,vb,p);
     let(ss,cc)=add(_mm256_loadu_pd(s.as_ptr().add(o)),_mm256_loadu_pd(c.as_ptr().add(o)),p);
     let(ss,cc)=add(ss,cc,e);
     _mm256_storeu_pd(s.as_mut_ptr().add(o),ss);_mm256_storeu_pd(c.as_mut_ptr().add(o),cc);
     let mm=_mm256_add_pd(_mm256_loadu_pd(mass.as_ptr().add(o)),vabs(p));_mm256_storeu_pd(mass.as_mut_ptr().add(o),mm);
     j+=4;
    }
    while j<end{let o=i*n+j;let(p,e)=pair(av,b[h*n+j]);accum(&mut s[o],&mut c[o],p);accum(&mut s[o],&mut c[o],e);mass[o]+=p.abs();j+=1;}
   }}
  }}}
 }
}
pub fn simd_available()->bool{
 #[cfg(target_arch="x86_64")]{std::is_x86_feature_detected!("avx2")&&std::is_x86_feature_detected!("fma")}
 #[cfg(not(target_arch="x86_64"))]{false}
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]pub enum Mode{Scalar,Auto,Simd}
#[derive(Debug)]pub struct Matmul{pub values:Vec<f64>,pub rows:usize,pub cols:usize,pub products:usize,pub recovered:usize,pub mode:&'static str,pub workers:usize}
fn chunk(a:&[f64],b:&[f64],m:usize,k:usize,n:usize,tile:usize,simd:bool)->(Vec<f64>,usize){
 let mut s=vec![0.;m*n];let mut c=s.clone();let mut mass=s.clone();
 #[cfg(target_arch="x86_64")]
 if simd{unsafe{simd::kernel(a,b,m,k,n,tile,&mut s,&mut c,&mut mass);}}
 else if std::is_x86_feature_detected!("fma"){unsafe{scalar_fma(a,b,m,k,n,tile,&mut s,&mut c,&mut mass);}}
 else{scalar_kernel(a,b,m,k,n,tile,&mut s,&mut c,&mut mass);}
 #[cfg(not(target_arch="x86_64"))]
 {let _=simd;scalar_kernel(a,b,m,k,n,tile,&mut s,&mut c,&mut mass);}
 let mut recovered=0;
 for o in 0..s.len(){let mut x=s[o]+c[o];if mass[o]>0.&&x.abs()<=mass[o]*1e-8{x=exact_dot(a,b,k,n,o/n,o%n);recovered+=1;}s[o]=if x==0.{0.}else{x};}
 (s,recovered)
}
pub fn tiled_matmul(a:&[f64],b:&[f64],m:usize,k:usize,n:usize,tile:usize,mode:Mode,workers:usize)->Checked<Matmul>{
 count(m,1,512)?;count(k,1,512)?;count(n,1,512)?;count(tile,1,64)?;count(workers,1,8)?;
 let a=vector(a,m*k)?;let b=vector(b,k*n)?;let simd=mode!=Mode::Scalar&&simd_available()&&n>=4&&tile>=4;
 let requested=workers.min(m).min(std::thread::available_parallelism().map(|n|n.get()).unwrap_or(1));
 let (values,recovered,used)=if requested==1{let(v,r)=chunk(&a,&b,m,k,n,tile,simd);(v,r,1)}else{
  let block=(m+requested-1)/requested;let a=&a;let b=&b;
  std::thread::scope(|scope|{
   let mut handles=Vec::new();for lo in (0..m).step_by(block){let hi=(lo+block).min(m);
    handles.push(scope.spawn(move||chunk(&a[lo*k..hi*k],b,hi-lo,k,n,tile,simd)));
   }
   let used=handles.len();let mut values=Vec::with_capacity(m*n);let mut recovered=0;
   for h in handles{let(v,r)=h.join().map_err(|_|"Worker failed")?;values.extend(v);recovered+=r;}
   Ok::<_,&'static str>((values,recovered,used))
  })?
 };
 Ok(Matmul{values,rows:m,cols:n,products:m*k*n,recovered,mode:if simd{"avx2-fma"}else{"scalar"},workers:used})
}
fn input(x:&[f64])->Checked<Vec<f64>>{count(x.len(),1,1048576)?;vector(x,x.len())}
fn tree(x:&[f64])->Vec<f64>{let length=x.len().next_power_of_two();let mut v=vec![0.;length];v[..x.len()].copy_from_slice(x);let mut step=1;while step<length{for j in (2*step-1..length).step_by(2*step){v[j]=v[j-step]+v[j];}step*=2;}v}
#[derive(Debug)]pub struct Reduction{pub sequential:f64,pub tree:f64,pub accurate:f64,pub tree_adds:usize}
pub fn deterministic_reduction(x:&[f64])->Checked<Reduction>{let x=input(x)?;let v=tree(&x);let mut e=Vec::new();let mut sequential=0.;for t in x{sequential+=t;add_expansion(&mut e,t);}
 Ok(Reduction{sequential:if sequential==0.{0.}else{sequential},tree:if v[v.len()-1]==0.{0.}else{v[v.len()-1]},accurate:expansion_value(&e),tree_adds:v.len()-1})}
#[derive(Debug)]pub struct Scan{pub tree:Vec<f64>,pub accurate:Vec<f64>,pub tree_adds:usize}
pub fn deterministic_scan(x:&[f64])->Checked<Scan>{let x=input(x)?;let mut v=tree(&x);let length=v.len();v[length-1]=0.;let mut step=length/2;
 while step>=1{for j in (2*step-1..length).step_by(2*step){let t=v[j-step];v[j-step]=v[j];v[j]+=t;}step/=2;}
 let mut e=Vec::new();let mut accurate=Vec::new();let mut result=Vec::new();for(i,&t)in x.iter().enumerate(){let z=v[i]+t;result.push(if z==0.{0.}else{z});add_expansion(&mut e,t);accurate.push(expansion_value(&e));}
 Ok(Scan{tree:result,accurate,tree_adds:2*(length-1)+x.len()})}
#[cfg(test)]mod tests{use super::*;
fn vecstr(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
fn bits(a:&[f64],b:&[f64]){assert_eq!(a.len(),b.len());for(x,y)in a.iter().zip(b){assert_eq!(x.to_bits(),y.to_bits(),"{} != {}",x,y);}}
fn near(a:f64,b:f64){assert!((a-b).abs()<=2e-13*b.abs().max(1e-300),"{} != {}",a,b);}
#[test]fn fixtures(){for file in [include_str!("../tests/fixtures-tiled-matrix-1.txt"),include_str!("../tests/fixtures-tiled-matrix-2.txt"),include_str!("../tests/fixtures-tiled-matrix-3.txt"),include_str!("../tests/fixtures-tiled-matrix-4.txt"),include_str!("../tests/fixtures-tiled-matrix-5.txt"),include_str!("../tests/fixtures-tiled-matrix-6.txt"),include_str!("../tests/fixtures-tiled-matrix-7.txt")].iter(){
 for row in file.lines(){let v:Vec<_>=row.split('|').collect();match v[0]{
  "M"=>{let d:Vec<usize>=v[1].split(',').map(|x|x.parse().unwrap()).collect();let(m,k,n,t)=(d[0],d[1],d[2],d[3]);let a=vecstr(v[2]);let b=vecstr(v[3]);let want=vecstr(v[4]);let r=tiled_matmul(&a,&b,m,k,n,t,Mode::Scalar,1).unwrap();assert_eq!(r.products,m*k*n);
   for(&x,y)in r.values.iter().zip(want){near(x,y);}
   for tile in [1,3,7,32,64]{let q=tiled_matmul(&a,&b,m,k,n,tile,Mode::Auto,4).unwrap();bits(&q.values,&r.values);assert_eq!(q.recovered,r.recovered);assert_eq!(q.mode,if simd_available()&&n>=4&&tile>=4{"avx2-fma"}else{"scalar"});}
  },
  "R"=>{let r=deterministic_reduction(&vecstr(v[1])).unwrap();let y=vecstr(v[2]);assert_eq!(r.sequential,y[0]);assert_eq!(r.tree,y[1]);near(r.accurate,y[2]);assert_eq!(r.tree_adds,v[3].parse::<usize>().unwrap());},
  _=>{let r=deterministic_scan(&vecstr(v[1])).unwrap();assert_eq!(r.tree,vecstr(v[2]));for(&x,y)in r.accurate.iter().zip(vecstr(v[3])){near(x,y);}assert_eq!(r.tree_adds,v[4].parse::<usize>().unwrap());}
 }
 }
}}
#[test]fn adverse(){let a=[2_f64.powi(450),1.,-2_f64.powi(450)];let b=[2_f64.powi(450),1.,2_f64.powi(450)];let r=tiled_matmul(&a,&b,1,3,1,32,Mode::Auto,4).unwrap();assert_eq!(r.values,[1.]);assert_eq!(r.recovered,1);assert_eq!(r.mode,"scalar");
 let x=[1e100,1.,-1e100,1.];let r=deterministic_reduction(&x).unwrap();let s=deterministic_scan(&x).unwrap();assert_eq!(r.tree,0.);assert_eq!(s.tree[3],1.);assert_eq!(r.accurate,2.);assert_eq!(s.accurate[3],2.);
 assert_eq!(tiled_matmul(&[2_f64.powi(-450)],&[2_f64.powi(-450)],1,1,1,1,Mode::Scalar,1).unwrap().values,[2_f64.powi(-900)]);
 for v in [f64::NAN,2_f64.powi(-451),2_f64.powi(451)]{assert!(tiled_matmul(&[v],&[1.],1,1,1,1,Mode::Scalar,1).is_err());}
 assert!(tiled_matmul(&[1.],&[1.],usize::MAX,1,1,1,Mode::Scalar,1).is_err());assert!(tiled_matmul(&[1.],&[1.],1,1,1,1,Mode::Scalar,0).is_err());assert!(deterministic_scan(&[]).is_err());
 // Severe product cancellation in actual SIMD lanes and awkward row/tile tails.
 let(m,k,n)=(37,5,13);let mut aa=Vec::new();for _ in 0..m{aa.extend_from_slice(&[1e100,1e50,1.,-1e100,-1e50]);}let bb=vec![1.;k*n];
 let s=tiled_matmul(&aa,&bb,m,k,n,7,Mode::Scalar,1).unwrap();let q=tiled_matmul(&aa,&bb,m,k,n,7,Mode::Auto,4).unwrap();bits(&s.values,&q.values);assert!(q.values.iter().all(|&x|x==1.));assert_eq!(q.recovered,m*n);
}}
