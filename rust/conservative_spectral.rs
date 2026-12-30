//! Exact bounded Rusanov and coefficient aliasing; separate analytic layer reference.
type Res<T>=Result<T,&'static str>;
fn integer(x:i64,lo:i64,hi:i64)->Res<i128>{if x<lo||x>hi{Err("bounded integer")}else{Ok(x as i128)}}
fn rat(mut a:i128,mut b:i128)->String{let(mut u,mut v)=(a.abs(),b);while v!=0{(u,v)=(v,u%v)}a/=u;b/=u;if b==1{a.to_string()}else{format!("{a}/{b}")}}
fn tv(a:&[i128])->i128{a.iter().enumerate().map(|(i,x)|(x-a[(i+1)%a.len()]).abs()).sum()}
#[derive(Debug,PartialEq,Eq)]pub struct Burgers{pub max_speed:String,pub courant:String,pub fluxes:Vec<String>,pub next:Vec<String>,
 pub mass_before:String,pub mass_after:String,pub entropy_before:String,pub entropy_after:String,pub total_variation_before:String,pub total_variation_after:String}
pub fn burgers_rusanov_step(numerators:&[i64],scale:i64,p:i64,q:i64)->Res<Burgers>{
 let s=integer(scale,1,64)?;let p=integer(p,0,64)?;let q=integer(q,1,64)?;
 let n=numerators.len();if !(2..=128).contains(&n){return Err("shape")}
 let a=numerators.iter().map(|&x|integer(x,-8*scale,8*scale)).collect::<Res<Vec<_>>>()?;let m=a.iter().map(|x|x.abs()).max().unwrap();
 if p*m>q*s{return Err("CFL lambda M exceeds one")}
 let flux:Vec<_>=(0..n).map(|i|{let(x,y)=(a[i],a[(i+1)%n]);x*x+y*y-2*m*(y-x)}).collect();
 let d=4*q*s*s;let u:Vec<_>=(0..n).map(|i|4*q*s*a[i]-p*(flux[i]-flux[(i+n-1)%n])).collect();
 let mass=a.iter().sum::<i128>();let newmass=u.iter().sum::<i128>();
 if newmass*s!=mass*d||u.iter().any(|x|x.abs()*s>m*d){return Err("exact conservation/range certificate")}
 Ok(Burgers{max_speed:rat(m,s),courant:rat(p*m,q*s),fluxes:flux.iter().map(|&x|rat(x,4*s*s)).collect(),next:u.iter().map(|&x|rat(x,d)).collect(),
 mass_before:rat(mass,s),mass_after:rat(newmass,d),entropy_before:rat(a.iter().map(|x|x*x).sum(),2*s*s),entropy_after:rat(u.iter().map(|x|x*x).sum(),2*d*d),
 total_variation_before:rat(tv(&a),s),total_variation_after:rat(tv(&u),d)})
}
#[derive(Debug,PartialEq,Eq)]pub struct Alias{pub band:usize,pub grid:i64,pub full:Vec<[i64;2]>,pub retained:Vec<[i64;2]>,pub aliased:Vec<[i64;2]>,
 pub difference:Vec<[i64;2]>,pub collision_count:usize,pub safe_padding:bool,pub alias_free:bool}
pub fn spectral_product_alias(a:&[[i64;2]],b:&[[i64;2]],grid:i64)->Res<Alias>{
 if !(1..=17).contains(&a.len())||a.len()%2!=1||b.len()!=a.len(){return Err("shape")}
 let k=(a.len()-1)/2;integer(grid,(2*k+1) as i64,64)?;
 for p in a.iter().chain(b){for &v in p{integer(v,-16,16)?;}}
 let mut full=vec![[0,0];4*k+1];
 for (i,&[x,y]) in a.iter().enumerate(){for(j,&[u,v])in b.iter().enumerate(){
     full[i+j][0]+=x*u-y*v;full[i+j][1]+=x*v+y*u;
 }}
 let retained=full[k..=3*k].to_vec();let mut aliased=retained.clone();let mut collisions=0;
 let ki=k as i64;for j in -ki..=ki{for m in -2*ki..=2*ki{if m!=j&&(m-j)%grid==0{
     let i=(j+ki) as usize;let z=full[(m+2*ki) as usize];aliased[i][0]+=z[0];aliased[i][1]+=z[1];collisions+=1;
 }}}
 let difference:Vec<_>=aliased.iter().zip(&retained).map(|(z,r)|[z[0]-r[0],z[1]-r[1]]).collect();let alias_free=difference.iter().all(|z|*z==[0,0]);
 Ok(Alias{band:k,grid,full,retained,aliased,difference,collision_count:collisions,safe_padding:grid>3*ki,alias_free})
}
#[derive(Debug)]pub struct Layer{pub epsilon:String,pub layer_start:String,pub cells_per_layer:String,pub full_cells:i64,pub samples:Vec<f64>}
pub fn boundary_layer_profile(p:i64,q:i64,n:i64)->Res<Layer>{
 integer(q,1,1024)?;integer(p,1,q)?;integer(n,2,4096)?;
 let den=-(-(q as f64)/(p as f64)).exp_m1();
 let samples=(0..=n).map(|i|if i==0{0.}else if i==n{1.}else{(-(((n-i)*q) as f64)/((n*p) as f64)).exp()*(-(-((i*q) as f64)/((n*p) as f64)).exp_m1())/den}).collect();
 Ok(Layer{epsilon:rat(p as i128,q as i128),layer_start:rat((q-p) as i128,q as i128),cells_per_layer:rat((n*p) as i128,q as i128),full_cells:n*p/q,samples})
}
#[cfg(test)] mod tests{
 use super::*;
 fn nums(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn pairs(s:&str)->Vec<[i64;2]>{nums(s).chunks_exact(2).map(|z|[z[0],z[1]]).collect()}
 fn csv(a:&[[i64;2]])->String{a.iter().flatten().map(i64::to_string).collect::<Vec<_>>().join(",")}
 fn close(x:f64,y:f64)->bool{x.is_finite()&&(x-y).abs()<=if y.abs()>=2f64.powi(-1022){3e-12*y.abs()}else{2e-320}}
 #[test]fn fixtures(){
  for line in include_str!("../tests/fixtures/conservative-spectral.txt").lines(){
   let f:Vec<_>=line.split('|').collect();
   match f[0]{
    "B"=>{let r=burgers_rusanov_step(&nums(f[1]),f[2].parse().unwrap(),f[3].parse().unwrap(),f[4].parse().unwrap()).unwrap();
     let a=[r.max_speed,r.courant,r.fluxes.join(","),r.next.join(","),r.mass_before,r.mass_after,r.entropy_before,r.entropy_after,r.total_variation_before,r.total_variation_after];
     assert_eq!(a.as_slice(),&f[5..]);}
    "A"=>{let r=spectral_product_alias(&pairs(f[1]),&pairs(f[2]),f[3].parse().unwrap()).unwrap();
     let a=[r.band.to_string(),r.grid.to_string(),csv(&r.full),csv(&r.retained),csv(&r.aliased),csv(&r.difference),r.collision_count.to_string(),u8::from(r.safe_padding).to_string(),u8::from(r.alias_free).to_string()];
     assert_eq!(a.as_slice(),&f[4..]);}
    "L"=>{let n:i64=f[3].parse().unwrap();let r=boundary_layer_profile(f[1].parse().unwrap(),f[2].parse().unwrap(),n).unwrap();
     assert_eq!(&[r.epsilon.clone(),r.layer_start.clone(),r.cells_per_layer.clone(),r.full_cells.to_string()],&f[4..8]);
     assert_eq!(r.samples.len(),n as usize+1);assert_eq!(r.samples[0],0.);assert_eq!(*r.samples.last().unwrap(),1.);
     assert!(nums(f[8]).iter().zip(f[9].split(',')).all(|(&i,v)|close(r.samples[i as usize],v.parse().unwrap())));
     assert!(r.samples.iter().all(|v|v.is_finite()&&*v>=0.&&*v<=1.)&&r.samples.windows(2).all(|z|z[0]<=z[1]));}
    _=>panic!("fixture kind"),
   }
  }
 }
 #[test]fn bounds(){
  assert!(burgers_rusanov_step(&[-8,8],1,2,8).is_err());
  assert!(burgers_rusanov_step(&[0,9],1,0,1).is_err());
  assert!(burgers_rusanov_step(&[0,i64::MIN],1,0,1).is_err());
  assert!(burgers_rusanov_step(&[0,1],0,0,1).is_err());
  assert!(spectral_product_alias(&[[17,0]],&[[1,0]],1).is_err());
  assert!(spectral_product_alias(&[[1,0],[1,0]],&[[1,0],[1,0]],3).is_err());
  assert!(boundary_layer_profile(0,1,2).is_err());assert!(boundary_layer_profile(1,1,4097).is_err());
  let a=[[0,0],[0,0],[1,0]];assert_eq!(spectral_product_alias(&a,&a,3).unwrap().aliased,[[1,0],[0,0],[0,0]]);
  assert!(spectral_product_alias(&a,&a,4).unwrap().alias_free);
 }
}
