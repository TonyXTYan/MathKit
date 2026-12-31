//! Bounded structured 2D P1 elliptic FEM; reuse pinned pivoted LU.
#[path="pivoted_factorizations.rs"] mod pivoted_factorizations;
use self::pivoted_factorizations::{solve_pivoted_lu,Lu,Matrix};
type Res<T>=Result<T,&'static str>;
fn bounded(x:f64,a:f64,b:f64)->Res<f64>{if x.is_finite()&&x>=a&&x<=b{Ok(x)}else{Err("numeric domain")}}
fn amp(x:f64)->Res<f64>{bounded(x,-1e100,1e100)?;if x!=0.&&x.abs()<1e-100{Err("amplitude under resolution")}else{Ok(x)}}
fn two(a:f64,b:f64)->[f64;2]{let s=a+b;let v=s-a;[s,(a-(s-v))+(b-v)]}
fn prod(a:f64,b:f64)->[f64;2]{let p=a*b;if a==0.||b==0.{return [0.,0.]}
 let split=|x:f64|{let c=134217729.*x;let h=c-(c-x);(h,x-h)};let(ah,al)=split(a);let(bh,bl)=split(b);[p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)]}
fn sum<I:IntoIterator<Item=f64>>(a:I)->f64{let mut e=Vec::new();for x in a{let mut q=x;let mut out=Vec::new();for v in e{let [s,l]=two(q,v);if l!=0.{out.push(l)}q=s;}if q!=0.{out.push(q)}e=out;}e.into_iter().sum()}
fn norm(a:&[f64])->f64{a.iter().map(|v|v.abs()).fold(0.,f64::max)}
fn row_norm(a:&Matrix)->f64{a.iter().map(|r|sum(r.iter().map(|x|x.abs()))).fold(0.,f64::max)}
#[derive(Debug,Clone)]pub struct Element{pub nodes:[usize;3],pub area:f64,pub gradients:[[f64;2];3],pub stiffness:[[f64;3];3]}
#[derive(Debug)]pub struct Assembly{pub nx:usize,pub ny:usize,pub lx:f64,pub ly:f64,pub nodes:Vec<[f64;2]>,pub free:Vec<usize>,pub triangles:Vec<[usize;3]>,pub local:Vec<Element>,pub k:Matrix,pub area:f64,pub source:Vec<f64>,pub load:Vec<f64>,pub local_load:Vec<[f64;3]>}
pub fn fem2d_assemble(nx:usize,ny:usize,lx:f64,ly:f64,tensor:[f64;3],source:&[f64],orientation:usize)->Res<Assembly>{
 if !(2..=10).contains(&nx)||!(2..=10).contains(&ny)||orientation>2{return Err("integer domain")}
 bounded(lx,0.25,4.)?;bounded(ly,0.25,4.)?;let [a,b,c]=tensor;for x in &tensor{bounded(*x,-8.,8.)?;}let det=sum(prod(a,c).iter().chain(prod(-b,b).iter()).copied());if a<0.125||c<0.125||det<=1e-6*a*c{return Err("SPD domain")}
 let hx=lx/nx as f64;let hy=ly/ny as f64;let area=hx*hy/2.;let n=(nx+1)*(ny+1);if source.len()!=n{return Err("vector shape")}for x in source{amp(*x)?;}
 let(mut nodes,mut free,mut triangles,mut local,mut local_load)=(vec![],vec![],vec![],vec![],vec![]);let mut k=vec![vec![0.;n];n];let mut terms=vec![vec![];n];
 for j in 0..=ny{for i in 0..=nx{nodes.push([i as f64*lx/nx as f64,j as f64*ly/ny as f64]);if i>0&&i<nx&&j>0&&j<ny{free.push(j*(nx+1)+i)}}}
 for j in 0..ny{for i in 0..nx{let p=j*(nx+1)+i;let q=p+1;let r=p+nx+1;let s=r+1;let flip=orientation==1||(orientation==2&&(i+j)%2==1);
 for ids in (if flip{[[p,q,r],[q,s,r]]}else{[[p,q,s],[p,s,r]]}).iter().copied(){
 let xy=ids.map(|v|[(v%(nx+1)) as f64,(v/(nx+1)) as f64]);let mut g=[[0.;2];3];
 for u in 0..3{g[u]=[(xy[(u+1)%3][1]-xy[(u+2)%3][1])/hx,(xy[(u+2)%3][0]-xy[(u+1)%3][0])/hy];}
 let mut ke=[[0.;3];3];for u in 0..3{for v in u+1..3{let [x,y]=g[u];let[z,w]=g[v];let value=area*sum(vec![a*x*z,b*x*w,b*y*z,c*y*w]);ke[u][v]=value;ke[v][u]=value;k[ids[u]][ids[v]]=sum(vec![k[ids[u]][ids[v]],value]);k[ids[v]][ids[u]]=k[ids[u]][ids[v]];}}
 for u in 0..3{ke[u][u]=-sum(ke[u].iter().copied());}
 let mut ll=[0.;3];for u in 0..3{let i=ids[u];let mut t=vec![];for j in ids.iter().copied(){t.extend_from_slice(&prod(if i==j{2.}else{1.},source[j]));}terms[i].extend_from_slice(&t);ll[u]=area*sum(t)/12.;}
 triangles.push(ids);local.push(Element{nodes:ids,area,gradients:g,stiffness:ke});local_load.push(ll);
 }}}
 for i in 0..n{k[i][i]=-sum(k[i].iter().copied());}
 let load=terms.into_iter().map(|v|area*sum(v)/12.).collect();
 Ok(Assembly{nx,ny,lx,ly,nodes,free,triangles,local,k,area,source:source.to_vec(),load,local_load})
}
fn action(k:&Matrix,u:&[f64])->Vec<f64>{k.iter().enumerate().map(|(i,r)|{let mut t=vec![];for(j,v)in r.iter().copied().enumerate(){if i!=j&&v!=0.{for q in two(u[j],-u[i]).iter().copied(){t.extend_from_slice(&prod(v,q));}}}sum(t)}).collect()}
fn affine(g:&Assembly,b:[f64;3])->Res<(Vec<f64>,f64)>{for v in &b{amp(*v)?;}let[a,p,q]=b;let m=p.abs().max(q.abs());let d=(g.nx*g.ny) as f64;let mut l=vec![];let mut err=0f64;
 for k in 0..g.nodes.len(){let i=k%(g.nx+1);let j=k/(g.nx+1);let mut t=vec![];t.extend_from_slice(&prod(a,d));t.extend_from_slice(&prod(p,(i*g.ny)as f64));t.extend_from_slice(&prod(q,(j*g.nx)as f64));let v=if m==0.{a}else if (i==0||i==g.nx)&&(j==0||j==g.ny){sum(vec![a,if i==0{0.}else{p},if j==0{0.}else{q}])}else{sum(t.iter().copied())/d};l.push(v);if m!=0.{err=err.max(sum(prod(v,d).iter().copied().chain(t.iter().map(|x|-x))).abs()/d/m);}}
 Ok((l,err))}
fn factor_solve(f:&Lu,b:&[f64])->Vec<f64>{let n=b.len();let mut y=vec![];for i in 0..n{let mut t=vec![b[f.permutation[i]]];for j in 0..i{t.extend_from_slice(&prod(-f.l[i][j],y[j]));}y.push(sum(t));}let mut x=vec![0.;n];for i in(0..n).rev(){let mut t=vec![y[i]];for j in i+1..n{t.extend_from_slice(&prod(-f.u[i][j],x[j]));}x[i]=sum(t)/f.u[i][i];}x}
fn condition(a:&Matrix,f:&Lu)->f64{let n=a.len();let cols=(0..n).map(|j|factor_solve(f,&(0..n).map(|i|if i==j{1.}else{0.}).collect::<Vec<_>>())).collect::<Vec<_>>();row_norm(&a.iter().map(|r|r.iter().map(|v|v/f.scale).collect()).collect())*row_norm(&(0..n).map(|i|cols.iter().map(|c|c[i]).collect()).collect())}
fn source_work(g:&Assembly,u:&[f64])->f64{let mut t=vec![];for ids in &g.triangles{for &i in ids{for &j in ids{for z in prod(g.source[i],u[j]).iter().copied(){t.extend_from_slice(&prod(if i==j{2.}else{1.},z));}}}}g.area*sum(t)/12.}
fn stiffness_energy(g:&Assembly,u:&[f64],tensor:[f64;3])->f64{let[a,b,c]=tensor;let mut t=vec![];for el in &g.local{let mut grad=[0.;2];for j in 0..2{let mut terms=vec![];for i in 0..3{for v in two(u[el.nodes[i]],-u[el.nodes[0]]).iter().copied(){terms.extend_from_slice(&prod(v,el.gradients[i][j]));}}grad[j]=sum(terms);}let[x,y]=grad;for &(m,p,q) in &[(a,x,x),(2.*b,x,y),(c,y,y)]{for z in prod(p,q).iter().copied(){t.extend_from_slice(&prod(m,z));}}}0.5*g.area*sum(t)}
#[derive(Debug)]pub struct Solution{pub assembly:Assembly,pub values:Vec<f64>,pub affine_lift:Vec<f64>,pub correction:Vec<f64>,pub residual:Vec<f64>,pub residual_infinity:f64,pub normalized_residual:f64,pub correction_residual:f64,pub condition_estimate:f64,pub condition_indicator:f64,pub affine_visibility:f64,pub correction_visibility:f64,pub energy:f64,pub elastic_energy:f64,pub external_work:f64,pub variation_energy:f64,pub work:f64,pub energy_gap_prediction:f64,pub parent_backward_error:f64}
pub fn fem2d_solve(nx:usize,ny:usize,lx:f64,ly:f64,tensor:[f64;3],source:&[f64],boundary:[f64;3],orientation:usize)->Res<Solution>{
 let g=fem2d_assemble(nx,ny,lx,ly,tensor,source,orientation)?;let(l,av)=affine(&g,boundary)?;if av>1e-6{return Err("affine variation under resolution")}
 let a:Matrix=g.free.iter().map(|i|g.free.iter().map(|j|g.k[*i][*j]).collect()).collect();let rhs=g.free.iter().map(|i|g.load[*i]).collect::<Vec<_>>();let s=if norm(&rhs)==0.{1.}else{norm(&rhs)};let sol=solve_pivoted_lu(&a,&rhs.iter().map(|v|v/s).collect::<Vec<_>>(),None)?;let ce=condition(&a,&sol.factor);let ci=64.*g.free.len() as f64*f64::EPSILON*ce;if !(ci<=1e-3){return Err("conditioning unresolved")}
 let mut correction=vec![0.;g.nodes.len()];for (&i,&v) in g.free.iter().zip(&sol.diagnostics.coefficients){correction[i]=v*s;}let values=l.iter().zip(&correction).map(|(&v,&w)|sum(vec![v,w])).collect::<Vec<_>>();let cn=norm(&correction);let cv=if cn==0.{0.}else{norm(&values.iter().zip(&l).zip(&correction).map(|((&v,&w),&c)|sum(vec![v,-w,-c])).collect::<Vec<_>>())/cn};if cv>1e-6{return Err("correction under resolution")}
 let residual=action(&g.k,&values).iter().zip(&g.load).map(|(&v,&w)|sum(vec![v,-w])).collect::<Vec<_>>();let cr=action(&g.k,&correction).iter().zip(&g.load).map(|(&v,&w)|sum(vec![v,-w])).collect::<Vec<_>>();let ri=norm(&g.free.iter().map(|i|residual[*i]).collect::<Vec<_>>());let cri=norm(&g.free.iter().map(|i|cr[*i]).collect::<Vec<_>>());let scale=row_norm(&g.k)*norm(&values.iter().map(|v|sum(vec![*v,-values[0]])).collect::<Vec<_>>())+norm(&g.load);let nr=if scale==0.{0.}else{ri/scale};let cs=row_norm(&a)*cn+norm(&rhs);let cresi=if cs==0.{0.}else{cri/cs};if !(nr<=1e-7&&cresi<=64.*g.free.len()as f64*f64::EPSILON){return Err("weak residual unresolved")}
 let elastic=stiffness_energy(&g,&values,tensor);let external=source_work(&g,&values);let variation=stiffness_energy(&g,&correction,tensor);let work=source_work(&g,&correction);
 Ok(Solution{assembly:g,values,affine_lift:l,correction,residual,residual_infinity:ri,normalized_residual:nr,correction_residual:cresi,condition_estimate:ce,condition_indicator:ci,affine_visibility:av,correction_visibility:cv,energy:sum(vec![elastic,-external]),elastic_energy:elastic,external_work:external,variation_energy:variation,work,energy_gap_prediction:variation,parent_backward_error:sol.diagnostics.backward_error.unwrap()})
}
#[cfg(test)]mod tests{use super::*;#[test]fn constant_patch(){for d in 0..3{let s=fem2d_solve(2,2,1.,1.,[1.,0.,1.],&[1.;9],[0.;3],d).unwrap();assert!((s.values[4]-if d==2{1./12.}else{1./16.}).abs()<1e-15);}let s=fem2d_solve(2,2,1.,1.,[1.,0.,1.],&[-8.,8.,-8.,0.,0.,0.,0.,0.,0.],[1e100,0.,0.],0).unwrap();assert_eq!(s.energy,0.);}}
#[cfg(test)]mod reference_tests{
 use super::*;use std::convert::TryInto;
 fn arr(s:&str)->Vec<f64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn near(a:&[f64],b:&[f64],s:f64){assert_eq!(a.len(),b.len());let er=norm(&a.iter().zip(b).map(|(v,w)|v-w).collect::<Vec<_>>());assert!(er<=5e-10*s.max(1e-200),"error {} scale {}",er,s);}
 #[test]fn references(){let mut count=0;for e in std::fs::read_dir("tests/fixtures").unwrap(){let p=e.unwrap().path();if !p.file_name().unwrap().to_string_lossy().starts_with("fem2d-"){continue}
 for line in std::fs::read_to_string(p).unwrap().lines(){let q=line.split('|').collect::<Vec<_>>();let nx=q[0].parse().unwrap();let ny=q[1].parse().unwrap();let lx=q[2].parse().unwrap();let ly=q[3].parse().unwrap();let d=q[4].parse().unwrap();let t=arr(q[5]).try_into().unwrap();let src=arr(q[6]);let bc=arr(q[7]).try_into().unwrap();let b=arr(q[8]);let u=arr(q[9]);let w=arr(q[10]);let r=arr(q[11]);let diag=arr(q[12]);let k0=arr(q[13]);let b0=arr(q[14]);let en=arr(q[15]);let z=fem2d_solve(nx,ny,lx,ly,t,&src,bc,d).unwrap();count+=1;
 near(&z.assembly.load,&b,norm(&b));near(&z.values,&u,norm(&u));near(&z.correction,&w,norm(&w));near(&z.residual,&r,norm(&r).max(norm(&b)).max(norm(&u)));near(&z.assembly.k.iter().enumerate().map(|(i,r)|r[i]).collect::<Vec<_>>(),&diag,norm(&diag));near(&z.assembly.local[0].stiffness.iter().flatten().copied().collect::<Vec<_>>(),&k0,norm(&k0));near(&z.assembly.local_load[0],&b0,norm(&b0).max(norm(&b)));near(&[z.energy,z.elastic_energy,z.external_work,z.variation_energy,z.work],&en,norm(&en));assert_eq!(z.energy_gap_prediction,z.variation_energy);
 }}assert_eq!(count,72);}
 #[test]fn guards_refinement(){let q=fem2d_solve(2,3,1.,2.,[1.,0.,1.],&[0.;12],[1e99,0.,0.],0).unwrap();assert_eq!(q.values,vec![1e99;12]);assert_eq!(q.energy,0.);for d in 0..3{let mut last=f64::INFINITY;for n in [2,4,6,8,10].iter().copied(){let ex=(0..(n+1)*(n+1)).map(|k|(std::f64::consts::PI*(k%(n+1))as f64/n as f64).sin()*(std::f64::consts::PI*(k/(n+1))as f64/n as f64).sin()).collect::<Vec<_>>();let z=fem2d_solve(n,n,1.,1.,[1.,0.,1.],&ex.iter().map(|x|2.*std::f64::consts::PI.powi(2)*x).collect::<Vec<_>>(),[0.;3],d).unwrap();let er=norm(&z.values.iter().zip(&ex).map(|(v,w)|v-w).collect::<Vec<_>>());assert!(er<last);last=er;}assert!(last<0.06);}
 assert!(fem2d_assemble(2,2,1.,1.,[1.,1.,1.],&[1.;9],0).is_err());assert!(fem2d_assemble(usize::MAX,2,1.,1.,[1.,0.,1.],&[],0).is_err());assert!(fem2d_solve(2,2,1.,1.,[1.,0.,1.],&[1.;9],[1e100,0.,0.],0).is_err());}
}
