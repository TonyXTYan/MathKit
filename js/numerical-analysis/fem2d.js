// Bounded structured triangular P1 elliptic finite elements. Explicit #142 LU reuse.
import {solvePivotedLU} from '../linear-algebra/pivoted-factorizations.js';
const EPS=Number.EPSILON;
function bounded(x,a,b){if(!Number.isFinite(x)||x<a||x>b)throw new RangeError('numeric domain');return x;}
function integer(x,a,b){if(!Number.isInteger(x))throw new RangeError('integer domain');return bounded(x,a,b);}
function amp(x){x=bounded(x,-1e100,1e100);if(x!==0&&Math.abs(x)<1e-100)throw new RangeError('amplitude under resolution');return x;}
function vec(a,n,check){if(!Array.isArray(a)||a.length!==n)throw new RangeError('vector shape');return Array.from(a,check);}
function two(a,b){const s=a+b,v=s-a;return [s,(a-(s-v))+(b-v)];}
function prod(a,b){const p=a*b;if(!Number.isFinite(p))throw new RangeError('arithmetic');if(a===0||b===0)return [0,0];const split=x=>{const c=134217729*x,h=c-(c-x);return [h,x-h];};const[ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];}
function sum(a){let e=[];for(const x of a){let q=x,out=[];for(const v of e){const[t,l]=two(q,v);if(l!==0)out.push(l);q=t;}if(q!==0)out.push(q);e=out;}return e.reduce((s,x)=>s+x,0);}
function dot(a,b){return sum(a.flatMap((v,i)=>prod(v,b[i])));}
function norm(a){return Math.max(...a.map(Math.abs));}
function geo(nx,ny,Lx,Ly,tensor,orientation){
 nx=integer(nx,2,10);ny=integer(ny,2,10);Lx=bounded(Lx,.25,4);Ly=bounded(Ly,.25,4);orientation=integer(orientation,0,2);
 const [a,b,c]=vec(tensor,3,x=>bounded(x,-8,8));if(a<.125||c<.125||sum([...prod(a,c),...prod(-b,b)])<=1e-6*a*c)throw new RangeError('SPD domain');
 const hx=Lx/nx,hy=Ly/ny,area=hx*hy/2,n=(nx+1)*(ny+1),nodes=[],free=[],triangles=[],ix=(i,j)=>j*(nx+1)+i;
 for(let j=0;j<=ny;j++)for(let i=0;i<=nx;i++){nodes.push([i*Lx/nx,j*Ly/ny]);if(i>0&&i<nx&&j>0&&j<ny)free.push(ix(i,j));}
 let K=Array.from({length:n},()=>Array(n).fill(0)),local=[];
 for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
  const p=ix(i,j),q=p+1,r=p+nx+1,s=r+1,flip=orientation===1||(orientation===2&&(i+j)%2===1);
  for(const ids of (flip?[[p,q,r],[q,s,r]]:[[p,q,s],[p,s,r]])){
   const xy=ids.map(k=>[k%(nx+1),Math.floor(k/(nx+1))]),g=xy.map((_,k)=>[(xy[(k+1)%3][1]-xy[(k+2)%3][1])/hx,(xy[(k+2)%3][0]-xy[(k+1)%3][0])/hy]);
   const ke=Array.from({length:3},()=>Array(3).fill(0));
   for(let u=0;u<3;u++)for(let v=u+1;v<3;v++){
    const [x,y]=g[u],[z,w]=g[v],val=area*sum([a*x*z,b*x*w,b*y*z,c*y*w]);ke[u][v]=ke[v][u]=val;
    K[ids[u]][ids[v]]=K[ids[v]][ids[u]]=sum([K[ids[u]][ids[v]],val]);
   }
   for(let u=0;u<3;u++)ke[u][u]=-sum(ke[u]);
   triangles.push(ids);local.push({nodes:ids,area,gradients:g,stiffness:ke});
  }
 }
 for(let i=0;i<n;i++)K[i][i]=-sum(K[i]);
 return {nx,ny,Lx,Ly,n,nodes,free,triangles,local,K,area};
}
export function fem2dAssemble(nx,ny,Lx,Ly,tensor,source,orientation=0){
 const g=geo(nx,ny,Lx,Ly,tensor,orientation),f=vec(source,g.n,amp),terms=Array.from({length:g.n},()=>[]);
 const localLoad=g.triangles.map(ids=>ids.map(i=>{const t=ids.flatMap(j=>prod(i===j?2:1,f[j]));terms[i].push(...t);return g.area*sum(t)/12;}));
 return {...g,source:f,load:terms.map(t=>g.area*sum(t)/12),localLoad};
}
function action(K,u){return K.map((r,i)=>sum(r.flatMap((v,j)=>j===i||v===0?[]:two(u[j],-u[i]).flatMap(q=>prod(v,q)))));}
function affine(g,b){const [a,p,q]=vec(b,3,amp),m=Math.max(Math.abs(p),Math.abs(q)),l=[],err=[];
 for(let k=0;k<g.n;k++){const i=k%(g.nx+1),j=Math.floor(k/(g.nx+1)),d=g.nx*g.ny,t=[...prod(a,d),...prod(p,i*g.ny),...prod(q,j*g.nx)],v=m===0?a:(i===0||i===g.nx)&&(j===0||j===g.ny)?sum([a,i===0?0:p,j===0?0:q]):sum(t)/d;l.push(v);err.push(m===0?0:Math.abs(sum([...prod(v,d),...t.map(x=>-x)]))/d/m);}
 return {l,visibility:norm(err)};
}
function factorSolve(f,b){const n=b.length,y=[];for(let i=0;i<n;i++)y.push(sum([b[f.permutation[i]],...f.L[i].slice(0,i).flatMap((v,j)=>prod(-v,y[j]))]));let x=Array(n).fill(0);for(let i=n-1;i>=0;i--)x[i]=sum([y[i],...f.U[i].slice(i+1).flatMap((v,j)=>prod(-v,x[i+1+j]))])/f.U[i][i];return x;}
function rowNorm(A){return Math.max(...A.map(r=>sum(r.map(Math.abs))));}
function condition(A,f){const n=A.length,cols=Array.from({length:n},(_,j)=>factorSolve(f,Array.from({length:n},(_,i)=>+(i===j))));return rowNorm(A.map(r=>r.map(v=>v/f.scale)))*rowNorm(A.map((_,i)=>cols.map(c=>c[i])));}
function sourceWork(g,u){
 const t=[];for(const ids of g.triangles)for(const i of ids)for(const j of ids)for(const p of prod(g.source[i],u[j]))t.push(...prod(i===j?2:1,p));
 return g.area*sum(t)/12;
}
function stiffnessEnergy(g,u,tensor){
 const [a,b,c]=tensor,t=[];
 for(const el of g.local){const ds=el.nodes.map(i=>two(u[i],-u[el.nodes[0]])),x=sum(ds.flatMap((d,i)=>d.flatMap(v=>prod(v,el.gradients[i][0])))),y=sum(ds.flatMap((d,i)=>d.flatMap(v=>prod(v,el.gradients[i][1]))));
 for(const [m,p,q] of [[a,x,x],[2*b,x,y],[c,y,y]])for(const z of prod(p,q))t.push(...prod(m,z));
 }
 return .5*g.area*sum(t);
}
function failure(reason){return {resolved:false,reason};}
export function fem2dSolve(nx,ny,Lx,Ly,tensor,source,boundary=[0,0,0],orientation=0){
 const g=fem2dAssemble(nx,ny,Lx,Ly,tensor,source,orientation),{K,free,load}=g,aff=affine(g,boundary);if(aff.visibility>1e-6)return failure('affine variation under resolution');
 const A=free.map(i=>free.map(j=>K[i][j])),rhs=free.map(i=>load[i]),s=norm(rhs)||1;let sol;
 try{sol=solvePivotedLU(A,rhs.map(v=>v/s));}catch(e){if(e instanceof RangeError)return failure('LU unresolved: '+e.message);throw e;}
 const conditionEstimate=condition(A,sol.factor),conditionIndicator=64*free.length*EPS*conditionEstimate;if(!(conditionIndicator<=1e-3))return failure('conditioning unresolved');
 const correction=Array(g.n).fill(0);free.forEach((i,k)=>correction[i]=sol.coefficients[k]*s);const values=aff.l.map((v,i)=>sum([v,correction[i]])),cn=norm(correction);
 const correctionVisibility=cn===0?0:norm(values.map((v,i)=>sum([v,-aff.l[i],-correction[i]])))/cn;if(correctionVisibility>1e-6)return failure('correction under resolution');
 const residual=action(K,values).map((v,i)=>sum([v,-load[i]])),cr=action(K,correction).map((v,i)=>sum([v,-load[i]])),residualInfinity=norm(free.map(i=>residual[i])),correctionResidualInfinity=norm(free.map(i=>cr[i]));
 const scale=rowNorm(K)*(norm(values.map(v=>sum([v,-values[0]]))))+norm(load),normalizedResidual=scale===0?0:residualInfinity/scale,correctionScale=rowNorm(A)*cn+norm(rhs),correctionResidual=correctionScale===0?0:correctionResidualInfinity/correctionScale;
 if(!(normalizedResidual<=1e-7&&correctionResidual<=64*free.length*EPS))return failure('weak residual unresolved');
 const elasticEnergy=stiffnessEnergy(g,values,tensor),externalWork=sourceWork(g,values),energy=sum([elasticEnergy,-externalWork]);
 const variationEnergy=stiffnessEnergy(g,correction,tensor),work=sourceWork(g,correction),energyGapPrediction=variationEnergy;
 return {...g,resolved:true,values,affineLift:aff.l,correction,residual,residualInfinity,normalizedResidual,correctionResidual,conditionEstimate,conditionIndicator,affineVisibility:aff.visibility,correctionVisibility,energy,elasticEnergy,externalWork,variationEnergy,work,energyGapPrediction,parentBackwardError:sol.backwardError};
}
