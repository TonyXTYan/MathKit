// Real sparse iterative depth, explicit #115 topology reuse.
import {canonicalCsr} from './csr-spectral.js';
const MIN=1e-100,MAX=1e100,NORMAL=2**-1022,PRODUCT_MIN=2**-900,EPS=Number.EPSILON;
function real(x){if(!Number.isFinite(x)||Math.abs(x)>MAX||(x!==0&&Math.abs(x)<MIN))throw new RangeError('Bounded real required');return x===0?0:x;}
function count(x,l,h){if(!Number.isSafeInteger(x)||x<l||x>h)throw new RangeError('Bounded integer required');return x;}
function vector(x,n){if(!Array.isArray(x)||x.length!==n)throw new RangeError('Invalid vector shape');return Array.from(x,real);}
export function canonicalRealCsr(a){
 if(!a||!Array.isArray(a.values)||a.values.length>4096)throw new RangeError('Expected bounded real CSR');
 const values=Array.from(a.values,real);if(values.some(x=>x===0))throw new RangeError('Explicit zero CSR entry');
 const pattern=canonicalCsr({rows:a.rows,cols:a.cols,rowPtr:a.rowPtr,columns:a.columns,values:values.map(()=>1)});
 return {...pattern,values};
}
function sum(xs){let s=0,c=0;for(const x of xs){const t=s+x;c+=Math.abs(s)>=Math.abs(x)?(s-t)+x:(x-t)+s;s=t;}return s+c;}
function pair(a,b){
 if(a===0||b===0)return [0,0];
 const p=a*b;if(!Number.isFinite(p)||Math.abs(p)<PRODUCT_MIN)throw new RangeError('Unresolved product expansion');
 const split=x=>{const z=134217729*x,h=z-(z-x);return [h,x-h];};
 const [ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];
}
function acc(base,pairs){
 const partials=[];
 function add(v){let j=0;for(let y of partials){if(Math.abs(v)<Math.abs(y))[v,y]=[y,v];const h=v+y,l=y-(h-v);if(l!==0)partials[j++]=l;v=h;}partials.length=j;partials.push(v);}
 add(base);
 for(const [a,b] of pairs){const [p,e]=pair(a,b);add(p);add(e);}
 const x=sum(partials);if(!Number.isFinite(x))throw new RangeError('Unresolved accumulation');return x===0?0:x;
}
const norm=x=>Math.hypot(...x),maxabs=x=>Math.max(0,...x.map(Math.abs));
const dot=(x,y)=>acc(0,x.map((a,i)=>[a,y[i]]));
function row(m,i,x,base=0,sign=1,off=false){
 const terms=[];for(let k=m.rowPtr[i];k<m.rowPtr[i+1];k++)if(!off||m.columns[k]!==i)terms.push([sign*m.values[k],x[m.columns[k]]]);
 return acc(base,terms);
}
function matvec(m,x){return Array.from({length:m.rows},(_,i)=>row(m,i,x));}
function residual(m,b,x){return b.map((v,i)=>row(m,i,x,v,-1));}
export function csrMatvecReal(input,x){const m=canonicalRealCsr(input);return matvec(m,vector(x,m.cols));}
function scale(x){const a=maxabs(x);return a===0?1:2**Math.floor(Math.log2(a));}
function checked(x,cap=1e100){if(!Number.isFinite(x)||Math.abs(x)>cap||(x!==0&&Math.abs(x)<NORMAL))throw new RangeError('Unresolved iterate');return x;}
function divided(a,b){if(b===0)throw new RangeError('Singular division');const x=a/b;if(a!==0&&x===0)throw new RangeError('Underflow');return checked(x);}
function prepare(input,rhs,tolerance,maxIterations,diagonal){
 const m=canonicalRealCsr(input);if(m.rows!==m.cols)throw new RangeError('Expected square CSR');
 const b=vector(rhs,m.cols);count(maxIterations,0,256);if(!Number.isFinite(tolerance)||tolerance<1e-12||tolerance>1)throw new RangeError('Tolerance must be in [1e-12,1]');
 const as=scale(m.values),bs=scale(b),a={...m,values:m.values.map(v=>v/as)},bn=b.map(v=>v/bs);
 const diag=Array(m.rows).fill(0);let anorm=0;
 for(let i=0;i<m.rows;i++){
   let s=0;for(let k=m.rowPtr[i];k<m.rowPtr[i+1];k++){s+=Math.abs(m.values[k]);if(m.columns[k]===i)diag[i]=a.values[k];}anorm=Math.max(anorm,s);
 }
 if(diagonal&&diag.some(d=>Math.abs(d)<1e-12))throw new RangeError('Unresolved diagonal preconditioner/stationary pivot');
 return {m,b,a,bn,as,bs,factor:bs/as,diag,anorm,bnorm:norm(b),bnormN:norm(bn),bmax:maxabs(b),tolerance,maxIterations};
}
function state(p){
 let x=Array(p.m.cols).fill(0),z=x.slice(),r=p.b.slice(),matvecs=0;
 const trace=[{residual:p.bnorm,relativeResidual:p.bnorm===0?0:1,backwardError:p.bnorm===0?0:1,estimatedRelativeResidual:p.bnorm===0?0:1,cycle:0,inner:0}];
 function commit(candidate,estimated,cycle,inner){
   const next=candidate.map(v=>{checked(v);const w=v*p.factor;if(v!==0&&w===0)throw new RangeError('Underflow physical iterate');return checked(w,1e200);});
   matvecs++;const nr=residual(p.m,p.b,next),rn=norm(nr),relative=rn/p.bnorm,den=p.anorm*maxabs(next)+p.bmax,backward=den===0?0:maxabs(nr)/den;
   if(!Number.isFinite(relative)||!Number.isFinite(backward))throw new RangeError('Unresolved residual');
   x=next;z=candidate.slice();r=nr;trace.push({residual:rn,relativeResidual:relative,backwardError:backward,estimatedRelativeResidual:estimated,cycle,inner});
   return relative<=p.tolerance*(1-64*EPS);
 }
 return {get x(){return x;},get z(){return z;},get r(){return r;},trace,get matvecs(){return matvecs;},mv(){matvecs++;},commit,
   done(status,iterations,restarts,arnoldi=null){return {status,iterations,restarts,solution:x,residualVector:r,matvecs,trace,arnoldi};}};
}
function normalizedResidual(s,p){return s.r.map(v=>{const y=v/p.bs;if(v!==0&&y===0)throw new RangeError('Underflow residual scaling');return checked(y);});}
function triangular(R,g,j){
 const y=Array(j+1).fill(0);
 for(let i=j;i>=0;i--){const rowScale=Math.max(...Array.from({length:j-i+1},(_,k)=>Math.abs(R[i+k][i])));
   if(!(Math.abs(R[i][i])>64*EPS*rowScale))return null;
   y[i]=divided(acc(g[i],Array.from({length:j-i},(_,k)=>[-R[i+k+1][i],y[i+k+1]])),R[i][i]);
 }
 return y;
}
export function csrGmres(input,rhs,restart=20,maxIterations=128,tolerance=1e-8,preconditioner='none'){
 if(!['none','diagonal'].includes(preconditioner))throw new RangeError('Unknown preconditioner');
 const p=prepare(input,rhs,tolerance,maxIterations,preconditioner==='diagonal'),n=p.m.rows;
 count(restart,1,32);restart=Math.min(restart,n);const s=state(p);let iterations=0,restarts=0,arnoldi=null;
 if(p.bnorm===0||tolerance===1)return s.done('converged',0,0);
 try{
  while(iterations<maxIterations){
   const r=normalizedResidual(s,p),beta=norm(r);if(!(beta>0))return s.done('breakdown',iterations,restarts,arnoldi);
   const base=s.z.slice(),V=[r.map(x=>x/beta)],Z=[],H=[],R=[],cs=[],sn=[],g=[beta];
   const cycle=restarts+1;arnoldi={basis:V,preconditionedBasis:Z,hessenberg:H};
   for(let j=0;j<restart&&iterations<maxIterations;j++){
    iterations++;const z=V[j].map((v,i)=>preconditioner==='diagonal'?divided(v,p.diag[i]):v);Z.push(z);
    s.mv();let w=matvec(p.a,z);const w0=norm(w),h=Array(j+2).fill(0);
    for(let pass=0;pass<2;pass++)for(let i=0;i<=j;i++){const d=dot(V[i],w);h[i]=acc(h[i],[[1,d]]);w=w.map((v,k)=>acc(v,[[-d,V[i][k]]]));}
    h[j+1]=norm(w);H.push(h.slice());
    const happy=h[j+1]<=64*EPS*n*w0;
    if(!happy)V.push(w.map(v=>v/h[j+1]));
    const col=h.slice();
    for(let i=0;i<j;i++){const a=col[i],b=col[i+1];col[i]=acc(0,[[cs[i],a],[sn[i],b]]);col[i+1]=acc(0,[[-sn[i],a],[cs[i],b]]);}
    const rho=Math.hypot(col[j],col[j+1]);
    if(!(rho>64*EPS*w0))return s.done('breakdown',iterations,restarts,arnoldi);
    const c=col[j]/rho,ss=col[j+1]/rho;cs.push(c);sn.push(ss);col[j]=rho;col[j+1]=0;R.push(col);
    const old=g[j];g[j]=acc(0,[[c,old]]);g[j+1]=acc(0,[[-ss,old]]);
    const y=triangular(R,g,j);if(y===null)return s.done('breakdown',iterations,restarts,arnoldi);
    const candidate=base.map((v,k)=>acc(v,y.map((a,i)=>[a,Z[i][k]])));
    if(s.commit(candidate,Math.abs(g[j+1])/p.bnormN,cycle,j+1))return s.done('converged',iterations,restarts,arnoldi);
    if(happy)return s.done('breakdown',iterations,restarts,arnoldi);
   }
   if(iterations<maxIterations)restarts++;
  }
  return s.done('iterationLimit',iterations,restarts,arnoldi);
 }catch(e){if(e instanceof RangeError)return s.done('numericalBreakdown',iterations,restarts,arnoldi);throw e;}
}
export function csrStationary(input,rhs,method='jacobi',maxIterations=128,tolerance=1e-8){
 if(!['jacobi','gauss-seidel'].includes(method))throw new RangeError('Unknown stationary method');
 const p=prepare(input,rhs,tolerance,maxIterations,true),s=state(p);let iterations=0;
 if(p.bnorm===0||tolerance===1)return s.done('converged',0,0);
 try{
  while(iterations<maxIterations){iterations++;const next=s.z.slice();
   for(let i=0;i<next.length;i++)next[i]=divided(row(p.a,i,method==='jacobi'?s.z:next,p.bn[i],-1,true),p.diag[i]);
   if(s.commit(next,null,1,iterations))return s.done('converged',iterations,0);
  }
  return s.done('iterationLimit',iterations,0);
 }catch(e){if(e instanceof RangeError)return s.done('numericalBreakdown',iterations,0);throw e;}
}
