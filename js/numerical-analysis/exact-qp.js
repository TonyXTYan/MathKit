// Exact small strictly convex box/simplex quadratic programs. Explicit #101 RREF.
import {exactLinearSystem} from '../linear-algebra/exact.js';
const integer=(x,a,b)=>{if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded integer');return x;};
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw new RangeError('zero denominator');if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
const add=([a,b],[c,d])=>q(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>q(a*c,b*d),sum=xs=>xs.reduce(add,q(0)),cmp=([a,b],[c,d])=>a*d<c*b?-1:a*d>c*b?1:0,eq=(a,b)=>cmp(a,b)===0,sgn=([a])=>a<0n?-1:a>0n?1:0,text=([a,b])=>b===1n?String(a):a+'/'+b;
function parse(s){if(typeof s!=='string'||s.length>36||!/^[-]?(0|[1-9][0-9]*)(\/[1-9][0-9]*)?$/.test(s))throw new RangeError('canonical rational string');const p=s.split('/');const a=BigInt(p[0]),b=p.length===1?1n:BigInt(p[1]);if(a>10n**13n||a<-(10n**13n)||b>10n**9n)throw new RangeError('rational candidate capacity');const z=q(a,b);if(text(z)!==s)throw new RangeError('canonical rational string');return z;}
function vector(x,n,a,b){if(!Array.isArray(x)||x.length!==n)throw new RangeError('vector shape');return Array.from(x,v=>integer(v,a,b));}
function problem(Q,b){
 if(!Array.isArray(Q))throw new RangeError('matrix shape');const n=integer(Q.length,1,5),A=Array.from(Q,r=>vector(r,n,-16,16)),B=vector(b,n,-64,64);
 if(A.some((r,i)=>r.some((x,j)=>x!==A[j][i])))throw new RangeError('symmetric matrix required');
 const margin=Math.min(...A.map((r,i)=>r[i]-r.reduce((s,x,j)=>s+(i===j?0:Math.abs(x)),0)));
 if(margin<=0)throw new RangeError('strict positive Gershgorin margin required');
 return {n,A,B,margin};
}
function bounds(p,lo,hi){lo=vector(lo,p.n,-8,8);hi=vector(hi,p.n,-8,8);return {lo,hi,bad:lo.findIndex((x,i)=>x>hi[i])};}
function unique(A,b){
 if(A.length===0)return [];
 const r=exactLinearSystem(A,b);if(r.rank!==A.length||r.particular===null||r.kernel.length)throw new Error('unique KKT system expected');return r.particular.map(parse);
}
function gradient(p,x){return p.A.map((r,i)=>add(q(p.B[i]),sum(r.map((a,j)=>mul(q(a),x[j])))));}
function energies(p,x,g){
 const linear=sum(x.map((v,i)=>mul(q(p.B[i]),v))),quad=mul(q(1,2),sum(x.map((v,i)=>mul(v,sub(g[i],q(p.B[i]))))));
 return {objective:text(add(quad,linear)),quadraticEnergy:text(quad),linearEnergy:text(linear)};
}
function candidate(x,n){
 if(!Array.isArray(x)||x.length!==n)throw new RangeError('candidate shape');const v=Array.from(x,parse);
 if(v.some(z=>cmp(z,q(-64))<0||cmp(z,q(64))>0))throw new RangeError('candidate magnitude capacity');
 capacity(v);return v;
}
function capacity(v){let L=1n;for(const [,d] of v){L=L*d/gcd(L,d);if(L>10n**9n)throw new RangeError('common rational denominator capacity');}}
function boxCheck(p,lo,hi,x){
 const g=gradient(p,x),L=[],U=[],state=[];let feasible=true,stationary=true;
 for(let i=0;i<p.n;i++){
  const l=q(lo[i]),h=q(hi[i]),atL=eq(x[i],l),atU=eq(x[i],h);if(cmp(x[i],l)<0||cmp(x[i],h)>0)feasible=false;
  state.push(atL&&atU?'fixed':atL?'lower':atU?'upper':'free');
  const gl=atL&&sgn(g[i])>0?g[i]:q(0),gu=atU&&sgn(g[i])<0?neg(g[i]):q(0);L.push(gl);U.push(gu);
  if(!eq(add(sub(g[i],gl),gu),q(0))||!eq(mul(gl,sub(x[i],l)),q(0))||!eq(mul(gu,sub(h,x[i])),q(0)))stationary=false;
 }
 return {certificateValid:feasible&&stationary,feasible,stationary,convexityMargin:p.margin,x:x.map(text),gradient:g.map(text),lowerMultipliers:L.map(text),upperMultipliers:U.map(text),activeState:state,...energies(p,x,g)};
}
function simplexCheck(p,mass,x,lambda){
 const g=gradient(p,x),feasible=mass>=0&&x.every(v=>sgn(v)>=0)&&eq(sum(x),q(mass));
 if(lambda===undefined){
  const k=x.findIndex(v=>sgn(v)>0);
  lambda=k>=0?neg(g[k]):neg(g.reduce((a,b)=>cmp(a,b)<=0?a:b));
 }
 const mu=g.map(v=>add(v,lambda)),stationary=mu.every((v,i)=>sgn(v)>=0&&eq(mul(v,x[i]),q(0)));
 return {certificateValid:feasible&&stationary,feasible,stationary,convexityMargin:p.margin,x:x.map(text),gradient:g.map(text),lambda:text(lambda),nonnegativeMultipliers:mu.map(text),activeState:x.map(v=>sgn(v)===0?'zero':sgn(v)>0?'positive':'negative'),...energies(p,x,g)};
}
export function boxQuadraticCertificate(Q,b,lo,hi,x){
 const p=problem(Q,b),B=bounds(p,lo,hi);return boxCheck(p,B.lo,B.hi,candidate(x,p.n));
}
export function simplexQuadraticCertificate(Q,b,mass,x,lambda){
 const p=problem(Q,b);mass=integer(mass,-16,16);const v=candidate(x,p.n),l=lambda===undefined?undefined:parse(lambda);if(l!==undefined){if(cmp(l,q(-10000))<0||cmp(l,q(10000))>0)throw new RangeError('lambda magnitude capacity');capacity([...v,l]);}return simplexCheck(p,mass,v,l);
}
export function boxQuadraticProgram(Q,b,lo,hi){
 const p=problem(Q,b),B=bounds(p,lo,hi);lo=B.lo;hi=B.hi;
 if(B.bad>=0)return {status:'infeasible',reason:'lower exceeds upper',index:B.bad,convexityMargin:p.margin,certificateValid:true};
 const movable=lo.map((l,i)=>l<hi[i]?i:-1).filter(i=>i>=0);let patternsChecked=0,systemsSolved=0;
 for(let code=0;code<3**movable.length;code++){
  let word=code;const state=lo.map(()=> 'fixed'),fixed=lo.slice(),free=[];
  for(const i of movable){const digit=word%3;word=Math.floor(word/3);state[i]=['free','lower','upper'][digit];if(digit===0)free.push(i);else if(digit===2)fixed[i]=hi[i];}
  patternsChecked++;
  const x=fixed.map(v=>q(v));
  if(free.length){
   const A=free.map(i=>free.map(j=>p.A[i][j])),rhs=free.map(i=>-p.B[i]-fixed.reduce((s,v,j)=>s+(state[j]==='free'?0:p.A[i][j]*v),0));
   const v=unique(A,rhs);systemsSolved++;free.forEach((i,k)=>x[i]=v[k]);
  }
  const c=boxCheck(p,lo,hi,x);if(c.certificateValid)return {status:'optimal',patternsChecked,systemsSolved,searchPattern:state,...c};
 }
 throw new Error('no KKT candidate in feasible strict convex box');
}
export function simplexQuadraticProgram(Q,b,mass){
 const p=problem(Q,b);mass=integer(mass,-16,16);
 if(mass<0)return {status:'infeasible',reason:'negative simplex mass',convexityMargin:p.margin,certificateValid:true};
 if(mass===0){const c=simplexCheck(p,mass,Array.from({length:p.n},()=>q(0)));if(!c.certificateValid)throw new Error('zero mass certificate');return {status:'optimal',patternsChecked:1,systemsSolved:0,searchSupport:[],...c};}
 let patternsChecked=0,systemsSolved=0;
 for(let mask=1;mask<2**p.n;mask++){
  const free=Array.from({length:p.n},(_,i)=>i).filter(i=>mask&(1<<i));patternsChecked++;
  const A=free.map(i=>[...free.map(j=>p.A[i][j]),1]);A.push([...free.map(()=>1),0]);const rhs=[...free.map(i=>-p.B[i]),mass],v=unique(A,rhs);systemsSolved++;
  const x=Array.from({length:p.n},()=>q(0));free.forEach((i,k)=>x[i]=v[k]);
  const c=simplexCheck(p,mass,x,v[v.length-1]);if(c.certificateValid)return {status:'optimal',patternsChecked,systemsSolved,searchSupport:free,...c};
 }
 throw new Error('no KKT candidate in feasible strict convex simplex');
}
