// Bounded exact scalar finite-horizon LQR. Cost includes a factor 1/2.
// Reuse the checked integer SPD conditioning solve on the condensed Hessian.
import {exactSpdConditioningSolve} from './bayes-feature-gp.js';
const CAP=9007199254740991n;
const int=(x,l,h)=>{if(!Number.isSafeInteger(x)||x<l||x>h)throw new RangeError('invalid bounded integer');return x===0?0:x;};
function f(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw new RangeError('zero denominator');if(d<0n){n=-n;d=-d;}let a=n<0n?-n:n,b=d;while(b)[a,b]=[b,a%b];n/=a;d/=a;if(n< -CAP||n>CAP||d>CAP)throw new RangeError('reduced rational cap');return [n,d];}
const add=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>f(x[0]*y[0],x[1]*y[1]),div=(x,y)=>f(x[0]*y[1],x[1]*y[0]),neg=x=>f(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),sq=x=>mul(x,x),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],sum=xs=>xs.reduce(add,f(0)),out=x=>Array.isArray(x)?x.map(out):typeof x==='bigint'?Number(x):x;
export function scalarLqrExact(a,b,q,qTerminal,r,x0,candidate){
 a=int(a,-2,2);b=int(b,-2,2);q=int(q,0,4);qTerminal=int(qTerminal,1,4);r=int(r,1,4);x0=int(x0,-8,8);
 if(!Array.isArray(candidate)||candidate.length<1||candidate.length>4)throw new RangeError('invalid horizon');
 const N=candidate.length,U=Array.from(candidate,x=>f(int(x,-8,8))),A=f(a),B=f(b),Q=f(q),QT=f(qTerminal),R=f(r),X0=f(x0);
 // Condense state x_i=c_i+sum_j G_ij u_j; include terminal i=N.
 const c=Array.from({length:N+1},(_,i)=>a**i*x0),G=Array.from({length:N+1},(_,i)=>Array.from({length:N},(_,j)=>j<i?b*a**(i-j-1):0)),w=Array.from({length:N+1},(_,i)=>i===N?qTerminal:q);
 const H=Array.from({length:N},(_,j)=>Array.from({length:N},(_,k)=>G.reduce((s,row,i)=>s+w[i]*row[j]*row[k],j===k?r:0)));
 const g=Array.from({length:N},(_,j)=>G.reduce((s,row,i)=>s+w[i]*row[j]*c[i],0));
 const parent=exactSpdConditioningSolve(H,g.map(v=>-v));
 const P=Array(N+1),D=Array(N),K=Array(N);P[N]=QT;
 for(let i=N-1;i>=0;i--){D[i]=add(R,mul(sq(B),P[i+1]));K[i]=div(mul(mul(A,B),P[i+1]),D[i]);P[i]=add(Q,div(mul(mul(sq(A),R),P[i+1]),D[i]));}
 function path(us){const xs=[X0];for(const u of us)xs.push(add(mul(A,xs.at(-1)),mul(B,u)));return xs;}
 const xs=[X0],us=[];for(let i=0;i<N;i++){us.push(neg(mul(K[i],xs[i])));xs.push(add(mul(A,xs[i]),mul(B,us[i])));}
 if(us.some((u,i)=>!eq(u,f(...parent.solution[i]))))throw new Error('Riccati/condensed mismatch');
 const xc=path(U),lambda=Array(N+1),grad=Array(N);lambda[N]=mul(QT,xc[N]);
 for(let i=N-1;i>=0;i--){grad[i]=add(mul(R,U[i]),mul(B,lambda[i+1]));lambda[i]=add(mul(Q,xc[i]),mul(A,lambda[i+1]));}
 const cg=H.map((row,i)=>add(f(g[i]),sum(row.map((v,j)=>mul(f(v),U[j])))));
 if(grad.some((v,i)=>!eq(v,cg[i])))throw new Error('adjoint/condensed gradient mismatch');
 const cost=(x,u)=>div(add(sum(u.map((v,i)=>add(mul(Q,sq(x[i])),mul(R,sq(v))))),mul(QT,sq(x[N]))),f(2));
 const optimum=cost(xs,us),candidateCost=cost(xc,U),gap=sub(candidateCost,optimum);
 const bellman=U.map((u,i)=>div(mul(D[i],sq(add(u,mul(K[i],xc[i])))),f(2)));
 const diff=U.map((u,i)=>sub(u,us[i])),quadraticGap=div(sum(H.map((row,i)=>mul(diff[i],sum(row.map((v,j)=>mul(f(v),diff[j])))))),f(2));
 if(!eq(optimum,div(mul(P[0],sq(X0)),f(2)))||!eq(gap,sum(bellman))||!eq(gap,quadraticGap))throw new Error('exact gap mismatch');
 return {horizon:N,H,g,P:out(P),D:out(D),K:out(K),optimalControls:out(us),optimalStates:out(xs),candidateStates:out(xc),lambda:out(lambda),gradient:out(grad),optimalCost:out(optimum),candidateCost:out(candidateCost),gap:out(gap),bellman:out(bellman),quadraticGap:out(quadraticGap)};
}
