// Finite teaching kernels: use existing normalized PMF/CDF, topology and open midpoint seed.
import {finitePMF,finiteCDF,classifyMarkov} from './finite.js';
import {openUniform} from './continuous.js';
const M=2**32,MIN=2**-400;
function count(x,lo,hi){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError('integer domain');return x;}
function real(x,lo,hi){if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError('real domain');return x;}
function weights(a,n=null){if(!Array.isArray(a)||!a.length||a.length>32||(n!==null&&a.length!==n))throw new RangeError('weight shape');return Array.from(a,x=>real(x,0,Number.MAX_VALUE));}
function support(n){return Array.from({length:n},(_,i)=>i);}
function sum(a){let e=[];for(const x of a){let q=x,out=[];for(const v of e){const t=q+v,b=t-q,l=(q-(t-b))+(v-b);if(l!==0)out.push(l);q=t;}if(q!==0)out.push(q);e=out;}return e.reduce((s,x)=>s+x,0);}
function prod(a,b){const p=a*b;if(a===0||b===0)return [0,0];const split=x=>{const c=134217729*x,h=c-(c-x);return [h,x-h];};const[ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];}
function diff(a,b){return sum([a[0],a[1],-b[0],-b[1]]);}
function gridThreshold(p){return Math.max(0,Math.min(M,Math.ceil(p*M-.5)));}
function nearGrid(p){const t=p*M-.5;return Math.abs(t-Math.round(t))<=2e-6;}
function dist(w){const s=support(w.length),p=finitePMF(s,w);if(p.some(x=>x>0&&x<MIN))throw new RangeError('positive normalized mass below 2^-400');const cdf=finiteCDF(s,w),edges=cdf.map(gridThreshold),counts=edges.map((e,i)=>e-(i===0?0:edges[i-1]));return {p,edges,counts,nearGridBoundaries:cdf.filter(nearGrid).length};}
function choose(edges,seed){const i=edges.findIndex(e=>seed<e);if(i<0)throw new RangeError('grid partition unresolved');return i;}
function classify(p,K){const s=support(p.length).filter(i=>p[i]>0);return classifyMarkov(s.map(i=>s.map(j=>K[i][j])));}
function residuals(p,K){let db=0,stationary=0,row=0;for(let i=0;i<p.length;i++){row=Math.max(row,Math.abs(sum(K[i])-1));let terms=[];for(let j=0;j<p.length;j++){db=Math.max(db,Math.abs(diff(prod(p[i],K[i][j]),prod(p[j],K[j][i]))));terms.push(...prod(p[j],K[j][i]));}stationary=Math.max(stationary,Math.abs(sum([...terms,-p[i]])));}return {detailedBalanceResidual:db,stationarityResidual:stationary,rowResidual:row};}
function inspect(p,K,G){let lostEdges=0,lostHolds=0;for(let i=0;i<p.length;i++)if(p[i]>0)for(let j=0;j<p.length;j++)if(K[i][j]>0&&G[i][j]===0){if(i===j)lostHolds++;else lostEdges++;}const a=residuals(p,K),g=residuals(p,G);if(a.rowResidual>1e-12||a.stationarityResidual>1e-12||a.detailedBalanceResidual>1e-12)throw new RangeError('kernel numeric residual unresolved');
 return {target:p,support:support(p.length).filter(i=>p[i]>0),kernel:K,gridKernel:G,idealClass:classify(p,K),gridClass:classify(p,G),idealResiduals:a,gridResiduals:g,lostEdges,lostHolds};}
function mhPrepare(target,proposal){const w=weights(target),n=w.length,p=dist(w).p;if(!Array.isArray(proposal)||proposal.length!==n)throw new RangeError('proposal shape');const rows=Array.from(proposal,r=>dist(weights(r,n))),Q=rows.map(r=>r.p),A=Array.from({length:n},()=>Array(n).fill(0)),K=Array.from({length:n},()=>Array(n).fill(0)),G=Array.from({length:n},()=>Array(n).fill(0)),ac=Array.from({length:n},()=>Array(n).fill(0));let nearBalancePairs=0,lostProposalBins=0,lostAcceptanceBins=0,lostRejectionBins=0,nearAcceptanceGridBoundaries=0;
 for(let i=0;i<n;i++){A[i][i]=1;ac[i][i]=M;if(p[i]===0){K[i][i]=G[i][i]=1;continue;}const rej=[Q[i][i]],gridRej=[rows[i].counts[i]/M];if(Q[i][i]>0&&rows[i].counts[i]===0)lostProposalBins++;
  for(let j=0;j<n;j++)if(i!==j){const q=Q[i][j];if(q===0)continue;if(rows[i].counts[j]===0)lostProposalBins++;const f=prod(p[i],q),rev=prod(p[j],Q[j][i]);const delta=diff(f,rev);
   if(rev[0]>0&&Math.abs(delta)<=2e-14*Math.max(f[0],rev[0])&&i<j)nearBalancePairs++;
   let rejected=0;if(delta<=0){A[i][j]=1;K[i][j]=q;}else{A[i][j]=Math.min(1,rev[0]/f[0]);K[i][j]=Math.min(q,rev[0]/p[i]);rejected=delta/p[i];}
   rej.push(rejected);ac[i][j]=gridThreshold(A[i][j]);if(nearGrid(A[i][j]))nearAcceptanceGridBoundaries++;const qp=rows[i].counts[j]/M,ap=ac[i][j]/M;G[i][j]=qp*ap;gridRej.push(qp*(1-ap));if(A[i][j]>0&&ac[i][j]===0)lostAcceptanceBins++;if(rejected>0&&ac[i][j]===M)lostRejectionBins++;
  }
  K[i][i]=Math.min(1,sum(rej));G[i][i]=sum(gridRej);
 }
 return {p,rows,A,ac,public:{...inspect(p,K,G),proposal:Q,proposalGridCounts:rows.map(r=>r.counts),acceptance:A,acceptGridCounts:ac,nearBalancePairs,lostProposalBins,lostAcceptanceBins,lostRejectionBins,nearProposalGridBoundaries:rows.reduce((a,r)=>a+r.nearGridBoundaries,0),nearAcceptanceGridBoundaries}};
}
export function mhKernel(target,proposal){return mhPrepare(target,proposal).public;}
function visits(p,states){const v=Array(p.length).fill(0);for(const x of states)v[x]++;return {visits:v,unvisitedPositiveStates:support(v.length).filter(i=>p[i]>0&&v[i]===0)};}
export function mhSample(target,proposal,start,seed,steps){const r=mhPrepare(target,proposal);start=count(start,0,r.p.length-1);if(r.p[start]===0)throw new RangeError('start outside target support');seed=count(seed,0,M-1);steps=count(steps,0,8192);const states=[start],proposals=[],accepted=[];let acceptCount=0,moveCount=0;
 for(let k=0;k<steps;k++){const u=openUniform(seed),j=choose(r.rows[start].edges,u.seed),v=openUniform(u.seed);seed=v.seed;const ok=v.seed<r.ac[start][j];proposals.push(j);accepted.push(ok);if(ok){acceptCount++;if(j!==start)moveCount++;start=j;}states.push(start);}
 return {states,proposals,accepted,acceptCount,moveCount,seed,...visits(r.p,states)};
}
function gibbsPrepare(joint){if(!Array.isArray(joint)||!joint.length||joint.length>8||!Array.isArray(joint[0]))throw new RangeError('joint shape');const m=joint.length,n=count(joint[0].length,1,8);if(m*n>32)throw new RangeError('joint state count');const W=Array.from(joint,r=>weights(r,n)),p=dist(W.flat()).p,rows=W.map(w=>w.some(x=>x>0)?dist(w):null),cols=support(n).map(j=>{const w=W.map(r=>r[j]);return w.some(x=>x>0)?dist(w):null;});
 const K=Array.from({length:m*n},()=>Array(m*n).fill(0)),G=Array.from({length:m*n},()=>Array(m*n).fill(0));let lostConditionalBins=0;for(const d of [...rows,...cols])if(d)d.p.forEach((v,i)=>{if(v>0&&d.counts[i]===0)lostConditionalBins++;});
 for(let i=0;i<m;i++)for(let j=0;j<n;j++){const a=i*n+j;if(p[a]===0){K[a][a]=G[a][a]=1;continue;}for(let u=0;u<m;u++){K[a][u*n+j]+=.5*cols[j].p[u];G[a][u*n+j]+=.5*cols[j].counts[u]/M;}for(let v=0;v<n;v++){K[a][i*n+v]+=.5*rows[i].p[v];G[a][i*n+v]+=.5*rows[i].counts[v]/M;}}
 return {m,n,p,rows,cols,public:{...inspect(p,K,G),shape:[m,n],conditionalY:rows.map(r=>r?.p??null),conditionalX:cols.map(r=>r?.p??null),conditionalYGridCounts:rows.map(r=>r?.counts??null),conditionalXGridCounts:cols.map(r=>r?.counts??null),lostConditionalBins,nearConditionalGridBoundaries:[...rows,...cols].reduce((a,r)=>a+(r?.nearGridBoundaries??0),0)}};
}
export function gibbsKernel(joint){return gibbsPrepare(joint).public;}
export function gibbsSample(joint,start,seed,steps){const r=gibbsPrepare(joint);start=count(start,0,r.p.length-1);if(r.p[start]===0)throw new RangeError('start outside target support');seed=count(seed,0,M-1);steps=count(steps,0,8192);const states=[start],updates=[];let moveCount=0;
 for(let k=0;k<steps;k++){let i=Math.floor(start/r.n),j=start%r.n;const u=openUniform(seed),v=openUniform(u.seed);seed=v.seed;if(u.seed<M/2){updates.push(0);i=choose(r.cols[j].edges,v.seed);}else{updates.push(1);j=choose(r.rows[i].edges,v.seed);}const next=i*r.n+j;if(next!==start)moveCount++;start=next;states.push(start);}
 return {states,coordinates:states.map(a=>[Math.floor(a/r.n),a%r.n]),updates,moveCount,seed,...visits(r.p,states)};
}
function rejectionPrepare(target,proposal){const w=weights(target),p=dist(w).p,q=dist(weights(proposal,w.length));if(p.some((v,i)=>v>0&&q.p[i]===0))throw new RangeError('proposal lacks target support');const ratio=p.map((v,i)=>v===0?0:v/q.p[i]),envelope=Math.max(...ratio),acceptance=ratio.map(v=>v/envelope),acceptGridCounts=acceptance.map(gridThreshold),gridAcceptance=sum(q.counts.map((c,i)=>(c/M)*(acceptGridCounts[i]/M))),lostTargetBins=p.filter((v,i)=>v>0&&(q.counts[i]===0||acceptGridCounts[i]===0)).length;
 return {p,q,acceptGridCounts,public:{target:p,proposal:q.p,proposalGridCounts:q.counts,envelope,idealAcceptance:1/envelope,acceptance,acceptGridCounts,gridAcceptance,lostTargetBins,nearProposalGridBoundaries:q.nearGridBoundaries,nearAcceptanceGridBoundaries:acceptance.filter(nearGrid).length}};
}
export function rejectionReference(target,proposal){return rejectionPrepare(target,proposal).public;}
export function rejectionSamples(target,proposal,seed,n,budget){const r=rejectionPrepare(target,proposal);seed=count(seed,0,M-1);const initial=seed;n=count(n,0,8192);budget=count(budget,0,8192);let attempts=0;const values=[];
 while(values.length<n&&attempts<budget){const u=openUniform(seed),j=choose(r.q.edges,u.seed),v=openUniform(u.seed);seed=v.seed;attempts++;if(v.seed<r.acceptGridCounts[j])values.push(j);}
 const complete=values.length===n;return {complete,values:complete?values:[],seed:complete?seed:initial,attempts,acceptedBeforeExhaustion:values.length};
}
function ints(a,n,hi){if(!Array.isArray(a)||a.length!==n)throw new RangeError('integer shape');return Array.from(a,x=>count(x,0,hi));}
export function exactKernelCertificate(target,kernel,denominator){if(!Array.isArray(target))throw new RangeError('target shape');const n=count(target.length,1,32),p=ints(target,n,2**20),d=count(denominator,1,2**24);if(!p.some(x=>x>0)||!Array.isArray(kernel)||kernel.length!==n)throw new RangeError('certificate shape');const K=Array.from(kernel,r=>ints(r,n,d));if(K.some(r=>r.reduce((a,b)=>a+b,0)!==d))throw new RangeError('exact row sum');let balance=0,invariance=0;for(let i=0;i<n;i++){let q=0;for(let j=0;j<n;j++){balance=Math.max(balance,Math.abs(p[i]*K[i][j]-p[j]*K[j][i]));q+=p[j]*K[j][i];}invariance=Math.max(invariance,Math.abs(q-p[i]*d));}return {detailedBalance:balance===0,invariant:invariance===0,maxBalanceNumerator:balance,maxInvarianceNumerator:invariance};}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
export function exactMhAcceptance(target,proposal,i,j){if(!Array.isArray(target))throw new RangeError('target shape');const n=count(target.length,1,32),w=ints(target,n,4096);if(!Array.isArray(proposal)||proposal.length!==n)throw new RangeError('proposal shape');const q=Array.from(proposal,r=>ints(r,n,4096)),R=q.map(r=>r.reduce((a,b)=>a+b,0));if(R.some(v=>v===0))throw new RangeError('zero proposal row');i=count(i,0,n-1);j=count(j,0,n-1);if(w[i]===0)throw new RangeError('start outside target support');if(q[i][j]===0||w[j]===0)return [0,1];const num=w[j]*q[j][i]*R[i],den=w[i]*q[i][j]*R[j];if(num>=den)return [1,1];const g=gcd(num,den);return [num/g,den/g];}
export function mcmcDiagnostics(values,burnIn,maxLag,thin=1){if(!Array.isArray(values))throw new RangeError('values shape');const N=count(values.length,2,8193);const a=Array.from(values,x=>{x=real(x,-1e6,1e6);if(x!==0&&Math.abs(x)<2**-200)throw new RangeError('observable magnitude below resolution domain');return x;});burnIn=count(burnIn,0,N-2);thin=count(thin,1,N);const x=a.filter((_,i)=>i>=burnIn&&(i-burnIn)%thin===0),n=count(x.length,2,8193);maxLag=count(maxLag,0,Math.min(256,n-1));const off=x.map(v=>v-x[0]),scale=Math.max(...off.map(Math.abs));if(scale===0)return {burnIn,thin,count:n,mean:x[0],variance:0,autocorrelation:Array(maxLag+1).fill(null),tau:null,ess:null,usedLags:0,windowExhausted:false,negativeCorrelation:false,constant:true};
 const u=off.map(v=>v/scale),mu=sum(u)/n,c=u.map(v=>v-mu),den=sum(c.map(v=>v*v)),rho=[1];for(let lag=1;lag<=maxLag;lag++)rho.push(sum(c.slice(0,n-lag).map((v,i)=>v*c[i+lag]))/den);
 let tau=1,usedLags=0,windowExhausted=true;for(let lag=1;lag+1<=maxLag;lag+=2){const pair=rho[lag]+rho[lag+1];if(pair<=0){windowExhausted=false;break;}tau+=2*pair;usedLags=lag+1;}
 return {burnIn,thin,count:n,mean:scale<=Math.abs(x[0])/2?x[0]+sum(off)/n:sum(x)/n,variance:scale*scale*den/(n-1),autocorrelation:rho,tau:maxLag<2?null:tau,ess:maxLag<2?null:n/tau,usedLags,windowExhausted,negativeCorrelation:rho.some(v=>v<0),constant:false};
}
