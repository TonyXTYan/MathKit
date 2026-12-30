// Integer-weight information metrics, exact deterministic Huffman trees and binomial log tails.
const SCALE=1000000;
function integer(x,l,u){if(!Number.isSafeInteger(x)||x<l||x>u)throw new RangeError("invalid bounded integer");return x===0?0:x;}
function weights(v){if(!Array.isArray(v)||v.length<1||v.length>128)throw new RangeError("invalid weight vector");const a=Array.from(v,x=>integer(x,0,SCALE));if(a.every(x=>x===0))throw new RangeError("zero mass");return a;}
function sum(a){let s=0,c=0;for(const v of a){const y=v-c,t=s+y;c=(t-s)-y;s=t;}return s;}
function fDiv(P,Q,p,q){
  if(p===0)return q/Q;
  const a=p*Q,b=q*P,d=a-b,t=d/b;
  if(d===0)return 0;
  let f;
  if(Math.abs(t)<=0.125){let h=0;for(let k=24;k>=2;k--)h=h*t+(k%2===0?1:-1)/(k*(k-1));f=t*t*h;}
  else{const r=a/b;f=r*Math.log(r)-r+1;}
  return (q/Q)*f;
}
function kl(p,q,P,Q){if(p.some((v,i)=>v>0&&q[i]===0))return null;return sum(p.map((v,i)=>q[i]===0?0:fDiv(P,Q,v,q[i])));}
export function finiteInformationMetrics(prior,other){
  const p=weights(prior),q=weights(other);if(p.length!==q.length)throw new RangeError("support length mismatch");
  const P=sum(p),Q=sum(q),entropy=sum(p.map(v=>v===0?0:(v/P)*Math.log1p((P-v)/v)));
  const divergence=kl(p,q,P,Q),cross=divergence===null?null:sum(p.map((v,i)=>v===0?0:(v/P)*Math.log1p((Q-q[i])/q[i])));
  return {entropy,crossEntropy:cross,klDivergence:divergence,supportMismatch:divergence===null};
}
function treeFor(w){
  const forest=w.flatMap((v,i)=>v===0?[]:[{weight:v,min:i,symbol:i}]);
  while(forest.length>1){
    forest.sort((a,b)=>a.weight-b.weight||a.min-b.min);
    const a=forest.shift(),b=forest.shift();forest.push({weight:a.weight+b.weight,min:Math.min(a.min,b.min),left:a,right:b});
  }return forest[0];
}
function walk(tree,codes,prefix){if(tree.symbol!==undefined){codes[tree.symbol]=prefix||"0";return;}walk(tree.left,codes,prefix+"0");walk(tree.right,codes,prefix+"1");}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
export function huffmanCodebookExact(input){
  const w=weights(input),root=treeFor(w),codes=Array(w.length).fill(null);walk(root,codes,"");
  const cost=w.reduce((s,v,i)=>s+v*(codes[i]?.length||0),0),total=root.weight,g=gcd(cost,total);
  return {codes,weightedBits:cost,totalWeight:total,averageBits:[cost/g,total/g]};
}
export function huffmanEncodeExact(input,symbols){
  const {codes}=huffmanCodebookExact(input);if(!Array.isArray(symbols)||symbols.length>4096)throw new RangeError("invalid message length");
  const out=Array.from(symbols,x=>{x=integer(x,0,codes.length-1);if(codes[x]===null)throw new RangeError("zero-weight symbol");return codes[x];}).join("");
  if(out.length>65536)throw new RangeError("bit limit exceeded");return out;
}
export function huffmanDecodeExact(input,bits){
  const root=treeFor(weights(input));if(typeof bits!=="string"||bits.length>65536||/[^01]/.test(bits))throw new RangeError("invalid bit string");
  if(root.symbol!==undefined){if(bits.includes("1")||bits.length>4096)throw new RangeError("invalid singleton code or message length");return Array(bits.length).fill(root.symbol);}
  const out=[];let node=root;for(const bit of bits){node=bit==="0"?node.left:node.right;if(node.symbol!==undefined){out.push(node.symbol);if(out.length>4096)throw new RangeError("message limit exceeded");node=root;}}
  if(node!==root)throw new RangeError("incomplete final code");return out;
}
function logs(p){return p<=SCALE/2?[Math.log(p/SCALE),Math.log1p(-p/SCALE)]:[Math.log1p(-(SCALE-p)/SCALE),Math.log((SCALE-p)/SCALE)];}
export function bernoulliCgfReference(p,theta){
  p=integer(p,0,SCALE);if(typeof theta!=="number"||!Number.isFinite(theta)||Math.abs(theta)>1000)throw new RangeError("invalid tilt");
  if(p===0)return {cgf:0,tiltedMean:0,tiltedVariance:0};
  if(p===SCALE)return {cgf:theta===0?0:theta,tiltedMean:1,tiltedVariance:0};
  const [lp,lq]=logs(p),a=lq,b=lp+theta,m=Math.max(a,b);
  const cgf=Math.abs(theta)<=0.5?Math.log1p((p/SCALE)*Math.expm1(theta)):m+Math.log1p(Math.exp(Math.min(a,b)-m));
  const v=Math.exp(-Math.abs(b-a)),den=1+v,mean=b>=a?1/den:v/den,comp=b>=a?v/den:1/den;
  return {cgf:cgf===0?0:cgf,tiltedMean:mean,tiltedVariance:mean*comp};
}
function logMass(n,k,p){const [lp,lq]=logs(p),r=Math.min(k,n-k),terms=[];for(let j=1;j<=r;j++)terms.push(Math.log1p((n-2*j+1)/j));return sum(terms)+k*lp+(n-k)*lq;}
function directLog(n,k,p,upper){
  const terms=[1];let t=1;
  if(upper){for(let j=k;j<n;j++){t*=((n-j)*p)/((j+1)*(SCALE-p));terms.push(t);if(t===0)break;}}
  else{for(let j=k;j>0;j--){t*=j*(SCALE-p)/((n-j+1)*p);terms.push(t);if(t===0)break;}}
  const L=logMass(n,k,p)+Math.log(sum(terms));if(!(L<0))throw new RangeError("unresolved rounded tail");return L;
}
export function binomialTailRateReference(n,k,p){
  n=integer(n,1,4096);k=integer(k,0,n+1);p=integer(p,0,SCALE);
  if(k===0||(p===SCALE&&k<=n))return {tail:1,logTail:0,complement:0,logComplement:null,rate:0,chernoffBound:1,logChernoff:0};
  if(k>n||p===0)return {tail:0,logTail:null,complement:1,logComplement:0,rate:null,chernoffBound:0,logChernoff:null};
  const upper=k*SCALE>n*p,L=directLog(n,upper?k:k-1,p,upper),a=Math.exp(L),b=-Math.expm1(L),lb=a<=0.5?Math.log1p(-a):Math.log(b);
  const rate=upper?kl([k,n-k],[p,SCALE-p],n,SCALE):0,lc=rate===0?0:-n*rate;
  return {tail:upper?a:b,logTail:upper?L:(lb===0?0:lb),complement:upper?b:a,logComplement:upper?(lb===0?0:lb):L,rate,chernoffBound:Math.exp(lc),logChernoff:lc};
}
