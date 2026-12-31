// Bounded exact distinct root counts on the real line using a primitive Sturm chain.
const CAP=2n**35n;
const abs=x=>x<0n?-x:x,sgn=x=>x<0n?-1:x>0n?1:0;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded integer');return BigInt(x);}
function gcd(a,b){a=abs(a);b=abs(b);while(b!==0n){const t=a%b;a=b;b=t;}return a;}
function q(a,b){if(b<=0n)throw new RangeError('positive denominator');const g=gcd(a,b);return [String(a/g),String(b/g)];}
function trim(p){let n=p.length;while(n>1&&p[n-1]===0n)n--;return p.slice(0,n);}
const zero=p=>p.length===1&&p[0]===0n;
function primitive(p,positive=false){
 p=trim(p);if(zero(p))return [0n];
 const g=p.reduce((d,v)=>gcd(d,v),0n);let r=p.map(x=>x/g);
 if(positive&&r.at(-1)<0n)r=r.map(x=>-x);
 if(r.some(v=>abs(v)>CAP))throw new RangeError('primitive coefficient cap exceeded');
 return r;
}
function poly(p){if(!Array.isArray(p)||p.length<1||p.length>5)throw new RangeError('degree at most four');const c=trim(Array.from(p,x=>integer(x,-1000,1000)));if(zero(c))throw new RangeError('zero polynomial has infinitely many roots');return c;}
function deriv(p){return p.length===1?[0n]:p.slice(1).map((v,i)=>v*BigInt(i+1));}
function prem(a,b){
 if(zero(b))throw new Error('zero pseudo divisor');
 let r=primitive(a),steps=0;const l=b.at(-1),s=BigInt(sgn(l));
 while(!zero(r)&&r.length>=b.length){
  const k=r.length-b.length,t=r.at(-1);
  const out=r.map(v=>abs(l)*v);
  for(let j=0;j<b.length;j++)out[j+k]-=s*t*b[j];
  const v=primitive(out);
  if(!zero(v)&&v.length>=r.length)throw new Error('pseudo remainder degree did not decrease');
  r=v;if(++steps>5)throw new Error('pseudo remainder fuel');
 }
 return r;
}
function gcdPoly(a,b){
 a=primitive(a,true);b=primitive(b,true);let steps=0;
 while(!zero(b)){const r=primitive(prem(a,b),true);a=b;b=r;if(++steps>5)throw new Error('gcd fuel');}
 return a;
}
function exactQuotient(a,b){
 let r=a.slice(),out=Array(Math.max(1,a.length-b.length+1)).fill(0n),steps=0;const l=b.at(-1);
 while(!zero(r)&&r.length>=b.length){
  const k=r.length-b.length,t=r.at(-1);
  if(t%l!==0n)throw new Error('nonintegral square-free quotient');
  const v=t/l;out[k]=v;
  for(let j=0;j<b.length;j++)r[j+k]-=v*b[j];r=trim(r);
  if(r.some(x=>abs(x)>CAP))throw new RangeError("square-free quotient intermediate cap exceeded");
  if(++steps>5)throw new Error('quotient fuel');
 }
 if(!zero(r))throw new Error('square-free remainder nonzero');
 return primitive(out,true);
}
function prepare(c){
 const original=poly(c),p=primitive(original,true),g=gcdPoly(p,deriv(p)),sf=exactQuotient(p,g);
 const chain=[sf];if(sf.length>1){chain.push(primitive(deriv(sf)));while(chain.at(-1).length>1){const r=prem(chain.at(-2),chain.at(-1));if(zero(r))throw new Error('square-free Sturm chain unexpectedly zero');chain.push(primitive(r.map(v=>-v)));if(chain.length>5)throw new Error('Sturm fuel');}}
 return {original,squareFree:sf,gcd:g,chain};
}
function evaluate(p,num,den){
 let v=p.at(-1),power=den;
 for(let i=p.length-2;i>=0;i--){v=v*num+p[i]*power;power*=den;}
 return v;
}
function sideSign(p,num,den,side){
 let k=0,v=evaluate(p,num,den);
 while(v===0n){p=deriv(p);k++;if(zero(p)||k>4)throw new Error('zero Sturm member');v=evaluate(p,num,den);}
 return sgn(v)*(side<0&&k%2===1?-1:1);
}
function variation(chain,n,d,side){
 const signs=chain.map(p=>sideSign(p,n,d,side));return {signs,value:signs.slice(1).reduce((s,v,i)=>s+(v!==signs[i]?1:0),0)};
}
function endpoint(num,den){const d=integer(den,1,65536),n=integer(num,-1048576,1048576);if(abs(n)>16n*d)throw new RangeError('endpoint outside [-16,16]');return [n,d];}
function count(p,l,ld,r,rd){
 if(l*rd>=r*ld)throw new RangeError('strict endpoint order');
 const lv=variation(p.chain,l,ld,1),rv=variation(p.chain,r,rd,-1),open=lv.value-rv.value,left=evaluate(p.squareFree,l,ld)===0n,right=evaluate(p.squareFree,r,rd)===0n;
 if(open<0||open+Number(left)+Number(right)>p.squareFree.length-1)throw new Error('Sturm count invariant failed');
 return {left:q(l,ld),right:q(r,rd),leftLimitSigns:lv.signs,rightLimitSigns:rv.signs,leftVariation:lv.value,rightVariation:rv.value,openCount:open,leftRoot:left,rightRoot:right,closedCount:open+Number(left)+Number(right)};
}
function metadata(p){return {squareFreeCoefficients:p.squareFree.map(String),gcdCoefficients:p.gcd.map(String),gcdDegree:p.gcd.length-1,sturmChain:p.chain.map(r=>r.map(String)),distinctRoots:true};}
export function sturmRootCount(coefficients,leftNumerator,leftDenominator,rightNumerator,rightDenominator){
 const p=prepare(coefficients),[l,ld]=endpoint(leftNumerator,leftDenominator),[r,rd]=endpoint(rightNumerator,rightDenominator);
 return {...metadata(p),...count(p,l,ld,r,rd),certificateValid:true};
}
function pointMultiplicity(p,n,d){let a=p.original,k=0;while(evaluate(a,n,d)===0n){a=deriv(a);k++;if(zero(a)||k>4)throw new Error('multiplicity fuel');}return k;}
export function isolateSturmRoots(coefficients,left,right,depth){
 const p=prepare(coefficients),l=integer(left,-16,16),r=integer(right,-16,16),target=Number(integer(depth,1,16));const root=count(p,l,1n,r,1n),points=[],intervals=[];let visited=0;
 const point=(n,d)=>points.push({point:q(n,d),multiplicity:pointMultiplicity(p,n,d)});
 if(root.leftRoot)point(l,1n);
 function visit(a,b,d,level,c){
  if(c.openCount===0)return;
  if(++visited>4*(target+1))throw new Error('isolation fuel');
  if(level===target){intervals.push({...c,depth:level,status:c.openCount===1?'isolated':'unresolved-cluster'});return;}
  const m=a+b,den=2n*d,lo=2n*a,hi=2n*b,cl=count(p,lo,den,m,den),cr=count(p,m,den,hi,den),mid=cl.rightRoot;
  if(mid!==cr.leftRoot||cl.openCount+cr.openCount+Number(mid)!==c.openCount)throw new Error('Sturm split conservation failed');
  visit(lo,m,den,level+1,cl);if(mid)point(m,den);visit(m,hi,den,level+1,cr);
 }
 visit(l,r,1n,0,root);if(root.rightRoot)point(r,1n);
 if(points.length+intervals.reduce((s,v)=>s+v.openCount,0)!==root.closedCount)throw new Error('isolation count conservation failed');
 return {...metadata(p),...root,depth:target,visited,points,intervals,status:intervals.some(v=>v.openCount>1)?'unresolved-clusters':'isolated',certificateValid:true};
}
