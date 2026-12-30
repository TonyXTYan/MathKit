// Exact bounded finite metric and atomic measure illustrations; integers fit binary64 exactly.
const CAP=1_000_000;
function integer(x,min,max){
  if(!Number.isSafeInteger(x)||x<min||x>max)throw new RangeError('Integer outside finite reference domain');
  return x===0?0:x;
}
function vec(x,n,min,max){
  if(!Array.isArray(x)||x.length!==n)throw new RangeError('Invalid finite array shape');
  return Array.from(x,v=>integer(v,min,max));
}
function metric(n,dist){
  integer(n,1,64);return vec(dist,n*n,0,CAP);
}
function failure(n,d){
  for(let i=0;i<n;i++)if(d[i*n+i]!==0)return [1,i,i,-1];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    if(d[i*n+j]===0||d[j*n+i]===0)return [2,i,j,-1];
    if(d[i*n+j]!==d[j*n+i])return [3,i,j,-1];
  }
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)
    if(d[i*n+k]>d[i*n+j]+d[j*n+k])return [4,i,j,k];
  return [0,-1,-1,-1];
}
export function finiteMetricCheck(n,dist){
  return failure(n,metric(n,dist));
}
function checkedMetric(n,dist){
  const d=metric(n,dist);
  if(failure(n,d)[0]!==0)throw new RangeError('Distance matrix violates metric axioms');
  return d;
}
function ratio(num,den,positive=false){
  integer(num,positive?1:0,CAP);integer(den,1,CAP);
}
export function finiteMetricBall(n,dist,center,num,den,closed){
  const d=checkedMetric(n,dist);integer(center,0,n-1);ratio(num,den);
  if(typeof closed!=='boolean')throw new RangeError('Expected open/closed selection');
  return Array.from({length:n},(_,j)=>j).filter(j=>closed?den*d[center*n+j]<=num:den*d[center*n+j]<num);
}
// Return a disproof witness or unique fixed-point certificate; only a strict global ratio below one qualifies.
export function finiteMetricContraction(n,dist,map,start,num,den){
  const d=checkedMetric(n,dist),f=vec(map,n,0,n-1);integer(start,0,n-1);ratio(num,den);
  if(num>=den)throw new RangeError('Expected strict contraction ratio less than one');
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(den*d[f[i]*n+f[j]]>num*d[i*n+j])
    return {valid:false,witness:[i,j],fixed:null,orbit:[],distances:[]};
  const orbit=[start],fuel=d[start*n+f[start]]+1;
  let x=start;
  for(let k=0;k<fuel;k++){
    const next=f[x];
    if(next===x){
      return {valid:true,witness:[],fixed:x,orbit,distances:orbit.map(j=>d[j*n+x])};
    }
    orbit.push(next);x=next;
  }
  throw new Error('Internal contraction certificate failure');
}
// A finite observed sequence only; suffix diameter excludes no pair.
export function finiteMetricCauchyTail(n,dist,sequence,num,den){
  const d=checkedMetric(n,dist);ratio(num,den,true);
  if(!Array.isArray(sequence))throw new RangeError('Invalid sequence');
  const m=integer(sequence.length,1,128),seq=vec(sequence,m,0,n-1),diameters=Array(m).fill(0);
  let first=m;
  for(let i=m-1;i>=0;i--){
    let v=i+1<m?diameters[i+1]:0;
    for(let j=i+1;j<m;j++)v=Math.max(v,d[seq[i]*n+seq[j]]);
    diameters[i]=v;if(den*v<num)first=i;
  }
  return {first,diameters};
}
function weights(w,cap=CAP,max=64){
  if(!Array.isArray(w))throw new RangeError('Invalid atom weights');
  return vec(w,integer(w.length,1,max),0,cap);
}
function indices(s,n){
  if(!Array.isArray(s)||s.length>n)throw new RangeError('Invalid subset');
  const a=vec(s,s.length,0,n-1);
  if(new Set(a).size!==a.length)throw new RangeError('Repeated atom in subset');
  return a;
}
export function finiteAtomicMeasure(w,subset){
  const a=weights(w),s=indices(subset,a.length);
  return s.reduce((m,j)=>m+a[j],0);
}
export function finiteAtomicIntegral(w,values,subset){
  const a=weights(w),v=vec(values,a.length,-CAP,CAP),s=indices(subset,a.length);
  let mass=0,integral=0,l1=0;const levels=new Map();
  for(const j of s){
    mass+=a[j];integral+=a[j]*v[j];l1+=a[j]*Math.abs(v[j]);
    if(!levels.has(v[j]))levels.set(v[j],{value:v[j],mass:0,indices:[]});
    const level=levels.get(v[j]);level.mass+=a[j];level.indices.push(j);
  }
  return {mass,integral,l1,levels:[...levels.values()].sort((a,b)=>a.value-b.value).map(level=>({...level,indices:level.indices.sort((a,b)=>a-b)}))};
}
// Deviation event |sample-reference| >= epsilon; null atoms count pointwise, not essentially.
export function finiteAtomicDeviation(w,reference,sample,num,den){
  const a=weights(w),r=vec(reference,a.length,-CAP,CAP),v=vec(sample,a.length,-CAP,CAP);
  ratio(num,den,true);let badMass=0,l1=0,essentialMax=0,pointwiseMax=0;const bad=[];
  for(let j=0;j<a.length;j++){
    const diff=Math.abs(v[j]-r[j]);
    if(den*diff>=num){badMass+=a[j];bad.push(j);}
    l1+=a[j]*diff;pointwiseMax=Math.max(pointwiseMax,diff);
    if(a[j]>0)essentialMax=Math.max(essentialMax,diff);
  }
  return {badMass,l1,essentialMax,pointwiseMax,bad};
}
// Earliest suffix strictly below an integer threshold; length sentinel if none.
export function finiteObservedTailBelow(values,threshold){
  if(!Array.isArray(values))throw new RangeError('Invalid observed sequence');
  const m=integer(values.length,1,128),v=vec(values,m,0,1_000_000_000_000_000);
  integer(threshold,1,1_000_000_000_000_001);
  let first=m;
  for(let i=m-1;i>=0;i--){if(v[i]>=threshold)break;first=i;}
  return first;
}
// Product of finite atomic measures, restricted so every partial sum is exact.
export function finiteAtomicProductIntegral(rowWeights,colWeights,values){
  const a=weights(rowWeights,1000,32),b=weights(colWeights,1000,32),n=a.length,m=b.length;
  const v=vec(values,n*m,-CAP,CAP),rows=Array(n).fill(0),columns=Array(m).fill(0);
  let direct=0;
  for(let i=0;i<n;i++)for(let j=0;j<m;j++){
    const x=v[i*m+j];direct+=a[i]*b[j]*x;rows[i]+=b[j]*x;columns[j]+=a[i]*x;
  }
  const rowTotal=rows.reduce((s,x,i)=>s+a[i]*x,0),colTotal=columns.reduce((s,x,j)=>s+b[j]*x,0);
  return {direct,rowTotal,colTotal,rows,columns};
}
