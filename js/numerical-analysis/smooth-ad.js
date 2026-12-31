// Bounded smooth real DAG; no evaluation of arbitrary strings. See docs/smooth-ad-graph.md.
const MAX=1e100, MIN=1e-250;
function scalar(x){if(!Number.isFinite(x)||Math.abs(x)>MAX||(x!==0&&Math.abs(x)<MIN))throw new RangeError('Unresolved numeric range');return x===0?0:x;}
function idx(x,l,h){if(!Number.isSafeInteger(x)||x<l||x>h)throw new RangeError('Invalid graph integer');return x;}
function vec(x,l,h){if(!Array.isArray(x)||x.length<l||x.length>h)throw new RangeError('Invalid vector shape');return Array.from(x,scalar);}
function sum(a){let s=0,c=0;for(const v of a){const t=s+v;c+=Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s;s=t;}return scalar(s+c);}
function mul(...a){if(a.some(x=>x===0))return 0;let v=1;for(const x of a){v*=x;if(v===0)throw new RangeError('Underflow');v=scalar(v);}return v;}
function div(a,b){if(b===0)throw new RangeError('Division by zero');const x=a/b;if(a!==0&&x===0)throw new RangeError('Underflow');return scalar(x);}
function pow(a,n){if(n===0)return 1;if(a===0&&n<0)throw new RangeError('Power singularity');let v=a**n;if(a!==0&&v===0)throw new RangeError('Underflow');return scalar(v);}
function graph(nodes,n){
 if(!Array.isArray(nodes)||nodes.length<1||nodes.length>128)throw new RangeError('Invalid graph size');
 return Array.from(nodes,(row,i)=>{
   if(!Array.isArray(row)||row.length!==3)throw new RangeError('Invalid node');
   const [raw,a,b]=row,op=idx(raw,0,12);
   if(op===0){scalar(a);idx(b,0,0);}
   else if(op===1){idx(a,0,n-1);idx(b,0,0);}
   else {idx(a,0,i-1);if([2,3,4,6].includes(op))idx(b,0,i-1);else if(op===12)idx(b,-8,8);else idx(b,0,0);}
   return [op,a,b];
 });
}
// Tuple [value, da, db, daa, dab, dbb], local at stored primal values.
function local(op,a,b,k){
 switch(op){
 case 2:return [sum([a,b]),1,1,0,0,0];
 case 3:return [sum([a,-b]),1,-1,0,0,0];
 case 4:return [mul(a,b),b,a,0,1,0];
 case 5:return [-a,-1,0,0,0,0];
 case 6:{const y=div(a,b),p=div(1,b),q=-div(y,b),h=-div(p,b);return [y,p,q,0,h,-div(mul(2,q),b)];}
 case 7:case 8:if(Math.abs(a)>2**20)throw new RangeError('Trig argument outside range');{
   const s=scalar(Math.sin(a)),c=scalar(Math.cos(a));return op===7?[s,c,0,-s,0,0]:[c,-s,0,-c,0,0];}
 case 9:{if(Math.abs(a)>230)throw new RangeError('Exp argument outside range');const e=scalar(Math.exp(a));return [e,e,0,e,0,0];}
 case 10:{if(!(a>0))throw new RangeError('Log domain');const p=div(1,a);return [scalar(Math.log(a)),p,0,-mul(p,p),0,0];}
 case 11:{if(!(a>0))throw new RangeError('Sqrt derivative domain');const y=scalar(Math.sqrt(a)),p=div(.5,y);return [y,p,0,-div(mul(.5,p),a),0,0];}
 case 12:{const y=pow(a,k),p=k===0?0:mul(k,pow(a,k-1)),h=k===0||k===1?0:mul(k*(k-1),pow(a,k-2));return [y,p,0,h,0,0];}
 default:throw new RangeError('Invalid operator');
 }
}
export function smoothGraph(nodes,inputs,outputs,direction,weights){
 const x=vec(inputs,1,16),v=vec(direction,x.length,x.length),g=graph(nodes,x.length);
 if(!Array.isArray(outputs)||outputs.length<1||outputs.length>16)throw new RangeError('Invalid output list');
 const out=Array.from(outputs,j=>idx(j,0,g.length-1)),w=vec(weights,out.length,out.length);
 const values=[],tangent=[],second=[],locals=[];
 for(const [op,a,b] of g){
   if(op<2){values.push(op===0?scalar(a):x[a]);tangent.push(op===0?0:v[a]);second.push(0);locals.push(null);continue;}
   const binary=[2,3,4,6].includes(op),j=binary?b:a;
   const z=local(op,values[a],values[j],b),[y,p,q,h,k,l]=z;
   const u=tangent[a],r=tangent[j];
   values.push(y);tangent.push(sum([mul(p,u),mul(q,r)]));
   second.push(sum([mul(p,second[a]),mul(q,second[j]),mul(h,u,u),mul(2,k,u,r),mul(l,r,r)]));
   locals.push(z);
 }
 const pending=g.map(()=>[]),dpending=g.map(()=>[]),ip=x.map(()=>[]),dip=x.map(()=>[]);
 out.forEach((j,i)=>pending[j].push(w[i]));
 const adjoints=Array(g.length).fill(0),tangentAdjoints=adjoints.slice();
 for(let i=g.length-1;i>=0;i--){
   const d=sum(pending[i]),dd=sum(dpending[i]);adjoints[i]=d;tangentAdjoints[i]=dd;
   const [op,a,b]=g[i];if(op===0)continue;
   if(op===1){ip[a].push(d);dip[a].push(dd);continue;}
   const [_,p,q,h,k,l]=locals[i],binary=[2,3,4,6].includes(op),j=binary?b:a;
   const u=tangent[a],r=tangent[j];
   pending[a].push(mul(d,p));dpending[a].push(mul(dd,p),mul(d,h,u),mul(d,k,r));
   if(binary){pending[b].push(mul(d,q));dpending[b].push(mul(dd,q),mul(d,k,u),mul(d,l,r));}
 }
 const outputValues=out.map(j=>values[j]),jvp=out.map(j=>tangent[j]),directionalSecond=out.map(j=>second[j]);
 const vjp=ip.map(sum),hvp=dip.map(sum);
 return {values,tangent,second,adjoints,tangentAdjoints,outputValues,jvp,directionalSecond,vjp,hvp,
 weightedValue:sum(outputValues.map((z,i)=>mul(z,w[i]))),weightedDirectionalSecond:sum(directionalSecond.map((z,i)=>mul(z,w[i])))};
}
