// Exact finite oriented simplicial boundaries and F2 homology certificates.
function int(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function arr(x,lo,hi){if(!Array.isArray(x)||x.length<lo||x.length>hi)throw new RangeError('shape');return Array.from(x);}
const lex=(a,b)=>{for(let i=0;i<Math.min(a.length,b.length);i++)if(a[i]!==b[i])return a[i]-b[i];return a.length-b.length;};
const key=a=>a.join(','),bit=i=>1n<<BigInt(i),has=(x,i)=>(x&bit(i))!==0n;
function support(x,n){return Array.from({length:n},(_,i)=>i).filter(i=>has(x,i));}
const mask=c=>c.reduce((m,[i])=>m^bit(i),0n);
function closure(facets){
 const sets=Array.from({length:3},()=>new Map());
 for(const raw of arr(facets,0,32)){
  const f=arr(raw,1,3).map(x=>int(x,0,31)).sort((a,b)=>a-b);
  if(new Set(f).size!==f.length)throw new RangeError('duplicate vertex in simplex');
  for(let m=1;m<(1<<f.length);m++){const v=f.filter((_,i)=>(m&(1<<i))!==0);sets[v.length-1].set(key(v),v);}
 }
 return sets.map(s=>Array.from(s.values()).sort(lex));
}
function boundary(domain,range){
 const index=new Map(range.map((v,i)=>[key(v),i]));
 return domain.map(v=>v.map((_,i)=>[index.get(key(v.filter((_,j)=>j!==i))),i%2===0?1:-1]).sort((a,b)=>a[0]-b[0]));
}
function checkChain(b1,b2,n){
 for(const col of b2){const v=Array(n).fill(0);for(const [i,s] of col)for(const [j,t] of b1[i])v[j]+=s*t;if(v.some(x=>x!==0))throw new Error('integer boundary squared certificate');}
}
function insert(v,basis,n,combo=0n){
 for(let p=n-1;p>=0;p--)if(has(v,p)){
  if(basis[p]){v^=basis[p][0];combo^=basis[p][1];}
  else{basis[p]=[v,combo];return {independent:true,combo};}
 }
 return {independent:false,combo};
}
function reduction(columns,n){
 const basis=Array(n).fill(null),image=[],kernel=[];
 for(let j=0;j<columns.length;j++){
  const r=insert(columns[j],basis,n,bit(j));
  if(r.independent)image.push(columns[j]);else kernel.push(r.combo);
 }
 return {image,kernel};
}
/** Facets generate a 0–2D abstract complex, canonical ascending orientation. */
export function simplicialHomology(facets){
 const simplices=closure(facets),[v,e,t]=simplices,n=[v.length,e.length,t.length];
 const b1=boundary(e,v),b2=boundary(t,e);checkChain(b1,b2,n[0]);
 const red=[reduction(Array(n[0]).fill(0n),0),reduction(b1.map(mask),n[0]),reduction(b2.map(mask),n[1]),reduction([],n[2])];
 const H=[],C=[],B=[],betti=[];
 for(let k=0;k<3;k++){
  const piv=Array(n[k]).fill(null),image=red[k+1].image,kernel=red[k].kernel,rep=[];
  for(const m of image)if(!insert(m,piv,n[k]).independent)throw new Error('boundary basis certificate');
  for(const m of kernel)if(insert(m,piv,n[k]).independent)rep.push(m);
  if(rep.length!==n[k]-red[k].image.length-image.length)throw new Error('rank/nullity certificate');
  H.push(rep.map(m=>support(m,n[k])));C.push(kernel.map(m=>support(m,n[k])));B.push(image.map(m=>support(m,n[k])));betti.push(rep.length);
 }
 const euler=n[0]-n[1]+n[2];if(euler!==betti[0]-betti[1]+betti[2])throw new Error('Euler certificate');
 return {simplices,boundaryMatrices:[b1,b2],ranks:[red[1].image.length,red[2].image.length],betti,euler,cycleBasis:C,boundaryBasis:B,homologyRepresentatives:H};
}
/** Degree of a closed simplicial edge path into the oriented N-cycle. */
export function simplicialCircleDegree(size,path){
 const n=int(size,3,32),p=arr(path,2,257).map(x=>int(x,0,n-1));
 if(p[0]!==p.at(-1))throw new RangeError('path must be explicitly closed');
 const steps=[],edgeCoefficients=Array(n).fill(0);
 for(let i=1;i<p.length;i++){const a=p[i-1],b=p[i];
  if(a===b)steps.push(0);
  else if((a+1)%n===b){steps.push(1);edgeCoefficients[a]++;}
  else if((b+1)%n===a){steps.push(-1);edgeCoefficients[b]--;}
  else throw new RangeError('not a target edge');
 }
 const netSteps=steps.reduce((s,x)=>s+x,0),degree=netSteps/n;
 if(!Number.isInteger(degree)||edgeCoefficients.some(c=>c!==degree))throw new Error('degree certificate');
 return {steps,edgeCoefficients,degree,collapsedEdges:steps.filter(x=>x===0).length,netSteps};
}
