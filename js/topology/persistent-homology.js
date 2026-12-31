// Exact GF(2) filtered simplicial reduction, with chain-level witnesses.
import {simplicialHomology} from './simplicial-homology.js';
const bit=i=>1n<<BigInt(i), key=s=>s.join(','), top=m=>m.toString(2).length-1;
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function array(x,lo,hi){if(!Array.isArray(x)||x.length<lo||x.length>hi)throw new RangeError('shape');return Array.from(x);}
const lex=(a,b)=>{for(let i=0;i<Math.min(a.length,b.length);i++)if(a[i]!==b[i])return a[i]-b[i];return a.length-b.length;};
const support=(m,n)=>Array.from({length:n},(_,i)=>i).filter(i=>(m&bit(i))!==0n);
function apply(columns,m){let r=0n;while(m){const i=top(m);r^=columns[i];m^=bit(i);}return r;}
/** Generating [simplex,level] pairs: faces inherit minimum cofacet birth. Zero-based global chain indices. */
export function persistentSimplicialHomology(filteredFacets){
 const facets=array(filteredFacets,0,32).map(raw=>{const [s,l]=array(raw,2,2);return [array(s,1,3).map(x=>integer(x,0,31)).sort((a,b)=>a-b),integer(l,-1000,1000)];});
 const parent=simplicialHomology(facets.map(([s])=>s));
 const simplices=parent.simplices.flatMap((ss,dimension)=>ss.map((simplex,local)=>({simplex,dimension,local,level:Math.min(...facets.filter(([f])=>simplex.every(x=>f.includes(x))).map(([,l])=>l))})));
 if(simplices.length>120)throw new RangeError('global simplex cap');
 simplices.sort((a,b)=>a.level-b.level||a.dimension-b.dimension||lex(a.simplex,b.simplex));
 const n=simplices.length, index=new Map(simplices.map((s,i)=>[key(s.simplex),i]));
 const D=simplices.map(({simplex,dimension,local},j)=>{
  if(!dimension)return 0n;
  let m=0n;for(const [i] of parent.boundaryMatrices[dimension-1][local]){
   const k=index.get(key(parent.simplices[dimension-1][i]));if(!(k<j))throw new Error('filtration order');m^=bit(k);
  }return m;});
 const R=[],V=[],pivot=Array(n).fill(-1);
 for(let j=0;j<n;j++){
  let r=D[j],v=bit(j),steps=0;
  if(apply(D,r)!==0n)throw new Error('chain condition');
  while(r&&pivot[top(r)]!==-1){
   const p=top(r),k=pivot[p];r^=R[k];v^=V[k];
   if((r&&top(r)>=p)||++steps>n)throw new Error('pivot descent');
  }
  if(apply(D,v)!==r||top(v)!==j)throw new Error('companion certificate');
  if(r){const i=top(r);if(i>=j||R[i]!==0n||simplices[i].dimension+1!==simplices[j].dimension)throw new Error('pair certificate');pivot[i]=j;}
  R.push(r);V.push(v);
 }
 const intervals=[];
 for(let i=0;i<n;i++)if(R[i]===0n){
  const j=pivot[i], s=simplices[i], finite=j!==-1, rep=finite?R[j]:V[i];
  if(top(rep)!==i||apply(D,rep)!==0n)throw new Error('cycle certificate');
  if(!finite){let r=rep;while(r&&pivot[top(r)]!==-1)r^=R[pivot[top(r)]];if(!r)throw new Error('nonboundary certificate');}
  const deathLevel=finite?simplices[j].level:null;
  intervals.push({dimension:s.dimension,birthIndex:i,birthLevel:s.level,deathIndex:finite?j:null,deathLevel,status:finite?(deathLevel===s.level?'ephemeral':'finite'):'infinite',representative:support(rep,n),boundingWitness:finite?support(V[j],n):null});
 }
 const bettiAtLevels=[...new Set(simplices.map(s=>s.level))].map(level=>{
  const betti=[0,0,0];for(const b of intervals)if(b.birthLevel<=level&&(b.deathLevel===null||level<b.deathLevel))betti[b.dimension]++;
  const expected=simplicialHomology(facets.filter(([,l])=>l<=level).map(([s])=>s)).betti;
  if(expected.some((x,i)=>x!==betti[i]))throw new Error('level Betti certificate');
  return {level,betti};
 });
 return {simplices:simplices.map(({simplex,dimension,level})=>({simplex,dimension,level})),boundaryColumns:D.map(m=>support(m,n)),reducedColumns:R.map(m=>support(m,n)),companionColumns:V.map(m=>support(m,n)),intervals,bettiAtLevels};
}
