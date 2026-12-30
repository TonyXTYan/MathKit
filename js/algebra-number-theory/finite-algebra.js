// Exact finite symmetry and modular arithmetic; all indices are zero-based.
// Composition p∘q applies q first. Bounded degree 1..5, generators <=12.
function integer(x,lo,hi,label){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError(label);return x;}
function permutation(p,n){
  if(!Array.isArray(p)||p.length!==n)throw new RangeError('wrong permutation degree');
  const q=Array.from(p,x=>integer(x,0,n-1,'permutation image'));
  if(new Set(q).size!==n)throw new RangeError('permutation images must be distinct');
  return q;
}
const degree=n=>integer(n,1,5,'degree in [1,5]');
const id=n=>Array.from({length:n},(_,i)=>i);
const compose=(p,q)=>q.map(i=>p[i]);
function inverse(p){const a=Array(p.length);p.forEach((i,j)=>{a[i]=j;});return a;}
export function permutationCompose(p,q){
  if(!Array.isArray(p))throw new RangeError('permutation required');
  const n=degree(p.length);return compose(permutation(p,n),permutation(q,n));
}
export function permutationInverse(p){
  if(!Array.isArray(p))throw new RangeError('permutation required');
  return inverse(permutation(p,degree(p.length)));
}
const key=p=>p.join(',');
const sortedUnique=xs=>[...new Set(xs)].sort((a,b)=>a-b);
function partition(n,cls){
  const visited=new Set(),out=[];
  for(let i=0;i<n;i++)if(!visited.has(i)){
    const c=sortedUnique(cls(i));c.forEach(j=>visited.add(j));out.push(c);
  }
  return out;
}
export function finitePermutationGroup(n,generators){
  degree(n);
  if(!Array.isArray(generators)||generators.length>12)throw new RangeError('at most twelve generators');
  const gs=Array.from(generators,g=>permutation(g,n));
  const elements=[id(n)],lookup=new Map([[key(elements[0]),0]]);
  // All products by generators, breadth-first; identity first; order stable.
  for(let i=0;i<elements.length;i++)for(const g of gs){
    const q=compose(elements[i],g),k=key(q);
    if(!lookup.has(k)){
      if(elements.length>=120)throw new Error('permutation closure bound exceeded');
      lookup.set(k,elements.length);elements.push(q);
    }
  }
  const at=p=>{const v=lookup.get(key(p));if(v===undefined)throw new Error('closure violation');return v;};
  const table=elements.map(p=>elements.map(q=>at(compose(p,q))));
  const inverses=elements.map(p=>at(inverse(p)));
  const size=elements.length;
  const orbits=partition(n,i=>elements.map(p=>p[i]));
  const conjugacyClasses=partition(size,i=>elements.map((_,g)=>table[table[g][i]][inverses[g]]));
  const abelian=table.every((r,i)=>r.every((x,j)=>x===table[j][i]));
  return {degree:n,elements,table,identity:0,inverses,orbits,conjugacyClasses,abelian};
}
export function finitePermutationSubgroup(n,generators,subset){
  const group=finitePermutationGroup(n,generators),{table,inverses,elements}=group,size=elements.length;
  if(!Array.isArray(subset)||subset.length>size)throw new RangeError('subgroup indices');
  const h=Array.from(subset,x=>integer(x,0,size-1,'subgroup index'));
  const H=new Set(h);if(H.size!==h.length)throw new RangeError('duplicate subgroup index');
  const isSubgroup=H.has(0)&&h.every(i=>H.has(inverses[i])&&h.every(j=>H.has(table[i][j])));
  if(!isSubgroup)return {isSubgroup:false,normal:false,leftCosets:[],rightCosets:[],quotientTable:null};
  const leftCosets=partition(size,g=>h.map(i=>table[g][i]));
  const rightCosets=partition(size,g=>h.map(i=>table[i][g]));
  const normal=h.every(i=>elements.every((_,g)=>H.has(table[table[g][i]][inverses[g]])));
  let quotientTable=null;
  if(normal){
    const idx=Array(size);leftCosets.forEach((c,i)=>c.forEach(j=>{idx[j]=i;}));
    quotientTable=leftCosets.map(c=>leftCosets.map(d=>idx[table[c[0]][d[0]]]));
  }
  return {isSubgroup,normal,leftCosets,rightCosets,quotientTable};
}
export function exactGcd(a,b){
  a=integer(a,-1000000,1000000,'gcd input');b=integer(b,-1000000,1000000,'gcd input');
  a=Math.abs(a);b=Math.abs(b);
  while(b!==0){const r=a%b;a=b;b=r;}
  return a;
}
const modulus=m=>integer(m,2,64,'modulus in [2,64]');
const mod=(a,m)=>((a%m)+m)%m;
const residue=(a,m)=>mod(integer(a,-1000000,1000000,'residue input'),m);
function invMod(a,m){for(let b=0;b<m;b++)if(a*b%m===1)return b;return null;}
export function modularArithmetic(m,a,b){
  modulus(m);a=residue(a,m);b=residue(b,m);
  return {a,b,sum:(a+b)%m,product:a*b%m,negative:mod(-a,m),gcd:exactGcd(a,m),inverse:invMod(a,m)};
}
export function finiteModularRing(m){
  modulus(m);const r=id(m),inverses=r.map(a=>invMod(a,m));
  return {modulus:m,add:r.map(a=>r.map(b=>(a+b)%m)),multiply:r.map(a=>r.map(b=>a*b%m)),
    inverses,units:r.filter(a=>inverses[a]!==null),field:r.slice(1).every(a=>inverses[a]!==null)};
}
// Check any supplied finite operation table; malformed indices throw,
// well-formed but non-group tables return false.
export function checkFiniteGroupTable(table,identityIndex,inverses){
  if(!Array.isArray(table))throw new RangeError('table required');
  const n=integer(table.length,1,120,'table order'),e=integer(identityIndex,0,n-1,'identity index');
  const row=r=>{if(!Array.isArray(r)||r.length!==n)throw new RangeError('table row length');return Array.from(r,x=>integer(x,0,n-1,'table index'));};
  const t=Array.from(table,row),inv=row(inverses);
  for(let a=0;a<n;a++){
    if(t[e][a]!==a||t[a][e]!==a||t[inv[a]][a]!==e||t[a][inv[a]]!==e)return false;
    for(let b=0;b<n;b++)for(let c=0;c<n;c++)if(t[t[a][b]][c]!==t[a][t[b][c]])return false;
  }
  return true;
}
