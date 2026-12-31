// Exact bounded complex finite-group representations. Reuse #108 group checker.
import {checkFiniteGroupTable} from './finite-algebra.js';
const zi=(x,a,b,label)=>{if(!Number.isSafeInteger(x)||x<a||x>b)throw new RangeError(label);return x;};
const add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],conj=([a,b])=>[a,-b],eq=([a,b],[c,d])=>a===c&&b===d,scale=([a,b],s)=>[a*s,b*s],sum=v=>v.reduce(add,[0,0]);
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;}
function rational(a,b){const g=gcd(a,b);return b/g===1?String(a/g):a/g+'/'+b/g;}
const rationalPair=(z,n)=>z.map(x=>rational(x,n));
function readGroup(table,identity,inverses){
 if(!Array.isArray(table))throw new RangeError('table');const n=zi(table.length,1,24,'group order');
 // Inherited checker validates all exact table entries, identity and inverses.
 const row=r=>{if(!Array.isArray(r)||r.length!==n)throw new RangeError('group row');return Array.from(r,x=>zi(x,0,n-1,'group index'));};
 table=Array.from(table,row);inverses=row(inverses);identity=zi(identity,0,n-1,'identity index');
 if(!checkFiniteGroupTable(table,identity,inverses))throw new Error('not a finite group table');
 const classes=[],seen=new Set(),size=n;
 for(let i=0;i<n;i++)if(!seen.has(i)){
  const c=[...new Set(Array.from({length:n},(_,g)=>table[table[g][i]][inverses[g]]))].sort((a,b)=>a-b);
  c.forEach(j=>seen.add(j));classes.push(c);
 }
 return {table,e:identity,inverses,n,size,classes};
}
function readRep(matrices,n){
 if(!Array.isArray(matrices)||matrices.length!==n||!Array.isArray(matrices[0]))throw new RangeError('matrix count');
 const d=zi(matrices[0].length,1,8,'representation dimension');
 const R=Array.from(matrices,M=>{if(!Array.isArray(M)||M.length!==d)throw new RangeError('square matrix shape');
 return Array.from(M,r=>{if(!Array.isArray(r)||r.length!==d)throw new RangeError('square matrix shape');
 return Array.from(r,z=>{if(!Array.isArray(z)||z.length!==2)throw new RangeError('complex pair');return Array.from(z,x=>zi(x,-16,16,'Gaussian integer component'));});});});
 return {R,d};
}
function inner(a,b){return sum(a.map((z,i)=>mul(conj(z),b[i])));}
function certify(g,matrices){
 const {n,e,table,classes}=g,{R,d}=readRep(matrices,n);
 const isId=M=>M.every((r,i)=>r.every((z,j)=>eq(z,[+(i===j),0])));
 if(!isId(R[e]))throw new Error('representation identity failed');
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let i=0;i<d;i++)for(let j=0;j<d;j++){
  const z=sum(R[a][i].map((x,k)=>mul(x,R[b][k][j])));
  if(!eq(z,R[table[a][b]][i][j]))throw new Error('representation product failed at '+[a,b,i,j].join(','));
 }
 const character=R.map(M=>sum(M.map((r,i)=>r[i]))),classCharacter=classes.map(c=>character[c[0]]);
 if(!classes.every((c,i)=>c.every(j=>eq(character[j],classCharacter[i])))||!character.every((x,i)=>eq(conj(x),character[g.inverses[i]])))throw new Error('character conjugacy certificate failed');
 const kernel=R.map((M,i)=>isId(M)?i:-1).filter(i=>i>=0),self=inner(character,character);
 if(self[1]!==0||self[0]%n!==0||self[0]<n)throw new Error('integer character norm certificate failed');
 return {dimension:d,character,classCharacter,kernel,faithful:kernel.length===1,characterNorm:self[0]/n,irreducible:self[0]===n,productEntriesChecked:n*n*d*d,scalarProducts:n*n*d*d*d,certificateValid:true};
}
export function finiteRepresentation(table,identity,inverses,matrices){
 const g=readGroup(table,identity,inverses);
 return {...certify(g,matrices),conjugacyClasses:g.classes};
}
export function finiteCharacterDecomposition(table,identity,inverses,representations,target){
 const g=readGroup(table,identity,inverses),n=g.n;
 if(!Array.isArray(representations)||representations.length<1||representations.length>n)throw new RangeError('candidate representation count');
 const reps=Array.from(representations,R=>certify(g,R)),targetRep=target===undefined?null:certify(g,target),characters=reps.map(r=>r.character);
 const numerators=characters.map(a=>characters.map(b=>inner(a,b)));
 const orthonormal=numerators.every((r,i)=>r.every((z,j)=>eq(z,[i===j?n:0,0])));
 const sumSquaredDimensions=reps.reduce((s,r)=>s+r.dimension*r.dimension,0);
 const complete=orthonormal&&sumSquaredDimensions===n&&reps.length===g.classes.length;
 const regularCharacter=Array.from({length:n},(_,i)=>[i===g.e?n:0,0]);
 function reconstruct(m){return Array.from({length:n},(_,i)=>sum(characters.map((c,k)=>scale(c[i],m[k]))));}
 function multiplicities(c){return characters.map(a=>{const [x,y]=inner(a,c);if(y!==0||x<0||x%n!==0)throw new Error('multiplicity certificate failed');return x/n;});}
 let regularMultiplicities=null,regularReconstruction=null,targetMultiplicities=null,targetReconstruction=null;
 if(complete){
  regularMultiplicities=multiplicities(regularCharacter);regularReconstruction=reconstruct(regularMultiplicities);
  if(!regularMultiplicities.every((x,i)=>x===reps[i].dimension)||!regularCharacter.every((z,i)=>eq(z,regularReconstruction[i])))throw new Error('regular character reconstruction failed');
  if(targetRep!==null){
   targetMultiplicities=multiplicities(targetRep.character);targetReconstruction=reconstruct(targetMultiplicities);
   if(!targetRep.character.every((z,i)=>eq(z,targetReconstruction[i]))||targetMultiplicities.reduce((s,x,i)=>s+x*reps[i].dimension,0)!==targetRep.dimension)throw new Error('target character reconstruction failed');
  }
 }
 return {order:n,conjugacyClasses:g.classes,representations:reps,innerProducts:numerators.map(r=>r.map(z=>rationalPair(z,n))),orthonormal,sumSquaredDimensions,complete,regularCharacter,regularMultiplicities,regularReconstruction,target:targetRep,targetMultiplicities,targetReconstruction,certificateValid:true};
}
