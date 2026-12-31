// Bounded exact Smith normal form and integral chain homology.
// All internal arithmetic uses BigInt; output integers are bounded and safe.
const CAP=2n**20n,FUEL=512,abs=x=>x<0n?-x:x;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError("bounded integer");return x;}
function dim(x){return integer(x,0,5);}
function matrix(rows,cols,data){return {rows,cols,data};}
function input(rows,cols,data){
 rows=dim(rows);cols=dim(cols);
 if(!Array.isArray(data)||data.length!==rows*cols)throw new RangeError("flat row-major shape");
 return matrix(rows,cols,Array.from(data,x=>BigInt(integer(x,-32,32))));
}
const get=(a,i,j)=>a.data[i*a.cols+j];
const set=(a,i,j,x)=>{a.data[i*a.cols+j]=x;};
const copy=a=>matrix(a.rows,a.cols,a.data.slice());
function eye(n){const a=matrix(n,n,Array(n*n).fill(0n));for(let i=0;i<n;i++)set(a,i,i,1n);return a;}
const out=a=>({rows:a.rows,cols:a.cols,data:a.data.map(Number)});
function bounded(a){if(a.data.some(x=>abs(x)>CAP))throw new RangeError("Smith intermediate cap exceeded");return a;}
function mm(a,b){
 if(a.cols!==b.rows)throw new Error("matrix shape invariant");const c=matrix(a.rows,b.cols,Array(a.rows*b.cols).fill(0n));
 for(let i=0;i<a.rows;i++)for(let j=0;j<b.cols;j++){let t=0n;for(let k=0;k<a.cols;k++)t+=get(a,i,k)*get(b,k,j);set(c,i,j,t);}return c;
}
const eq=(a,b)=>a.rows===b.rows&&a.cols===b.cols&&a.data.every((x,i)=>x===b.data[i]);
function rowSwap(a,i,j){for(let k=0;k<a.cols;k++){const t=get(a,i,k);set(a,i,k,get(a,j,k));set(a,j,k,t);}}
function colSwap(a,i,j){for(let k=0;k<a.rows;k++){const t=get(a,k,i);set(a,k,i,get(a,k,j));set(a,k,j,t);}}
function rowAdd(a,i,j,q){for(let k=0;k<a.cols;k++)set(a,i,k,get(a,i,k)+q*get(a,j,k));}
function colAdd(a,i,j,q){for(let k=0;k<a.rows;k++)set(a,k,i,get(a,k,i)+q*get(a,k,j));}
function rowNeg(a,i){for(let k=0;k<a.cols;k++)set(a,i,k,-get(a,i,k));}
function colNeg(a,j){for(let i=0;i<a.rows;i++)set(a,i,j,-get(a,i,j));}
function smith(original){
 bounded(original);const a=copy(original),u=eye(a.rows),ui=eye(a.rows),v=eye(a.cols),vi=eye(a.cols),ops=[];
 function record(kind,target,source,multiple,matrices){
  if(ops.length>=FUEL)throw new RangeError("Smith operation fuel exceeded");
  for(const q of matrices)bounded(q);
  ops.push({kind,target,source,multiple:Number(multiple)});
 }
 function rs(i,j){if(i===j)return;rowSwap(a,i,j);rowSwap(u,i,j);colSwap(ui,i,j);record("row-swap",i,j,0n,[a,u,ui]);}
 function cs(i,j){if(i===j)return;colSwap(a,i,j);colSwap(v,i,j);rowSwap(vi,i,j);record("column-swap",i,j,0n,[a,v,vi]);}
 function ra(i,j,q){if(q===0n)return;rowAdd(a,i,j,q);rowAdd(u,i,j,q);colAdd(ui,j,i,-q);record("row-add",i,j,q,[a,u,ui]);}
 function ca(i,j,q){if(q===0n)return;colAdd(a,i,j,q);colAdd(v,i,j,q);rowAdd(vi,j,i,-q);record("column-add",i,j,q,[a,v,vi]);}
 function rn(i){rowNeg(a,i);rowNeg(u,i);colNeg(ui,i);record("row-negate",i,i,-1n,[a,u,ui]);}
 const limit=Math.min(a.rows,a.cols);let rank=0;
 for(let k=0;k<limit;k++){
  let pivot=null;
  for(let i=k;i<a.rows;i++)for(let j=k;j<a.cols;j++){const x=get(a,i,j);if(x!==0n&&(!pivot||abs(x)<pivot[2]))pivot=[i,j,abs(x)];}
  if(pivot===null)break;
  rs(k,pivot[0]);cs(k,pivot[1]);
  while(true){
   const p=get(a,k,k);if(p===0n)throw new Error("zero pivot invariant");
   let i=k+1;while(i<a.rows&&get(a,i,k)===0n)i++;
   if(i<a.rows){ra(i,k,-(get(a,i,k)/p));if(get(a,i,k)!==0n)rs(i,k);continue;}
   let j=k+1;while(j<a.cols&&get(a,k,j)===0n)j++;
   if(j<a.cols){ca(j,k,-(get(a,k,j)/p));if(get(a,k,j)!==0n)cs(j,k);continue;}
   let bad=-1;for(let r=k+1;r<a.rows&&bad<0;r++)for(let c=k+1;c<a.cols;c++)if(get(a,r,c)%p!==0n){bad=r;break;}
   if(bad>=0){ra(k,bad,1n);continue;}
   if(p<0n)rn(k);rank++;break;
  }
 }
 const diagonal=Array.from({length:limit},(_,i)=>get(a,i,i));
 if(!eq(mm(mm(u,original),v),a)||!eq(mm(u,ui),eye(a.rows))||!eq(mm(ui,u),eye(a.rows))||!eq(mm(v,vi),eye(a.cols))||!eq(mm(vi,v),eye(a.cols)))throw new Error("unimodular transform certificate");
 for(let i=0;i<a.rows;i++)for(let j=0;j<a.cols;j++)if(i!==j&&get(a,i,j)!==0n)throw new Error("non diagonal Smith result");
 if(diagonal.some((x,i)=>i<rank?x<=0n||(i>0&&x%diagonal[i-1]!==0n):x!==0n))throw new Error("Smith divisibility certificate");
 return {a,u,ui,v,vi,rank,diagonal,ops};
}
function publish(s){return {diagonalMatrix:out(s.a),diagonal:s.diagonal.map(Number),rank:s.rank,rowTransform:out(s.u),rowInverse:out(s.ui),columnTransform:out(s.v),columnInverse:out(s.vi),operations:s.ops,certificateValid:true};}
export function smithNormalForm(rows,cols,data){return publish(smith(input(rows,cols,data)));}
function submatrix(a,r0,r1,c0,c1){const data=[];for(let i=r0;i<r1;i++)for(let j=c0;j<c1;j++)data.push(get(a,i,j));return matrix(r1-r0,c1-c0,data);}
function col(a,j){return submatrix(a,0,a.rows,j,j+1);}
export function integralChainHomology(p,n,q,lowerData,upperData){
 p=dim(p);n=dim(n);q=dim(q);const lower=input(p,n,lowerData),upper=input(n,q,upperData);
 if(mm(lower,upper).data.some(x=>x!==0n))throw new RangeError("not a chain complex: lower*upper != 0");
 const s=smith(lower),r=s.rank,k=n-r,K=submatrix(s.v,0,n,r,n),coordinates=bounded(mm(s.vi,upper));
 if(submatrix(coordinates,0,r,0,q).data.some(x=>x!==0n))throw new Error("image outside kernel");
 const C=bounded(submatrix(coordinates,r,n,0,q)),z=smith(C),G=bounded(mm(K,z.ui));
 if(mm(lower,G).data.some(x=>x!==0n))throw new Error("generator cycle certificate");
 const relations=[];
 for(let j=0;j<z.rank;j++){const order=z.diagonal[j],generator=col(G,j),witness=col(z.v,j),lhs=matrix(n,1,generator.data.map(x=>x*order));
  if(!eq(lhs,mm(upper,witness)))throw new Error("integral torsion relation certificate");
  relations.push({index:j,order:Number(order),generator:generator.data.map(Number),witness:witness.data.map(Number)});
 }
 const freeGenerators=Array.from({length:k-z.rank},(_,j)=>col(G,z.rank+j).data.map(Number)),torsionGenerators=relations.filter(v=>v.order>1);
 return {lowerSmith:publish(s),quotientSmith:publish(z),kernelBasis:out(K),imageCoordinates:out(C),coordinateImage:out(coordinates),quotientGenerators:out(G),rankLower:r,rankUpper:z.rank,freeRank:k-z.rank,torsion:torsionGenerators.map(x=>x.order),relations,torsionGenerators,freeGenerators,certificateValid:true};
}
