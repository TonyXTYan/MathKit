// Exact bounded integer affine maps and affine-polynomial exterior algebra.
// All rationals are canonical strings; integer result arrays are exact Numbers.
function checked(a,n){if(!Array.isArray(a)||a.length!==n)throw new RangeError('shape');return Array.from(a,x=>{if(!Number.isSafeInteger(x)||Math.abs(x)>16)throw new RangeError('bounded integer');return x;});}
const det=j=>j[0]*j[3]-j[1]*j[2],adj=j=>[j[3],-j[1],-j[2],j[0]],dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const mv=(j,v)=>[dot(j.slice(0,2),v),dot(j.slice(2),v)];
const tr=j=>[j[0],j[2],j[1],j[3]];
const mm=(j,k)=>{const [a,b]=mv(j,[k[0],k[2]]),[c,d]=mv(j,[k[1],k[3]]);return [a,c,b,d];};
const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),mul=(a,k)=>a.map(x=>x*k);
function chart(x){const j=checked(x,4);if(!det(j))throw new RangeError('singular chart');return j;}
function rat(n,d=1){if(d<0){n=-n;d=-d;}let a=Math.abs(n),b=d;while(b)[a,b]=[b,a%b];n/=a;d/=a;return d===1?String(n):n+'/'+d;}
/** Chart x=J t+b, tangent v in t, covector c in x. */
export function affineChartGeometry(matrix,offset,point,vector,covector){
 const j=chart(matrix),b=checked(offset,2),t=checked(point,2),v=checked(vector,2),c=checked(covector,2),d=det(j);
 const x=add(mv(j,t),b),V=mv(j,v),C=mv(tr(j),c),G=mm(tr(j),j);
 return {determinant:d,orientation:Math.sign(d),image:x,inverse:adj(j).map(x=>rat(x,d)),inverseOffset:mul(mv(adj(j),b),-1).map(x=>rat(x,d)),pushforward:V,pullback:C,metric:G,
  ambientPairing:dot(c,V),chartPairing:dot(C,v),ambientNormSquared:dot(V,V),chartNormSquared:dot(v,mv(G,v)),metricDeterminant:det(G)};
}
/** Coordinates in map A to coordinates in map B covering the same affine plane. */
export function affineChartTransition(matrixA,offsetA,matrixB,offsetB){
 const A=chart(matrixA),a=checked(offsetA,2),B=chart(matrixB),b=checked(offsetB,2),d=det(B),L=adj(B);
 return {linear:mm(L,A).map(x=>rat(x,d)),offset:mv(L,sub(a,b)).map(x=>rat(x,d)),determinant:rat(det(A),d)};
}
// Affine scalar [1,x,y], quadratic [1,x,y,x²,xy,y²].
const polynomial=(a,b)=>[a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[2]*b[0],a[1]*b[1],a[1]*b[2]+a[2]*b[1],a[2]*b[2]];
const wedge=(a,b)=>sub(polynomial(a.slice(0,3),b.slice(3)),polynomial(a.slice(3),b.slice(0,3)));
const derivative=a=>a[4]-a[2];
function pull(j,b,a){
 const U=[a[0]+a[1]*b[0]+a[2]*b[1],a[1]*j[0]+a[2]*j[2],a[1]*j[1]+a[2]*j[3]];
 const V=[a[3]+a[4]*b[0]+a[5]*b[1],a[4]*j[0]+a[5]*j[2],a[4]*j[1]+a[5]*j[3]];
 return [...add(mul(U,j[0]),mul(V,j[2])),...add(mul(U,j[1]),mul(V,j[3]))];
}
function substitute(j,b,w){
 const X=[b[0],j[0],j[1]],Y=[b[1],j[2],j[3]];
 const terms=[[1,0,0,0,0,0],[...X,0,0,0],[...Y,0,0,0],polynomial(X,X),polynomial(X,Y),polynomial(Y,Y)];
 return terms.reduce((s,t,i)=>add(s,mul(t,w[i])),[0,0,0,0,0,0]);
}
function boundary(j,b,a){
 const vertices=[[0,0],[1,0],[1,1],[0,1]].map(v=>add(mv(j,v),b));
 return vertices.reduce((s,x,i)=>{const y=vertices[(i+1)%4],delta=sub(y,x),X=add(x,y);return s+delta[0]*(2*a[0]+a[1]*X[0]+a[2]*X[1])+delta[1]*(2*a[3]+a[4]*X[0]+a[5]*X[1]);},0);
}
/** Two affine one-forms in ambient x,y; pull back to chart parameters. */
export function affineExteriorForms(matrix,offset,first,second){
 const j=chart(matrix),b=checked(offset,2),a=checked(first,6),c=checked(second,6),d=det(j),A=pull(j,b,a),C=pull(j,b,c),w=wedge(a,c);
 return {wedge:w,firstPullback:A,secondPullback:C,pullbackWedge:mul(substitute(j,b,w),d),wedgeAfter:wedge(A,C),
  derivative:derivative(a),derivativeAfter:derivative(A),pullbackDerivative:d*derivative(a),boundaryIntegral:rat(boundary(j,b,a),2),areaIntegral:rat(d*derivative(a))};
}
