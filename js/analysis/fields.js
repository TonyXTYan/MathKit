// Exact sparse polynomial reference in 2D/3D; rational outputs are canonical strings.
const DEN=216000n, MOMENT_DEN=60n;
function integer(x,limit){
  if(!Number.isInteger(x)||Math.abs(x)>limit)throw new RangeError('Expected bounded integer');
  return BigInt(x);
}
function vector(x,n=x?.length){
  if(!Array.isArray(x)||x.length!==n||!(n===2||n===3))throw new RangeError('Expected 2D or 3D vector');
  return Array.from(x,v=>integer(v,100));
}
function polynomial(terms,n){
  if(!Array.isArray(terms)||terms.length>64)throw new RangeError('Expected at most 64 polynomial terms');
  return Array.from(terms,t=>{
    if(!Array.isArray(t)||t.length!==n+1)throw new RangeError('Expected [coefficient,...powers]');
    const c=integer(t[0],1000),e=Array.from(t.slice(1),p=>{
      if(!Number.isInteger(p)||p<0||p>4)throw new RangeError('Expected exponent 0–4');
      return p;
    });
    if(e.reduce((s,v)=>s+v,0)>4)throw new RangeError('Expected total degree <=4');
    return {c,e};
  });
}
function field(f,n){
  if(!Array.isArray(f)||f.length!==n)throw new RangeError('Expected square vector field');
  return Array.from(f,t=>polynomial(t,n));
}
function sign(o){if(o!==1&&o!==-1)throw new RangeError('Orientation must be ±1');return BigInt(o);}
const sum=a=>a.reduce((s,v)=>s+v,0n);
const pow=(x,e)=>x**BigInt(e);
function evalPoly(p,x){return sum(p.map(t=>t.e.reduce((v,e,i)=>v*pow(x[i],e),t.c)));}
function partial(p,j){return p.filter(t=>t.e[j]>0).map(t=>{
  const e=t.e.slice();const c=t.c*BigInt(e[j]);e[j]--;return {c,e};
});}
const string=String;
function gradient(p,x){return x.map((_,j)=>evalPoly(partial(p,j),x));}
export function multivariablePolynomialJet(terms,point){
  const x=vector(point),p=polynomial(terms,x.length),g=gradient(p,x);
  return {value:string(evalPoly(p,x)),gradient:g.map(string),
    hessian:x.map((_,i)=>gradient(partial(p,i),x).map(string))};
}
export function polynomialDirectional(terms,point,direction){
  const x=vector(point),d=vector(direction,x.length),p=polynomial(terms,x.length);
  const derivative=sum(gradient(p,x).map((v,i)=>v*d[i]));
  return {derivative:string(derivative),tangent:string(evalPoly(p,x)+derivative)};
}
function determinant(j){
  if(j.length===2)return j[0][0]*j[1][1]-j[0][1]*j[1][0];
  return j[0][0]*(j[1][1]*j[2][2]-j[1][2]*j[2][1])
    -j[0][1]*(j[1][0]*j[2][2]-j[1][2]*j[2][0])+j[0][2]*(j[1][0]*j[2][1]-j[1][1]*j[2][0]);
}
export function fieldJet(components,point){
  const x=vector(point),n=x.length,f=field(components,n),j=f.map(p=>gradient(p,x));
  const curl=n===2?[j[1][0]-j[0][1]]:[j[2][1]-j[1][2],j[0][2]-j[2][0],j[1][0]-j[0][1]];
  return {value:f.map(p=>string(evalPoly(p,x))),jacobian:j.map(r=>r.map(string)),
    divergence:string(sum(j.map((r,i)=>r[i]))),curl:curl.map(string),determinant:string(determinant(j))};
}
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a;}
function rational(n){const g=gcd(n,DEN),d=DEN/g;return d===1n?string(n/g):string(n/g)+'/'+d;}
function bounds(lower,upper,n=lower?.length){
  const lo=vector(lower,n),hi=vector(upper,n);
  if(lo.some((x,i)=>x>=hi[i]))throw new RangeError('Expected strictly increasing bounds');
  return [lo,hi];
}
// Numerator at fixed denominator 60^3. LCM(1,...,5)=60.
function scaledIntegral(p,lo,hi,axes){
  return sum(p.map(t=>t.e.reduce((v,e,i)=>{
    if(!axes.includes(i))return v*pow(lo[i],e);
    return v*(pow(hi[i],e+1)-pow(lo[i],e+1))*(MOMENT_DEN/BigInt(e+1));
  },t.c*pow(MOMENT_DEN,3-axes.length))));
}
export function polynomialBoxIntegral(terms,lower,upper){
  const [lo,hi]=bounds(lower,upper),p=polynomial(terms,lo.length);
  return rational(scaledIntegral(p,lo,hi,lo.map((_,i)=>i)));
}
function face(p,lo,hi,fixedAxis,at,axes){
  const x=lo.slice();x[fixedAxis]=at;return scaledIntegral(p,x,hi,axes);
}
function rectangleCore(f,lo,hi,i,j,o,withFlux){
  const edge=[face(f[i],lo,hi,j,lo[j],[i]),face(f[j],lo,hi,i,hi[i],[j]),
    -face(f[i],lo,hi,j,hi[j],[i]),-face(f[j],lo,hi,i,lo[i],[j])].map(v=>v*o);
  const curl=(scaledIntegral(partial(f[j],i),lo,hi,[i,j])-scaledIntegral(partial(f[i],j),lo,hi,[i,j]))*o;
  const result={circulation:rational(sum(edge)),curlIntegral:rational(curl),circulationEdges:edge.map(rational)};
  if(withFlux){
    const flux=[-face(f[j],lo,hi,j,lo[j],[i]),face(f[i],lo,hi,i,hi[i],[j]),
      face(f[j],lo,hi,j,hi[j],[i]),-face(f[i],lo,hi,i,lo[i],[j])].map(v=>v*o);
    const div=(scaledIntegral(partial(f[i],i),lo,hi,[i,j])+scaledIntegral(partial(f[j],j),lo,hi,[i,j]))*o;
    Object.assign(result,{flux:rational(sum(flux)),divergenceIntegral:rational(div),fluxEdges:flux.map(rational)});
  }
  return result;
}
/** CCW circulation and outward flux for orientation +1. */
export function rectangleTheorems(components,lower,upper,orientation=1){
  const [lo,hi]=bounds(lower,upper,2);
  return rectangleCore(field(components,2),lo,hi,0,1,sign(orientation),true);
}
/** Box faces ordered -x,+x,-y,+y,-z,+z. */
export function boxTheorem(components,lower,upper,orientation=1){
  const [lo,hi]=bounds(lower,upper,3),f=field(components,3),o=sign(orientation),axes=[0,1,2];
  const flux=axes.flatMap(i=>[-face(f[i],lo,hi,i,lo[i],axes.filter(j=>j!==i)),
    face(f[i],lo,hi,i,hi[i],axes.filter(j=>j!==i))]).map(v=>v*o);
  const div=sum(axes.map(i=>scaledIntegral(partial(f[i],i),lo,hi,axes)))*o;
  return {flux:rational(sum(flux)),divergenceIntegral:rational(div),faceFlux:flux.map(rational)};
}
/** Normal axis is zero-based; lower/upper are along cyclic tangent axes. */
export function stokesRectangle(components,axis,fixed,lower,upper,orientation=1){
  if(!Number.isInteger(axis)||axis<0||axis>2)throw new RangeError('Expected normal axis 0–2');
  const [a,b]=bounds(lower,upper,2),z=integer(fixed,100),lo=[z,z,z],hi=[z,z,z];
  const i=(axis+1)%3,j=(axis+2)%3;
  lo[i]=a[0];lo[j]=a[1];hi[i]=b[0];hi[j]=b[1];
  return rectangleCore(field(components,3),lo,hi,i,j,sign(orientation),false);
}
