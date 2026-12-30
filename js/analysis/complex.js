// Checked complex arithmetic and bounded exact polygon geometry.
// Points share the Fourier backend's {x,y} convention.
const LIMIT=1e100, GEOMETRY_LIMIT=1e6, MAX_VERTICES=256;
function finite(x){if(!Number.isFinite(x))throw new RangeError('Non-finite complex arithmetic');return x;}
function point(z){
  if (!Number.isFinite(z?.x)||!Number.isFinite(z?.y)||Math.abs(z.x)>LIMIT||Math.abs(z.y)>LIMIT)
    throw new RangeError('Expected bounded finite complex coordinates');
  return {x:z.x,y:z.y};
}
function c(x,y){return {x:finite(x),y:finite(y)};}
const zero=()=>c(0,0);
const add=(a,b)=>c(a.x+b.x,a.y+b.y);
const sub=(a,b)=>c(a.x-b.x,a.y-b.y);
const mul=(a,b)=>c(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);
const scaled=(a,s)=>c(a.x*s,a.y*s);
// Pure-axis division needs no mixed products. Reject unresolved nonzero
// subnormal intermediates in the mixed path rather than losing components.
const MIN_NORMAL=2**-1022;
function resolved(x,r){if(x!==0&&Math.abs(r)<MIN_NORMAL)throw new RangeError('Unresolved subnormal complex division');return r;}
function divProduct(x,y){const r=x*y;return x!==0&&y!==0?resolved(x,r):r;}
function div(a,b){
  const s=Math.max(Math.abs(b.x),Math.abs(b.y));
  if(s===0)throw new RangeError('Complex division by zero');
  if(b.y===0)return c(a.x/b.x,a.y/b.x);
  if(b.x===0)return c(a.y/b.y,-a.x/b.y);
  const u=resolved(b.x,b.x/s),v=resolved(b.y,b.y/s),n=u*u+v*v,ar=a.x/s,ai=a.y/s;
  if(Number.isFinite(ar)&&Number.isFinite(ai)){
    resolved(a.x,ar);resolved(a.y,ai);
    return c(divProduct(ar,u/n)+divProduct(ai,v/n),divProduct(ai,u/n)-divProduct(ar,v/n));
  }
  const t=Math.max(Math.abs(a.x),Math.abs(a.y));
  if(t===0)return zero();
  const x=resolved(a.x,a.x/t),y=resolved(a.y,a.y/t),ratio=t/s;
  const re=(divProduct(x,u)+divProduct(y,v))/n,im=(divProduct(y,u)-divProduct(x,v))/n;
  // Avoid squaring the original denominator or overflowing numerator/divisor ratio.
  return c(Number.isFinite(ratio)?re*ratio:divProduct(re,t)/s,Number.isFinite(ratio)?im*ratio:divProduct(im,t)/s);
}
export const complexAdd=(a,b)=>add(point(a),point(b));
export const complexMultiply=(a,b)=>mul(point(a),point(b));
export const complexDivide=(a,b)=>div(point(a),point(b));
export function complexBranch(z){
  const {x,y}=point(z);return x===0&&y===0?'zero':x<0&&y===0?'cut':'regular';
}
export function complexLog(z){
  const {x,y}=point(z),m=Math.max(Math.abs(x),Math.abs(y));
  if(m===0)throw new RangeError('Logarithm undefined at zero');
  return c(Math.log(m)+Math.log(Math.hypot(x/m,y/m)),x<0&&y===0?Math.PI:Math.atan2(y,x));
}
export function complexSqrt(z){
  const {x,y}=point(z),m=Math.max(Math.abs(x),Math.abs(y));
  if(m===0)return zero();
  // Scale the modulus calculation before taking square roots.
  const r=Math.hypot(x/m,y/m);
  if(x>=0){const t=Math.sqrt(m)*Math.sqrt((r+x/m)/2);return c(t,y/(2*t));}
  const t=Math.sqrt(m)*Math.sqrt((r-x/m)/2);
  return c(Math.abs(y)/(2*t),y<0?-t:t);
}
export function complexExp(z){
  const {x,y}=point(z);
  if(Math.abs(x)>700||Math.abs(y)>1e6)throw new RangeError('Expected |Re z| <= 700 and |Im z| <= 1e6');
  const r=Math.exp(x);return c(r*Math.cos(y),r*Math.sin(y));
}
function polynomial(coefficients,z){
  if(!Array.isArray(coefficients)||coefficients.length<1||coefficients.length>33)
    throw new RangeError('Expected 1–33 coefficients in ascending powers');
  const a=Array.from(coefficients,point);
  let value=a[a.length-1],derivative=zero();
  for(let j=a.length-2;j>=0;j--){derivative=add(mul(derivative,z),value);value=add(mul(value,z),a[j]);}
  return {value,derivative};
}
export function complexPolynomial(coefficients,z){return polynomial(coefficients,point(z));}
export function complexRational(numerator,denominator,z){
  const w=point(z),p=polynomial(numerator,w),q=polynomial(denominator,w);
  const value=div(p.value,q.value);
  return {value,derivative:div(sub(p.derivative,mul(value,q.derivative)),q.value)};
}
export function mobiusMap(a,b,c0,d,z){
  a=point(a);b=point(b);c0=point(c0);d=point(d);z=point(z);
  const determinant=sub(mul(a,d),mul(b,c0));
  if(determinant.x===0&&determinant.y===0)throw new RangeError('Degenerate Möbius map');
  const denominator=add(mul(c0,z),d),value=div(add(mul(a,z),b),denominator);
  return {value,derivative:div(div(determinant,denominator),denominator)};
}

function integerPoint(z){
  if (!Number.isInteger(z?.x)||!Number.isInteger(z?.y)||Math.abs(z.x)>GEOMETRY_LIMIT||Math.abs(z.y)>GEOMETRY_LIMIT)
    throw new RangeError('Expected integer geometry coordinates in [-1e6,1e6]');
  return {x:z.x,y:z.y};
}
function polygon(vertices){
  if(!Array.isArray(vertices)||vertices.length<2||vertices.length>MAX_VERTICES)
    throw new RangeError('Expected 2–256 vertices; closure implicit');
  return Array.from(vertices,integerPoint);
}
function cross(a,b,p){return (b.x-a.x)*(p.y-a.y)-(b.y-a.y)*(p.x-a.x);}
function onSegment(a,b,p){
  return cross(a,b,p)===0&&p.x>=Math.min(a.x,b.x)&&p.x<=Math.max(a.x,b.x)&&p.y>=Math.min(a.y,b.y)&&p.y<=Math.max(a.y,b.y);
}
function edgeDistance(a,b,p){
  const dx=b.x-a.x,dy=b.y-a.y,px=p.x-a.x,py=p.y-a.y;
  const len2=dx*dx+dy*dy,proj=px*dx+py*dy;
  if(len2===0||proj<=0)return Math.hypot(px,py);
  if(proj>=len2)return Math.hypot(p.x-b.x,p.y-b.y);
  return Math.abs(cross(a,b,p))/Math.sqrt(len2);
}
function windingInfo(v,p){
  let winding=0,distance=Infinity;
  for(let i=0;i<v.length;i++){
    const a=v[i],b=v[(i+1)%v.length],s=cross(a,b,p);
    if(onSegment(a,b,p))throw new RangeError('Pole lies on contour');
    if(a.y<=p.y&&p.y<b.y&&s>0)winding++;
    else if(b.y<=p.y&&p.y<a.y&&s<0)winding--;
    distance=Math.min(distance,edgeDistance(a,b,p));
  }
  return {winding,distance};
}
/** Exact winding about integer pole. Self-intersection allowed; on-edge is invalid. */
export function windingNumber(vertices,pole){return windingInfo(polygon(vertices),integerPoint(pole)).winding;}
/** Whether any closed polygon edge meets the nonpositive real-axis branch cut. */
export function contourHitsCut(vertices){
  const v=polygon(vertices);
  return v.some((a,i)=>{
    const b=v[(i+1)%v.length];
    if((a.y===0&&a.x<=0)||(b.y===0&&b.x<=0))return true;
    if((a.y<0&&b.y>0)||(a.y>0&&b.y<0)){
      const n=a.x*b.y-b.x*a.y,d=b.y-a.y;
      return n===0||(n<0)!==(d<0);
    }
    return false;
  });
}
// Error-free FastTwoSum expansion on finite binary64 inputs (abs(x)>=abs(y)).
function insertPartial(parts,x){
  const out=[];
  for(let y of parts){if(Math.abs(x)<Math.abs(y))[x,y]=[y,x];
    const hi=finite(x+y),lo=y-(hi-x);if(lo!==0)out.push(lo);x=hi;
  }
  if(x!==0)out.push(x);return out;
}
function sumAccumulator(){
  let x=[],y=[];
  return {add(z){x=insertPartial(x,z.x);y=insertPartial(y,z.y);},
    parts(){return Array.from({length:Math.max(x.length,y.length)},(_,i)=>c(x[i]??0,y[i]??0));},
    value(){return c(x.reduce((a,b)=>a+b,0),y.reduce((a,b)=>a+b,0));}};
}
function coalesce(ts,info){
  const groups=new Map();
  ts.forEach((t,i)=>{const key=[t.pole.x,t.pole.y,t.order].join(',');
    if(!groups.has(key))groups.set(key,{...t,...info[i],acc:sumAccumulator()});
    groups.get(key).acc.add(t.residue);});
  return [...groups.values()].flatMap(({pole,order,winding,distance,acc})=>
    acc.parts().map(residue=>({pole,order,winding,distance,residue})));
}
function laurentValue(z,terms){
  const sum=sumAccumulator();
  for(const {pole,residue,order} of terms){
    const u=sub(z,pole);let d=u;for(let j=1;j<order;j++)d=mul(d,u);
    sum.add(div(residue,d));
  }
  return sum.value();
}
function integrate(v,terms,n){
  const sum=sumAccumulator();
  for(let i=0;i<v.length;i++){
    const a=v[i],d=sub(v[(i+1)%v.length],a),step=scaled(d,1/n);
    for(let j=0;j<n;j++)sum.add(mul(laurentValue(add(a,scaled(d,(j+.5)/n)),terms),step));
  }
  return sum.value();
}
/** Finite Laurent pole terms r/(z-p)^m, m=1..4, piecewise-linear closed contour.
 * Fine midpoint integral plus analytic residue prediction. Error estimate is a
 * coarse/fine Richardson diagnostic, not a certified error bound. */
export function laurentContourIntegral(vertices,terms,subdivisions=64){
  const v=polygon(vertices);
  if(!Array.isArray(terms)||terms.length<1||terms.length>16)throw new RangeError('Expected 1–16 Laurent terms');
  if(!Number.isInteger(subdivisions)||subdivisions<1||subdivisions>2048||v.length*3*subdivisions>32768)
    throw new RangeError('Subdivision budget exceeded');
  const ts=Array.from(terms,t=>{
    if(!Number.isInteger(t?.order)||t.order<1||t.order>4)throw new RangeError('Expected pole order 1–4');
    return {pole:integerPoint(t.pole),residue:point(t.residue),order:t.order};
  });
  const info=ts.map(t=>windingInfo(v,t.pole));
  const grouped=coalesce(ts,info),residueSum=sumAccumulator();
  // Repeated exact addition avoids rounding coefficient*winding before accumulation.
  for(const t of grouped)if(t.order===1)for(let j=0;j<Math.abs(t.winding);j++)residueSum.add(scaled(t.residue,Math.sign(t.winding)));
  const r=residueSum.value(),prediction=c(-2*Math.PI*r.y,2*Math.PI*r.x);
  const coarse=integrate(v,grouped,subdivisions),integral=integrate(v,grouped,2*subdivisions);
  // Mathematical midpoint truncation bound (computed in Float64, not a
  // directed-rounded enclosure of accumulated floating error).
  const derivativeBound=grouped.reduce((s,t)=>s+Math.hypot(t.residue.x,t.residue.y)*t.order*(t.order+1)/t.distance**(t.order+2),0);
  const lengthCube=v.reduce((s,a,i)=>{const b=v[(i+1)%v.length];return s+Math.hypot(b.x-a.x,b.y-a.y)**3;},0);
  const truncationBound=finite(lengthCube*derivativeBound/(24*(2*subdivisions)**2));
  return {integral,prediction,windings:info.map(x=>x.winding),minDistance:Math.min(...info.map(x=>x.distance)),
    truncationBound,errorEstimate:Math.hypot(integral.x-coarse.x,integral.y-coarse.y)/3,evaluations:v.length*3*subdivisions};
}
