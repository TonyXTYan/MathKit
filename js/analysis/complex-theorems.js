// Bounded exact Cauchy and argument-principle references, with polygon continuation.
import {windingNumber,complexSqrt} from './complex.js';
function count(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function point(p,limit=1e6){return {x:count(p?.x,-limit,limit),y:count(p?.y,-limit,limit)};}
function array(a,lo,hi){if(!Array.isArray(a)||a.length<lo||a.length>hi)throw new RangeError('array shape');return Array.from(a);}
function polygon(v){return array(v,2,256).map(p=>point(p));}
const key=p=>p.x+','+p.y;
const lex=(a,b)=>a.point.x-b.point.x||a.point.y-b.point.y;
const clean=x=>x===0?0:x;
/** Rational function is the reduced factored quotient, nonzero constant prefactor implicit. */
export function factoredArgumentPrinciple(vertices,zeros,poles){
 const v=polygon(vertices),z=array(zeros,0,32),p=array(poles,0,32);
 if(z.length+p.length>32)throw new RangeError('factor count');
 const groups=new Map();
 for(const [inputs,field] of [[z,'zeroMultiplicity'],[p,'poleMultiplicity']])for(const f of inputs){
  const q=point(f?.point),m=count(f?.multiplicity,1,16),k=key(q);
  if(!groups.has(k))groups.set(k,{point:q,zeroMultiplicity:0,poleMultiplicity:0});
  groups.get(k)[field]+=m;
 }
 let zerosWindingTotal=0,polesWindingTotal=0;
 const factors=[...groups.values()].sort(lex).map(g=>{
  const canceledMultiplicity=Math.min(g.zeroMultiplicity,g.poleMultiplicity),netMultiplicity=g.zeroMultiplicity-g.poleMultiplicity;
  let winding=null,removableOnContour=false;
  if(netMultiplicity!==0){
   winding=windingNumber(v,g.point);
   if(netMultiplicity>0)zerosWindingTotal+=netMultiplicity*winding;
   else polesWindingTotal+=-netMultiplicity*winding;
  }else{
   try{windingNumber(v,g.point);}catch(e){if(!(e instanceof RangeError)||e.message!=='Pole lies on contour')throw e;removableOnContour=true;}
  }
  return {...g,canceledMultiplicity,netMultiplicity,winding,removableOnContour};
 });
 return {factors,zerosWindingTotal:clean(zerosWindingTotal),polesWindingTotal:clean(polesWindingTotal),argumentWinding:clean(zerosWindingTotal-polesWindingTotal)};
}
const gadd=(a,b)=>[a[0]+b[0],a[1]+b[1]],gmul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const scale=(a,s)=>[a[0]*s,a[1]*s];
const big=p=>[BigInt(p.x),BigInt(p.y)],show=a=>({x:String(a[0]),y:String(a[1])});
function factorial(n){let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f;}
/** Ascending Gaussian-integer polynomial, degree≤8; evaluate exact Taylor shift f(a+t). */
export function polynomialCauchy(vertices,coefficients,center,order){
 const v=polygon(vertices),a=point(center,32),coeff=array(coefficients,1,9).map(p=>big(point(p))),k=count(order,0,8);
 const winding=windingNumber(v,a),ab=big(a);let shifted=[coeff.at(-1)];
 for(let i=coeff.length-2;i>=0;i--){
  const old=shifted;shifted=[gadd(gmul(ab,old[0]),coeff[i])];
  for(let j=1;j<old.length;j++)shifted.push(gadd(gmul(ab,old[j]),old[j-1]));
  shifted.push(old.at(-1));
 }
 const coefficient=k<shifted.length?shifted[k]:[0n,0n],derivative=scale(coefficient,factorial(k)),normalized=scale(coefficient,BigInt(winding));
 return {winding,order:k,taylorCoefficients:shifted.map(show),coefficient:show(coefficient),derivative:show(derivative),integralOverTwoPiI:show(normalized),integral:{x:clean(-2*Math.PI*Number(normalized[1])),y:clean(2*Math.PI*Number(normalized[0]))}};
}
function angle(a,b){return Math.atan2(a.x*b.y-a.y*b.x,a.x*b.x+a.y*b.y);}
function sum2(a,b){const s=a+b,z=s-a;return [s,(a-(s-z))+(b-z)];}
function valueAt(p,phase){
 const r=Math.hypot(p.x,p.y),root=Math.sqrt(r);
 return {log:{x:Math.log(r),y:phase},sqrt:{x:clean(root*Math.cos(phase/2)),y:clean(root*Math.sin(phase/2))}};
}
/** Follow the closed polygon analytically avoiding zero. Sheet integer determines initial sqrt sign. */
export function polygonMonodromy(vertices,startSheet=0){
 const v=polygon(vertices),sheet=count(startSheet,-32,32),winding=windingNumber(v,{x:0,y:0});
 const a=v[0],initialPhase=Math.atan2(a.y,a.x)+2*Math.PI*sheet,initialSign=sheet%2===0?1:-1,principal=complexSqrt(a);
 let phase=initialPhase,correction=0;
 const deltas=[],phases=[phase],values=[{log:{x:Math.log(Math.hypot(a.x,a.y)),y:phase},sqrt:{x:clean(initialSign*principal.x),y:clean(initialSign*principal.y)}}];
 for(let i=0;i<v.length;i++){
  const b=v[(i+1)%v.length],delta=angle(v[i],b),[s,e]=sum2(phase,delta);phase=s;correction+=e;deltas.push(delta);phases.push(phase+correction);values.push(valueAt(b,phase+correction));
 }
 const terminalPhase=initialPhase+2*Math.PI*winding,residual=phase+correction-terminalPhase;
 if(Math.abs(residual)>1e-9)throw new Error('numeric angle trace inconsistent with exact winding');
 const sqrtSignChange=winding%2===0?1:-1,endSign=initialSign*sqrtSignChange;
 // Exact winding gives terminal branch; trace endpoint uses this certified state.
 phases[phases.length-1]=terminalPhase;values[values.length-1]={log:{x:values[0].log.x,y:terminalPhase},sqrt:{x:clean(endSign*principal.x),y:clean(endSign*principal.y)}};
 return {winding,startSheet:sheet,endSheet:sheet+winding,sqrtSignChange,logImaginaryChange:clean(2*Math.PI*winding),deltas,phases,values,closureResidual:clean(residual)};
}
