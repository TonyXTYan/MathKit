import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {complexAdd,complexMultiply,complexDivide,complexBranch,complexLog,complexSqrt,complexExp,
 complexPolynomial,complexRational,mobiusMap,windingNumber,contourHitsCut,laurentContourIntegral} from '@tonyxtyan/mathkit/analysis';
const pt=(x,y)=>({x,y}),pair=p=>[p.x,p.y],pairs=a=>Array.from({length:a.length/2},(_,i)=>pt(...a.slice(2*i,2*i+2)));
const map=m=>[...pair(m.value),...pair(m.derivative)];
const near=(a,b,tol=2e-11)=>assert.ok(Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),`${a} != ${b}`);
function evaluate(k,a){
  if(k==='add')return pair(complexAdd(...pairs(a)));
  if(k==='mul')return pair(complexMultiply(...pairs(a)));
  if(k==='div')return pair(complexDivide(...pairs(a)));
  if(k==='exp')return pair(complexExp(pt(...a)));
  if(k==='sqrt')return pair(complexSqrt(pt(...a)));
  if(k==='log')return pair(complexLog(pt(...a)));
  if(k==='poly')return map(complexPolynomial(pairs(a.slice(3)),pt(...a.slice(0,2))));
  if(k==='rational'){
    const end=3+2*a[2];return map(complexRational(pairs(a.slice(3,end)),pairs(a.slice(end+1)),pt(...a.slice(0,2))));
  }
  if(k==='mobius')return map(mobiusMap(...pairs(a)));
  if(k==='winding')return [windingNumber(pairs(a.slice(2)),pt(...a.slice(0,2)))];
  if(k==='cut')return [Number(contourHitsCut(pairs(a)))];
  if(k==='contour'){
    const end=2+2*a[1],v=pairs(a.slice(2,end)),t=a.slice(end+1),terms=Array.from({length:a[end]},(_,i)=>({
      pole:pt(...t.slice(5*i,5*i+2)),residue:pt(...t.slice(5*i+2,5*i+4)),order:t[5*i+4]}));
    const r=laurentContourIntegral(v,terms,a[0]);
    return [...pair(r.integral),...pair(r.prediction),r.minDistance,r.truncationBound,r.errorEstimate,r.evaluations,...r.windings];
  }
  throw Error(k);
}
test('independent symbolic complex maps, winding and midpoint contour fixtures',()=>{
  for(const line of readFileSync(new URL('./complex-fixtures.txt',import.meta.url),'utf8').trim().split('\n')){
    const [k,raw,expected]=line.split('|'),a=raw.split(',').map(Number);
    if(expected==='error'){assert.throws(()=>evaluate(k,a),RangeError);continue;}
    const got=evaluate(k,a),want=expected.split(',').map(Number);
    assert.equal(got.length,want.length,line);got.forEach((x,i)=>near(x,want[i]));
  }
});
test('principal branch and scaled subnormal arithmetic',()=>{
  assert.equal(complexBranch(pt(-1,-0)),'cut');assert.equal(complexBranch(pt(0,0)),'zero');
  assert.equal(complexBranch(pt(-1,1e-6)),'regular');
  near(complexLog(pt(-1,-0)).y,Math.PI);
  assert.ok(complexLog(pt(-1,-1e-6)).y<0);
  near(complexSqrt(pt(-4,-0)).y,2);
  assert.equal(complexDivide(pt(1e100,1e-300),pt(1,0)).y,1e-300);
  const tiny=Number.MIN_VALUE;
  assert.throws(()=>complexDivide(pt(tiny,tiny),pt(1,1)),/Unresolved subnormal/);
  assert.throws(()=>complexDivide(pt(1e100,0),pt(10,tiny)),/Unresolved subnormal/);
  assert.equal(complexDivide(pt(tiny,0),pt(1,0)).x,tiny);
  assert.deepEqual(complexDivide(pt(tiny,tiny),pt(tiny,tiny)),pt(1,0));
  const small=Number.MIN_VALUE, s=complexSqrt(pt(small,small)),r=Math.sqrt(small);
  near(s.x/r,Math.sqrt((Math.SQRT2+1)/2));near(s.y/r,Math.sqrt((Math.SQRT2-1)/2));
  near(complexLog(pt(small,small)).x,Math.log(small)+Math.log(Math.SQRT2));
  const zz=pt(2,-1), sq=complexSqrt(zz), back=complexMultiply(sq,sq);
  near(back.x,zz.x);near(back.y,zz.y);
  const e=complexLog(complexExp(zz));near(e.x,zz.x);near(e.y,zz.y);
});
test('Möbius derivative/angle and contour convergence/orientation',()=>{
  const a=pt(1,1),b=pt(2,0),c=pt(1,-1),d=pt(3,1),z=pt(-2,1),h=1e-5;
  const r=mobiusMap(a,b,c,d,z),u=mobiusMap(a,b,c,d,pt(z.x+h,z.y)).value,v=mobiusMap(a,b,c,d,pt(z.x-h,z.y)).value;
  near((u.x-v.x)/(2*h),r.derivative.x,1e-8);near((u.y-v.y)/(2*h),r.derivative.y,1e-8);
  const e1=complexMultiply(r.derivative,pt(1,0)),e2=complexMultiply(r.derivative,pt(0,1));
  near(e1.x*e2.x+e1.y*e2.y,0);near(Math.hypot(...pair(e1)),Math.hypot(...pair(e2)));
  const square=pairs([-2,-2,2,-2,2,2,-2,2]),terms=[{pole:pt(0,0),residue:pt(1,0),order:1}];
  const r1=laurentContourIntegral(square,terms,16),r2=laurentContourIntegral(square,terms,32);
  const e=Math.abs(r2.integral.y-r2.prediction.y);
  assert.ok(Math.abs(r1.integral.y-r1.prediction.y)/e>3.7);
  near(r2.errorEstimate/e,1,0.01);
  const reversed=laurentContourIntegral([...square].reverse(),terms,32);
  near(reversed.integral.y,-r2.integral.y);assert.equal(reversed.windings[0],-1);
  assert.equal(r2.minDistance,2);assert.ok(e<=r2.truncationBound);
});
test('invalid domain and exact cut/pole intersection safeguards',()=>{
  const square=pairs([-2,-2,2,-2,2,2,-2,2]),p=pt(0,0);
  assert.throws(()=>windingNumber(square,pt(2,0)),RangeError);
  assert.throws(()=>windingNumber([pt(0,0),pt(1.1,2)],p),RangeError);
  assert.throws(()=>windingNumber([p,pt(1000001,0)],pt(1,0)),RangeError);
  assert.throws(()=>contourHitsCut([p]),RangeError);
  assert.throws(()=>laurentContourIntegral(square,[{pole:pt(2,0),residue:p,order:1}],16),RangeError);
  assert.throws(()=>laurentContourIntegral(square,[{pole:p,residue:p,order:0}],16),RangeError);
  assert.throws(()=>laurentContourIntegral(square,[],16),RangeError);
  assert.throws(()=>laurentContourIntegral(Array(256).fill(p),[{pole:pt(2,0),residue:p,order:1}],2048),RangeError);
  assert.throws(()=>complexExp(pt(701,0)),RangeError);
  assert.throws(()=>complexPolynomial(Array(2),p),RangeError);
  assert.throws(()=>complexMultiply(pt(Infinity,0),p),RangeError);
});
