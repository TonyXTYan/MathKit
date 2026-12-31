import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {factoredArgumentPrinciple as A, polynomialCauchy as C, polygonMonodromy as M,laurentContourIntegral as Q} from '../../js/analysis/index.js';
const pt=s=>{const [x,y]=s.split(',').map(Number);return {x,y};};
const pts=s=>s==='-'?[]:s.split(';').map(pt);
const fs=s=>s==='-'?[]:s.split(';').map(q=>{const [x,y,multiplicity]=q.split(',').map(Number);return {point:{x,y},multiplicity};});
const exact=p=>[p.x,p.y].join(',');
const numeric=s=>s.split(',').map(Number);
const close=(a,b,t=1e-11)=>assert.ok(Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),[a,b].join(' != '));
test('independent exact coefficients, alternate ray winding and HP phase',()=>{
 for(const line of readFileSync(new URL('../fixtures/complex-theorems.txt',import.meta.url),'utf8').trim().split('\n')){
  const a=line.split('|'),v=pts(a[1]);let r;
  if(a[0]==='C'){
   const args=[v,pts(a[2]),pt(a[3]),Number(a[4])];if(a[5]==='ERR'){assert.throws(()=>C(...args));continue;}
   r=C(...args);assert.equal(r.winding,Number(a[5]));assert.equal(r.taylorCoefficients.map(exact).join(';'),a[6]);assert.equal(exact(r.coefficient),a[7]);assert.equal(exact(r.derivative),a[8]);assert.equal(exact(r.integralOverTwoPiI),a[9]);
   const [x,y]=numeric(a[9]);close(r.integral.x,-2*Math.PI*y);close(r.integral.y,2*Math.PI*x);
  }else if(a[0]==='A'){
   const args=[v,fs(a[2]),fs(a[3])];if(a[4]==='ERR'){assert.throws(()=>A(...args));continue;}
   r=A(...args);assert.equal([r.zerosWindingTotal,r.polesWindingTotal,r.argumentWinding].join(','),a[4]);
   assert.equal(r.factors.map(f=>[f.point.x,f.point.y,f.zeroMultiplicity,f.poleMultiplicity,f.canceledMultiplicity,f.netMultiplicity,f.winding??'-',Number(f.removableOnContour)].join(',')).join(';')||'-',a[5]);
   assert.deepEqual(A(v,[...args[1]].reverse(),[...args[2]].reverse()),r);
  }else if(a[0]==='M'){
   const args=[v,Number(a[2])];if(a[3]==='ERR'){assert.throws(()=>M(...args));continue;}
   r=M(...args);assert.equal([r.winding,r.endSheet,r.sqrtSignChange].join(','),a[3]);numeric(a[4]).forEach((x,i)=>close(r.deltas[i],x));numeric(a[5]).forEach((x,i)=>close(r.phases[i],x));
   assert.ok(Math.abs(r.closureResidual)<1e-9);for(let i=0;i<r.values.length;i++){const q=v[i%v.length],s=r.values[i].sqrt,l=r.values[i].log;close(l.x,Math.log(Math.hypot(q.x,q.y)));close(l.y,r.phases[i]);assert.ok(Math.abs(s.x*s.x-s.y*s.y-q.x)<=4e-12*Math.max(1,Math.hypot(q.x,q.y)));assert.ok(Math.abs(2*s.x*s.y-q.y)<=4e-12*Math.max(1,Math.hypot(q.x,q.y)));}
   const first=r.values[0].sqrt,last=r.values.at(-1).sqrt;assert.equal(last.x,first.x===0?0:first.x*r.sqrtSignChange);assert.equal(last.y,first.y===0?0:first.y*r.sqrtSignChange);
  }else assert.fail(a[0]);
 }
});
test('strict validated inputs and removable policy',()=>{
 const v=pts('8,0;0,8;-8,0;0,-8'),f=fs('8,0,2');
 assert.equal(A(v,f,f).factors[0].removableOnContour,true);assert.throws(()=>A(v,f,fs('8,0,1')));
 for(const bad of [()=>A(Array(2),[],[]),()=>A(v,[{point:{x:0,y:0},multiplicity:0}],[]),()=>A(v,Array(33).fill(f[0]),[]),()=>C(v,[],{x:0,y:0},0),()=>C(v,[{x:0,y:0}],{x:33,y:0},0),()=>C(v,[{x:0,y:0}],{x:0,y:0},9),()=>M(v,33),()=>M(pts('1,0;-1,0'))])assert.throws(bad);
});
test('parent Laurent quadrature cross-check',()=>{
 for(let i=0;i<20;i++){
  const v=pts('8,0;0,8;-8,0;0,-8'),center={x:i%3-1,y:i%2},k=i%4;
  const c=C(v,[{x:1,y:i%3},{x:2,y:-1},{x:1,y:0},{x:3,y:1}],center,k);
  const terms=c.taylorCoefficients.slice(0,k+1).map((r,j)=>({pole:center,order:k+1-j,residue:{x:Number(r.x),y:Number(r.y)}}));
  const q=Q(v,terms,128);close(q.prediction.x,c.integral.x);close(q.prediction.y,c.integral.y);
  assert.ok(Math.hypot(q.integral.x-c.integral.x,q.integral.y-c.integral.y)<=q.truncationBound+1e-10);
  const zeros=[{point:center,multiplicity:2}],poles=[{point:{x:10,y:i%5},multiplicity:1}];
  const a=A(v,zeros,poles),q2=Q(v,[...zeros.map(f=>({pole:f.point,order:1,residue:{x:f.multiplicity,y:0}})),...poles.map(f=>({pole:f.point,order:1,residue:{x:-f.multiplicity,y:0}}))],128);
  close(q2.prediction.x,0);close(q2.prediction.y,2*Math.PI*a.argumentWinding);assert.ok(Math.hypot(q2.integral.x,q2.integral.y-2*Math.PI*a.argumentWinding)<=q2.truncationBound+1e-10);
 }
});
