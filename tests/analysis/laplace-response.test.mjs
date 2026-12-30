import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {laplaceExponentialPolynomial,laplaceOscillation,causalGreen,exponentialConvolution,
 firstOrderResponse,volterraExponentialResponse,volterraExponentialGrid,laplaceTransformInfo} from '../../js/analysis/index.js';
import {rk4Step} from '../../js/numerical-analysis/index.js';
const vals=s=>s.split(',').map(Number);
function close(x,y,scale=Math.abs(y),label=''){
  assert.ok(Number.isFinite(x)&&Math.abs(x-y)<=5e-12*scale+Number.MIN_VALUE*4,
   `${label}: ${x} vs ${y} scale ${scale}`);
}
test('independent complex Laplace, causal Green and Volterra exact reference fixtures',()=>{
  const lines=readFileSync(new URL('../laplace-response.tsv',import.meta.url),'utf8').trimEnd().split('\n');
  for(const line of lines){
    const [k,a,w]=line.split('\t'),v=vals(a);let got;
    if(k==='poly'||k==='cos'||k==='sin'){
      got=k==='poly'?laplaceExponentialPolynomial(...v):laplaceOscillation(k,...v);
      const y=vals(w),norm=Math.hypot(...y);
      got.forEach((z,i)=>close(z,y[i],norm,k+' '+a));continue;
    }
    if(k==='grid'){
      const [head,contractive,ts,ys,zs]=w.split(';'),[h,q]=vals(head);
      const grid=volterraExponentialGrid(...v);
      close(grid.step,h);close(grid.homogeneousMultiplier,q,Math.max(1,Math.abs(q)));
      assert.equal(grid.contractive,contractive==='1');
      for(const [arr,s] of [[grid.times,ts],[grid.values,ys],[grid.auxiliary,zs]]){
        const y=vals(s);assert.equal(arr.length,y.length);
        arr.forEach((z,i)=>close(z,y[i],Math.max(1,Math.abs(y[i])),k+' '+a));
      }
      continue;
    }
    got=({green:causalGreen,conv:exponentialConvolution,ode:firstOrderResponse,volterra:volterraExponentialResponse})[k](...v);
    const [y,scale]=vals(w);close(got,y,scale,k+' '+a);
  }
});
test('ROC, pole, shape and causal domain guards',()=>{
  for(const f of [
    ()=>laplaceExponentialPolynomial(0,0,0,1),()=>laplaceExponentialPolynomial(0,0,-1,1),
    ()=>laplaceExponentialPolynomial(0,0,1e-13,0),()=>laplaceExponentialPolynomial(0,9,1,0),
    ()=>laplaceExponentialPolynomial(0,0,Infinity,0),()=>laplaceOscillation('tan',0,1,1,0),
    ()=>laplaceOscillation('cos',0,1,1e-13,1),()=>causalGreen(1,10,-10),
    ()=>exponentialConvolution(51,0,1),()=>firstOrderResponse(0,1,1,-1),
    ()=>volterraExponentialResponse(21,1,1,1),()=>volterraExponentialGrid(0,0,1,0,32),
    ()=>volterraExponentialGrid(0,0,1,1,4097),()=>volterraExponentialGrid(0,0,1,1,1.5)
  ])assert.throws(f,RangeError);
  assert.deepEqual(laplaceOscillation('sin',0,0,1e-15,0),[0,0]);
  assert.deepEqual(laplaceTransformInfo('poly',2,3).poles,[{point:[2,0],order:4}]);
  assert.deepEqual(laplaceTransformInfo('cos',-1,-4).poles,[{point:[-1,-4],order:1},{point:[-1,4],order:1}]);
  assert.equal(laplaceTransformInfo('sin',2,0).roc,'all-complex');
  assert.equal(causalGreen(3,-1,0),0);assert.equal(causalGreen(3,0,0),1);
  assert.equal(exponentialConvolution(2,1,0),0);
});
test('stable repeated poles, contraction indicator and first-order grid convergence; existing RK4 independent check',()=>{
  const c1=exponentialConvolution(1,1+1e-12,3),c2=exponentialConvolution(1+1e-12,1,3);
  assert.equal(c1,c2);close(c1,3*Math.exp(3),3*Math.exp(3)*10); // continuity near equal
  close(volterraExponentialResponse(20,20,-20,10),1,1);
  close(volterraExponentialResponse(-20,-20,-20,10),Math.exp(-400));
  assert.equal(volterraExponentialGrid(-1,0,-10,2,2).contractive,false);
  const exact=volterraExponentialResponse(-1,0,.5,1);
  const errors=[32,64,128,4096].map(n=>Math.abs(volterraExponentialGrid(-1,0,.5,1,n).values[n]-exact));
  assert.ok(errors[1]<.6*errors[0]&&errors[2]<.6*errors[1]&&errors[3]<errors[2]);
  let z=[0];const h=1/200;
  for(let i=0;i<200;i++)z=rk4Step((t,q)=>[-1.6*q[0]+Math.exp(t)],i*h,z,h);
  assert.ok(Math.abs(Math.E+.4*z[0]-volterraExponentialResponse(-2,1,.4,1))<1e-9);
});
