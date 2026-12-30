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

test('resolved cancellation, original discrete response and signed tiny quadrature',()=>{
  const rel=(x,y)=>close(x,y,Math.abs(y));
  for(const [a,b,y,t,w] of [[20,4,-1/16,10,-1.471157917731375e16],
    [20,4,-1/16+2**-57,10,5.014026532944131e69],
    [20,4,-1/16-2**-56,10,-1.002805306588826e70],
    [50,50,-10+2**-49,10,2.493280635911854e202],[1,1+2**-52,-1,1,3.0178990733754025e-16]])
    rel(firstOrderResponse(a,b,y,t),w);
  rel(volterraExponentialResponse(0,-1/3,-1/3,3),2.042141129373855e-17);
  rel(volterraExponentialResponse(2**-52,-1/3,-1/3,3),-1.0210705646869279e-16);
  for(const [n,w] of [[128,7.491690182865752e54],[512,5.246002563402891e-24],[4096,.006423346627642164]]){
    const g=volterraExponentialGrid(20,20,-20,10,n);rel(g.values[n],w);assert.equal(g.contractive,n!==128);
  }
  const q=volterraExponentialGrid(0,0,-1/3,3,1);rel(q.homogeneousMultiplier,2**-54);rel(q.values[1],2**-54);
  const g=volterraExponentialGrid(0,0,-.3,10,3);rel(g.homogeneousMultiplier,3.700743415417188e-17);rel(g.values[3],5.068353820619274e-50);
  const ng=volterraExponentialGrid(-1,-1,-2,3,4);assert.ok(ng.homogeneousMultiplier<0&&ng.contractive);
  rel(ng.values[4],.003111691772991496);
  for(const [k,a,v,s,w,im] of [['cos',0,1,2,1e-16,-1.2e-17],['sin',0,1,1,1e-100,-5e-101],
    ['cos',0,1,1,1e-100,-2.5e-301],['cos',1e-100,1,1,1e-100,5e-201],
    ['sin',0,1e-12,1e-12,Number.MIN_VALUE,-2.4703282292062327e-300],
    ['cos',0,1,1e-12,1,-.25]]) rel(laplaceOscillation(k,a,v,s,w)[1],im);
  const adj=20+2**-48;rel(laplaceExponentialPolynomial(20,0,adj,1)[0],2**-48);
  assert.throws(()=>laplaceExponentialPolynomial(20,0,adj,0),RangeError);
  assert.throws(()=>causalGreen(1,10,-1e-100),RangeError);
});
