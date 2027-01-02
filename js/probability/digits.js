import {denseLayer,stableSoftmax,softmaxCrossEntropy} from './softmax.js?v=dd2647f07f';
import {compensatedSum} from './inference.js?v=dd2647f07f';
const LIMIT=20,HISTORY=32;
function real(x,lo,hi){if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError('numeric bound');return x;}
function count(x,lo,hi){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError('integer bound');return x;}
function vec(x,n,lo,hi){if(!Array.isArray(x)||x.length!==n)throw new RangeError('vector shape');return Array.from(x,v=>real(v,lo,hi));}
export function digitModel(layers){if(!Array.isArray(layers)||![1,2].includes(layers.length))throw new RangeError('one or two layers');
 let d=0;const out=Array.from(layers,(l,i)=>{if(!l||!Array.isArray(l.weights)||!Array.isArray(l.weights[0]))throw new RangeError('matrix shape');
 const n=count(l.weights.length,i===layers.length-1?2:1,i===layers.length-1?10:20);
 if(i===0)d=count(l.weights[0].length,1,64);
 const weights=Array.from(l.weights,w=>vec(w,d,-LIMIT,LIMIT)),bias=vec(l.bias,n,-LIMIT,LIMIT);d=n;return {weights,bias};});return out;}
export function parseDigitModel(text){if(typeof text!=='string'||text.length>40000)throw new RangeError('model text size');
 const lines=text.trimEnd().split(/\r?\n/),tokens=lines[0].split('\t');if(!tokens.every(s=>/^[0-9]{1,2}$/.test(s)))throw new RangeError('dimension token');const dims=tokens.map(Number);
 if(![2,3].includes(dims.length)||dims[0]<1||dims[0]>64||dims.at(-1)<2||dims.at(-1)>10||(dims.length===3&&(dims[1]<1||dims[1]>20)))throw new RangeError('dimension bound');
 if(lines.length!==1+dims.slice(1).reduce((a,b)=>a+b,0))throw new RangeError('row count');
 let row=1;const layers=[];for(let l=0;l<dims.length-1;l++){const weights=[],bias=[];for(let i=0;i<dims[l+1];i++){const a=lines[row++].split('\t');if(a.length!==dims[l]+1||!a.every(s=>/^-?[0-9]{1,2}\.[0-9]{12}$/.test(s)))throw new RangeError('weight token');const v=a.map(Number);bias.push(v[0]);weights.push(v.slice(1));}layers.push({weights,bias});}return digitModel(layers);}
export function normalizeDigitPixels(pixels){if(!Array.isArray(pixels)||pixels.length!==64)throw new RangeError('pixel shape');return Array.from(pixels,x=>count(x,0,16)/16);}
// Explicit contiguous row blocks reuse the exact parent 16-row affine implementation.
function blockDense(w,b,x,activation='linear'){const preActivation=[],act=[];for(let r=0;r<w.length;r+=16){const a=denseLayer(w.slice(r,r+16),b.slice(r,r+16),x,activation);preActivation.push(...a.preActivation);act.push(...a.activation);}return {input:x.slice(),preActivation,activation:act};}
const transpose=m=>m[0].map((_,j)=>m.map(r=>r[j]));
// What a hidden neuron is held at: null, one [index,value], or a list of them with each neuron at most once.
function holds(m,override){if(override===null)return [];if(!Array.isArray(override))throw new RangeError('override [index,value]');if(m.length===1)throw new RangeError('linear model has no hidden activation');
 const all=!override.length||Array.isArray(override[0])?override:[override],n=m[0].weights.length,out=Array.from(all,o=>{if(!Array.isArray(o)||o.length!==2)throw new RangeError('override [index,value]');return [count(o[0],0,n-1),real(o[1],0,1300)];});
 if(new Set(out.map(o=>o[0])).size!==out.length)throw new RangeError('override twice');return out;}
function forwardChecked(m,x,override=null){const held=holds(m,override);x=vec(x,m[0].weights[0].length,0,1);const traces=[];let a=x;for(let i=0;i<m.length;i++){const l=m[i],hidden=i<m.length-1,r=blockDense(l.weights,l.bias,a,hidden?'relu':'linear');r.usedActivation=r.activation.slice();
 if(hidden)for(const [j,v] of held)r.usedActivation[j]=v;
 traces.push(r);a=r.usedActivation;}const soft=stableSoftmax(a);return {input:x,layers:traces,logits:a.slice(),...soft,override:override===null?null:structuredClone(override)};}
export function digitForward(layers,x,override=null){return forwardChecked(digitModel(layers),x,override);}
export function digitContributions(layers,x,layer,row,override=null){const m=digitModel(layers),f=forwardChecked(m,x,override),i=count(layer,0,m.length-1),j=count(row,0,m[i].weights.length-1),r=f.layers[i];
 return {products:m[i].weights[j].map((w,k)=>w*r.input[k]),bias:m[i].bias[j],preActivation:r.preActivation[j]};}
function meanOuter(ds,xs){const d=transpose(ds),x=transpose(xs),n=ds.length,b=new Array(d.length).fill(0),cols=x.map(c=>blockDense(d,b,c).preActivation.map(v=>v/n));return {weights:transpose(cols),bias:blockDense(d,b,new Array(n).fill(1)).preActivation.map(v=>v/n)};}
export function digitBatchGradient(layers,features,labels){const m=digitModel(layers);if(!Array.isArray(features)||!Array.isArray(labels)||features.length!==labels.length)throw new RangeError('batch shape');const n=count(features.length,1,64),k=m.at(-1).weights.length,ys=Array.from(labels,y=>count(y,0,k-1));const fs=Array.from(features,x=>forwardChecked(m,x)),last=fs.map((f,i)=>softmaxCrossEntropy(f.logits,ys[i]));const dl=last.map(s=>s.gradient),out=meanOuter(dl,fs.map(f=>f.layers.at(-1).input));let gradients=[out],kinks=0;
 if(m.length===2){const vt=transpose(m[1].weights),b=new Array(vt.length).fill(0),dh=dl.map((d,i)=>blockDense(vt,b,d).preActivation.map((v,j)=>{const z=fs[i].layers[0].preActivation[j];if(z===0)kinks++;return z>0?v:0;}));gradients.unshift(meanOuter(dh,fs.map(f=>f.input)));}
 return {gradients,meanLoss:compensatedSum(last.map(s=>s.loss))/n,correct:last.filter((s,i)=>s.prediction===ys[i]).length,count:n,kinks};}
export function digitGradientStep(layers,features,labels,rate){rate=real(rate,Number.MIN_VALUE,1);const m=digitModel(layers),before=digitBatchGradient(m,features,labels),next=m.map((l,i)=>({weights:l.weights.map((r,j)=>r.map((w,k)=>w-rate*before.gradients[i].weights[j][k])),bias:l.bias.map((b,j)=>b-rate*before.gradients[i].bias[j])}));return {model:digitModel(next),before};}
export class DigitEditor {
 #baseline;#current;#past=[];#future=[];
 constructor(model){this.#baseline=digitModel(model);this.#current=digitModel(model);}
 get model(){return digitModel(this.#current);}get baseline(){return digitModel(this.#baseline);}
 get canUndo(){return this.#past.length>0;}get canRedo(){return this.#future.length>0;}
 #commit(model){model=digitModel(model);if(JSON.stringify(model)===JSON.stringify(this.#current))return false;this.#past.push(this.#current);if(this.#past.length>HISTORY)this.#past.shift();this.#current=model;this.#future=[];return true;}
 edit(layer,row,column,value){const m=this.model,i=count(layer,0,m.length-1),j=count(row,0,m[i].weights.length-1),v=real(value,-LIMIT,LIMIT);if(column===null)m[i].bias[j]=v;else m[i].weights[j][count(column,0,m[i].weights[j].length-1)]=v;return this.#commit(m);}
 resetLayer(layer){const m=this.model,i=count(layer,0,m.length-1);m[i]=this.baseline[i];return this.#commit(m);}
 resetAll(){return this.#commit(this.baseline);}
 undo(){if(!this.canUndo)return false;this.#future.push(this.#current);this.#current=this.#past.pop();return true;}
 redo(){if(!this.canRedo)return false;this.#past.push(this.#current);this.#current=this.#future.pop();return true;}
}
