import {boundedNumber,compensatedSum,addScaledProduct,scaledTotal,accurateDot} from './inference.js?v=a3930a338a';
// Stable log-domain categorical probabilities and inspectable affine layers.
function vector(v,min,max,limit,label,length=null){
  if(!Array.isArray(v)||v.length<min||v.length>max||(length!==null&&v.length!==length))throw new RangeError(label+' shape');
  return Array.from(v,x=>boundedNumber(x,-limit,limit,label+' bound'));
}
function int(x,lo,hi,label){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError(label);return x;}
function soft(logits,label=null){
  const z=vector(logits,2,16,1e12,'logits'),m=Math.max(...z),shift=z.map(x=>x-m);
  const ex=shift.map(Math.exp),anchor=z.indexOf(m),tail=compensatedSum(ex.filter((_,i)=>i!==anchor)),den=1+tail,logd=Math.log1p(tail);
  const probabilities=ex.map(x=>x/den),logProbabilities=shift.map(x=>x-logd);
  const prediction=z.indexOf(m);
  const result={probabilities,logProbabilities,prediction,maxLogit:m,logNormalizerOffset:logd};
  if(label===null)return result;
  int(label,0,z.length-1,'class label');
  return {...result,loss:-logProbabilities[label],gradient:probabilities.map((p,i)=>i===label?-compensatedSum(probabilities.filter((_,j)=>j!==label)):p)};
}
export function stableSoftmax(logits){return soft(logits);}
export function softmaxCrossEntropy(logits,label){
  int(label,0,15,'class label');return soft(logits,label);
}
function parameters(weights,bias,classesMin=1){
  if(!Array.isArray(weights)||weights.length<classesMin||weights.length>16||!Array.isArray(weights[0]))throw new RangeError('weight matrix shape');
  const d=weights[0].length;
  const w=Array.from(weights,r=>vector(r,1,64,1000,'weight row',d));
  const b=vector(bias,classesMin,16,1000,'bias',w.length);
  return [w,b,d];
}
function affine(w,b,x){return w.map((r,i)=>accurateDot(r,x,b[i]));}
export function denseLayer(weights,bias,input,activation='linear'){
  const [w,b,d]=parameters(weights,bias),x=vector(input,1,64,1e6,'input',d);
  if(activation!=='linear'&&activation!=='relu')throw new RangeError('unknown activation');
  const preActivation=affine(w,b,x);
  return {input:x,preActivation,activation:preActivation.map(z=>activation==='relu'?Math.max(0,z):z)};
}
function batch(w,b,d,features,labels){
  if(!Array.isArray(features)||features.length<1||features.length>512||!Array.isArray(labels)||labels.length!==features.length)throw new RangeError('batch shape');
  const X=Array.from(features,x=>vector(x,1,64,1000,'feature',d)),Y=Array.from(labels,y=>int(y,0,w.length-1,'class label'));
  const n=X.length,K=w.length,G=w.map(r=>r.map(()=>[])),B=b.map(()=>[]);
  const losses=[];let correct=0,norm=0;
  for(let i=0;i<n;i++){
    const x=X[i],r=soft(affine(w,b,x),Y[i]);losses.push(r.loss);
    correct+=r.prediction===Y[i]?1:0;norm+=1+compensatedSum(x.map(v=>v*v));
    for(let k=0;k<K;k++){B[k]=addScaledProduct(B[k],r.gradient[k],1);for(let j=0;j<d;j++)G[k][j]=addScaledProduct(G[k][j],r.gradient[k],x[j]);}
  }
  return {meanLoss:compensatedSum(losses)/n,accuracy:correct/n,weightGradient:G.map(r=>r.map(x=>scaledTotal(x,n))),biasGradient:B.map(x=>scaledTotal(x,n)),
    safeRate:n/norm,predictionCount:correct,count:n};
}
export function linearSoftmaxBatch(weights,bias,features,labels){
  const [w,b,d]=parameters(weights,bias,2);return batch(w,b,d,features,labels);
}
export function linearSoftmaxStep(weights,bias,features,labels,learningRate){
  const [w,b,d]=parameters(weights,bias,2),r=batch(w,b,d,features,labels);
  boundedNumber(learningRate,Number.MIN_VALUE,r.safeRate,'learning rate must be positive and <= safeRate');
  const W=w.map((row,k)=>row.map((v,j)=>boundedNumber(v-learningRate*r.weightGradient[k][j],-1000,1000,'updated weight bound')));
  const B=b.map((v,k)=>boundedNumber(v-learningRate*r.biasGradient[k],-1000,1000,'updated bias bound'));
  return {weights:W,bias:B,before:r};
}
