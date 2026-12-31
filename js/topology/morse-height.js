// Exact bounded classification, finite binary64 embedding coordinates.
const LIM=10000
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x}
function vector(a){
 if(!Array.isArray(a)||a.length!==3)throw new RangeError('three-coordinate direction required')
 return Array.from(a,x=>integer(x,-LIM,LIM))
}
function point(id,position,height,hessianSigns,hessianDiagonal){
 const index=hessianSigns.filter(s=>s<0).length
 return {id,position,height,hessianSigns,hessianDiagonal,index,localDegree:index%2===0?1:-1}
}
function isolated(surface,points,levels,extra={}){
 return {surface,kind:'isolated',morse:true,criticalPoints:points,criticalCircles:[],levels,indexSignSum:points.reduce((s,p)=>s+p.localDegree,0),...extra}
}
function constant(surface){
 return {surface,kind:'constant',morse:false,criticalPoints:[],criticalCircles:[],levels:[],indexSignSum:null}
}
export function sphereHeight(direction){
 const [a,b,c]=vector(direction),s2=a*a+b*b+c*c
 if(s2===0)return constant('sphere')
 const S=Math.sqrt(s2),p=[a/S,b/S,c/S]
 return isolated('sphere',[
  point('min',p.map(x=>x===0?0:-x),-S,[1,1],[S,S]),
  point('max',p,S,[-1,-1],[-S,-S])
 ],[['min'],['max']])
}
export function torusHeight(R,r,direction){
 R=integer(R,2,LIM);r=integer(r,1,R-1)
 const [a,b,c]=vector(direction),A2=a*a+b*b,S2=A2+c*c
 if(S2===0)return constant('torus')
 if(A2===0){
  const z=r*Math.sign(c),h=r*Math.abs(c)
  return {surface:'torus',kind:'criticalCircles',morse:false,criticalPoints:[],criticalCircles:[
   {id:'min-circle',center:[0,0,-z],radius:R,height:-h,transverseHessian:h,transverseIndex:0},
   {id:'max-circle',center:[0,0,z],radius:R,height:h,transverseHessian:-h,transverseIndex:1}
  ],levels:[['min-circle'],['max-circle']],indexSignSum:null}
 }
 const A=Math.sqrt(A2),S=Math.sqrt(S2),AR=R*A,rS=r*S
 // Exact integer order/equality of the two saddle values, independent of
 // cancellation/rounding in sqrt. The signed difference is rationalized.
 const diff=BigInt(R)**2n*BigInt(A2)-BigInt(r)**2n*BigInt(S2)
 const saddle=Number(diff)/(AR+rS)
 const make=(side,alignment,id,height)=>{
  const cv=alignment*side*A/S,sv=alignment*c/S,rad=R+r*cv
  const clean=x=>x===0?0:x
  return point(id,[side*rad*a/A,side*rad*b/A,r*sv].map(clean),height,
   [-side,-alignment],[-side*A*rad,-alignment*rS])
 }
 const pts=[make(-1,-1,'min',-(AR+rS)),make(1,-1,'saddle-plus',saddle),
            make(-1,1,'saddle-minus',saddle===0?0:-saddle),make(1,1,'max',AR+rS)]
 const mid=diff===0n?[['saddle-plus','saddle-minus']]:diff>0n?[['saddle-minus'],['saddle-plus']]:[['saddle-plus'],['saddle-minus']]
 return isolated('torus',pts,[['min'],...mid,['max']],{saddleSquaredDifference:String(diff)})
}
