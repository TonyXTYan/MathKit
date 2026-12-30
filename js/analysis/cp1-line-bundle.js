// Exact bounded CP1 chart/line bundle reference (fixed gauge and orientation).
const integer=(x,lo,hi)=>{if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;};
const mod=(x,m)=>((x%m)+m)%m;
const clean=x=>x||0;
/** z=(a+ib)/d, g=|dz|²/(1+|z|²)², A=k Im(conj(z) dz)/(1+|z|²). */
export function cp1ChartCertificate(a,b,d,k){
 a=integer(a,-8,8);b=integer(b,-8,8);d=integer(d,1,8);k=integer(k,-4,4);
 const N=a*a+b*b,Q=d*d,D=N+Q,D2=D*D,Q2=Q*Q;
 const metric=[Q2,D2],connection=[clean(-k*b*d),clean(k*a*d),D],curvature=[2*k*Q2||0,D2];
 const capFlux=[k*N||0,D],complementFlux=[k*Q||0,D];
 if(capFlux[0]+complementFlux[0]!==k*D)throw new Error('flux certificate');
 let overlap=null;
 if(N){
  const N2=N*N,A=Q*(b*b-a*a)||0,B=2*Q*a*b||0;
  const point=[d*a||0,-d*b||0,N],derivative=[A,B,N2],jacobianDet=[Q2,N2],mappedMetric=[N2,D2];
  if((A*A+B*B)!==Q2*N2||mappedMetric[0]*jacobianDet[0]*metric[1]!==metric[0]*mappedMetric[1]*jacobianDet[1])throw new Error('metric covariance certificate');
  // Reciprocal applied to the homogeneous image recovers z.
  const P=point[0]*point[0]+point[1]*point[1];if(point[0]*N*d!==a*P||-point[1]*N*d!==b*P)throw new Error('chart inverse certificate');
  const mappedConnection=[k*b*d||0,k*a*d||0,D],pull=[clean(mappedConnection[0]*A+mappedConnection[1]*B),clean(-mappedConnection[0]*B+mappedConnection[1]*A),D*N2];
  const gaugeDifference=[clean(-k*b*d),clean(k*a*d),N],mappedCurvature=[2*k*N2||0,D2];
  for(let i=0;i<2;i++)if((connection[i]*N2-pull[i])*N!==gaugeDifference[i]*pull[2])throw new Error('connection covariance certificate');
  if(mappedCurvature[0]*jacobianDet[0]*curvature[1]!==curvature[0]*mappedCurvature[1]*jacobianDet[1])throw new Error('curvature covariance certificate');
  overlap={point,derivative,jacobianDet,metric:mappedMetric,connection:mappedConnection,pulledConnection:pull,gaugeDifference,curvature:mappedCurvature};
 }
 return {metric,connection,curvature,capFlux,complementFlux,chernNumber:k,gaussianCurvature:4,overlap};
}
/** Equator clutching e^{ikθ}; exact residues in turns, strict no-half-turn alias. */
export function cp1ClutchingCertificate(k,samples,orientation){
 k=integer(k,-4,4);samples=integer(samples,3,32);orientation=integer(orientation,-1,1);
 if(!orientation||2*Math.abs(k)>=samples)throw new RangeError('orientation or aliased clutching sampling');
 const phases=Array.from({length:samples+1},(_,j)=>mod(orientation*k*j,samples)),increments=[];
 for(let j=0;j<samples;j++){const raw=phases[j+1]-phases[j];const delta=raw*2>samples?raw-samples:raw*2< -samples?raw+samples:raw;if(delta!==orientation*k)throw new Error('clutching lift certificate');increments.push(delta);}
 const net=increments.reduce((a,b)=>a+b,0);
 if(phases[0]!==phases[samples]||net!==orientation*k*samples)throw new Error('clutching closure');
 return {phases,increments,denominator:samples,degree:net/samples};
}
