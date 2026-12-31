// Exact scalar one-dimensional periodic layered elliptic reference on [0,1].
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded integer');return BigInt(x);}
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);while(b!==0n){const r=a%b;a=b;b=r;}return a;}
function q(a,b=1n){if(b<=0n)throw new RangeError('positive denominator');const g=gcd(a,b);return [String(a/g),String(b/g)];}
const sum=v=>v.reduce((a,b)=>a+b,0n);
export function periodicLayeredHomogenization(widths,conductivities,periods,left,right,forcing){
 if(!Array.isArray(widths)||widths.length<2||widths.length>3||!Array.isArray(conductivities)||conductivities.length!==widths.length)throw new RangeError('two or three matched phases');
 const w=Array.from(widths,x=>integer(x,1,16)),a=Array.from(conductivities,x=>integer(x,1,64));
 const N=integer(periods,1,64),u0=integer(left,-1000,1000),u1=integer(right,-1000,1000),f=integer(forcing,-1000,1000),delta=u1-u0;
 const A=a.reduce((p,v)=>p*v,1n),v=a.map(x=>A/x),L=2n*sum(w)*N;
 const vmax=v.reduce((x,y)=>x>y?x:y),vmin=v.reduce((x,y)=>x<y?x:y),contrast=vmax-vmin;
 let s=0n,r=0n,m=0n;const raw=[{s,r,m}],segments=[];
 // Exact resistance R=r/(A L) and first moment M=m/(2 A L^2), on doubled ticks.
 for(let j=0;j<Number(N);j++)for(let k=0;k<w.length;k++){
  const start=s,index=raw.length-1;
  for(let half=0;half<2;half++){
   const t=s+w[k];r+=v[k]*(t-s);m+=v[k]*(t*t-s*s);s=t;raw.push({s,r,m});
  }
  segments.push({period:j,phase:k,start:index,end:raw.length-1,conductivity:Number(a[k])});
  if(s-start!==2n*w[k])throw new Error('layer width certificate failed');
 }
 const R=r,M=m;if(s!==L||R<=0n)throw new Error('resistance certificate failed');
 // q(x)=q0-f x, q0 solves u(1)-u(0)=q0 Rbar-f M(1).
 const Qd=2n*L*R,Qp=2n*A*L*L*delta+f*M,Qep=2n*delta*A*L+f*R;
 const Ud=2n*A*L*L*R,Ed=2n*A*L*L*L,Hd=Ed*R;
 const Bd=Qd*A*N,Bp=(abs(Qp)+3n*abs(f)*Qd)*contrast;
 const fluxDifference=Qp-L*Qep,fluxBound=2n*abs(f)*contrast*L*L/N;
 if(abs(fluxDifference)>fluxBound)throw new Error('flux homogenization certificate failed');
 let maxError=0n;
 const samples=raw.map(({s,r,m})=>{
  const un=u0*Ud+Qp*r-f*m*R;
  const en=(u0*L+delta*s)*2n*A*L*L+f*s*(L-s)*R;
  const error=un*L-en*R,flux=Qp-2n*f*R*s;
  const primitive=r*L-s*R,moment=m*L-s*s*R;
  if(abs(primitive)>contrast*L*L/N||abs(moment)>4n*contrast*L*L*L/N||abs(error)>Bp*L*L/N)throw new Error('homogenization sample bound failure');
  if(abs(error)>maxError)maxError=abs(error);
  return {x:q(s,L),value:q(un,Ud),effectiveValue:q(en,Ed),error:q(error,Hd),flux:q(flux,Qd),resistancePrimitive:q(primitive,A*L*L)};
 });
 if(samples[0].value[0]!==String(u0)||samples[0].value[1]!=='1'||samples.at(-1).value[0]!==String(u1)||samples.at(-1).value[1]!=='1')throw new Error('boundary certificate failure');
 const outSegments=segments.map(o=>{
  const l=raw[o.start],h=raw[o.end],al=BigInt(o.conductivity),ql=Qp-2n*f*R*l.s,qh=Qp-2n*f*R*h.s;
  if(qh-ql!==-2n*f*R*(h.s-l.s)||h.r-l.r!==A/al*(h.s-l.s)||h.m-l.m!==A/al*(h.s*h.s-l.s*l.s))throw new Error('layer balance failure');
  return {...o,gradientStart:q(ql,Qd*al),gradientEnd:q(qh,Qd*al),fluxBalanceResidual:q(0n)};
 });
 return {periods:Number(N),phaseWidths:w.map(Number),conductivities:a.map(Number),forcing:Number(f),effectiveConductivity:q(A*L,R),totalResistance:q(R,A*L),firstResistanceMoment:q(M,2n*A*L*L),
  reciprocalContrast:q(contrast,A),initialFlux:q(Qp,Qd),effectiveInitialFlux:q(Qep,2n*R),initialFluxDifference:q(fluxDifference,Qd),
  initialFluxDifferenceBound:q(abs(f)*contrast*L,N*R),uniformErrorBound:q(Bp,Bd),maxSampleError:q(maxError,Hd),samples,segments:outSegments,certificateValid:true};
}
