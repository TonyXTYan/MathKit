// Bounded integer reference certificates, not a floating-point integrator.
const integer=(x,lo,hi)=>{if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;};
const arr=(x,n)=>{if(!Array.isArray(x)||x.length!==n)throw new RangeError('shape');return Array.from(x);};
function poly(x){
 if(!Array.isArray(x)||x.length>15)throw new RangeError('polynomial size');
 const r=new Map();for(const term of x){const [q,p,c]=arr(term,3).map((v,i)=>integer(v,i===2?-16:0,i===2?16:4));if(q+p>4)throw new RangeError('degree');const k=8*q+p;r.set(k,(r.get(k)||0)+c);}return r;
}
/** {F,G} = F_q G_p - F_p G_q, sparse terms [qPower,pPower,coefficient]. */
export function planarPoissonBracket(f,g){
 const a=poly(f),b=poly(g),h=new Map();
 for(const [i,c] of a)for(const [j,d] of b){const q=i>>3,p=i&7,u=j>>3,v=j&7,coef=c*d*(q*v-p*u);if(!coef)continue;const k=8*(q+u-1)+p+v-1;h.set(k,(h.get(k)||0)+coef);}
 return [...h].filter(([,c])=>c!==0).sort(([i],[j])=>j-i).map(([k,c])=>[k>>3,k&7,c]);
}
const cap=1000000, bounded=x=>integer(x,-cap,cap);
/** K(q,p)=(q,p+kq²), D(q,p)=(q+p,p). Output rows are q,p,J00,J01,J10,J11,tr(JᵀJ),det J. */
export function canonicalShearOrbit(q,p,k,steps){
 q=integer(q,-4,4);p=integer(p,-4,4);k=integer(k,-2,2);steps=integer(steps,0,8);
 let a=1,b=0,c=0,d=1;const rows=[[q,p,a,b,c,d,2,1]];
 for(let i=0;i<steps;i++){
  const t=2*k*q,oldQ=q,oldP=p;
  p=bounded(p+k*q*q);q=bounded(q+p);
  [a,b,c,d]=[bounded((1+t)*a+c),bounded((1+t)*b+d),bounded(t*a+c),bounded(t*b+d)];
  const det=a*d-b*c,tr=a*a+b*b+c*c+d*d;
  if(det!==1||q-p!==oldQ||p-k*(q-p)**2!==oldP)throw new Error('canonical certificate');
  rows.push([q,p,a,b,c,d,tr,det]);
 }
 // tr² may exceed exact integer range; use stable expression for largest singular value.
 const tr=rows.at(-1)[6],sigma=Math.sqrt((tr+Math.sqrt((tr-2)*(tr+2)))/2);
 return {rows,finiteTimeLogStretch:steps?Math.log(sigma)/steps:null};
}
/** h=1/2 oscillator. Integer numerator rows [q,p,den,energyNumerator,energyDenominator,shadowNumerator]. */
export function harmonicStepCertificate(q,p,steps){
 q=integer(q,-4,4);p=integer(p,-4,4);steps=integer(steps,0,4);
 let vq=q,vp=p,vd=1,eq=q,ep=p,ed=1;const shadow=15*q*q+16*p*p,energy=q*q+p*p;
 const row=(q,p,d)=>[q,p,d,q*q+p*p,2*d*d,15*q*q+16*p*p];
 const verlet=[row(q,p,1)],euler=[row(q,p,1)];
 for(let i=1;i<=steps;i++){
  [vq,vp]=[28*vq+16*vp,-15*vq+28*vp];vd*=32;
  [eq,ep]=[2*eq+ep,-eq+2*ep];ed*=2;
  const v=row(vq,vp,vd),e=row(eq,ep,ed);
  if(v[5]!==shadow*vd*vd||e[3]!==energy*5**i)throw new Error('energy certificate');
  verlet.push(v);euler.push(e);
 }
 return {verlet,euler};
}
