// Bounded analytic constant-curvature geodesics in dimensionless embeddings.
const EPS=Number.EPSILON,PI=Math.PI;
function real(x,lo,hi){if(typeof x!=='number'||!Number.isFinite(x)||x<lo||x>hi)throw new RangeError("bounded finite real");return x;}
function sc(x){
 if(x===0)return [0,1];
 if(x===PI/2)return [1,0];if(x===-PI/2)return [-1,0];
 if(Math.abs(x)===PI)return [0,-1];if(Math.abs(x)===2*PI)return [0,1];
 return [Math.sin(x),Math.cos(x)];
}
const add=(a,x,b,y)=>x.map((v,i)=>a*v+b*y[i]);
function dot(x,y,sign){const p=[sign*x[0]*y[0],x[1]*y[1],x[2]*y[2]];let s=0,c=0;for(const v of p){const t=s+v;c+=Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s;s=t;}return s+c;}
const maxabs=a=>Math.max(...a.map(Math.abs));
function diagnostics(p,h,w,v,sign,cb,sb,errorIndicator){
 const residuals={
  positionNorm:Math.abs(dot(p,p,sign)-sign),tangentNorm:Math.abs(dot(h,h,sign)-1),
  transverseNorm:Math.abs(dot(w,w,sign)-1),positionTangent:Math.abs(dot(p,h,sign)),
  positionTransverse:Math.abs(dot(p,w,sign)),tangentTransverse:Math.abs(dot(h,w,sign)),
  transportedNorm:Math.abs(dot(v,v,sign)-1),positionTransported:Math.abs(dot(p,v,sign)),
  transportAlong:Math.abs(dot(v,h,sign)-cb),transportAcross:Math.abs(dot(v,w,sign)-sb)
 };
 const maxResidual=Math.max(...Object.values(residuals));
 if(!Number.isFinite(maxResidual)||maxResidual>1e-8)throw new RangeError("embedding residual unresolved");
 // Practical absolute roundoff scale, not a rigorous floating point bound.
 const relativeResolved=a=>a.map(x=>Math.abs(x)>1024*errorIndicator);
 return {residuals,maxResidual,errorIndicator,positionRelativeResolved:relativeResolved(p),tangentRelativeResolved:relativeResolved(h),transportRelativeResolved:relativeResolved(v)};
}
function args(R,lon,heading,beta,arc,maxArc){
 R=real(R,1e-50,1e50);lon=real(lon,-PI,PI);heading=real(heading,-PI,PI);beta=real(beta,-PI,PI);arc=real(arc,-maxArc,maxArc);
 const signedDistance=R*arc;if(arc!==0&&Math.abs(signedDistance)<2**-1022)throw new RangeError("physical arc under-resolution");
 return {R,lon,heading,beta,arc,signedDistance};
}
function result(a,sign,p0,h0,w,v0,p,h,v,sb,cb,scale){
 const errorIndicator=64*EPS*(1+scale)*Math.max(1,maxabs(p0),maxabs(h0),maxabs(w))*Math.max(1,sign===1?1:Math.cosh(a.arc));
 const d=diagnostics(p,h,w,v,sign,cb,sb,errorIndicator);
 return {radius:a.R,curvature:sign/(a.R*a.R),signedArc:a.arc,signedDistance:a.signedDistance,metric:sign===1?"euclidean":"lorentzian",startPosition:p0,startTangent:h0,startTransport:v0,position:p,tangent:h,transverse:w,transport:v,...d};
}
// Latitude in [-pi/2,pi/2]. Heading zero = north; +pi/2 = east.
// beta is the transport vector's angle relative to path tangent at the start.
export function sphereGeodesic(R,latitude,longitude,heading,arc,beta){
 const a=args(R,longitude,heading,beta,arc,2*PI),lat=real(latitude,-PI/2,PI/2);
 const [sl,cl]=sc(lat),[sp,cp]=sc(a.lon),[sh,ch]=sc(a.heading),[sa,ca]=sc(a.arc),[sb,cb]=sc(a.beta);
 const p0=[cl*cp,cl*sp,sl],north=[-sl*cp,-sl*sp,cl],east=[-sp,cp,0];
 const h0=add(ch,north,sh,east),w=add(-sh,north,ch,east),v0=add(cb,h0,sb,w);
 const p=add(ca,p0,sa,h0),h=add(-sa,p0,ca,h0),v=add(cb,h,sb,w);
 return result(a,1,p0,h0,w,v0,p,h,v,sb,cb,Math.abs(lat)+Math.abs(a.arc));
}
// Hyperboloid (-,+,+), rho >=0; heading zero = outward radial, +pi/2 = east.
export function hyperbolicGeodesic(R,rho,longitude,heading,arc,beta){
 const a=args(R,longitude,heading,beta,arc,4);rho=real(rho,0,4);
 if(rho+Math.abs(a.arc)>5)throw new RangeError("hyperbolic combined rapidity cap");
 const [sp,cp]=sc(a.lon),[sh,ch]=sc(a.heading),[sb,cb]=sc(a.beta);
 const sr=Math.sinh(rho),cr=Math.cosh(rho),sa=Math.sinh(a.arc),ca=Math.cosh(a.arc);
 const p0=[cr,sr*cp,sr*sp],radial=[sr,cr*cp,cr*sp],east=[0,-sp,cp];
 const h0=add(ch,radial,sh,east),w=add(-sh,radial,ch,east),v0=add(cb,h0,sb,w);
 // Stable meridional combination: use rho +/- arc and half-angle correction
 // rather than subtracting large nearly equal cosh/sinh products.
 if(a.arc===0)return result(a,-1,p0,h0,w,v0,p0.slice(),h0.slice(),v0.slice(),sb,cb,rho);
 const forward=ch>=0?1:-1,delta=ch===0?1:forward===1?2*Math.sin(a.heading/2)**2:2*Math.sin((PI-Math.abs(a.heading))/2)**2;
 const u=rho+forward*a.arc,cs=Math.cosh(u),ss=Math.sinh(u),correction=forward*delta;
 const pt=cs-correction*sr*sa,pr=ss-correction*cr*sa,pe=sh*sa;
 const ht=forward*ss-correction*sr*ca,hr=forward*cs-correction*cr*ca,he=sh*ca;
 const p=[pt,pr*cp-pe*sp,pr*sp+pe*cp],h=[ht,hr*cp-he*sp,hr*sp+he*cp],v=add(cb,h,sb,w);
 return result(a,-1,p0,h0,w,v0,p,h,v,sb,cb,rho+Math.abs(a.arc));
}
