BeginPackage["MathKit`HamiltonianMaps`"];
PlanarPoissonBracket::usage="Bounded exact planar polynomial Poisson bracket.";
CanonicalShearOrbit::usage="Bounded exact canonical nonlinear shear orbit and tangent certificate.";
HarmonicStepCertificate::usage="Exact scaled harmonic Verlet and Euler step certificates.";
Begin["`Private`"];
intQ[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
poly[x_]:=Module[{q,p,c,r=<||>,idx},If[!ListQ[x]||Length[x]>15,Throw[$Failed,mapFailure]];
 Do[If[!ListQ[t]||Length[t]!=3,Throw[$Failed,mapFailure]];{q,p,c}=t;
  If[!intQ[q,0,4]||!intQ[p,0,4]||!intQ[c,-16,16]||q+p>4,Throw[$Failed,mapFailure]];
  idx=8 q+p;AssociateTo[r,idx->(Lookup[r,idx,0]+c)],{t,x}];r];
PlanarPoissonBracket[f_,g_]:=Catch[Module[{a=poly[f],b=poly[g],h=<||>,q,p,u,v,z,idx},
 Do[{q,p}={Quotient[i,8],Mod[i,8]};{u,v}={Quotient[j,8],Mod[j,8]};z=a[i] b[j](q v-p u);
  If[z!=0,idx=8(q+u-1)+p+v-1;AssociateTo[h,idx->(Lookup[h,idx,0]+z)]],{i,Keys[a]},{j,Keys[b]}];
 Table[{Quotient[i,8],Mod[i,8],h[i]},{i,Reverse[Sort[Select[Keys[h],h[#]!=0&]]]}]],mapFailure];
CanonicalShearOrbit[q0_,p0_,k_,steps_]:=Catch[Module[{q=q0,p=p0,a=1,b=0,c=0,d=1,rows,t,oq,op,det,tr,sigma,bounded},
 If[!intQ[q,-4,4]||!intQ[p,-4,4]||!intQ[k,-2,2]||!intQ[steps,0,8],Throw[$Failed,mapFailure]];
 bounded[x_]:=If[intQ[x,-1000000,1000000],x,Throw[$Failed,mapFailure]];
 rows={{q,p,a,b,c,d,2,1}};
 Do[t=2 k q;{oq,op}={q,p};p=bounded[p+k q^2];q=bounded[q+p];
  {a,b,c,d}=bounded/@{(1+t)a+c,(1+t)b+d,t a+c,t b+d};det=a d-b c;tr=a^2+b^2+c^2+d^2;
  If[det!=1||q-p!=oq||p-k(q-p)^2!=op,Throw[$Failed,mapFailure]];
  AppendTo[rows,{q,p,a,b,c,d,tr,det}],{steps}];
 tr=rows[[-1,7]];sigma=Sqrt[(tr+Sqrt[(tr-2)(tr+2)])/2];
 <|"rows"->rows,"finiteTimeLogStretch"->If[steps==0,Null,N[Log[sigma]/steps]]|>],mapFailure];
HarmonicStepCertificate[q_,p_,steps_]:=Catch[Module[{vq=q,vp=p,vd=1,eq=q,ep=p,ed=1,shadow,energy,row,verlet,euler,v,e},
 If[!intQ[q,-4,4]||!intQ[p,-4,4]||!intQ[steps,0,4],Throw[$Failed,mapFailure]];
 shadow=15 q^2+16 p^2;energy=q^2+p^2;row[x_,y_,den_]:={x,y,den,x^2+y^2,2 den^2,15 x^2+16 y^2};
 verlet={row[q,p,1]};euler={row[q,p,1]};
 Do[{vq,vp}={28 vq+16 vp,-15 vq+28 vp};vd*=32;{eq,ep}={2 eq+ep,-eq+2 ep};ed*=2;
  v=row[vq,vp,vd];e=row[eq,ep,ed];If[v[[6]]!=shadow vd^2||e[[4]]!=energy 5^i,Throw[$Failed,mapFailure]];
  AppendTo[verlet,v];AppendTo[euler,e],{i,1,steps}];
 <|"verlet"->verlet,"euler"->euler|>],mapFailure];
End[];EndPackage[];
