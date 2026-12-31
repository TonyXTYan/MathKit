BeginPackage["ConstantCurvatureGeodesics`"];
SphereGeodesic::usage="SphereGeodesic[r,latitude,longitude,heading,arc,beta] analytic bounded sphere embedding.";
HyperbolicGeodesic::usage="HyperbolicGeodesic[r,rho,longitude,heading,arc,beta] analytic bounded hyperboloid embedding.";
Begin["`Private`"];
tag=Unique["GeodesicError"];pi64=N[Pi,MachinePrecision];eps=2.^-52;
fail[s_]:=Throw[Failure["GeodesicDomain",<|"MessageTemplate"->s|>],tag];
exact[x_]:=If[IntegerQ[x],x,SetPrecision[x,Infinity]];
same[x_,y_]:=exact[x]===exact[y];
real[x_,lo_,hi_]:=Module[{y},
 If[!(IntegerQ[x]||(MachineNumberQ[x]&&Head[x]===Real)),fail["bounded binary64 real"]];
 If[!TrueQ[exact[lo]<=exact[x]<=exact[hi]],fail["bounded finite real"]];
 y=N[x,MachinePrecision];If[!TrueQ[exact[lo]<=exact[y]<=exact[hi]],fail["bounded finite real"]];y];
sc[x_]:=Which[same[x,0.],{0.,1.},same[x,pi64/2],{1.,0.},same[x,-pi64/2],{-1.,0.},same[Abs[x],pi64],{0.,-1.},same[Abs[x],2 pi64],{0.,1.},True,{Sin[x],Cos[x]}];
add[a_,x_,b_,y_]:=a x+b y;
dotmetric[x_,y_,sign_]:=Module[{vlist={sign x[[1]] y[[1]],x[[2]] y[[2]],x[[3]] y[[3]]},s=0.,c=0.,t},
 Do[t=s+v;c+=If[Abs[s]>=Abs[v],(s-t)+v,(v-t)+s];s=t,{v,vlist}];s+c];
diagnostics[p_,h_,w_,v_,sign_,cb_,sb_,indicator_]:=Module[{d,m,resolved},
 d=<|"positionNorm"->Abs[dotmetric[p,p,sign]-sign],"tangentNorm"->Abs[dotmetric[h,h,sign]-1],"transverseNorm"->Abs[dotmetric[w,w,sign]-1],"positionTangent"->Abs[dotmetric[p,h,sign]],"positionTransverse"->Abs[dotmetric[p,w,sign]],"tangentTransverse"->Abs[dotmetric[h,w,sign]],"transportedNorm"->Abs[dotmetric[v,v,sign]-1],"positionTransported"->Abs[dotmetric[p,v,sign]],"transportAlong"->Abs[dotmetric[v,h,sign]-cb],"transportAcross"->Abs[dotmetric[v,w,sign]-sb]|>;
 m=Max[Values[d]];If[!TrueQ[m<=10.^-8],fail["embedding residual unresolved"]];
 resolved[x_]:=Map[TrueQ[exact[Abs[#]]>exact[1024 indicator]]&,x];
 <|"residuals"->d,"maxResidual"->m,"errorIndicator"->indicator,"positionRelativeResolved"->resolved[p],"tangentRelativeResolved"->resolved[h],"transportRelativeResolved"->resolved[v]|>];
args[r0_,lon0_,heading0_,beta0_,arc0_,maxarc_]:=Module[{r,lon,heading,beta,arc,distance},
 r=real[r0,1.*^-50,1.*^50];lon=real[lon0,-pi64,pi64];heading=real[heading0,-pi64,pi64];beta=real[beta0,-pi64,pi64];arc=real[arc0,-maxarc,maxarc];
 distance=r arc;If[!same[arc,0.]&&TrueQ[Abs[exact[distance]]<2^-1022],fail["physical arc under-resolution"]];
 {r,lon,heading,beta,arc,distance}];
result[a_,sgn_,p0_,h0_,w_,v0_,p_,h_,v_,sb_,cb_,scale_]:=Module[{indicator},
 indicator=64 eps (1+scale) Max[1,Max[Abs[p0]],Max[Abs[h0]],Max[Abs[w]]] Max[1,If[sgn==1,1,Cosh[a[[5]]]]];
 Join[<|"radius"->a[[1]],"curvature"->sgn/(a[[1]] a[[1]]),"signedArc"->a[[5]],"signedDistance"->a[[6]],"metric"->If[sgn==1,"euclidean","lorentzian"],"startPosition"->p0,"startTangent"->h0,"startTransport"->v0,"position"->p,"tangent"->h,"transverse"->w,"transport"->v|>,diagnostics[p,h,w,v,sgn,cb,sb,indicator]]];
SphereGeodesic[r_,latitude_,longitude_,heading_,arc_,beta_]:=Catch[Module[{a=args[r,longitude,heading,beta,arc,2 pi64],lat=real[latitude,-pi64/2,pi64/2],sl,cl,sp,cp,sh,ch,sa,ca,sb,cb,p0,north,east,h0,w,v0,p,h,v},
 {sl,cl}=sc[lat];{sp,cp}=sc[a[[2]]];{sh,ch}=sc[a[[3]]];{sa,ca}=sc[a[[5]]];{sb,cb}=sc[a[[4]]];
 p0={cl cp,cl sp,sl};north={-sl cp,-sl sp,cl};east={-sp,cp,0.};h0=add[ch,north,sh,east];w=add[-sh,north,ch,east];v0=add[cb,h0,sb,w];
 p=add[ca,p0,sa,h0];h=add[-sa,p0,ca,h0];v=add[cb,h,sb,w];result[a,1,p0,h0,w,v0,p,h,v,sb,cb,Abs[lat]+Abs[a[[5]]]]],tag];
HyperbolicGeodesic[r_,rho0_,longitude_,heading_,arc_,beta_]:=Catch[Module[{a=args[r,longitude,heading,beta,arc,4.],rho=real[rho0,0.,4.],sp,cp,sh,ch,sb,cb,sr,cr,sa,ca,p0,radial,east,h0,w,v0,forward,delta,u,cs,ss,correction,pt,pr,pe,ht,hr,he,p,h,v,scale},
 scale=rho+Abs[a[[5]]];If[TrueQ[exact[scale]>5],fail["combined rapidity cap"]];
 {sp,cp}=sc[a[[2]]];{sh,ch}=sc[a[[3]]];{sb,cb}=sc[a[[4]]];sr=Sinh[rho];cr=Cosh[rho];sa=Sinh[a[[5]]];ca=Cosh[a[[5]]];
 p0={cr,sr cp,sr sp};radial={sr,cr cp,cr sp};east={0.,-sp,cp};h0=add[ch,radial,sh,east];w=add[-sh,radial,ch,east];v0=add[cb,h0,sb,w];
 If[same[a[[5]],0.],Return[result[a,-1,p0,h0,w,v0,p0,h0,v0,sb,cb,rho]]];
 forward=If[exact[ch]>=0,1,-1];delta=If[same[ch,0.],1.,If[forward==1,2 Sin[a[[3]]/2]^2,2 Sin[(pi64-Abs[a[[3]]])/2]^2]];
 u=rho+forward a[[5]];cs=Cosh[u];ss=Sinh[u];correction=forward delta;
 pt=cs-correction sr sa;pr=ss-correction cr sa;pe=sh sa;ht=forward ss-correction sr ca;hr=forward cs-correction cr ca;he=sh ca;
 p={pt,pr cp-pe sp,pr sp+pe cp};h={ht,hr cp-he sp,hr sp+he cp};v=add[cb,h,sb,w];result[a,-1,p0,h0,w,v0,p,h,v,sb,cb,scale]],tag];
End[];EndPackage[];
