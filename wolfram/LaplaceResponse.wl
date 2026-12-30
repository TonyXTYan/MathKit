(* Bounded real-machine reference, complex outputs are {Re,Im}. *)
ClearAll[LaplaceExponentialPolynomial,LaplaceOscillation,CausalGreen,ExponentialConvolution,
 FirstOrderResponse,VolterraExponentialResponse,VolterraExponentialGrid,lrBound,lrRecip,lrMul,lrShift,lrExprel];
lrBound[x_,lo_,hi_]:=NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[lo<=x<=hi];
lrMul[x_,y_]:={x[[1]]y[[1]]-x[[2]]y[[2]],x[[1]]y[[2]]+x[[2]]y[[1]]};
lrRecip[x_,y_]:=Module[{r=Sqrt[x*x+y*y],d},If[r<10^-12,Return[$Failed]];d=r*r;{x/d,-y/d}];
lrShift[a_,sigma_,omega_]:=If[lrBound[a,-50,50]&&lrBound[sigma,-1000,1000]&&lrBound[omega,-1000,1000]&&N[sigma]>N[a],
 N[sigma]-N[a],$Failed];
LaplaceExponentialPolynomial[a_,k_,sigma_,omega_]:=Module[{d=lrShift[a,sigma,omega],z,w},
 If[d===$Failed||!IntegerQ[k]||!(0<=k<=8),Return[$Failed]];
 z=lrRecip[d,N[omega]];If[z===$Failed,Return[$Failed]];w=z;
 Do[w=j lrMul[w,z],{j,1,k}];w];
LaplaceOscillation[kind_,a_,freq_,sigma_,omega_]:=Module[{d=lrShift[a,sigma,omega],v=N[freq],w=N[omega],l,r,p},
 If[d===$Failed||!lrBound[freq,-50,50]||!MemberQ[{"cos","sin"},kind],Return[$Failed]];
 If[v==0,Return[If[kind==="sin",{0.,0.},lrRecip[d,w]]]];
 l=lrRecip[d,w-v];r=lrRecip[d,w+v];If[l===$Failed||r===$Failed,Return[$Failed]];
 p=lrMul[l,r];If[kind==="cos",lrMul[{d,w},p],v p]];
CausalGreen[a_,t_,tau_:0]:=Module[{dt},
 If[!lrBound[a,-50,50]||!lrBound[t,-10,10]||!lrBound[tau,-10,10],Return[$Failed]];
 dt=N[t]-N[tau];If[dt>10,Return[$Failed]];If[dt<0,0.,Exp[N[a]dt]]];
lrExprel[z_]:=If[Abs[z]<=10^-4,1+z (1/2+z (1/6+z (1/24+z/120))),2 Exp[z/2] Sinh[z/2]/z];
ExponentialConvolution[a_,b_,t_]:=Module[{x=N[a],y=N[b],u=N[t]},
 If[!lrBound[a,-50,50]||!lrBound[b,-50,50]||!lrBound[t,-10,10],Return[$Failed]];
 If[u<=0,0.,u lrExprel[-Abs[x-y]u] Exp[Max[x,y]u]]];
FirstOrderResponse[a_,b_,y0_,t_]:=If[lrBound[a,-50,50]&&lrBound[b,-50,50]&&
 lrBound[y0,-10^6,10^6]&&lrBound[t,0,10],N[y0]Exp[N[a]N[t]]+ExponentialConvolution[a,b,t],$Failed];
VolterraExponentialResponse[a_,b_,lam_,t_]:=Module[{x=N[a],y=N[b],l=N[lam],u=N[t],c,cv},
 If[!AllTrue[{a,b,lam},lrBound[#,-20,20]&]||!lrBound[t,0,10],Return[$Failed]];
 c=x+l;cv=ExponentialConvolution[c,y,u];
 If[y>c,Exp[c u]+(y-x)cv,Exp[y u]+l cv]];
VolterraExponentialGrid[a_,b_,lam_,T_,steps_]:=Module[{h,r,q,z=0.,ts,ys,zs,t,f},
 If[!AllTrue[{a,b,lam},lrBound[#,-20,20]&]||!lrBound[T,10^-10,10]||!IntegerQ[steps]||!(1<=steps<=4096),Return[$Failed]];
 h=N[T]/steps;r=Exp[N[a]h];q=r(1+N[lam]h);
 ts=ConstantArray[0.,steps+1];ys=ConstantArray[0.,steps+1];zs=ConstantArray[0.,steps+1];
 Do[t=i h;f=Exp[N[b]t];ts[[i+1]]=t;zs[[i+1]]=z;ys[[i+1]]=f+N[lam]z;
  If[i<steps,z=q z+r h f],{i,0,steps}];
 <|"times"->ts,"values"->ys,"auxiliary"->zs,"step"->h,"homogeneousMultiplier"->q,"contractive"->(Abs[q]<1)|>];

ClearAll[LaplaceTransformInfo];
LaplaceTransformInfo[kind_,a_,parameter_]:=Module[{p,v},
 If[!lrBound[a,-50,50],Return[$Failed]];
 Which[kind==="poly",If[!IntegerQ[parameter]||!(0<=parameter<=8),Return[$Failed]];
   p={<|"point"->{a,0},"order"->parameter+1|>},
  MemberQ[{"cos","sin"},kind],If[!lrBound[parameter,-50,50],Return[$Failed]];
   v=Abs[parameter];
   If[v==0&&kind==="sin",Return[<|"roc"->"all-complex","boundary"->Null,"poles"->{},
      "evaluatorRequiresRealGreaterThan"->a|>]];
   p=If[v==0,{<|"point"->{a,0},"order"->1|>},
     {<|"point"->{a,-v},"order"->1|>,<|"point"->{a,v},"order"->1|>}],
  True,Return[$Failed]];
 <|"roc"->"strict-right","boundary"->a,"poles"->p,"evaluatorRequiresRealGreaterThan"->a|>];
