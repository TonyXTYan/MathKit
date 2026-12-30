(* Bounded real-machine reference, complex outputs are {Re,Im}. *)
ClearAll[LaplaceExponentialPolynomial,LaplaceOscillation,CausalGreen,ExponentialConvolution,
 FirstOrderResponse,VolterraExponentialResponse,VolterraExponentialGrid,lrBound,lrRecip,lrMul,lrShift,lrExprel,lrStored,lrMachine,lrExpm1,lrExprelMinusOne];
lrStored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
lrMachine[x_] := N[x,MachinePrecision];
lrBound[x_,lo_,hi_]:=NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[lrStored[lo]<=lrStored[x]<=lrStored[hi]];
lrMul[x_,y_]:={x[[1]]y[[1]]-x[[2]]y[[2]],x[[1]]y[[2]]+x[[2]]y[[1]]};
lrRecip[x_,y_]:=Module[{d=lrStored[x]^2+lrStored[y]^2},
 If[d<lrStored[N[10^-12]]^2,Return[$Failed]];lrMachine/@{lrStored[x]/d,-lrStored[y]/d}];
lrShift[a_,sigma_,omega_]:=If[lrBound[a,-50,50]&&lrBound[sigma,-1000,1000]&&lrBound[omega,-1000,1000]&&lrStored[N[sigma]]>lrStored[N[a]],
 lrMachine[lrStored[N[sigma]]-lrStored[N[a]]],$Failed];
LaplaceExponentialPolynomial[a_,k_,sigma_,omega_]:=Module[{d=lrShift[a,sigma,omega],z,w},
 If[d===$Failed||!IntegerQ[k]||!(0<=k<=8),Return[$Failed]];
 z=lrRecip[d,N[omega]];If[z===$Failed,Return[$Failed]];w=z;
 Do[w=j lrMul[w,z],{j,1,k}];w];
LaplaceOscillation[kind_,a_,freq_,sigma_,omega_]:=Module[{d=lrShift[a,sigma,omega],v=N[freq],w=N[omega],dx,vx,wx,l,r,den},
 If[d===$Failed||!lrBound[freq,-50,50]||!MemberQ[{"cos","sin"},kind],Return[$Failed]];
 If[lrStored[v]==0,Return[If[kind==="sin",{0.,0.},lrRecip[d,w]]]];
 dx=lrStored[N[sigma]]-lrStored[N[a]];vx=lrStored[v];wx=lrStored[w];
 l=dx^2+(wx-vx)^2;r=dx^2+(wx+vx)^2;
 If[Min[l,r]<lrStored[N[10^-12]]^2,Return[$Failed]];den=l r;
 lrMachine/@If[kind==="cos",{dx (dx^2+wx^2+vx^2)/den,wx (vx^2-dx^2-wx^2)/den},
   {vx (dx^2+vx^2-wx^2)/den,-2 vx dx wx/den}]];
CausalGreen[a_,t_,tau_:0]:=Module[{dt},
 If[!lrBound[a,-50,50]||!lrBound[t,-10,10]||!lrBound[tau,-10,10],Return[$Failed]];
 dt=lrStored[N[t]]-lrStored[N[tau]];If[dt>10,Return[$Failed]];If[dt<0,0.,Exp[N[a]lrMachine[dt]]]];
lrExpm1[z_] := If[Abs[lrStored[z]]<2^-1020,z,2 Exp[z/2] Sinh[z/2]];
lrExprelMinusOne[z_] := If[Abs[lrStored[z]]<=1/2,lrMachine[Sum[lrStored[z]^j/(j+1)!,{j,1,16}]],lrExpm1[z]/z-1];
lrExprel[z_]:=If[Abs[lrStored[z]]<=10^-4,1+z (1/2+z (1/6+z (1/24+z/120))),lrExpm1[z]/z];
ExponentialConvolution[a_,b_,t_]:=Module[{x=N[a],y=N[b],u=N[t]},
 If[!lrBound[a,-50,50]||!lrBound[b,-50,50]||!lrBound[t,-10,10],Return[$Failed]];
 If[lrStored[u]<=0,0.,u lrExprel[-Abs[x-y]u] Exp[Max[x,y]u]]];
FirstOrderResponse[a_,b_,y0_,t_]:=Module[{x=N[a],y=N[b],u=N[t],initial=N[y0],d,z,ea},
 If[!lrBound[a,-50,50]||!lrBound[b,-50,50]||!lrBound[y0,-10^6,10^6]||!lrBound[t,0,10],Return[$Failed]];
 d=lrStored[x]-lrStored[y];z=lrMachine[-d lrStored[u]];ea=Exp[x u];
 If[Abs[lrStored[z]]<=1/2,Return[lrMachine[(lrStored[initial]+lrStored[u]+lrStored[u]lrStored[lrExprelMinusOne[z]])lrStored[ea]]]];
 If[d>0,Return[lrMachine[((1+d lrStored[initial])lrStored[ea]-lrStored[Exp[y u]])/d]]];
 initial ea+ExponentialConvolution[a,b,t]];
VolterraExponentialResponse[a_,b_,lam_,t_]:=Module[{x=N[a],y=N[b],l=N[lam],u=N[t],c,cv,z},
 If[!AllTrue[{a,b,lam},lrBound[#,-20,20]&]||!lrBound[t,0,10],Return[$Failed]];
 c=x+l;z=lrMachine[(lrStored[x]+lrStored[l]-lrStored[y])lrStored[u]];
 If[Abs[lrStored[z]]<=1/2,Return[lrMachine[(1+lrStored[l]lrStored[u]+lrStored[l]lrStored[u]lrStored[lrExprelMinusOne[z]])lrStored[Exp[y u]]]]];
 cv=ExponentialConvolution[c,y,u];If[lrStored[y]>lrStored[c],Exp[c u]+(y-x)cv,Exp[y u]+l cv]];
VolterraExponentialGrid[a_,b_,lam_,T_,steps_]:=Module[{h,r,q,z=0.,y=1.,ts,ys,zs,t,f,direct,force,l=N[lam]},
 If[!AllTrue[{a,b,lam},lrBound[#,-20,20]&]||!lrBound[T,10^-10,10]||!IntegerQ[steps]||!(1<=steps<=4096),Return[$Failed]];
 h=N[T]/steps;r=Exp[N[a]h];q=r lrMachine[(steps+lrStored[l]lrStored[N[T]])/steps];
 force=lrExpm1[lrMachine[(lrStored[N[b]]-lrStored[N[a]])lrStored[h]]];
 ts=ConstantArray[0.,steps+1];ys=ConstantArray[0.,steps+1];zs=ConstantArray[0.,steps+1];
 Do[t=i h;f=Exp[N[b]t];direct=f+l z;
  If[lrStored[l]==0,y=f,If[lrStored[N[a]]!=lrStored[N[b]]&&Abs[direct]>=.25(Abs[f]+Abs[l z]),y=direct]];
  ts[[i+1]]=t;zs[[i+1]]=z;ys[[i+1]]=y;
  If[i<steps,y=q y+r f force;z=q z+r h f],{i,0,steps}];
 <|"times"->ts,"values"->ys,"auxiliary"->zs,"step"->h,"homogeneousMultiplier"->q,"contractive"->(Abs[lrStored[q]]<1)|>];

ClearAll[LaplaceTransformInfo];
LaplaceTransformInfo[kind_,a_,parameter_]:=Module[{p,v},
 If[!lrBound[a,-50,50],Return[$Failed]];
 Which[kind==="poly",If[!IntegerQ[parameter]||!(0<=parameter<=8),Return[$Failed]];
   p={<|"point"->{a,0},"order"->parameter+1|>},
  MemberQ[{"cos","sin"},kind],If[!lrBound[parameter,-50,50],Return[$Failed]];
   v=Abs[parameter];
   If[lrStored[N[v]]==0&&kind==="sin",Return[<|"roc"->"all-complex","boundary"->Null,"poles"->{},
      "evaluatorRequiresRealGreaterThan"->a|>]];
   p=If[lrStored[N[v]]==0,{<|"point"->{a,0},"order"->1|>},
     {<|"point"->{a,-v},"order"->1|>,<|"point"->{a,v},"order"->1|>}],
  True,Return[$Failed]];
 <|"roc"->"strict-right","boundary"->a,"poles"->p,"evaluatorRequiresRealGreaterThan"->a|>];
