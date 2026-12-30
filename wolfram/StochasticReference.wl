(* Bounded dyadic ticks, exact integer intermediate arithmetic. Source-only reference. *)
ClearAll[dyadicIncrementCertificate,pairedGbmDyadic,dyadicImportanceEstimate,srInt,srVec,srCoarse,srTrace,srFactor,srState,srIntegrate,srFraction];
srInt[x_,l_,u_]:=If[IntegerQ[x]&&l<=x<=u,x,Throw[$Failed,"stochasticReference"]];
srVec[v_,m_,l_,u_]:=If[ListQ[v]&&1<=Length[v]<=m,srInt[#,l,u]&/@v,Throw[$Failed,"stochasticReference"]];
srCoarse[v_,b_]:=Module[{n=srInt[b,1,Length[v]]},If[Mod[Length[v],n]!=0,Throw[$Failed,"stochasticReference"]];Total/@Partition[v,n]];
srTrace[v_]:=Module[{w=0,q=0,l=0,r=0,path={0}},Do[l+=w*d;q+=d*d;w+=d;r+=w*d;AppendTo[path,w],{d,v}];
  <|"increments"->v,"path"->path,"quadraticVariation"->q,"leftIntegral"->l,"rightIntegral"->r,"twiceMidpointIntegral"->l+r|>];
dyadicIncrementCertificate[d_,b_]:=Catch[Module[{v=srVec[d,4096,-8192,8192]},<|"fine"->srTrace[v],"coarse"->srTrace[srCoarse[v,b]]|>],"stochasticReference"];
srFactor[m_,s_,t_,d_,milstein_]:=Module[{B=1024,a},a=B^2+m*t+s*d;
  N[If[milstein,(2 B^2 a+s^2 (d^2-t B))/(2 B^4),a/B^2],MachinePrecision]];
srState[x_,f_]:=Module[{y,stored},
  (* Exact stored machine values avoid approximate zero/boundary checks. *)
  If[SetPrecision[x,Infinity]==0||SetPrecision[f,Infinity]==0,Return[0.]];
  stored=SetPrecision[x,Infinity] SetPrecision[f,Infinity];
  If[Abs[stored]<2^-1022-2^-1075||Abs[stored]>=(2-2^-52)2^1023+2^970,Throw[$Failed,"stochasticReference"]];
  y=N[stored,MachinePrecision];If[!MachineNumberQ[y]||Abs[SetPrecision[y,Infinity]]<2^-1022,Throw[$Failed,"stochasticReference"]];y];
srIntegrate[x_,m_,s_,t_,v_]:=Module[{e={x},mi={x}},Do[
  AppendTo[e,srState[Last[e],srFactor[m,s,t,d,False]]];AppendTo[mi,srState[Last[mi],srFactor[m,s,t,d,True]]],{d,v}];<|"euler"->e,"milstein"->mi|>];
pairedGbmDyadic[x0_,mm_,ss_,dd_,increments_,bb_]:=Catch[Module[
  {x=srInt[x0,0,10^6]/1024,m=srInt[mm,-2048,2048],s=srInt[ss,0,2048],dt=srInt[dd,1,1024],d,c,b,t,w,g,exact},
  d=srVec[increments,512,-8192,8192];b=srInt[bb,1,Length[d]];c=srCoarse[d,b];t=dt Length[d];
  If[t>65536,Throw[$Failed,"stochasticReference"]];w=Total[d];g=(2*1024*(m*t+s*w)-s^2*t)/(2*1024^3);
  exact=If[x==0,0.,Module[{z=N[Log[x]+g,80]},If[z<N[Log[2^-1022],80]||z>N[Log[(2-2^-52)2^1023],80],Throw[$Failed,"stochasticReference"]];N[Exp[z],MachinePrecision]]];
  <|"fine"->srIntegrate[N[x],m,s,dt,d],"coarse"->srIntegrate[N[x],m,s,dt*b,c],"exactFinal"->exact,
    "time"->N[t/1024],"terminalBrownian"->N[w/1024],"logGrowth"->N[g]|>],"stochasticReference"];
srFraction[a_,b_]:=With[{g=GCD[a,b]},{a/g,b/g}];
dyadicImportanceEstimate[payoffs_,weights_]:=Catch[Module[{y=srVec[payoffs,128,-8192,8192],w=srVec[weights,128,0,8192],n,z,Z,W,W2,Q,v},
  If[Length[y]!=Length[w],Throw[$Failed,"stochasticReference"]];n=Length[y];z=MapThread[Times,{y,w}];Z=Total[z];W=Total[w];W2=w.w;Q=z.z;
  v=If[n==1,Null,(n Q-Z^2)/(n (n-1) 1024^4)];
  <|"ordinary"->srFraction[Z,n 1024^2],"selfNormalized"->If[W==0,Null,srFraction[Z,1024 W]],"effectiveSize"->If[W==0,Null,srFraction[W^2,W2]],"meanWeight"->srFraction[W,n 1024],"sampleVariance"->If[v===Null,Null,N[v]],"standardError"->If[v===Null,Null,N[Sqrt[v/n]]]|>],"stochasticReference"];
