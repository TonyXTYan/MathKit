(* Exact bounded integer-scale P1 finite-element reference. *)
BeginPackage["MathKit`FemPoisson`"];
PoissonFem1D::usage="Exact 1D Poisson with bounded integer mesh, quadratic forcing and Dirichlet/flux right boundary.";
Begin["`Private`"];
valid[x_,limit_]:=IntegerQ[x]&&-limit<=x<=limit;
vec[a_,lo_,hi_,lim_]:=ListQ[a]&&lo<=Length[a]<=hi&&AllTrue[a,valid[#,lim]&];
rat[a_,b_:1]:=Module[{v=a/b},If[Denominator[v]==1,ToString[Numerator[v],InputForm],ToString[Numerator[v],InputForm]<>"/"<>ToString[Denominator[v],InputForm]]];
residual[h_,f_,s_,d_,q_]:=Table[If[i==1,-First[s],If[i==Length[h]+1,Last[s]-d q,s[[i-1]]-s[[i]]]]-d/12 f[[i]],{i,Length[f]}];
energy[h_,f_,s_,u_,d_,q_]:=Total[h s s]-d/6 Total[f u]-2 d q Last[u];
PoissonFem1D[mesh_,force_,left_,right_,kind_:"dirichlet",trial_:Null]:=Module[
 {x=mesh,f=force,l=left,r=right,h,n,len,load,el,a,b,c,aa,bb,v,p,dir,d,q,s0,s,u,e,res,tr=Null,t,hp,dt,ut,st,et,gap,var,diag},
 If[!vec[x,2,17,8]||!vec[f,3,3,8]||!valid[l,16]||!valid[r,16]||!MemberQ[{"dirichlet","flux"},kind],Return[$Failed]];
 h=Differences[x];If[!AllTrue[h,#>0&],Return[$Failed]];
 n=Length[h];len=Total[h];load=ConstantArray[0,n+1];el={};
 Do[v=h[[i]];a=f[[1]]+f[[2]] x[[i]]+f[[3]] x[[i]]^2;b=v(f[[2]]+2 f[[3]] x[[i]]);c=f[[3]] v^2;
  aa=v(6 a+2 b+c);bb=v(6 a+4 b+3 c);load[[i]]+=aa;load[[i+1]]+=bb;AppendTo[el,{rat[aa,12],rat[bb,12]}],{i,n}];
 p=Prepend[Accumulate[Rest[Most[load]]],0];dir=kind==="dirichlet";d=If[dir,12 len,12];q=If[dir,0,r];
 s0=If[dir,12(r-l)+h.p,load[[n+1]]+12 r+Last[p]];s=s0-If[dir,len,1] p;u=Prepend[Accumulate[h s]+d l,d l];
 e=energy[h,load,s,u,d,q];res=residual[h,load,s,d,q];
 If[trial=!=Null,t=trial;If[!vec[t,n+1,n+1,16]||First[t]!=l||(dir&&Last[t]!=r),Return[$Failed]];
  hp=Times@@h;dt=d hp;ut=t dt;st=Differences[ut]/h;et=energy[h,load,st,ut,dt,q];gap=et-e hp^2;var=Total[h (st-s hp)^2];
  If[gap!=var,Return[$Failed]];
  tr=<|"energy"->rat[et,2 dt^2],"gap"->rat[gap,2 dt^2],"variationEnergy"->rat[var,2 dt^2],"weakResidual"->(rat[#,dt]&/@residual[h,load,st,dt,q])|>];
 diag=Join[{rat[1,First[h]]},Table[rat[h[[i-1]]+h[[i]],h[[i-1]] h[[i]]],{i,2,n}],{rat[1,Last[h]]}];
 <|"elementStiffness"->(rat[1,#]&/@h),"elementLoads"->el,"stiffnessDiagonal"->diag,
 "stiffnessOffDiagonal"->(rat[-1,#]&/@h),"loads"->(rat[#,12]&/@load),"values"->(rat[#,d]&/@u),"slopes"->(rat[#,d]&/@s),
 "weakResidual"->(rat[#,d]&/@res),"energy"->rat[e,2 d^2],"trial"->tr|>];
End[];EndPackage[];
