(* Bounded Legendre, associated Legendre, complex spherical modes and Gauss rule. *)
BeginPackage["MathKit`LegendreSpherical`"];
LegendreCoefficients::usage="LegendreCoefficients[l] returns common-denominator exact coefficients.";
LegendreJet::usage="LegendreJet[l,x] evaluates ordinary Legendre value and two x derivatives.";
AssociatedLegendre::usage="AssociatedLegendre[l,m,x] evaluates Condon-Shortley value and polar derivative.";
SphericalHarmonic::usage="SphericalHarmonic[l,m,theta,phi] returns normalized complex Y_l^m and angular derivatives.";
GaussLegendre::usage="GaussLegendre[n] returns bounded Gaussian Legendre nodes, weights and residual diagnostics.";
Begin["`Private`"];
piMachine=N[Pi];poleSine=2^-60;
fail[]:=Throw[$Failed,legendreTag];
order[l_]:=If[IntegerQ[l]&&0<=l<=16,l,fail[]];
degree[l_,m_]:=If[IntegerQ[m]&&-l<=m<=l,m,fail[]];
stored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
same[x_,y_]:=stored[x]===stored[y];
bounded[x_,a_,b_]:=Module[{r},If[!MemberQ[{Integer,Rational,Real},Head[x]]||!(stored[a]<=stored[x]<=stored[b]),fail[]];
 r=SetPrecision[x,MachinePrecision];If[!(stored[a]<=stored[r]<=stored[b])||(!same[x,0]&&same[r,0.]),fail[]];r];
LegendreCoefficients[l_]:=Catch[Module[{n=order[l],c,k},c=ConstantArray[0,n+1];
 Do[c[[n-2k+1]]=(-1)^k Binomial[n,k]Binomial[2n-2k,n],{k,0,Floor[n/2]}];
 <|"numerators"->(ToString/@c),"denominator"->ToString[2^n]|>],legendreTag];
jets[l_,x_]:=Module[{a={1.,0.,0.},b={x,1.,0.},c,k},If[l==0,Return[a]];
 Do[c={((2k+1)x b[[1]]-k a[[1]])/(k+1),((2k+1)(b[[1]]+x b[[2]])-k a[[2]])/(k+1),((2k+1)(2b[[2]]+x b[[3]])-k a[[3]])/(k+1)};a=b;b=c,{k,1,l-1}];b];
LegendreJet[l_,x_]:=Catch[Module[{n=order[l],v},v=jets[n,bounded[x,-1,1]];<|"value"->v[[1]],"derivative"->v[[2]],"secondDerivative"->v[[3]]|>],legendreTag];
assoc[l_,m_,c_,s_]:=Module[{p=1.,dp=0.,v,d,a,da,b,db,q,dq,k},
 Do[v=-(2k-1)s p;d=-(2k-1)(c p+s dp);p=v;dp=d,{k,m}];
 If[l==m,Return[{p,dp}]];a=p;da=dp;b=(2m+1)c p;db=(2m+1)(-s p+c dp);
 Do[q=((2k+1)c b-(k+m)a)/(k-m+1);dq=((2k+1)(-s b+c db)-(k+m)da)/(k-m+1);
 a=b;da=db;b=q;db=dq,{k,m+1,l-1}];{b,db}];
ratio[l_,m_]:=Fold[#1/#2&,1.,Range[l-m+1,l+m]];
AssociatedLegendre[l_,m_,x_]:=Catch[Module[{n=order[l],mm,k,xx,s,v,f},mm=degree[n,m];k=Abs[mm];xx=bounded[x,-1,1];s=Sqrt[(1-xx)(1+xx)];v=assoc[n,k,xx,s];
 f=If[mm<0,(-1)^k ratio[n,k],1.];<|"value"->f v[[1]],"polarDerivative"->f v[[2]]|>],legendreTag];
phase[k_,phi_]:=Module[{j=SelectFirst[Range[-4,4],same[phi,# piMachine/2]&,Missing[]]},
 If[MissingQ[j],{Cos[k phi],Sin[k phi]},{{1,0},{0,1},{-1,0},{0,-1}}[[Mod[k j,4]+1]]]];
SphericalHarmonic[l_,m_,theta_,phi_]:=Catch[Module[{n=order[l],mm,k,th,ph,pole,c,s,v,normal,sgn,a,da,uv,z,dth,dph,power},
 mm=degree[n,m];k=Abs[mm];th=bounded[theta,0,piMachine];ph=bounded[phi,-2piMachine,2piMachine];
 pole=same[th,0.]||same[th,piMachine];c=Which[same[th,0.],1.,same[th,piMachine],-1.,True,Cos[th]];s=If[pole,0.,Sin[th]];
 If[k>0&&!pole&&stored[s]<poleSine,fail[]];v=assoc[n,k,c,s];normal=Sqrt[((2n+1)/(4piMachine))ratio[n,k]];sgn=If[mm<0&&OddQ[k],-1,1];
 a=sgn normal v[[1]];da=sgn normal v[[2]];uv=phase[mm,ph];z=a uv;dth=da uv;dph={-mm z[[2]],mm z[[1]]};
 power=If[!same[a,0.]&&stored[a]^2<=2^-1075,Null,a*a];
 <|"value"->z,"thetaDerivative"->dth,"phiDerivative"->dph,"amplitude"->a,"normalization"->normal,"absSquared"->power,"logAbsSquared"->If[same[a,0.],Null,2 Log[Abs[a]]]|>],legendreTag];
roots[n_]:=Module[{prev={},edges,r,k,j,a,b,fa,fb,c,f,it},
 Do[edges=Join[{-1.},prev,{1.}];r={};
  Do[a=edges[[j]];b=edges[[j+1]];fa=jets[k,a][[1]];fb=jets[k,b][[1]];If[!(stored[fa]stored[fb]<0),fail[]];
   Do[c=a+(b-a)/2;If[same[c,a]||same[c,b],Break[]];f=jets[k,c][[1]];
    If[same[f,0.],a=b=c;fa=fb=0.;Break[]];
    If[(stored[f]<0)===(stored[fa]<0),a=c;fa=f,b=c;fb=f],{it,80}];
   AppendTo[r,If[Abs[fa]<=Abs[fb],a,b]],{j,k}];
  Do[r[[j]]=-r[[k+1-j]],{j,Floor[k/2]}];If[OddQ[k],r[[(k+1)/2]]=0.];prev=r,{k,n}];prev];
GaussLegendre[n_]:=Catch[Module[{k=order[n],nodes,weights,root,moments,moment,d,j,i},
 If[k==0,fail[]];nodes=roots[k];
 weights=Map[Function[x,d=jets[k,x][[2]];2/((1-x)(1+x)d*d)],nodes];
 root=Max[Abs[jets[k,#][[1]]]&/@nodes];moments=Table[If[j==0,Total[weights],Total[weights nodes^j]],{j,0,2k-1}];
 moment=Max[Table[Abs[moments[[j+1]]-If[OddQ[j],0.,2./(j+1)]],{j,0,2k-1}]];
 If[!AllTrue[nodes,-1<stored[#]<1&]||!AllTrue[Differences[nodes],stored[#]>0&]||!AllTrue[weights,stored[#]>0&]||stored[root]>2 10^-13||stored[moment]>2 10^-12,fail[]];
 <|"nodes"->nodes,"weights"->weights,"theoreticalDegree"->2k-1,"rootResidualMax"->root,"momentResidualMax"->moment,"weightSum"->First[moments],"certificateValid"->True|>],legendreTag];
End[];EndPackage[];
