(* Exact Gaussian integer Gram certificates, bounded numerical Schmidt factors. *)
BeginPackage["MathKit`ComplexSchmidt`"];
ComplexSchmidt::usage="ComplexSchmidt[input] evaluates a nonzero 2 x N Gaussian integer amplitude matrix, each entry {re,im}.";
Begin["`Private`"];
valid[z_]:=ListQ[z]&&Length[z]==2&&AllTrue[z,IntegerQ[#]&&-16<=#<=16&];
pair[z_]:={Re[z],Im[z]};
norm2[z_]:=Total[Abs[Flatten[z]]^2];
unit[v_]:=v/Sqrt[norm2[v]];
gauge[v_,k_]:=Module[{z=v[[k]],u,d},d=Abs[z];u=v Conjugate[z]/d;u[[k]]=d;u];
ComplexSchmidt[input_]:=Module[{n,aa,ga,gb,a,d,z,t,det,disc,minor,rk,repeat,delta,large,small,prob,coeff,u,u0,u1,left,right,normal,term,r1,r2,recon,full,re,lo,ro,ne,purity,entropy,j,k},
 If[!ListQ[input]||Length[input]!=2||!ListQ[input[[1]]]||!(1<=Length[input[[1]]]<=8),Return[$Failed]];
 n=Length[input[[1]]];If[!AllTrue[input,ListQ[#]&&Length[#]==n&&AllTrue[#,valid]&],Return[$Failed]];
 aa=Map[#[[1]]+I #[[2]]&,input,{2}];ga=aa.ConjugateTranspose[aa];gb=Transpose[aa].Conjugate[aa];
 a=Re[ga[[1,1]]];d=Re[ga[[2,2]]];z=ga[[1,2]];t=a+d;If[t==0,Return[$Failed]];
 det=a d-Abs[z]^2;disc=(a-d)^2+4 Abs[z]^2;
 minor=Sum[Abs[aa[[1,j]]aa[[2,k]]-aa[[1,k]]aa[[2,j]]]^2,{j,n},{k,j+1,n}];
 If[det<0||minor!=det||Tr[gb]!=t||Tr[gb.gb]!=t^2-2det,Return[$Failed]];
 rk=If[det==0,1,2];repeat=disc==0;delta=Sqrt[N[disc]];large=(t+delta)/2;small=det/large;
 prob={large/t,small/t};coeff=Sqrt[prob];
 u=If[repeat,{1.,0.},If[a>=d,unit[{delta+a-d,2 Conjugate[z]}],unit[{2z,delta-a+d}]]];
 u0=gauge[u,If[a>=d,1,2]];u1=gauge[{-Conjugate[u0[[2]]],Conjugate[u0[[1]]]},If[repeat,2,If[a<=d,1,2]]];
 left={u0,u1};right=Table[If[k>rk,Null,Conjugate[left[[k]]].aa/Sqrt[If[k==1,large,small]]],{k,2}];
 normal=N[aa]/Sqrt[N[t]];term[k_]:=If[right[[k]]===Null,ConstantArray[0.,{2,n}],coeff[[k]] Outer[Times,left[[k]],right[[k]]]];
 r1=term[1];r2=term[2];recon=r1+r2;full=norm2[normal-recon];re=norm2[normal-r1];
 lo=Abs[Conjugate[left[[1]]].left[[2]]]^2;ro=If[rk==2,Abs[Conjugate[right[[1]]].right[[2]]]^2,0.];
 ne=Max[Abs[norm2[#]-1]& /@ Join[left,DeleteCases[right,Null]]];
 If[full>10^-24||Abs[re-prob[[2]]]>10^-12||lo>10^-24||ro>10^-24||ne>10^-12,Return[$Failed]];
 purity=ToString[(t^2-2det)/t^2,InputForm];entropy=-Total[Map[If[#==0,0,# Log[#]]&,prob]];
 <|"gramA"->Map[pair,ga,{2}],"gramB"->Map[pair,gb,{2}],"normSquared"->t,"determinantNumerator"->det,"minorSquareSum"->minor,"discriminant"->disc,
 "rank"->rk,"repeatedSpectrum"->repeat,"purity"->purity,"probabilities"->prob,"coefficients"->coeff,"left"->Map[pair,left,{2}],
 "right"->Map[If[#===Null,Null,pair/@#]&,right],"rankOne"->Map[pair,r1,{2}],"reconstructed"->Map[pair,recon,{2}],
 "rankOneResidualSquared"->re,"tailNormSquared"->prob[[2]],"fullResidualSquared"->full,"leftOrthogonalitySquared"->lo,"rightOrthogonalitySquared"->ro,"normError"->ne,
 "entropyNats"->entropy,"certificateValid"->True|>];
End[];EndPackage[];
