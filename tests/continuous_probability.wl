Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ContinuousProbability.wl"}]];
rows=Select[Import[FileNameJoin[{DirectoryName[$InputFileName],"continuous-probability-fixtures.tsv"}],"Lines"],!StringStartsQ[#,"#"]&];
rows=StringSplit[#,"\t"]& /@ rows;
(* Only parse decimal fixture tokens, never arbitrary expression strings. *)
num[s_String]:=If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
vec[s_String]:=num /@ StringSplit[s,","];
stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
near[a_,b_]:=NumberQ[a]&&NumberQ[b]&&TrueQ[Abs[stored[a]-stored[b]]<=Max[5/10^323,Abs[stored[b]]/10^11]];
absnear[a_,b_]:=NumberQ[a]&&NumberQ[b]&&TrueQ[Abs[stored[a]-stored[b]]<=2/10^13];
rowTest[a_]:=Module[{t=First[a],v=Rest[a],k,r,n,l,q,u,w,expected},
 Switch[t,
 "N",r=NormalLaw[num[v[[1]]]];ListQ[r]&&And@@MapThread[near,{r,num /@ v[[2;;4]]}],
 "Q",near[NormalQuantile[num[v[[1]]]],num[v[[2]]]]&&near[NormalQuantile[num[v[[1]]],True],-num[v[[2]]]],
 "P",r=PoissonLaw[num[v[[1]]],num[v[[2]]]];ListQ[r]&&And@@MapThread[near,{r,num /@ v[[3;;5]]}],
 "K",PoissonQuantile[num[v[[1]]],num[v[[2]]]]===num[v[[3]]],
 "U",OpenUniform[num[v[[1]]]]===(num /@ v[[2;;3]]),
 "S",n=num[v[[3]]];l=num[v[[4]]];r=ContinuousSamples[v[[1]],num[v[[2]]],n,l];expected=vec[v[[5]]];
   u=ContinuousSamples[v[[1]],num[v[[2]]],3,l];w=If[ListQ[u],ContinuousSamples[v[[1]],u[[2]],n-3,l],$Failed];
   ListQ[r]&&ListQ[u]&&ListQ[w]&&r[[2]]===num[v[[6]]]&&And@@MapThread[absnear,{r[[1]],expected}]&&Join[u[[1]],w[[1]]]===r[[1]]&&w[[2]]===r[[2]],
 "C",r=MeanCoverage@@(num /@ v[[1;;4]]);AssociationQ[r]&&r["seed"]===num[v[[5]]]&&r["hits"]===num[v[[6]]]&&
   And@@MapThread[absnear,{Lookup[r,{"coverage","mcSe","bias","rmse","standardError","critical","halfWidth"}],num /@ v[[7;;13]]}]&&
   And@@MapThread[absnear,{r["estimates"],vec[v[[14]]]}],
 _,False]];
p=Exp[-.5];
tests=Join[Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[PoissonQuantile[.5,p],$Failed],
 VerificationTest[PoissonQuantile[.5,N[stored[p]-2^-53]],$Failed],
 VerificationTest[PoissonQuantile[.5,N[stored[p]+2^-53]],$Failed],
 VerificationTest[PoissonQuantile[.5,p-10^-10],0],
 VerificationTest[PoissonQuantile[.5,p+10^-10],1],
 VerificationTest[NormalQuantile[0],$Failed],
 VerificationTest[NormalQuantile[1],$Failed],
 VerificationTest[NormalQuantile[1.*^-301],$Failed],
 VerificationTest[NormalLaw[39],$Failed],
 VerificationTest[PoissonLaw[1,257],$Failed],
 VerificationTest[PoissonLaw[.124,0],$Failed],
 VerificationTest[OpenUniform[-1],$Failed],
 VerificationTest[MeanCoverage[0,256,4096],$Failed],
 VerificationTest[ContinuousSamples["poisson",42,0],{{},42}],
 VerificationTest[OpenUniform[Mod[-1013904223*4276115653,2^32]],{N[1/2^33],0}],
 VerificationTest[OpenUniform[Mod[(2^32-1-1013904223)*4276115653,2^32]],{N[1-1/2^33],2^32-1}]
 }];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
