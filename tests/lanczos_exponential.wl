Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","LanczosExponential.wl"}]];
(* Validate every numeric fixture token before conversion. *)
leRead[s_]:=Module[{z,sg=1,m,p,ex=0},If[!StringMatchQ[s,RegularExpression["[+-]?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"]],Return[$Failed]];
 z=ToLowerCase[s];If[StringStartsQ[z,"-"],sg=-1;z=StringDrop[z,1]];If[StringStartsQ[z,"+"],z=StringDrop[z,1]];
 m=StringSplit[z,"e"];p=StringSplit[m[[1]],"."];
 If[Length[m]==2,ex=If[StringStartsQ[m[[2]],"-"],-FromDigits[StringDrop[m[[2]],1]],FromDigits[StringReplace[m[[2]],"+"->""]]]];
 sg FromDigits[StringJoin[p]] 10^(ex-If[Length[p]==2,StringLength[p[[2]]],0])];
leVec[s_]:=leRead/@StringSplit[s,","];
leNear[x_,y_]:=Abs[x-y]<=10^-11 Max[1,Abs[x],Abs[y]];
leFixture[l_]:=Module[{v=StringSplit[l,"|"],n,a,g,e,m,S,q,th,res},
 n=leRead[v[[2]]];If[v[[1]]=="E",a=Partition[leVec[v[[6]]],n];g=MatrixExpTaylor[a,leRead[v[[3]]],leRead[v[[4]]],leRead[v[[5]]]];
 Return[AssociationQ[g]&&g["argumentNormInfinity"]==v[[7]]&&g["tailBound"]==v[[8]]&&StringRiffle[Flatten[g["matrix"]],","]==v[[9]]]];
 a=Partition[leVec[v[[4]]],n];g=SymmetricLanczos[a,leVec[v[[5]]],leRead[v[[3]]]];e=leVec[v[[7]]];
 If[!AssociationQ[g],Return[False]];m=g["basisDimension"];S=N[a,MachinePrecision]/g["scale"];
 g["scale"]==N[leRead[v[[6]]]]&&m<=leRead[v[[3]]]&&g["basisOrthogonality"]<10^-11&&g["ritzOrthogonality"]<10^-11&&g["projectedAsymmetry"]<10^-11&&
 And@@Table[q=g["ritzVectors"][[All,j]];th=g["valuesScaled"][[j]];res=spNorm[S.q-th q];
 leNear[res,g["residualNormsScaled"][[j]]]&&Min[Abs[th-e]]<=g["spectralNeighborhoodScaled"][[j]]+10^-11&&And@@Table[leNear[g["projected"][[i,j]],g["basis"][[All,i]].S.g["basis"][[All,j]]],{i,m}],{j,m}]&&If[m==n,And@@MapThread[leNear,{g["valuesScaled"],e}],True]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","lanczos-exponential.tsv"}],"Lines"];
b=1.+2 $MachineEpsilon;r=SymmetricLanczos[{{1.,b},{b,b b}},{b,-1.},2];
report=TestReport[Join[Map[VerificationTest[leFixture[#],True]&,lines],
 {VerificationTest[AssociationQ[r]&&r["stopReason"]=="near-breakdown"&&Abs[r["residualNormsScaled"][[1]]/(2.693852775507012*^-17)-1]<10^-12,True],
 VerificationTest[Abs[SymmetricLanczos[{{1.,1.*^-100},{1.*^-100,1.}},{1.,0.},2]["residualNormsScaled"][[1]]/(1.*^-100)-1]<10^-12,True],
 VerificationTest[SymmetricLanczos[{{2.,0.},{0.,3.}},{1.,0.},2]["stopReason"],"computed-zero-residual"],
 VerificationTest[SymmetricLanczos[{{1.,1.*^-100},{1.*^-100,1.}},{1.,1.*^-100},2],$Failed],
 VerificationTest[MatrixExpTaylor[{{1}},1,3,3],$Failed],VerificationTest[MatrixExpTaylor[{{1}},1,1,3],$Failed],VerificationTest[SymmetricLanczos[{{1,2},{3,1}},{1,0},2],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
