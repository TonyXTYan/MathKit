Get["wolfram/RandomMatrices.wl"];
parseNumber[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
parseArray[s_] := parseNumber /@ StringSplit[s,","];
close[a_,b_,scale_] := Length[Flatten[a]]==Length[Flatten[b]] && TrueQ[Max[Abs[Flatten[a]-Flatten[b]]]<=5*^-12 scale];
fixturePass[line_] := Module[{x=StringSplit[line,"|"],A,g,n,s,v},
 If[x[[1]]==="E",A=Partition[parseArray[x[[2]]],2];g=RealEigen2[A];s=Max[Abs[Flatten[A]]];If[rmStored[s]==0,s=1.];
  Return[AssociationQ[g]&&g["kind"]===x[[3]]&&If[x[[3]]==="unresolved",g["values"]===Null,Length[x]==4&&close[g["values"],parseArray[x[[4]]],s]]]];
 n=parseNumber[x[[2]]];A=Partition[parseArray[x[[3]]],n];s=Max[Abs[Flatten[A]]];If[rmStored[s]==0,s=1.];
 Switch[x[[1]],"S",g=SymmetricEigen[A];AssociationQ[g]&&close[g["values"],parseArray[x[[4]]],s]&&TrueQ[spNorm[g["residualsScaled"]]<5*^-13 && g["orthogonalityResidual"]<5*^-13],
 "P",g=SpectralProjector[A,Sequence@@parseArray[x[[4]]]];AssociationQ[g]&&g["rank"]==parseNumber[x[[5]]]&&close[g["projector"],parseArray[x[[6]]],1.],
 "R",g=SymmetricResolvent[A,parseNumber[x[[4]]]];v=parseArray[x[[5]]];s=Max[Abs[v]];AssociationQ[g]&&close[g["matrix"],v,If[rmStored[s]==0,1.,s]]&&TrueQ[g["residual"]<1*^-10],_,False]];
lines=Flatten[Import[#,"Lines"]& /@ FileNames["symmetric-spectral-depth-*.txt","tests/fixtures"]];
a32=Table[If[i==j,2,If[BitXor[i-1,1]==j-1,1,0]],{i,32},{j,32}];
gapA={{1.,2.*^-15},{2.*^-15,1.+1.*^-13}};mid=(gapA[[1,1]]+gapA[[2,2]])/2;
cluster=SpectralProjector[{{1.,2.*^-15,0.},{2.*^-15,1.+1.*^-13,0.},{0.,0.,3.}},.5,1.5];
report=TestReport[{
 VerificationTest[Length[lines],242],
 VerificationTest[SpectralProjector[gapA,.5,mid],$Failed],
 VerificationTest[AssociationQ[cluster]&&cluster["rank"]==2&&close[cluster["projector"],{{1,0,0},{0,1,0},{0,0,0}},1.]&&TrueQ[cluster["sensitivity"]<1.*^-6],True],
 VerificationTest[close[SpectralProjector[gapA,.5,1.5]["projector"],IdentityMatrix[2],1.],True],
 VerificationTest[close[SpectralProjector[gapA,-1,0]["projector"],ConstantArray[0,{2,2}],1.],True],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[close[SymmetricEigen[a32]["values"],Join[ConstantArray[1,16],ConstantArray[3,16]],1.],True],
 VerificationTest[SpectralProjector[a32,0,2]["rank"],16],
 VerificationTest[TrueQ[SymmetricResolvent[a32,0]["residual"]<1*^-10],True],
 VerificationTest[SymmetricEigen[{}],$Failed],
 VerificationTest[SymmetricEigen[{{1,2}}],$Failed],
 VerificationTest[SymmetricEigen[{{True}}],$Failed],
 VerificationTest[SymmetricEigen[{{Infinity}}],$Failed],
 VerificationTest[SymmetricEigen[{{1.*^101}}],$Failed],
 VerificationTest[SymmetricEigen[{{1.*^-201}}],$Failed],
 VerificationTest[SymmetricEigen[{{1,0},{0,1.*^-101}}],$Failed],
 VerificationTest[SymmetricEigen[{{1,2},{3,1}}],$Failed],
 VerificationTest[SymmetricEigen[ConstantArray[0,{33,33}]],$Failed],
 VerificationTest[SpectralProjector[{{1}},1,2],$Failed],
 VerificationTest[SpectralProjector[{{1}},2,0],$Failed],
 VerificationTest[SymmetricResolvent[{{1}},1],$Failed],
 VerificationTest[SymmetricResolvent[{{1}},Infinity],$Failed],
 VerificationTest[RealEigen2[{{2^53,1},{0,2^53+1}}]["kind"],"defective"],
 VerificationTest[RealEigen2[{{1.*^100,1.*^100},{-1.*^100,-1.*^100}}]["kind"],"unresolved"],
 VerificationTest[RealEigen2[{{1.*^100,1.*^100},{1.*^100,1.*^100}}]["kind"],"unresolved"]
}];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
