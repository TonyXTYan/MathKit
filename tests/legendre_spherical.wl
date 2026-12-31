Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","LegendreSpherical.wl"}]];
num[x_String]:=If[StringMatchQ[x,RegularExpression["[-+]?[0-9]+(\\.[0-9]+)?([eE][-+]?[0-9]+)?"]],ToExpression[StringReplace[x,{"e"->"*^","E"->"*^"}]],$Failed];
nums[s_]:=num/@StringSplit[s,","];
exact[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
close[a_,b_,t_:2 10^-11]:=NumberQ[a]&&NumberQ[b]&&Abs[exact[a]-exact[b]]<=t Max[1,Abs[exact[b]]];
relative[a_,b_,t_:2 10^-11]:=NumberQ[a]&&NumberQ[b]&&If[exact[b]==0,close[a,b,2 10^-13],Abs[exact[a]-exact[b]]<=Max[2^-1073,t Abs[exact[b]]]];
vecclose[a_,b_]:=Length[a]==Length[b]&&And@@MapThread[close,{a,b}];
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"special-functions","legendre-spherical-fixtures-"<>ToString[k]<>".txt"}],"Lines"],{k,4}]];
tests=Table[Module[{f=StringSplit[line,"|"],l,r,z,ok},l=FromDigits[f[[2]]];
 ok=Switch[f[[1]],
 "c",r=LegendreCoefficients[l];r["numerators"]==StringSplit[f[[3]],","]&&r["denominator"]==f[[4]],
 "j",r=LegendreJet[l,num[f[[3]]]];vecclose[Lookup[r,{"value","derivative","secondDerivative"}],nums[f[[4]]]],
 "a",r=AssociatedLegendre[l,num[f[[3]]],num[f[[4]]]];z=nums[f[[5]]];relative[r["value"],z[[1]]]&&relative[r["polarDerivative"],z[[2]]],
 "s",r=SphericalHarmonic[l,num[f[[3]]],num[f[[4]]],num[f[[5]]]];
  vecclose[r["value"],nums[f[[6]]]]&&vecclose[r["thetaDerivative"],nums[f[[7]]]]&&vecclose[r["phiDerivative"],nums[f[[8]]]]&&relative[r["amplitude"],num[f[[9]]]]&&relative[r["normalization"],num[f[[10]]]]&&
  If[f[[11]]=="null",r["absSquared"]===Null,relative[r["absSquared"],num[f[[11]]],4 10^-11]]&&
  If[f[[12]]=="null",r["logAbsSquared"]===Null,close[r["logAbsSquared"],num[f[[12]]],10^-11]],
 "g",r=GaussLegendre[l];vecclose[r["nodes"],nums[f[[3]]]]&&vecclose[r["weights"],nums[f[[4]]]]&&r["theoreticalDegree"]==2l-1&&TrueQ[r["certificateValid"]],_,False];
 VerificationTest[TrueQ[ok],True]],{line,lines}];
report=TestReport[Join[tests,{
 VerificationTest[LegendreJet[17,0],$Failed],VerificationTest[LegendreJet[2,1+2^-52],$Failed],
 VerificationTest[AssociatedLegendre[2,3,0],$Failed],VerificationTest[SphericalHarmonic[2,1,2^-61,0],$Failed],
 VerificationTest[SphericalHarmonic[2,1,10^-400,0],$Failed],VerificationTest[GaussLegendre[0],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
