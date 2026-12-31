Get[FileNameJoin[{DirectoryName[$InputFileName],"../wolfram/BesselYReference.wl"}]];
close[a_,b_,t_:3 10^-12]:=Abs[a-b]<=t Max[1,Abs[b]];
numbers[s_]:=ToExpression[StringReplace[#,RegularExpression["[eE]([+-]?[0-9]+)$"]->"*^$1"]]&/@StringSplit[s,","];
lineTest[f_]:=Module[{n=ToExpression[f[[2]]],r,x,z,w,ss,hh,jv},
 Switch[f[[1]],
 "c",r=BesselYCoefficients[n,12];ss=If[f[[4]]==="-",{},Map[Function[v,With[{parts=StringSplit[v,":"]},<|"power"->ToExpression[parts[[1]]],"ratio"->StringSplit[parts[[2]],"/"]|>]],StringSplit[f[[4]],","]]];
 hh=StringSplit[#,"/"]&/@StringSplit[f[[5]],","];r["orderSign"]===ToExpression[f[[3]]]&&r["singular"]===ss&&r["harmonicWeights"]===hh,
 "j",x=First[numbers[f[[3]]]];r=BesselYJet[n,x];z=Lookup[r,{"value","derivative","secondDerivative"}];w=numbers[f[[4]]];jv=Lookup[r,{"jValue","jDerivative","jSecondDerivative"}];
 And@@MapThread[close,{z,w}]&&And@@MapThread[close,{jv,numbers[f[[5]]]}]&&Abs[r["wronskianResidual"]]<4 10^-12&&Abs[r["normalizedOdeResidual"]]<4 10^-12,
 _,False]];
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"special-functions/bessel-y-fixtures-"<>ToString[k]<>".txt"}],"Lines"],{k,4}]];
report=TestReport[{VerificationTest[And@@(lineTest[StringSplit[#,"|"]]&/@lines),True],VerificationTest[BesselYJet[17,1],$Failed],VerificationTest[BesselYJet[0,8.+2^-49],$Failed],VerificationTest[BesselYJet[0,0],$Failed],VerificationTest[BesselYJet[0,-1],$Failed],VerificationTest[BesselYJet[0,2^-100],$Failed],VerificationTest[BesselYCoefficients[2,13],$Failed],VerificationTest[BesselYJet[0,.8935769662791675]["relativeResolved"][[1]],False]}];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
