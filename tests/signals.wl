Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Signals.wl"}]];
num[s_] := ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]];
q[v_] := Lookup[v,{"x","y","amplitude"}];
eval[k_,args_] := Module[{a,r,s},
 If[k=="spectrum",
  s=RealSpectrum[num/@Drop[args,3],num[args[[2]]],args[[1]],num[args[[3]]]];
  Return[Join[Lookup[s,{"coherentGain","meanSquare"}],Flatten[Lookup[#,{"frequency","x","y","amplitude","power"}]&/@s["bins"]]]]];
 a=num/@args;
 Switch[k,
 "filter",Join[LowPass[Drop[a,2],a[[1]],a[[2]]],HighPass[Drop[a,2],a[[1]]]],
 "alias",{AliasFrequency@@a},
 "response", r=FilterResponse@@a;Join[Lookup[r["low"],{"x","y"}],Lookup[r["high"],{"x","y"}],{r["noiseGain"]}],
 "lockin",r=LockIn[Drop[a,3],a[[1]],a[[2]],a[[3]]];Join[r["mixedX"],r["mixedY"],Flatten[q/@r["filtered"]],q[r["coherent"]]],
 _, $Failed]];
near[a_,b_] := Length[a]==Length[b]&&And@@MapThread[Abs[#1-#2]<=3 10^-12 Max[1,Abs[#2]]&,{a,b}];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"analysis","signal-fixtures.txt"}],"Lines"];
tests=Table[Module[{f=StringSplit[line,"|"],got,want},
 got=eval[f[[1]],StringSplit[f[[2]],","]];want=num/@StringSplit[f[[3]],","];
 VerificationTest[near[got,want],True]],{line,lines}];
report=TestReport[Join[tests,{
 VerificationTest[WindowWeights[0],$Failed],
 VerificationTest[RealSpectrum[{1,2},8,"hann",1],$Failed],
 VerificationTest[LowPass[{1},0],$Failed],
 VerificationTest[AliasFrequency[2^31,1],$Failed],
 VerificationTest[AliasFrequency[-10.^-100,1],-10.^-100],
 VerificationTest[AliasFrequency[-4,8],4.],
 VerificationTest[LockIn[{1},.2,4,.2],$Failed],
 VerificationTest[FilterResponse[10^-13,0],$Failed]}]];
Print[report];If[report["TestsFailedCount"]>0,Exit[1],Exit[0]];
