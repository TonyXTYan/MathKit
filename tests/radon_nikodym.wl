Get[FileNameJoin[{DirectoryName[$InputFileName],"../wolfram/RadonNikodym.wl"}]];
ints[s_]:=If[s==="-",{},ToExpression/@StringSplit[s,","]];rat[s_]:=StringSplit[s,"/"];
ds[s_]:=If[#==="-",Null,rat[#]]&/@StringSplit[s,","];ix[s_]:=If[s==="-",Null,ToExpression[s]];
lineTest[a_]:=Module[{r,keys,expected},
 Switch[a[[1]],
 "d",r=FiniteRadonNikodym[ints[a[[2]]],ints[a[[3]]],ints[a[[4]]]];
 keys={"muTotal","nuTotal","acMasses","singularMasses","acTotal","singularTotal","density","absoluteContinuityWitness","mutuallySingular","singularSupport","muNullAtoms","integral","acIntegral","singularIntegral","densityIntegral"};
 expected={a[[5]],a[[6]],StringSplit[a[[7]],","],StringSplit[a[[8]],","],a[[9]],a[[10]],ds[a[[11]]],ix[a[[12]]],a[[13]]==="1",ints[a[[14]]],ints[a[[15]]],a[[16]],a[[17]],a[[18]],a[[17]]};
 Lookup[r,keys]===expected&&r["absolutelyContinuous"]===(a[[12]]==="-")&&TrueQ[r["certificateValid"]],
 "c",r=FiniteDensityChain[ints[a[[2]]],ints[a[[3]]],ints[a[[4]]]];
 r["nuNotDominatedByMu"]===ix[a[[5]]]&&r["rhoNotDominatedByNu"]===ix[a[[6]]]&&r["certificateValid"]===(a[[7]]==="ok")&&If[a[[7]]==="ok",Lookup[r,{"nuOverMu","rhoOverNu","rhoOverMu","product","zeroExtended"}]==={ds[a[[8]]],ds[a[[9]]],ds[a[[10]]],ds[a[[11]]],ints[a[[12]]]},r["status"]==="hypotheses-fail"],
 "s",r=ShrinkingIntervalSpike@@(ToExpression/@a[[2;;7]]);
 keys={"point","epsilon","value","supportMeasure","strictSuperlevelMeasure","integral","l1Norm","l2NormSquared","pointwiseZeroFrom","dominatorIntegralLowerBound"};expected={rat[a[[8]]],rat[a[[9]]],a[[10]],rat[a[[11]]],rat[a[[12]]],rat[a[[13]]],rat[a[[13]]],rat[a[[14]]],a[[15]],rat[a[[16]]]};
 Lookup[r,keys]===expected&&Length[r["dyadicIntervals"]]===ToExpression[a[[7]]]&&TrueQ[r["certificateValid"]],_,False]];
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"radon-nikodym-"<>ToString[k]<>".txt"}],"Lines"],{k,3}]];
report=TestReport[{VerificationTest[And@@(lineTest[StringSplit[#,"|"]]&/@lines),True],VerificationTest[FiniteRadonNikodym[{}, {}, {}],$Failed],VerificationTest[FiniteRadonNikodym[{0},{-1},{1}],$Failed],VerificationTest[FiniteRadonNikodym[{0},{0},{True}],$Failed],VerificationTest[ShrinkingIntervalSpike[1,2,1,1,1,1],$Failed],VerificationTest[ShrinkingIntervalSpike[1,0,1,1,1,21],$Failed]}];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
