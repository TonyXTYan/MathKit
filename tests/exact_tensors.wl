Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ExactTensors.wl"}]];
parseInt[s_] := If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[s]];
parseMat[s_] := Map[parseInt,StringSplit[#,","]& /@ StringSplit[s,";"],{2}];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","exact-tensors.tsv"}],"Lines"];
report=TestReport[Join[Map[Function[line,Module[{p,a,b,g,w},p=StringSplit[line,"|"];a=parseMat[p[[2]]];g=Switch[p[[1]],"contract",ExactTensorContract[a,parseMat[p[[3]]]],"kron",ExactTensorKronecker[a,parseMat[p[[3]]]],"commutator",Values[ExactOperatorCommutator[a,parseMat[p[[3]]]]],"reduction",Values[ExactBipartiteReduction[a]],"channel",Values[ExactRealKrausChannel[a,parseMat/@StringSplit[p[[3]],"!"],parseInt[p[[4]]]]]];w=parseInt/@StringSplit[p[[5]],","];VerificationTest[Flatten[g],w]]],lines],{VerificationTest[Length[lines],241]}]];
Print[report];If[!TrueQ[report["ReportSucceeded"]],Exit[1],Exit[0]];
