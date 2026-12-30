Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","GaussianWick.wl"}]];
integer[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[s]];
ints[s_]:=If[s=="-",{},integer/@StringSplit[s,","]];
rows[s_,n_]:=Partition[ints[s],n];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","gaussian-wick.txt"}],"Lines"];
checks=Table[Module[{a=StringSplit[line,"|"],r,q},Switch[a[[1]],
 "W",r=FormalWickCertificate[rows[a[[3]],integer[a[[2]]]],ints[a[[4]]]];
 VerificationTest[If[r===$Failed,False,{r["momentNumerator"],r["pairingCount"]}===ints[a[[5]]]&&r["branches"]===rows[a[[6]],5]],True],
 "G",q=ints[a[[3]]];r=GaussianChainCertificate[integer[a[[2]]],q,ints[a[[4]]]];
 VerificationTest[If[r===$Failed,False,r["continuants"]===ints[a[[5]]]&&r["precision"]===rows[a[[6]],Length[q]]&&r["inverseNumerators"]===rows[a[[7]],Length[q]]&&Join[{r["determinant"],r["twiceAction"]},r["normalizationSquared"],{r["momentNumerator"],r["pairingCount"],r["momentDenominator"]}]===ints[a[[8]]]&&r["branches"]===rows[a[[9]],5]],True]]],{line,lines}];
report=TestReport[Join[checks,{
 VerificationTest[Length[lines],195],VerificationTest[FormalWickCertificate[{},{}],$Failed],
 VerificationTest[FormalWickCertificate[{{1,2},{1,1}},{}],$Failed],VerificationTest[FormalWickCertificate[{{9}}, {0}],$Failed],
 VerificationTest[FormalWickCertificate[{{-8}},ConstantArray[0,10]]["momentNumerator"],-945*8^5],
 VerificationTest[GaussianChainCertificate[0,{1},{1}],$Failed],VerificationTest[GaussianChainCertificate[-1,{1},{}],$Failed],
 VerificationTest[GaussianChainCertificate[0,{1},{0,0}]["momentDenominator"],2]
}]];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
