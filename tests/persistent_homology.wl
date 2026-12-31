Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","PersistentHomology.wl"}]];
sig[r_]:=If[r["intervals"]==={},"-",StringRiffle[Map[Function[z,StringRiffle[ToString/@{z["dimension"],z["birthIndex"],z["birthLevel"],Replace[z["deathIndex"],Null->-1],Replace[z["deathLevel"],Null->-1001]},","]<>":"<>StringRiffle[ToString/@z["representative"],","]<>":"<>If[z["boundingWitness"]===Null,"-",StringRiffle[ToString/@z["boundingWitness"],","]]],r["intervals"]],";"]];
readInt[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[s]];
parse[s_]:=If[s=="-",{},Map[Function[z,With[{p=StringSplit[z,":"]},{readInt/@StringSplit[p[[1]],","],readInt[p[[2]]]}]],StringSplit[s,";"]]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","persistent-homology.txt"}],"Lines"];
tests=Map[Function[line,With[{p=StringSplit[line,"|"]},VerificationTest[sig[PersistentSimplicialHomology[parse[p[[1]]]]],p[[2]]]]],lines];
report=TestReport[Join[tests,{VerificationTest[PersistentSimplicialHomology[{{{1,1},0}}],$Failed],VerificationTest[PersistentSimplicialHomology[{{{1},1001}}],$Failed],VerificationTest[PersistentSimplicialHomology[Table[{{i,Mod[i+1,32],Mod[i+4,32]},0},{i,0,31}]],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
