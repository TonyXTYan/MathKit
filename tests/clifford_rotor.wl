Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Sl2Clifford.wl"}]];
rrRead[s_]:=Map[Function[t,If[StringStartsQ[t,"-"],-FromDigits[StringDrop[t,1]],FromDigits[t]]],StringSplit[s,","]];
rrEncode[q_]:=StringRiffle[(StringRiffle[ToString[#,InputForm]&/@Flatten[{q[#]}],","]&)/@{"raw","denominator","matrixNumerator","actionNumerator","inverseRaw","inverseMatrixNumerator"},"|"];
rrRow[l_]:=Module[{z=StringSplit[l,"\t"],q,c},q=CliffordRotor[rrRead[z[[1]]],rrRead[z[[2]]],If[z[[3]]=="-",Null,rrRead[z[[3]]]];c=q["composition"];rrEncode[q["first"]]<>If[c===Null,"","|"<>rrEncode[c["after"]]<>"|"<>rrEncode[c["combined"]]]];
rows=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","clifford-rotor.tsv"}],"Lines"];
report=TestReport[Join[{VerificationTest[Length[rows],120]},Map[Function[l,VerificationTest[rrRow[l],Last[StringSplit[l,"\t"]]]],rows],{VerificationTest[CliffordRotor[{0,0,0,0},{1,2,3}],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
