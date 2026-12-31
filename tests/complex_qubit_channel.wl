Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ComplexQubitChannel.wl"}]];
cqReadInt[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[s]];
cqParse[s_]:=Map[cqReadInt /@ StringSplit[#,":"]&,StringSplit[# ,","]&/@StringSplit[s,";"],{2}];
cqRow[r_]:=StringRiffle[(StringRiffle[ToString /@ #,":"]&)/@r,","];
cqMat[a_]:=StringRiffle[cqRow/@a,";"];
cqMats[a_]:=StringRiffle[cqMat/@a,"!"];
cqPar[x_]:=If[x===Null,"-",If[TrueQ[x],"1","0"]];
cqState[x_]:=If[x===Null,{"-"},{cqMat[x["inputNumerator"]],ToString[x["inputDenominator"]],cqMats[x["krausFactors"]],cqMat[x["outputNumerator"]],ToString[x["outputDenominator"]],cqMat[x["choiActionNumerator"]],cqPar[x["realParentParity"]]}];
cqFid[x_]:={x["overlap"],x["determinantProduct"],cqPar[x["exactZero"]],cqPar[x["exactOne"]]};
cqEncode[q_]:=StringRiffle[Join[{cqMat[q["completeness"]],cqMat[q["choiColumns"]],cqMat[q["choiNumerator"]],ToString[q["choiDenominator"]],cqMat[q["choiTraceOutNumerator"]]},cqState[q["first"]],cqState[q["second"]],If[q["fidelity"]===Null,{"-"},Join[cqFid[q["fidelity"]["input"]],cqFid[q["fidelity"]["output"]]]]],"|"];
rows=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","complex-qubit-channel.tsv"}],"Lines"];
p=cqParse["1:0;0:0"];ident=cqParse["1:0,0:0;0:0,1:0"];
report=TestReport[Join[{VerificationTest[Length[rows],98]},Map[Function[line,With[{z=StringSplit[line,"\t"]},VerificationTest[cqEncode[QubitChannelExact[cqParse[z[[2]]],cqParse/@StringSplit[z[[3]],"!"],cqReadInt[z[[1]]],If[z[[4]]=="-",Null,cqParse[z[[4]]]]]],z[[5]]]]],rows],
 {VerificationTest[QubitChannelExact[p,{ident},2],$Failed],VerificationTest[QubitChannelExact[cqParse["0:0;0:0"],{ident},1],$Failed],VerificationTest[QubitChannelExact[p,{ident},1,p]["fidelity"]["input"]["exactOne"],True]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
