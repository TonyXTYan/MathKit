Get[FileNameJoin[{DirectoryName[$InputFileName],"../wolfram/FiniteRankOperators.wl"}]];
ints[s_]:=ToExpression/@StringSplit[s,","];
rat[s_]:=StringSplit[s,"/"];
fields={"weights","inputNormSquared","testNormSquared","action","adjointAction","retainedAction","residualAction","pairing","adjointPairing","selfAdjointMismatch","retainedSelfAdjoint","hilbertSchmidtSquared","retainedHilbertSchmidtSquared","residualHilbertSchmidtSquared","actionNormSquared","residualActionNormSquared","actionBoundSquared","residualBoundSquared","actionBoundSlack","residualBoundSlack","rowCauchySlacks","residualRowCauchySlacks","truncationResidualHilbertSchmidtSquared"};
vectorFields={1,4,5,6,7,21,22,23};
lineTest[fs_]:=Module[{n,m,c,f,g,e,r,w},
 {n,m}=ToExpression/@fs[[1;;2]];c=Partition[ints[fs[[3]]],n];f=ints[fs[[4]]];g=ints[fs[[5]]];e=fs[[6;;]];r=FiniteRankOperator[c,f,g,m];
 w=Table[Which[MemberQ[vectorFields,j],rat/@StringSplit[e[[j]],","],j==10,If[e[[j]]==="-",Null,ints[e[[j]]]],j==11,e[[j]]==="-",True,rat[e[[j]]]],{j,Length[fields]}];
 Lookup[r,fields]===w&&r["selfAdjoint"]===(e[[10]]==="-")&&r["dimension"]===n&&r["retained"]===m&&TrueQ[r["certificateValid"]]];
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"finite-rank-operators-"<>ToString[k]<>".txt"}],"Lines"],{k,3}]];
report=TestReport[{VerificationTest[And@@(lineTest[StringSplit[#,"|"]]&/@lines),True],VerificationTest[FiniteRankOperator[{}, {}, {},0],$Failed],VerificationTest[FiniteRankOperator[{{1001}},{1},{1},0],$Failed],VerificationTest[FiniteRankOperator[{{1}},{1},{1},2],$Failed],VerificationTest[FiniteRankOperator[{{1}},{True},{1},0],$Failed]}];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
