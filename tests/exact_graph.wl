Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ExactGraph.wl"}]];
(* Parse only signed integer tokens in checked-in fixture, no ToExpression. *)
parse[s_] := (If[StringStartsQ[#,"-"],-FromDigits[StringDrop[#,1]],FromDigits[#]]& /@ StringSplit[s,","]);
rows[v_,n_]:=Partition[v,n];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","exact-graph.tsv"}],"Lines"];
checks=Flatten[Table[
  {g,x,b,v,d,a,r}=StringSplit[line,"\t"];g=parse /@ StringSplit[g,";"];x=parse[x];v=parse[v];d=rows[parse[d],Length[x]];r=rows[parse[r],2];
  {VerificationTest[exactGraphForward[g,x],<|"values"->v,"gradients"->d,"value"->Last[v],"gradient"->Last[d]|>],
   VerificationTest[exactGraphReverse[g,x],<|"values"->v,"adjoints"->parse[a],"value"->Last[v],"gradient"->Last[d]|>],
   VerificationTest[exactGraphIntervals[g,rows[parse[b],2]],<|"intervals"->r,"interval"->Last[r]|>]},
  {line,lines}]];
g={{1,0,0},{4,0,0},{0,2,0},{3,1,2}};
report=TestReport[Join[checks,{VerificationTest[Length[lines],100],
  VerificationTest[exactGraphRootBracket[g,1,2],<|"endpointValues"->{-1,2},"bracket"->True,"excluded"->False,"interval"->{-1,2}|>],
  VerificationTest[exactGraphIntegralBounds[g,{0,1,2}],{-3,1}],
  VerificationTest[exactGraphForward[{{0,9007199254740991,0},{0,1,0},{2,0,1}},{0}],$Failed],
  VerificationTest[exactGraphForward[{{0,True,0}},{1}],$Failed]}]];
Print[report];
Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
