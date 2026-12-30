Get["wolfram/NumberTheoryLattices.wl"];
(* Exact integer-only fixture parsing. *)
parseInt[s_] := If[StringMatchQ[s,RegularExpression["-?[0-9]+"]],ToExpression[s],$Failed];
parseArray[s_] := parseInt /@ StringSplit[s,","];
fixturePass[line_] := Module[{p=StringSplit[line,"|"],g},
 If[p[[1]]==="cf",
 TrueQ[ContinuedFractionRows[parseInt[p[[2]]],parseInt[p[[3]]]]==(parseArray /@ StringSplit[p[[4]],";"])],
 g=ReduceLatticeBasis[parseArray[p[[2]]],parseArray[p[[3]]]];
 TrueQ[g===<|"basis"->Partition[parseArray[p[[4]]],2],"transform"->Partition[parseArray[p[[5]]],2],
 "determinant"->parseInt[p[[6]]],"reciprocalNumerators"->Partition[parseArray[p[[7]]],2],
 "reciprocalDenominator"->parseInt[p[[8]]],"steps"->parseInt[p[[9]]]|>]]];
lines=Import["tests/fixtures/number-theory-lattices.txt","Lines"];
report=TestReport[{
 VerificationTest[Length[lines],245],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[ContinuedFractionRows[-1,2],{{-1,-1,1,1,2},{2,-1,2,0,4}}],
 VerificationTest[ContinuedFractionRows[1,0],$Failed],
 VerificationTest[ContinuedFractionRows[1.,2],$Failed],
 VerificationTest[ReduceLatticeBasis[{1,2},{2,4}],$Failed],
 VerificationTest[ReduceLatticeBasis[{10001,0},{0,1}],$Failed],
 VerificationTest[ReduceLatticeBasis[{2,0},{1,2}]["steps"],0]
}];
Print[report]; Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
