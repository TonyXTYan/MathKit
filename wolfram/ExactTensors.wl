(* Bounded integer matrix and real Kraus reference. *)
ClearAll[ExactTensorMatrixQ,ExactTensorContract,ExactTensorKronecker,ExactOperatorCommutator,ExactBipartiteReduction,ExactRealKrausChannel];
ExactTensorMatrixQ[a_] := MatrixQ[a, IntegerQ[#] && -16 <= # <= 16 &] && Length[Dimensions[a]]==2 && AllTrue[Dimensions[a],1<=#<=8&];
ExactTensorContract[a_,b_] := If[ExactTensorMatrixQ[a] && ExactTensorMatrixQ[b] && Dimensions[a][[2]]==Length[b],a.b,$Failed];
ExactTensorKronecker[a_,b_] := If[ExactTensorMatrixQ[a] && ExactTensorMatrixQ[b],KroneckerProduct[a,b],$Failed];
ExactOperatorCommutator[a_,b_] := If[ExactTensorMatrixQ[a] && ExactTensorMatrixQ[b] && Dimensions[a]==Dimensions[b] && Length[a]==Length[First[a]],<|"matrix"->a.b-b.a,"traceA"->Tr[a],"traceB"->Tr[b]|>,$Failed];
ExactBipartiteReduction[a_] := Module[{l,r,d},If[!ExactTensorMatrixQ[a],Return[$Failed]];l=a.Transpose[a];r=Transpose[a].a;d=Tr[l];If[d==0,Return[$Failed]];<|"left"->l,"right"->r,"denominator"->d,"purityNumerator"->Tr[l.l],"purityDenominator"->d^2|>];
ExactRealKrausChannel[a_,ks_,s_] := Module[{n,c,f,o,r},If[!ExactTensorMatrixQ[a] || !ListQ[ks] || !IntegerQ[s] || !(1<=s<=16384) || !(1<=Length[ks]<=8) || !AllTrue[ks,ExactTensorMatrixQ],Return[$Failed]];n=Length[a];If[!AllTrue[ks,Length[#]==Length[First[ks]] && Length[First[#]]==n&],Return[$Failed]];c=Total[(Transpose[#].#&)/@ks];If[c=!=s IdentityMatrix[n],Return[$Failed]];r=ExactBipartiteReduction[a];If[r===$Failed,Return[$Failed]];f=(#.a&)/@ks;o=Total[(#.Transpose[#]&)/@f];<|"completeness"->c,"factors"->f,"out"->o,"denominator"->s r["denominator"]|>];
