Get["wolfram/RandomMatrices.wl"];
(* Read only validated numeric fixture fields, never arbitrary expressions. *)
parseNumber[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
parseArray[s_] := parseNumber /@ StringSplit[s,","];
fixturePass[line_] := Module[{parts=StringSplit[line,"|"],k,n,m,c,z,g,scale,v,edges},
 If[Length[parts]!=12,Return[False]];
 k=parts[[1]];n=parseNumber[parts[[2]]];m=parseNumber[parts[[3]]];c=rmShape[k,n,m];scale=parseNumber[parts[[12]]];
 If[c===$Failed,Return[False]];
 z=Switch[parts[[4]],"seed:123456789",EnsembleNormals[k,n,m,123456789],"zero",ConstantArray[0.,c],"ones",ConstantArray[1.,c],"mod3",Table[Mod[i,3]-1,{i,0,c-1}],_,parseArray[parts[[4]]]];
 edges=parseArray[parts[[5]]];v=parseArray[parts[[6]]];g=EnsembleSpectrum[k,n,m,z,edges];
 If[g===$Failed,Return[False]];
 TrueQ[Max[Abs[g["values"]-v]]<=2*^-12 scale && Abs[g["moment1"]-parseNumber[parts[[7]]]]<=2*^-12 scale && Abs[g["moment2"]-parseNumber[parts[[8]]]]<=2*^-12 Max[scale^2,10^-300] && g["counts"]==parseArray[parts[[9]]] && g["below"]==parseNumber[parts[[10]]] && g["above"]==parseNumber[parts[[11]]]]];
files=FileNames["random-matrices-*.txt","tests/fixtures"];
lines=Flatten[Import[#,"Lines"]& /@ files];
report=TestReport[{
 VerificationTest[Length[lines],185],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[SpectralHistogram[{-2,-1,0,1,2},{-1,0,1}],<|"counts"->{1,2},"below"->1,"above"->1|>],
 VerificationTest[EnsembleMatrix["goe",1,1,{1.*^-71}],$Failed],
 VerificationTest[EnsembleMatrix["goe",1,1,{Infinity}],$Failed],
 VerificationTest[EnsembleMatrix["goe",17,17,{}],$Failed],
 VerificationTest[TrueQ[rmStored[EnsembleSpectrum["wishart",1,1,{1.*^-70},{-1,1}]["moment2"]]>0],True],
 VerificationTest[SpectralHistogram[{}, {1.,1.}],$Failed],
 VerificationTest[SpectralHistogram[{2^53},{2^53,2^53+1}],$Failed],
 VerificationTest[SpectralHistogram[{2^53+1},{2^53-1,2^53}],<|"counts"->{1},"below"->0,"above"->0|>],
 VerificationTest[SpectralHistogram[{-2^53-1},{-2^53,-2^53+1}],<|"counts"->{1},"below"->0,"above"->0|>],
 VerificationTest[EnsembleNormals["gue",3,3,42]===EnsembleNormals["gue",3,3,42],True]
}];
Print[report]; Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
