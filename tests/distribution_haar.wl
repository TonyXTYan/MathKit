Get["wolfram/DistributionHaar.wl"];
DhParseInt[s_String] := If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[s]];
DhParseVec[s_String] := DhParseInt /@ StringSplit[s,","];
DhFixture[line_String] := Module[{fields=StringSplit[line,"\t"],op,a,w,r,got,c},
  op=fields[[1]];a=DhParseVec[fields[[2]]];w=DhParseVec[fields[[3]]];
  got=Switch[op,
    "delta",PolynomialDeltaPair[Drop[a,3],Sequence@@Take[a,3]],
    "box",r=PolynomialBoxPair[Drop[a,4],Sequence@@Take[a,4]];Join[r["pair"],r["delta"],r["error"],r["bound"]],
    "jump",r=PolynomialWeakJump[Drop[a,6],Sequence@@Take[a,6]];Join[r["negativeIntegral"],r["jump"],r["boundary"]],
    "haar",c=FiniteHaarAnalyze[a];Join[c,{FiniteHaarEnergy[c]},FiniteHaarSynthesize[c]["valuesScaled"]],
    "threshold",r=FiniteHaarThreshold[Rest[a],First[a]];Join[r["coefficients"],{r["removed"],r["removedEnergy"]},FiniteHaarSynthesize[r["coefficients"]]["valuesScaled"]],
    "synth",r=FiniteHaarSynthesize[a];Join[{r["scale"]},r["valuesScaled"],{FiniteHaarEnergy[a]}]
  ];got===w
];
rows=StringSplit[Import["tests/analysis/distribution-haar-fixtures.tsv","Text"],"\n"];
If[!TrueQ[AllTrue[rows,DhFixture]&&PolynomialDeltaPair[{0,1},0,1,1]==={-1,1}&&FiniteHaarAnalyze[{1,2,3}]===$Failed],Print["Distribution/Haar check failed"];Exit[1]];
Print["Distribution/Haar checks passed"];
