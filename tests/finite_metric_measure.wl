Get["wolfram/FiniteMetricMeasure.wl"];
FmmParseInt[s_String] := If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[s]];
FmmParseVec[s_String] := If[s==="",{},FmmParseInt /@ StringSplit[s,","]];
FmmFixture[line_String] := Module[{fields=StringSplit[line,"\t"],op,a,want,n,n2,r,got,m},
  op=fields[[1]];a=FmmParseVec[fields[[2]]];want=If[Length[fields]==3,FmmParseVec[fields[[3]]],{}];n=First[a];n2=n^2;
  got=Switch[op,
    "metric",FiniteMetricCheck[n,Drop[a,1]],
    "ball",FiniteMetricBall[n,Drop[a,5],a[[2]],a[[3]],a[[4]],a[[5]]==1],
    "contract",r=FiniteMetricContraction[n,Take[a,{5,4+n2}],Drop[a,4+n2],a[[2]],a[[3]],a[[4]]];Join[{Boole[r["valid"]],If[r["valid"],r["fixed"],-1],Length[r["witness"]]},r["witness"],{Length[r["orbit"]]},r["orbit"],r["distances"]],
    "cauchy",r=FiniteMetricCauchyTail[n,Take[a,{5,4+n2}],Drop[a,4+n2],a[[2]],a[[3]]];Join[{r["first"]},r["diameters"]],
    "measure",{FiniteAtomicMeasure[Take[a,{2,n+1}],Drop[a,n+1]]},
    "integral",r=FiniteAtomicIntegral[Take[a,{3,n+2}],Take[a,{n+3,2n+2}],Drop[a,2n+2]];Join[{r["mass"],r["integral"],r["l1"],Length[r["levels"]]},Flatten[Join[{#["value"],#["mass"],Length[#["indices"]]},#["indices"]]& /@ r["levels"]]],
    "deviation",r=FiniteAtomicDeviation[Take[a,{4,n+3}],Take[a,{n+4,2n+3}],Drop[a,2n+3],a[[2]],a[[3]]];Join[{r["badMass"],r["l1"],r["essentialMax"],r["pointwiseMax"]},r["bad"]],
    "product",m=a[[2]];r=FiniteAtomicProductIntegral[Take[a,{3,n+2}],Take[a,{n+3,n+m+2}],Drop[a,n+m+2]];Join[{r["direct"],r["rowTotal"],r["colTotal"]},r["rows"],r["columns"]],
    "tail",{FiniteObservedTailBelow[Rest[a],n]}
  ];got===want
];
rows=StringSplit[Import["tests/analysis/finite-metric-measure-fixtures.tsv","Text"],"\n"];
If[!TrueQ[AllTrue[rows,FmmFixture]&&FiniteAtomicMeasure[{1,2},{0,0}]===$Failed&&FiniteMetricBall[2,{0,1,1,0},0,1,1,False]==={0}],Print["Finite metric/measure check failed"];Exit[1]];
Print["Finite metric/measure checks passed"];
