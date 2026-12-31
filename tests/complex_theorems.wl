Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ComplexTheorems.wl"}]];
parse[x_]:=If[StringMatchQ[x,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[x,RegularExpression["[eE]"]->"*^"]],$Failed];
pt[s_]:=parse/@StringSplit[s,","];
pts[s_]:=If[s==="-",{},pt/@StringSplit[s,";"]];
fs[s_]:=If[s==="-",{},({#[[1;;2]],#[[3]]}&/@pts[s])];
ex[p_]:=StringRiffle[ToString/@p,","];
close[a_,b_]:=NumericQ[a]&&NumericQ[b]&&Abs[a-b]<=10^-11 Max[1,Abs[b]];
check[line_]:=Module[{a=StringSplit[line,"|"],v,r,s},v=pts[a[[2]]];
 Switch[a[[1]],
 "C",r=PolynomialCauchy[v,pts[a[[3]]],pt[a[[4]]],parse[a[[5]]]];If[a[[6]]==="ERR",r===$Failed,r=!=$Failed&&r["winding"]==parse[a[[6]]]&&StringRiffle[ex/@r["taylorCoefficients"],";"]===a[[7]]&&ex[r["coefficient"]]===a[[8]]&&ex[r["derivative"]]===a[[9]]&&ex[r["integralOverTwoPiI"]]===a[[10]]],
 "A",r=FactoredArgumentPrinciple[v,fs[a[[3]]],fs[a[[4]]]];If[a[[5]]==="ERR",r===$Failed,If[r===$Failed,False,s=StringRiffle[Map[Function[f,ex[Join[f["point"],{f["zeroMultiplicity"],f["poleMultiplicity"],f["canceledMultiplicity"],f["netMultiplicity"],If[f["winding"]===Null,"-",f["winding"]],If[f["removableOnContour"],1,0]}]]],r["factors"]],";"];ex[{r["zerosWindingTotal"],r["polesWindingTotal"],r["argumentWinding"]}]===a[[5]]&&If[s==="", "-",s]===a[[6]]]],
 "M",r=PolygonMonodromy[v,parse[a[[3]]]];If[a[[4]]==="ERR",r===$Failed,r=!=$Failed&&ex[{r["winding"],r["endSheet"],r["sqrtSignChange"]}]===a[[4]]&&And@@MapThread[close,{r["deltas"],pt[a[[5]]]}]&&And@@MapThread[close,{r["phases"],pt[a[[6]]]}]],_,False]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","complex-theorems.txt"}],"Lines"];
tests=Map[Function[line,VerificationTest[TrueQ[check[line]],True]],lines];
report=TestReport[Join[tests,{VerificationTest[FactoredArgumentPrinciple[{{8,0},{0,8},{-8,0},{0,-8}},{{{8,0},2}},{{{8,0},2}}]["factors"][[1]]["removableOnContour"],True],VerificationTest[PolygonMonodromy[{{1,0},{-1,0}}],$Failed],VerificationTest[PolynomialCauchy[{{1,0},{0,1},{-1,0}},{{1,0}},{0,0},9],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
