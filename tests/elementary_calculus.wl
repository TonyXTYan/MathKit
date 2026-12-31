Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ElementaryCalculus.wl"}]];
(* Only checked repository fixture strings; numeric grammar validated before parsing. *)
parse[x_]:=If[x=="-",Null,If[StringMatchQ[x,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[x,RegularExpression["[eE]"]->"*^"]],$Failed]];
exact[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
close[a_,b_]:=If[b===Null,a===Null,If[NumericQ[a]&&NumericQ[b],Abs[exact[a]-exact[b]]<=2*10^-12 Max[10^-300,Abs[exact[b]]],False]];
check[line_]:=Module[{k,raw,out,a,b,r},{k,raw,out}=StringSplit[line,"|"];a=StringSplit[raw,","];b=parse/@StringSplit[out,","];
 Switch[k,
 "I",r=ElementaryIntegral[a[[1]],parse[a[[2]]],parse[a[[3]]]];close[r["value"],b[[1]]],
 "V",a=parse/@a;r=AffineWasherVolume[a[[1]],a[[2;;3]],a[[4;;5]]];close[r["quadraticMean"],b[[1]]]&&close[r["volume"],b[[2]]],
 "P",r=PowerImproperIntegral@@(parse/@a);And@@MapThread[close,{Lookup[r,{"partial","total","tail"}],b}],
 "T",r=ElementaryTaylor[a[[1]],parse[a[[2]]],parse[a[[3]]]];Abs[exact[r["value"]]-exact[b[[1]]]]<=exact[r["roundoffIndicator"]]+2*10^-14 Abs[exact[b[[1]]]]&&close[r["logRemainderBound"],b[[2]]]&&close[r["reference"],b[[3]]],
 "H",r=AlternatingHarmonic[parse[a[[1]]]];And@@MapThread[close,{Lookup[r,{"partial","limit","remainderBound","remainderSign"}],b}],
 "F",r=FlatTaylorCounterexample[parse[a[[1]]]];close[r["value"],b[[1]]]&&close[r["logValue"],b[[2]]]&&r["positive"]===(b[[3]]==1),
 "G",r=GeometricSeries@@(parse/@a);And@@MapThread[close,{Lookup[r,{"partial","total","tail","logAbsTail"}],b}],_,False]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","elementary-calculus.txt"}],"Lines"];
tests=Map[Function[line,VerificationTest[TrueQ[check[line]],True]],lines];
report=TestReport[Join[tests,{
 VerificationTest[ElementaryIntegral["cos",-32.053442346937864,-13.20388642539883]["relativeResolved"],False],
 VerificationTest[close[ElementaryIntegral["cos",-32.053442346937864,-13.20388642539883]["value"],2.206626163859953*^-13],True],
 VerificationTest[ElementaryTaylor["sin",N[Pi],23]["relativeResolved"],False],
 VerificationTest[AffineWasherVolume[1,{1,0},{0,1}],$Failed],
 VerificationTest[PowerImproperIntegral[17,1],$Failed],VerificationTest[GeometricSeries[2.1,1],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
