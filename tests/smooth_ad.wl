Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","SmoothAD.wl"}]];
num[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
vec[s_] := num/@StringSplit[s,","];
fields={"values","tangent","second","outputValues","jvp","directionalSecond","vjp","hvp","weightedValue","weightedDirectionalSecond"};
check[row_] := Module[{f=StringSplit[row,"|"],nodes,r,got,want},
 If[Length[f]!=6,Return[False]];nodes=vec/@StringSplit[f[[1]],";"];r=SmoothGraph[nodes,vec[f[[2]]],vec[f[[3]]],vec[f[[4]]],vec[f[[5]]]];
 If[!AssociationQ[r],Return[False]];got=Flatten[Lookup[r,fields]];want=vec[f[[6]]];
 Length[got]==Length[want]&&And@@MapThread[TrueQ[Abs[#1-#2]<=2 10^-10 Max[1,Abs[#2]]]&, {got,want}]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures-smooth-ad.txt"}],"Lines"];
r=SmoothGraph[{{1,0,0},{9,0,0}},{-230.},{1},{1.},{1.}];
c=SmoothGraph[{{1,0,0}},{1.},{0,0,0},{1.},{10.^100,1.,-10.^100}];
q=SmoothGraph[{{1,0,0},{12,0,0},{12,0,2}},{0.},{1,2},{2.},{1.,1.}];
report=TestReport[Join[(VerificationTest[check[#],True]&/@lines),{
 VerificationTest[And@@(TrueQ[Abs[First[#]/Exp[-230.]-1]<10^-13]&/@Lookup[r,{"outputValues","jvp","vjp","hvp","directionalSecond"}]),True],
 VerificationTest[c["weightedValue"],1.],VerificationTest[c["vjp"],{1.}],VerificationTest[q["directionalSecond"],{0.,8.}],
 VerificationTest[SmoothGraph[{{1,0,0},{6,0,0}},{0.},{1},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{1,0,0},{10,0,0}},{0.},{1},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{1,0,0},{11,0,0}},{0.},{1},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{1,0,0},{12,0,-1}},{0.},{1},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{1,0,0},{7,0,0}},{1048577.},{1},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{1,0,0},{9,0,0}},{231.},{1},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{0,10.^-200,0},{0,10.^-100,0},{4,0,1}},{1.},{2},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{0,10.^100,0},{0,2.,0},{4,0,1}},{1.},{2},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{2,0,0}},{1.},{0},{1.},{1.}],$Failed],
 VerificationTest[SmoothGraph[{{1,0,0}},{1.},{1},{1.},{1.}],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
