Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","TiledMatrix.wl"}]];
num[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
vec[s_] := num/@StringSplit[s,","];
near[a_,b_] := Length[a]==Length[b]&&And@@MapThread[TrueQ[Abs[#1-#2]<=2 10^-13 Max[10.^-300,Abs[#2]]]&,{a,b}];
check[row_] := Module[{f=StringSplit[row,"|"],key,a,b,c,d,m,k,n,t,r,want,s},
 {key,a,b,c}=Take[f,4];Switch[key,
 "M",{m,k,n,t}=vec[a];r=TiledMatmul[vec[b],vec[c],m,k,n,t];If[!AssociationQ[r],Return[False]];want=vec[f[[5]]];
 r["products"]==m k n&&near[r["values"],want]&&And@@Table[s=TiledMatmul[vec[b],vec[c],m,k,n,tile];AssociationQ[s]&&s["values"]===r["values"]&&s["recovered"]===r["recovered"],{tile,{1,3,7,32,64}}],
 "R",r=DeterministicReduction[vec[a]];If[!AssociationQ[r],Return[False]];want=vec[b];
 TrueQ[r["sequential"]==want[[1]]&&r["tree"]==want[[2]]]&&near[{r["accurate"]},{want[[3]]}]&&r["treeAdds"]==num[c],
 "S",r=DeterministicScan[vec[a]];If[!AssociationQ[r],Return[False]];TrueQ[r["tree"]==vec[b]]&&near[r["accurate"],vec[c]]&&r["treeAdds"]==num[f[[5]]],
 _,False]];
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures-tiled-matrix-"<>ToString[i]<>".txt"}],"Lines"],{i,7}]];
r=TiledMatmul[{2.^450,1.,-2.^450},{2.^450,1.,2.^450},1,3,1];red=DeterministicReduction[{10.^100,1.,-10.^100,1.}];scan=DeterministicScan[{10.^100,1.,-10.^100,1.}];
report=TestReport[Join[(VerificationTest[check[#],True]&/@lines),{
 VerificationTest[r["values"],{1.}],VerificationTest[r["recovered"],1],
 VerificationTest[red["tree"],0.],VerificationTest[Last[scan["tree"]],1.],
 VerificationTest[red["accurate"],2.],VerificationTest[Last[scan["accurate"]],2.],
 VerificationTest[First[TiledMatmul[{2.^-450},{2.^-450},1,1,1]["values"]],2.^-900],
 VerificationTest[TiledMatmul[{1.},{1.},0,1,1],$Failed],
 VerificationTest[TiledMatmul[{1.},{1.},1,1,1,65],$Failed],
 VerificationTest[TiledMatmul[{2.^-451},{1.},1,1,1],$Failed],
 VerificationTest[TiledMatmul[{2.^451},{1.},1,1,1],$Failed],
 VerificationTest[DeterministicScan[{}],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
