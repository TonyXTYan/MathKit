Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ComplexMaps.wl"}]];
num[s_] := ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]];
pairs[a_] := Partition[a,2];
fm[m_] := Join[m["value"],m["derivative"]];
eval[k_,a_] := Module[{e,r,v,t,ts},
 Switch[k,
 "add",ComplexAdd@@pairs[a],
 "mul",ComplexMultiply@@pairs[a],
 "div",ComplexDivide@@pairs[a],
 "exp",ComplexExp[a],"sqrt",ComplexSqrt[a],"log",ComplexLog[a],
 "poly",r=ComplexPolynomial[pairs[Drop[a,3]],Take[a,2]];If[r===$Failed,$Failed,fm[r]],
 "rational",e=3+2 a[[3]];r=ComplexRational[pairs[a[[4;;e]]],pairs[Drop[a,e+1]],Take[a,2]];If[r===$Failed,$Failed,fm[r]],
 "mobius",r=MobiusMap@@pairs[a];If[r===$Failed,$Failed,fm[r]],
 "winding",r=WindingNumber[pairs[Round[Drop[a,2]]],Round[Take[a,2]]];If[r===$Failed,$Failed,{r}],
 "cut",{Boole[ContourHitsCut[pairs[Round[a]]]]},
 "contour",e=2+2 a[[2]];v=pairs[Round[a[[3;;e]]]];t=Partition[Drop[a,e+1],5];
  ts=({Round[Take[#,2]],#[[3;;4]],Round[#[[5]]]}&/@t);
  r=LaurentContourIntegral[v,ts,Round[a[[1]]]];
  If[r===$Failed,$Failed,Join[r["integral"],r["prediction"],Lookup[r,{"minDistance","truncationBound","errorEstimate","evaluations"}],r["windings"]]],
 _, $Failed]];
near[a_,b_] := ListQ[a]&&Length[a]==Length[b]&&And@@MapThread[Abs[#1-#2]<=2 10^-11 Max[1,Abs[#2]]&,{a,b}];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"analysis","complex-fixtures.txt"}],"Lines"];
tests=Table[Module[{f=StringSplit[line,"|"],got,want},
 got=eval[f[[1]],num/@StringSplit[f[[2]],","]];
 If[f[[3]]=="error",VerificationTest[got,$Failed],
   want=num/@StringSplit[f[[3]],","];VerificationTest[near[got,want],True]]],{line,lines}];
report=TestReport[Join[tests,{
 VerificationTest[ComplexBranch[{-1,0}],"cut"],
 VerificationTest[ComplexBranch[{0,0}],"zero"],
 VerificationTest[WindingNumber[{{-2,-2},{2,-2},{2,2},{-2,2}},{2,0}],$Failed],
 VerificationTest[ComplexExp[{701,0}],$Failed],
 (* Adjacent stored binary64 bounds and exact input that would round onto a bound. *)
 VerificationTest[Module[{hi=N[10^100],above,below,rx=700.,iy=1000000.},
   above=hi+2.^280;below=hi-2.^280;
   SetPrecision[above,Infinity]-SetPrecision[hi,Infinity]===2^280&&
   SetPrecision[hi,Infinity]-SetPrecision[below,Infinity]===2^280&&
   SetPrecision[rx+2.^-43,Infinity]-SetPrecision[rx,Infinity]===2^-43&&
   SetPrecision[iy+2.^-33,Infinity]-SetPrecision[iy,Infinity]===2^-33&&
   And@@Table[ComplexAdd[{v,0.},{0.,0.}]=!=$Failed,{v,{-hi,-below,below,hi}}]&&
   And@@Table[ComplexAdd[{v,0.},{0.,0.}]===$Failed,{v,{-above,above}}]&&
   ComplexAdd[{SetPrecision[hi,Infinity]+1,0},{0,0}]===$Failed&&
   And@@Table[ComplexExp[{v,0.}]=!=$Failed,{v,{-rx,-rx+2.^-43,rx-2.^-43,rx}}]&&
   And@@Table[ComplexExp[{v,0.}]===$Failed,{v,{-rx-2.^-43,rx+2.^-43}}]&&
   And@@Table[ComplexExp[{0.,v}]=!=$Failed,{v,{-iy,-iy+2.^-33,iy-2.^-33,iy}}]&&
   And@@Table[ComplexExp[{0.,v}]===$Failed,{v,{-iy-2.^-33,iy+2.^-33}}]&&
   ComplexExp[{700+2^-100,0}]===$Failed&&ComplexExp[{0,10^6+2^-100}]===$Failed],True],
 VerificationTest[ComplexDivide[{1.,1.}*2.^-1022/2,{1.,1.}],$Failed],
 VerificationTest[ComplexDivide[{10.^100,0.},{10.,$MinMachineNumber/2}],$Failed],
 VerificationTest[near[ComplexDivide[{$MinMachineNumber,$MinMachineNumber},{$MinMachineNumber,$MinMachineNumber}],{1.,0.}],True],
 (* Explicit endpoint/crossing short-circuit and malformed contour regressions. *)
 VerificationTest[ContourHitsCut[{{-1,0},{1,1}}],True],
 VerificationTest[ContourHitsCut[{{-1,-1},{-1,1}}],True],
 VerificationTest[ContourHitsCut[{{1,-1},{1,1}}],False],
 VerificationTest[ContourHitsCut[{{0,0}}],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
