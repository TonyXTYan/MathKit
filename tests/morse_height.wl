Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","MorseHeight.wl"}]];
(* Fixture numeric parser restricted to signed decimal/exponent strings from this file. *)
mhNum[s_]:=Module[{m=StringSplit[s,"e"],p=StringSplit[s,"."],sg=1,raw,exp=0},
 If[!StringMatchQ[s,RegularExpression["-?[0-9]+(\\.[0-9]+)?(e[+-]?[0-9]+)?"]],Return[$Failed]];
 raw=m[[1]];If[StringStartsQ[raw,"-"],sg=-1;raw=StringDrop[raw,1]];
 p=StringSplit[raw,"."];
 If[Length[m]==2,exp=If[StringStartsQ[m[[2]],"-"],-FromDigits[StringDrop[m[[2]],1]],FromDigits[StringReplace[m[[2]],"+"->""]]]];
 sg FromDigits[StringJoin[p]] 10^(exp-If[Length[p]==2,StringLength[p[[2]]],0])];
mhNear[x_,s_]:=With[{y=mhNum[s]},If[y==0,x==0,Abs[x-y]<=5 10^-12 Abs[y]]];
mhFixture[row_]:=Module[{lhs,rhs,s,R,r,a,q,kind,total,diff,levels,pts,p,z,o},
 {lhs,rhs}=StringSplit[row,"\t"];p=StringSplit[lhs,","];s=First[p];{R,r}=mhNum/@p[[2;;3]];a=mhNum/@p[[4;;6]];
 q=If[s=="sphere",SphereHeight[a],TorusHeight[R,r,a]];
 {kind,total,diff,levels,pts}=StringSplit[rhs,"|"];
 If[q["kind"]!=kind||q["morse"]=!=(kind=="isolated")||q["indexSignSum"]=!=If[total=="-",Null,mhNum[total]]||Lookup[q,"saddleSquaredDifference","-"]!=diff||q["levels"]=!=If[levels=="-",{},StringSplit[#,","]&/@StringSplit[levels,";"]],Return[False]];
 If[kind=="isolated",
 p=StringSplit[#,","]&/@StringSplit[pts,";"];
 Return[Length[p]==Length[q["criticalPoints"]]&&And@@MapThread[Function[{z,o},
  o["id"]==z[[1]]&&o["index"]==mhNum[z[[2]]]&&o["localDegree"]==mhNum[z[[3]]]&&o["hessianSigns"]==(mhNum/@z[[4;;5]])&&And@@MapThread[mhNear,{Join[o["position"],{o["height"]},o["hessianDiagonal"]],z[[6;;11]]}]],{p,q["criticalPoints"]}]]];
 If[kind=="criticalCircles",p=StringSplit[#,","]&/@StringSplit[pts,";"];
 Return[Length[p]==Length[q["criticalCircles"]]&&And@@MapThread[Function[{z,o},o["id"]==z[[1]]&&o["center"]=={0,0,mhNum[z[[2]]]}&&{o["radius"],o["height"],o["transverseHessian"],o["transverseIndex"]}==(mhNum/@z[[3;;6]])],{p,q["criticalCircles"]}]]];
 q["criticalPoints"]=={}&&q["criticalCircles"]=={}];
rows=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","morse-height.tsv"}],"Lines"];
report=TestReport[Join[Map[VerificationTest[mhFixture[#],True]&,rows],
 {VerificationTest[SphereHeight[{0,1,0.5}],$Failed],VerificationTest[TorusHeight[5,5,{1,2,3}],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
