Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","FiniteCumulantTilt.wl"}]];
(* Strict decimal fixture parsing, no arbitrary evaluation. *)
decimal[s_]:=Module[{r=s,neg=False,parts,p,mant,m,fr,exp=0},
 If[!StringMatchQ[r,RegularExpression["-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],Abort[]];
 If[StringStartsQ[r,"-"],neg=True;r=StringDrop[r,1]];
 parts=StringSplit[ToLowerCase[r],"e"];mant=First[parts];
 If[Length[parts]==2,p=Last[parts];exp=If[StringStartsQ[p,"-"],-FromDigits[StringDrop[p,1]],FromDigits[If[StringStartsQ[p,"+"],StringDrop[p,1],p]]]];
 fr=StringSplit[mant,"."];m=FromDigits[StringJoin[fr]];
 N[If[neg,-1,1] m 10^(exp-If[Length[fr]==2,StringLength[Last[fr]],0]),MachinePrecision]];
vals[s_]:=decimal/@StringSplit[s,","];
ints[s_]:=Round/@vals[s];
rel[x_,y_]:=If[y==0,TrueQ[x==0],TrueQ[Abs[x-y]<=2.*^-10 Abs[y]]];
check[line_]:=Module[{f=StringSplit[line,"|"],xs,ws,theta,v,r,checks},
 xs=ints[f[[2]]];ws=ints[f[[3]]];theta=decimal[f[[4]]];
 If[f[[1]]=="m",v=FiniteCumulant[xs,ws,theta];If[FailureQ[v],Return[False]];r=vals[f[[6]]];
 checks=MapThread[rel,{Lookup[v,{"centeredCgf","meanShift","variance","rate","anchorOffset"}],r[[{1,4,5,6,7}]]}];
 And@@Join[checks,{v["baseMeanRational"]===ints[f[[5]]],TrueQ[Abs[v["cgf"]-r[[2]]]<=2.*^-12 (Abs[theta v["baseMean"]]+r[[1]])],TrueQ[Abs[v["mean"]-r[[3]]]<=2.*^-12 Max[1,Abs[r[[3]]]]]},MapThread[rel,{v["probabilities"],vals[f[[7]]]}],MapThread[rel,{v["logProbabilities"],vals[f[[8]]]}]],
 v=FiniteTiltForMean[xs,ws,theta];If[FailureQ[v],Return[False]];v["status"]==="resolved"&&rel[v["theta"],decimal[f[[5]]]]&&rel[v["rate"],decimal[f[[6]]]]&&TrueQ[v["meanResidual"]<=v["meanTolerance"]]]];
rows=StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","finite-cumulant-tilt.tsv"}],"Text"],"\n"];
report=TestReport[Join[Map[VerificationTest[check[#],True]&,rows],{
 VerificationTest[rel[FiniteCumulant[{0,10},{1,1},50]["logProbabilities"][[2]],-Exp[-500.]],True],
 VerificationTest[FailureQ[FiniteCumulant[{0,1},{1,1},1.*^-141]],True],
 VerificationTest[FiniteTiltForMean[{0,1},{1,1},.5]["status"],"base-mean"],
 VerificationTest[FiniteTiltForMean[{0,1},{1,2},1]["status"],"endpoint"],
 VerificationTest[FiniteTiltForMean[{-1000,999,1000},{1,1,1},999.9]["status"],"tilt-limit"]
}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
