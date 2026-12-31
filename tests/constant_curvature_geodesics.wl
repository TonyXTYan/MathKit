Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ConstantCurvatureGeodesics.wl"}]];
(* Strict fixture decimal parser; no evaluation of arbitrary text. *)
decimal[s_]:=Module[{r=s,neg=False,parts,p,mant,m,fr,exp=0},
 If[!StringMatchQ[r,RegularExpression["-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],Abort[]];
 If[StringStartsQ[r,"-"],neg=True;r=StringDrop[r,1]];
 parts=StringSplit[ToLowerCase[r],"e"];mant=First[parts];
 If[Length[parts]==2,p=Last[parts];exp=If[StringStartsQ[p,"-"],-FromDigits[StringDrop[p,1]],FromDigits[If[StringStartsQ[p,"+"],StringDrop[p,1],p]]]];
 fr=StringSplit[mant,"."];m=FromDigits[StringJoin[fr]];
 N[If[neg,-1,1] m 10^(exp-If[Length[fr]==2,StringLength[Last[fr]],0]),MachinePrecision]];
vals[s_]:=decimal/@StringSplit[s,","];
check[line_]:=Module[{f=StringSplit[line,"|"],a,v,ref,actual},
 a=vals[f[[2]]];ref=vals[f[[3]]];v=If[f[[1]]=="s",SphereGeodesic@@a,HyperbolicGeodesic@@a];
 If[FailureQ[v],Return[False]];actual=Flatten[Lookup[v,{"startPosition","startTangent","startTransport","position","tangent","transverse","transport"}]];
 And@@MapThread[Function[{x,y},TrueQ[Abs[x-y]<=10.^-12 Max[1,Abs[y]]]&&TrueQ[Abs[x-y]<=v["errorIndicator"]]],{actual,ref}]];
rows=StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","constant-curvature-geodesics.tsv"}],"Text"],"\n"];
report=TestReport[Join[Map[VerificationTest[check[#],True]&,rows],{
 VerificationTest[FailureQ[SphereGeodesic[1.*^-50,0,0,0,3.*^-274,0]],True],
 VerificationTest[FailureQ[SphereGeodesic[1.*^-50,0,0,0,-3.*^-274,0]],True],
 VerificationTest[SphereGeodesic[1,0,0,0,N[Pi/2],0]["position"],{0.,0.,1.}],
 VerificationTest[FailureQ[HyperbolicGeodesic[1,4,0,0,2,0]],True]
}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
