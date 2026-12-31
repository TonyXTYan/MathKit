Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Safeguarded.wl"}]];
num[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
vec[s_] := num/@StringSplit[s,","];
roots={{Function[x,x*x-2],Function[x,2*x]},{Function[x,Cos[x]-x],Function[x,-Sin[x]-1]},{Function[x,x*x*x-7],Function[x,3*x*x]},{Function[x,Exp[x]-3],Exp},{Function[x,x-.125],Function[x,1.]}};
quads={Function[x,x^4],Function[x,x^5],Sin,Exp,Function[x,1/(1+x*x)],Function[x,Sin[4 N[Pi] x]^2]};
check[row_] := Module[{v=StringSplit[row,"|"],k,a,b,c,r,z,lo,hi,j,f,df},
 If[Length[v]<4,Return[False]];{k,a,b,c}=Take[v,4];
 Switch[k,"R",{lo,hi,j}=vec[b];{f,df}=roots[[num[a]+1]];r=RootBracket[f,lo,hi,{"bisection","newton","secant"}[[j+1]],df,10.^-12,0,128];z=num[c];
 AssociationQ[r]&&MemberQ[{"sampledZero","widthReached"},r["status"]]&&TrueQ[r["lo"]-2 10.^-15<=z<=r["hi"]+2 10.^-15]&&TrueQ[Abs[r["estimate"]-z]<=2 10.^-12]&&r["evaluations"]==Length[r["trace"]]+2,
 "Q",{lo,hi}=vec[b];r=AdaptiveSimpson[quads[[num[a]+1]],lo,hi,10.^-9,8193,20,1];z=num[c];
 AssociationQ[r]&&r["status"]=="estimatedConverged"&&TrueQ[Abs[r["value"]-z]<2 10.^-9]&&TrueQ[r["estimatedError"]<=10.^-9]&&r["evaluations"]==4 r["acceptedPanels"]+1,
 _,r=If[k=="B",BarycentricInterpolate[vec[a],vec[b],num[c]],PiecewiseLinear[vec[a],vec[b],num[c]]];z=num[v[[5]]];
 AssociationQ[r]&&TrueQ[Abs[r["value"]-z]<=2 10.^-9 Max[10.^-290,Abs[z]]]]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures-safeguarded.txt"}],"Lines"];
r=RootBracket[Function[x,If[x<.3,-1.,1.]],0,1,"secant",None,10.^-12];
blind=AdaptiveSimpson[quads[[6]],0,1,10.^-9,8193,20,0];resolved=AdaptiveSimpson[quads[[6]],0,1,10.^-9,8193,20,1];
y={10.^100,-3.333333333333333*^99};ref=1.2141680576410807*^83;
report=TestReport[Join[(VerificationTest[check[#],True]&/@lines),{
 VerificationTest[RootBracket[Function[x,(x-.5)^2],0,1]["status"],"noSignChange"],
 VerificationTest[r["status"],"widthReached"],VerificationTest[r["residual"],1.],
 VerificationTest[RootBracket[Function[x,If[SetPrecision[x,Infinity]==1,-1.,1.]],1.,N[1+2^-52],"bisection",None,0]["status"],"stagnated"],
 VerificationTest[RootBracket[Function[x,If[x==.5,Indeterminate,x-.7]],0,1]["status"],"invalidEvaluation"],
 VerificationTest[RootBracket[Function[x,x*x-2],0,2,"newton",Function[x,0],0,0,1]["status"],"iterationLimit"],
 VerificationTest[blind["status"],"estimatedConverged"],VerificationTest[Abs[blind["value"]]<10.^-20,True],
 VerificationTest[Abs[resolved["value"]-.5]<2 10.^-9,True],
 VerificationTest[AdaptiveSimpson[Exp,0,1,10.^-15,3]["status"],"evaluationLimit"],
 VerificationTest[AdaptiveSimpson[Exp,0,1,10.^-15,8193,0]["status"],"depthLimit"],
 VerificationTest[AdaptiveSimpson[Identity,10.^16,10.^16+6]["status"],"stagnated"],
 VerificationTest[AdaptiveSimpson[Function[x,If[x==.25,Indeterminate,1]],0,1]["status"],"invalidEvaluation"],
 VerificationTest[Abs[PiecewiseLinear[{0,4},y,3]["value"]/ref-1]<10.^-12,True],
 VerificationTest[Abs[BarycentricInterpolate[{0,4},y,3]["value"]/ref-1]<10.^-12,True],
 VerificationTest[PiecewiseLinear[{0,1},{-1,1},.5]["value"],0.],
 VerificationTest[BarycentricInterpolate[{0,1},{-1,1},.5]["value"],0.],
 VerificationTest[BarycentricInterpolate[{0,10.^-10,1},{1,2,3},.5],$Failed],
 VerificationTest[BarycentricInterpolate[{0,1,2},{-1,1,3},.5],$Failed],
 VerificationTest[PiecewiseLinear[{0,0},{1,2},0],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
