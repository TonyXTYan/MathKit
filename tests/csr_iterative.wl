Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","CsrIterative.wl"}]];
num[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
vec[s_] := If[s=="",{},num/@StringSplit[s,","]];
normv[x_] := Module[{m=Max[Prepend[Abs[x],0.]]},If[SetPrecision[m,Infinity]==0,0.,m Sqrt[Total[(x/m)^2]]]];
check[line_] := Module[{f=StringDrop[#,1]&/@StringSplit["@"<>StringReplace[line,"|"->"|@"],"|"],k,n,m,b,r,x,status},
 If[Length[f]!=12,Return[False]];k=f[[1]];n=num[f[[2]]];m=<|"rows"->n,"cols"->n,"rowPtr"->vec[f[[3]]],"columns"->vec[f[[4]]],"values"->vec[f[[5]]]|>;b=vec[f[[6]]];status=f[[11]];
 r=If[k=="G",CSRGmres[m,b,num[f[[7]]],num[f[[8]]],num[f[[9]]],f[[10]]],CSRStationary[m,b,f[[10]],num[f[[8]]],num[f[[9]]]]];If[!AssociationQ[r],Return[False]];
 If[status=="converged",x=vec[f[[12]]];r["status"]=="converged"&&TrueQ[normv[(r["solution"]-x)/Max[10.^-300,normv[x]]]<2 10^-6]&&TrueQ[Last[r["trace"]]["relativeResidual"]<=num[f[[9]]]]&&r["matvecs"]==If[k=="G",2,1]r["iterations"]&&Length[r["trace"]]==r["iterations"]+1,
 r["status"]!="converged"]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures-csr-iterative.txt"}],"Lines"];
a=<|"rows"->1,"cols"->1,"rowPtr"->{0,1},"columns"->{0},"values"->{3.}|>;
z=<|"rows"->2,"cols"->2,"rowPtr"->{0,0,0},"columns"->{},"values"->{}|>;
s=<|"rows"->2,"cols"->2,"rowPtr"->{0,2,4},"columns"->{0,1,0,1},"values"->{1.,1.,1.,1.}|>;
nd=<|"rows"->2,"cols"->2,"rowPtr"->{0,1,2},"columns"->{1,0},"values"->{1.,1.}|>;
r=CSRGmres[a,{1.},1,4,10.^-12];
m=<|"rows"->2,"cols"->3,"rowPtr"->{0,3,4},"columns"->{0,1,2,1},"values"->{10.^100,1.,-10.^100,.25}|>;
report=TestReport[Join[(VerificationTest[check[#],True]&/@lines),{
 VerificationTest[CSRMatvecReal[m,{1.,1.,1.}],{1.,.25}],
 VerificationTest[r["status"],"converged"],VerificationTest[First[r["residualVector"]],2.^-54],
 VerificationTest[CSRGmres[z,{0.,0.}]["status"],"converged"],VerificationTest[CSRGmres[z,{1.,0.}]["status"],"breakdown"],
 VerificationTest[CSRGmres[s,{2.,2.},2,20,10.^-12]["status"],"converged"],
 VerificationTest[CSRGmres[s,{1.,2.},2,20,10.^-12]["status"]!="converged",True],
 VerificationTest[CSRGmres[nd,{1.,2.},2,20,10.^-8,"diagonal"],$Failed],
 VerificationTest[CSRStationary[nd,{1.,2.}],$Failed],
 VerificationTest[CanonicalRealCSR[Join[a,<|"values"->{0.}|>]],$Failed],
 VerificationTest[CSRGmres[a,{1.},0],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
