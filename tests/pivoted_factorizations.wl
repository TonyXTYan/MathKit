Get["wolfram/PivotedFactorizations.wl"];
parseReal[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
parseArray[s_] := parseReal /@ StringSplit[s,","];
near[a_,b_,tol_] := TrueQ[Norm[Flatten[a-b]]<=tol Max[1.,Norm[Flatten[b]]]];
factorPass[A_,f_,qr_] := Module[{s,l,u,p,m,n,k,expected},
 If[f===$Failed,Return[False]];{m,n}=Dimensions[A];s=A/f["scale"];p=f["permutation"]+1;k=Min[m,n];
 l=If[qr,f["Q"],f["L"]];u=If[qr,f["R"],f["U"]];expected=If[qr,s[[All,p]],s[[p]]];
 TrueQ[Sort[p]==Range[If[qr,n,m]] && near[l.u,expected,2*^-12] && f["factorResidual"]<2*^-12 &&
   If[qr,near[Transpose[l].l,IdentityMatrix[k],2*^-12]&&f["orthogonalityResidual"]<2*^-12,True]]];
fixturePass[line_] := Module[{p=StringSplit[line,"|"],n,tol,A,f,b,ref,bs,ratio},
 n=parseReal[p[[3]]];tol=parseReal[p[[4]]];A=Partition[parseArray[p[[5]]],n];
 Switch[p[[1]],
 "q",f=PivotedQR[A,tol];TrueQ[factorPass[A,f,True]&&f["ambiguous"]===(p[[7]]==="1")&&If[f["ambiguous"],True,f["rank"]==parseReal[p[[6]]]]],
 "u",f=PivotedLU[A,tol];TrueQ[factorPass[A,f,False]&&f["fullRank"]===(p[[6]]==="1")&&f["ambiguous"]===(p[[7]]==="1")],
 "s",b=parseArray[p[[6]]];f=If[p[[7]]==="ls",LeastSquaresQR[A,b,tol],SolvePivotedLU[A,b,tol]];If[f===$Failed,Return[False]];
 ref=parseArray[p[[8]]];bs=Max[Abs[b]];If[bs==0,bs=1.];ratio=bs/f["factor"]["scale"];near[f["coefficients"]/ratio,ref/ratio,parseReal[p[[9]]]],
 _,False]];
files=FileNames["pivoted-factorizations-*.txt","tests/fixtures"];lines=Flatten[Import[#,"Lines"]& /@ files];
wilkinson[n_] := Table[If[j==n||i==j,1,If[i>j,-1,0]],{i,n},{j,n}];
report=TestReport[{
 VerificationTest[Length[lines],163],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[PivotedQR[{{1.,0.},{0.,1.}}]["permutation"],{0,1}],
 VerificationTest[PivotedQR[{{2^53,0},{0,2^53+1}}]["permutation"],{0,1}],
 VerificationTest[PivotedQR[{{-2^53,0},{0,-(2^53+1)}}]["permutation"],{0,1}],
 VerificationTest[LeastSquaresQR[{{1},{0}},{0,1}]["backwardError"],Null],
 VerificationTest[LeastSquaresQR[{{1},{0}},{0,1}]["normalizedResidual"],1.],
 VerificationTest[PivotedLU[wilkinson[32]]["growthFactor"],N[2^31]],
 VerificationTest[SolvePivotedLU[wilkinson[32],Total /@ wilkinson[32]],$Failed],
 VerificationTest[SolvePivotedLU[wilkinson[64],Total /@ wilkinson[64]],$Failed],
 VerificationTest[LeastSquaresQR[{{1.},{1.},{1.},{1.}},{1.*^100,1.,1.,-1.*^100}],$Failed],
 VerificationTest[LeastSquaresQR[{{1.,1.},{2.,2.},{3.,3.}},{1.,2.,3.}],$Failed],
 VerificationTest[SolvePivotedLU[{{1.,1.},{0.,1.}},{1.,1.}]["cancellationRisk"],True],
 VerificationTest[PivotedQR[{{1.,2.},{3.}}],$Failed],
 VerificationTest[PivotedQR[{{1.*^100,1.*^-100}}],$Failed],
 VerificationTest[PivotedQR[{{1.}},0],$Failed]
}];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
