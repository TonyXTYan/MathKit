BeginPackage["MathKit`PerturbationAsymptotics`"];
AvoidedCrossingCertificate::usage="Exact bounded gapped two-level perturbation.";
LaplaceEndpointCertificate::usage="Exact scaled Laplace endpoint factorial asymptotic certificate.";
Begin["`Private`"];
denRoot=256*8^5;
intQ[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
AvoidedCrossingCertificate[gap_,i_,order_]:=Catch[Module[{c=256,coefficients={256},terms={},total=0,next=0,n,d,term,lo,hi,radicand,residual},
 If[!intQ[gap,1,16]||!intQ[i,0,8]||!intQ[order,0,4],Throw[$Failed,seriesFailure]];
 Do[If[j!=0,n=c(3-2 j);d=2 j;If[Mod[n,d]!=0,Throw[$Failed,seriesFailure]];c=Quotient[n,d];AppendTo[coefficients,c]];
  term=c If[j==0,1,i^j] 8^(5-j);If[j<=order,AppendTo[terms,term];total+=term,next=term],{j,0,order+1}];
 lo=Min[total,total+next];hi=Max[total,total+next];radicand=(8+i) Quotient[denRoot^2,8];residual=total^2-radicand;
 If[lo<=0||lo^2>radicand||hi^2<radicand,Throw[$Failed,seriesFailure]];
 <|"coefficientDenominator"->256,"coefficients"->coefficients,"denominator"->denRoot,"terms"->terms,"sum"->total,"next"->next,
 "lower"->lo,"upper"->hi,"residualNumerator"->residual,"residualDenominator"->denRoot^2,"positiveLevelLower"->gap lo,"positiveLevelUpper"->gap hi|>],seriesFailure];
LaplaceEndpointCertificate[x_,n_]:=Catch[Module[{den=1,total=0,fact=1,sign=1,rows={{0,1,0,1,1}},next},
 If[!intQ[x,1,32]||!intQ[n,0,8],Throw[$Failed,seriesFailure]];
 Do[total=x(total+sign fact);den*=x;fact*=j+1;sign=-sign;AppendTo[rows,{j+1,den,total,fact,sign}],{j,0,n-1}];
 next=sign fact;
 <|"rows"->rows,"denominator"->den,"sum"->total,"next"->next,"lower"->Min[total,total+next],"upper"->Max[total,total+next],
 "nextRatioNumerator"->n+1,"nextRatioDenominator"->x|>],seriesFailure];
End[];EndPackage[];
