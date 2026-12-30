Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","SVD.wl"}]];
num[s_] := ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]];
mag[x_] := Max[Prepend[Abs[Flatten[{x}]],10.^-300]];
near[a_,b_,scale_] := Length[a]==Length[b]&&And@@MapThread[Abs[#1-#2]<=5 10^-9 Max[10.^-300,Abs[#2],scale]&,{a,b}];
check[k_,a_,e_] := Module[{m,n,start,x,rest,r,scale,j=1,take,scalar,mean,cov,var,ratio,res,c,f,safe},
 {m,n}=Round[Take[a,2]];start=If[MemberQ[{"truncate","pca"},k],5,4];
 x=Partition[a[[start;;start+m n-1]],n];rest=Drop[a,start+m n-1];scale=Norm[Flatten[x]];
 take[p_] := Module[{v=Take[e,{j,j+p-1}]},j+=p;v];scalar[]:=First[take[1]];
 Switch[k,
 "svd",r=SmallSVD[x,a[[3]]];With[{rank=scalar[],w=take[n]},r["rank"]==rank&&near[r["singularValues"],w,mag[w]]&&
   r["orthogonalityError"]<10^-10&&r["sweeps"]<64],
 "truncate",r=TruncatedSVD[x,Round[a[[3]]],a[[4]]];
  r["rank"]==scalar[]&&r["componentsUsed"]==scalar[]&&near[r["singularValues"],take[n],scale]&&
  near[{r["residualNorm"]},{scalar[]},scale]&&near[{r["tailEnergy"]},{scalar[]},scale^2],
 "pca",r=SmallPrincipalComponents[x,Round[a[[3]]],a[[4]]];
  If[r["rank"]!=scalar[]||r["componentsUsed"]!=scalar[],Return[False]];
  mean=take[n];cov=take[n n];var=take[n];ratio=take[n];res=scalar[];
  near[r["mean"],mean,mag[mean]]&&near[Flatten[r["covariance"]],cov,mag[cov]]&&
  near[r["explainedVariance"],var,mag[var]]&&near[r["explainedVarianceRatio"],ratio,1]&&
  near[{r["residualNorm"]},{res},Sqrt[m Max[Append[var,0.]]]]&&Boole[r["zeroVariance"]]==scalar[],
 "fit",r=LeastSquaresFit[x,rest,a[[3]]];If[r["rank"]!=scalar[],Return[False]];
  c=take[n];f=take[m];res=take[m];near[r["coefficients"],c,mag[c]]&&near[r["fitted"],f,mag[rest]]&&
  near[r["residual"],res,mag[rest]]&&near[{r["residualNorm"]},{scalar[]},Norm[rest]],
 "step",r=LeastSquaresStep[x,Take[rest,m],Drop[rest,m],a[[3]]];
  If[!near[r["gradient"],take[n],Max[1,mag[r["gradient"]]]]||
     !near[r["next"],take[n],Max[1,mag[r["next"]]]]||
     !near[{r["loss"],r["nextLoss"]},take[2],1],Return[False]];
  safe=scalar[];If[safe==-1,If[r["safeMaxRate"]=!=Null,Return[False]],If[!near[{r["safeMaxRate"]},{safe},safe],Return[False]]];
  Boole[r["safeStep"]]==scalar[],
 _,False]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"linear-algebra","svd-fixtures.txt"}],"Lines"];
tests=Table[Module[{f=StringSplit[line,"|"]},VerificationTest[TrueQ[check[f[[1]],num/@StringSplit[f[[2]],","],num/@StringSplit[f[[3]],","]]],True]],{line,lines}];
report=TestReport[Join[tests,{
 VerificationTest[SmallSVD[{{1,2}}],$Failed],
 VerificationTest[SmallSVD[{{1}},10^-13],$Failed],
 VerificationTest[SmallSVD[{{10^-101}}],$Failed],
 VerificationTest[SmallPrincipalComponents[{{1}},1],$Failed],
 VerificationTest[LeastSquaresStep[{{1}},{1},{0},-1],$Failed]}]];
Print[report];If[report["TestsFailedCount"]>0,Exit[1],Exit[0]];
