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
 VerificationTest[LeastSquaresStep[{{1}},{1},{0},-1],$Failed],
 VerificationTest[Module[{a=ConstantArray[{1.},3],z=10.^100,strict,f,g,p},
  strict[x_,y_]:=Abs[x-y]<10^-14 Abs[y];
  And@@Table[f=LeastSquaresFit[a,b];g=LeastSquaresStep[a,b,{0.},.5];p=SmallPrincipalComponents[List/@b,1];
   strict[f["coefficients"][[1]],1/3]&&Abs[f["normalResidual"][[1]]]<10^-14&&
   strict[g["gradient"][[1]],-1/3]&&strict[g["next"][[1]],1/6]&&
   strict[p["mean"][[1]],1/3]&&strict[p["scores"][[First[FirstPosition[b,1.]],1]],2/3]&&
   p["reconstructed"]===(List/@b)&&p["residualNorm"]==0,{b,Permutations[{z,1.,-z}]}]],True],
 VerificationTest[Module[{g=LeastSquaresStep[ConstantArray[{1.},3],{10.^100,0.,-10.^100},{1.},.5]},
  g["gradient"]=={1.}&&g["next"]=={.5}],True],
 VerificationTest[Module[{d=2.^-27,g,p},
  g=LeastSquaresStep[{{1+d},{1.}},{1-d,-1.},{0.},.5];
  p=SmallPrincipalComponents[{{10.^100,0.},{1.,1.},{-10.^100,0.}},2];
  Abs[g["gradient"][[1]]/2^-55-1]<10^-14&&Abs[g["next"][[1]]/(-2^-56)-1]<10^-14&&
  Abs[p["covariance"][[1,2]]-1/3]<10^-14&&p["reconstructed"][[2,1]]==1.],True],
 VerificationTest[SmallPrincipalComponents[{{10.^16},{10.^16+2}},1]["reconstructed"]==={{10.^16},{10.^16+2}},True],
 VerificationTest[Abs[SmallSVD[{{10.^100,0.},{0.,10.^-300}}]["residualNorm"]/10.^-300-1]<10^-14,True],
 VerificationTest[LeastSquaresStep[{{1.}},{10.^-300},{0.},1.],$Failed],
 (* Adjacent binary64 guards: verify exact stored offsets before checking decisions. *)
 VerificationTest[Module[{rt=N[10^-12],rtHi=N[10^-2],lo=N[10^-100],hi=N[10^100],d},
   d=rt+2.^-92;
   SetPrecision[d,Infinity]-SetPrecision[rt,Infinity]===2^-92&&
   SetPrecision[rt,Infinity]-SetPrecision[rt-2.^-92,Infinity]===2^-92&&
   SetPrecision[rtHi+2.^-59,Infinity]-SetPrecision[rtHi,Infinity]===2^-59&&
   SetPrecision[lo,Infinity]-SetPrecision[lo-2.^-385,Infinity]===2^-385&&
   SetPrecision[hi+2.^280,Infinity]-SetPrecision[hi,Infinity]===2^280&&
   SmallSVD[{{1.}},rt-2.^-92]===$Failed&&SmallSVD[{{1.}},rtHi+2.^-59]===$Failed&&
   SmallSVD[{{1.}},rt]=!=$Failed&&SmallSVD[{{1.}},rtHi]=!=$Failed&&
   SmallSVD[{{lo-2.^-385}}]===$Failed&&SmallSVD[{{lo}}]=!=$Failed&&
   SmallSVD[{{hi+2.^280}}]===$Failed&&SmallSVD[{{hi}}]=!=$Failed&&
   LeastSquaresStep[{{lo-2.^-385}},{0.},{0.},0.]===$Failed&&
   SmallSVD[{{1.,0.},{0.,d}},rt]["rank"]===2&&
   SmallSVD[{{1.,0.},{0.,rt}},rt]["rank"]===1&&
   SmallSVD[{{1.,0.},{0.,rt-2.^-92}},rt]["rank"]===1],True],
 VerificationTest[Module[{s=LeastSquaresStep[{{1.}},{0.},{0.},1.+2.^-52],eq},
   eq=LeastSquaresStep[{{1.}},{0.},{0.},1.];
   s["safeMaxRate"]==1.&&s["safeStep"]===False&&eq["safeStep"]===True],True]}]];
Print[report];If[!TrueQ[report["ReportSucceeded"]],Exit[1]];Exit[0];
