Get["wolfram/Probability.wl"];
(* Checked-in numeric literals only. *)
num["null"]:=Null;
num[t_]:=ToExpression[t];
nums[t_]:=num /@ StringSplit[t,","];
mat[t_]:=nums /@ StringSplit[t,";"];
near[a_,b_]:=If[a===Null||b===Null,a===b,TrueQ[Abs[N[a-b]]<=10^-12 Max[1,Abs[N[b]]]]];
vecnear[a_,b_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&(And@@MapThread[near,{a,b}]);
check[q_,context_]:=If[!TrueQ[q],Print["Failed: ",context];Exit[1]];
lines=Select[StringSplit[Import["tests/probability-fixtures.tsv","Text"],"\n"],StringLength[#]>0&&!StringStartsQ[#,"#"]&];
Do[r=StringSplit[line,"\t"];Switch[First[r],
  "pmf",s=nums[r[[2]]];w=nums[r[[3]]];
    check[vecnear[FinitePMF[s,w],nums[r[[4]]]]&&vecnear[FiniteCDF[s,w],nums[r[[5]]]]&&
      vecnear[FiniteMoments[s,w],num /@ r[[6;;7]]]&&
      near[FiniteCDFAt[s,w,num[r[[8]]]],num[r[[9]]]]&&near[FiniteQuantile[s,w,num[r[[10]]]],num[r[[11]]]],line],
  "sample",got=SeededSamples[nums[r[[2]]],nums[r[[3]]],num[r[[4]]],num[r[[5]]]];
    check[vecnear[got[[1]],nums[r[[6]]]]&&got[[2]]==num[r[[7]]],line],
  "bin",n=num[r[[2]]];got=BinomialPMF[n,num[r[[3]]]];
    check[got[[1]]==Range[0,n]&&vecnear[got[[2]],nums[r[[4]]]],line],
  "chain",p=mat[r[[2]]];period=num[r[[6]]];cls=ClassifyMarkov[p];
    check[vecnear[MarkovPropagate[p,nums[r[[3]]],num[r[[4]]]],nums[r[[5]]]]&&
      cls==If[period===Null,{False,Null,Null},{True,period,period==1}]&&
      vecnear[FiniteHittingTimes[p,num[r[[8]]]],nums[r[[9]]]],line];
    If[r[[7]]=="null",check[FiniteStationaryDistribution[p]===$Failed,line],
      q=FiniteStationaryDistribution[p];check[vecnear[q,nums[r[[7]]]]&&vecnear[MarkovStep[p,q],q],line]],
  "path",got=MarkovPath[mat[r[[2]]],num[r[[3]]],num[r[[4]]],num[r[[5]]]];
    check[vecnear[got[[1]],nums[r[[6]]]]&&got[[2]]==num[r[[7]]],line],
  "stats",check[vecnear[FiniteSampleStatistics[nums[r[[2]]]],num /@ r[[3;;6]]],line],
  _,check[False,line]],{line,lines}];
check[vecnear[FinitePMF[{0,1},{1.0*^308,1.0*^308}],{.5,.5}]&&
  vecnear[FiniteMoments[{-1.0*^150,1.0*^150},{1,1}],{0,1.0*^300}],"scaled weights"];
{s,p}=BinomialPMF[100,.4];check[vecnear[FiniteMoments[s,p],{40,24}],"binomial moments"];
{values,z}=SeededSamples[{0,1},{1,3},42,20000];{n,m,v,e}=FiniteSampleStatistics[values];
check[Total[values]==14979&&z==3974182858&&Abs[m-.75]<=5 Sqrt[.75*.25/n]&&near[e,Sqrt[v/n]],"seeded Monte Carlo"];
check[vecnear[MarkovPropagate[{{.8,.2},{.3,.7}},{1,0},100],{.6,.4}]&&
  vecnear[FiniteHittingTimes[{{1,10^-20},{0,1}},1],{10^20,0}]&&
  FiniteQuantile[{0,1},{1,10^-16},1]==1&&SeededSamples[{0,1},{1,0},7,0]=={{},7},"rare transition"];
check[FinitePMF[{0,0},{1,1}]===$Failed&&FinitePMF[{0,1},{0,0}]===$Failed&&
  FinitePMF[{0,1},{-1,1}]===$Failed&&FinitePMF[{0,1},{Infinity,1}]===$Failed&&
  FiniteQuantile[{1},{1},1.1]===$Failed&&NextSeed[2^32]===$Failed&&
  SeededSamples[{1},{1},1,1000001]===$Failed&&FiniteSampleStatistics[{}]===$Failed&&
  BinomialPMF[513,.5]===$Failed&&BinomialPMF[5,1.1]===$Failed&&
  MarkovStep[{{.1,.2},{.3,.7}},{1,0}]===$Failed&&MarkovStep[{{1,0},{0,1}},{1,1}]===$Failed&&
  MarkovPropagate[{{1}},{1},10001]===$Failed&&MarkovPath[{{1}},1,0,1]===$Failed&&FiniteHittingTimes[{{1}},1]===$Failed,
  "invalid inputs"];
a=10.^16;b=a+2;
check[near[FiniteMoments[{a,b},{1,1}][[2]],1]&&near[FiniteMoments[{a,b},{1,3}][[2]],.75]&&
  near[FiniteMoments[{-1.*^308,a,b,1.*^308},{0,1,1,0}][[2]],1],"centred weighted moments"];
Do[got=FiniteSampleStatistics[values];check[near[got[[3]],2]&&near[got[[4]],1],"sample order"],
  {values,{{a,b},{b,a}}}];
check[FiniteSampleStatistics[{a,a}][[3;;4]]=={0.,0.},"constant sample"];
{m,v}=FiniteMoments[{0,1.*^150},{1,10^-20}];
check[Abs[m/10.^130-1]<10^-12&&near[v,10.^280],"rare weighted mean"];
Do[check[FinitePMF[{0,1},{2,tiny}]===$Failed&&FiniteMoments[{0,1.*^162},{2,tiny}]===$Failed,
  "under-resolved normalized probability"],{tiny,{2^-1074,3*2^-1074}}];
check[BinomialPMF[1,2^-1074]===$Failed&&FiniteMoments[{0,1.*^-162},{1,1}]===$Failed&&
  FiniteSampleStatistics[{0,1.*^-162}]===$Failed,"under-resolved variance"];
(* Adjacent machine support points are distinct in the finite CDF,
   irrespective of Wolfram's approximate comparison tolerance. *)
sameStored[a_,b_]:=TrueQ[SetPrecision[a,Infinity]==SetPrecision[b,Infinity]];
a=10.^16; b=a+2.;
check[SetPrecision[b,Infinity]-SetPrecision[a,Infinity]==2,"adjacent support fixture"];
check[FiniteCDFAt[{a,b},{1,1},a-2.]==0.&&
  near[FiniteCDFAt[{a,b},{1,1},a],.5]&&near[FiniteCDFAt[{a,b},{1,3},a],.25]&&
  FiniteCDFAt[{a,b},{1,1},b]==1.,"adjacent support CDF"];
check[FinitePMF[{b,a},{1,1}]===$Failed&&FinitePMF[{a,a},{1,1}]===$Failed,"strict stored support order"];
aboveHalf=N[1/2+2^-53];
check[SetPrecision[aboveHalf,Infinity]>1/2&&
  sameStored[FiniteQuantile[{a,b},{1,1},1/2],a]&&
  sameStored[FiniteQuantile[{a,b},{1,1},aboveHalf],b],"adjacent quantile edge"];
nearOneWeights={1,2^-51}; nearOneEdge=First[FiniteCDF[{a,b},nearOneWeights]];
check[SetPrecision[nearOneEdge,Infinity]<1&&
  sameStored[FiniteQuantile[{a,b},nearOneWeights,nearOneEdge],a]&&
  sameStored[FiniteQuantile[{a,b},nearOneWeights,1],b],"near-one quantile is not endpoint"];
(* Arrange an exact LCG draw at 1/2 and two CDFs: one exactly at the
   draw (half-open interval selects b), the other a few ulps above it. *)
boundarySeed=Mod[(2^31-1013904223) PowerMod[1664525,-1,2^32],2^32];
boundaryWeights={1+2^-50,1}; boundaryEdge=First[FiniteCDF[{a,b},boundaryWeights]];
check[NextSeed[boundarySeed]==2^31&&SetPrecision[boundaryEdge,Infinity]>1/2,
  "LCG boundary fixture"];
got=SeededSamples[{a,b},{1,1},boundarySeed,1];
check[sameStored[got[[1,1]],b]&&got[[2]]==2^31,"half-open CDF equality"];
got=SeededSamples[{a,b},boundaryWeights,boundarySeed,1];
check[sameStored[got[[1,1]],a]&&got[[2]]==2^31,"half-open CDF adjacent edge"];
got=MarkovPath[{{1/2,1/2},{0,1}},0,boundarySeed,1];
check[got=={{0,1},2^31},"Markov exact boundary"];
got=MarkovPath[{{boundaryEdge,1-boundaryEdge},{0,1}},0,boundarySeed,1];
check[got=={{0,0},2^31},"Markov adjacent boundary"];
Do[got=FiniteSampleStatistics[v];
  check[near[got[[3]],2]&&near[got[[4]],1],"stored extrema for adjacent samples"],
  {v,{{a,b},{b,a}}}];
check[FiniteQuantile[{a,b},{1,1},N[1+2^-52]]===$Failed&&
  BinomialPMF[1,N[1+2^-52]]===$Failed,"stored probability bounds"];
Print[Length[lines]," shared probability fixtures and additional checks passed"];
