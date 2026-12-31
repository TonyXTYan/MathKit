Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","EuclideanFBP.wl"}]];
decimal[s_]:=Module[{r=s,neg=False,parts,p,mant,m,fr,exp=0},
 If[!StringMatchQ[r,RegularExpression["-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],Abort[]];
 If[StringStartsQ[r,"-"],neg=True;r=StringDrop[r,1]];
 parts=StringSplit[ToLowerCase[r],"e"];mant=First[parts];
 If[Length[parts]==2,p=Last[parts];exp=If[StringStartsQ[p,"-"],-FromDigits[StringDrop[p,1]],FromDigits[If[StringStartsQ[p,"+"],StringDrop[p,1],p]]]];
 fr=StringSplit[mant,"."];m=FromDigits[StringJoin[fr]];
 N[If[neg,-1,1] m 10^(exp-If[Length[fr]==2,StringLength[Last[fr]],0]),MachinePrecision]];
vals[s_]:=decimal/@StringSplit[s,","];
cmp[a_,b_,indicator_:Infinity]:=Length[a]===Length[b]&&(And@@MapThread[Function[{x,y},TrueQ[Abs[x-y]<=2.*^-12 Max[Abs[b]]]&&TrueQ[Abs[x-y]<=indicator]],{a,b}]);
check[line_]:=Module[{f=StringSplit[line,"|"],v,rows},
 Switch[f[[1]],"d",v=DiskParallelSinogram[vals/@StringSplit[f[[6]],";"],Round[decimal[f[[2]]]],Round[decimal[f[[3]]]],decimal[f[[4]]],decimal[f[[5]]]];
 If[FailureQ[v],False,cmp[Flatten[v["projections"]],vals[f[[7]]]]],
 "f",v=RampFilteredProjection[vals[f[[2]]],decimal[f[[3]]],f[[4]],Round[decimal[f[[5]]]]];
 If[FailureQ[v],False,cmp[v["filtered"],vals[f[[6]]],v["roundoffIndicator"]]&&cmp[v["frequencyWeights"],vals[f[[7]]]]],
 "b",rows=Partition[vals[f[[10]]],Round[decimal[f[[2]]]]];v=ParallelFilteredBackprojection[rows,decimal[f[[4]]],Round[decimal[f[[5]]]],decimal[f[[6]]],decimal[f[[7]]],f[[8]],Round[decimal[f[[9]]]]];
 If[FailureQ[v],False,cmp[Flatten[v["filteredProjections"]],vals[f[[11]]]]&&cmp[Flatten[v["image"]],vals[f[[12]]],v["roundoffIndicator"]]],_,False]];
rows=StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","euclidean-fbp.tsv"}],"Text"],"\n"];
report=TestReport[Join[Map[VerificationTest[check[#],True]&,rows],{
 VerificationTest[DiskParallelSinogram[{{0,0,.125,1}},8,3,1]["nearTangentCount"],6],
 VerificationTest[FailureQ[RampFilteredProjection[ConstantArray[1.*^-101,8],1]],True],
 VerificationTest[FailureQ[ParallelFilteredBackprojection[ConstantArray[0.,{2,8}],1,128,1]],True],
 VerificationTest[RampFilteredProjection[{1,0,0,0,0,0,0,0},1,"hann",2]["frequencyWeights"][[9]],0.]
}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
