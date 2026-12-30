Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","InferenceSoftmax.wl"}]];
parseInt[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[StringDelete[s,StartOfString~~"+"]]];
number[s_]:=Module[{parts,e=0,x,sg=1,p,frac=0},
 If[s==="-",Return[Null]];
 If[!StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],Return[$Failed]];
 parts=StringSplit[ToLowerCase[s],"e"];x=First[parts];
 If[Length[parts]==2,e=parseInt[parts[[2]]]];
 If[StringStartsQ[x,"-"],sg=-1;x=StringDrop[x,1],If[StringStartsQ[x,"+"],x=StringDrop[x,1]]];
 p=StringSplit[x,"."];If[Length[p]==2,frac=StringLength[p[[2]]]];
 N[sg FromDigits[StringJoin[p]]10^(e-frac)]];
vals[s_]:=number/@StringSplit[s,","];
mat[s_]:=vals/@StringSplit[s,":"];
getlines[p_]:=StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],p}],"Text"],"\n"];
errors=0;
close[a_,b_]:=If[b===Null,If[a=!=Null,errors++],If[!NumberQ[a]||!TrueQ[Abs[a-b]<=2 10^-10 Max[1,Abs[b]]],errors++]];
compare[a_,b_]:=If[Length[a]!=Length[b],errors++,MapThread[close,{a,b}]];
Do[
 {k,a,w}=StringSplit[line,"\t"];args=StringSplit[a,";"];e=StringSplit[w,";"];
 Which[
  MemberQ[{"gauss","gaussfit"},k],
   x=vals[args[[1]]];v=vals[args[[2]]];
   r=If[k==="gauss",GaussianMeanLikelihood[x,Sequence@@v],GaussianMeanFit[x,First[v]]];
   If[r===$Failed,errors++,
    q=Lookup[r,{"count","estimate","logLikelihood","score","fisherInformation","standardError"}];
    If[k==="gaussfit",q=Join[q,r["confidence95"]]];
    z=vals[w];Do[If[i==4&&k==="gaussfit",
      If[Abs[q[[i]]]>Max[2 10^-10,8 $MachineEpsilon Max[1,Max[Abs[x]]] Length[x]/First[v]^2],errors++],
      close[q[[i]],z[[i]]]],{i,Length[z]}]],
  MemberQ[{"poisson","poissonfit"},k],
   x=Round[vals[args[[1]]]];
   r=If[k==="poisson",PoissonMeanLikelihood[x,First[vals[args[[2]]]]],PoissonMeanFit[x]];
   If[r===$Failed,errors++,compare[Lookup[r,{"count","total","estimate","logLikelihood","score","fisherInformation","standardError"}],vals[e[[1]]]];
    If[r["status"]=!=e[[2]],errors++]],
  k==="soft",r=SoftmaxCrossEntropy[vals[args[[1]]],parseInt[args[[2]]]];
   If[r===$Failed,errors++,compare[r["probabilities"],vals[e[[1]]]];compare[r["logProbabilities"],vals[e[[2]]]];
    compare[Lookup[r,{"prediction","loss","maxLogit","logNormalizerOffset"}],vals[e[[3]]]];compare[r["gradient"],vals[e[[4]]]]],
  k==="dense",r=DenseLayer[mat[args[[1]]],vals[args[[2]]],vals[args[[3]]],args[[4]]];
   If[r===$Failed,errors++,compare[r["preActivation"],vals[e[[1]]]];compare[r["activation"],vals[e[[2]]]]],
  k==="batch",
   ww=mat[args[[1]]];bb=vals[args[[2]]];xx=mat[args[[3]]];yy=Round[vals[args[[4]]]];eta=number[args[[5]]];
   r=LinearSoftmaxStep[ww,bb,xx,yy,eta];
   If[r===$Failed,errors++,q=r["before"];compare[Lookup[q,{"meanLoss","accuracy","safeRate"}],vals[e[[1]]]];
    compare[Flatten[q["weightGradient"]],Flatten[mat[e[[2]]]]];compare[q["biasGradient"],vals[e[[3]]]];
    compare[Flatten[r["weights"]],Flatten[mat[e[[4]]]]];compare[r["bias"],vals[e[[5]]]]],
  True,errors++],
 {line,getlines["inference-softmax.tsv"]}];
train={};held={};
Do[{sp,y,x}=StringSplit[l,"\t"];If[sp==="train",AppendTo[train,{parseInt[y],vals[x]}],AppendTo[held,{parseInt[y],vals[x]}]],{l,getlines["synthetic-digits.tsv"]}];
If[Intersection[train[[All,2]],held[[All,2]]]=!={},errors++];
{meta,losses,refW,refB,pred,hpred}=getlines["synthetic-digits-reference.txt"];
{steps,eta,acc,ha,loss,hl}=vals[meta];steps=Round[steps];
ww=ConstantArray[0.,{10,35}];bb=ConstantArray[0.,10];prev=Infinity;actual={};
Do[
 r=LinearSoftmaxStep[ww,bb,train[[All,2]],train[[All,1]],eta];
 If[r===$Failed,errors++;Break[]];
 q=r["before"]["meanLoss"];If[q>prev+10^-12,errors++];prev=q;If[MemberQ[{0,59,119,179},i],AppendTo[actual,q]];
 ww=r["weights"];bb=r["bias"],{i,0,steps-1}];
r=LinearSoftmaxBatch[ww,bb,train[[All,2]],train[[All,1]]];hr=LinearSoftmaxBatch[ww,bb,held[[All,2]],held[[All,1]]];
If[r===$Failed||hr===$Failed,errors++,AppendTo[actual,r["meanLoss"]];compare[actual,vals[losses]];
 compare[Flatten[ww],Flatten[mat[refW]]];compare[bb,vals[refB]];
 compare[{r["accuracy"],hr["accuracy"],r["meanLoss"],hr["meanLoss"]},{acc,ha,loss,hl}];
 compare[(StableSoftmax[DenseLayer[ww,bb,#]["activation"]]["prediction"])&/@train[[All,2]],vals[pred]];
 compare[(StableSoftmax[DenseLayer[ww,bb,#]["activation"]]["prediction"])&/@held[[All,2]],vals[hpred]]];
If[GaussianMeanLikelihood[{},0,1]=!=$Failed||PoissonMeanFit[{-1}]=!=$Failed||
 LinearSoftmaxStep[{{0},{0}},{0,0},{{1}},{0},1]=!=$Failed,errors++];
(* Exact binary64 reconstruction, including machine 1/3 rather than exact 1/3. *)
If[isStored[1./3]=!=6004799503160661/18014398509481984||
 isStored[1/3]=!=6004799503160661/18014398509481984||
 isStored[0]=!=0||isStored[-4096]=!=-4096||
 isStored[1+2.^-27]=!=134217729/134217728||isStored[1-2.^-27]=!=134217727/134217728,
 errors++];
If[isStored[1+2.^-27] isStored[1-2.^-27]-1=!=-2^-54,errors++];
(* Strict relative checks, no broad absolute tolerance that could hide these regressions. *)
strict[a_,b_]:=If[!TrueQ[isStored[a]!=0&&Abs[isStored[a]/isStored[b]-1]<3 10^-14],errors++];
Do[r=GaussianMeanLikelihood[x,0,10^-6];strict[r["estimate"],N[10^-12/3]];strict[r["score"],1],
 {x,Permutations[{10.^6,10.^-12,-10.^6}]}];
strict[GaussianMeanLikelihood[{10.^6,-10.^6},10.^-12,10.^-6]["score"],-2];
strict[PoissonMeanLikelihood[{1,0,0},N[1/3]]["score"],1.6653345369377348*^-16];
strict[DenseLayer[{{1000,1,-1000}},{0},{10.^6,10.^-8,10.^6}]["preActivation"][[1]],10.^-8];
r=DenseLayer[{{1+2.^-27,1},{0,0}},{0,0},{1-2.^-27,-1}];
If[isStored[r["preActivation"][[1]]]!=-2^-54||StableSoftmax[r["activation"]]["prediction"]!=1,errors++];
strict[DenseLayer[{{1,1}},{1},{10.^-12,-1}]["activation"][[1]],10.^-12];
Do[r=LinearSoftmaxBatch[{{0},{0}},{0,0},List /@ x,{0,0,0}];
 strict[r["weightGradient"][[1,1]],-1.6666666666666667*^-14];strict[r["weightGradient"][[2,1]],1.6666666666666667*^-14],
 {x,Permutations[{1000.,10.^-13,-1000.}]}];
Do[{gap,ref}=pair;r=SoftmaxCrossEntropy[If[label==0,{0,-gap},{-gap,0}],label];
 strict[r["loss"],ref];strict[r["gradient"][[label+1]],-ref];strict[r["gradient"][[2-label]],ref],
 {pair,{{40,4.248354255291589*^-18},{100,3.720075976020836*^-44},{700,9.85967654375977*^-305}}},{label,0,1}];
If[errors>0,Print[errors," failed"];Exit[1],Print["inference and synthetic classifier fixtures passed"];Exit[0]];
