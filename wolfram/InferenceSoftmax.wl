(* Bounded machine reference. Data only; no model or external service. *)
ClearAll[GaussianMeanLikelihood,GaussianMeanFit,PoissonMeanLikelihood,PoissonMeanFit,
 StableSoftmax,SoftmaxCrossEntropy,DenseLayer,LinearSoftmaxBatch,LinearSoftmaxStep,
 isBound,isInteger,isSum,isObs,isGaussian,isPoisson,isVector,isSoft,isParams,isAffine,isBatch];
(* Rationalize[x,0] only agrees to the input precision; recover the
   binary64 representation itself for cancellation-sensitive reductions. *)
isStored[x_]:=SetPrecision[N[x,MachinePrecision],Infinity];
isBound[x_,lo_,hi_]:=NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[isStored[lo]<=isStored[x]<=isStored[hi]];
isInteger[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
(* Exact rational arithmetic on stored machine inputs before rounding outputs. *)
isSum[xs_]:=N[Total[isStored /@ xs]];
isDot[xs_,ys_,bias_:0,divisor_:1]:=N[(isStored[bias]+(isStored /@ xs).(isStored /@ ys))/isStored[divisor]];
isObs[xs_,poisson_]:=ListQ[xs]&&1<=Length[xs]<=4096&&
 If[poisson,AllTrue[xs,isInteger[#,0,4096]&],AllTrue[xs,isBound[#,-10^6,10^6]&]];
isGaussian[xs_,mu_,sigma_]:=Module[{n=Length[xs],r,s=N[sigma]},
 If[!isObs[xs,False]||!isBound[mu,-10^6,10^6]||!isBound[sigma,10^-6,10^6],Return[$Failed]];
 r=N[xs]-N[mu];
 <|"count"->n,"estimate"->isSum[xs]/n,"logLikelihood"->-n(Log[s]+1/2 Log[2 Pi])-1/2 isSum[(r/s)^2],
 "score"->isDot[Append[xs,mu],Append[ConstantArray[1,n],-n],0,s^2],"fisherInformation"->n/s^2,"standardError"->s/Sqrt[n]|>];
GaussianMeanLikelihood[xs_,mu_,sigma_]:=isGaussian[xs,mu,sigma];
GaussianMeanFit[xs_,sigma_]:=Module[{mu,r,w},
 If[!isObs[xs,False],Return[$Failed]];mu=isSum[xs]/Length[xs];r=isGaussian[xs,mu,sigma];
 If[r===$Failed,Return[$Failed]];w=1.959963984540054 r["standardError"];
 Join[r,<|"confidence95"->{mu-w,mu+w}|>]];
isPoisson[xs_,lam_]:=Module[{n=Length[xs],s,mu=N[lam],fac},
 If[!isObs[xs,True]||!isBound[lam,0,10^6]||(isStored[mu]!=0&&isStored[mu]<isStored[10^-6]),Return[$Failed]];
 s=Total[xs];
 If[isStored[mu]==0,Return[<|"count"->n,"total"->s,"estimate"->N[s/n],"logLikelihood"->If[s==0,0.,Null],
   "score"->Null,"fisherInformation"->Null,"standardError"->Null,"status"->If[s==0,"zero-boundary","impossible-at-zero"]|>]];
 fac=Prepend[Accumulate[Log[N[Range[Max[xs]]]]],0.];
 <|"count"->n,"total"->s,"estimate"->N[s/n],"logLikelihood"->isSum[Table[k Log[mu]-mu-fac[[k+1]],{k,xs}]],
 "score"->isDot[{mu},{-n},s,mu],"fisherInformation"->n/mu,"standardError"->Sqrt[mu/n],"status"->"interior"|>];
PoissonMeanLikelihood[xs_,lam_]:=isPoisson[xs,lam];
PoissonMeanFit[xs_]:=If[isObs[xs,True],isPoisson[xs,Total[xs]/Length[xs]],$Failed];
isVector[v_,lo_,hi_,lim_,len_:Null]:=ListQ[v]&&lo<=Length[v]<=hi&&(len===Null||Length[v]==len)&&AllTrue[v,isBound[#,-lim,lim]&];
isSoft[logits_,label_:Null]:=Module[{z,m,sh,ex,den,ld,p,lp,pred,r,tail,anchor},
 If[!isVector[logits,2,16,10^12],Return[$Failed]];
 z=N[logits];m=Max[isStored /@ z];anchor=FirstPosition[isStored /@ z,m][[1]];m=z[[anchor]];sh=z-m;ex=Map[If[isStored[#] < isStored[-745.2],0.,Exp[#]]&,sh];tail=isSum[Delete[ex,anchor]];den=1+tail;ld=N[Log[1+isStored[tail]]];p=ex/den;lp=sh-ld;pred=anchor-1;
 r=<|"probabilities"->p,"logProbabilities"->lp,"prediction"->pred,"maxLogit"->m,"logNormalizerOffset"->ld|>;
 If[label===Null,Return[r]];
 If[!isInteger[label,0,Length[z]-1],Return[$Failed]];
 Join[r,<|"loss"->-lp[[label+1]],"gradient"->Table[If[i-1==label,-isSum[Delete[p,i]],p[[i]]],{i,Length[p]}]|>]];
StableSoftmax[z_]:=isSoft[z];
SoftmaxCrossEntropy[z_,label_]:=If[isInteger[label,0,15],isSoft[z,label],$Failed];
isParams[w_,b_,min_:1]:=ListQ[w]&&min<=Length[w]<=16&&ListQ[First[w]]&&
 AllTrue[w,isVector[#,1,64,1000,Length[First[w]]]&]&&isVector[b,min,16,1000,Length[w]];
isAffine[w_,b_,x_]:=Table[isDot[w[[i]],x,b[[i]]],{i,Length[w]}];
DenseLayer[w_,b_,x_,activation_:"linear"]:=Module[{pre},
 If[!isParams[w,b]||!isVector[x,1,64,10^6,Length[First[w]]]||!MemberQ[{"linear","relu"},activation],Return[$Failed]];
 pre=isAffine[N[w],N[b],N[x]];
 <|"input"->N[x],"preActivation"->pre,"activation"->If[activation==="relu",Max[0,#]&/@pre,pre]|>];
isBatch[w_,b_,features_,labels_]:=Module[{n,k,d,G,B,loss=0,correct=0,norm=0.,x,y,r},
 If[!isParams[w,b,2]||!ListQ[features]||!(1<=Length[features]<=512)||
 !ListQ[labels]||Length[labels]!=Length[features],Return[$Failed]];
 n=Length[features];k=Length[w];d=Length[First[w]];
 If[!AllTrue[features,isVector[#,1,64,1000,d]&]||!AllTrue[labels,isInteger[#,0,k-1]&],Return[$Failed]];
 G=ConstantArray[0,{k,d}];B=ConstantArray[0,k];
 Do[x=N[features[[i]]];y=labels[[i]];r=isSoft[isAffine[N[w],N[b],x],y];loss+=isStored[r["loss"]];
 correct+=Boole[r["prediction"]==y];norm+=1+isSum[x*x];
 Do[B[[j]]+=isStored[r["gradient"][[j]]];G[[j]]+=isStored[r["gradient"][[j]]](isStored /@ x),{j,k}],{i,n}];
 <|"meanLoss"->N[loss/n],"accuracy"->N[correct/n],"weightGradient"->N[G/n],"biasGradient"->N[B/n],
 "safeRate"->n/norm,"predictionCount"->correct,"count"->n|>];
LinearSoftmaxBatch[w_,b_,features_,labels_]:=isBatch[w,b,features,labels];
LinearSoftmaxStep[w_,b_,features_,labels_,eta_]:=Module[{r=isBatch[w,b,features,labels],ww,bb},
 If[r===$Failed||!isBound[eta,0,r["safeRate"]]||isStored[eta]<=0,Return[$Failed]];
 ww=N[w]-N[eta]r["weightGradient"];bb=N[b]-N[eta]r["biasGradient"];
 If[!isParams[ww,bb,2],Return[$Failed]];
 <|"weights"->ww,"bias"->bb,"before"->r|>];
