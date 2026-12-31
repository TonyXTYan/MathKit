(* Finite probability, deterministic reference sampling and row-stochastic chains. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"Implicit.wl"}]];
BeginPackage["MathKit`FiniteProbability`"];
FinitePMF::usage="FinitePMF[s,w] normalises weights on strictly increasing support.";
FiniteCDF::usage="FiniteCDF[s,w] returns cumulative probabilities on the support.";
FiniteCDFAt::usage="FiniteCDFAt[s,w,x] evaluates the finite CDF.";
FiniteQuantile::usage="FiniteQuantile[s,w,u] evaluates the finite quantile.";
FiniteMoments::usage="FiniteMoments[s,w] returns {mean,population variance}.";
FiniteSampleStatistics::usage="FiniteSampleStatistics[x] returns {count,mean,sample variance,standard error}.";
NextSeed::usage="NextSeed[seed] gives the next 32-bit teaching reference LCG state.";
SeededSamples::usage="SeededSamples[s,w,seed,n] returns {samples,final seed}.";
BinomialPMF::usage="BinomialPMF[n,p] returns {support,probabilities}.";
MarkovStep::usage="MarkovStep[P,p] performs one row-stochastic transition.";
MarkovPropagate::usage="MarkovPropagate[P,p,n] performs n transitions.";
MarkovPath::usage="MarkovPath[P,start,seed,n] returns {zero-based states,final seed}, including start.";
ClassifyMarkov::usage="ClassifyMarkov[P] returns {irreducible,period,aperiodic}.";
FiniteStationaryDistribution::usage="FiniteStationaryDistribution[P] solves irreducible chains.";
FiniteHittingTimes::usage="FiniteHittingTimes[P,target] returns expected first hitting times of zero-based target; Null means infinite.";
Begin["`Private`"];
maxSupport=4096;maxStates=128;maxDraws=1000000;rngMod=2^32;tol=10^-12;
require[q_]:=If[!TrueQ[q],Throw[$Failed,probabilityFailure]];
realQ[x_]:=NumberQ[N[x]]&&TrueQ[Im[N[x]]==0];
finite[x_]:=(require[realQ[x]];N[x]);
vector[a_,limit_:4096]:=(require[ListQ[a]&&1<=Length[a]<=limit];finite /@ a);
count[n_,maxn_:1000000]:=(require[IntegerQ[n]&&0<=n<=maxn];n);
(* Wolfram numerical comparisons may regard distinct adjacent machine values
   as equal. Use their stored representations for discrete ordering, retaining
   the original numbers for the numerical arithmetic. Exact inputs are unchanged. *)
asStored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
storedLess[a_,b_]:=TrueQ[asStored[a]<asStored[b]];
storedGreater[a_,b_]:=TrueQ[asStored[a]>asStored[b]];
storedAtLeast[a_,b_]:=TrueQ[asStored[a]>=asStored[b]];
storedEqual[a_,b_]:=TrueQ[asStored[a]==asStored[b]];
storedPositive[x_]:=storedGreater[x,0];
storedMin[a_,b_]:=If[storedLess[b,a],b,a];
storedMax[a_,b_]:=If[storedGreater[b,a],b,a];
storedExtrema[a_]:=Fold[{storedMin[#1[[1]],#2],storedMax[#1[[2]],#2]}&,
  {First[a],First[a]},Rest[a]];
checkedSum[a_]:=Module[{s=0.,c=0.,y,t},
  Do[y=finite[x-c];t=finite[s+y];c=finite[(t-s)-y];s=t,{x,a}];s];
normalize[w_]:=Module[{a=vector[w],scale,z,p,stored,total},
  scale=Last[storedExtrema[a]];require[storedPositive[scale]&&AllTrue[w,storedAtLeast[#,0]&]];
  stored=asStored /@ a;total=Total[stored];
  (* Check precise stored magnitudes before machine division can flush or round tiny mass. *)
  require[!(Or@@MapThread[(TrueQ[asStored[#1]>0]&&TrueQ[#2<asStored[$MinMachineNumber] total])&,{w,stored}])];
  z=a/scale;p=z/checkedSum[z];
  require[!(Or@@MapThread[(asStored[#1]<asStored[$MinMachineNumber]&&asStored[#2]>0)&,{p,a}])];p];
cumulative[p_]:=Module[{s=0.,c=0.,prev=0.,last,y,t},
  last=Last[Select[Range[Length[p]],storedPositive[p[[#]]]&]];
  Table[If[i>=last,prev=1.,If[storedPositive[p[[i]]],
    y=p[[i]]-c;t=s+y;c=(t-s)-y;s=t;prev=storedMax[prev,storedMin[1.,s]]]];prev,{i,Length[p]}]];
pmf[s_,w_]:=Module[{x=vector[s],p=normalize[w]},
  require[Length[x]==Length[p]&&(And@@MapThread[storedLess,{Most[x],Rest[x]}])];{x,p}];
FinitePMF[s_,w_]:=Catch[Last[pmf[s,w]],probabilityFailure];
FiniteCDF[s_,w_]:=Catch[cumulative[Last[pmf[s,w]]],probabilityFailure];
FiniteCDFAt[s_,w_,x_]:=Catch[Module[{xs,p,t=finite[x],indices},{xs,p}=pmf[s,w];
  indices=Select[Range[Length[xs]],storedGreater[xs[[#]],t]&];
  If[Length[indices]==0,1.,If[First[indices]==1,0.,cumulative[p][[First[indices]-1]]]]],probabilityFailure];
FiniteQuantile[s_,w_,u_]:=Catch[Module[{xs,p,t=finite[u],edges},{xs,p}=pmf[s,w];
  require[TrueQ[0<=asStored[t]<=1]&&TrueQ[0<=asStored[u]<=1]];
  If[storedEqual[t,0],xs[[First[Select[Range[Length[p]],storedPositive[p[[#]]]&]]]],
    If[storedEqual[t,1],xs[[Last[Select[Range[Length[p]],storedPositive[p[[#]]]&]]]],
      edges=cumulative[p];xs[[First[Select[Range[Length[p]],storedAtLeast[edges[[#]],t]&]]]]]]],probabilityFailure];
midpoint[lo_,hi_]:=If[TrueQ[Abs[asStored[hi]-asStored[lo]]<=asStored[$MaxMachineNumber]],
  finite[lo+(hi-lo)/2],finite[lo/2+hi/2]];
checkedVariance[v_,spread_]:=(require[!spread||storedAtLeast[v,$MinMachineNumber]];v);
FiniteMoments[s_,w_]:=Catch[Module[{xs,p,support,lo,hi,origin,d,m,v},{xs,p}=pmf[s,w];
  support=Pick[xs,storedPositive /@ p,True];lo=First[support];hi=Last[support];origin=midpoint[lo,hi];
  d=MapThread[If[storedEqual[#2,0],0.,finite[#1-origin]]&,{xs,p}];m=checkedSum[d p];
  v=checkedVariance[checkedSum[MapThread[If[storedEqual[#2,0],0.,finite[(Sqrt[#2] finite[#1-m])^2]]&,{d,p}]],
    !storedEqual[lo,hi]];{checkedSum[xs p],v}],probabilityFailure];
FiniteSampleStatistics[values_]:=Catch[Module[{a=vector[values,maxDraws],lo,hi,origin,d,m,mean,n,v,scale},
  n=Length[a];{lo,hi}=storedExtrema[a];origin=midpoint[lo,hi];
  d=finite /@ (a-origin);m=checkedSum[d/n];mean=finite[origin+m];
  If[n==1,Return[{n,mean,Null,Null}]];scale=1/Sqrt[n-1.];
  v=checkedVariance[checkedSum[finite[(scale finite[#-m])^2]& /@ d],!storedEqual[lo,hi]];
  {n,mean,v,Sqrt[v]/Sqrt[n]}],probabilityFailure];
nextSeed[s_]:=Mod[1664525 count[s,rngMod-1]+1013904223,rngMod];
NextSeed[s_]:=Catch[nextSeed[s],probabilityFailure];
sampleIndex[edges_,u_]:=Module[{lo=1,hi=Length[edges]+1,m},
  While[lo<hi,m=Quotient[lo+hi,2];If[storedGreater[edges[[m]],u],hi=m,lo=m+1]];lo];
SeededSamples[s_,w_,seed_,n_]:=Catch[Module[{xs,p,edges,z=count[seed,rngMod-1],nn=count[n],values},
  {xs,p}=pmf[s,w];edges=asStored /@ cumulative[p];
  values=Table[z=nextSeed[z];xs[[sampleIndex[edges,z/rngMod]]],{nn}];{values,z}],probabilityFailure];
BinomialPMF[n_,p_]:=Catch[Module[{nn=count[n,512],q=finite[p],support,w,mode},
  require[TrueQ[0<=asStored[q]<=1]&&TrueQ[0<=asStored[p]<=1]];
  If[nn>0,require[!(asStored[q]==0&&TrueQ[asStored[p]>0])&&
    !(asStored[q]==1&&TrueQ[asStored[p]<1])]];
  support=Range[0,nn];w=ConstantArray[0.,nn+1];
  If[storedEqual[q,0]||storedEqual[q,1],w[[If[storedEqual[q,0],1,nn+1]]]=1.;Return[{support,w}]];
  mode=Min[nn,Floor[(nn+1)q]];w[[mode+1]]=1.;
  Do[w[[i]]=finite[w[[i+1]](i/(nn-i+1))((1-q)/q)],{i,mode,1,-1}];
  Do[w[[i+2]]=finite[w[[i+1]]((nn-i)/(i+1))(q/(1-q))],{i,mode,nn-1}];
  require[AllTrue[w,storedPositive]];{support,normalize[w]}],probabilityFailure];
probability[a_,n_]:=Module[{x=vector[a,maxStates]},
  require[Length[x]==n&&AllTrue[x,TrueQ[0<=asStored[#]<=1]&]&&Abs[checkedSum[x]-1]<=tol];normalize[x]];
matrix[P_]:=(require[ListQ[P]&&1<=Length[P]<=maxStates];probability[#,Length[P]]& /@ P);
step[P_,p_]:=normalize[Table[checkedSum[p P[[All,j]]],{j,Length[p]}]];
MarkovStep[P_,p_]:=Catch[Module[{m=matrix[P]},step[m,probability[p,Length[m]]]],probabilityFailure];
MarkovPropagate[P_,p_,n_]:=Catch[Module[{m=matrix[P],v,nn=count[n,10000]},
  v=probability[p,Length[m]];require[nn Length[m]^2<=20000000];Do[v=step[m,v],{nn}];v],probabilityFailure];
MarkovPath[P_,start_,seed_,n_]:=Catch[Module[{m=matrix[P],s,z=count[seed,rngMod-1],nn=count[n],edges,states},
  s=count[start,Length[m]-1]+1;edges=(asStored /@ cumulative[#])& /@ m;
  states=Prepend[Table[z=nextSeed[z];s=sampleIndex[edges[[s]],z/rngMod];s-1,{nn}],start];{states,z}],probabilityFailure];
distances[P_,start_,reverse_:False]:=Module[{d=ConstantArray[-1,Length[P]],queue={start},i=1,u},
  d[[start]]=0;
  While[i<=Length[queue],u=queue[[i]];i++;
    Do[If[d[[v]]<0&&If[reverse,P[[v,u]],P[[u,v]]]>0,d[[v]]=d[[u]]+1;AppendTo[queue,v]],{v,Length[P]}]];d];
classify[P_]:=Module[{d=distances[P,1],period=0},
  If[MemberQ[d,-1]||MemberQ[distances[P,1,True],-1],Return[{False,Null,Null}]];
  Do[If[P[[i,j]]>0,period=GCD[period,Abs[d[[i]]+1-d[[j]]]]],{i,Length[P]},{j,Length[P]}];
  {True,period,period==1}];
ClassifyMarkov[P_]:=Catch[classify[matrix[P]],probabilityFailure];
offDiagonal[P_,i_]:=checkedSum[Delete[P[[i]],i]];
FiniteStationaryDistribution[P_]:=Catch[Module[{m=matrix[P],n,a,b,raw,p},
  n=Length[m];require[First[classify[m]]];
  a=Table[If[i==j,-offDiagonal[m,i],m[[j,i]]],{i,n},{j,n}];a[[n]]=ConstantArray[1.,n];
  b=ConstantArray[0.,n];b[[n]]=1.;raw=MathKit`Implicit`SolveLinear[a,b];
  require[ListQ[raw]&&Min[raw]>0&&Max[raw]<=1+tol];p=normalize[raw];
  require[Max[Abs[step[m,p]-p]]<=10^-10];p],probabilityFailure];
FiniteHittingTimes[P_,target_]:=Catch[Module[{m=matrix[P],n,t,bad,changed=True,good,out,a,h,terms},
  n=Length[m];t=count[target,n-1]+1;bad=(#<0& /@ distances[m,t,True]);
  While[changed,changed=False;Do[
    If[i!=t&&!bad[[i]]&&(Or@@MapThread[(#1>0&&#2)&,{m[[i]],bad}]),bad[[i]]=True;changed=True],{i,n}]];
  good=Select[Range[n],#!=t&&!bad[[#]]&];out=ConstantArray[Null,n];out[[t]]=0.;
  If[Length[good]==0,Return[out]];
  a=Table[If[i==j,offDiagonal[m,i],-m[[i,j]]],{i,good},{j,good}];
  h=MathKit`Implicit`SolveLinear[a,ConstantArray[1.,Length[good]]];
  require[ListQ[h]&&Min[h]>=1-tol];
  Do[out[[good[[k]]]]=Max[1.,h[[k]]],{k,Length[good]}];
  Do[terms=Table[If[m[[i,j]]==0||i==j,0.,finite[m[[i,j]] finite[out[[i]]-out[[j]]]]],{j,n}];
    require[Abs[checkedSum[terms]-1]<=10^-8 Max[1.,checkedSum[Abs[terms]]]],{i,good}];out],probabilityFailure];
End[];
EndPackage[];
