(* Bounded finite-channel and SECDED source reference. Wolfram runtime unavailable. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"InformationTail.wl"}]];
ClearAll[finiteChannelInformation,binaryChannelCapacityGrid,secdedEncode,secdedDecode,fcNeed,fcInt,fcVec,fcChannel,fcEvaluate,fcStored,fcSum,fcBit,fcParity,fcSyndrome];
fcNeed[q_]:=If[!TrueQ[q],Throw[$Failed,"finiteChannel"]];
fcInt[x_,lo_,hi_]:=(fcNeed[IntegerQ[x]&&lo<=x<=hi];x);
fcVec[x_,n_:Null]:=(fcNeed[ListQ[x]&&1<=Length[x]<=8&&(n===Null||Length[x]==n)];fcInt[#,0,1000]& /@ x);
fcChannel[W_]:=Module[{rows,n,d},fcNeed[ListQ[W]&&1<=Length[W]<=8];rows=fcVec /@ W;n=Length[First[rows]];d=Total[First[rows]];fcNeed[1<=d<=1000&&AllTrue[rows,Length[#]==n&&Total[#]==d&]];{rows,n,d}];
fcStored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
fcSum[x_]:=N[Total[fcStored /@ x],MachinePrecision];
fcEvaluate[w_,C_]:=Module[{rows=C[[1]],n=C[[2]],d=C[[3]],p,P,joint,out,infos,ds,h,mi,raw,upper,cross},
 p=fcVec[w,Length[rows]];P=fcInt[Total[p],1,1000];joint=MapThread[#1 #2&,{p,rows}];out=Total[joint];infos=finiteInformationMetrics[#,out]& /@ rows;fcNeed[AllTrue[infos,AssociationQ]];
 ds=Lookup[infos,"klDivergence"];h=fcSum[MapThread[N[#1 fcStored[#2]/P]&,{p,Lookup[infos,"entropy"]}]];
 mi=fcSum[Table[If[p[[i]]==0,0.,N[p[[i]] fcStored[ds[[i]]]/P]],{i,Length[p]}]];
 raw=If[MemberQ[ds,Null],Null,Max[fcStored /@ ds]];cross=raw=!=Null&&raw<fcStored[mi];upper=If[raw===Null,Null,N[Max[raw,fcStored[mi]]]];
 <|"priorTicks"->p,"priorTotal"->P,"channelTotal"->d,"jointTicks"->joint,"jointTotal"->P d,"outputTicks"->out,
 "inputEntropy"->finiteInformationMetrics[p,p]["entropy"],"outputEntropy"->finiteInformationMetrics[out,out]["entropy"],"conditionalEntropy"->h,"mutualInformation"->mi,
 "rowDivergences"->ds,"lowerBound"->mi,"upperBound"->upper,"dualGap"->If[upper===Null,Null,N[fcStored[upper]-fcStored[mi]]],"roundoffCrossing"->cross|>];
finiteChannelInformation[p_,W_]:=Catch[fcEvaluate[p,fcChannel[W]],"finiteChannel"];
binaryChannelCapacityGrid[W_,grid0_:1000]:=Catch[Module[{C=fcChannel[W],grid=fcInt[grid0,2,1000],lo=-1.,hi=Infinity,lp=Null,up=Null,cross=False,p,r},
 fcNeed[Length[C[[1]]]==2];
 Do[p={grid-k,k};r=fcEvaluate[p,C];If[fcStored[r["lowerBound"]]>fcStored[lo],lo=r["lowerBound"];lp=p];
 If[r["upperBound"]=!=Null&&fcStored[r["upperBound"]]<fcStored[hi],hi=r["upperBound"];up=p];cross=cross||r["roundoffCrossing"],{k,0,grid}];
 cross=cross||fcStored[hi]<fcStored[lo];hi=N[Max[fcStored[lo],fcStored[hi]]];<|"grid"->grid,"examined"->grid+1,"lowerBound"->lo,"upperBound"->hi,"dualGap"->N[fcStored[hi]-fcStored[lo]],"lowerPriorTicks"->lp,"upperPriorTicks"->up,"roundoffCrossing"->cross|>],"finiteChannel"];
fcBit[w_,i_]:=BitAnd[BitShiftRight[w,i],1];
fcParity[w_]:=Mod[Total[Table[fcBit[w,i],{i,0,7}]],2];
fcSyndrome[w_]:=Fold[BitXor,0,Select[Range[7],fcBit[w,#-1]==1&]];
secdedEncode[data_]:=Catch[Module[{d=fcInt[data,0,15],w,s,positions={3,5,6,7}},
 w=Total[Table[BitShiftLeft[fcBit[d,i-1],positions[[i]]-1],{i,4}]];s=fcSyndrome[w];Do[If[BitAnd[s,j]!=0,w=BitOr[w,BitShiftLeft[1,j-1]]],{j,{1,2,4}}];BitOr[w,BitShiftLeft[fcParity[w],7]]],"finiteChannel"];
secdedDecode[word_]:=Catch[Module[{w=fcInt[word,0,255],s,p,pos,v,positions={3,5,6,7}},s=fcSyndrome[w];p=fcParity[w];
 If[s!=0&&p==0,Return[<|"status"->"detectedDouble","syndrome"->s,"overallParity"->p,"corrected"->Null,"correctedPosition"->Null,"data"->Null|>]];
 pos=If[p==1,If[s==0,8,s],Null];v=If[pos===Null,w,BitXor[w,BitShiftLeft[1,pos-1]]];
 <|"status"->If[p==1,"correctedSingle","clean"],"syndrome"->s,"overallParity"->p,"corrected"->v,"correctedPosition"->pos,
 "data"->Total[Table[BitShiftLeft[fcBit[v,positions[[i]]-1],i-1],{i,4}]]|>],"finiteChannel"];
