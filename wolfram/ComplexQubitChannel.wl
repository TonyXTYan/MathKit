(* Bounded exact Gaussian-integer qubit channel. Parent #121 real implementation reused. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"ExactTensors.wl"}]];
cqInt[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
cqPairQ[x_]:=ListQ[x]&&Length[x]==2&&AllTrue[x,cqInt[#,-5,5]&];
cqMatrixQ[x_,lo_,hi_]:=ListQ[x]&&Length[x]==2&&ListQ[First[x]]&&lo<=Length[First[x]]<=hi&&AllTrue[x,ListQ[#]&&Length[#]==Length[First[x]]&&AllTrue[#,cqPairQ]&];
cqComplex[x_]:=x[[1]]+I x[[2]];
cqRead[x_]:=Map[cqComplex,x,{2}];
cqPair[x_]:={Re[x],Im[x]};
cqPairs[x_]:=Map[cqPair,x,{2}];
cqRat[x_]:=ToString[x,InputForm];
cqRealQ[x_]:=AllTrue[Flatten[x],Im[#]==0&];
cqFidelity[a_,t_,b_,u_]:=Module[{den=t u,tr=Tr[a.b],da=Det[a],db=Det[b],rad,one,zero},
 rad=da db;
 If[!TrueQ[Im[tr]==0&&da>=0&&db>=0&&0<=tr<=den&&(den-tr)^2>=4rad],Return[$Failed]];
 one=(den-tr)^2==4rad;zero=tr==0&&rad==0;
 <|"overlap"->cqRat[tr/den],"determinantProduct"->cqRat[rad/den^2],"squaredFidelity"->If[one,1.,If[zero,0.,N[tr/den+2 Sqrt[rad]/den]]],"exactZero"->zero,"exactOne"->one|>
];
QubitChannelExact[factor_,ks_,scale_,other_:Null]:=Module[{a,b,k,complete,columns,choi,ptr,tag=Unique[],ck,state,first,second,fid},
 If[!cqMatrixQ[factor,1,4]||!(other===Null||cqMatrixQ[other,1,4])||!cqInt[scale,1,400]||!ListQ[ks]||!(1<=Length[ks]<=4)||!AllTrue[ks,cqMatrixQ[#,2,2]&],Return[$Failed]];
 a=cqRead[factor];b=If[other===Null,Null,cqRead[other]];k=cqRead/@ks;
 complete=Total[(ConjugateTranspose[#].#&)/@k];
 If[complete=!=scale IdentityMatrix[2],Return[$Failed]];
 columns=Flatten[Transpose[#]]&/@k;
 choi=Total[Outer[Times,#,Conjugate[#]]&/@columns];
 ptr=Table[Sum[choi[[2(i-1)+o,2(j-1)+o]],{o,1,2}],{i,1,2},{j,1,2}];
 ck[x_]:=If[!TrueQ[x],Throw[$Failed,tag]];
 Catch[
 ck[ptr===Conjugate[complete]&&Tr[choi]==2scale];
 state[x_]:=Module[{g,t,f,h,u,action,parity=Null,p,rec},
  g=x.ConjugateTranspose[x];t=Tr[g];ck[t>0&&Det[g]>=0];
  f=(#.x&)/@k;h=Total[(#.ConjugateTranspose[#]&)/@f];u=scale t;
  action=Table[Sum[g[[i,j]] choi[[2(i-1)+o,2(j-1)+p]],{i,1,2},{j,1,2}],{o,1,2},{p,1,2}];
  ck[h===action&&Tr[h]==u&&Det[h]>=0];
  If[AllTrue[k,cqRealQ]&&cqRealQ[x],p=ExactRealKrausChannel[Re[x],Re[k],scale];ck[p=!=$Failed&&p["denominator"]==u&&p["out"]===Re[h]&&p["completeness"]===Re[complete]&&p["factors"]===Re[f]];parity=True];
  rec=<|"inputNumerator"->cqPairs[g],"inputDenominator"->t,"krausFactors"->(cqPairs/@f),"outputNumerator"->cqPairs[h],"outputDenominator"->u,"choiActionNumerator"->cqPairs[action],"realParentParity"->parity|>;
  {rec,g,t,h,u}
 ];
 first=state[a];second=If[b===Null,Null,state[b]];
 fid=If[second===Null,Null,<|"input"->cqFidelity[first[[2]],first[[3]],second[[2]],second[[3]]],"output"->cqFidelity[first[[4]],first[[5]],second[[4]],second[[5]]]|>];
 ck[fid===Null||FreeQ[fid,$Failed]];
 <|"completeness"->cqPairs[complete],"choiColumns"->Map[cqPair,columns,{2}],"choiNumerator"->cqPairs[choi],"choiDenominator"->scale,"choiTraceOutNumerator"->cqPairs[ptr],"first"->First[first],"second"->If[second===Null,Null,First[second]],"fidelity"->fid|>,tag]
];
