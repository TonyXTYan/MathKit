(* Exact bounded uniform P1 FEM. Canonical rational string outputs. *)
nfInt[x_]:=IntegerQ[x]&&Abs[x]<=1000;
nfVec[x_,lo_,hi_]:=ListQ[x]&&lo<=Length[x]<=hi&&AllTrue[x,nfInt];
nfRat[a_,b_:1]:=ToString[a/b,InputForm];
nfRats[a_,b_]:=nfRat[#,b]&/@a;
nfMean[u_]:=First[u]+Last[u]+If[Length[u]<=2,0,2Total[u[[2;;-2]]]];
nfRes[s_,b_]:=Table[If[i==1,-First[s],If[i==Length[b],Last[s],s[[i-1]]-s[[i]]]]-b[[i]],{i,Length[b]}];
NeumannFem1D[f_,mode_,l_,r_,t_:Null]:=Module[{n,ln,rn,nn,bd,dd,ed,ff,element={},q,b,comp,assembly,s,x=0,w,offset,u,res,strain,work,energy,p,err,delta,cells,tt=Null,ts,te,var,a,bb,tag=Unique[],ck},
 If[!nfVec[f,2,33]||!MemberQ[{"NN","DN","ND"},mode]||!nfInt[l]||!nfInt[r],Return[$Failed]];
 n=Length[f]-1;ln=mode!="DN";rn=mode!="ND";nn=ln&&rn;
 If[t=!=Null,If[!nfVec[t,n+1,n+1]||(!ln&&First[t]!=l)||(!rn&&Last[t]!=r),Return[$Failed]]];
 bd=6n;dd=12n^3;ed=72n^4;ff=ConstantArray[0,n+1];
 Do[a=2f[[i]]+f[[i+1]];bb=f[[i]]+2f[[i+1]];ff[[i]]+=a;ff[[i+1]]+=bb;AppendTo[element,{nfRat[a,bd],nfRat[bb,bd]}],{i,n}];
 q=ConstantArray[0,n+1];If[ln,q[[1]]=bd l];If[rn,q[[-1]]=bd r];b=ff+q;comp=Total[b];
 assembly=<|"mode"->mode,"elementLoads"->element,"stiffnessDiagonal"->Table[ToString[If[i==1||i==n+1,n,2n]],{i,n+1}],"stiffnessOffDiagonal"->ConstantArray[ToString[-n],n],
 "sourceLoads"->nfRats[ff,bd],"boundaryLoads"->nfRats[q,bd],"loads"->nfRats[b,bd],"sourceIntegral"->nfRat[Total[ff],bd],"compatibilityResidual"->If[nn,nfRat[comp,bd],Null],"constantNullspace"->nn|>;
 If[nn&&comp!=0,Return[Join[assembly,<|"compatible"->False,"solution"->Null|>]]];
 ck[z_]:=If[!TrueQ[z],Throw[$Failed,tag]];
 Catch[
 s=ConstantArray[0,n];If[ln,Do[x-=b[[i]];s[[i]]=x,{i,n}],Do[x+=b[[i+1]];s[[i]]=x,{i,n,1,-1}]];
 w=Prepend[Accumulate[s],0];offset=If[nn,-nfMean[w],If[!ln,dd l,dd r-2n Last[w]]];u=2n w+offset;res=nfRes[s,b];
 ck[And@@Table[(!ln&&i==1)||(!rn&&i==n+1)||res[[i]]==0,{i,n+1}]];
 ck[If[nn,nfMean[u]==0,If[!ln,First[u]==dd l,Last[u]==dd r]]];
 strain=n Total[s^2];work=b.u;energy=strain-work;
 p=Append[Table[s[[i]]+2f[[i]]+f[[i+1]],{i,n}],Last[s]-f[[-2]]-2Last[f]];
 ck[And@@Table[p[[i]]-3(f[[i]]+f[[i+1]])==p[[i+1]],{i,n}]];ck[!ln||First[p]==-bd l];ck[!rn||Last[p]==bd r];
 err=Sum[4f[[i]]^2+7f[[i]] f[[i+1]]+4f[[i+1]]^2,{i,n}];delta=Sum[f[[i]]+f[[i+1]],{i,n}];ck[err>=0];
 cells=Table[{nfRat[u[[i]],dd],nfRat[p[[i]],6n^2],nfRat[-f[[i]],2n^2],nfRat[f[[i]]-f[[i+1]],6n^2]},{i,n}];
 If[t=!=Null,ts=6n^2 Differences[t];te=n Total[ts^2]-dd b.t;var=n Total[(ts-s)^2];ck[te-energy==var];
 tt=<|"energy"->nfRat[te,ed],"energyGap"->nfRat[te-energy,ed],"variationEnergy"->nfRat[var,ed],"mean"->nfRat[nfMean[t],2n],"weakResidual"->nfRats[nfRes[ts,b],bd]|>];
 Join[assembly,<|"compatible"->True,"solution"-><|"values"->nfRats[u,dd],"slopes"->nfRats[s,bd],"weakResidual"->nfRats[res,bd],"mean"->nfRat[nfMean[u],2n dd],"strainEnergy"->nfRat[strain,ed],"work"->nfRat[work,ed],"energy"->nfRat[energy,ed],
 "referenceCells"->cells,"referenceDerivatives"->nfRats[p,bd],"referenceMean"->nfRat[nfMean[u]+n delta,2n dd],"meanZeroReferenceShift"->If[nn,nfRat[-delta,24n^3],Null],"derivativeErrorSquared"->nfRat[err,180n^3],"referenceEnergyPrediction"->nfRat[5energy-n err,360n^4],"trial"->tt|>|>],tag]
];
