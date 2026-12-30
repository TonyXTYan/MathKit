(* Integer weights and exact code trees. High precision/exact rational numerical
   reference path; not a machine implementation or runtime-verified claim. *)
ClearAll[finiteInformationMetrics,huffmanCodebookExact,huffmanEncodeExact,huffmanDecodeExact,bernoulliCgfReference,binomialTailRateReference,itInt,itWeights,itKL,itTree,itWalk,itMachine,itLog];
itInt[x_,l_,u_]:=If[IntegerQ[x]&&l<=x<=u,x,Throw[$Failed,"infoTail"]];
itWeights[v_]:=Module[{w},If[!ListQ[v]||!(1<=Length[v]<=128),Throw[$Failed,"infoTail"]];w=itInt[#,0,10^6]&/@v;If[Total[w]==0,Throw[$Failed,"infoTail"]];w];
itMachine[x_]:=Module[{v=N[x,420]},If[Abs[v]<2^-1075,0.,N[v,MachinePrecision]]];
itLog[x_]:=If[x==0,Null,itMachine[Log[x]]];
itKL[p_,q_]:=Module[{P=Total[p],Q=Total[q]},If[AnyTrue[Transpose[{p,q}],#[[1]]>0&&#[[2]]==0&],Return[Null]];
  Total[MapThread[If[#1==0,0,#1/P Log[(#1 Q)/(#2 P)]]&,{p,q}]]];
finiteInformationMetrics[prior_,other_]:=Catch[Module[{p=itWeights[prior],q=itWeights[other],P,Q,h,d,c},
  If[Length[p]!=Length[q],Throw[$Failed,"infoTail"]];P=Total[p];Q=Total[q];
  h=-Total[If[#==0,0,#/P Log[#/P]]&/@p];d=itKL[p,q];
  c=If[d===Null,Null,-Total[MapThread[If[#1==0,0,#1/P Log[#2/Q]]&,{p,q}]]];
  <|"entropy"->itMachine[h],"crossEntropy"->If[c===Null,Null,itMachine[c]],"klDivergence"->If[d===Null,Null,itMachine[d]],"supportMismatch"->(d===Null)|>],"infoTail"];
itTree[w_]:=Module[{f,a,b},f=Select[Table[{w[[i]],i-1,i-1},{i,Length[w]}],First[#]>0&];
  While[Length[f]>1,f=SortBy[f,{#[[1]],#[[2]]}&];a=f[[1]];b=f[[2]];f=Append[Drop[f,2],{a[[1]]+b[[1]],Min[a[[2]],b[[2]]],{a[[3]],b[[3]]}}]];First[f]];
itWalk[node_Integer,p_]:={{node,If[p=="","0",p]}};
itWalk[node_List,p_]:=Join[itWalk[node[[1]],p<>"0"],itWalk[node[[2]],p<>"1"]];
huffmanCodebookExact[input_]:=Catch[Module[{w=itWeights[input],root,codes,cost,total,g},
  root=itTree[w];total=root[[1]];codes=ConstantArray[Null,Length[w]];
  Do[codes[[r[[1]]+1]]=r[[2]],{r,itWalk[root[[3]],""]}];
  cost=Total[MapThread[If[#2===Null,0,#1 StringLength[#2]]&,{w,codes}]];g=GCD[cost,total];
  <|"codes"->codes,"weightedBits"->cost,"totalWeight"->total,"averageBits"->{cost/g,total/g}|>],"infoTail"];
huffmanEncodeExact[input_,symbols_]:=Catch[Module[{c=huffmanCodebookExact[input],parts,b},
  If[c===$Failed||!ListQ[symbols]||Length[symbols]>4096,Throw[$Failed,"infoTail"]];c=c["codes"];
  parts=Table[c[[itInt[s,0,Length[c]-1]+1]],{s,symbols}];If[MemberQ[parts,Null],Throw[$Failed,"infoTail"]];
  b=StringJoin[parts];If[StringLength[b]>65536,Throw[$Failed,"infoTail"]];b],"infoTail"];
huffmanDecodeExact[input_,bits_]:=Catch[Module[{root=itTree[itWeights[input]][[3]],node,out={},chars,atRoot=True},
  If[!StringQ[bits]||StringLength[bits]>65536||!StringMatchQ[bits,("0"|"1")...],Throw[$Failed,"infoTail"]];
  chars=Characters[bits];If[IntegerQ[root],If[MemberQ[chars,"1"]||Length[chars]>4096,Throw[$Failed,"infoTail"]];Return[ConstantArray[root,Length[chars]]]];
  node=root;Do[node=node[[If[b=="0",1,2]]];atRoot=False;
    If[IntegerQ[node],AppendTo[out,node];If[Length[out]>4096,Throw[$Failed,"infoTail"]];node=root;atRoot=True],{b,chars}];
  If[!atRoot,Throw[$Failed,"infoTail"]];out],"infoTail"];
bernoulliCgfReference[pp_,theta_]:=Catch[Module[{p=itInt[pp,0,10^6]/10^6,t,m,q,r,s,v},
  If[!(IntegerQ[theta]||Head[theta]===Rational||Head[theta]===Real),Throw[$Failed,"infoTail"]];
  t=If[Head[theta]===Real,SetPrecision[theta,Infinity],theta];If[Abs[t]>1000,Throw[$Failed,"infoTail"]];
  If[p==0,Return[<|"cgf"->0.,"tiltedMean"->0.,"tiltedVariance"->0.|>]];
  If[p==1,Return[<|"cgf"->itMachine[t],"tiltedMean"->1.,"tiltedVariance"->0.|>]];
  m=N[1-p+p Exp[t],420];q=N[p Exp[t]/m,420];r=N[(1-p)/m,420];v=q*r;
  <|"cgf"->itMachine[Log[m]],"tiltedMean"->itMachine[q],"tiltedVariance"->itMachine[v]|>],"infoTail"];
binomialTailRateReference[nn_,kk_,pp_]:=Catch[Module[{n=itInt[nn,1,4096],k,p,a,b,r,l},
  k=itInt[kk,0,n+1];p=itInt[pp,0,10^6];
  If[k==0||p==10^6&&k<=n,Return[<|"tail"->1.,"logTail"->0.,"complement"->0.,"logComplement"->Null,"rate"->0.,"chernoffBound"->1.,"logChernoff"->0.|>]];
  If[k>n||p==0,Return[<|"tail"->0.,"logTail"->Null,"complement"->1.,"logComplement"->0.,"rate"->Null,"chernoffBound"->0.,"logChernoff"->Null|>]];
  (* exact rational sum on the selected side; other side exact complement *)
  If[k*10^6>n*p,a=Sum[Binomial[n,j] p^j (10^6-p)^(n-j),{j,k,n}]/(10^6)^n;b=1-a;
    r=itKL[{k,n-k},{p,10^6-p}],
    b=Sum[Binomial[n,j] p^j (10^6-p)^(n-j),{j,0,k-1}]/(10^6)^n;a=1-b;r=0];
  l=-n*r;<|"tail"->itMachine[a],"logTail"->itLog[a],"complement"->itMachine[b],"logComplement"->itLog[b],"rate"->itMachine[r],"chernoffBound"->itMachine[Exp[l]],"logChernoff"->itMachine[l]|>],"infoTail"];
