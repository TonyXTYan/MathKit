Get[FileNameJoin[{DirectoryName[$InputFileName],"RandomMatrices.wl"}]];
leInt[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
leRat[x_]:=ToString[x,InputForm];
MatrixExpTaylor[a_,p_,q_,m_]:=Module[{n,b,M,d,power,poly,den=1},
 If[!ListQ[a]||!Between[Length[a],{1,4}]||!AllTrue[a,ListQ[#]&&Length[#]==Length[a]&&AllTrue[#,leInt[#,-16,16]&]&]||!leInt[p,-16,16]||!MemberQ[{1,2,4,8,16},q]||!leInt[m,0,12],Return[$Failed]];
 n=Length[a];b=p a;M=Max[Total[Abs[#]]&/@b];If[2M>q,Return[$Failed]];
 d=q^m m!;power=IdentityMatrix[n];poly=d power;
 Do[power=power.b;den*=q j;poly+=Quotient[d,den] power,{j,m}];
 <|"matrix"->Map[leRat,poly/d,{2}],"argumentNormInfinity"->leRat[M/q],"tailBound"->leRat[M^(m+1)(m+2)/(q^m (m+1)! (q(m+2)-M))],"degree"->m|>];
(* Exact stored binary rational product/sum, then one machine conversion.
   Same conservative tiny-product domain; no Wolfram iteration runtime claim. *)
leDot[a_,b_,ea_,eb_,tag_]:=Module[{products,exact,v},
 products=MapThread[Times,{rmStored/@Append[a,ea],rmStored/@Append[b,eb]}];
 If[AnyTrue[products,#!=0&&Abs[#]<2^-800&],Throw[$Failed,tag]];
 exact=Total[products];v=N[exact,MachinePrecision];
 If[!rmFinite[v]||(exact!=0&&rmStored[v]==0),Throw[$Failed,tag]];v];
leScale[x_]:=Module[{a=rmStored[x],e,s},If[a==0,Return[1.]];
 e=IntegerLength[Numerator[a],2]-IntegerLength[Denominator[a],2];s=2^e;
 If[s>a,s=s/2];If[a>=2s,s=2s];N[s,MachinePrecision]];
SymmetricLanczos[a_,start_,k_]:=Module[{tag=Unique[],A,n,v,s0,sc,scale,S,Q,AQ={},betas={},w,aq,cc,beta=0.,threshold=0.,stop="iteration-limit",m,H,x,y,asym=0.,defect=0.,oo,tol,e,ritz,Y,QY,rorth,residual,rnorm,values,near,dp,matvec,orth},
 If[!ListQ[a]||!Between[Length[a],{1,32}]||!leInt[k,1,Min[8,Length[a]]]||!AllTrue[a,ListQ[#]&&Length[#]==Length[a]&&AllTrue[#,spValid]&]||!ListQ[start]||Length[start]!=Length[a]||!AllTrue[start,spValid],Return[$Failed]];
 A=N[a,MachinePrecision];n=Length[A];If[Map[rmStored,A,{2}]=!=Transpose[Map[rmStored,A,{2}]],Return[$Failed]];
 v=N[start,MachinePrecision];scale=leScale[Max[Abs[Flatten[A]]]];s0=Max[Abs[v]];If[rmStored[s0]==0,Return[$Failed]];sc=leScale[s0];S=A/scale;v=v/sc;
 If[AnyTrue[MapThread[List,{Flatten[A],Flatten[S]}],rmStored[#[[1]]]!=0&&Abs[rmStored[#[[2]]]]<rmStored[1.*^-100]&]||AnyTrue[MapThread[List,{start,v}],rmStored[#[[1]]]!=0&&Abs[rmStored[#[[2]]]]<rmStored[1.*^-100]&],Return[$Failed]];
 dp[x_,y_]:=leDot[x,y,0.,0.,tag];
 matvec[vv_]:=dp[#,vv]&/@S;
 orth[rows_]:=spNorm[Table[dp[rows[[i]],rows[[j]]]-Boole[i==j],{i,Length[rows]},{j,Length[rows]}]];
 Q={v/spNorm[v]};
 Catch[
 Do[aq=matvec[Q[[j]]];AppendTo[AQ,aq];w=aq;
 Do[cc=dp[qq,w];w=MapThread[leDot[{#1},{1.},-cc,#2,tag]&,{w,qq}],{pass,2},{qq,Q}];
 beta=spNorm[w];threshold=64 n $MachineEpsilon Max[1.,spNorm[aq]];
 If[!rmFinite[beta],Throw[$Failed,tag]];
 If[rmStored[beta]==0,stop="computed-zero-residual";Break[]];
 If[rmStored[beta]<=rmStored[threshold],stop="near-breakdown";Break[]];
 If[j==k,Break[]];AppendTo[betas,beta];AppendTo[Q,w/beta],{j,k}];
 m=Length[Q];H=ConstantArray[0.,{m,m}];
 Do[x=dp[Q[[i]],AQ[[j]]];y=dp[Q[[j]],AQ[[i]]];asym=Max[asym,Abs[x-y]];H[[i,j]]=x;H[[j,i]]=x;If[j>i+1,defect=Max[defect,Abs[x]]],{i,m},{j,i,m}];
 oo=orth[Q];tol=128 n m $MachineEpsilon;If[!rmFinite[oo]||rmStored[oo]>rmStored[tol]||rmStored[asym]>rmStored[tol],Throw[$Failed,tag]];
 e=SymmetricEigen[H];If[e===$Failed,Throw[$Failed,tag]];ritz=e["values"];Y=e["vectors"];
 QY=Table[dp[Q[[All,i]],Y[[All,j]]],{j,m},{i,n}];rorth=orth[QY];If[!rmFinite[rorth]||rmStored[rorth]>rmStored[tol],Throw[$Failed,tag]];
 residual=Table[spNorm[Table[leDot[S[[i]],QY[[j]],-ritz[[j]],QY[[j,i]],tag],{i,n}]],{j,m}];
 rnorm=spNorm/@QY;values=ritz scale;near=residual/rnorm;
 If[!AllTrue[Join[values,near],rmFinite]||AnyTrue[MapThread[List,{ritz,values}],rmStored[#[[1]]]!=0&&Abs[rmStored[#[[2]]]]<2^-1022&],Throw[$Failed,tag]];
 <|"scale"->scale,"basisDimension"->m,"basis"->Transpose[Q],"projected"->H,"betas"->betas,"terminalBeta"->beta,"breakdownThreshold"->threshold,"stopReason"->stop,"basisOrthogonality"->oo,"projectedAsymmetry"->asym,"tridiagonalDefect"->defect,
 "values"->values,"valuesScaled"->ritz,"ritzVectors"->Transpose[QY],"ritzOrthogonality"->rorth,"ritzVectorNorms"->rnorm,"residualNormsScaled"->residual,"spectralNeighborhoodScaled"->near|>,tag]];
