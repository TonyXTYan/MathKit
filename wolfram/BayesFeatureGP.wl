(* Exact rational reference: every reduced operation checked within interoperable range. *)
ClearAll[finiteBayesExact,betaBinomialExact,exactSpdConditioningSolve,exactFeatureGaussian,bgInt,bgVector,bgRows,bgF,bgAdd,bgSub,bgMul,bgDiv,bgDot,bgMass,bgFactor,bgSolve,bgOut,bgGram];
bgInt[x_,l_,u_]:=If[IntegerQ[x]&&l<=x<=u,x,Throw[$Failed,"bayesGP"]];
bgVector[v_,n_,l_,u_]:=If[ListQ[v]&&Length[v]==n,bgInt[#,l,u]&/@v,Throw[$Failed,"bayesGP"]];
bgRows[a_,m_,d_,l_,u_]:=If[ListQ[a]&&1<=Length[a]<=m,bgVector[#,d,l,u]&/@a,Throw[$Failed,"bayesGP"]];
bgF[n_,d_:1]:=Module[{r},If[d==0,Throw[$Failed,"bayesGP"]];r=n/d;
  If[Abs[Numerator[r]]>9007199254740991||Denominator[r]>9007199254740991,Throw[$Failed,"bayesGP"]];r];
bgAdd[x_,y_]:=bgF[x+y];bgSub[x_,y_]:=bgF[x-y];bgMul[x_,y_]:=bgF[x*y];bgDiv[x_,y_]:=bgF[x,y];
bgOut[x_List]:=bgOut/@x;bgOut[x_]:={Numerator[x],Denominator[x]};
bgDot[x_,y_]:=Fold[bgAdd,0,MapThread[bgMul,{x,y}]];
bgMass[a_,b_,n_,k_]:=bgF[Binomial[a+k-1,k] Binomial[b+n-k-1,n-k],Binomial[a+b+n-1,n]];
finiteBayesExact[prior_,likelihood_]:=Catch[Module[{n,p,l,P,u,Z},
  If[!ListQ[prior]||!(1<=Length[prior]<=128),Throw[$Failed,"bayesGP"]];n=Length[prior];p=bgVector[prior,n,0,10000];l=bgVector[likelihood,n,0,10000];P=Total[p];
  If[P==0,Throw[$Failed,"bayesGP"]];u=p*l;Z=Total[u];
  <|"evidence"->bgOut[bgF[Z,P*10000]],"prior"->bgOut[bgF[#,P]&/@p],"posterior"->If[Z==0,Null,bgOut[bgF[#,Z]&/@u]]|>],"bayesGP"];
betaBinomialExact[aa_,bb_,nn_,kk_,ff_]:=Catch[Module[{a=bgInt[aa,1,16],b=bgInt[bb,1,16],n=bgInt[nn,0,16],k,future,ap,bp,t},
  k=bgInt[kk,0,n];future=bgInt[ff,0,16];ap=a+k;bp=b+n-k;t=ap+bp;
  <|"posterior"->{ap,bp},"countEvidence"->bgOut[bgMass[a,b,n,k]],"mean"->bgOut[bgF[ap,t]],"variance"->bgOut[bgF[ap bp,t^2(t+1)]],"predictive"->bgOut[Table[bgMass[ap,bp,future,j],{j,0,future}]]|>],"bayesGP"];
bgFactor[H_]:=Module[{n=Length[H],L,diag={},d,v,z},L=ConstantArray[0,{n,n}];
  Do[d=H[[j,j]];Do[d=bgSub[d,bgMul[bgMul[L[[j,k]],L[[j,k]]],diag[[k]]]],{k,j-1}];
     If[d<=0,Throw[$Failed,"bayesGP"]];AppendTo[diag,d];L[[j,j]]=1;
     Do[v=H[[i,j]];Do[v=bgSub[v,bgMul[bgMul[L[[i,k]],L[[j,k]]],diag[[k]]]],{k,j-1}];L[[i,j]]=bgDiv[v,d],{i,j+1,n}],{j,n}];
  Do[z=0;Do[z=bgAdd[z,bgMul[bgMul[L[[i,k]],diag[[k]]],L[[j,k]]]],{k,n}];If[z!=H[[i,j]],Throw[$Failed,"bayesGP"]],{i,n},{j,n}];{L,diag}];
bgSolve[H_,L_,d_,b_]:=Module[{n=Length[b],y={},z={},x,v,r},x=ConstantArray[0,n];
  Do[v=b[[i]];Do[v=bgSub[v,bgMul[L[[i,k]],y[[k]]]],{k,i-1}];AppendTo[y,v];AppendTo[z,bgDiv[v,d[[i]]]],{i,n}];
  Do[v=z[[i]];Do[v=bgSub[v,bgMul[L[[k,i]],x[[k]]]],{k,i+1,n}];x[[i]]=v,{i,n,1,-1}];
  r=MapThread[bgSub[bgDot[#1,x],#2]&,{H,b}];If[!AllTrue[r,#==0&],Throw[$Failed,"bayesGP"]];{x,r}];
exactSpdConditioningSolve[a_,bb_]:=Catch[Module[{n,H,b,L,d,s,r},If[!ListQ[a],Throw[$Failed,"bayesGP"]];n=Length[a];H=bgRows[a,6,n,-4096,4096];b=bgVector[bb,n,-4096,4096];
  If[H=!=Transpose[H],Throw[$Failed,"bayesGP"]];{L,d}=bgFactor[H];{s,r}=bgSolve[H,L,d,b];<|"L"->bgOut[L],"diagonal"->bgOut[d],"solution"->bgOut[s],"residual"->bgOut[r]|>],"bayesGP"];
bgGram[X_,Y_]:=X.Transpose[Y];
exactFeatureGaussian[train_,test_,observations_,nn_]:=Catch[Module[{p,X,U,y,noise,K,C,T,H,L,d,alpha,r,sol,mean,cov,beta,check,ov},
  If[!ListQ[train]||Length[train]==0||!ListQ[First[train]]||!(1<=Length[First[train]]<=4),Throw[$Failed,"bayesGP"]];
  p=Length[First[train]];X=bgRows[train,6,p,-8,8];U=bgRows[test,6,p,-8,8];y=bgVector[observations,Length[X],-64,64];noise=bgInt[nn,1,64];
  K=bgGram[X,X];C=bgGram[U,X];T=bgGram[U,U];H=K+noise IdentityMatrix[Length[X]];
  {L,d}=bgFactor[H];{alpha,r}=bgSolve[H,L,d,y];sol=bgSolve[H,L,d,#]&/@C;
  mean=bgDot[#,alpha]&/@C;cov=Table[bgSub[T[[i,j]],bgDot[C[[i]],sol[[j,1]]]],{i,Length[U]},{j,Length[U]}];
  If[cov=!=Transpose[cov]||AnyTrue[Diagonal[cov],#<0&],Throw[$Failed,"bayesGP"]];
  beta=bgDot[#,alpha]&/@Transpose[X];check=bgDot[#,beta]&/@U;If[check=!=mean,Throw[$Failed,"bayesGP"]];
  ov=bgAdd[#,noise]&/@Diagonal[cov];
  <|"kernelTrain"->K,"kernelCross"->C,"kernelTest"->T,"system"->H,"L"->bgOut[L],"diagonal"->bgOut[d],"alpha"->bgOut[alpha],"linearWeights"->bgOut[beta],"posteriorMean"->bgOut[mean],"posteriorCovariance"->bgOut[cov],"observationVariance"->bgOut[ov],"residual"->bgOut[r],"crossResiduals"->bgOut[sol[[All,2]]]|>],"bayesGP"];
