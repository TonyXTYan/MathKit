(* Bounded real binary64 reference matching the explicit pivot/reflection conventions.
   Source-only until a Wolfram runtime is available. *)
ClearAll[pfStored,pfGood,pfCheck,pfProd,pfDiv,pfInputQ,pfScale,pfNorm,pfDot,pfDotMass,pfNearCancel,pfCol,pfMat,pfPrepare,pfRank,pfFactorResidual,pfLu,pfQr,pfRhs,pfBack,pfDiagnostics,PivotedLU,PivotedQR,SolvePivotedLU,LeastSquaresQR,BasisProjection];
pfStored[x_] := SetPrecision[x,Infinity];
pfGood[x_] := Head[x]===Real&&MachineNumberQ[x]&&TrueQ[pfStored[x]==0||Abs[pfStored[x]]>=2^-1022];
pfCheck[x_] := If[pfGood[x],If[pfStored[x]==0,0.,x],Throw[$Failed,"pf"]];
pfProd[a_,b_] := Module[{v=pfCheck[a b]},If[pfStored[a]!=0&&pfStored[b]!=0&&pfStored[v]==0,Throw[$Failed,"pf"]];v];
pfDiv[a_,b_] := Module[{v},If[pfStored[b]==0,Throw[$Failed,"pf"]];v=pfCheck[a/b];If[pfStored[a]!=0&&pfStored[v]==0,Throw[$Failed,"pf"]];v];
pfInputQ[x_] := (IntegerQ[x]||Head[x]===Real)&&TrueQ[Abs[pfStored[x]]<=pfStored[1.*^100]&&(pfStored[x]==0||Abs[pfStored[x]]>=pfStored[1.*^-200])];
pfScale[a_] := Module[{v,scale},
 If[!AllTrue[a,pfInputQ],Throw[$Failed,"pf"]];v=N[a,MachinePrecision];v=pfCheck /@ v;
 scale=Max[Abs[pfStored /@ v]];scale=If[scale==0,1.,N[scale,MachinePrecision]];
 v=pfDiv[#,scale]& /@ v;
 If[AnyTrue[v,TrueQ[pfStored[#]!=0&&Abs[pfStored[#]]<pfStored[1.*^-100]]&],Throw[$Failed,"pf"]];{v,scale}];
pfNorm[a_] := Fold[pfCheck[N[Sqrt[pfStored[#1]^2+pfStored[#2]^2],MachinePrecision]]&,0.,a];
pfDot[a_,b_] := Module[{s=0.,c=0.,v,t},
 Do[v=pfProd[a[[i]],b[[i]]];t=pfCheck[s+v];c=pfCheck[c+If[Abs[pfStored[s]]>=Abs[pfStored[v]],(s-t)+v,(v-t)+s]];s=t,{i,Length[a]}];pfCheck[s+c]];
pfDotMass[a_,b_] := Fold[pfCheck[#1+#2]&,0.,MapThread[Abs[pfProd[#1,#2]]&,{a,b}]];
pfNearCancel[v_,mass_,n_] := pfStored[mass]>0&&Abs[pfStored[v]]<=8 Max[1,n] 2^-52 pfStored[mass];
pfCol[A_,j_,start_:1] := A[[start;;,j]];
pfMat[m_,n_,f_] := Table[N[f[i,j],MachinePrecision],{i,m},{j,n}];
pfPrepare[A_,tol_] := Module[{m,n,v,sc,rt,ns},
 If[!ListQ[A]||!TrueQ[1<=Length[A]<=128]||!ListQ[First[A]]||!TrueQ[1<=Length[First[A]]<=128]||!AllTrue[A,ListQ[#]&&Length[#]==Length[First[A]]&],Throw[$Failed,"pf"]];
 m=Length[A];n=Length[First[A]];{v,sc}=pfScale[Flatten[A]];rt=If[tol===Automatic,N[Max[m,n] 2^-52],tol];
 If[!(IntegerQ[rt]||Head[rt]===Real)||!TrueQ[2^-52<=pfStored[rt]<=1/2],Throw[$Failed,"pf"]];rt=pfCheck[N[rt,MachinePrecision]];ns=pfNorm[v];
 {Partition[v,n],m,n,sc,rt,ns,pfProd[rt,ns]}];
pfRank[diag_,threshold_] := Module[{rank=0,amb=False,stopped=False,d,t=pfStored[threshold]},
 Do[d=Abs[pfStored[x]];If[t>0&&t/2<=d<=2t,amb=True];If[d>t,If[stopped,amb=True,rank++],stopped=True],{x,diag}];{rank,amb}];
pfFactorResidual[S_,L_,U_,perm_,column_] := Module[{den=pfNorm[Flatten[S]],r},
 r=Table[pfCheck[If[column,S[[i,perm[[j]]]],S[[perm[[i]],j]]]-pfDot[L[[i]],pfCol[U,j]]],{i,Length[S]},{j,Length[First[S]]}];
 If[pfStored[den]==0,0.,pfDiv[pfNorm[Flatten[r]],den]]];
pfLu[A_,tol_] := Module[{S,m,n,sc,rt,ns,th,L,U,perm,pivots={},parity=1,p,k,f,v,diag,rank,amb,full,maxInitial,maxGrowth},
 {S,m,n,sc,rt,ns,th}=pfPrepare[A,tol];If[m!=n,Throw[$Failed,"pf"]];
 U=S;L=N[IdentityMatrix[n]];perm=Range[n];maxInitial=Max[Abs[pfStored /@ Flatten[S]]];maxGrowth=maxInitial;
 Do[p=k;Do[If[Abs[pfStored[U[[i,k]]]]>Abs[pfStored[U[[p,k]]]],p=i],{i,k+1,n}];AppendTo[pivots,p-1];
 If[p!=k,{U[[p]],U[[k]]}={U[[k]],U[[p]]};{perm[[p]],perm[[k]]}={perm[[k]],perm[[p]]};Do[{L[[p,j]],L[[k,j]]}={L[[k,j]],L[[p,j]]},{j,1,k-1}];parity=-parity];
 If[pfStored[U[[k,k]]]!=0,Do[f=pfDiv[U[[i,k]],U[[k,k]]];L[[i,k]]=f;U[[i,k]]=0.;Do[U[[i,j]]=pfCheck[U[[i,j]]-pfProd[f,U[[k,j]]]];maxGrowth=Max[maxGrowth,Abs[pfStored[U[[i,j]]]]],{j,k+1,n}],{i,k+1,n}]],{k,n}];
 diag=Diagonal[U];{rank,amb}=pfRank[diag,th];full=AllTrue[diag,Abs[pfStored[#]]>pfStored[th]&]&&!amb;
 <|"L"->L,"U"->U,"permutation"->(perm-1),"pivots"->pivots,"parity"->parity,"scale"->sc,"rankTol"->rt,"normScaled"->ns,"threshold"->th,"diagonal"->diag,"ambiguous"->amb,"fullRank"->full,"growthFactor"->If[maxInitial==0,0.,N[maxGrowth/maxInitial,MachinePrecision]],"solveBackwardTolerance"->N[64 n 2^-52],"factorResidual"->pfFactorResidual[S,L,U,perm,False]|>];
pfQr[A_,tol_] := Module[{S,m,n,sc,rt,ns,th,W,kmax,perm,pivots={},refs={},p,best,v,x,sg,u,vn,t,Q,R,diag,rank,amb,gram},
 {S,m,n,sc,rt,ns,th}=pfPrepare[A,tol];kmax=Min[m,n];W=S;perm=Range[n];
 Do[p=k;best=pfNorm[pfCol[W,k,k]];Do[v=pfNorm[pfCol[W,j,k]];If[pfStored[v]>pfStored[best],best=v;p=j],{j,k+1,n}];AppendTo[pivots,p-1];
 If[p!=k,Do[{W[[i,p]],W[[i,k]]}={W[[i,k]],W[[i,p]]},{i,m}];{perm[[p]],perm[[k]]}={perm[[k]],perm[[p]]}];
 If[pfStored[best]==0,AppendTo[refs,{}],
 x=pfCol[W,k,k];sg=If[pfStored[First[x]]>=0,1.,-1.];v=pfDiv[#,best]& /@ x;v[[1]]=pfCheck[v[[1]]+sg];vn=pfNorm[v];u=pfDiv[#,vn]& /@ v;AppendTo[refs,u];
 Do[t=pfProd[2.,pfDot[u,pfCol[W,j,k]]];Do[W[[i,j]]=pfCheck[W[[i,j]]-pfProd[t,u[[i-k+1]]]],{i,k,m}],{j,k+1,n}];
 W[[k,k]]=pfCheck[-sg best];Do[W[[i,k]]=0.,{i,k+1,m}]],{k,kmax}];
 Q=pfMat[m,kmax,Boole[#1==#2]&];
 Do[u=refs[[k]];If[Length[u]>0,Do[t=pfProd[2.,pfDot[u,pfCol[Q,j,k]]];Do[Q[[i,j]]=pfCheck[Q[[i,j]]-pfProd[t,u[[i-k+1]]]],{i,k,m}],{j,kmax}]],{k,kmax,1,-1}];
 R=Take[W,kmax];diag=Table[R[[i,i]],{i,kmax}];{rank,amb}=pfRank[diag,th];
 gram=Table[pfCheck[pfDot[pfCol[Q,i],pfCol[Q,j]]-N[Boole[i==j]]],{i,kmax},{j,kmax}];
 <|"Q"->Q,"R"->R,"permutation"->(perm-1),"pivots"->pivots,"reflectors"->refs,"scale"->sc,"rankTol"->rt,"normScaled"->ns,"threshold"->th,"diagonal"->diag,"rank"->rank,"ambiguous"->amb,
 "factorResidual"->pfFactorResidual[S,Q,R,perm,True],"orthogonalityResidual"->pfNorm[Flatten[gram]]|>];
pfRhs[b_,m_] := If[ListQ[b]&&Length[b]==m,pfScale[b],Throw[$Failed,"pf"]];
pfBack[U_,b_,n_] := Module[{x=ConstantArray[0.,n],risk=False,row,tail,v},Do[row=Drop[U[[i]],i];tail=Drop[x,i];v=pfCheck[b[[i]]-pfDot[row,tail]];risk=risk||pfNearCancel[v,pfCheck[Abs[b[[i]]]+pfDotMass[row,tail]],n];x[[i]]=pfDiv[v,U[[i,i]]],{i,n,1,-1}];{x,risk}];
pfDiagnostics[A_,bs_,bscale_,ascale_,ns_,xs_,Q_,risk_] := Module[{ratio,coef,actual,S,pred,r,rn,bn,xn,den,or,normalizedResidual},
 ratio=pfDiv[bscale,ascale];coef=pfProd[#,ratio]& /@ xs;actual=pfDiv[#,ratio]& /@ coef;
 S=Map[pfDiv[N[#,MachinePrecision],ascale]&,A,{2}];pred=pfDot[#,actual]& /@ S;r=MapThread[pfCheck[#1-#2]&,{bs,pred}];
 rn=pfNorm[r];bn=pfNorm[bs];xn=pfNorm[actual];den=pfCheck[pfProd[ns,xn]+bn];or=If[Q===Null,Null,If[pfStored[bn]==0,0.,pfDiv[pfNorm[Table[pfDot[pfCol[Q,j],r],{j,Length[First[Q]]}]],bn]]];
 normalizedResidual=If[pfStored[den]==0,If[pfStored[rn]==0,0.,Null],pfDiv[rn,den]];
 <|"coefficients"->coef,"cancellationRisk"->risk,"projection"->(pfProd[#,bscale]& /@ pred),"residual"->(pfProd[#,bscale]& /@ r),"residualNormScaled"->rn,
 "relativeResidual"->If[pfStored[bn]==0,If[pfStored[rn]==0,0.,Null],pfDiv[rn,bn]],
 "normalizedResidual"->normalizedResidual,"backwardError"->If[Q===Null,normalizedResidual,Null],"orthogonalityResidual"->or|>];
PivotedLU[A_,tol_:Automatic] := Catch[pfLu[A,tol],"pf"];
PivotedQR[A_,tol_:Automatic] := Catch[pfQr[A,tol],"pf"];
SolvePivotedLU[A_,b_,tol_:Automatic] := Catch[Module[{f=pfLu[A,tol],bs,sc,v,risk=False,row,head,b0,x,br,d},
 If[!f["fullRank"],Throw[$Failed,"pf"]];{bs,sc}=pfRhs[b,Length[A]];v=ConstantArray[0.,Length[A]];
 Do[row=Take[f["L"][[i]],i-1];head=Take[v,i-1];b0=bs[[f["permutation"][[i]]+1]];v[[i]]=pfCheck[b0-pfDot[row,head]];risk=risk||pfNearCancel[v[[i]],pfCheck[Abs[b0]+pfDotMass[row,head]],Length[v]],{i,Length[v]}];
 {x,br}=pfBack[f["U"],v,Length[v]];d=pfDiagnostics[A,bs,sc,f["scale"],f["normScaled"],x,Null,risk||br];If[d["backwardError"]===Null||pfStored[d["backwardError"]]>pfStored[f["solveBackwardTolerance"]],Throw[$Failed,"pf"]];Join[d,<|"factor"->f|>]],"pf"];
LeastSquaresQR[A_,b_,tol_:Automatic] := Catch[Module[{f=pfQr[A,tol],m,n,bs,sc,y,mass,risk,v,br,x},
 m=Length[A];n=Length[First[A]];If[m<n||f["rank"]!=n||f["ambiguous"],Throw[$Failed,"pf"]];
 {bs,sc}=pfRhs[b,m];y=Table[pfDot[pfCol[f["Q"],j],bs],{j,n}];mass=Table[pfDotMass[pfCol[f["Q"],j],bs],{j,n}];risk=Or@@MapThread[pfNearCancel[#1,#2,m]&,{y,mass}];
 If[risk&&pfStored[pfNorm[y]]<=8 m 2^-52 pfStored[pfNorm[bs]],Throw[$Failed,"pf"]];
 {v,br}=pfBack[f["R"],y,n];x=ConstantArray[0.,n];Do[x[[f["permutation"][[j]]+1]]=v[[j]],{j,n}];
 Join[pfDiagnostics[A,bs,sc,f["scale"],f["normScaled"],x,f["Q"],risk||br],<|"factor"->f|>]],"pf"];
BasisProjection[A_,b_,tol_:Automatic] := LeastSquaresQR[A,b,tol];
