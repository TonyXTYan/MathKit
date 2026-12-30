(* Finite Gaussian ensembles; eigenspectrum via vendor Eigenvalues, not a Jacobi port. *)
ClearAll[rmShape, rmFinite, rmStored, EnsembleNormals, EnsembleMatrix, SpectralHistogram, EnsembleSpectrum];
rmStored[x_] := SetPrecision[x, Infinity];
rmFinite[x_] := NumberQ[x] && TrueQ[Im[x] == 0] && !MatchQ[x, _Complex] && TrueQ[Abs[rmStored[x]] <= rmStored[1.7976931348623157*^308]];
rmShape[k_, n_, m_] := If[MemberQ[{"goe", "gue", "wishart"}, k] && IntegerQ[n] && IntegerQ[m] && 1 <= n <= 16 && 1 <= m <= 32 && (k === "wishart" || m == n), Switch[k, "goe", n (n+1)/2, "gue", n^2, "wishart", n m], $Failed];
EnsembleNormals[k_, n_, m_, seed_] := Module[{count=rmShape[k,n,m], s=seed, u, a={}, r,p},
 If[count===$Failed || !IntegerQ[s] || !TrueQ[0<=s<2^32], Return[$Failed]];
 u[] := (s=Mod[1664525 s+1013904223,2^32]; N[(s+1/2)/2^32]);
 While[Length[a]<count, r=Sqrt[-2 Log[u[]]]; p=2. Pi u[]; AppendTo[a,r Cos[p]]; If[Length[a]<count,AppendTo[a,r Sin[p]]]];
 a];
EnsembleMatrix[k_, n_, m_, z_] := Module[{count=rmShape[k,n,m], re,im,p=1,scale,zz,v},
 If[count===$Failed || !ListQ[z] || Length[z]!=count || !AllTrue[z,rmFinite[#] && TrueQ[Abs[rmStored[#]]<=10^6] && (rmStored[#]==0 || TrueQ[Abs[rmStored[#]]>=rmStored[1.*^-70]])&], Return[$Failed]];
 zz=N[z,MachinePrecision]; re=ConstantArray[0.,{n,n}]; im=re;
 Do[If[k==="wishart", v=Sum[zz[[(i-1)m+h]] zz[[(j-1)m+h]]/m,{h,m}]; re[[i,j]]=re[[j,i]]=v,
 scale=If[k==="goe",If[i==j,Sqrt[2./n],1./Sqrt[n]],If[i==j,1./Sqrt[n],1./Sqrt[2 n]]];
 re[[i,j]]=re[[j,i]]=zz[[p]] scale;p++;
 If[k==="gue" && i!=j,im[[i,j]]=zz[[p]] scale;im[[j,i]]=-im[[i,j]];p++]],{i,n},{j,i,n}];
 {re,im}];
SpectralHistogram[vals_,edges_] := Module[{v,e,counts,below=0,above=0,i},
 If[!ListQ[vals] || Length[vals]>16 || !AllTrue[vals,rmFinite] || !ListQ[edges] || !TrueQ[2<=Length[edges]<=129] || !AllTrue[edges,rmFinite],Return[$Failed]];
 v=rmStored /@ N[vals,MachinePrecision]; e=rmStored /@ N[edges,MachinePrecision]; If[!AllTrue[Differences[e],TrueQ[#>0]&],Return[$Failed]];
 counts=ConstantArray[0,Length[e]-1];
 Do[If[x<First[e],below++,If[x>Last[e],above++,i=1;While[i<Length[counts]&&x>=e[[i+1]],i++];counts[[i]]++]],{x,v}];
 <|"counts"->counts,"below"->below,"above"->above|>];
EnsembleSpectrum[k_,n_,m_,z_,edges_] := Module[{mat=EnsembleMatrix[k,n,m,z],re,im,values,h,scale},
 If[mat===$Failed,Return[$Failed]]; {re,im}=mat; scale=Max[Abs[Flatten[Join[re,im]]]];
 values=If[rmStored[scale]==0,ConstantArray[0.,n],Sort[Re[Eigenvalues[(re+I im)/scale]]] scale];
 h=SpectralHistogram[values,edges]; If[h===$Failed,Return[$Failed]];
 Join[<|"values"->values,"spacings"->Differences[values],"moment1"->Tr[re]/n,"moment2"->Total[Flatten[re^2+im^2]]/n|>,h]];

(* Public bounded spectral references. Retain the vendor scaled eigensystem path. *)
ClearAll[spValid,spMatrix,spDot,spNorm,spBoundary,RealEigen2,SymmetricEigen,SpectralProjector,SymmetricResolvent];
spValid[v_] := rmFinite[v] && TrueQ[-rmStored[1.*^100]<=rmStored[v]<=rmStored[1.*^100]] && (rmStored[v]==0 || TrueQ[Abs[rmStored[v]]>=rmStored[1.*^-200]]);
spMatrix[a_,limit_:32] := Module[{A,n,scale},If[!ListQ[a]||!TrueQ[1<=Length[a]<=limit]||!AllTrue[a,ListQ[#]&&Length[#]==Length[a]&&AllTrue[#,spValid]&],Return[$Failed]];
 A=N[a,MachinePrecision];scale=Max[Abs[Flatten[A]]];If[rmStored[scale]==0,scale=1.];
 If[AnyTrue[Flatten[A],rmStored[#]!=0&&TrueQ[Abs[rmStored[#/scale]]<rmStored[1.*^-100]]&],Return[$Failed]];{A,scale}];
spDot[a_,b_] := Module[{s=0.,c=0.,p,t},Do[p=a[[i]] b[[i]];t=s+p;c+=If[Abs[s]>=Abs[p],(s-t)+p,(p-t)+s];s=t,{i,Length[a]}];s+c];
spNorm[v_] := Module[{m=Max[0.,Abs[Flatten[v]]]},If[rmStored[m]==0,0.,m Sqrt[Total[(Flatten[v]/m)^2]]]];
RealEigen2[a_] := Module[{p=spMatrix[a,2],A,scale,aa,b,c,d,x,y,z,w,h,m,center,exact,delta,roots,kind,r,large,det,u,v,unresolved},
 If[p===$Failed||Length[a]!=2,Return[$Failed]];{A,scale}=p;{aa,b,c,d}=Flatten[A];{x,y,z,w}=Flatten[A]/scale;center=aa/2+d/2;h=(aa/2-d/2)/scale;m=center/scale;
 exact=AllTrue[Flatten[A],IntegerQ[rmStored[#]]&&Abs[rmStored[#]]<=2^24&];
 delta=If[exact,((aa-d)^2+4 b c)/4/scale/scale,h h+y z];
 unresolved[]:=<|"kind"->"unresolved","values"->Null,"discriminantScaled"->delta|>;
 Which[
 rmStored[b]==0||rmStored[c]==0,roots=({#,0.}& /@ SortBy[{aa,d},rmStored]);kind=If[rmStored[aa]!=rmStored[d],"real",If[rmStored[b]==0&&rmStored[c]==0,"scalar","defective"]],
 !exact&&TrueQ[Abs[rmStored[delta]]<=rmStored[64 $MachineEpsilon (h h+Abs[y z])]],Return[unresolved[]],
 rmStored[delta]==0,roots={{center,0.},{center,0.}};kind="defective",
 rmStored[delta]<0,roots={{center,-Sqrt[-delta] scale},{center,Sqrt[-delta] scale}};kind="complex",
 True,r=Sqrt[delta];large=m+If[rmStored[m]<0,-r,r];det=If[exact,(aa d-b c)/scale/scale,x w-y z];
 If[!exact&&TrueQ[Abs[rmStored[det]]<=rmStored[64 $MachineEpsilon (Abs[x w]+Abs[y z])]],Return[unresolved[]]];
 u=large scale;v=det/large scale;If[rmStored[u]==rmStored[v],Return[unresolved[]]];roots=({#,0.}& /@ SortBy[{u,v},rmStored]);kind="real"];
 If[!AllTrue[Flatten[roots],rmFinite],Return[unresolved[]]];<|"kind"->kind,"values"->roots,"discriminantScaled"->delta|>];
SymmetricEigen[a_] := Module[{p=spMatrix[a],A,scale,n,S,ls,rows,ids,Q,residuals,orth},
 If[p===$Failed,Return[$Failed]];{A,scale}=p;n=Length[A];If[(Map[rmStored,A,{2}])=!=Transpose[Map[rmStored,A,{2}]],Return[$Failed]];
 S=A/scale;{ls,rows}=If[AllTrue[Flatten[S],rmStored[#]==0&],{ConstantArray[0.,n],N[IdentityMatrix[n]]},Eigensystem[S]];
 ids=Ordering[rmStored /@ ls];ls=ls[[ids]];rows=rows[[ids]];Q=Transpose[rows];
 If[!AllTrue[Flatten[Join[{ls},rows]],rmFinite],Return[$Failed]];
 residuals=Table[spNorm[Table[spDot[S[[i]],rows[[j]]]-ls[[j]] rows[[j,i]],{i,n}]],{j,n}];
 orth=spNorm[Table[spDot[rows[[i]],rows[[j]]]-Boole[i==j],{i,n},{j,n}]];
 If[!TrueQ[rmStored[spNorm[residuals]]<=rmStored[64 n $MachineEpsilon]&&rmStored[orth]<=rmStored[64 n $MachineEpsilon]],Return[$Failed]];
 <|"values"->ls scale,"vectors"->Q,"scale"->scale,"sweeps"->Null,"residualsScaled"->residuals,"orthogonalityResidual"->orth|>];
spBoundary[v_,scale_] := Module[{z},If[!spValid[v],Return[$Failed]];z=N[v,MachinePrecision]/scale;
 If[!rmFinite[z]||(rmStored[v]!=0&&TrueQ[Abs[rmStored[z]]<rmStored[1.*^-100]]),$Failed,z]];
SpectralProjector[a_,lo_,hi_] := Module[{e=SymmetricEigen[a],n,l,h,ls,margin,ids,other,gap,sensitivity,Q,P},
 If[e===$Failed,Return[$Failed]];n=Length[a];l=spBoundary[lo,e["scale"]];h=spBoundary[hi,e["scale"]];If[l===$Failed||h===$Failed,Return[$Failed]];
 ls=e["values"]/e["scale"];margin=64 n $MachineEpsilon;
 If[!TrueQ[rmStored[l]<rmStored[h]]||AnyTrue[ls,TrueQ[Min[Abs[rmStored[#-l]],Abs[rmStored[#-h]]]<=rmStored[margin]]&],Return[$Failed]];
 ids=Select[Range[n],TrueQ[rmStored[l]<rmStored[ls[[#]]]<rmStored[h]]&];Q=e["vectors"];
 other=Complement[Range[n],ids];gap=If[ids==={}||other==={},Null,Min[Flatten[Table[Abs[ls[[i]]-ls[[j]]],{i,ids},{j,other}]]]];
 sensitivity=If[gap===Null,0.,(spNorm[e["residualsScaled"]]+8 n $MachineEpsilon)/gap];
 If[!rmFinite[sensitivity]||!TrueQ[rmStored[sensitivity]<=rmStored[1.*^-6]],Return[$Failed]];
 P=If[Length[ids]==n,N[IdentityMatrix[n]],Table[spDot[Q[[i,ids]],Q[[j,ids]]],{i,n},{j,n}]];
 <|"projector"->P,"rank"->Length[ids],"indices"->(ids-1),"marginScaled"->margin,"gapScaled"->gap,"sensitivity"->sensitivity|>];
SymmetricResolvent[a_,shift_] := Module[{e=SymmetricEigen[a],A,n,z,d,dist,Q,R,B,C,residual},
 If[e===$Failed,Return[$Failed]];A=N[a,MachinePrecision];n=Length[A];z=spBoundary[shift,e["scale"]];If[z===$Failed,Return[$Failed]];
 d=e["values"]/e["scale"]-z;dist=Min[Abs[d]];If[TrueQ[rmStored[dist]<=rmStored[64 n $MachineEpsilon]],Return[$Failed]];
 Q=e["vectors"];R=Table[spDot[Q[[i]]/d,Q[[j]]]/e["scale"],{i,n},{j,n}];
 If[!AllTrue[Flatten[R],rmFinite],Return[$Failed]];
 B=A/e["scale"]-z IdentityMatrix[n];C=R e["scale"];residual=spNorm[Table[spDot[B[[i]],C[[All,j]]]-Boole[i==j],{i,n},{j,n}]];
 If[!rmFinite[residual]||!TrueQ[rmStored[residual]<=rmStored[1.*^-8]],Return[$Failed]];
 <|"matrix"->R,"distanceScaled"->dist,"residual"->residual|>];
