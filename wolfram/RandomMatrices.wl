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
