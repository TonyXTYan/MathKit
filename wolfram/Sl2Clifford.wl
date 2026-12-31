BeginPackage["MathKit`Sl2Clifford`"];
Sl2Representation::usage="Exact bounded polynomial highest-weight sl2 representation.";
Sl2TensorDecomposition::usage="Exact highest-weight lowering towers in a bounded tensor product.";
CliffordProduct::usage="Exact ordered-blade Clifford product, reversion and Euclidean Pauli representation certificate.";
CliffordRotor::usage="Exact bounded signed Cl(3,0) rotor sandwich, inverse and composition.";
Begin["`Private`"];
valid[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
vec[a_,n_,lo_,hi_]:=ListQ[a]&&Length[a]==n&&AllTrue[a,valid[#,lo,hi]&];
rat[n_]:=If[n==1,"1","1/"<>ToString[n,InputForm]];
Sl2Representation[m_]:=Module[{k,w,e,f,g,c,q},
 If[!valid[m,0,12],Return[$Failed]];
 k=Range[0,m];w=m-2 k;e=k;f=m-k;g=rat/@(Binomial[m,#]&/@k);c=(m-k)(k+1)-k(m-k+1);q=w^2+2((m-k)(k+1)+k(m-k+1));
 If[c=!=w||!AllTrue[q,#==m(m+2)&],Return[$Failed]];
 <|"highestWeight"->m,"dimension"->m+1,"weights"->w,"raising"->e,"lowering"->f,"metricDiagonal"->g,"commutatorDiagonal"->c,"casimirDiagonal"->q|>];
tensorApply[v_,m_,n_,raising_]:=Module[{r=ConstantArray[0,Length[v]],d=n+1,k,c},
 Do[k=i d+j+1;c=v[[k]];
  If[raising,If[i>0,r[[k-d]]+=i c];If[j>0,r[[k-1]]+=j c],
   If[i<m,r[[k+d]]+=(m-i)c];If[j<n,r[[k+1]]+=(n-j)c]],{i,0,m},{j,0,n}];r];
sparse[v_]:=Select[MapIndexed[{First[#2]-1,#1}&,v],Last[#]!=0&];
Sl2TensorDecomposition[m_,n_]:=Catch[Module[{dimension,h,w,previous,tower,summands={},factor},
 If[!valid[m,0,6]||!valid[n,0,6],Throw[$Failed,tensorFailure]];
 dimension=(m+1)(n+1);
 Do[h=m+n-2 k;w=ConstantArray[0,dimension];Do[w[[i(n+1)+k-i+1]]=(-1)^i Binomial[k,i],{i,0,k}];previous=ConstantArray[0,dimension];tower={};
  Do[factor=r(h-r+1);
   If[AllTrue[w,#==0&]||tensorApply[w,m,n,True]=!=factor previous||
      !TrueQ[And@@MapIndexed[#1==0||m+n-2(Quotient[First[#2]-1,n+1]+Mod[First[#2]-1,n+1])==h-2 r&,w]],Throw[$Failed,tensorFailure]];
   AppendTo[tower,sparse[w]];previous=w;w=tensorApply[w,m,n,False],{r,0,h}];
  If[!AllTrue[w,#==0&],Throw[$Failed,tensorFailure]];
  AppendTo[summands,<|"highestWeight"->h,"casimir"->h(h+2),"tower"->tower|>],{k,0,Min[m,n]}];
 If[Total[Length[#["tower"]]&/@summands]!=dimension,Throw[$Failed,tensorFailure]];
 <|"dimension"->dimension,"summands"->summands|>],tensorFailure];
pop[n_]:=DigitCount[n,2,1];
bladeSign[a_,b_,sig_]:=Product[If[BitGet[a,i]==1,(-1)^pop[BitAnd[b,2^i-1]] If[BitGet[b,i]==1,sig[[i+1]],1],1],{i,0,Length[sig]-1}];
gp[a_,b_,sig_]:=Module[{r=ConstantArray[0,Length[a]]},Do[r[[BitXor[i,j]+1]]+=bladeSign[i,j,sig] a[[i+1]] b[[j+1]],{i,0,Length[a]-1},{j,0,Length[b]-1}];r];
rev[v_]:=MapIndexed[(-1)^(pop[First[#2]-1](pop[First[#2]-1]-1)/2) #1&,v];
pauliMap[a_]:=Module[{sigmas={{{0,1},{1,0}},{{0,-I},{I,0}},{{1,0},{0,-1}}},out=ConstantArray[0,{2,2}],p},
 Do[p=IdentityMatrix[2];Do[If[BitGet[i,j]==1,p=p.sigmas[[j+1]]],{j,0,2}];out+=a[[i+1]] p,{i,0,7}];out];
pairs[m_]:=({Re[#],Im[#]}&/@Flatten[m]);
CliffordProduct[sig_,a_,b_]:=Module[{d,p,A,B,R,X,Y,Z,Q,pauliRep=Null},
 If[!ListQ[sig]||!(1<=Length[sig]<=4)||!AllTrue[sig,IntegerQ[#]&&Abs[#]==1&],Return[$Failed]];
 d=2^Length[sig];If[!vec[a,d,-16,16]||!vec[b,d,-16,16],Return[$Failed]];
 p=gp[a,b,sig];A=rev[a];B=rev[b];R=rev[p];If[R=!=gp[B,A,sig],Return[$Failed]];
 If[sig==={1,1,1},X=pauliMap[a];Y=pauliMap[b];Z=pauliMap[p];Q=X.Y;If[Z=!=Q,Return[$Failed]];
  pauliRep=<|"left"->pairs[X],"right"->pairs[Y],"product"->pairs[Z],"matrixProduct"->pairs[Q]|>];
 <|"product"->p,"reverseA"->A,"reverseB"->B,"reverseProduct"->R,"normA"->gp[a,A,sig],"normB"->gp[b,B,sig],"pauliRepresentation"->pauliRep|>];

CliffordRotor[raw_,v_,after_:Null]:=Module[{sig={1,1,1},embed,extract,ck,tag=Unique[],evaluate,r,t,u,first,second,combined,composition=Null},
 If[!vec[raw,4,-16,16]||!vec[v,3,-16,16]||!(after===Null||vec[after,4,-16,16]),Return[$Failed]];
 embed[q_]:={q[[1]],0,0,-q[[4]],0,q[[3]],-q[[2]],0};
 extract[q_]:={q[[1]],-q[[7]],q[[6]],-q[[4]]};
 ck[x_]:=If[!TrueQ[x],Throw[$Failed,tag]];
 evaluate[q_]:=Module[{s=q.q,rr=rev[q],act,m,mt,basis=IdentityMatrix[3],action},
  ck[0<s<=1048576&&gp[q,rr,sig]==={s,0,0,0,0,0,0,0}];
  act[w_,p_,z_]:=Module[{x=gp[gp[p,{0,w[[1]],w[[2]],0,w[[3]],0,0,0},sig],z,sig]},
    ck[x[[{1,4,6,7,8}]]===ConstantArray[0,5]];x[[{2,3,5}]]];
  m=Transpose[(act[#,q,rr]&)/@basis];mt=Transpose[m];
  ck[mt.m===s^2 IdentityMatrix[3]&&Det[m]===s^3];
  ck[Transpose[(act[#,rr,q]&)/@basis]===mt];
  action=act[v,q,rr];ck[action===m.v];
  <|"raw"->extract[q],"denominator"->s,"matrixNumerator"->m,"actionNumerator"->action,"inverseRaw"->extract[rr],"inverseMatrixNumerator"->mt|>
 ];
 Catch[r=embed[raw];first=evaluate[r];
 If[after=!=Null,t=embed[after];second=evaluate[t];u=gp[t,r,sig];
 ck[u[[{2,3,5,8}]]===ConstantArray[0,4]];combined=evaluate[u];
 ck[combined["denominator"]===first["denominator"] second["denominator"]&&combined["matrixNumerator"]===second["matrixNumerator"].first["matrixNumerator"]];
 composition=<|"after"->second,"combined"->combined|>];
 <|"first"->first,"composition"->composition|>,tag]
];
End[];EndPackage[];
