(* Canonical bounded integer CSR; indices zero based. *)
CsrIntQ[x_,lo_,hi_] := IntegerQ[x]&&lo<=x<=hi;
CsrVecQ[x_,n_,lo_,hi_] := ListQ[x]&&Length[x]===n&&AllTrue[x,CsrIntQ[#,lo,hi]&];
CanonicalCSR[a_] := Catch[Module[{rows,cols,nnz,values,columns,rowPtr,i,j,prev},
  If[!AssociationQ[a]||!AllTrue[{"rows","cols","rowPtr","columns","values"},KeyExistsQ[a,#]&],Throw[$Failed]];
  {rows,cols,values,columns,rowPtr}=Lookup[a,{"rows","cols","values","columns","rowPtr"}];
  If[!CsrIntQ[rows,1,256]||!CsrIntQ[cols,1,256]||!ListQ[values],Throw[$Failed]];
  nnz=Length[values];
  If[!CsrIntQ[nnz,0,4096]||!CsrVecQ[values,nnz,-1000000,1000000]||!CsrVecQ[columns,nnz,0,cols-1]||!CsrVecQ[rowPtr,rows+1,0,nnz]||First[rowPtr]!=0||Last[rowPtr]!=nnz,Throw[$Failed]];
  Do[If[rowPtr[[i]]>rowPtr[[i+1]],Throw[$Failed]];prev=-1;
    Do[If[columns[[j]]<=prev||values[[j]]==0,Throw[$Failed]];prev=columns[[j]],{j,rowPtr[[i]]+1,rowPtr[[i+1]]}],{i,rows}];
  <|"rows"->rows,"cols"->cols,"rowPtr"->rowPtr,"columns"->columns,"values"->values|>
]];
CsrTransposeInternal[m_] := Module[{ptr=ConstantArray[0,m["cols"]+1],cols=ConstantArray[0,Length[m["values"]]],v,next,c,p},
  v=cols;Do[ptr[[i+2]]++,{i,m["columns"]}];
  ptr=Accumulate[ptr];next=ptr;
  Do[c=m["columns"][[j]]+1;p=next[[c]]+1;next[[c]]++;cols[[p]]=i-1;v[[p]]=m["values"][[j]],{i,m["rows"]},{j,m["rowPtr"][[i]]+1,m["rowPtr"][[i+1]]}];
  <|"rows"->m["cols"],"cols"->m["rows"],"rowPtr"->ptr,"columns"->cols,"values"->v|>
];
CSRTransposeExact[a_] := Module[{m=CanonicalCSR[a]},If[m===$Failed,$Failed,CsrTransposeInternal[m]]];
CsrMatvecInternal[m_,x_] := Table[Sum[m["values"][[j]] x[[m["columns"][[j]]+1]],{j,m["rowPtr"][[i]]+1,m["rowPtr"][[i+1]]}],{i,m["rows"]}];
CSRMatvecExact[a_,x_] := Module[{m=CanonicalCSR[a]},If[m===$Failed||!CsrVecQ[x,m["cols"],-1000000,1000000],$Failed,CsrMatvecInternal[m,x]]];
CsrSpectral[a_] := Module[{m=CanonicalCSR[a],n,diag,radius,lo=Infinity,hi=-Infinity},
  If[m===$Failed||m["rows"]!=m["cols"]||m["rows"]>32||!AllTrue[m["values"],Abs[#]<=1000&]||m=!=CsrTransposeInternal[m],Return[$Failed]];
  n=m["rows"];
  Do[diag=radius=0;Do[If[m["columns"][[j]]==i-1,diag=m["values"][[j]],radius+=Abs[m["values"][[j]]]],{j,m["rowPtr"][[i]]+1,m["rowPtr"][[i+1]]}];lo=Min[lo,diag-radius];hi=Max[hi,diag+radius],{i,n}];
  {m,lo,hi}
];
CsrRat[x_] := {Numerator[x],Denominator[x]};
CSRRayleighCertificate[a_,x_] := Module[{s=CsrSpectral[a],m,lo,hi,av,xx,xv,yy,r},
  If[s===$Failed,Return[$Failed]];{m,lo,hi}=s;
  If[!CsrVecQ[x,m["cols"],-1000,1000],Return[$Failed]];
  xx=x.x;If[xx==0,Return[$Failed]];av=CsrMatvecInternal[m,x];xv=x.av;yy=av.av;r=yy xx-xv^2;
  <|"rayleigh"->CsrRat[xv/xx],"residualSquared"->CsrRat[r/xx^2],"normSquared"->xx,"exactEigenpair"->(r==0),"lower"->lo,"upper"->hi,"image"->av|>
];
CsrSum[a_List] := Module[{s=0.,c=0.,t},Do[t=s+v;c+=If[Abs[s]>=Abs[v],(s-t)+v,(v-t)+s];s=t,{v,a}];s+c];
CsrDot[a_List,b_List] := CsrSum[a b];
CsrFloatMatvec[m_,x_] := Table[CsrSum[Table[m["values"][[j]] x[[m["columns"][[j]]+1]],{j,m["rowPtr"][[i]]+1,m["rowPtr"][[i+1]]}]],{i,m["rows"]}];
(* Preserve exact stored binary real, not a nearby rational. *)
CsrStored[x_] := If[Head[x]===Real,SetPrecision[x,Infinity],x];
CsrFiniteQ[x_] := MatchQ[x,_Integer|_Rational|_Real];
CsrTrueResidual[m_,b_,x_] := Module[{exact},
  If[!AllTrue[x,CsrFiniteQ[#]&&Abs[CsrStored[#]]<=2^500&],Return[$Failed]];
  exact=CsrStored /@ x;
  N[Norm[(CsrStored /@ b)-CsrMatvecInternal[m,exact]]]
];
CSRPowerSequence[a_,initial_,iterations_] := Catch[Module[{s=CsrSpectral[a],m,lo,hi,v,vn,image,w,rayleigh,residual,trace={},k,image0,xx,xy,yy,ambiguous},
  If[s===$Failed,Throw[$Failed]];{m,lo,hi}=s;
  If[!CsrVecQ[initial,m["cols"],-1000,1000]||!CsrIntQ[iterations,0,128],Throw[$Failed]];
  vn=Norm[N[initial]];If[CsrStored[vn]==0,Throw[$Failed]];v=N[initial]/vn;
  image0=CsrMatvecInternal[m,initial];xx=initial.initial;xy=initial.image0;yy=image0.image0;
  trace={<|"rayleigh"->N[xy/xx],"residual"->N[Sqrt[(yy xx-xy^2)/xx^2]]|>};
  w=Norm[N[image0]];
  If[AllTrue[image0,#==0&]||iterations==0,Throw[<|"status"->If[AllTrue[image0,#==0&],"zero-image","iterations"],"iterations"->0,"vector"->v,"trace"->trace,"lower"->lo,"upper"->hi|>]];
  v=N[image0]/w;
  Do[image=CsrFloatMatvec[m,v];w=Norm[image];rayleigh=CsrDot[v,image]/CsrDot[v,v];residual=Norm[image-rayleigh v]/Norm[v];
    AppendTo[trace,<|"rayleigh"->rayleigh,"residual"->residual|>];
    ambiguous=CsrStored[w]<=64 2^-52 Max[Abs[lo],Abs[hi]];
    If[ambiguous||k==iterations,Throw[<|"status"->If[ambiguous,"unresolved-image","iterations"],"iterations"->k,"vector"->v,"trace"->trace,"lower"->lo,"upper"->hi|>]];
    v=image/w,{k,1,iterations}];$Failed
]];
CSRConjugateGradient[a_,rhs_,iterations_,tolerance_] := Catch[Module[{s=CsrSpectral[a],m,lo,hi,b,x,r,p,rr,bnorm,trace,done,ap,den,alpha,next,rn,tr,rrn,beta,k},
  If[s===$Failed,Throw[$Failed]];{m,lo,hi}=s;
  If[lo<=0||!CsrVecQ[rhs,m["cols"],-1000000,1000000]||!CsrIntQ[iterations,0,128]||!MatchQ[tolerance,_Integer|_Rational|_Real]||!TrueQ[CsrStored[1.*^-12]<=CsrStored[tolerance]<=1],Throw[$Failed]];
  b=N[rhs];x=ConstantArray[0.,m["cols"]];r=b;p=r;rr=CsrDot[r,r];bnorm=Norm[b];trace={<|"residual"->bnorm,"errorBound"->bnorm/lo|>};
  done[status_]:=<|"status"->status,"iterations"->Length[trace]-1,"solution"->x,"trace"->trace,"lower"->lo,"upper"->hi|>;
  If[CsrStored[bnorm]==0||CsrStored[tolerance]==1,Throw[done["converged"]]];
  Do[ap=CsrFloatMatvec[m,p];den=CsrDot[p,ap];If[!(CsrFiniteQ[den]&&CsrFiniteQ[rr]&&TrueQ[CsrStored[den]>0]&&TrueQ[CsrStored[rr]>0]),Throw[done["breakdown"]]];
    alpha=rr/den;next=x+alpha p;rn=r-alpha ap;tr=CsrTrueResidual[m,b,next];If[tr===$Failed||!AllTrue[rn,CsrFiniteQ],Throw[done["breakdown"]]];
    x=next;AppendTo[trace,<|"residual"->tr,"errorBound"->tr/lo|>];If[CsrStored[tr]<=CsrStored[tolerance] CsrStored[bnorm] (1-16 2^-52),Throw[done["converged"]]];
    rrn=CsrDot[rn,rn];If[!CsrFiniteQ[rrn]||!TrueQ[CsrStored[rrn]>0],Throw[done["breakdown"]]];beta=rrn/rr;p=rn+beta p;r=rn;rr=rrn,{k,iterations}];
  done["iterations"]
]];
