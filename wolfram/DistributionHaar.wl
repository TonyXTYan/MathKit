(* Exact bounded polynomial delta/box/weak jump and integer sum/difference Haar. *)
DhIntQ[x_,lo_,hi_] := IntegerQ[x]&&lo<=x<=hi;
DhPolyQ[c_] := ListQ[c]&&1<=Length[c]<=7&&AllTrue[c,DhIntQ[#,-1000,1000]&];
DhPointQ[a_,d_] := DhIntQ[d,1,1024]&&DhIntQ[a,-4d,4d];
(* Avoid Rest[{}] while handling order higher than the polynomial. *)
DhDerivative[c_,k_] := Nest[Function[p,If[Length[p]<=1,{},Table[j p[[j+1]],{j,1,Length[p]-1}]]],c,k];
DhPower[x_,n_] := If[n==0,1,x^n];
DhEval[p_,a_] := Sum[p[[j+1]] DhPower[a,j],{j,0,Length[p]-1}];
DhRat[x_] := {Numerator[x],Denominator[x]};
PolynomialDeltaPair[c_,a_,d_,order_:0] :=
  If[DhPolyQ[c]&&DhPointQ[a,d]&&DhIntQ[order,0,6],DhRat[(-1)^order DhEval[DhDerivative[c,order],a/d]],$Failed];
PolynomialBoxPair[c_,a_,width_,d_,order_:0] := Module[{p,x,h,delta,total,second,err,bound},
  If[!And[DhPolyQ[c],DhPointQ[a,d],DhIntQ[width,1,d],DhIntQ[order,0,6]],Return[$Failed]];
  p=DhDerivative[c,order];x=a/d;h=width/d;
  delta=(-1)^order DhEval[p,x];
  total=(-1)^order Sum[p[[j+1]] Binomial[j,k] DhPower[x,j-k] DhPower[h,k]/(k+1),{j,0,Length[p]-1},{k,0,j,2}];
  second=Sum[Abs[p[[j+1]]] j(j-1)5^(j-2),{j,2,Length[p]-1}];err=Abs[total-delta];bound=h^2 second/6;
  If[err>bound,Return[$Failed]];
  <|"pair"->DhRat[total],"delta"->DhRat[delta],"error"->DhRat[err],"bound"->DhRat[bound]|>
];
PolynomialWeakJump[c_,lo_,a_,hi_,d_,left_,right_] := Module[{jump,boundary},
  If[!And[DhPolyQ[c],DhPointQ[lo,d],DhPointQ[a,d],DhPointQ[hi,d],lo<a<hi,DhIntQ[left,-1000,1000],DhIntQ[right,-1000,1000]],Return[$Failed]];
  jump=(right-left) DhEval[c,a/d];boundary=left DhEval[c,lo/d]-right DhEval[c,hi/d];
  <|"negativeIntegral"->DhRat[jump+boundary],"jump"->DhRat[jump],"boundary"->DhRat[boundary]|>
];
DhLengthQ[a_] := ListQ[a]&&1<=Length[a]<=1024&&BitAnd[Length[a],Length[a]-1]==0;
DhCoefficientsQ[a_] := Module[{n=Length[a],k},
  If[!DhLengthQ[a]||!DhIntQ[First[a],-n 1000000,n 1000000],Return[False]];
  And@@Flatten[Table[DhIntQ[a[[j+1]],-n 1000000/k,n 1000000/k],{k,2^Range[0,IntegerLength[n,2]-2]},{j,k,2k-1}]]
];
FiniteHaarAnalyze[a_] := Module[{p=a,levels={},pairs},
  If[!DhLengthQ[a]||!AllTrue[a,DhIntQ[#,-1000000,1000000]&],Return[$Failed]];
  While[Length[p]>1,pairs=Partition[p,2];AppendTo[levels,Subtract@@@pairs];p=Total /@ pairs];
  Join[p,Flatten[Reverse[levels]]]
];
FiniteHaarSynthesize[a_] := Module[{n=Length[a],p,k=1,d},
  If[!DhCoefficientsQ[a],Return[$Failed]];p={First[a]};
  While[k<n,p=Flatten[Table[d=k a[[k+i]];{p[[i]]+d,p[[i]]-d},{i,k}]];k*=2];
  <|"scale"->n,"valuesScaled"->p|>
];
FiniteHaarEnergy[a_] := Module[{n=Length[a],k=1,e},
  If[!DhCoefficientsQ[a],Return[$Failed]];e=First[a]^2;
  While[k<n,e+=k Total[Take[a,{k+1,2k}]^2];k*=2];e
];
FiniteHaarThreshold[a_,threshold_] := Module[{n=Length[a],p=a,k=1,j,square,removed=0,energy=0},
  If[!DhCoefficientsQ[a]||!DhIntQ[threshold,0,32000000],Return[$Failed]];
  While[k<n,Do[square=p[[j]]^2;If[square<threshold^2 n/k,If[p[[j]]!=0,removed++;energy+=k square];p[[j]]=0],{j,k+1,2k}];k*=2];
  <|"coefficients"->p,"removed"->removed,"removedEnergy"->energy|>
];
