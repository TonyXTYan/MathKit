(* Exact integer number-theory references. *)
ClearAll[ContinuedFractionRows, ReduceLatticeBasis, latticeDet, latticeNorm, latticeVectorQ];
ContinuedFractionRows[a_,b_] := Module[{n=a,d=b,k,r,p,q,p0=0,p1=1,q0=1,q1=0,rows={}},
 If[!IntegerQ[a]||!IntegerQ[b]||Abs[a]>10^6||!TrueQ[1<=b<=10^6],Return[$Failed]];
 While[d!=0, k=Quotient[n,d];r=Mod[n,d];p=k p1+p0;q=k q1+q0;
 AppendTo[rows,{k,p,q,Abs[a q-b p],b q}];{n,d,p0,p1,q0,q1}={d,r,p1,p,q1,q}];rows];
latticeDet[a_,b_] := a[[1]] b[[2]]-a[[2]] b[[1]];
latticeNorm[a_] := a.a;
latticeVectorQ[a_] := ListQ[a]&&Length[a]==2&&AllTrue[a,IntegerQ[#]&&Abs[#]<=10000&];
ReduceLatticeBasis[a_,b_] := Module[{dd,u=a,v=b,s,d,k,w,coeff,D0,sg},
 If[!latticeVectorQ[a]||!latticeVectorQ[b],Return[$Failed]];
 dd=latticeDet[a,b];If[dd==0,Return[$Failed]];
 Catch[Do[
 If[latticeNorm[v]<latticeNorm[u],{u,v}={v,u}];
 s=latticeNorm[u];d=u.v;
 If[2 Abs[d]<=s,
 coeff[x_] := {latticeDet[x,b]/dd,latticeDet[a,x]/dd};
 D0=latticeDet[u,v];sg=Sign[D0];
 Throw[<|"basis"->{u,v},"transform"->{coeff[u],coeff[v]},"determinant"->D0,
 "reciprocalNumerators"->{{sg v[[2]],-sg v[[1]]},{-sg u[[2]],sg u[[1]]}},
 "reciprocalDenominator"->Abs[D0],"steps"->steps|>,"lattice"]];
 If[steps==128,Throw[$Failed,"lattice"]];
 k=Quotient[2 d+s,2 s];w=v-k u;
 If[latticeNorm[w]>=latticeNorm[v],Throw[$Failed,"lattice"]];v=w,
 {steps,0,128}];$Failed,"lattice"]];
