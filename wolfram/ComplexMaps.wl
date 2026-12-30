(* Complex maps use {Re,Im}; contour coordinates are exact bounded integers. *)
BeginPackage["MathKit`ComplexMaps`"];
ComplexAdd::usage="ComplexAdd[a,b] adds bounded complex pairs.";
ComplexMultiply::usage="ComplexMultiply[a,b] multiplies bounded complex pairs.";
ComplexDivide::usage="ComplexDivide[a,b] divides bounded complex pairs.";
ComplexBranch::usage="ComplexBranch[z] returns zero, cut or regular.";
ComplexLog::usage="ComplexLog[z] gives principal logarithm with +Pi on the cut.";
ComplexSqrt::usage="ComplexSqrt[z] gives principal square root.";
ComplexExp::usage="ComplexExp[z] gives the bounded exponential.";
ComplexPolynomial::usage="ComplexPolynomial[a,z] evaluates ascending coefficients and derivative.";
ComplexRational::usage="ComplexRational[a,b,z] gives rational value and derivative.";
MobiusMap::usage="MobiusMap[a,b,c,d,z] evaluates a nondegenerate Möbius map.";
WindingNumber::usage="WindingNumber[vertices,pole] computes exact integer winding.";
ContourHitsCut::usage="ContourHitsCut[vertices] detects the nonpositive real-axis cut.";
LaurentContourIntegral::usage="LaurentContourIntegral[vertices,terms,n] integrates Laurent terms.";
Begin["`Private`"];
require[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
finiteQ[x_] := NumberQ[x]&&TrueQ[Im[x]==0];
(* Explicit range gates compare stored values, before and after conversion,
   not the approximate tolerance of LessEqual at adjacent machine numbers. *)
rangeBoundQ[x_,limit_] := TrueQ[Abs[If[InexactNumberQ[x],SetPrecision[x,Infinity],x]]<=limit];
point[z_] := Module[{p,limit=SetPrecision[1.*^100,Infinity]},
 require[ListQ[z]&&Length[z]==2&&AllTrue[z,finiteQ[N[#]]&&rangeBoundQ[#,limit]&]];
 p=N[z,MachinePrecision];require[AllTrue[p,MachineNumberQ[#]&&rangeBoundQ[#,limit]&]];p];
checked[z_] := (require[AllTrue[z,finiteQ]];z);
add[a_,b_] := checked[a+b];
sub[a_,b_] := checked[a-b];
mul[{a_,b_},{c_,d_}] := checked[{a c-b d,a d+b c}];
scale[a_,s_] := checked[a s];
asStored[x_] := If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
zeroQ[x_] := TrueQ[asStored[x]==0];
resolved[x_,r_] := (require[zeroQ[x]||TrueQ[Abs[asStored[r]]>=2^-1022]];r);
divProduct[x_,y_] := If[zeroQ[x]||zeroQ[y],x y,resolved[x,x y]];
divide[a_,b_] := Module[{s=Max[Abs[b]],u,v,n,x,y,t,r,re,im},
 require[!zeroQ[s]];
 If[zeroQ[b[[2]]],Return[checked[a/b[[1]]]]];
 If[zeroQ[b[[1]]],Return[checked[{a[[2]]/b[[2]],-a[[1]]/b[[2]]}]]];
 {u,v}=MapThread[resolved,{b,b/s}];n=u u+v v;{x,y}=a/s;
 If[finiteQ[x]&&finiteQ[y],MapThread[resolved,{a,{x,y}}];Return[checked[{divProduct[x,u/n]+divProduct[y,v/n],divProduct[y,u/n]-divProduct[x,v/n]}]]];
 t=Max[Abs[a]];If[zeroQ[t],Return[{0.,0.}]];
 {x,y}=MapThread[resolved,{a,a/t}];r=t/s;re=(divProduct[x,u]+divProduct[y,v])/n;im=(divProduct[y,u]-divProduct[x,v])/n;
 checked[If[finiteQ[r],{re r,im r},{divProduct[re,t]/s,divProduct[im,t]/s}]]
];
ComplexAdd[a_,b_] := Catch[add[point[a],point[b]],invalid];
ComplexMultiply[a_,b_] := Catch[mul[point[a],point[b]],invalid];
ComplexDivide[a_,b_] := Catch[divide[point[a],point[b]],invalid];
ComplexBranch[z_] := Catch[Module[{x,y},{x,y}=point[z];Which[x==0&&y==0,"zero",x<0&&y==0,"cut",True,"regular"]],invalid];
ComplexLog[z_] := Catch[Module[{x,y,m},{x,y}=point[z];m=Max[Abs[x],Abs[y]];require[m!=0];
 {Log[m]+Log[Sqrt[(x/m)^2+(y/m)^2]],If[x<0&&y==0,N[Pi],ArcTan[x,y]]}],invalid];
ComplexSqrt[z_] := Catch[Module[{x,y,m,r,t},{x,y}=point[z];m=Max[Abs[x],Abs[y]];If[m==0,Return[{0.,0.}]];
 r=Sqrt[(x/m)^2+(y/m)^2];If[x>=0,t=Sqrt[m] Sqrt[(r+x/m)/2];checked[{t,y/(2 t)}],
 t=Sqrt[m] Sqrt[(r-x/m)/2];checked[{Abs[y]/(2 t),If[y<0,-t,t]}]]],invalid];
ComplexExp[z_] := Catch[Module[{x,y},{x,y}=point[z];
 require[rangeBoundQ[z[[1]],700]&&rangeBoundQ[z[[2]],10^6]&&rangeBoundQ[x,700]&&rangeBoundQ[y,10^6]];
 checked[Exp[x]{Cos[y],Sin[y]}]],invalid];
poly[a_,z_] := Module[{coeff,v,d={0.,0.}},
 require[ListQ[a]&&1<=Length[a]<=33];coeff=point/@a;v=Last[coeff];
 Do[d=add[mul[d,z],v];v=add[mul[v,z],q],{q,Reverse[Most[coeff]]}];
 <|"value"->v,"derivative"->d|>];
ComplexPolynomial[a_,z_] := Catch[poly[a,point[z]],invalid];
ComplexRational[a_,b_,z_] := Catch[Module[{w=point[z],p,q,v},p=poly[a,w];q=poly[b,w];v=divide[p["value"],q["value"]];
 <|"value"->v,"derivative"->divide[sub[p["derivative"],mul[v,q["derivative"]]],q["value"]]|>],invalid];
MobiusMap[a_,b_,c_,d_,z_] := Catch[Module[{aa=point[a],bb=point[b],cc=point[c],dd=point[d],w=point[z],det,den},
 det=sub[mul[aa,dd],mul[bb,cc]];require[det[[1]]!=0||det[[2]]!=0];den=add[mul[cc,w],dd];
 <|"value"->divide[add[mul[aa,w],bb],den],"derivative"->divide[divide[det,den],den]|>],invalid];
intpoint[p_] := (require[ListQ[p]&&Length[p]==2&&AllTrue[p,IntegerQ[#]&&Abs[#]<=10^6&]];p);
polygon[v_] := (require[ListQ[v]&&2<=Length[v]<=256];intpoint/@v);
edges[v_] := Transpose[{v,RotateLeft[v]}];
cross[a_,b_,p_] := (b[[1]]-a[[1]])(p[[2]]-a[[2]])-(b[[2]]-a[[2]])(p[[1]]-a[[1]]);
on[a_,b_,p_] := cross[a,b,p]==0&&And@@Table[Min[a[[j]],b[[j]]]<=p[[j]]<=Max[a[[j]],b[[j]]],{j,2}];
distance[a_,b_,p_] := Module[{d=b-a,q=p-a,l,t},l=d.d;t=q.d;
 N[Which[l==0||t<=0,Sqrt[q.q],t>=l,Sqrt[(p-b).(p-b)],True,Abs[cross[a,b,p]]/Sqrt[l]]]];
winding[v_,p_] := Module[{n=0,dist=Infinity,a,b,s},Do[{a,b}=e;s=cross[a,b,p];require[!on[a,b,p]];
 If[a[[2]]<=p[[2]]<b[[2]]&&s>0,n++,If[b[[2]]<=p[[2]]<a[[2]]&&s<0,n--]];
 dist=Min[dist,distance[a,b,p]],{e,edges[v]}];{n,dist}];
WindingNumber[v_,p_] := Catch[First[winding[polygon[v],intpoint[p]]],invalid];
ContourHitsCut[v_] := Catch[Module[{a,b,n,d},
 Do[{a,b}=e;
 If[(a[[2]]==0&&a[[1]]<=0)||(b[[2]]==0&&b[[1]]<=0),Throw[True,invalid]];
 If[a[[2]]<0<b[[2]]||b[[2]]<0<a[[2]],n=a[[1]] b[[2]]-b[[1]] a[[2]];d=b[[2]]-a[[2]];
 If[n==0||Xor[n<0,d<0],Throw[True,invalid]]],{e,edges[polygon[v]]}];False],invalid];
(* Accumulate exact stored machine values; split each coalesced coefficient
   back into representable pieces without discarding the exact residual. *)
acc[state_,z_] := state+(asStored/@z);
zero={0,0};
parts[x_] := Module[{remaining=x,hi,out={}},
 While[remaining!=0,require[Length[out]<32];hi=N[remaining];require[MachineNumberQ[hi]&&!zeroQ[hi]];
 AppendTo[out,hi];remaining=remaining-asStored[hi]];Reverse[out]];
pairParts[z_] := Module[{p=parts/@z,n},n=Max[Length/@p];If[n==0,{},Transpose[PadRight[#,n,0.]&/@p]]];
laurent[z_,terms_] := Module[{s=zero,p,r,m,u,d},Do[{p,r,m}=t;u=sub[z,p];d=u;
 Do[d=mul[d,u],{j,2,m}];s=acc[s,divide[r,d]],{t,terms}];checked[N[s]]];
integrate[v_,terms_,n_] := Module[{s=zero,a,b,d,step},Do[{a,b}=N[e];d=sub[b,a];step=scale[d,1./n];
 Do[s=acc[s,mul[laurent[add[a,scale[d,(j+.5)/n]],terms],step]],{j,0,n-1}],{e,edges[v]}];checked[N[s]]];
term[t_] := (require[ListQ[t]&&Length[t]==3&&IntegerQ[t[[3]]]&&1<=t[[3]]<=4];
 {intpoint[t[[1]]],point[t[[2]]],t[[3]]});
LaurentContourIntegral[vertices_,terms_,n_:64] := Catch[Module[{v=polygon[vertices],ts,info,groups,equivalent={},res=zero,r,pred,coarse,fine,delta,derivativeBound=0.,lengthCube,ix,p,m,nw,d,coeff},
 require[ListQ[terms]&&1<=Length[terms]<=16&&IntegerQ[n]&&1<=n<=2048&&Length[v]3 n<=32768];
 ts=term/@terms;info=winding[v,#[[1]]]&/@ts;
 groups=GatherBy[Range[Length[ts]],{ts[[#,1]],ts[[#,3]]}&];
 Do[ix=First[g];p=ts[[ix,1]];m=ts[[ix,3]];{nw,d}=info[[ix]];
 coeff=Fold[acc,zero,ts[[g,2]]];
 If[m==1,res=res+nw coeff];
 Do[AppendTo[equivalent,{p,r,m}];derivativeBound+=Norm[r] m (m+1)/d^(m+2),{r,pairParts[coeff]}],{g,groups}];
 r=N[res];pred={-2 N[Pi] r[[2]],2 N[Pi] r[[1]]};coarse=integrate[v,equivalent,n];fine=integrate[v,equivalent,2 n];
 lengthCube=Total[Norm[#[[2]]-#[[1]]]^3&/@edges[v]];
 delta=fine-coarse;<|"integral"->fine,"prediction"->pred,"windings"->info[[All,1]],"minDistance"->Min[info[[All,2]]],
 "truncationBound"->N[lengthCube derivativeBound/(24(2 n)^2)],"errorEstimate"->Sqrt[delta.delta]/3,"evaluations"->Length[v]3 n|>],invalid];
End[];EndPackage[];
