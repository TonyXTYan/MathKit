BeginPackage["SU2GaugeTransport`"];
SU2Multiply::usage="SU2Multiply[p,q] computes bounded exact Hamilton product.";
SU2Inverse::usage="SU2Inverse[q] computes exact inverse of checked unit quaternion.";
SU2Transport::usage="SU2Transport[edges,path] computes ordered transport of a finite oriented path.";
SU2GaugeCertificate::usage="SU2GaugeCertificate[edges,path,gauges] verifies endpoint covariance and closed-loop trace.";
SU2Cocycle::usage="SU2Cocycle[qab,qbc,qac] verifies exact transition composition.";
Begin["`Private`"];
tag=Unique["SU2Error"];cap=2^26;
fail[s_]:=Throw[Failure["SU2Domain",<|"MessageTemplate"->s|>],tag];
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail["bounded integer"]];
canonical[q_]:=Module[{g=Apply[GCD,Abs[q]],r},
 If[g==0,fail["zero homogeneous tuple"]];r=Map[Quotient[#,g]&,q];
 If[r[[5]]<=0||AnyTrue[r,Abs[#]>cap&],fail["quaternion primitive cap"]];
 If[Total[r[[1;;4]]^2]!=r[[5]]^2,fail["not a unit quaternion"]];r];
quat[q_]:=Module[{},If[!ListQ[q]||Length[q]!=5,fail["five integers"]];
 canonical[MapIndexed[bounded[#1,If[First[#2]==5,1,-cap],cap]&,q]]];
mul[p_,q_]:=Module[{a,b,c,d,s,e,f,g,h,t},
 {a,b,c,d,s}=p;{e,f,g,h,t}=q;
 canonical[{a e-b f-c g-d h,a f+b e+c h-d g,a g-b h+c e+d f,a h+b g-c f+d e,s t}]];
inv[q_]:=q {1,-1,-1,-1,1};
traceq[q_]:=Module[{a=2 q[[1]],b=q[[5]],g},g=GCD[a,b];{Quotient[a,g],Quotient[b,g]}];
SU2Multiply[p_,q_]:=Catch[mul[quat[p],quat[q]],tag];
SU2Inverse[p_]:=Catch[inv[quat[p]],tag];
vertex[x_]:=bounded[x,0,15];
edgeset[edges_]:=Module[{lookup=<||>,out={},u,v,q,key},
 If[!ListQ[edges]||Length[edges]>64,fail["at most 64 edges"]];
 Do[If[!ListQ[row]||Length[row]!=3,fail["edge triple"]];
 {u,v,q}={vertex[row[[1]]],vertex[row[[2]]],quat[row[[3]]]};
 key=16 u+v;If[u==v||KeyExistsQ[lookup,key],fail["self/duplicate edge"]];
 AssociateTo[lookup,{key->q,16 v+u->inv[q]}];AppendTo[out,{u,v,q}],{row,edges}];{lookup,out}];
pathvertices[p_]:=If[ListQ[p]&&1<=Length[p]<=33,vertex/@p,fail["path length"]];
transport[lookup_,p_]:=Module[{q={1,0,0,0,1},factors={},key,a,closed},
 Do[key=16 p[[j-1]]+p[[j]];If[!KeyExistsQ[lookup,key],fail["missing edge"]];a=lookup[key];q=mul[a,q];AppendTo[factors,a],{j,2,Length[p]}];
 closed=First[p]==Last[p];<|"transport"->q,"steps"->(Length[p]-1),"closed"->closed,"trace"->If[closed,traceq[q],Null],"factors"->factors|>];
SU2Transport[edges_,path_]:=Catch[Module[{graph=edgeset[edges],p=pathvertices[path]},transport[graph[[1]],p]],tag];
SU2GaugeCertificate[edges_,path_,gauges_]:=Catch[Module[{graph=edgeset[edges],p=pathvertices[path],gs,tes,original,transformed,expected,cov,ti},
 If[!ListQ[gauges]||!(1<=Length[gauges]<=16),fail["site gauges"]];gs=quat/@gauges;
 If[AnyTrue[p,#>=Length[gs]&]||AnyTrue[graph[[2]],#[[1]]>=Length[gs]||#[[2]]>=Length[gs]&],fail["missing site gauge"]];
 tes=Map[Function[row,{row[[1]],row[[2]],mul[mul[gs[[row[[2]]+1]],row[[3]]],inv[gs[[row[[1]]+1]]]]}],graph[[2]]];
 original=transport[graph[[1]],p];transformed=transport[edgeset[tes][[1]],p];
 expected=mul[mul[gs[[Last[p]+1]],original["transport"]],inv[gs[[First[p]+1]]]];
 cov=expected===transformed["transport"];ti=If[original["closed"],original["trace"]===transformed["trace"],Null];
 If[!cov||ti===False,fail["exact covariance invariant"]];
 <|"original"->original,"transformed"->transformed,"transformedEdges"->tes,"expected"->expected,"covariance"->cov,"traceInvariant"->ti|>],tag];
SU2Cocycle[qab_,qbc_,qac_]:=Catch[Module[{composed=mul[quat[qbc],quat[qab]],direct=quat[qac]},
 <|"composed"->composed,"direct"->direct,"consistent"->(composed===direct)|>],tag];
End[];EndPackage[];
