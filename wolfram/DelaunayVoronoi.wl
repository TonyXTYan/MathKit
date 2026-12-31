(* Exact bounded integer geometry, zero-based public indices. *)
dvCross[a_,b_]:=a[[1]] b[[2]]-a[[2]] b[[1]];
dvNorm[a_]:=a.a;
dvOrient[a_,b_,c_]:=dvCross[b-a,c-a];
dvCircle[a_,b_,c_,d_]:=Module[{u=a-d,v=b-d,w=c-d},dvNorm[u] dvCross[v,w]-dvNorm[v] dvCross[u,w]+dvNorm[w] dvCross[u,v]];
dvRat[n_,d_]:=With[{r=n/d},{ToString[Numerator[r]],ToString[Denominator[r]]}];
DelaunayVoronoi[p_]:=Module[{n,ids,tag=Unique[],bad,ck,t,a,b,c,u,v,dd,x,y,xx,yy,r,gap,ti,tri={},inc={},edges={},dual={},hull={},next=<||>,used={},arr,s,ts,first,cur,dx,dy,g,z},
 If[!ListQ[p]||!Between[Length[p],{3,12}]||!AllTrue[p,ListQ[#]&&Length[#]==2&&AllTrue[#,IntegerQ[#]&&Abs[#]<=100000&]&],Return[$Failed]];
 n=Length[p];ids=Range[n];bad[k_,q_]:=Throw[<|"valid"->False,"witness"-><|"kind"->k,"indices"->q-1|>|>,tag];ck[q_]:=If[!TrueQ[q],Throw[$Failed,tag]];
 Catch[
 Do[If[dvNorm[p[[t[[1]]]]-p[[t[[2]]]]]==0,bad["duplicate",t]],{t,Subsets[ids,{2}]}];
 Do[If[dvOrient@@p[[t]]==0,bad["collinear",t]],{t,Subsets[ids,{3}]}];
 Do[If[dvCircle@@p[[t]]==0,bad["cocircular",t]],{t,Subsets[ids,{4}]}];
 Do[
 t=If[dvOrient@@p[[z]]>0,z,z[[{1,3,2}]]];{a,b,c}=p[[t]];
 If[AnyTrue[Complement[ids,t],dvCircle[a,b,c,p[[#]]]>=0&],Continue[]];
 u=b-a;v=c-a;dd=2 dvCross[u,v];x=dvNorm[u] v[[2]]-dvNorm[v] u[[2]];y=u[[1]] dvNorm[v]-v[[1]] dvNorm[u];{xx,yy}=dd a+{x,y};r=x^2+y^2;ck[dd>0];
 Do[gap=dvNorm[dd p[[q]]-{xx,yy}]-r;ck[If[MemberQ[t,q],gap==0,gap>0]],{q,ids}];
 ti=Length[tri];AppendTo[tri,<|"sites"->t-1,"center"-><|"x"->dvRat[xx,dd],"y"->dvRat[yy,dd]|>,"radiusSquared"->dvRat[r,dd^2]|>];
 Do[{a,b}=t[[{e,Mod[e,3]+1}]];AppendTo[inc,{a,b,ti}],{e,3}],
 {z,Subsets[ids,{3}]}];
 Do[s=Sort[arr[[1,{1,2}]]];used=Union[used,s];ts=arr[[All,3]];ck[MemberQ[{1,2},Length[arr]]];AppendTo[edges,<|"sites"->s-1,"triangles"->ts|>];
 If[Length[arr]==2,ck[arr[[1,{1,2}]]==Reverse[arr[[2,{1,2}]]]];AppendTo[dual,<|"sites"->s-1,"type"->"segment","vertices"->ts|>],
 {a,b,ti}=First[arr];ck[!KeyExistsQ[next,a]];AssociateTo[next,a->b];ck[AllTrue[Complement[ids,{a,b}],dvOrient[p[[a]],p[[b]],p[[#]]]>0&]];
 {dx,dy}=p[[b]]-p[[a]];g=GCD[dx,dy];AppendTo[dual,<|"sites"->s-1,"type"->"ray","vertex"->ti,"direction"->{dy/g,-dx/g}|>]],
 {arr,SortBy[GatherBy[inc,Sort[#[[1;;2]]]&],Sort[#[[1,1;;2]]]&]}];
 ck[Length[used]==n&&Length[next]>=3];first=cur=Min[Keys[next]];
 While[True,ck[KeyExistsQ[next,cur]&&!MemberQ[hull,cur]];AppendTo[hull,cur];cur=next[cur];If[cur==first,Break[]]];
 ck[Length[hull]==Length[next]&&Length[tri]==2 n-2-Length[hull]&&Length[edges]==3 n-3-Length[hull]&&n-Length[edges]+Length[tri]==1];
 Do[{a,b}=edges[[z[[1]]]]["sites"]+1;{c,ti}=edges[[z[[2]]]]["sites"]+1;If[Length[Union[{a,b,c,ti}]]==4,ck[!(dvOrient[p[[a]],p[[b]],p[[c]]] dvOrient[p[[a]],p[[b]],p[[ti]]]<0&&dvOrient[p[[c]],p[[ti]],p[[a]]] dvOrient[p[[c]],p[[ti]],p[[b]]]<0)]],{z,Subsets[Range[Length[edges]],{2}]}];
 <|"valid"->True,"triangles"->tri,"edges"->edges,"hull"->hull-1,"voronoiEdges"->dual|>,tag]
];
