(* Exact integer DAG with interoperable range checks. No dynamic evaluation. *)
ClearAll[exactGraphForward, exactGraphReverse, exactGraphIntervals, exactGraphRootBracket, exactGraphIntegralBounds];
Module[{},
  ClearAll[egNarrow,egAdd,egSub,egMul,egNeg,egVec,egGraph,egPrimal,egValues,egBox,egInterval];
  egNarrow[v_] := If[IntegerQ[v] && Abs[v]<=9007199254740991,v,Throw[$Failed,"exactGraph"]];
  egAdd[a_,b_]:=egNarrow[a+b];egSub[a_,b_]:=egNarrow[a-b];egMul[a_,b_]:=egNarrow[a b];egNeg[a_]:=egNarrow[-a];
  egVec[x_]:=If[ListQ[x] && 1<=Length[x]<=16,egNarrow /@ x,Throw[$Failed,"exactGraph"]];
  egGraph[nodes_,n_]:=Module[{g,op,a,b},
    If[!ListQ[nodes] || !(1<=Length[nodes]<=128),Throw[$Failed,"exactGraph"]];
    g=Table[
      If[!ListQ[nodes[[i]]]||Length[nodes[[i]]]!=3,Throw[$Failed,"exactGraph"]];
      {op,a,b}=egNarrow /@ nodes[[i]];
      If[!(0<=op<=5)||(op==0&&b!=0)||(op==1&&(!(0<=a<n)||b!=0))||
        (op>=2&&(!(0<=a<i-1)||If[op==5,b!=0,!(0<=b<i-1)])),Throw[$Failed,"exactGraph"]];
      {op,a,b},{i,Length[nodes]}];g];
  egPrimal[op_,a_,b_]:=Switch[op,2,egAdd[a,b],3,egSub[a,b],4,egMul[a,b],5,egNeg[a]];
  egValues[g_,x_]:=Module[{v={},op,a,b},Do[
    {op,a,b}=node;AppendTo[v,Switch[op,0,a,1,x[[a+1]],_,egPrimal[op,v[[a+1]],v[[b+1]]]]],{node,g}];v];
  exactGraphForward[nodes_,inputs_]:=Catch[Module[{x,g,v,d={},op,a,b},
    x=egVec[inputs];g=egGraph[nodes,Length[x]];v=egValues[g,x];
    Do[{op,a,b}=node;
      AppendTo[d,Table[Switch[op,0,0,1,Boole[a+1==j],2,egAdd[d[[a+1,j]],d[[b+1,j]]],
      3,egSub[d[[a+1,j]],d[[b+1,j]]],4,egAdd[egMul[d[[a+1,j]],v[[b+1]]],egMul[v[[a+1]],d[[b+1,j]]]],5,egNeg[d[[a+1,j]]]],{j,Length[x]}]],{node,g}];
    <|"values"->v,"gradients"->d,"value"->Last[v],"gradient"->Last[d]|>],"exactGraph"];
  exactGraphReverse[nodes_,inputs_]:=Catch[Module[{x,g,v,d,grad,op,a,b,z},
    x=egVec[inputs];g=egGraph[nodes,Length[x]];v=egValues[g,x];d=ConstantArray[0,Length[g]];d[[-1]]=1;grad=ConstantArray[0,Length[x]];
    Do[{op,a,b}=g[[i]];z=d[[i]];If[z!=0&&op!=0,a++;b++;
      Switch[op,1,grad[[a]]=egAdd[grad[[a]],z],
        2,d[[a]]=egAdd[d[[a]],z];d[[b]]=egAdd[d[[b]],z],
        3,d[[a]]=egAdd[d[[a]],z];d[[b]]=egSub[d[[b]],z],
        4,d[[a]]=egAdd[d[[a]],egMul[z,v[[b]]]];d[[b]]=egAdd[d[[b]],egMul[z,v[[a]]]],
        5,d[[a]]=egSub[d[[a]],z]]],{i,Length[g],1,-1}];
    <|"values"->v,"adjoints"->d,"value"->Last[v],"gradient"->grad|>],"exactGraph"];
  egBox[x_]:=Module[{l,u},If[!ListQ[x]||!(1<=Length[x]<=16),Throw[$Failed,"exactGraph"]];
    Table[If[!ListQ[p]||Length[p]!=2,Throw[$Failed,"exactGraph"]];{l,u}=egNarrow /@ p;If[l>u,Throw[$Failed,"exactGraph"]];{l,u},{p,x}]];
  egInterval[op_,{l_,u_},{v_,w_}]:=Switch[op,2,{egAdd[l,v],egAdd[u,w]},3,{egSub[l,w],egSub[u,v]},4,
    With[{p={egMul[l,v],egMul[l,w],egMul[u,v],egMul[u,w]}},{Min[p],Max[p]}],5,{egNeg[u],egNeg[l]}];
  exactGraphIntervals[nodes_,inputs_]:=Catch[Module[{x,g,out={},op,a,b},
    x=egBox[inputs];g=egGraph[nodes,Length[x]];
    Do[{op,a,b}=node;AppendTo[out,Switch[op,0,{a,a},1,x[[a+1]],_,egInterval[op,out[[a+1]],out[[b+1]]]]],{node,g}];
    <|"intervals"->out,"interval"->Last[out]|>],"exactGraph"];
  exactGraphRootBracket[nodes_,l_,u_]:=Module[{r,a,b},r=exactGraphIntervals[nodes,{{l,u}}];a=exactGraphIntervals[nodes,{{l,l}}];b=exactGraphIntervals[nodes,{{u,u}}];
    If[MemberQ[{r,a,b},$Failed],Return[$Failed]];r=r["interval"];a=a["interval"][[1]];b=b["interval"][[1]];
    <|"endpointValues"->{a,b},"bracket"->(a==0||b==0||a<0<b||b<0<a),"excluded"->(r[[1]]>0||r[[2]]<0),"interval"->r|>];
  exactGraphIntegralBounds[nodes_,partition_]:=Catch[Module[{p,lo=0,hi=0,w,r},
    If[!ListQ[partition]||!(2<=Length[partition]<=129),Throw[$Failed,"exactGraph"]];p=egNarrow /@ partition;
    Do[If[p[[i]]<=p[[i-1]],Throw[$Failed,"exactGraph"]];w=egSub[p[[i]],p[[i-1]]];r=exactGraphIntervals[nodes,{{p[[i-1]],p[[i]]}}];
      If[r===$Failed,Throw[$Failed,"exactGraph"]];r=r["interval"];lo=egAdd[lo,egMul[w,r[[1]]]];hi=egAdd[hi,egMul[w,r[[2]]]],{i,2,Length[p]}];{lo,hi}],"exactGraph"];
]
