(* Load actual checked exact SPD solver. All public output rationals are pairs. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"BayesFeatureGP.wl"}]];
ClearAll[scalarLqrExact,slCheck,slAdd,slMul,slDiv,slSub,slSum,slPair];
slCheck[x_]:=If[Abs[Numerator[x]]<=2^53-1&&Denominator[x]<=2^53-1,x,Throw[$Failed,"scalarLQR"]];
slAdd[x_,y_]:=slCheck[x+y];slMul[x_,y_]:=slCheck[x y];slDiv[x_,y_]:=If[y===0,Throw[$Failed,"scalarLQR"],slCheck[x/y]];slSub[x_,y_]:=slAdd[x,-y];slSum[x_]:=Fold[slAdd,0,x];slPair[x_]:={Numerator[x],Denominator[x]};
scalarLqrExact[a_,b_,q_,qt_,r_,x0_,candidate_]:=Catch[Module[{n,u,c,gm,w,h,g,parent,p,dd,k,xs,us,xc,lam,grad,cg,cost,opt,cc,gap,bellman,diff,qgap},
 If[!And@@MapThread[(IntegerQ[#1]&&#2<=#1<=#3)&,{{a,b,q,qt,r,x0},{-2,-2,0,1,1,-8},{2,2,4,4,4,8}}]||!ListQ[candidate]||!(1<=Length[candidate]<=4)||!AllTrue[candidate,IntegerQ[#]&&-8<=#<=8&],Throw[$Failed,"scalarLQR"]];
 n=Length[candidate];u=candidate;c=Table[If[i==0,1,a^i] x0,{i,0,n}];gm=Table[If[j<i,b If[i-j-1==0,1,a^(i-j-1)],0],{i,0,n},{j,0,n-1}];w=Join[ConstantArray[q,n],{qt}];
 h=Table[Sum[w[[i]]gm[[i,j]]gm[[i,z]],{i,n+1}]+If[j==z,r,0],{j,n},{z,n}];g=Table[Sum[w[[i]]gm[[i,j]]c[[i]],{i,n+1}],{j,n}];
 parent=exactSpdConditioningSolve[h,-g];If[parent===$Failed,Throw[$Failed,"scalarLQR"]];
 p=Join[ConstantArray[0,n],{qt}];dd=ConstantArray[0,n];k=dd;
 Do[dd[[i]]=slAdd[r,slMul[b^2,p[[i+1]]]];k[[i]]=slDiv[slMul[slMul[a,b],p[[i+1]]],dd[[i]]];p[[i]]=slAdd[q,slDiv[slMul[slMul[a^2,r],p[[i+1]]],dd[[i]]]],{i,n,1,-1}];
 xs={x0};us={};Do[AppendTo[us,-slMul[k[[i]],Last[xs]]];AppendTo[xs,slAdd[slMul[a,Last[xs]],slMul[b,Last[us]]]],{i,n}];
 If[slPair/@us=!=parent["solution"],Throw[$Failed,"scalarLQR"]];
 xc={x0};Do[AppendTo[xc,slAdd[slMul[a,Last[xc]],slMul[b,u[[i]]]]],{i,n}];
 lam=Join[ConstantArray[0,n],{slMul[qt,Last[xc]]}];grad=ConstantArray[0,n];
 Do[grad[[i]]=slAdd[slMul[r,u[[i]]],slMul[b,lam[[i+1]]]];lam[[i]]=slAdd[slMul[q,xc[[i]]],slMul[a,lam[[i+1]]]],{i,n,1,-1}];
 cg=Table[slAdd[g[[i]],slSum[MapThread[slMul,{h[[i]],u}]]],{i,n}];If[cg=!=grad,Throw[$Failed,"scalarLQR"]];
 cost[x_,v_]:=slDiv[slAdd[slSum[Table[slAdd[slMul[q,slMul[x[[i]],x[[i]]]],slMul[r,slMul[v[[i]],v[[i]]]]],{i,n}]],slMul[qt,slMul[Last[x],Last[x]]]],2];
 opt=cost[xs,us];cc=cost[xc,u];gap=slSub[cc,opt];
 bellman=Table[With[{d=slAdd[u[[i]],slMul[k[[i]],xc[[i]]]]},slDiv[slMul[dd[[i]],slMul[d,d]],2]],{i,n}];diff=MapThread[slSub,{u,us}];
 qgap=slDiv[slSum[Table[slMul[diff[[i]],slSum[MapThread[slMul,{h[[i]],diff}]]],{i,n}]],2];
 If[opt=!=slDiv[slMul[p[[1]],x0^2],2]||gap=!=slSum[bellman]||gap=!=qgap,Throw[$Failed,"scalarLQR"]];
 <|"horizon"->n,"H"->h,"g"->g,"P"->(slPair/@p),"D"->(slPair/@dd),"K"->(slPair/@k),"optimalControls"->(slPair/@us),"optimalStates"->(slPair/@xs),"candidateStates"->(slPair/@xc),"lambda"->(slPair/@lam),"gradient"->(slPair/@grad),"optimalCost"->slPair[opt],"candidateCost"->slPair[cc],"gap"->slPair[gap],"bellman"->(slPair/@bellman),"quadraticGap"->slPair[qgap]|>],"scalarLQR"];
