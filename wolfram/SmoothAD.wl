(* Bounded smooth expression graph. No evaluation of user strings. *)
BeginPackage["MathKit`SmoothAD`"];
SmoothGraph::usage="SmoothGraph[nodes,inputs,outputs,direction,weights] computes guarded real values and JVP/VJP/HVP.";
Begin["`Private`"];
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
req[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
scalar[x_] := Module[{v},
 req[NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[Abs[stored[x]]<=stored[10.^100]]];
 v=N[x,MachinePrecision];req[NumberQ[v]&&TrueQ[Im[v]==0]&&TrueQ[Abs[stored[v]]<=stored[10.^100]]&&TrueQ[stored[x]==0||Abs[stored[v]]>=stored[10.^-250]]];
 If[stored[v]==0,0.,v]];
idx[x_,l_,h_] := (req[IntegerQ[x]&&l<=x<=h];x);
vec[x_,l_,h_] := (req[ListQ[x]&&l<=Length[x]<=h];scalar/@x);
total[a_] := Module[{s=0.,c=0.,t},Do[t=s+v;c+=If[Abs[s]>=Abs[v],(s-t)+v,(v-t)+s];s=t,{v,a}];scalar[s+c]];
mul[a___] := Module[{xs={a},v=1.},If[AnyTrue[xs,stored[#]==0&],Return[0.]];
 Do[v=v x;req[stored[v]!=0];v=scalar[v],{x,xs}];v];
divide[a_,b_] := Module[{x},req[stored[b]!=0];x=a/b;req[stored[a]==0||stored[x]!=0];scalar[x]];
power[a_,n_] := Module[{v},If[n==0,Return[1.]];req[stored[a]!=0||n>0];v=a^n;
 req[stored[a]==0||stored[v]!=0];scalar[v]];
binary[op_] := MemberQ[{2,3,4,6},op];
graph[nodes_,n_] := Module[{op,a,b,row},
 req[ListQ[nodes]&&1<=Length[nodes]<=128];
 Table[row=nodes[[i]];req[ListQ[row]&&Length[row]==3];{op,a,b}=row;op=idx[op,0,12];
 Which[op==0,a=scalar[a];b=idx[b,0,0],op==1,a=idx[a,0,n-1];b=idx[b,0,0],
 True,a=idx[a,0,i-2];b=Which[binary[op],idx[b,0,i-2],op==12,idx[b,-8,8],True,idx[b,0,0]]];{op,a,b},{i,Length[nodes]}]];
local[op_,a_,b_,k_] := Module[{y,p,q,h,s,c,e},
 Switch[op,
 2,{total[{a,b}],1.,1.,0.,0.,0.},3,{total[{a,-b}],1.,-1.,0.,0.,0.},4,{mul[a,b],b,a,0.,1.,0.},5,{-a,-1.,0.,0.,0.,0.},
 6,y=divide[a,b];p=divide[1,b];q=-divide[y,b];h=-divide[p,b];{y,p,q,0.,h,-divide[mul[2,q],b]},
 7|8,req[Abs[stored[a]]<=2^20];s=scalar[Sin[a]];c=scalar[Cos[a]];If[op==7,{s,c,0.,-s,0.,0.},{c,-s,0.,-c,0.,0.}],
 9,req[Abs[stored[a]]<=230];e=scalar[Exp[a]];{e,e,0.,e,0.,0.},
 10,req[stored[a]>0];p=divide[1,a];{scalar[Log[a]],p,0.,-mul[p,p],0.,0.},
 11,req[stored[a]>0];y=scalar[Sqrt[a]];p=divide[.5,y];{y,p,0.,-divide[mul[.5,p],a],0.,0.},
 12,y=power[a,k];p=If[k==0,0.,mul[k,power[a,k-1]]];h=If[MemberQ[{0,1},k],0.,mul[k(k-1),power[a,k-2]]];{y,p,0.,h,0.,0.},
 _,Throw[$Failed,invalid]]];
SmoothGraph[nodes_,inputs_,outputs_,direction_,weights_] := Catch[Module[
 {x=vec[inputs,1,16],v,g,out,w,values={},tangent={},second={},locals={},op,a,b,ai,j,z,y,p,q,h,k,l,u,r,pending,dpending,ip,dip,adjoints,ta,d,dd,ov,jvp,ds},
 v=vec[direction,Length[x],Length[x]];g=graph[nodes,Length[x]];
 req[ListQ[outputs]&&1<=Length[outputs]<=16];out=(idx[#,0,Length[g]-1]+1)&/@outputs;w=vec[weights,Length[out],Length[out]];
 Do[{op,a,b}=row;If[op<2,
 AppendTo[values,If[op==0,a,x[[a+1]]]];AppendTo[tangent,If[op==0,0.,v[[a+1]]]];AppendTo[second,0.];AppendTo[locals,ConstantArray[0.,6]],
 ai=a+1;j=If[binary[op],b+1,ai];z=local[op,values[[ai]],values[[j]],b];{y,p,q,h,k,l}=z;{u,r}=tangent[[{ai,j}]];
 AppendTo[values,y];AppendTo[tangent,total[{mul[p,u],mul[q,r]}]];
 AppendTo[second,total[{mul[p,second[[ai]]],mul[q,second[[j]]],mul[h,u,u],mul[2,k,u,r],mul[l,r,r]}]];AppendTo[locals,z]],{row,g}];
 pending=ConstantArray[{},Length[g]];dpending=pending;ip=ConstantArray[{},Length[x]];dip=ip;adjoints=ConstantArray[0.,Length[g]];ta=adjoints;
 Do[AppendTo[pending[[out[[i]]]],w[[i]]],{i,Length[out]}];
 Do[d=total[pending[[i]]];dd=total[dpending[[i]]];adjoints[[i]]=d;ta[[i]]=dd;{op,a,b}=g[[i]];
 If[op!=0,ai=a+1;If[op==1,AppendTo[ip[[ai]],d];AppendTo[dip[[ai]],dd],
 {y,p,q,h,k,l}=locals[[i]];j=If[binary[op],b+1,ai];{u,r}=tangent[[{ai,j}]];
 AppendTo[pending[[ai]],mul[d,p]];dpending[[ai]]=Join[dpending[[ai]],{mul[dd,p],mul[d,h,u],mul[d,k,r]}];
 If[binary[op],AppendTo[pending[[j]],mul[d,q]];dpending[[j]]=Join[dpending[[j]],{mul[dd,q],mul[d,k,u],mul[d,l,r]}]]]],{i,Length[g],1,-1}];
 ov=values[[out]];jvp=tangent[[out]];ds=second[[out]];
 <|"values"->values,"tangent"->tangent,"second"->second,"adjoints"->adjoints,"tangentAdjoints"->ta,"outputValues"->ov,"jvp"->jvp,
 "directionalSecond"->ds,"vjp"->(total/@ip),"hvp"->(total/@dip),"weightedValue"->total[MapThread[mul,{ov,w}]],"weightedDirectionalSecond"->total[MapThread[mul,{ds,w}]]|>],invalid];
End[];EndPackage[];
