(* Bounded deterministic tiled matrix and scan, scalar source reference. *)
BeginPackage["MathKit`TiledMatrix`"];
TiledMatmul::usage="TiledMatmul[a,b,m,k,n,tile] gives row-major compensated matrix product.";
DeterministicReduction::usage="DeterministicReduction[x] returns sequential, fixed-tree and accurate sums.";
DeterministicScan::usage="DeterministicScan[x] returns tree and accurate inclusive scans.";
Begin["`Private`"];
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
req[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
scalar[x_] := Module[{v},req[NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[Abs[stored[x]]<=2^450]];v=N[x,MachinePrecision];
 req[NumberQ[v]&&TrueQ[Abs[stored[v]]<=2^450]&&TrueQ[stored[x]==0||Abs[stored[v]]>=2^-450]];If[stored[v]==0,0.,v]];
count[x_,l_,h_] := (req[IntegerQ[x]&&l<=x<=h];x);
vec[x_,n_] := (req[ListQ[x]&&Length[x]==n];scalar/@x);
pair[a_,b_] := Module[{p=a b},{p,N[stored[a] stored[b]-stored[p],MachinePrecision]}];
accum[s_,c_,v_] := Module[{t=s+v},{t,c+If[Abs[s]>=Abs[v],(s-t)+v,(v-t)+s]}];
exactDot[a_,b_,k_,n_,i_,j_] := N[Total[Table[stored[a[[i k+h+1]]] stored[b[[h n+j+1]]],{h,0,k-1}]],MachinePrecision];
TiledMatmul[a_,b_,m_,k_,n_,tile_:32] := Catch[Module[{mm=count[m,1,512],kk=count[k,1,512],nn=count[n,1,512],tt=count[tile,1,64],aa,bb,s,c,mass,ip,bp,o,p,e,av,x,recovered=0},
 aa=vec[a,mm kk];bb=vec[b,kk nn];s=ConstantArray[0.,mm nn];c=s;mass=s;
 Do[av=aa[[i kk+h+1]];Do[o=i nn+j+1;{p,e}=pair[av,bb[[h nn+j+1]]];{s[[o]],c[[o]]}=accum[s[[o]],c[[o]],p];{s[[o]],c[[o]]}=accum[s[[o]],c[[o]],e];mass[[o]]+=Abs[p],{j,jj,Min[jj+tt,nn]-1}],
 {ii,0,mm-1,tt},{jj,0,nn-1,tt},{hh,0,kk-1,tt},{i,ii,Min[ii+tt,mm]-1},{h,hh,Min[hh+tt,kk]-1}];
 Do[x=s[[o]]+c[[o]];If[stored[mass[[o]]]>0&&Abs[stored[x]]<=stored[mass[[o]]] stored[10.^-8],x=exactDot[aa,bb,kk,nn,Quotient[o-1,nn],Mod[o-1,nn]];recovered++];s[[o]]=If[stored[x]==0,0.,x],{o,Length[s]}];
 <|"values"->s,"rows"->mm,"cols"->nn,"products"->mm kk nn,"recovered"->recovered,"mode"->"scalar","workers"->1|>],invalid];
input[x_] := (req[ListQ[x]];count[Length[x],1,1048576];vec[x,Length[x]]);
tree[x_] := Module[{len=1,v,step=1},While[len<Length[x],len*=2];v=PadRight[x,len,0.];
 While[step<len,Do[v[[j]]=v[[j-step]]+v[[j]],{j,2 step,len,2 step}];step*=2];v];
DeterministicReduction[values_] := Catch[Module[{x=input[values],v,sequential=0.,accurate},v=tree[x];Do[sequential+=t,{t,x}];accurate=N[Total[stored/@x],MachinePrecision];
 <|"sequential"->If[stored[sequential]==0,0.,sequential],"tree"->If[stored[Last[v]]==0,0.,Last[v]],"accurate"->accurate,"treeAdds"->Length[v]-1|>],invalid];
DeterministicScan[values_] := Catch[Module[{x=input[values],v,len,step,t,exact=0,result={},accurate={}},v=tree[x];len=Length[v];v[[-1]]=0.;step=Quotient[len,2];
 While[step>=1,Do[t=v[[j-step]];v[[j-step]]=v[[j]];v[[j]]+=t,{j,2 step,len,2 step}];step=Quotient[step,2]];
 Do[t=v[[i]]+x[[i]];AppendTo[result,If[stored[t]==0,0.,t]];exact+=stored[x[[i]]];AppendTo[accurate,N[exact,MachinePrecision]],{i,Length[x]}];
 <|"tree"->result,"accurate"->accurate,"treeAdds"->2(len-1)+Length[x]|>],invalid];
End[];EndPackage[];
