BeginPackage["MathKit`SimplicialHomology`"];
SimplicialHomology::usage="Exact oriented 0-2D simplicial boundaries and GF(2) representative certificates.";
SimplicialCircleDegree::usage="Exact signed degree of an explicitly closed simplicial edge path into an oriented circle.";
Begin["`Private`"];
valid[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
arr[a_,lo_,hi_]:=ListQ[a]&&lo<=Length[a]<=hi;
closure[fs_]:=Module[{f},
 If[!arr[fs,0,32]||!AllTrue[fs,arr[#,1,3]&&AllTrue[#,valid[#,0,31]&]&&DuplicateFreeQ[#]&],Return[$Failed]];
 f=Flatten[(Subsets[Sort[#],{1,Length[#]}]&/@fs),1];Table[Sort[DeleteDuplicates[Select[f,Length[#]==k&]]],{k,1,3}]];
boundary[dom_,rng_]:=Table[SortBy[Table[{First[FirstPosition[rng,Delete[v,i]]]-1,(-1)^(i-1)},{i,Length[v]}],First],{v,dom}];
chainOK[b1_,b2_,n_]:=AllTrue[b2,Function[col,Module[{v=ConstantArray[0,n]},Do[Do[v[[e[[1]]+1]]+=p[[2]] e[[2]],{e,b1[[p[[1]]+1]]}],{p,col}];AllTrue[v,#==0&]]]];
bit[i_]:=BitShiftLeft[1,i];
mask[col_]:=Total[bit/@(First/@col)];
support[x_,n_]:=Select[Range[0,n-1],BitGet[x,#]==1&];
place[m_,basis_,c_:0]:=Module[{v=m,b=basis,combo=c,ok=False},
 Do[If[BitGet[v,p]==1,If[b[[p+1]]===Null,b[[p+1]]={v,combo};ok=True;Break[],v=BitXor[v,b[[p+1,1]]];combo=BitXor[combo,b[[p+1,2]]]]],{p,Length[b]-1,0,-1}];
 {ok,combo,b}];
reduce[cols_,n_]:=Module[{b=ConstantArray[Null,n],image={},kernel={},z},
 Do[z=place[cols[[j]],b,bit[j-1]];b=z[[3]];If[z[[1]],AppendTo[image,cols[[j]]],AppendTo[kernel,z[[2]]]],{j,Length[cols]}];{image,kernel}];
SimplicialHomology[fs_]:=Catch[Module[{simp,n,b1,b2,red,H={},C={},B={},betti={},pivot,image,kernel,rep,z,euler},
 simp=closure[fs];If[simp===$Failed,Throw[$Failed,homologyFailure]];n=Length/@simp;
 b1=boundary[simp[[2]],simp[[1]]];b2=boundary[simp[[3]],simp[[2]]];If[!chainOK[b1,b2,n[[1]]],Throw[$Failed,homologyFailure]];
 red={reduce[ConstantArray[0,n[[1]]],0],reduce[mask/@b1,n[[1]]],reduce[mask/@b2,n[[2]]],reduce[{},n[[3]]]};
 Do[pivot=ConstantArray[Null,n[[k]]];image=red[[k+1,1]];kernel=red[[k,2]];rep={};
  Do[z=place[m,pivot];pivot=z[[3]];If[!z[[1]],Throw[$Failed,homologyFailure]],{m,image}];
  Do[z=place[m,pivot];pivot=z[[3]];If[z[[1]],AppendTo[rep,m]],{m,kernel}];
  If[Length[rep]!=n[[k]]-Length[red[[k,1]]]-Length[image],Throw[$Failed,homologyFailure]];
  AppendTo[H,support[#,n[[k]]]&/@rep];AppendTo[C,support[#,n[[k]]]&/@kernel];AppendTo[B,support[#,n[[k]]]&/@image];AppendTo[betti,Length[rep]],{k,1,3}];
 euler=n.{1,-1,1};If[euler!=betti.{1,-1,1},Throw[$Failed,homologyFailure]];
 <|"simplices"->simp,"boundaryMatrices"->{b1,b2},"ranks"->{Length[red[[2,1]]],Length[red[[3,1]]]},"betti"->betti,"euler"->euler,"cycleBasis"->C,"boundaryBasis"->B,"homologyRepresentatives"->H|>],homologyFailure];
SimplicialCircleDegree[n_,p_]:=Catch[Module[{steps={},coef,a,b,net,d},
 If[!valid[n,3,32]||!arr[p,2,257]||!AllTrue[p,valid[#,0,n-1]&]||First[p]!=Last[p],Throw[$Failed,degreeFailure]];
 coef=ConstantArray[0,n];
 Do[{a,b}=p[[{i,i+1}]];Which[a==b,AppendTo[steps,0],Mod[a+1,n]==b,AppendTo[steps,1];coef[[a+1]]++,Mod[b+1,n]==a,AppendTo[steps,-1];coef[[b+1]]--,True,Throw[$Failed,degreeFailure]],{i,Length[p]-1}];
 net=Total[steps];d=net/n;If[!IntegerQ[d]||!AllTrue[coef,#==d&],Throw[$Failed,degreeFailure]];
 <|"steps"->steps,"edgeCoefficients"->coef,"degree"->d,"collapsedEdges"->Count[steps,0],"netSteps"->net|>],degreeFailure];
End[];EndPackage[];
