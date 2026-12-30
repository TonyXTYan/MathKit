BeginPackage["MathKit`GrassmannKoszul`"];
GrassmannAlgebra::usage="Exact bounded exterior product, graded commutator, Berezin extraction and contraction identities.";
KoszulComplex::usage="Exact rational Koszul complex and contracting homotopy numerator certificate.";
KoszulChainComposition::usage="Exact monomial-generator chain maps and composition.";
Begin["`Private`"];
valid[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
vec[a_,n_,lo_,hi_]:=ListQ[a]&&Length[a]==n&&AllTrue[a,valid[#,lo,hi]&];
cov[v_]:=ListQ[v]&&1<=Length[v]<=4&&vec[v,Length[v],-16,16];
pop[m_]:=DigitCount[m,2,1];
sgn[a_,b_]:=(-1)^Sum[If[BitGet[a,i]==1,pop[BitAnd[b,2^i-1]],0],{i,0,3}];
unit[n_,k_]:=ReplacePart[ConstantArray[0,n],k+1->1];
sparse[a_]:=Select[MapIndexed[{First[#2]-1,#1}&,a],Last[#]!=0&];
zeroQ[a_]:=AllTrue[a,#==0&];
wedge[a_,b_]:=Module[{r=ConstantArray[0,Length[a]]},
 Do[If[BitAnd[i,j]==0,r[[BitOr[i,j]+1]]+=sgn[i,j] a[[i+1]] b[[j+1]]],{i,0,Length[a]-1},{j,0,Length[b]-1}];r];
gradedSwap[a_,b_]:=Module[{r=ConstantArray[0,Length[a]]},
 Do[If[BitAnd[i,j]==0,r[[BitOr[i,j]+1]]+=(-1)^(pop[i]pop[j]) sgn[j,i] a[[i+1]] b[[j+1]]],{i,0,Length[a]-1},{j,0,Length[b]-1}];r];
delta[a_,v_]:=Module[{r=ConstantArray[0,Length[a]]},
 Do[If[BitGet[m,i]==1,r[[BitXor[m,2^i]+1]]+=(-1)^pop[BitAnd[m,2^i-1]] v[[i+1]] a[[m+1]]],{m,0,Length[a]-1},{i,0,Length[v]-1}];r];
parity[a_]:=MapIndexed[(-1)^pop[First[#2]-1] #1&,a];
GrassmannAlgebra[v_,a_,b_]:=Module[{d,p,s,g,da,db,dp,rhs,dda,ddb},
 If[!cov[v],Return[$Failed]];d=2^Length[v];If[!vec[a,d,-16,16]||!vec[b,d,-16,16],Return[$Failed]];
 p=wedge[a,b];s=gradedSwap[a,b];g=p-s;da=delta[a,v];db=delta[b,v];dp=delta[p,v];rhs=wedge[da,b]+wedge[parity[a],db];dda=delta[da,v];ddb=delta[db,v];
 If[!zeroQ[g]||dp=!=rhs||!zeroQ[dda]||!zeroQ[ddb],Return[$Failed]];
 <|"product"->p,"gradedSwapped"->s,"gradedCommutator"->g,"dLeft"->da,"dRight"->db,"dProduct"->dp,"leibnizRhs"->rhs,"dSquaredLeft"->dda,"dSquaredRight"->ddb,"berezin"->{Last[a],Last[b],Last[p],Last[da],Last[db]}|>];
KoszulComplex[v_]:=Catch[Module[{d,size,positions,pivot,grades,differential,h=Null,hs=Null,e,a,dimensions,ranks,betti},
 If[!cov[v],Throw[$Failed,koszulFailure]];d=Length[v];size=2^d;positions=Position[v,_?(#!=0&),{1},1];pivot=If[positions==={},Null,First[First[positions]]-1];
 grades=Table[Select[Range[0,size-1],pop[#]==k&],{k,0,d}];differential=Map[(sparse[delta[unit[size,#],v]]&/@#)&,grades];
 Do[If[!zeroQ[delta[delta[unit[size,m],v],v]],Throw[$Failed,koszulFailure]],{m,0,size-1}];
 If[pivot=!=Null,e=unit[size,2^pivot];hs=v[[pivot+1]];h=Map[(sparse[wedge[e,unit[size,#]]]&/@#)&,grades];
  Do[a=unit[size,m];If[delta[wedge[e,a],v]+wedge[e,delta[a,v]]=!=hs a,Throw[$Failed,koszulFailure]],{m,0,size-1}]];
 dimensions=Length/@grades;ranks=Table[If[pivot===Null||k==0,0,Binomial[d-1,k-1]],{k,0,d}];
 betti=dimensions-ranks-RotateLeft[Append[ranks,0]][[1;;d+1]];
 <|"grades"->grades,"dimensions"->dimensions,"differential"->differential,"ranks"->ranks,"betti"->betti,"exact"->zeroQ[betti],"euler"->Total[Table[(-1)^k dimensions[[k+1]],{k,0,d}]],"pivot"->pivot,"homotopyScale"->hs,"homotopyNumerators"->h|>],koszulFailure];
arrow[g_,d_]:=ListQ[g]&&Length[g]==d&&AllTrue[g,ListQ[#]&&Length[#]==2&&valid[First[#],0,d-1]&&valid[Last[#],-4,4]&];
bladeMap[g_,m_]:=Catch[Module[{mask=0,c=1,j,f,b},
 Do[If[BitGet[m,i]==1,{j,f}=g[[i+1]];b=2^j;If[f==0||BitAnd[mask,b]!=0,Throw[{0,0},zeroBlade]];
  c*=f sgn[mask,b];mask=BitOr[mask,b]],{i,0,Length[g]-1}];{mask,c}],zeroBlade];
applyMap[a_,g_]:=Module[{r=ConstantArray[0,Length[a]],k,c},Do[{k,c}=bladeMap[g,m];r[[k+1]]+=a[[m+1]] c,{m,0,Length[a]-1}];r];
compatible[v_,w_,g_]:=And@@Table[v[[i]]==g[[i,2]]w[[g[[i,1]]+1]],{i,Length[v]}];
KoszulChainComposition[v_,w_,u_,first_,second_]:=Catch[Module[{d,size,gen,a,b,g,q,x},
 If[!cov[v],Throw[$Failed,mapFailure]];d=Length[v];size=2^d;
 If[!vec[w,d,-16,16]||!vec[u,d,-16,16]||!arrow[first,d]||!arrow[second,d]||!compatible[v,w,first]||!compatible[w,u,second],Throw[$Failed,mapFailure]];
 gen=({second[[#[[1]]+1,1]],#[[2]] second[[#[[1]]+1,2]]}&/@first);
 a=Table[bladeMap[first,m],{m,0,size-1}];b=Table[bladeMap[second,m],{m,0,size-1}];g=Table[bladeMap[gen,m],{m,0,size-1}];
 q=Table[With[{p=b[[e[[1]]+1]],c=e[[2]]},If[c p[[2]]==0,{0,0},{p[[1]],c p[[2]]}]],{e,a}];
 Do[x=unit[size,m];If[delta[applyMap[x,first],w]=!=applyMap[delta[x,v],first]||delta[applyMap[x,second],u]=!=applyMap[delta[x,w],second]||
   delta[applyMap[x,gen],u]=!=applyMap[delta[x,v],gen]||g[[m+1]]=!=q[[m+1]],Throw[$Failed,mapFailure]],{m,0,size-1}];
 <|"firstBladeMap"->a,"secondBladeMap"->b,"compositeGenerators"->gen,"compositeBladeMap"->g,"sequentialBladeMap"->q,"commuting"->True|>],mapFailure];
End[];EndPackage[];
