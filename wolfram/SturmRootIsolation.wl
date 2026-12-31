BeginPackage["SturmRootIsolation`"];
SturmRootCount::usage="SturmRootCount[coefficients,ln,ld,rn,rd] counts distinct roots on bounded exact rational intervals.";
IsolateSturmRoots::usage="IsolateSturmRoots[coefficients,left,right,depth] produces exact points and dyadic open root intervals.";
Begin["`Private`"];
tag=Unique["SturmError"];
fail[s_]:=Throw[Failure["SturmDomain",<|"MessageTemplate"->s|>],tag];
cap=2^35;
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail["bounded integer"]];
trim[p_]:=Module[{r=p},While[Length[r]>1&&Last[r]==0,r=Most[r]];r];
zero[p_]:=p==={0};
primitive[p_,positive_:False]:=Module[{r=trim[p],g},
 If[zero[r],Return[r]];g=Apply[GCD,Abs[r]];r=Map[Quotient[#,g]&,r];
 If[positive&&Last[r]<0,r=-r];If[AnyTrue[r,Abs[#]>cap&],fail["primitive coefficient cap"]];r];
poly[p_]:=Module[{c},If[!ListQ[p]||!(1<=Length[p]<=5),fail["degree at most four"]];
 c=trim[Map[bounded[#,-1000,1000]&,p]];If[zero[c],fail["zero polynomial"]];c];
deriv[p_]:=If[Length[p]==1,{0},Table[(j-1) p[[j]],{j,2,Length[p]}]];
prem[a_,b_]:=Module[{r=primitive[a],l,s,k,t,out,v,steps=0},
 If[zero[b],fail["zero divisor"]];l=Last[b];s=Sign[l];
 While[!zero[r]&&Length[r]>=Length[b],k=Length[r]-Length[b];t=Last[r];out=Abs[l] r;
 Do[out[[j+k]]-=s t b[[j]],{j,Length[b]}];v=primitive[out];
 If[!zero[v]&&Length[v]>=Length[r],fail["pseudo degree"]];r=v;steps++;If[steps>5,fail["pseudo fuel"]]];r];
pgcd[x_,y_]:=Module[{a=primitive[x,True],b=primitive[y,True],r,steps=0},
 While[!zero[b],r=primitive[prem[a,b],True];a=b;b=r;steps++;If[steps>5,fail["gcd fuel"]]];a];
eqquot[a_,b_]:=Module[{r=a,out=ConstantArray[0,Max[1,Length[a]-Length[b]+1]],l=Last[b],k,t,v,steps=0},
 While[!zero[r]&&Length[r]>=Length[b],k=Length[r]-Length[b];t=Last[r];If[Mod[t,l]!=0,fail["nonintegral quotient"]];
 v=Quotient[t,l];out[[k+1]]=v;Do[r[[j+k]]-=v b[[j]],{j,Length[b]}];r=trim[r];
 If[AnyTrue[r,Abs[#]>cap&],fail["quotient intermediate cap"]];steps++;If[steps>5,fail["quotient fuel"]]];
 If[!zero[r],fail["nonzero quotient remainder"]];primitive[out,True]];
prepare[c_]:=Module[{original=poly[c],p,g,sf,chain,r},
 p=primitive[original,True];g=pgcd[p,deriv[p]];sf=eqquot[p,g];chain={sf};
 If[Length[sf]>1,AppendTo[chain,primitive[deriv[sf]]];
 While[Length[Last[chain]]>1,r=prem[chain[[-2]],Last[chain]];If[zero[r],fail["zero Sturm remainder"]];
 AppendTo[chain,primitive[-r]];If[Length[chain]>5,fail["Sturm fuel"]]]];{original,sf,g,chain}];
evalnum[p_,n_,d_]:=Module[{v=Last[p],power=d},
 Do[v=v n+p[[j]] power;power*=d,{j,Length[p]-1,1,-1}];v];
sideSign[p_,n_,d_,side_]:=Module[{r=p,k=0,v=evalnum[p,n,d]},
 While[v==0,r=deriv[r];k++;If[zero[r]||k>4,fail["zero Sturm member"]];v=evalnum[r,n,d]];
 Sign[v] If[side<0&&OddQ[k],-1,1]];
variation[chain_,n_,d_,side_]:=Module[{s=Map[sideSign[#,n,d,side]&,chain]},
 {s,Count[Partition[s,2,1],{a_,b_}/;a!=b]}];
endpoint[n_,d_]:=Module[{nn=bounded[n,-1048576,1048576],dd=bounded[d,1,65536]},
 If[Abs[nn]>16 dd,fail["endpoint outside interval"]];{nn,dd}];
q[a_,b_]:=Module[{g=GCD[a,b]},ToString/@{Quotient[a,g],Quotient[b,g]}];
rc[p_,l_,ld_,r_,rd_]:=Module[{ls,lv,rs,rv,op,left,right,closed},
 If[l rd>=r ld,fail["strict order"]];{ls,lv}=variation[p[[4]],l,ld,1];{rs,rv}=variation[p[[4]],r,rd,-1];
 op=lv-rv;left=evalnum[p[[2]],l,ld]==0;right=evalnum[p[[2]],r,rd]==0;closed=op+Boole[left]+Boole[right];
 If[op<0||closed>Length[p[[2]]]-1,fail["count invariant"]];
 <|"left"->q[l,ld],"right"->q[r,rd],"leftLimitSigns"->ls,"rightLimitSigns"->rs,"leftVariation"->lv,"rightVariation"->rv,"openCount"->op,"leftRoot"->left,"rightRoot"->right,"closedCount"->closed|>];
meta[p_]:=<|"squareFreeCoefficients"->(ToString/@p[[2]]),"gcdCoefficients"->(ToString/@p[[3]]),"gcdDegree"->(Length[p[[3]]]-1),"sturmChain"->Map[ToString,p[[4]],{2}],"distinctRoots"->True|>;
SturmRootCount[c_,ln_,ld_,rn_,rd_]:=Catch[Module[{p=prepare[c],lo=endpoint[ln,ld],hi=endpoint[rn,rd]},
 Join[meta[p],rc[p,lo[[1]],lo[[2]],hi[[1]],hi[[2]]],<|"certificateValid"->True|>]],tag];
multiplicity[p_,n_,d_]:=Module[{a=p[[1]],k=0},While[evalnum[a,n,d]==0,a=deriv[a];k++;If[zero[a]||k>4,fail["multiplicity fuel"]]];k];
IsolateSturmRoots[c_,left_,right_,depth_]:=Catch[Module[{p=prepare[c],l=bounded[left,-16,16],r=bounded[right,-16,16],target=bounded[depth,1,16],root,points={},intervals={},visited=0,point,visit},
 root=rc[p,l,1,r,1];point[n_,d_]:=AppendTo[points,<|"point"->q[n,d],"multiplicity"->multiplicity[p,n,d]|>];
 visit[a_,b_,d_,level_,co_]:=Module[{m,den,lo,hi,cl,cr,mid},
 If[co["openCount"]==0,Return[]];visited++;If[visited>4(target+1),fail["isolation fuel"]];
 If[level==target,AppendTo[intervals,Join[co,<|"depth"->level,"status"->If[co["openCount"]==1,"isolated","unresolved-cluster"]|>]];Return[]];
 m=a+b;den=2d;lo=2a;hi=2b;cl=rc[p,lo,den,m,den];cr=rc[p,m,den,hi,den];mid=cl["rightRoot"];
 If[mid=!=cr["leftRoot"]||cl["openCount"]+cr["openCount"]+Boole[mid]!=co["openCount"],fail["split conservation"]];
 visit[lo,m,den,level+1,cl];If[mid,point[m,den]];visit[m,hi,den,level+1,cr]];
 If[root["leftRoot"],point[l,1]];visit[l,r,1,0,root];If[root["rightRoot"],point[r,1]];
 If[Length[points]+Total[Map[#["openCount"]&,intervals]]!=root["closedCount"],fail["isolation conservation"]];
 Join[meta[p],root,<|"depth"->target,"visited"->visited,"points"->points,"intervals"->intervals,"status"->If[AnyTrue[intervals,#["openCount"]>1&],"unresolved-clusters","isolated"],"certificateValid"->True|>]],tag];
End[];EndPackage[];
