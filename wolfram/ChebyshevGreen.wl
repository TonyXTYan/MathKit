(* Source-only actual Chebyshev–Lobatto collocation using inherited pivoted LU. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"PivotedFactorizations.wl"}]];
ClearAll[chebyshevLobatto,chebyshevDifferentiate,chebyshevDirichletBvp,dirichletGreen,dirichletHomogeneousLift,greenDerivativeJump,cgStored,cgNeed,cgInt,cgReal,cgAmplitude,cgParam,cgValues,cgSum,cgDot,cgNorm,cgMatrixNorm,cgNode,cgDiff,cgWeight,cgGrid,cgDerivative,cgFailure,cgScaledSolve,cgCondition,cgAffine,cgEm1,cgSinhc,cgSinhRatio];
cgStored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
cgNeed[q_]:=If[!TrueQ[q],Throw[$Failed,"chebyshevGreen"]];
cgInt[x_,a_,b_]:=(cgNeed[IntegerQ[x]&&a<=x<=b];x);
cgReal[x_,a_,b_]:=Module[{v},cgNeed[NumberQ[x]&&TrueQ[cgStored[Im[x]]==0]&&TrueQ[cgStored[a]<=cgStored[x]<=cgStored[b]]];v=N[x,MachinePrecision];cgNeed[MachineNumberQ[v]&&Head[v]===Real&&TrueQ[cgStored[a]<=cgStored[v]<=cgStored[b]]&&TrueQ[cgStored[x]==0||cgStored[v]!=0]];v];
cgAmplitude[x_]:=Module[{v=cgReal[x,-1.*^100,1.*^100]},cgNeed[cgStored[v]==0||Abs[cgStored[v]]>=cgStored[1.*^-100]];v];
cgParam[k_]:=Module[{v=cgReal[k,0,64]},cgNeed[cgStored[v]==0||cgStored[v]>=2^-200];v];
cgValues[a_,n_]:=(cgNeed[ListQ[a]&&Length[a]==n];cgAmplitude /@ a);
cgSum[a_]:=N[Total[cgStored /@ a],MachinePrecision];
cgDot[a_,b_,offset_:0.,sign_:1]:=N[cgStored[offset]+sign Total[(cgStored /@ a)(cgStored /@ b)],MachinePrecision];
cgNorm[a_]:=Max[Abs[cgStored[#]]& /@ a];
cgMatrixNorm[A_]:=Max[Total[Abs[cgStored[#]]& /@ #]& /@ A];
cgNode[i_,n_]:=Which[i==0,-1.,i==n,1.,2 i==n,0.,3 i==n,-.5,3 i==2 n,.5,True,N[N[Sin[Pi(2 i-n)/(2 n)],80],MachinePrecision]];
cgDiff[i_,j_,n_]:=N[N[2 Sin[Pi Min[i+j,2 n-i-j]/(2 n)] Sin[Pi(i-j)/(2 n)],80],MachinePrecision];
cgWeight[i_,n_]:=(-1)^i If[i==0||i==n,1/2,1];
cgGrid[N0_]:=Module[{n=cgInt[N0,2,64],nodes,D,D2},
 nodes=Table[cgNode[i,n],{i,0,n}];D=Table[If[i==j,0.,N[(cgWeight[j,n]/cgWeight[i,n])/cgStored[cgDiff[i,j,n]]]],{i,0,n},{j,0,n}];
 Do[D[[i,i]]=-cgSum[D[[i]]],{i,n+1}];
 D2=Table[If[i==j,0.,N[2 cgStored[D[[i+1,j+1]]](cgStored[D[[i+1,i+1]]]-1/cgStored[cgDiff[i,j,n]])]],{i,0,n},{j,0,n}];Do[D2[[i,i]]=-cgSum[D2[[i]]],{i,n+1}];
 <|"nodes"->nodes,"D"->D,"D2"->D2|>];
chebyshevLobatto[n_]:=Catch[cgGrid[n],"chebyshevGreen"];
cgDerivative[A_,v_]:=Module[{x=cgStored /@ v},Table[N[Total[Table[If[i==j,0,cgStored[A[[i,j]]](x[[j]]-x[[i]])],{j,Length[v]}]]],{i,Length[v]}]];
chebyshevDifferentiate[samples_,order0_:1]:=Catch[Module[{n,g,v,order=cgInt[order0,1,2]},cgNeed[ListQ[samples]];n=cgInt[Length[samples]-1,2,64];v=cgValues[samples,n+1];g=cgGrid[n];<|"nodes"->g["nodes"],"derivative"->cgDerivative[g[If[order==1,"D","D2"]],v]|>],"chebyshevGreen"];
cgFailure[q_]:=<|"resolved"->False,"reason"->q|>;
cgScaledSolve[f_,b_]:=Module[{n=Length[b],y={},x},Do[AppendTo[y,cgDot[Take[f["L"][[i]],i-1],y,b[[f["permutation"][[i]]+1]],-1]],{i,n}];x=ConstantArray[0.,n];Do[x[[i]]=cgDot[Drop[f["U"][[i]],i],Drop[x,i],y[[i]],-1]/f["U"][[i,i]],{i,n,1,-1}];x];
cgCondition[A_,f_]:=Module[{n=Length[A],cols},cols=Table[cgScaledSolve[f,N[UnitVector[n,j]]],{j,n}];N[cgMatrixNorm[Map[N[cgStored[#]/cgStored[f["scale"]]]&,A,{2}]] cgMatrixNorm[Transpose[cols]]]];
cgAffine[nodes_,l_,r_]:=Module[{L=cgStored[l],R=cgStored[r],exact,g,vis},exact=(L+R+(R-L) #)/2& /@ (cgStored /@ nodes);g=N[exact];g[[1]]=l;g[[-1]]=r;vis=If[R==L,0.,N[Max[Abs[(cgStored /@ g)-exact]]/Abs[R-L]]];{g,vis}];
chebyshevDirichletBvp[forcing_,left0_,right0_,k0_:0]:=Catch[Module[{Nn,n,f,left=cgAmplitude[left0],right=cgAmplitude[right0],k=cgParam[k0],g,D2,ks,scale,lift,lv,A,rhs,solved,cond,ind,correction,u,cn,vis,second,res,ri,bs,cs,back,eq,layer,warning},
 cgNeed[ListQ[forcing]];Nn=cgInt[Length[forcing]-1,2,64];n=Nn-1;f=cgValues[forcing,Nn+1];g=cgGrid[Nn];D2=g["D2"];ks=cgStored[k]^2;scale=Max[cgNorm[f],Abs[cgStored[left]],Abs[cgStored[right]]];If[scale==0,scale=1];
 {lift,lv}=cgAffine[g["nodes"],left,right];If[cgStored[lv]>10^-6,Return[cgFailure["boundary lift reconstruction unresolved"]]];
 A=Table[N[-cgStored[D2[[i+1,j+1]]]+If[i==j,ks,0]],{i,n},{j,n}];rhs=Table[N[(cgStored[f[[i]]]-ks cgStored[lift[[i]]])/scale],{i,2,Nn}];solved=SolvePivotedLU[A,rhs];If[!AssociationQ[solved],Return[cgFailure["pivoted LU unresolved"]]];
 cond=cgCondition[A,solved["factor"]];ind=N[64 n 2^-52 cgStored[cond]];If[cgStored[ind]>10^-3,Return[cgFailure["conditioning unresolved"]]];
 correction=Join[{0.},N[scale (cgStored /@ solved["coefficients"])],{0.}];u=N[(cgStored /@ lift)+(cgStored /@ correction)];u[[1]]=left;u[[-1]]=right;cn=cgNorm[correction];vis=If[cn==0,0.,N[Max[Abs[(cgStored /@ u)-(cgStored /@ lift)-(cgStored /@ correction)]]/cn]];If[cgStored[vis]>10^-6,Return[cgFailure["solution reconstruction unresolved"]]];
 second=cgDerivative[D2,u];res=Table[N[cgStored[f[[i]]]+cgStored[second[[i]]]-ks cgStored[u[[i]]]],{i,2,Nn}];ri=cgNorm[res];bs=cgMatrixNorm[D2] cgNorm[u]+ks cgNorm[u]+cgNorm[f[[2;;Nn]]];cs=Max[cgNorm[f[[2;;Nn]]],(1+ks) cgNorm[u]];back=If[bs==0,0.,N[ri/bs]];eq=If[cs==0,0.,N[ri/cs]];
 If[cgStored[back]>64(Nn+1)2^-52||cgStored[eq]>10^-7,Return[cgFailure["collocation residual unresolved"]]];
 layer=If[cgStored[k]==0,Null,Count[g["nodes"][[2;;Nn]],_?(1+cgStored[#]<=1/cgStored[k]&)] ];warning=cgStored[k]>1&&layer<4;
 <|"resolved"->True,"nodes"->g["nodes"],"values"->u,"boundaryLayerNodes"->layer,"boundaryLayerWarning"->warning,"affineLift"->lift,"correction"->correction,"residual"->res,"residualInfinity"->N[ri],"backwardResidual"->back,"equationResidual"->eq,"conditionEstimate"->cond,"conditionIndicator"->ind,"boundaryLiftVisibility"->lv,"correctionVisibility"->vis,"parentBackwardError"->solved["backwardError"],"parentFactorResidual"->solved["factor"]["factorResidual"],"parentGrowthFactor"->solved["factor"]["growthFactor"]|>],"chebyshevGreen"];
cgEm1[x_]:=N[Exp[N[cgStored[x],120]]-1,MachinePrecision];
dirichletGreen[x0_,s0_,k0_:0]:=Catch[Module[{x=cgReal[x0,-1,1],s=cgReal[s0,-1,1],k=cgParam[k0],a,b},a=Min[cgStored[x],cgStored[s]]+1;b=1-Max[cgStored[x],cgStored[s]];If[a==0||b==0,Return[0.]];If[cgStored[k]==0,Return[N[a b/2]]];N[Exp[-cgStored[k] Abs[cgStored[x]-cgStored[s]]]/2 (-cgStored[cgEm1[-2 cgStored[k] a]])(-cgStored[cgEm1[-2 cgStored[k] b]])/(cgStored[k](-cgStored[cgEm1[-4 cgStored[k]]]))]],"chebyshevGreen"];
cgSinhc[x_]:=Module[{a=Abs[cgStored[x]],q},If[a<1/10^4,q=a^2;N[1+q/6+q^2/120],N[Sinh[a]/a]]];
cgSinhRatio[a_,k_]:=Which[a==0,0.,a==2,1.,True,N[Exp[k(a-2)](-cgStored[cgEm1[-2 k a]])/(-cgStored[cgEm1[-4 k]])]];
dirichletHomogeneousLift[x0_,left0_,right0_,k0_:0]:=Catch[Module[{x=cgStored[cgReal[x0,-1,1]],l=cgStored[cgAmplitude[left0]],r=cgStored[cgAmplitude[right0]],k=cgStored[cgParam[k0]],er,of,e,o,v,mass,a,b,m},
 If[x==-1,Return[N[l]]];If[x==1,Return[N[r]]];er=If[k==0,1,N[Cosh[k x]/Cosh[k]]];of=If[k==0,1,cgSinhc[k x]/cgSinhc[k]];
 e=(l+r)cgStored[er]/2;o=(r-l)x cgStored[of]/2;v=e+o;mass=Abs[e]+Abs[o];If[k!=0,a=l cgStored[cgSinhRatio[1-x,k]];b=r cgStored[cgSinhRatio[1+x,k]];m=Abs[a]+Abs[b];If[m<mass,v=a+b;mass=m];cgNeed[mass==0||Abs[v]>64000 (1+k) 2^-52 mass]];N[v]],"chebyshevGreen"];
greenDerivativeJump[s0_,k0_:0]:=Catch[Module[{s=cgStored[cgReal[s0,-1,1]],k=cgStored[cgParam[k0]],a,b,d,l,r},cgNeed[-1<s<1];a=s+1;b=1-s;If[k==0,Return[<|"leftDerivative"->N[b/2],"rightDerivative"->N[-a/2],"jump"->-1.|>]];d=-cgStored[cgEm1[-4 k]];l=N[(1+Exp[-2 k a])(-cgStored[cgEm1[-2 k b]])/(2 d)];r=N[-(-cgStored[cgEm1[-2 k a]])(1+Exp[-2 k b])/(2 d)];<|"leftDerivative"->l,"rightDerivative"->r,"jump"->N[cgStored[r]-cgStored[l]]|>],"chebyshevGreen"];
