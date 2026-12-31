(* Source-only bounded P1 triangle assembly and solve; inherited pivoted LU. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"PivotedFactorizations.wl"}]];
ClearAll[fem2dAssemble,fem2dSolve,f2Stored,f2Need,f2Int,f2Real,f2Amp,f2Vec,f2Norm,f2RowNorm,f2Action,f2Affine,f2FactorSolve,f2Condition,f2SourceWork,f2StiffnessEnergy,f2Failure];
f2Stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
f2Need[q_]:=If[!TrueQ[q],Throw[$Failed,"fem2d"]];
f2Int[x_,a_,b_]:=(f2Need[IntegerQ[x]&&a<=x<=b];x);
f2Real[x_,a_,b_]:=Module[{v},f2Need[NumberQ[x]&&TrueQ[f2Stored[Im[x]]==0]&&TrueQ[f2Stored[a]<=f2Stored[x]<=f2Stored[b]]];v=N[x,MachinePrecision];f2Need[MachineNumberQ[v]&&Head[v]===Real&&TrueQ[f2Stored[a]<=f2Stored[v]<=f2Stored[b]]&&TrueQ[f2Stored[x]==0||f2Stored[v]!=0]];v];
f2Amp[x_]:=Module[{v=f2Real[x,-1.*^100,1.*^100]},f2Need[f2Stored[v]==0||Abs[f2Stored[v]]>=f2Stored[1.*^-100]];v];
f2Vec[v_,n_,f_]:=(f2Need[ListQ[v]&&Length[v]==n];f /@ v);
f2Norm[v_]:=Max[Abs[f2Stored[#]]& /@ v];
f2RowNorm[A_]:=Max[Total[Abs[f2Stored[#]]& /@ #]& /@ A];
fem2dAssemble[nx0_,ny0_,lx0_,ly0_,tensor_,source_,orientation0_:0]:=Catch[Module[{nx=f2Int[nx0,2,10],ny=f2Int[ny0,2,10],lx=f2Real[lx0,1/4,4],ly=f2Real[ly0,1/4,4],orientation=f2Int[orientation0,0,2],a,b,c,hx,hy,area,n,f,fs,nodes,free,triangles={},localElements={},K,terms,localLoad={},p,q,r,s,flip,xy,g,ke,ids,value,ll,t,x,y,z,w},
 {a,b,c}=f2Stored /@ f2Vec[tensor,3,f2Real[#,-8,8]&];f2Need[a>=1/8&&c>=1/8&&a c-b^2>10^-6 a c];
 hx=f2Stored[lx]/nx;hy=f2Stored[ly]/ny;area=hx hy/2;n=(nx+1)(ny+1);f=f2Vec[source,n,f2Amp];fs=f2Stored /@ f;
 nodes=Flatten[Table[N[{i f2Stored[lx]/nx,j f2Stored[ly]/ny}],{j,0,ny},{i,0,nx}],1];free=Flatten[Table[j(nx+1)+i,{j,1,ny-1},{i,1,nx-1}]];
 K=ConstantArray[0,{n,n}];terms=ConstantArray[0,n];
 Do[p=j(nx+1)+i;q=p+1;r=p+nx+1;s=r+1;flip=orientation==1||orientation==2&&OddQ[i+j];
 Do[xy={Mod[#,nx+1],Quotient[#,nx+1]}& /@ ids;g=Table[{(xy[[Mod[u,3]+1,2]]-xy[[Mod[u+1,3]+1,2]])/hx,(xy[[Mod[u+1,3]+1,1]]-xy[[Mod[u,3]+1,1]])/hy},{u,1,3}];ke=area g.{{a,b},{b,c}}.Transpose[g];
 Do[K[[ids[[u]]+1,ids[[v]]+1]]+=ke[[u,v]],{u,3},{v,3}];
 t=Table[Total[Table[If[u==v,2,1]fs[[ids[[v]]+1]],{v,3}]],{u,3}];Do[terms[[ids[[u]]+1]]+=t[[u]],{u,3}];ll=N[area t/12];
 AppendTo[triangles,ids];AppendTo[localElements,<|"nodes"->ids,"area"->N[area],"gradients"->N[g],"stiffness"->N[ke]|>];AppendTo[localLoad,ll],
 {ids,If[flip,{{p,q,r},{q,s,r}},{{p,q,s},{p,s,r}}]}],{j,0,ny-1},{i,0,nx-1}];
 <|"nx"->nx,"ny"->ny,"Lx"->lx,"Ly"->ly,"n"->n,"nodes"->nodes,"free"->free,"triangles"->triangles,"localElements"->localElements,"K"->N[K],"area"->N[area],"source"->f,"load"->N[area terms/12],"localLoad"->localLoad|>],"fem2d"];
f2Action[K_,u_]:=Module[{x=f2Stored /@ u},Table[N[Total[Table[If[i==j,0,f2Stored[K[[i,j]]](x[[j]]-x[[i]])],{j,Length[x]}]]],{i,Length[x]}]];
f2Affine[g_,boundary_]:=Module[{a,p,q,ex,l,m},{a,p,q}=f2Stored /@ f2Vec[boundary,3,f2Amp];m=Max[Abs[p],Abs[q]];ex=Table[a+p Mod[k,g["nx"]+1]/g["nx"]+q Quotient[k,g["nx"]+1]/g["ny"],{k,0,g["n"]-1}];l=N[ex];{l,If[m==0,0.,N[Max[Abs[(f2Stored /@ l)-ex]]/m]]}];
f2FactorSolve[f_,b_]:=Module[{n=Length[b],y={},x},Do[AppendTo[y,N[f2Stored[b[[f["permutation"][[i]]+1]]]-Total[(f2Stored /@ Take[f["L"][[i]],i-1])(f2Stored /@ y)]]],{i,n}];x=ConstantArray[0.,n];Do[x[[i]]=N[(f2Stored[y[[i]]]-Total[(f2Stored /@ Drop[f["U"][[i]],i])(f2Stored /@ Drop[x,i])])/f2Stored[f["U"][[i,i]]]],{i,n,1,-1}];x];
f2Condition[A_,f_]:=Module[{n=Length[A],cols},cols=Table[f2FactorSolve[f,N[UnitVector[n,j]]],{j,n}];N[f2RowNorm[Map[N[f2Stored[#]/f2Stored[f["scale"]]]&,A,{2}]]f2RowNorm[Transpose[cols]]]];
f2SourceWork[g_,u_]:=Module[{f=f2Stored /@ g["source"],x=f2Stored /@ u},N[f2Stored[g["area"]]/12 Total[Flatten[Table[If[i==j,2,1]f[[i+1]]x[[j+1]],{ids,g["triangles"]},{i,ids},{j,ids}]]]]];
f2StiffnessEnergy[g_,u_,tensor_]:=Module[{x=f2Stored /@ u,a,b,c,gr},{a,b,c}=f2Stored /@ f2Vec[tensor,3,f2Real[#,-8,8]&];N[f2Stored[g["area"]]/2 Total[Table[gr=Total[Table[(x[[el["nodes"][[i]]+1]]-x[[el["nodes"][[1]]+1]])(f2Stored /@ el["gradients"][[i]]),{i,3}]];gr.{{a,b},{b,c}}.gr,{el,g["localElements"]}]]]];
f2Failure[q_]:=<|"resolved"->False,"reason"->q|>;
fem2dSolve[nx_,ny_,lx_,ly_,tensor_,source_,boundary_:{0,0,0},orientation_:0]:=Catch[Module[{g,K,free,load,l,av,A,rhs,s,sol,ce,ci,correction,u,cn,cv,res,cr,ri,cri,scale,nr,cs,cresi,elastic,external,variation,work},g=fem2dAssemble[nx,ny,lx,ly,tensor,source,orientation];f2Need[AssociationQ[g]];K=g["K"];free=g["free"]+1;load=g["load"];{l,av}=f2Affine[g,boundary];If[f2Stored[av]>10^-6,Return[f2Failure["affine variation under resolution"]]];
 A=K[[free,free]];rhs=load[[free]];s=f2Norm[rhs];If[s==0,s=1];sol=SolvePivotedLU[A,N[(f2Stored /@ rhs)/s]];If[!AssociationQ[sol],Return[f2Failure["LU unresolved"]]];ce=f2Condition[A,sol["factor"]];ci=N[64 Length[free] 2^-52 f2Stored[ce]];If[f2Stored[ci]>10^-3,Return[f2Failure["conditioning unresolved"]]];
 correction=ConstantArray[0.,g["n"]];Do[correction[[free[[i]]]]=N[s f2Stored[sol["coefficients"][[i]]]],{i,Length[free]}];u=N[(f2Stored /@ l)+(f2Stored /@ correction)];cn=f2Norm[correction];cv=If[cn==0,0.,N[Max[Abs[(f2Stored /@ u)-(f2Stored /@ l)-(f2Stored /@ correction)]]/cn]];If[f2Stored[cv]>10^-6,Return[f2Failure["correction under resolution"]]];
 res=N[(f2Stored /@ f2Action[K,u])-(f2Stored /@ load)];cr=N[(f2Stored /@ f2Action[K,correction])-(f2Stored /@ load)];ri=f2Norm[res[[free]]];cri=f2Norm[cr[[free]]];scale=f2RowNorm[K]Max[Abs[(f2Stored /@ u)-f2Stored[First[u]]]]+f2Norm[load];nr=If[scale==0,0.,N[ri/scale]];cs=f2RowNorm[A]cn+f2Norm[rhs];cresi=If[cs==0,0.,N[cri/cs]];If[f2Stored[nr]>10^-7||f2Stored[cresi]>64 Length[free] 2^-52,Return[f2Failure["weak residual unresolved"]]];
 elastic=f2StiffnessEnergy[g,u,tensor];external=f2SourceWork[g,u];variation=f2StiffnessEnergy[g,correction,tensor];work=f2SourceWork[g,correction];
 Join[g,<|"resolved"->True,"values"->u,"affineLift"->l,"correction"->correction,"residual"->res,"residualInfinity"->N[ri],"normalizedResidual"->nr,"correctionResidual"->cresi,"conditionEstimate"->ce,"conditionIndicator"->ci,"affineVisibility"->av,"correctionVisibility"->cv,"energy"->N[f2Stored[elastic]-f2Stored[external]],"elasticEnergy"->elastic,"externalWork"->external,"variationEnergy"->variation,"work"->work,"energyGapPrediction"->variation,"parentBackwardError"->sol["backwardError"]|>]],"fem2d"];
