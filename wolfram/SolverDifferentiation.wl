(* Actual parent LU-backed differentiation; runtime source reference. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"PivotedFactorizations.wl"}]];
BeginPackage["MathKit`SolverDifferentiation`"];
DifferentiateLinearSolve::usage="DifferentiateLinearSolve[A,b,g,dA,db] differentiates a bounded nonsingular solve.";
Begin["`Private`"];
fail[]:=Throw[$Failed,sdTag];
stored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
valid[x_,mn_,mx_]:=MemberQ[{Integer,Rational,Real},Head[x]]&&TrueQ[Abs[stored[x]]<=stored[mx]&&(stored[x]==0||Abs[stored[x]]>=stored[mn])];
input[x_]:=Module[{y},If[!valid[x,1.*^-50,1.*^50],fail[]];y=SetPrecision[x,MachinePrecision];If[!valid[y,1.*^-50,1.*^50]||(stored[x]!=0&&stored[y]==0),fail[]];y];
vec[v_,n_]:=If[ListQ[v]&&Length[v]==n,input/@v,fail[]];
mat[a_,n_]:=If[ListQ[a]&&Length[a]==n,vec[#,n]&/@a,fail[]];
checked[x_]:=If[valid[x,1.*^-200,1.*^200],N[x,MachinePrecision],fail[]];
output[x_]:=If[valid[x,1.*^-100,1.*^100],N[x,MachinePrecision],fail[]];
maxabs[v_]:=Max[Abs[stored/@v]];
normInf[a_]:=Max[Total[Abs[stored/@#]]&/@a];
terms[pairs_]:=Module[{exact=0,mass=0.,a,b,p},
 Do[{a,b}=pair;p=checked[a b];If[stored[a]!=0&&stored[b]!=0&&stored[p]==0,fail[]];exact+=stored[a]stored[b];mass=checked[mass+Abs[p]],{pair,pairs}];{checked[N[exact,MachinePrecision]],mass}];
residual[a_,x_,b_]:=Table[terms[Join[{{b[[i]],1.}},Transpose[{-a[[i]],x}]]],{i,Length[a]}];
parentSolve[a_,b_]:=Module[{r=Global`SolvePivotedLU[a,b]},If[r===$Failed,fail[]];r];
defect[a_,b_]:=Module[{bt=Transpose[b]},normInf[Table[First[terms[Join[{{If[i==j,1.,0.],1.}},Transpose[{-a[[i]],bt[[j]]}]]]],{i,Length[a]},{j,Length[a]}]]];
estimate[a_]:=Module[{n=Length[a],scale,s,bb,st,bt,e,et,c},
 scale=maxabs[Flatten[a]];If[scale==0,fail[]];scale=N[scale,MachinePrecision];s=a/scale;
 bb=Transpose[Table[output/@parentSolve[s,N[UnitVector[n,j]]]["coefficients"],{j,n}]];st=Transpose[s];bt=Transpose[bb];
 e=defect[s,bb];et=defect[st,bt];c=Max[normInf[s]normInf[bb],normInf[st]normInf[bt]];
 If[c>10^6||e>10^-7||et>10^-7,fail[]];
 <|"conditionIndicator"->N[c],"inverseResidual"->N[e],"transposeInverseResidual"->N[et],"inverseNorm"->N[normInf[bb]/stored[scale]],"transposeInverseNorm"->N[normInf[bt]/stored[scale]]|>];
checkedSolve[a_,b_,cond_,in_,ir_,rhsErr_:0.]:=Module[{n=Length[a],r,x,res,rn,mass,err},
 r=parentSolve[a,b];x=output/@r["coefficients"];res=residual[a,x,b];rn=maxabs[res[[All,1]]];mass=Max[stored/@res[[All,2]]];
 err=checked[in/(1-ir)(N[rn]+8n 2^-52 N[mass]+rhsErr)+64n 2^-52 cond N[maxabs[x]]];
 If[stored[err]>0&&stored[err]>10^-4 maxabs[x],fail[]];
 <|"x"->x,"error"->err,"relativeResolved"->(Abs[stored[#]]>100 stored[err]&/@x),"backwardError"->r["backwardError"],"growthFactor"->r["factor"]["growthFactor"],"residualInf"->N[rn],"cancellationRisk"->r["cancellationRisk"]|>];
direction[da_,x_,db_,xe_]:=Module[{rr=residual[da,x,db],rhs,err,n=Length[x]},
 rhs=output/@rr[[All,1]];err=checked[8n 2^-52 Max[rr[[All,2]]]+N[normInf[da]]xe];
 If[stored[err]>0&&stored[err]>10^-5 maxabs[rhs],fail[]];
 <|"rhs"->rhs,"error"->err,"relativeResolved"->(Abs[stored[#]]>100stored[err]&/@rhs)|>];
objective[g_,x_,e_]:=Module[{z,m,ind},{z,m}=terms[Transpose[{g,x}]];ind=checked[Total[Abs[g]]e+8Length[g]2^-52 m];<|"value"->output[z],"absoluteIndicator"->ind,"relativeResolved"->(Abs[stored[z]]>100stored[ind])|>];
flags[v_,e_]:=MapThread[Abs[stored[#1]]>100stored[#2]&,{v,e},2];
DifferentiateLinearSolve[aa_,bb_,gg_,dda_,ddb_]:=Catch[Module[{n,a,b,g,da,db,at,dat,c,ce,in,itn,ir,itr,x,l,r,dx,lr,dl,xx,ll,ddx,ddl,xe,le,dxe,dle,ga,ge,hv,hvv,hve,ov,od,dual,di},
 If[!ListQ[aa]||!(1<=Length[aa]<=16),fail[]];n=Length[aa];a=mat[aa,n];b=vec[bb,n];g=vec[gg,n];da=mat[dda,n];db=vec[ddb,n];at=Transpose[a];dat=Transpose[da];c=estimate[a];
 {ce,in,itn,ir,itr}=Lookup[c,{"conditionIndicator","inverseNorm","transposeInverseNorm","inverseResidual","transposeInverseResidual"}];
 x=checkedSolve[a,b,ce,in,ir];l=checkedSolve[at,g,ce,itn,itr];r=direction[da,x["x"],db,x["error"]];dx=checkedSolve[a,r["rhs"],ce,in,ir,r["error"]];lr=direction[dat,l["x"],ConstantArray[0.,n],l["error"]];dl=checkedSolve[at,lr["rhs"],ce,itn,itr,lr["error"]];
 {xx,ll,ddx,ddl}=Lookup[#, "x"]&/@{x,l,dx,dl};{xe,le,dxe,dle}=Lookup[#, "error"]&/@{x,l,dx,dl};
 ga=Table[output[-ll[[i]]xx[[j]]],{i,n},{j,n}];ge=Table[checked[Abs[ll[[i]]]xe+Abs[xx[[j]]]le+le xe+2 2^-52 Abs[ll[[i]]xx[[j]]]],{i,n},{j,n}];
 hv=Table[terms[{{-ddl[[i]],xx[[j]]},{-ll[[i]],ddx[[j]]}}],{i,n},{j,n}];hvv=Map[output,hv[[All,All,1]],{2}];
 hve=Table[checked[Abs[ddl[[i]]]xe+Abs[xx[[j]]]dle+dle xe+Abs[ll[[i]]]dxe+Abs[ddx[[j]]]le+le dxe+8n 2^-52 hv[[i,j,2]]],{i,n},{j,n}];
 {ov,od,dual}={objective[g,xx,xe],objective[g,ddx,dxe],objective[ll,r["rhs"],0.]};
 di=checked[dual["absoluteIndicator"]+N[maxabs[r["rhs"]]]n le+N[maxabs[ll]]n r["error"]+od["absoluteIndicator"]];
 <|"dimension"->n,"condition"->c,"primal"->x,"adjoint"->l,"tangent"->dx,"adjointTangent"->dl,"tangentRhs"->r,"adjointTangentRhs"->lr,"objective"->ov,"directionalObjective"->od,
 "dualDirectionalObjective"->dual["value"],"dualResidual"->checked[od["value"]-dual["value"]],"dualAbsoluteIndicator"->di,
 "gradientB"->ll,"gradientBAbsoluteIndicator"->le,"gradientBRelativeResolved"->(Abs[stored[#]]>100stored[le]&/@ll),"gradientA"->ga,"gradientAAbsoluteIndicators"->ge,"gradientARelativeResolved"->flags[ga,ge],
 "hessianVectorB"->ddl,"hessianVectorBAbsoluteIndicator"->dle,"hessianVectorBRelativeResolved"->(Abs[stored[#]]>100stored[dle]&/@ddl),"hessianVectorA"->hvv,"hessianVectorAAbsoluteIndicators"->hve,"hessianVectorARelativeResolved"->flags[hvv,hve]|>],sdTag];
End[];EndPackage[];
