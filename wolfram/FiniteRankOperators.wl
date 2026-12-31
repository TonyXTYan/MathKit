(* Exact finite-rank polynomial kernel in shifted Legendre coordinate basis. *)
BeginPackage["MathKit`FiniteRankOperators`"];
FiniteRankOperator::usage="FiniteRankOperator[C,f,g,retained] returns exact finite weighted operator and Galerkin certificates.";
Begin["`Private`"];
den=45045;
fail[]:=Throw[$Failed,finiteRankTag];
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail[]];
vec[v_,n_]:=If[ListQ[v]&&Length[v]==n,bounded[#,-1000,1000]&/@v,fail[]];
q[a_,b_]:=ToString/@{Numerator[a/b],Denominator[a/b]};
apply[c_,f_,w_]:=c.(w f);
wnorm[v_,w_]:=Total[w v^2];
inner[a_,b_,w_]:=Total[w a b];
hs[c_,w_]:=Total[Flatten[Outer[Times,w,w] c^2]];
mismatch[c_]:=Module[{n=Length[c],pairs},pairs=Flatten[Table[If[c[[i,j]]!=c[[j,i]],{{i-1,j-1}},{}],{i,n},{j,i+1,n}],2];If[Length[pairs]==0,Null,First[pairs]]];
truncate[c_,m_]:=MapIndexed[If[Max[#2]<=m,#1,0]&,c,{2}];
rowChecks[c_,f_,w_,a_,nf_]:=Table[Module[{r=c[[i]],cross,slack},
 cross=Sum[w[[j]]w[[k]](r[[j]] f[[k]]-r[[k]] f[[j]])^2,{j,Length[r]},{k,j+1,Length[r]}];slack=wnorm[r,w]nf-a[[i]]^2;
 If[slack<0||slack!=cross,fail[]];cross],{i,Length[c]}];
FiniteRankOperator[c_,ff_,gg_,m_]:=Catch[Module[{n,a,f,g,w,b,t,r,af,ag,tf,rf,nf,ng,lhs,rhs,ha,ht,hr,na,nr,rows,rrows,sa,sr,trunc,dd,td,ret},
 If[!ListQ[c],fail[]];n=bounded[Length[c],1,8];ret=bounded[m,0,n];a=vec[#,n]&/@c;f=vec[ff,n];g=vec[gg,n];
 w=Table[den/(2i-1),{i,n}];b=Transpose[a];t=truncate[a,ret];r=a-t;
 {af,ag,tf,rf}={apply[a,f,w],apply[b,g,w],apply[t,f,w],apply[r,f,w]};{nf,ng}={wnorm[f,w],wnorm[g,w]};
 {lhs,rhs}={inner[g,af,w],inner[ag,f,w]};{ha,ht,hr}={hs[a,w],hs[t,w],hs[r,w]};{na,nr}={wnorm[af,w],wnorm[rf,w]};
 rows=rowChecks[a,f,w,af,nf];rrows=rowChecks[r,f,w,rf,nf];{sa,sr}={ha nf-na,hr nf-nr};
 trunc=Table[hs[a-truncate[a,k],w],{k,0,n}];
 If[lhs!=rhs||ha!=ht+hr||af=!=tf+rf||sa!=Total[w rows]||sr!=Total[w rrows]||!And@@Thread[Rest[trunc]<=Most[trunc]]||Last[trunc]!=0,fail[]];
 dd=mismatch[a];td=mismatch[t];
 <|"dimension"->n,"basis"->"shifted-legendre-L2-0-1","retained"->ret,"weights"->(q[#,den]&/@w),"inputNormSquared"->q[nf,den],"testNormSquared"->q[ng,den],
 "action"->(q[#,den]&/@af),"adjointAction"->(q[#,den]&/@ag),"retainedAction"->(q[#,den]&/@tf),"residualAction"->(q[#,den]&/@rf),"pairing"->q[lhs,den^2],"adjointPairing"->q[rhs,den^2],
 "selfAdjoint"->(dd===Null),"selfAdjointMismatch"->dd,"retainedSelfAdjoint"->(td===Null),"hilbertSchmidtSquared"->q[ha,den^2],"retainedHilbertSchmidtSquared"->q[ht,den^2],"residualHilbertSchmidtSquared"->q[hr,den^2],
 "actionNormSquared"->q[na,den^3],"residualActionNormSquared"->q[nr,den^3],"actionBoundSquared"->q[ha nf,den^3],"residualBoundSquared"->q[hr nf,den^3],"actionBoundSlack"->q[sa,den^3],"residualBoundSlack"->q[sr,den^3],
 "rowCauchySlacks"->(q[#,den^2]&/@rows),"residualRowCauchySlacks"->(q[#,den^2]&/@rrows),"truncationResidualHilbertSchmidtSquared"->(q[#,den^2]&/@trunc),"certificateValid"->True|>],finiteRankTag];
End[];EndPackage[];
