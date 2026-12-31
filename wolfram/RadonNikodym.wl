(* Exact finite Radon–Nikodym and shrinking interval examples. *)
BeginPackage["MathKit`RadonNikodym`"];
FiniteRadonNikodym::usage="FiniteRadonNikodym[mu,nu,f] returns exact decomposition and signed integral transfer.";
FiniteDensityChain::usage="FiniteDensityChain[mu,nu,rho] verifies the finite chain under absolute continuity.";
ShrinkingIntervalSpike::usage="ShrinkingIntervalSpike[n,xp,xd,ep,ed,blocks] evaluates the open shrinking interval example.";
Begin["`Private`"];
fail[]:=Throw[$Failed,rnTag];
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail[]];
vec[v_,n_,signed_:False]:=If[ListQ[v]&&Length[v]==n,bounded[#,If[signed,-1000000,0],1000000]&/@v,fail[]];
measure[v_]:=If[ListQ[v]&&1<=Length[v]<=64,vec[v,Length[v]],fail[]];
q[a_,b_:1]:=ToString/@{Numerator[a/b],Denominator[a/b]};
witness[mu_,nu_]:=SelectFirst[Range[0,Length[mu]-1],mu[[#+1]]==0&&nu[[#+1]]>0&,Null];
density[mu_,nu_]:=MapThread[If[#1==0,Null,q[#2,#1]]&,{mu,nu}];
rawDensity[mu_,nu_]:=MapThread[If[#1==0,Null,#2/#1]&,{mu,nu}];
FiniteRadonNikodym[mm_,nn_,ff_]:=Catch[Module[{mu=measure[mm],nu,f,n,ac,sg,d,w,total,ai,si,transfer,raw},
 n=Length[mu];nu=vec[nn,n];f=vec[ff,n,True];ac=MapThread[If[#1>0,#2,0]&,{mu,nu}];sg=nu-ac;d=density[mu,nu];w=witness[mu,nu];raw=rawDensity[mu,nu];
 {total,ai,si}={nu.f,ac.f,sg.f};transfer=Total[MapThread[If[#1===Null,0,#1 #2 #3]&,{raw,mu,f}]];
 If[total!=ai+si||transfer!=ai||nu=!=ac+sg,fail[]];
 <|"dimension"->n,"muTotal"->ToString[Total[mu]],"nuTotal"->ToString[Total[nu]],"acMasses"->(ToString/@ac),"singularMasses"->(ToString/@sg),"acTotal"->ToString[Total[ac]],"singularTotal"->ToString[Total[sg]],
 "density"->d,"absolutelyContinuous"->(w===Null),"absoluteContinuityWitness"->w,"mutuallySingular"->(Total[ac]==0),"singularSupport"->Select[Range[0,n-1],sg[[#+1]]>0&],"muNullAtoms"->Select[Range[0,n-1],mu[[#+1]]==0&],
 "integral"->ToString[total],"acIntegral"->ToString[ai],"singularIntegral"->ToString[si],"densityIntegral"->ToString[transfer],"certificateValid"->True|>],rnTag];
FiniteDensityChain[mm_,nn_,rr_]:=Catch[Module[{mu=measure[mm],nu,rho,n,wn,wr,a,b,c,prod,z},
 n=Length[mu];nu=vec[nn,n];rho=vec[rr,n];wn=witness[mu,nu];wr=witness[nu,rho];
 If[wn=!=Null||wr=!=Null,Return[<|"dimension"->n,"status"->"hypotheses-fail","nuNotDominatedByMu"->wn,"rhoNotDominatedByNu"->wr,"certificateValid"->False|>]];
 {a,b,c}={rawDensity[mu,nu],rawDensity[nu,rho],rawDensity[mu,rho]};z=Select[Range[0,n-1],a[[#+1]]=!=Null&&b[[#+1]]===Null&];
 prod=MapThread[Which[#1===Null,Null,#2===Null,0,True,#1 #2]&,{a,b}];If[prod=!=c,fail[]];
 <|"dimension"->n,"status"->"verified","nuNotDominatedByMu"->Null,"rhoNotDominatedByNu"->Null,"nuOverMu"->(If[#===Null,Null,q[#]]&/@a),"rhoOverNu"->(If[#===Null,Null,q[#]]&/@b),"rhoOverMu"->(If[#===Null,Null,q[#]]&/@c),
 "product"->(If[#===Null,Null,q[#]]&/@prod),"zeroExtended"->z,"certificateValid"->True|>],rnTag];
ShrinkingIntervalSpike[nn_,pp_,dd_,ee_,ff_,bb_]:=Catch[Module[{n=bounded[nn,1,1000000],xp=bounded[pp,0,1000000],xd=bounded[dd,1,1000000],ep=bounded[ee,1,1000000],ed=bounded[ff,1,1000000],blocks=bounded[bb,1,20],intervals},
 If[xp>xd,fail[]];intervals=Table[<|"order"->ToString[2^j],"left"->q[1,2^(j+1)],"right"->q[1,2^j],"integralLowerBound"->q[1,2]|>,{j,0,blocks-1}];
 <|"order"->n,"point"->q[xp,xd],"epsilon"->q[ep,ed],"value"->ToString[If[xp>0&&n xp<xd,n,0]],"supportMeasure"->q[1,n],"strictSuperlevelMeasure"->If[n ed>ep,q[1,n],q[0]],"integral"->q[1],"l1Norm"->q[1],"l2NormSquared"->q[n],"essentialSupremum"->ToString[n],"pointwiseZeroFrom"->ToString[If[xp==0,1,Ceiling[xd/xp]]],"pointwiseLimit"->"0","dyadicIntervals"->intervals,"dominatorIntegralLowerBound"->q[blocks,2],"certificateValid"->True|>],rnTag];
End[];EndPackage[];
