(* Bounded real positive integer-order second-kind cylindrical Bessel. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"BesselJReference.wl"}]];
BeginPackage["MathKit`BesselYReference`"];
BesselYCoefficients::usage="BesselYCoefficients[n,terms] returns exact singular ratios and harmonic weights.";
BesselYJet::usage="BesselYJet[n,x] returns Y_n and its derivatives, relative diagnostics and JY Wronskian.";
Begin["`Private`"];
fail[]:=Throw[$Failed,yTag];
stored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
order[n_]:=If[IntegerQ[n]&&-16<=n<=16,n,fail[]];
bounded[x_]:=Module[{r},If[!MemberQ[{Integer,Rational,Real},Head[x]]||!(2^-30<=stored[x]<=8),fail[]];r=SetPrecision[x,MachinePrecision];If[!(2^-30<=stored[r]<=8),fail[]];r];
frac[x_]:=ToString/@{Numerator[x],Denominator[x]};
BesselYCoefficients[n_,terms_]:=Catch[Module[{k=Abs[order[n]]},
 If[!IntegerQ[terms]||!(1<=terms<=12),fail[]];
 <|"order"->n,"orderSign"->If[n<0,(-1)^k,1],
 "singular"->Table[<|"power"->2j-k,"ratio"->frac[(k-j-1)!/j!]|>,{j,0,k-1}],
 "harmonicWeights"->Table[frac[HarmonicNumber[j]+HarmonicNumber[k+j]],{j,0,terms-1}]|>],yTag];
BesselYJet[n_,x_]:=Catch[Module[{k=Abs[order[n]],a=bounded[x],xx,sgn,contrib,rows,regular,jj,logx,c,y,ind,ji,rr,jv,jd,jdd,wr,expected,ode,mass,p,t},
 xx=stored[a];sgn=If[n<0,(-1)^k,1];c=N[2/Pi,40];logx=N[Log[xx/2],40];
 contrib[t_,p_]:={t,p t/xx,p(p-1)t/xx^2};
 rows=Table[contrib[N[-(xx/2)^(2j-k)(k-j-1)!/(Pi j!),40],2j-k],{j,0,k-1}];
 regular=Table[contrib[N[-(HarmonicNumber[j]+HarmonicNumber[k+j]-2EulerGamma)(-1)^j(xx/2)^(k+2j)/(Pi j!(k+j)!),40],k+2j],{j,0,96}];
 jj=MathKit`BesselJReference`BesselJJet[k,a];If[jj===$Failed,fail[]];
 {jv,jd,jdd}=N[stored/@Lookup[jj,{"value","derivative","secondDerivative"}],40];
 rows=Join[rows,regular,{{c logx jv,0,0},{0,c jv/xx,0},{0,c logx jd,0},{0,0,2c jd/xx},{0,0,-c jv/xx^2},{0,0,c logx jdd}}];
 y=N[sgn Total[rows],MachinePrecision];ji=jj["absoluteRoundoffIndicators"];
 ind=N[128 2^-52 Total[Abs[rows]]+{Abs[c logx] ji[[1]],c ji[[1]]/xx+Abs[c logx] ji[[2]],2 c ji[[2]]/xx+c ji[[1]]/xx^2+Abs[c logx] ji[[3]]},MachinePrecision];
 rr=MapThread[Abs[stored[#1]]>100 stored[#2]&,{y,ind}];{jv,jd,jdd}=N[sgn {jv,jd,jdd},MachinePrecision];
 wr=a(jv y[[2]]-jd y[[1]]);expected=N[2/Pi];
 ode={a^2 y[[3]],a y[[2]],(a^2-k^2)y[[1]]};mass=Total[Abs[ode]];
 <|"value"->y[[1]],"derivative"->y[[2]],"secondDerivative"->y[[3]],"singularTerms"->k,"regularTerms"->97,
 "absoluteRoundoffIndicators"->ind,"relativeResolved"->rr,"relativeIndicators"->MapThread[If[#3,#2/Abs[#1],Null]&,{y,ind,rr}],
 "jValue"->jv,"jDerivative"->jd,"jSecondDerivative"->jdd,"scaledWronskian"->wr,"expectedScaledWronskian"->expected,"wronskianResidual"->wr-expected,
 "normalizedOdeResidual"->If[stored[mass]===0,Null,Total[ode]/mass]|>],yTag];
End[];EndPackage[];
