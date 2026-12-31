(* Integer cylindrical Bessel J: bounded differentiated series and periodic quadrature. *)
BeginPackage["MathKit`BesselJReference`"];
BesselSeriesCoefficients::usage="BesselSeriesCoefficients[n,terms] returns exact normalized series coefficients.";
BesselJJet::usage="BesselJJet[n,x] returns J_n and first and second derivatives.";
BesselPositiveZeros::usage="BesselPositiveZeros[n,count] returns bounded numerical sign brackets.";
Begin["`Private`"];
fail[]:=Throw[$Failed,besselTag];
stored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
same[x_,y_]:=stored[x]===stored[y];
order[n_]:=If[IntegerQ[n]&&-16<=n<=16,n,fail[]];
bounded[x_]:=Module[{r},
 If[!MemberQ[{Integer,Rational,Real},Head[x]]||!(Abs[stored[x]]<=40&&(same[x,0]||Abs[stored[x]]>=2^-50)),fail[]];
 r=SetPrecision[x,MachinePrecision];If[!(Abs[stored[r]]<=40&&(same[r,0.]||Abs[stored[r]]>=2^-50))||(!same[x,0]&&same[r,0.]),fail[]];r];
BesselSeriesCoefficients[n_,terms_]:=Catch[Module[{k=Abs[order[n]],d=1,out},
 If[!IntegerQ[terms]||!(1<=terms<=12),fail[]];
 out=Table[If[j>0,d*=4j(k+j)];{ToString[(-1)^j],ToString[d]},{j,0,terms-1}];
 <|"order"->n,"leadingNumerator"->ToString[If[n<0,(-1)^k,1]],"leadingDenominator"->ToString[2^k k!],"coefficients"->out|>],besselTag];
(* Exact stored argument for the normalized series avoids intermediate machine underflow.
   Final outputs and diagnostics are converted to machine numbers. *)
series[k_,a_]:=Module[{x=stored[a],t=1,p,lead,fac,rows,mass,z,lt,ratio,logs},
 lead=x^k/(2^k k!);fac={lead,lead/x,lead/x^2};
 rows=Table[p=k+2j;With[{r={t,p t,p(p-1)t}},t*=-x^2/(4(j+1)(k+j+1));r],{j,0,96}];
 z=fac (Total[rows]);mass=fac Total[Abs[rows]];
 p=k+194;lt=p Log[x/2]-Log[97!]-Log[(k+97)!];ratio=2 x^2/(4 98(k+98));logs={lt,lt+Log[p]-Log[x],lt+Log[p(p-1)]-2Log[x]}-Log[1-ratio];
 {N[z], "series", N[64 2^-52 mass], N[logs],Null,97,0}];
rule[k_,a_,nn_]:=Module[{x=N[stored[a],40],rows},
 rows=Table[Module[{theta=N[2 Pi j/nn,40],s,p,c,u},
 s=Which[j==0||j==nn/2,0,j==nn/4,1,j==3nn/4,-1,True,Sin[theta]];
 p=k theta-x s;c=Cos[p];u=Sin[p];{c,s u,-s^2 c}],{j,0,nn-1}];
 {Total[rows]/nn,Total[Abs[rows]]/nn}];
integral[k_,a_]:=Module[{z,m,b,l=256-k-2,x=stored[a],la},
 {z,m}=rule[k,a,256];b=First[rule[k,a,128]];
 la=Log[2]+l Log[x/2]-Log[l!]+x^2/(4(l+1))-Log[1-x/(2(l+1))];
 {N[z,MachinePrecision],"periodic-quadrature",N[64 2^-52(1+k+x)m,MachinePrecision],ConstantArray[N[la],3],N[Abs[z-b],MachinePrecision],0,256}];
jet[n_,x_]:=Module[{k=Abs[n],s,p,z,method,ind,logs,cmp,terms,samples,a=Abs[x]},
 s=If[n<0,(-1)^k,1];
 {z,method,ind,logs,cmp,terms,samples}=Which[same[x,0.],{{If[k==0,1.,0.],If[k==1,.5,0.],Which[k==0,-.5,k==2,.25,True,0.]}, "origin",{0.,0.,0.},Null,Null,0,0},
 stored[a]<=Max[6,k/2+4],series[k,a],True,integral[k,a]];
 p=If[stored[x]<0,(-1)^k,1];z=s p z If[stored[x]<0,{1,-1,1},{1,1,1}];
 <|"value"->z[[1]],"derivative"->z[[2]],"secondDerivative"->z[[3]],"method"->method,"absoluteRoundoffIndicators"->ind,
 "analyticTailLogBounds"->logs,"comparison"->cmp,"relativeResolved"->MapThread[Abs[stored[#1]]>100 stored[#2]&,{z,ind}],"terms"->terms,"samples"->samples|>];
BesselJJet[n_,x_]:=Catch[jet[order[n],bounded[x]],besselTag];
BesselPositiveZeros[n_,count_]:=Catch[Module[{nn=order[n],modes={},prev=.25,last,x,fx,a,b,fa,fb,c,f,it,hit,root,v},
 If[!IntegerQ[count]||!(1<=count<=3),fail[]];last=jet[nn,prev]["value"];
 Do[If[Length[modes]==count,Break[]];x=N[i/4];fx=jet[nn,x]["value"];If[same[fx,0.],Continue[]];
 If[!same[last,0.]&&(stored[last]<0)=!=(stored[fx]<0),
  {a,b,fa,fb}={prev,x,last,fx};it=0;hit=Null;
  While[it<80,c=a+(b-a)/2;If[same[c,a]||same[c,b],Break[]];f=jet[nn,c]["value"];
   If[same[f,0.],hit=c;Break[]];If[(stored[f]<0)===(stored[fa]<0),a=c;fa=f,b=c;fb=f];it++];
  root=If[hit=!=Null,hit,If[Abs[stored[fa]]<=Abs[stored[fb]],a,b]];v=jet[nn,root];
  If[!(stored[fa]stored[fb]<0&&Abs[stored[v["value"]]]<=2 10^-12&&0<stored[root]<=40),fail[]];
  AppendTo[modes,<|"root"->root,"value"->v["value"],"derivative"->v["derivative"],"scanBracket"->{prev,x},"scanValues"->{last,fx},"refinedBracket"->{a,b},"refinedValues"->{fa,fb},"iterations"->it,"radialNormAtRootEstimate"->.5 v["derivative"]^2,"certificateValid"->True|>]];
 prev=x;last=fx,{i,2,160}];
 <|"status"->If[Length[modes]==count,"complete-scan","partial-scan"],"requested"->count,"scanStep"->.25,"scanLimit"->40.,"modes"->modes|>],besselTag];
End[];EndPackage[];
