(* Exact finite weighted partitions; distribution arithmetic uses exact stored binary64 input
   and high precision elementary functions before rounding. Runtime verification pending. *)
ClearAll[finiteConditionalMeanExact,finiteFiltrationCertificate,exponentialDistributionReference,
  exponentialQuantileReference,geometricDistributionReference,ffInt,ffRow,ffWeights,ffFraction,
  ffMean,ffConditional,ffMeasurable,ffCertificates,ffReal,ffNonTiny,ffRate,ffExp,ffCdf,ffLog];
ffInt[x_,l_,u_]:=If[IntegerQ[x]&&l<=x<=u,x,Throw[$Failed,"finiteFiltration"]];
ffRow[x_,n_,l_,u_]:=If[ListQ[x]&&Length[x]==n,ffInt[#,l,u]&/@x,Throw[$Failed,"finiteFiltration"]];
ffWeights[w_]:=If[ListQ[w]&&1<=Length[w]<=128,ffRow[w,Length[w],1,10^6],Throw[$Failed,"finiteFiltration"]];
ffFraction[p_,q_]:=With[{g=GCD[p,q]},{p/g,q/g}];
ffMean[w_,v_]:=ffFraction[w.v,Total[w]];
ffConditional[w_,v_,p_]:=Module[{m=ConstantArray[0,Length[w]],s=ConstantArray[0,Length[w]],j},
  Do[j=p[[i]]+1;m[[j]]+=w[[i]];s[[j]]+=w[[i]]v[[i]],{i,Length[w]}];
  ffFraction[s[[#+1]],m[[#+1]]]&/@p];
finiteConditionalMeanExact[w_,v_,p_]:=Catch[Module[{ww=ffWeights[w],n},n=Length[ww];
  ffConditional[ww,ffRow[v,n,-10^6,10^6],ffRow[p,n,0,n-1]]],"finiteFiltration"];
ffMeasurable[p_,v_]:=AllTrue[GatherBy[Transpose[{p,v}],First],SameQ@@(Last/@#)&];
ffCertificates[w_,p_,x_,refining_]:=Module[{ad,next,mg},ad=And@@MapThread[ffMeasurable,{p,x}];
  next=MapThread[ffConditional[w,#2,#1]&,{Most[p],Rest[x]}];
  mg=refining&&ad&&And@@MapThread[SameQ[#1,({#,1}&/@#2)]&,{next,Most[x]}];
  {ad,mg,next}];
finiteFiltrationCertificate[w_,partitions_,values_,stops_]:=Catch[Module[
  {ww=ffWeights[w],n,t,p,x,tau,ref,events,ad,mg,next,stopped,sa,sm,ignored},
  n=Length[ww];If[!ListQ[partitions]||!ListQ[values]||!(1<=Length[partitions]<=32)||Length[partitions]!=Length[values],Throw[$Failed,"finiteFiltration"]];
  t=Length[partitions];p=ffRow[#,n,0,n-1]&/@partitions;x=ffRow[#,n,-10^6,10^6]&/@values;tau=ffRow[stops,n,0,t-1];
  ref=And@@MapThread[ffMeasurable,{Rest[p],Most[p]}];
  events=And@@Table[ffMeasurable[p[[i]],(#<=i-1&/@tau)],{i,t}];
  {ad,mg,next}=ffCertificates[ww,p,x,ref];
  stopped=Table[x[[Min[tau[[j]]+1,i],j]],{i,t},{j,n}];
  {sa,sm,ignored}=ffCertificates[ww,p,stopped,ref];
  <|"refining"->ref,"adapted"->ad,"martingale"->mg,"stoppingTime"->(ref&&events),"nextMeans"->next,
    "stopped"->stopped,"stoppedAdapted"->sa,"stoppedMartingale"->sm,"initialExpectation"->ffMean[ww,First[x]],
    "terminalExpectation"->ffMean[ww,Last[x]],"stoppedExpectation"->ffMean[ww,Last[stopped]]|>],"finiteFiltration"];

ffReal[x_,l_,u_]:=Module[{m,r,original,lower,upper},
  If[!(IntegerQ[x]||Head[x]===Rational||Head[x]===Real),Throw[$Failed,"finiteFiltration"]];
  (* Compare exact stored values, including the binary64-rounded domain bounds.
     Validate before conversion: an exact out-of-range input must not become valid by rounding. *)
  original=If[Head[x]===Real,SetPrecision[x,Infinity],x];
  lower=SetPrecision[N[l,MachinePrecision],Infinity];upper=SetPrecision[N[u,MachinePrecision],Infinity];
  If[original<lower||original>upper,Throw[$Failed,"finiteFiltration"]];
  m=N[x,MachinePrecision];If[!MachineNumberQ[m],Throw[$Failed,"finiteFiltration"]];
  r=SetPrecision[m,Infinity];
  (* Match Julia's exact conversion: non-binary64 inputs must be explicitly rounded by the caller. *)
  If[r<lower||r>upper||original!=r,Throw[$Failed,"finiteFiltration"]];
  r];
ffNonTiny[x_]:=If[x!=0&&Abs[x]<SetPrecision[N[10^-100,MachinePrecision],Infinity],Throw[$Failed,"finiteFiltration"],x];
ffRate[r_]:=ffReal[r,10^-100,10^100];
(* z >=0; stable CDF near zero. Precision 260 covers z down to about 10^-200. *)
ffCdf[z_]:=If[z==0,0.,If[z>=40,1.,N[1-Exp[-N[z,260]],MachinePrecision]]];
ffExp[x_]:=If[x< -746,0.,N[Exp[N[x,260]],MachinePrecision]];
ffLog[x_]:=N[Log[x],260];
exponentialDistributionReference[rate_,xx_]:=Catch[Module[{r=ffRate[rate],x,z,lp,s,m,v},
  x=ffNonTiny[ffReal[xx,-10^100,10^100]];m=1/r;v=m^2;
  If[x<0,Return[<|"pdf"->0.,"cdf"->0.,"survival"->1.,"logPdf"->Null,"logSurvival"->0.,"mean"->N[m],"variance"->N[v]|>]];
  z=r*x;lp=ffLog[r]-z;s=ffExp[-z];
  <|"pdf"->ffExp[lp],"cdf"->ffCdf[z],"survival"->s,"logPdf"->N[lp],"logSurvival"->N[-z],"mean"->N[m],"variance"->N[v]|>],"finiteFiltration"];
exponentialQuantileReference[rate_,uu_]:=Catch[Module[{r=ffRate[rate],u=ffNonTiny[ffReal[uu,0,1]]},
  If[u==1,Throw[$Failed,"finiteFiltration"]];If[u==0,0.,N[-ffLog[1-u]/r]]],"finiteFiltration"];
geometricDistributionReference[pp_,kk_]:=Catch[Module[{p=ffReal[pp,10^-100,1],k=ffInt[kk,0,10^6],q,m,v,lq,ls,lp},
  q=1-p;m=q/p;v=m/p;
  If[p==1,Return[<|"pmf"->If[k==0,1.,0.],"cdf"->1.,"survival"->0.,"logPmf"->If[k==0,0.,Null],"logSurvival"->Null,"mean"->0.,"variance"->0.|>]];
  lq=ffLog[q];ls=(k+1)lq;lp=ffLog[p]+k lq;
  <|"pmf"->ffExp[lp],"cdf"->ffCdf[-ls],"survival"->ffExp[ls],"logPmf"->N[lp],"logSurvival"->N[ls],"mean"->N[m],"variance"->N[v]|>],"finiteFiltration"];
