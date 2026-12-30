Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","StochasticReference.wl"}]];
(* Fixture parser accepts signed decimal tokens only; no ToExpression. *)
integer[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],If[StringStartsQ[s,"+"],FromDigits[StringDrop[s,1]],FromDigits[s]]];
seq[s_]:=integer/@StringSplit[s,","];
real[s_]:=Module[{parts=StringSplit[s,"e"],mant,ex=0,sign=1,t,d,den=1},
  mant=First[parts];If[Length[parts]==2,ex=integer[parts[[2]]]];
  If[StringStartsQ[mant,"-"],sign=-1;mant=StringDrop[mant,1]];
  t=StringSplit[mant,"."];d=FromDigits[StringJoin[t]];If[Length[t]==2,den=10^StringLength[t[[2]]]];
  N[sign d 10^ex/den,MachinePrecision]];
fl[s_]:=real/@StringSplit[s,","];
fixture[n_]:=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures",n}],"Lines"];
close[a_,b_]:=If[b===Null,a===Null,NumberQ[a]&&Abs[SetPrecision[a,Infinity]-SetPrecision[b,Infinity]]<=Max[2^-1074,Abs[SetPrecision[b,Infinity]] 5 10^-12]];
closeList[a_,b_]:=Length[a]==Length[b]&&And@@MapThread[close,{a,b}];
traceCheck[g_,p_,v_]:=Sequence[
  VerificationTest[g["path"],p],
  VerificationTest[Lookup[g,{"quadraticVariation","leftIntegral","rightIntegral","twiceMidpointIntegral"}],v],
  VerificationTest[2g["leftIntegral"]+g["quadraticVariation"],Last[p]^2],
  VerificationTest[g["rightIntegral"]-g["leftIntegral"],g["quadraticVariation"]]];
A=fixture["dyadic-increments.tsv"];
checks=Flatten[Table[{d,b,p,q,v,w}=StringSplit[line,"\t"];g=dyadicIncrementCertificate[seq[d],integer[b]];
  {traceCheck[g["fine"],seq[p],seq[v]],traceCheck[g["coarse"],seq[q],seq[w]],VerificationTest[Last[g["fine"]["path"]],Last[g["coarse"]["path"]]]},{line,A}]];
B=fixture["paired-gbm.tsv"];
checks2=Flatten[Table[{p,d,fe,fm,ce,cm,z}=StringSplit[line,"\t"];{x,m,s,t,b}=seq[p];g=pairedGbmDyadic[x,m,s,t,seq[d],b];want=fl[z];
  {VerificationTest[closeList[g["fine"]["euler"],fl[fe]],True],VerificationTest[closeList[g["fine"]["milstein"],fl[fm]],True],
   VerificationTest[closeList[g["coarse"]["euler"],fl[ce]],True],VerificationTest[closeList[g["coarse"]["milstein"],fl[cm]],True],
   VerificationTest[close[g["exactFinal"],want[[1]]],True],VerificationTest[closeList[Lookup[g,{"time","terminalBrownian","logGrowth"}],Rest[want]],True]},{line,B}]];
importanceRows=fixture["dyadic-importance.tsv"];
checks3=Flatten[Table[{y,w,o,s,e,m,v,se}=StringSplit[line,"\t"];g=dyadicImportanceEstimate[seq[y],seq[w]];
  {VerificationTest[Lookup[g,{"ordinary","selfNormalized","effectiveSize","meanWeight"}],{seq[o],If[s=="-",Null,seq[s]],If[e=="-",Null,seq[e]],seq[m]}],
   VerificationTest[close[g["sampleVariance"],If[v=="-",Null,real[v]]],True],
   VerificationTest[close[g["standardError"],If[se=="-",Null,real[se]]],True]},{line,importanceRows}]];
report=TestReport[Join[checks,checks2,checks3,{VerificationTest[Length[A],72],VerificationTest[Length[B],70],VerificationTest[Length[importanceRows],77],
  VerificationTest[dyadicIncrementCertificate[{1,2,3},2],$Failed],VerificationTest[dyadicImportanceEstimate[{1},{-1}],$Failed],
  VerificationTest[pairedGbmDyadic[1024,0,0,1024,ConstantArray[0,65],1],$Failed]}]];
Print[report];
(* Vendor-documented ReportSucceeded covers failures and non-test runtime failures. *)
If[!TrueQ[report["ReportSucceeded"]],Exit[1]];
Exit[0];
