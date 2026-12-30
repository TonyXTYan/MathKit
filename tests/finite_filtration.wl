Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","FiniteFiltration.wl"}]];
(* The checked-in fixtures use signed decimal tokens only; parse without executing text. *)
integer[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],If[StringStartsQ[s,"+"],FromDigits[StringDrop[s,1]],FromDigits[s]]];
seq[s_]:=integer/@StringSplit[s,","];
mat[s_]:=seq/@StringSplit[s,";"];
pairs[v_]:=Partition[v,2];
real[s_]:=Module[{parts=StringSplit[s,"e"],mant,ex=0,sign=1,t,d,den=1},
  mant=First[parts];If[Length[parts]==2,ex=integer[parts[[2]]]];
  If[StringStartsQ[mant,"-"],sign=-1;mant=StringDrop[mant,1]];
  t=StringSplit[mant,"."];d=FromDigits[StringJoin[t]];If[Length[t]==2,den=10^StringLength[t[[2]]]];
  N[sign d 10^ex/den,MachinePrecision]];
fixtures[n_]:=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures",n}],"Lines"];
lines=fixtures["finite-filtration.tsv"];
checks=Flatten[Table[
  {w,p,x,t,f,m,y,e}=StringSplit[line,"\t"];w=seq[w];p=mat[p];x=mat[x];t=seq[t];f=(#==1&/@seq[f]);m=If[m=="-",{},pairs/@mat[m]];y=mat[y];e=pairs[seq[e]];
  {VerificationTest[finiteFiltrationCertificate[w,p,x,t],<|"refining"->f[[1]],"adapted"->f[[2]],"martingale"->f[[3]],"stoppingTime"->f[[4]],"nextMeans"->m,"stopped"->y,"stoppedAdapted"->f[[5]],"stoppedMartingale"->f[[6]],"initialExpectation"->e[[1]],"terminalExpectation"->e[[2]],"stoppedExpectation"->e[[3]]|>],
   If[Length[p]>1,VerificationTest[finiteConditionalMeanExact[w,x[[2]],p[[1]]],m[[1]]],Nothing]},
  {line,lines}]];
close[a_,b_,log_]:=If[b===Null,a===Null,NumberQ[a]&&Abs[SetPrecision[a,Infinity]-SetPrecision[b,Infinity]]<=Max[If[log,10^-13,2^-1074],Abs[SetPrecision[b,Infinity]] 5 10^-12]];
num=fixtures["standard-distributions.tsv"];
checks2=Flatten[Table[
  {kind,aa,bb}=Take[StringSplit[line,"\t"],3];want=If[#=="-",Null,real[#]]&/@Drop[StringSplit[line,"\t"],3];
  got=Switch[kind,"Q",{exponentialQuantileReference[real[aa],real[bb]]},
    "E",Values[exponentialDistributionReference[real[aa],real[bb]]],
    "G",Values[geometricDistributionReference[real[aa],integer[bb]]]];
  Table[VerificationTest[close[got[[i]],want[[i]],kind!="Q"&&MemberQ[{4,5},i]],True],{i,Length[want]}],{line,num}]];
lowerBound=N[10^-100,MachinePrecision];
lowerExact=SetPrecision[lowerBound,Infinity];
report=TestReport[Join[checks,checks2,{VerificationTest[Length[lines],70],VerificationTest[Length[num],136],
  VerificationTest[finiteConditionalMeanExact[{1,2},{1,0},{0,0}],{{1,3},{1,3}}],
  VerificationTest[finiteConditionalMeanExact[{1,0},{1,0},{0,0}],$Failed],
  VerificationTest[exponentialQuantileReference[1,1],$Failed],
  VerificationTest[geometricDistributionReference[0.5,-1],$Failed],
  (* Exact pre-conversion domain and representability checks. *)
  VerificationTest[geometricDistributionReference[1+2^-54,0],$Failed],
  VerificationTest[geometricDistributionReference[1-2^-55,0],$Failed],
  VerificationTest[geometricDistributionReference[1,0]["pmf"],1.],
  VerificationTest[geometricDistributionReference[1-2^-53,0]["pmf"],N[1-2^-53,MachinePrecision]],
  VerificationTest[geometricDistributionReference[1/2,0]["pmf"],0.5],
  VerificationTest[geometricDistributionReference[1/3,0],$Failed],
  VerificationTest[geometricDistributionReference[lowerBound,0]["pmf"],lowerBound],
  VerificationTest[geometricDistributionReference[lowerExact-2^-385,0],$Failed],
  VerificationTest[exponentialQuantileReference[1,1+2^-54],$Failed],
  VerificationTest[exponentialQuantileReference[1,1-2^-55],$Failed],
  VerificationTest[TrueQ[exponentialQuantileReference[1,1-2^-53]>0],True],
  VerificationTest[exponentialDistributionReference[2^53+1,0],$Failed],
  VerificationTest[exponentialDistributionReference[2^53,0]["pdf"],N[2^53,MachinePrecision]],
  VerificationTest[exponentialDistributionReference[lowerBound,0]["pdf"],lowerBound]
}]];
Print[report];
(* Vendor-documented ReportSucceeded includes failed tests and non-test runtime failures. *)
If[!TrueQ[report["ReportSucceeded"]],Exit[1]];
Exit[0];
