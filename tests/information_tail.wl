Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","InformationTail.wl"}]];
integer[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],If[StringStartsQ[s,"+"],FromDigits[StringDrop[s,1]],FromDigits[s]]];
seq[s_]:=integer/@StringSplit[s,","];
real[s_]:=Module[{parts=StringSplit[s,"e"],mant,ex=0,sign=1,t,d,den=1},
  mant=First[parts];If[Length[parts]==2,ex=integer[parts[[2]]]];
  If[StringStartsQ[mant,"-"],sign=-1;mant=StringDrop[mant,1]];
  t=StringSplit[mant,"."];d=FromDigits[StringJoin[t]];If[Length[t]==2,den=10^StringLength[t[[2]]]];
  N[sign d 10^ex/den,MachinePrecision]];
numbers[v_]:=If[#=="-",Null,real[#]]&/@v;
fixture[n_]:=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures",n}],"Lines"];
close[a_,b_,tol_]:=If[b===Null,a===Null,NumberQ[a]&&Abs[SetPrecision[a,Infinity]-SetPrecision[b,Infinity]]<=Max[2^-1074,Abs[SetPrecision[b,Infinity]] tol]];
A=fixture["finite-information.tsv"];H=fixture["huffman.tsv"];cgfRows=fixture["bernoulli-cgf.tsv"];T=fixture["binomial-tail.tsv"];
checks1=Flatten[Table[{p,q,h,c,d,s}=StringSplit[line,"\t"];g=finiteInformationMetrics[seq[p],seq[q]];want=numbers[{h,c,d}];
  Join[Table[VerificationTest[close[Values[g][[i]],want[[i]],5 10^-12],True],{i,3}],{VerificationTest[g["supportMismatch"],s=="1"]}],{line,A}]];
checks2=Flatten[Table[{w,s,c,cost,total,avg,b}=StringSplit[line,"\t"];W=seq[w];S=If[s=="-",{},seq[s]];bits=If[b=="-","",b];codes=If[#=="-",Null,#]&/@StringSplit[c,","];
  {VerificationTest[huffmanCodebookExact[W],<|"codes"->codes,"weightedBits"->integer[cost],"totalWeight"->integer[total],"averageBits"->seq[avg]|>],
   VerificationTest[huffmanEncodeExact[W,S],bits],VerificationTest[huffmanDecodeExact[W,bits],S]},{line,H}]];
checks3=Flatten[Table[parts=StringSplit[line,"\t"];g=bernoulliCgfReference[integer[parts[[1]]],real[parts[[2]]]];want=numbers[Drop[parts,2]];
  Table[VerificationTest[close[Values[g][[i]],want[[i]],5 10^-11],True],{i,Length[want]}],{line,cgfRows}]];
checks4=Flatten[Table[parts=StringSplit[line,"\t"];g=binomialTailRateReference@@(integer/@Take[parts,3]);want=numbers[Drop[parts,3]];
  Table[VerificationTest[close[Values[g][[i]],want[[i]],5 10^-11],True],{i,Length[want]}],{line,T}]];
report=TestReport[Join[checks1,checks2,checks3,checks4,{VerificationTest[Length[A],76],VerificationTest[Length[H],72],VerificationTest[Length[cgfRows],71],VerificationTest[Length[T],79],
  VerificationTest[finiteInformationMetrics[{1,0},{0,1}]["klDivergence"],Null],
  VerificationTest[huffmanDecodeExact[{0,5},"1"],$Failed],VerificationTest[huffmanDecodeExact[{1,1,1},"1"],$Failed],
  VerificationTest[binomialTailRateReference[4097,1,1],$Failed]}]];
Print[report];If[!TrueQ[report["ReportSucceeded"]],Exit[1],Exit[0]];
