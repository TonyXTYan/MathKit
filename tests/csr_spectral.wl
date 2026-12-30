Get["wolfram/CsrSpectral.wl"];
CsrParseInt[s_String] := If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[StringTrim[s,"+"]]];
CsrParseNumber[s_String] := Module[{e=StringSplit[ToLowerCase[s],"e"],m,d,sgn,exp},
  m=First[e];exp=If[Length[e]==2,CsrParseInt[Last[e]],0];
  sgn=If[StringStartsQ[m,"-"],-1,1];m=StringTrim[m,"-"| "+"];
  d=StringSplit[m,"."];
  N[sgn FromDigits[StringJoin[d]] 10^(exp-If[Length[d]==2,StringLength[Last[d]],0])]
];
CsrUnpack[a_List] := Module[{n,m,k,o},{n,m,k}=Round[Take[a,3]];o=4+n;
  {<|"rows"->n,"cols"->m,"rowPtr"->Round[Take[a,{4,o}]],"columns"->Round[Take[a,{o+1,o+k}]],"values"->Round[Take[a,{o+k+1,o+2k}]]|>,Drop[a,o+2k]}
];
CsrPack[m_] := Join[{m["rows"],m["cols"],Length[m["values"]]},m["rowPtr"],m["columns"],m["values"]];
ExactFixture[line_] := Module[{f=StringSplit[line,"\t"],op,a,rest,w,r,got},
  op=f[[1]];{a,rest}=CsrUnpack[CsrParseInt /@ StringSplit[f[[2]],","]];w=CsrParseInt /@ StringSplit[f[[3]],","];
  got=Switch[op,"matvec",CSRMatvecExact[a,rest],"transpose",CsrPack[CSRTransposeExact[a]],_,
    r=CSRRayleighCertificate[a,rest];Join[r["rayleigh"],r["residualSquared"],{r["normSquared"],Boole[r["exactEigenpair"]],r["lower"],r["upper"]},r["image"]]];
  got===w
];
NumericFixture[line_] := Module[{f=StringSplit[line,"\t"],op,a,rest,w,tol,meta,r,got},
  op=f[[1]];{a,rest}=CsrUnpack[CsrParseNumber /@ StringSplit[f[[2]],","]];
  meta=StringSplit[f[[3]],","];w=CsrParseNumber /@ StringSplit[f[[4]],","];tol=CsrParseNumber /@ StringSplit[f[[5]],","];
  r=If[op==="power",CSRPowerSequence[a,Round[Rest[rest]],Round[First[rest]]],CSRConjugateGradient[a,Round[Drop[rest,2]],Round[First[rest]],rest[[2]]]];
  If[r===$Failed,Return[False]];
  If[{r["status"],r["iterations"],r["lower"],r["upper"]}=!=Join[{First[meta]},CsrParseInt /@ Rest[meta]],Return[False]];
  got=If[op==="power",Join[r["vector"],Flatten[Lookup[r["trace"],{"rayleigh","residual"}]]],Join[r["solution"],Flatten[Lookup[r["trace"],{"residual","errorBound"}]]]];
  TrueQ[Length[got]==Length[w]&&And@@Thread[Abs[got-w]<=tol]]
];
exact=StringSplit[Import["tests/linear-algebra/csr-exact-fixtures.tsv","Text"],"\n"];
numeric=StringSplit[Import["tests/linear-algebra/csr-numeric-fixtures.tsv","Text"],"\n"];
If[!TrueQ[AllTrue[exact,ExactFixture]&&AllTrue[numeric,NumericFixture]],Print["CSR fixture check failed"];Exit[1]];
Print["CSR exact and iterative checks passed"];
