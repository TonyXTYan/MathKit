Get["wolfram/OdePdeReference.wl"];
PdeSignedInteger[s_String] := If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[StringTrim[s,"+"]]];
PdeParseNumber[s_String] := Module[{e=StringSplit[ToLowerCase[s],"e"],m,d,sgn,exp},
  m=First[e]; exp=If[Length[e]==2,PdeSignedInteger[Last[e]],0];
  sgn=If[StringStartsQ[m,"-"],-1,1];m=StringTrim[m,"-"| "+"];
  d=StringSplit[m,"."];
  N[sgn FromDigits[StringJoin[d]] 10^(exp-If[Length[d]==2,StringLength[Last[d]],0])]
];
rows=StringSplit[StringTrim[Import["tests/numerical-analysis/ode-pde-fixtures.tsv","Text"]],"\n"];
check[line_] := Module[{row=StringSplit[line,"\t"],op,a,want,tol,got,b,c,n,old,p},
  op=First[row];{a,want,tol}=Map[PdeParseNumber,StringSplit[# ,","]]& /@ Rest[row];
  got=Switch[op,
    "logistic",{LogisticReference@@a},
    "oscillator",DampedOscillatorReference@@a,
    "transport",UpwindTransport[Rest[a],First[a]],
    "laplace",Flatten[LaplaceJacobi[Drop[a,2],Round[a[[1]]],Round[a[[2]]]]],
    _,{b,c,n}=Take[a,3];n=Round[n];b=If[b==0,"fixed","periodic"];old=Take[a,{4,3+n}];p=Drop[a,3+n];If[op==="start",WaveStart[p,old,c,b],WaveStep[old,p,c,b]]
  ];
  TrueQ[Length[got]==Length[want]&&And@@MapThread[(TrueQ[Abs[PdeStored[#1]-PdeStored[#2]]<=PdeStored[#3]])&,{got,want,tol}]]
];
If[!TrueQ[AllTrue[rows,check]&&UpwindTransport[{1,2,3},2]===$Failed&&WaveStep[{0,1,0},{0,1,0},-1]===$Failed&&WaveStep[{0,1,0},{0,1,0},N[1+2^-52]]===$Failed],Print["ODE/PDE check failed"];Exit[1]];
Print["ODE/PDE reference checks passed"];
