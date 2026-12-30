Get["wolfram/OrthogonalPolynomials.wl"];
(* Read the checked-in TSV as text, never evaluate arbitrary expressions. *)
signedInteger[s_String] := If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[StringTrim[s,"+"]]];
parseNumber[s_String] := Module[{e=StringSplit[ToLowerCase[s],"e"],m,d,sgn,exp},
  m=First[e]; exp=If[Length[e]==2,signedInteger[Last[e]],0];
  sgn=If[StringStartsQ[m,"-"],-1,1];m=StringTrim[m,"-"| "+"];
  d=StringSplit[m,"."];
  N[sgn FromDigits[StringJoin[d]] 10^(exp-If[Length[d]==2,StringLength[Last[d]],0])]
];
rows=StringSplit[StringTrim[Import["tests/special-functions/orthogonal-fixtures.tsv","Text"]],"\n"];
check[line_String]:=Module[{row=StringSplit[line,"\t"],f,n,x,coeff,ref,got},
  {f,n,x,coeff}=Take[row,4];n=signedInteger[n];x=parseNumber[x];
  coeff=signedInteger /@ StringSplit[coeff,","];ref=parseNumber /@ Drop[row,4];
  got=OrthogonalJet[f,n,x];
  TrueQ[OrthogonalCoefficients[f,n]===coeff && And@@Thread[Abs[got-Take[ref,3]]<=Take[ref,{4,6}]] && Abs[OrthogonalNormSquared[f,n]-ref[[7]]]<=2.*^-15 ref[[7]] && Abs[OrthogonalMode[f,n,x]-ref[[8]]]<=ref[[9]]]
];
If[!TrueQ[AllTrue[rows,check] && OrthogonalJet["laguerre",1,-1/10]===$Failed && OrthogonalJet["hermite",13,1]===$Failed],Print["Orthogonal mode check failed"];Exit[1]];
Print["Orthogonal mode checks passed"];
