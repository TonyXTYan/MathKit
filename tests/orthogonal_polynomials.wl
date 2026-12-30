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
(* Exact bit checks at adjacent machine values around the bounded domain. *)
insideH=N[8-2^-50]; outsideH=N[8+2^-49]; insideL=N[32-2^-48]; outsideL=N[32+2^-47];
If[!TrueQ[And@@(MachineNumberQ /@ {insideH,outsideH,insideL,outsideL}) &&
  OrthogonalStored[insideH]===8-2^-50 && OrthogonalStored[outsideH]===8+2^-49 &&
  OrthogonalStored[insideL]===32-2^-48 && OrthogonalStored[outsideL]===32+2^-47 &&
  And@@Table[OrthogonalJet["hermite",1,v]=!=$Failed,{v,{-8.,-insideH,insideH,8.}}] &&
  And@@Table[OrthogonalJet["hermite",1,v]===$Failed && OrthogonalMode["hermite",1,v]===$Failed,{v,{-outsideH,outsideH}}] &&
  And@@Table[OrthogonalJet["laguerre",1,v]=!=$Failed,{v,{0.,insideL,32.}}] &&
  OrthogonalJet["laguerre",1,outsideL]===$Failed && OrthogonalMode["laguerre",1,outsideL]===$Failed &&
  OrthogonalStored[1/3]===1/3 && OrthogonalStored[8]===8 &&
  OrthogonalJet["hermite",1,8-2^-80]=!=$Failed && OrthogonalJet["hermite",1,8+2^-80]===$Failed &&
  OrthogonalJet["hermite",1,-8-2^-80]===$Failed && OrthogonalJet["laguerre",1,32+2^-80]===$Failed &&
  OrthogonalJet["laguerre",1,-2^-80]===$Failed],Print["Orthogonal exact boundary checks failed"];Exit[1]];
Print["Orthogonal mode checks passed"];
