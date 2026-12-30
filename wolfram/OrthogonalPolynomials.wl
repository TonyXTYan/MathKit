(* Physicists' Hermite and ordinary Laguerre, explicitly bounded. *)
OrthogonalValid[f_, n_] := MemberQ[{"hermite", "laguerre"}, f] && IntegerQ[n] && 0<=n<=12;
(* Bound checks use the exact stored real, while exact integers and
   rationals retain their value. Rationalize[x,0] can lose boundary bits. *)
OrthogonalStored[x_] := If[Head[x] === Real, SetPrecision[x, Infinity], x];
OrthogonalFactors[f_, k_] := If[f==="hermite", {0,2,2 k}, {2 k+1,-1,k^2}];
OrthogonalCoefficients[f_, n_] := Module[{prev={}, p={1}, a,b,c,k},
  If[!OrthogonalValid[f,n], Return[$Failed]];
  Do[
    {a,b,c}=OrthogonalFactors[f,k];
    {prev,p}={p,Table[a If[1<=j<=Length[p],p[[j]],0]+b If[2<=j<=Length[p]+1,p[[j-1]],0]-c If[1<=j<=Length[prev],prev[[j]],0],{j,k+2}]},
    {k,0,n-1}];
  If[Max[Abs[p]]>2^53-1,$Failed,p]
];
OrthogonalJet[f_,n_,x_] := Module[{prev={0.,0.,0.},p={1.,0.,0.},u,a,b,c,z,k},
  If[!OrthogonalValid[f,n] || !MatchQ[x,_Integer|_Rational|_Real] || !TrueQ[If[f==="hermite",-8<=OrthogonalStored[x]<=8,0<=OrthogonalStored[x]<=32]],Return[$Failed]];
  u=N[x];
  Do[
    {a,b,c}=OrthogonalFactors[f,k];z=a+b u;
    {prev,p}={p,{z p[[1]]-c prev[[1]], z p[[2]]+b p[[1]]-c prev[[2]],z p[[3]]+2 b p[[2]]-c prev[[3]]}},
    {k,0,n-1}];
  p/If[f==="hermite",1,n!]
];
OrthogonalNormSquared[f_,n_] := If[OrthogonalValid[f,n], If[f==="hermite",N[2^n n! Sqrt[Pi]],1.],$Failed];
OrthogonalMode[f_,n_,x_] := Module[{p=OrthogonalJet[f,n,x]},If[p===$Failed,$Failed,p[[1]] Exp[If[f==="hermite",-x^2/2,-x/2]]/Sqrt[OrthogonalNormSquared[f,n]]]];
