(* Points {x,y} and terms {k,x,y}. Time in cycles, phase in radians. *)
BeginPackage["MathKit`Fourier`"];
Lissajous::usage = "Lissajous[t,p,q,phase] evaluates two planar oscillators.";
FourierCoefficients::usage = "FourierCoefficients[samples] returns the normalised complex DFT.";
FourierPoint::usage = "FourierPoint[terms,t] sums the supplied rotating vectors.";
Begin["`Private`"];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
frequencyQ[k_] := IntegerQ[k] && Abs[k] < 2^53;
pointQ[z_] := ListQ[z] && Length[z] == 2 && VectorQ[z, realQ];
termQ[z_] := ListQ[z] && Length[z] == 3 && frequencyQ[First[z]] && pointQ[Rest[z]];
(* Recover the exact stored time before signed fractional reduction. A
   fixed 2^-110 grid discards even normal time values such as 2^-120.
   Preserve exact input and delay numerical conversion until trig evaluation. *)
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
angle[k_, t_] := 2 Pi FractionalPart[k FractionalPart[stored[t]]];
trig[f_, a_, approx_] := If[approx,N[f[a],MachinePrecision],f[a]];
rotate[{x_, y_}, a_, approx_] := Module[{c=trig[Cos,a,approx],s=trig[Sin,a,approx]},
  {x c-y s,y c+x s}];
Lissajous[t_, p_, q_, phase_:0] :=
  If[realQ[t] && frequencyQ[p] && frequencyQ[q] && realQ[phase],
    {trig[Sin,angle[p,t]+stored[phase],InexactNumberQ[t]||InexactNumberQ[phase]],
     trig[Sin,angle[q,t],InexactNumberQ[t]]}, $Failed];

(* Preserve exact symbolic sums; use compensated addition for numeric approximate terms. *)
compensatedTotal[v_] := If[AllTrue[v,!InexactNumberQ[#]&],Total[v],
 Module[{s=0.,c=0.,t},Do[t=s+x;c=c+If[Abs[s]>=Abs[x],(s-t)+x,(x-t)+s];s=t,{x,v}];s+c]];
FourierCoefficients[samples_] := Module[{n = Length[samples], k, terms, c, s, parts},
  If[!ListQ[samples] || n == 0 || !AllTrue[samples, pointQ], Return[$Failed]];
  terms = Table[
    k = If[b <= n/2, b, b - n];
    parts=Table[c=Cos[2 Pi Mod[k j,n]/n];s=Sin[2 Pi Mod[k j,n]/n];
      {samples[[j+1,1]] c,samples[[j+1,2]] s,samples[[j+1,2]] c,-samples[[j+1,1]] s},{j,0,n-1}];
    Prepend[{compensatedTotal[Flatten[parts[[All,1;;2]]]],
      compensatedTotal[Flatten[parts[[All,3;;4]]]]}/n,k],
    {b, 0, n - 1}];
  If[AllTrue[terms, termQ], terms, $Failed]
];

FourierPoint[terms_, t_] := Module[{z},
  If[!realQ[t] || !ListQ[terms] || !AllTrue[terms, termQ], Return[$Failed]];
  z = {0, 0} + Total[rotate[Rest[#], angle[First[#], t], InexactNumberQ[t]] & /@ terms];
  If[pointQ[z], z, $Failed]
];
End[];
EndPackage[];
