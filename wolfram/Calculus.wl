(* Polynomial calculus, interpolation and fixed-grid quadrature. *)
BeginPackage["MathKit`Calculus`"];
PolynomialValue::usage = "PolynomialValue[a,x] evaluates ascending coefficients.";
PolynomialJet::usage = "PolynomialJet[a,x] returns {value, first, second}.";
DerivativeCoefficients::usage = "DerivativeCoefficients[a] returns ascending derivative coefficients.";
AntiderivativeCoefficients::usage = "AntiderivativeCoefficients[a] returns the zero-constant primitive.";
PolynomialIntegral::usage = "PolynomialIntegral[a,lo,hi] returns the signed integral.";
NewtonCoefficients::usage = "NewtonCoefficients[x,y] returns Newton divided differences.";
EvaluateNewton::usage = "EvaluateNewton[x,c,t] evaluates the Newton interpolant.";
CompositeTrapezoid::usage = "CompositeTrapezoid[f,lo,hi,n] uses n equal panels.";
CompositeSimpson::usage = "CompositeSimpson[f,lo,hi,n] uses n even equal panels.";
Begin["`Private`"];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
finite[x_] := If[realQ[x], x, Throw[$Failed, calcFailure]];
vector[a_] := If[ListQ[a] && Length[a] > 0, finite /@ a, Throw[$Failed, calcFailure]];
nodes[a_] := Module[{x = vector[a]},
  If[Length[x] > 512 || Length[DeleteDuplicates[x, TrueQ[#1 == #2] &]] != Length[x],
    Throw[$Failed, calcFailure]]; x];

PolynomialValue[a_, x_] := Catch[Module[{p = 0, c = vector[a], t = finite[x]},
  Do[p = finite[t p + c[[i]]], {i, Length[c], 1, -1}]; p], calcFailure];
PolynomialJet[a_, x_] := Catch[Module[{p = 0, d = 0, e = 0, c = vector[a], t = finite[x]},
  Do[e = finite[t e + 2 d]; d = finite[t d + p]; p = finite[t p + c[[i]]],
    {i, Length[c], 1, -1}]; {p,d,e}], calcFailure];
DerivativeCoefficients[a_] := Catch[Module[{c = vector[a]},
  If[Length[c] == 1, {0}, Table[finite[(i-1) c[[i]]], {i, 2, Length[c]}]]], calcFailure];
(* Machine-number equality in Equal is approximate. Compare stored values
   for grid/under-resolution guards, not an approximate equality of large endpoints. *)
asStored[x_] := If[MachineNumberQ[x], SetPrecision[x, Infinity], x];
sameNumber[a_,b_] := TrueQ[asStored[a] == asStored[b]];
primitiveCoefficient[v_,i_] := Module[{},
  If[MachineNumberQ[v] && i > 1 && !sameNumber[v,0] &&
     TrueQ[Abs[asStored[v]] < i asStored[$MinMachineNumber]],
    Throw[$Failed, calcFailure]];
  finite[v/i]];
primitive[a_] := Prepend[MapIndexed[primitiveCoefficient[#1,First[#2]] &, vector[a]], 0];
AntiderivativeCoefficients[a_] := Catch[primitive[a], calcFailure];
PolynomialIntegral[a_, lo_, hi_] := Catch[Module[{c = vector[a], l = finite[lo],
    h = finite[hi], width, p = 0, q = 0},
  If[sameNumber[l,h], Return[0]];
  width = finite[h-l]; c = primitive[c];
  Do[q = finite[l q+p]; If[i > 1, p = finite[h p+c[[i]]]], {i, Length[c], 1, -1}];
  finite[width q]], calcFailure];
NewtonCoefficients[a_, y_] := Catch[Module[{x = nodes[a], c = vector[y], span},
  If[Length[x] != Length[c], Return[$Failed]];
  Do[Do[span = finite[x[[i]]-x[[i-order]]];
    c[[i]] = finite[(c[[i]]-c[[i-1]])/span],
    {i, Length[x], order+1, -1}], {order, 1, Length[x]-1}]; c], calcFailure];
EvaluateNewton[a_, b_, t_] := Catch[Module[{x = nodes[a], c = vector[b], z = finite[t], p},
  If[Length[x] != Length[c], Return[$Failed]]; p = Last[c];
  Do[p = finite[p finite[z-x[[i]]] + c[[i]]], {i, Length[c]-1, 1, -1}]; p], calcFailure];
quadrature[f_, lo_, hi_, n_, useSimpson_] := Catch[Module[{l = finite[lo], h = finite[hi],
    sign, width, step, prev, x, w, value, weighted, term, next, total = 0, correction = 0},
  If[!IntegerQ[n] || n < 1 || n > 1000000 || (useSimpson && OddQ[n]), Return[$Failed]];
  If[sameNumber[l,h], Return[0]]; sign = If[TrueQ[asStored[l] < asStored[h]], 1, -1];
  If[sign < 0, {l,h} = {h,l}];
  width = finite[h-l]; step = width/n;
  If[!TrueQ[asStored[step] > 0], Throw[$Failed, calcFailure]]; prev = l;
  Do[x = If[i == n, h, finite[l+i step]];
    If[i > 0 && !TrueQ[asStored[prev] < asStored[x] <= asStored[h] &&
        Abs[(asStored[x]-asStored[prev])/asStored[step]-1] <= 10^-8],
      Throw[$Failed, calcFailure]]; prev = x;
    w = If[useSimpson, If[i == 0 || i == n, 1, If[OddQ[i], 4, 2]]/(3 n),
      If[i == 0 || i == n, 1/2, 1]/n];
    value = finite[f[x]];
    If[MachineNumberQ[value] && !sameNumber[value,0] &&
       TrueQ[Abs[asStored[value]] w < asStored[$MinMachineNumber]],
      Throw[$Failed, calcFailure]];
    weighted = finite[w value];
    term = finite[weighted-correction]; next = finite[total+term];
    correction = finite[(next-total)-term]; total = next,
    {i, 0, n}]; finite[sign width total]], calcFailure];
CompositeTrapezoid[f_,lo_,hi_,n_] := quadrature[f,lo,hi,n,False];
CompositeSimpson[f_,lo_,hi_,n_] := quadrature[f,lo,hi,n,True];
End[];
EndPackage[];
