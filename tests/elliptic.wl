Get["wolfram/Elliptic.wl"];
near[x_, y_] := TrueQ[Abs[x - y] <= 10^-13 Abs[y]];

If[!TrueQ[
  CompleteK[0] == Pi/2 && CompleteE[0] == Pi/2 &&
  CompleteK[-1] === Infinity && CompleteE[1] == 1 &&
  KFromComplement[0] === Infinity && KFromComplement[1] == Pi/2 &&
  CompleteK[1/2] == EllipticK[1/4] && CompleteE[-1/2] == EllipticE[1/4] &&
  near[CompleteK[-0.5], N[EllipticK[1/4]]] &&
  near[CompleteE[0.5], N[EllipticE[1/4]]] &&
  near[KFromComplement[0.5], N[EllipticK[3/4]]] &&
  near[N[KFromComplement[1/4]], N[EllipticK[15/16]]] &&
  near[N[KFromComplement[10^-20]], N[Log[4] + 20 Log[10]]] &&
  near[KFromComplement[1.*^-20], N[Log[4] + 20 Log[10]]] &&
  CompleteK[2] === $Failed && CompleteE[I] === $Failed &&
  KFromComplement[-1/10] === $Failed && CompleteK[Infinity] === $Failed
], Print["Elliptic integral check failed"]; Exit[1]];
Print["Elliptic integral checks passed"];
