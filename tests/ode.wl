Get["wolfram/Ode.wl"];
f[t_, y_] := {y[[2]], t - y[[1]]};
m = MidpointStep[f, 0, {1, 0}, 1/10];
r = RK4Step[f, 0, {1, 0}, 1/10];
If[!TrueQ[
  m == {199/200, -19/200} &&
  r == {238841/240000, -7587/80000} &&
  RK4Step[Function[{t, y}, {t^3}], 0, {0}, 1] == {1/4} &&
  MidpointStep[Function[{t, y}, {}], 0, {1}, 1] === $Failed &&
  RK4Step[f, 0, {}, 1] === $Failed
], Print[{m, r}]; Exit[1]];
Print["Midpoint and RK4 checks passed"];
