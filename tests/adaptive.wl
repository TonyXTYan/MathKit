Get["wolfram/Adaptive.wl"];
assert[q_] := If[!TrueQ[q], Print["Adaptive check failed: ", q]; Exit[1]];

(* A quadratic forcing distinguishes the three fixed methods. *)
q[t_,y_] := {t^2};
assert[EulerStep[q,0,{0},1] == {0}];
assert[HeunStep[q,0,{0},1] == {1/2}];
assert[RalstonStep[q,0,{0},1] == {1/3}];
assert[HeunStep[q,0,{},1] === $Failed];

field[t_,y_] := {y[[2]], t - y[[1]]};
exact = N[{1+Cos[1]-Sin[1],1-Sin[1]-Cos[1]}];
Do[
  r = IntegrateAdaptive[field,0,{1,0},1,method,1,1.*^-5,1.*^-5];
  assert[r["time"] == 1 && r["accepted"] > 1 && r["rejected"] > 0];
  assert[Max[Abs[r["state"] - exact]] < 1.*^-5];
  back = IntegrateAdaptive[q,1,{1/3},0,method,2];
  assert[back["time"] == 0 && Abs[First[back["state"]]] < 1.*^-14];
  assert[IntegrateAdaptive[field,0,{1,0},1,method,1,1.*^-9,1.*^-9,1] === $Failed],
  {method,{"dopri5","rkf45","bs"}}];

assert[IntegrateAdaptive[q,1,{3},1]["accepted"] == 0];
assert[IntegrateAdaptive[q,0,{0},1,"bad"] === $Failed];
assert[IntegrateAdaptive[q,0,{0},1,"bs",0] === $Failed];
assert[IntegrateAdaptive[q,0,{0},1,"dopri5",1,0] === $Failed];
assert[IntegrateAdaptive[q,1.,{0},2.,"rkf45",1.*^-20] === $Failed];
assert[IntegrateAdaptive[q,0,{0,0},1] === $Failed];
Print["Fixed and adaptive checks passed"];
