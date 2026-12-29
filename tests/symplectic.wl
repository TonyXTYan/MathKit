Get["wolfram/Symplectic.wl"];
assert[expr_] := If[!TrueQ[expr], Print["Splitting check failed: ", expr]; Exit[1]];
force[q_] := -q;
state = SymplecticEulerKickStep[Identity,force,{1},{0},1/5];
assert[state["q"] == {24/25} && state["p"] == {-1/5}];
back = SymplecticEulerDriftStep[Identity,force,state["q"],state["p"],-1/5];
assert[back["q"] == {1} && back["p"] == {0}];
state = VelocityVerletStep[Identity,force,{1},{0},1/5];
assert[state["q"] == {49/50} && state["p"] == {-99/500}];
state = PositionVerletStep[Identity,force,{1},{0},1/5];
assert[state["q"] == {49/50} && state["p"] == {-1/5}];

(* Compare to the exact unit oscillator solution at t=0.2. *)
Do[
  state = method[[1]][Identity,force,{1.},{0.},0.2];
  error = Norm[Join[state["q"],state["p"]] - {Cos[0.2],-Sin[0.2]}];
  assert[error < method[[2]]],
  {method,{{Ruth3Step,5*10^-5},{Yoshida4Step,10^-5},{Yoshida6Step,5*10^-7}}}];
Do[
  state = method[Identity,force,{1.,0.},{0.,2.},0.3];
  back = method[Identity,force,state["q"],state["p"],-0.3];
  assert[Norm[back["q"] - {1,0}] + Norm[back["p"] - {0,2}] < 10^-12],
  {method,{VelocityVerletStep,PositionVerletStep,Yoshida4Step,Yoshida6Step}}];
assert[VelocityVerletStep[Identity,force,{1},{},0] === $Failed];
assert[Ruth3Step[Identity,Function[z,{Infinity}],{1},{0},1] === $Failed];
assert[Yoshida6Step[Identity,force,{1},{0},Infinity] === $Failed];
Print["Euler, Verlet, Ruth and Yoshida checks passed"];
