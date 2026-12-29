Get["wolfram/Implicit.wl"];
assert[q_] := If[!TrueQ[q], Print["Implicit check failed: ", q]; Exit[1]];
near[x_,y_,tol_] := Max[Abs[Flatten[{x - N[y]}]]] < tol;
assert[near[SolveLinear[{{0,2},{1,2}},{4,7}],{3,2},10^-14]];
assert[SolveLinear[{{1,2},{2,4}},{1,2}] === $Failed];
phi[x_] := x[[1]] x[[2]]^2;
assert[near[NumericalGradient[phi,{2,3}],{9,12},10^-8]];
assert[near[NumericalHessian[phi,{2,3}],{{0,6},{6,4}},10^-6]];
assert[near[NumericalJacobian[Function[x,{x[[1]]^2,x[[1]]^3}],{2}],{{4},{12}},10^-8]];
r = NewtonSolve[Function[x,{x[[1]]^2-2}],{0.01}];
assert[near[r["root"],{Sqrt[2]},10^-11] && r["residual"] <= 10^-12];
assert[NewtonSolve[Function[x,{x[[1]]^2+1}],{0}] === $Failed];

decay[t_,y_] := -1000 y;
methods = {BackwardEulerStep,ImplicitMidpointStep,TrapezoidalStep,GaussLegendre4Step,RadauIIA3Step};
exact = {1/101,-49/51,-49/51,9412/10612,-194/10406};
Do[assert[near[methods[[i]][decay,0,{1},1/10],{exact[[i]]},10^-10]], {i,5}];
assert[near[BDF2Step[decay,0,{1},1/10,{2}],{2/203},10^-10]];
assert[near[GaussLegendre4Step[Function[{t,y},{t^3}],0,{0},1],{1/4},10^-10]];
assert[BackwardEulerStep[Function[{t,y},{}],0,{1},1] === $Failed];
assert[BDF2Step[decay,0,{1},1,{}] === $Failed];
(* One two-dimensional backward Euler update takes 1 + 4 + 1 calls. *)
calls = 0;
counted[t_,y_] := (calls++; {y[[2]],-y[[1]]});
assert[ListQ[BackwardEulerStep[counted,0,{1,0},1/128]] && calls == 6];
Print["Dense systems, numerical derivatives, Newton and implicit checks passed"];
