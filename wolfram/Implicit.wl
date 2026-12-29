(* Dense real systems, centred differences, Newton iteration and implicit vector steps. *)
BeginPackage["MathKit`Implicit`"];
SolveLinear::usage = "SolveLinear[a,b] solves a dense square system by scaled partial pivoting.";
NumericalGradient::usage = "NumericalGradient[f,x] differentiates a scalar function of a vector.";
NumericalJacobian::usage = "NumericalJacobian[f,x] gives one row per output and one column per input.";
NumericalHessian::usage = "NumericalHessian[f,x] estimates the symmetric second derivative matrix.";
NewtonSolve::usage = "NewtonSolve[f,x,tol,limit] returns the root, residual norm and iteration count.";
BackwardEulerStep::usage = "BackwardEulerStep[f,t,y,h] applies implicit Euler.";
ImplicitMidpointStep::usage = "ImplicitMidpointStep[f,t,y,h] applies implicit midpoint.";
TrapezoidalStep::usage = "TrapezoidalStep[f,t,y,h] applies the implicit trapezoidal rule.";
GaussLegendre4Step::usage = "GaussLegendre4Step[f,t,y,h] applies two-stage Gauss–Legendre.";
RadauIIA3Step::usage = "RadauIIA3Step[f,t,y,h] applies two-stage Radau IIA.";
BDF2Step::usage = "BDF2Step[f,t,y,h,previous] uses the previous state at t-h.";
Begin["`Private`"];

require[q_] := If[!TrueQ[q], Throw[$Failed,invalid]];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
finite[x_] := (require[realQ[x]]; N[x]);
vec[x_,n_] := (require[ListQ[x] && n > 0 && Length[x] == n && VectorQ[x,realQ]]; N[x]);
mag[x_] := Max[Abs[x]];

linear[m_,b_] := Module[{x,n=Length[b],a,scale,pivot,row,factor,v},
  x = vec[b,n];
  require[ListQ[m] && Length[m] == n];
  a = Table[
    row = vec[m[[i]],n];
    scale = mag[row];
    require[scale > 0];
    vec[Append[row,x[[i]]]/scale,n+1], {i,n}];
  Do[
    pivot = k;
    Do[If[Abs[a[[i,k]]] > Abs[a[[pivot,k]]], pivot=i], {i,k+1,n}];
    row = a[[k]]; a[[k]] = a[[pivot]]; a[[pivot]] = row;
    require[Abs[a[[k,k]]] > n $MachineEpsilon];
    Do[
      factor = a[[i,k]]/a[[k,k]];
      a[[i]] = vec[a[[i]] - factor a[[k]],n+1], {i,k+1,n}],
    {k,n}];
  Do[
    v = a[[i,n+1]];
    Do[v -= a[[i,j]] x[[j]], {j,i+1,n}];
    x[[i]] = finite[v/a[[i,i]]], {i,n,1,-1}];
  x
];
SolveLinear[m_,b_] := Catch[linear[m,b],invalid];

offset[x_,i_,d_] := ReplacePart[x,i -> finite[x[[i]]+d]];
width[v_,p_] := $MachineEpsilon^p Max[1.,Abs[v]];
jac[f_,p_,rows_:Automatic] := Module[{x=vec[p,Length[p]],centre,m=rows,h,u,v,columns},
  If[m === Automatic, centre = f[x]; m = Length[centre]; vec[centre,m]];
  columns = Table[
    h = width[x[[j]],1/3];
    u = offset[x,j,h]; v = offset[x,j,-h];
    vec[(vec[f[u],m]-vec[f[v],m])/(u[[j]]-v[[j]]),m],
    {j,Length[x]}];
  Table[columns[[j,i]], {i,m}, {j,Length[x]}]
];
NumericalJacobian[f_,x_] := Catch[jac[f,x],invalid];
NumericalGradient[f_,x_] := Catch[First[jac[Function[p,{f[p]}],x]],invalid];

NumericalHessian[f_,p_] := Catch[Module[
  {x=vec[p,Length[p]],n=Length[p],centre,h,d,u,v,span,hess,slope},
  centre = finite[f[x]];
  hess = ConstantArray[0.,{n,n}];
  Do[
    h = width[x[[i]],1/4];
    u = offset[x,i,h]; v = offset[x,i,-h]; span = u[[i]]-v[[i]];
    hess[[i,i]] = finite[2 ((finite[f[u]]-centre)/(u[[i]]-x[[i]]) -
      (centre-finite[f[v]])/(x[[i]]-v[[i]]))/span];
    Do[
      d = width[x[[j]],1/4];
      slope[z_] := (finite[f[offset[z,j,d]]] - finite[f[offset[z,j,-d]]])/
        ((x[[j]]+d)-(x[[j]]-d));
      hess[[i,j]] = finite[(slope[u]-slope[v])/span];
      hess[[j,i]] = hess[[i,j]], {j,i-1}], {i,n}];
  hess
],invalid];

newton[f_,initial_,tol_,limit_,relative_] := Module[
  {x,n=Length[initial],r,it=0,unit,delta,trial,next,scale,improved},
  require[realQ[tol] && tol > 0 && IntegerQ[limit] && limit > 0];
  x = vec[initial,n]; r = vec[f[x],n];
  unit := If[relative,Max[mag[initial],mag[x]],1.];
  While[mag[r] > tol unit,
    require[it < limit];
    delta = linear[jac[f,x,n],r];
    scale = 1.; improved = False;
    While[!improved,
      require[scale >= 2^-24];
      trial = vec[x - scale delta,n]; next = vec[f[trial],n];
      If[mag[next] < mag[r], x = trial; r = next; improved = True, scale /= 2]
    ];
    it++];
  <|"root" -> x, "residual" -> mag[r], "iterations" -> it|>
];
NewtonSolve[f_,x_,tol_:1.*^-12,limit_:32] := Catch[newton[f,x,tol,limit,False],invalid];

(* Stage times, stage weights and optional output weights. Eliminate known stages. *)
d = Sqrt[3]/6;
be = {{1},{{1}},{}};
mid = {{1/2},{{1/2}},{1}};
trap = {{1},{{1/2}},{}};
gl = {{1/2-d,1/2+d},{{1/4,1/4-d},{1/4+d,1/4}},{1/2,1/2}};
radau = {{1/3,1},{{5/12,-1/12},{3/4,1/4}},{}};
bdf = {{1},{{2/3}},{}};
implicit[table_,f_,time_,state_,step_,old_:None] := Catch[Module[
  {t=finite[time],h=finite[step],n=Length[state],y,end,c,a,b,times,base,rates,residual,root},
  y = vec[state,n];
  If[table === bdf, vec[old,n]];
  If[h == 0, Return[y]];
  end = finite[t+h]; require[end =!= t];
  {c,a,b} = table;
  times = Table[If[w == 1, end, With[{s=finite[t+w h]},require[s =!= t && s =!= end]; s]], {w,c}];
  base = Which[table === trap, y + h vec[f[t,y],n]/2,
    table === bdf, y + (y-old)/3, True, y];
  rates[z_] := MapThread[Function[{s,p},vec[f[s,p],n]],{times,Partition[z,n]}];
  residual[z_] := Flatten[Partition[z,n] - ConstantArray[base,Length[c]] - h (a . rates[z])];
  root = newton[residual,Flatten[ConstantArray[y,Length[c]]],1.*^-12,32,True]["root"];
  If[b == {}, Take[root,-n], vec[y + h (b . rates[root]),n]]
],invalid];

BackwardEulerStep[f_,t_,y_,h_] := implicit[be,f,t,y,h];
ImplicitMidpointStep[f_,t_,y_,h_] := implicit[mid,f,t,y,h];
TrapezoidalStep[f_,t_,y_,h_] := implicit[trap,f,t,y,h];
GaussLegendre4Step[f_,t_,y_,h_] := implicit[gl,f,t,y,h];
RadauIIA3Step[f_,t_,y_,h_] := implicit[radau,f,t,y,h];
BDF2Step[f_,t_,y_,h_,old_] := implicit[bdf,f,t,y,h,old];
End[];
EndPackage[];
