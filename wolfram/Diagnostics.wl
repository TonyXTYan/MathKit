(* Orbit and tangent diagnostics. See docs/diagnostics.md. *)
BeginPackage["MathKit`Diagnostics`"];
LyapunovGrowth::usage = "LyapunovGrowth[map,tangent,x,u,steps,dt,burn] renormalises after each map step.";
BifurcationSweep::usage = "BifurcationSweep[map,parameters,x0,burn,keep] restarts at x0 for each parameter.";
DetectPeriod::usage = "DetectPeriod[values,maxPeriod,tol] returns a lag matching three cycles, or zero.";
PoincareSection::usage = "PoincareSection[path,axis,level,direction] gives interpolated crossing states.";
RecurrenceStats::usage = "RecurrenceStats[path,small,large,skip] counts pairs at two distance thresholds.";
Begin["`Private`"];
require[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
vecQ[x_] := ListQ[x] && Length[x]>0 && VectorQ[x,realQ];
pathQ[x_] := MatrixQ[x,realQ] && Length[x]>1 && Length[First[x]]>0;
countQ[n_] := IntegerQ[n] && n>=0;
LyapunovGrowth[map_,tangent_,x0_,u0_,steps_,dt_:1,burn_:0] :=
 Catch[Module[{x=x0,u=u0,growth=0,length,d=Length[x0]},
   require[vecQ[x] && vecQ[u] && Length[u]==d && countQ[steps] && steps>0 &&
           countQ[burn] && realQ[dt] && dt>0 && Norm[u]>0];
   u=u/Norm[u];
   Do[u=tangent[x,u]; require[vecQ[u] && Length[u]==d];
      length=Norm[u]; require[length>0]; u=u/length;
      x=map[x]; require[vecQ[x] && Length[x]==d];
      If[i>burn,growth+=Log[length]],{i,steps+burn}];
   <|"state"->x,"direction"->u,"exponent"->growth/(steps dt)|>
 ],invalid];
BifurcationSweep[map_,parameters_,x0_,burn_,keep_] := Catch[Module[{x},
  require[vecQ[parameters] && realQ[x0] && countQ[burn] && countQ[keep] && keep>0];
  Table[x=x0; Do[x=map[p,x];require[realQ[x]],{burn}];
    Table[x=map[p,x];require[realQ[x]];x,{keep}],{p,parameters}]
],invalid];
DetectPeriod[z_,max_,tol_] := Catch[Module[{n=Length[z],lag=0},
  require[vecQ[z] && countQ[max] && max>0 && realQ[tol] && tol>=0];
  Do[If[Max[Abs[Take[z,-2 p]-Take[z,{n-3 p+1,n-p}]]]<=tol,lag=p;Break[]],
     {p,Min[max,Floor[n/3]]}];
  lag
],invalid];
PoincareSection[path_,axis_,level_,direction_:1] := Catch[Module[{a,b,s,hits={}},
  require[pathQ[path] && IntegerQ[axis] && 1<=axis<=Length[First[path]] &&
          realQ[level] && MemberQ[{-1,0,1},direction]];
  Do[a=path[[i-1]]; b=path[[i]];
     If[(a[[axis]]<level<=b[[axis]] && direction>=0) ||
        (b[[axis]]<=level<a[[axis]] && direction<=0),
        s=(level-a[[axis]])/(b[[axis]]-a[[axis]]);
        AppendTo[hits,ReplacePart[(1-s)a+s b,axis->level]]],{i,2,Length[path]}];
  hits
],invalid];
RecurrenceStats[path_,small_,large_,skip_:0] :=
 Catch[Module[{n=Length[path],pairs=0,a=0,b=0,d},
   require[pathQ[path] && vecQ[{small,large}] && 0<small<large && countQ[skip] && skip<n-1];
   Do[d=Norm[path[[j]]-path[[i]]]; pairs++;
      If[d<=small,a++];If[d<=large,b++],{i,n},{j,i+skip+1,n}];
   <|"pairs"->pairs,"inner"->a,"outer"->b,
     "dimension"->If[a==0,None,Log[b/a]/(Log[large]-Log[small])]|>
 ],invalid];
End[];
EndPackage[];
