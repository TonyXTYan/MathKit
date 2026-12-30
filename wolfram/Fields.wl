(* Exact sparse bounded polynomial reference; terms {coefficient,powers...}. *)
BeginPackage["MathKit`Fields`"];
MultivariablePolynomialJet::usage="MultivariablePolynomialJet[terms,point] gives exact value, gradient and Hessian.";
PolynomialDirectional::usage="PolynomialDirectional[terms,point,direction] gives directional and tangent values.";
FieldJet::usage="FieldJet[components,point] gives values, Jacobian, divergence, curl and determinant.";
PolynomialBoxIntegral::usage="PolynomialBoxIntegral[terms,lower,upper] gives tensor moment integral.";
RectangleTheorems::usage="RectangleTheorems[field,lower,upper,orientation] gives exact Green circulation and flux.";
BoxTheorem::usage="BoxTheorem[field,lower,upper,orientation] gives exact flux and divergence integral.";
StokesRectangle::usage="StokesRectangle[field,axis,fixed,lower,upper,orientation] gives coordinate-plane Stokes.";
Begin["`Private`"];
require[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
integer[x_,l_] := (require[IntegerQ[x]&&Abs[x]<=l];x);
vector[x_,n_] := (require[ListQ[x]&&MemberQ[{2,3},n]&&Length[x]==n];integer[#,100]&/@x);
term[t_,n_] := (require[ListQ[t]&&Length[t]==n+1&&AllTrue[Rest[t],IntegerQ[#]&&0<=#<=4&]&&Total[Rest[t]]<=4];
 {integer[First[t],1000],Rest[t]});
polynomial[p_,n_] := (require[ListQ[p]&&Length[p]<=64];term[#,n]&/@p);
field[f_,n_] := (require[ListQ[f]&&Length[f]==n];polynomial[#,n]&/@f);
orient[o_] := (require[MemberQ[{-1,1},o]];o);
(* Explicit 0^0 = 1 for monomial evaluation. *)
pow[x_,e_] := If[e==0,1,x^e];
evaluate[p_,x_] := Total[Table[t[[1]] (Times@@MapThread[pow,{x,t[[2]]}]),{t,p}]];
partial[p_,j_] := Table[{t[[1]] t[[2,j]],ReplacePart[t[[2]],j->t[[2,j]]-1]},
 {t,Select[p,#[[2,j]]>0&]}];
gradient[p_,x_] := Table[evaluate[partial[p,j],x],{j,Length[x]}];
str[x_] := ToString[x,InputForm];
MultivariablePolynomialJet[terms_,point_] := Catch[Module[{x=vector[point,Length[point]],p,g},
 p=polynomial[terms,Length[x]];g=gradient[p,x];
 <|"value"->str[evaluate[p,x]],"gradient"->(str/@g),
 "hessian"->Table[str/@gradient[partial[p,i],x],{i,Length[x]}]|>],invalid];
PolynomialDirectional[terms_,point_,direction_] := Catch[Module[{x=vector[point,Length[point]],d,p,v},
 d=vector[direction,Length[x]];p=polynomial[terms,Length[x]];v=gradient[p,x].d;
 <|"derivative"->str[v],"tangent"->str[evaluate[p,x]+v]|>],invalid];
FieldJet[components_,point_] := Catch[Module[{x=vector[point,Length[point]],f,j,c,n},
 n=Length[x];f=field[components,n];j=gradient[#,x]&/@f;
 c=If[n==2,{j[[2,1]]-j[[1,2]]},{j[[3,2]]-j[[2,3]],j[[1,3]]-j[[3,1]],j[[2,1]]-j[[1,2]]}];
 <|"value"->(str[evaluate[#,x]]&/@f),"jacobian"->Map[str,j,{2}],"divergence"->str[Tr[j]],
 "curl"->(str/@c),"determinant"->str[Det[j]]|>],invalid];
bounds[lower_,upper_,n_] := Module[{lo=vector[lower,n],hi=vector[upper,n]},
 require[And@@MapThread[Less,{lo,hi}]];{lo,hi}];
den=216000;md=60;
integral[p_,lo_,hi_,axes_] := Total[Table[t[[1]] md^(3-Length[axes]) (Times@@Table[
 If[MemberQ[axes,i],(pow[hi[[i]],t[[2,i]]+1]-pow[lo[[i]],t[[2,i]]+1]) md/(t[[2,i]]+1),pow[lo[[i]],t[[2,i]]]],
 {i,Length[lo]}]),{t,p}]];
rational[x_] := str[x/den];
PolynomialBoxIntegral[terms_,lower_,upper_] := Catch[Module[{lo,hi},{lo,hi}=bounds[lower,upper,Length[lower]];
 rational[integral[polynomial[terms,Length[lo]],lo,hi,Range[Length[lo]]]]],invalid];
face[p_,lo_,hi_,axis_,at_,axes_] := integral[p,ReplacePart[lo,axis->at],hi,axes];
rectangle[f_,lo_,hi_,i_,j_,o_,withFlux_] := Module[{edge,curl,r,flux,div},
 edge=o {face[f[[i]],lo,hi,j,lo[[j]],{i}],face[f[[j]],lo,hi,i,hi[[i]],{j}],
 -face[f[[i]],lo,hi,j,hi[[j]],{i}],-face[f[[j]],lo,hi,i,lo[[i]],{j}]};
 curl=o (integral[partial[f[[j]],i],lo,hi,{i,j}]-integral[partial[f[[i]],j],lo,hi,{i,j}]);
 r=<|"circulation"->rational[Total[edge]],"curlIntegral"->rational[curl],"circulationEdges"->(rational/@edge)|>;
 If[withFlux,flux=o {-face[f[[j]],lo,hi,j,lo[[j]],{i}],face[f[[i]],lo,hi,i,hi[[i]],{j}],
 face[f[[j]],lo,hi,j,hi[[j]],{i}],-face[f[[i]],lo,hi,i,lo[[i]],{j}]};
 div=o (integral[partial[f[[i]],i],lo,hi,{i,j}]+integral[partial[f[[j]],j],lo,hi,{i,j}]);
 r=Join[r,<|"flux"->rational[Total[flux]],"divergenceIntegral"->rational[div],"fluxEdges"->(rational/@flux)|>]];
 r];
RectangleTheorems[components_,lower_,upper_,orientation_:1] := Catch[Module[{lo,hi},{lo,hi}=bounds[lower,upper,2];
 rectangle[field[components,2],lo,hi,1,2,orient[orientation],True]],invalid];
BoxTheorem[components_,lower_,upper_,orientation_:1] := Catch[Module[{lo,hi,f,o,flux,div,axes},{lo,hi}=bounds[lower,upper,3];
 f=field[components,3];o=orient[orientation];
 flux=Flatten[Table[axes=Complement[Range[3],{i}];o {-face[f[[i]],lo,hi,i,lo[[i]],axes],face[f[[i]],lo,hi,i,hi[[i]],axes]},{i,3}]];
 div=o Total[Table[integral[partial[f[[i]],i],lo,hi,Range[3]],{i,3}]];
 <|"flux"->rational[Total[flux]],"divergenceIntegral"->rational[div],"faceFlux"->(rational/@flux)|>],invalid];
StokesRectangle[components_,axis_,fixed_,lower_,upper_,orientation_:1] := Catch[Module[{a,b,z,lo,hi,i,j},
 require[IntegerQ[axis]&&0<=axis<=2];{a,b}=bounds[lower,upper,2];z=integer[fixed,100];
 lo=ConstantArray[z,3];hi=lo;i=Mod[axis+1,3]+1;j=Mod[axis+2,3]+1;
 lo[[{i,j}]]=a;hi[[{i,j}]]=b;rectangle[field[components,3],lo,hi,i,j,orient[orientation],False]],invalid];
End[];EndPackage[];
