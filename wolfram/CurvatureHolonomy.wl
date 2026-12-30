BeginPackage["MathKit`CurvatureHolonomy`"];
WarpedMetric::usage="Exact local curvature and Christoffel symbols of a positive quadratic warped metric.";
WarpedParallelTransport::usage="Exact unwrapped frame-transport angle along a bounded piecewise straight path.";
GaugeHolonomy::usage="Exact affine U(1) connection phases, quadratic gauge change and loop flux.";
Begin["`Private`"];
valid[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
vec[a_,n_,bound_:16]:=ListQ[a]&&Length[a]==n&&AllTrue[a,valid[#,-bound,bound]&];
pathOK[p_,s_]:=ListQ[p]&&2<=Length[p]<=33&&AllTrue[p,vec[#,2,16 s]&];
rat[v_]:=If[Denominator[v]==1,ToString[Numerator[v],InputForm],ToString[Numerator[v],InputForm]<>"/"<>ToString[Denominator[v],InputForm]];
positive[f_,xs_,s_]:=Module[{lo=Min[xs]/s,hi=Max[xs]/s,v,c0,c1,c2},
 {c0,c1,c2}=f;v[x_]:=c0+c1 x+c2 x^2;
 v[lo]>0&&v[hi]>0&&If[c2>0&&lo<=-c1/(2 c2)<=hi,4 c0 c2-c1^2>0,True]];
WarpedMetric[f_,n_,s_]:=Module[{x,w,d,e,cross,yy,k,r},
 If[!valid[s,1,16]||!valid[n,-16 s,16 s]||!vec[f,3]||!positive[f,{n},s],Return[$Failed]];
 x=n/s;w=f.{1,x,x^2};d=f[[2]]+2 f[[3]] x;e=2 f[[3]];cross=d/w;yy=-w d;k=-e/w;r=-e w;
 <|"warp"->rat[w],"warpPrime"->rat[d],"warpSecond"->rat[e],"metric"->(rat/@{1,0,0,w^2}),"inverseMetric"->(rat/@{1,0,0,1/w^2}),
 "christoffel"->(rat/@{0,0,0,yy,0,cross,cross,0}),"riemannXYXY"->rat[r],"ricci"->(rat/@{k,0,0,r}),"gaussian"->rat[k],"scalar"->rat[2 k],
 "metricYYDerivative"->rat[2 w d],"metricYYConnectionTerm"->rat[2 w^2 cross]|>];
area[p_]:=Total[Det/@Partition[p,2,1]]/2;
closed[p_]:=First[p]===Last[p];
WarpedParallelTransport[f_,p_,s_]:=Module[{points,edges,angles,k,a},
 If[!valid[s,1,16]||!vec[f,3]||!pathOK[p,s]||!positive[f,p[[All,1]],s],Return[$Failed]];
 points=p/s;edges=Partition[points,2,1];angles=-(f[[2]]+f[[3]] (#[[1,1]]+#[[2,1]])) (#[[2,2]]-#[[1,2]])&/@edges;
 k=closed[points];a=area[points];
 <|"closed"->k,"edgeAngles"->(rat/@angles),"angle"->rat[Total[angles]],"signedArea"->If[k,rat[a],Null],"curvatureFlux"->If[k,rat[-2 f[[3]] a],Null]|>];
GaugeHolonomy[a_,g_,p_,s_]:=Module[{points,edges,b,k,ar,phase,aa,bb,gauge,curv},
 If[!valid[s,1,16]||!vec[a,6]||!vec[g,6]||!pathOK[p,s],Return[$Failed]];
 points=p/s;edges=Partition[points,2,1];b=a+{g[[2]],2 g[[4]],g[[5]],g[[3]],g[[5]],2 g[[6]]};
 phase[c_,{x_,y_}]:=With[{mid=(x+y)/2,d=y-x},d.{Take[c,3].Prepend[mid,1],Drop[c,3].Prepend[mid,1]}];
 aa=phase[a,#]&/@edges;bb=phase[b,#]&/@edges;gauge[{x_,y_}]:=g.{1,x,y,x^2,x y,y^2};curv[c_]:=c[[5]]-c[[3]];
 k=closed[points];ar=area[points];
 <|"closed"->k,"connectionAfter"->(rat/@b),"edgePhases"->(rat/@aa),"gaugedEdgePhases"->(rat/@bb),"phase"->rat[Total[aa]],"gaugedPhase"->rat[Total[bb]],
 "gaugeEndpointDifference"->rat[gauge[Last[points]]-gauge[First[points]]],"curvature"->rat[curv[a]],"gaugedCurvature"->rat[curv[b]],"signedArea"->If[k,rat[ar],Null],"curvatureFlux"->If[k,rat[curv[a] ar],Null]|>];
End[];EndPackage[];
