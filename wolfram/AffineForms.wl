BeginPackage["MathKit`AffineForms`"];
AffineChartGeometry::usage="Bounded exact affine chart geometry.";
AffineChartTransition::usage="Exact affine coordinate transition A to B.";
AffineExteriorForms::usage="Exact affine polynomial wedge, pullback, d and oriented integral.";
Begin["`Private`"];
checked[a_,n_]:=ListQ[a]&&Length[a]==n&&AllTrue[a,IntegerQ[#]&&-16<=#<=16&];
mat[a_]:=Partition[a,2];
chart[a_]:=checked[a,4]&&Det[mat[a]]!=0;
rat[v_]:=If[Denominator[v]==1,ToString[Numerator[v],InputForm],ToString[Numerator[v],InputForm]<>"/"<>ToString[Denominator[v],InputForm]];
AffineChartGeometry[m_,b_,t_,v_,c_]:=Module[{j,d,g,x,V,C},
 If[!chart[m]||!TrueQ[And@@(checked[#,2]&/@{b,t,v,c})],Return[$Failed]];
 j=mat[m];d=Det[j];g=Transpose[j].j;x=j.t+b;V=j.v;C=Transpose[j].c;
 <|"determinant"->d,"orientation"->Sign[d],"image"->x,"inverse"->(rat/@Flatten[Inverse[j]]),"inverseOffset"->(rat/@(-Inverse[j].b)),
 "pushforward"->V,"pullback"->C,"metric"->Flatten[g],"ambientPairing"->c.V,"chartPairing"->C.v,"ambientNormSquared"->V.V,"chartNormSquared"->v.g.v,"metricDeterminant"->Det[g]|>];
AffineChartTransition[m_,a_,n_,b_]:=Module[{A,B,L},
 If[!chart[m]||!chart[n]||!checked[a,2]||!checked[b,2],Return[$Failed]];
 A=mat[m];B=mat[n];L=Inverse[B];
 <|"linear"->(rat/@Flatten[L.A]),"offset"->(rat/@(L.(a-b))),"determinant"->rat[Det[A]/Det[B]]|>];
AffineExteriorForms[m_,b_,a_,c_]:=Module[{j,d,x,y,t,U,V,X,Y,A,C,w,pullW,after,der,derAfter,bd,verts,coef,one,pull,form},
 If[!chart[m]||!checked[b,2]||!checked[a,6]||!checked[c,6],Return[$Failed]];
 j=mat[m];d=Det[j];{X,Y}=j.{x,y}+b;
 one[z_]:={Take[z,3].{1,x,y},Drop[z,3].{1,x,y}};
 coef[z_]:=With[{e=Expand[z]},{Coefficient[Coefficient[e,x,0],y,0],Coefficient[Coefficient[e,x,1],y,0],Coefficient[Coefficient[e,x,0],y,1],Coefficient[Coefficient[e,x,2],y,0],Coefficient[Coefficient[e,x,1],y,1],Coefficient[Coefficient[e,x,0],y,2]}];
 pull[z_]:=Transpose[j].(one[z]/.{x->X,y->Y});
 form[z_]:=Flatten[Take[coef[#],3]&/@z];
 U=one[a];V=one[c];A=pull[a];C=pull[c];w=Expand[Det[{U,V}]];
 pullW=d (w/.{x->X,y->Y});after=Det[{A,C}];der=D[U[[2]],x]-D[U[[1]],y];derAfter=Expand[D[A[[2]],x]-D[A[[1]],y]];
 verts=(j.# + b)&/@{{0,0},{1,0},{1,1},{0,1}};
 bd=Total@Table[With[{r=verts[[i]],s=verts[[Mod[i,4]+1]]},Integrate[(U/.{x->(r+t(s-r))[[1]],y->(r+t(s-r))[[2]]}).(s-r),{t,0,1}]],{i,4}];
 <|"wedge"->coef[w],"firstPullback"->form[A],"secondPullback"->form[C],"pullbackWedge"->coef[pullW],"wedgeAfter"->coef[after],"derivative"->der,
 "derivativeAfter"->derAfter,"pullbackDerivative"->d der,"boundaryIntegral"->rat[bd],"areaIntegral"->rat[d der]|>];
End[];EndPackage[];
