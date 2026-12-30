(* Exact bounded rational point interaction. *)
ClearAll[deltaIntegerQ, DeltaPole, DeltaScattering];
deltaIntegerQ[x_] := IntegerQ[x] && Abs[x]<=10000;
DeltaPole[g_,scale_] := Module[{},
 If[!deltaIntegerQ[g] || !deltaIntegerQ[scale] || scale<=0,Return[$Failed]];
 If[g==0,Return[Null]];
 <|"poleImag"->{-g,2 scale},"bound"->(g<0),"boundEnergy"->If[g<0,{-g g,4 scale scale},Null],
 "boundNormSquared"->If[g<0,{-g,2 scale},Null]|>];
DeltaScattering[k_,g_,scale_] := Module[{h,d,r,t},
 If[!AllTrue[{k,g,scale},deltaIntegerQ] || k<=0 || scale<=0,Return[$Failed]];
 h=2 k;d=h h+g g;r={-g g,-h g,d};t={h h,-h g,d};
 <|"reflection"->r,"transmission"->t,"scattering"->{{r,t},{t,r}},
 "transfer"->{{{h,-g,h},{0,-g,h}},{{0,g,h},{h,g,h}}},
 "flux"->{g g,h h,d},"greenFree"->{0,-scale,h},
 "greenOrigin"->{-g scale,-h scale,d},"greenCorrection"->{-h g scale,scale g g,h d},
 "pole"->DeltaPole[g,scale]|>];
