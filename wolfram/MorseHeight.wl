(* Exact classification, numerical embedding only after exact squared comparison. *)
mhInt[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
mhVector[a_]:=ListQ[a]&&Length[a]==3&&AllTrue[a,mhInt[#,-10000,10000]&];
mhPoint[id_,p_,h_,sg_,diag_]:=With[{idx=Count[sg,-1]},
 <|"id"->id,"position"->N[p],"height"->N[h],"hessianSigns"->sg,"hessianDiagonal"->N[diag],"index"->idx,"localDegree"->(-1)^idx|>];
mhIsolated[s_,pts_,levels_,extra_:<||>]:=Join[<|"surface"->s,"kind"->"isolated","morse"->True,"criticalPoints"->pts,"criticalCircles"->{},"levels"->levels,"indexSignSum"->Total[(#["localDegree"]&)/@pts]|>,extra];
mhConstant[s_]:=<|"surface"->s,"kind"->"constant","morse"->False,"criticalPoints"->{},"criticalCircles"->{},"levels"->{},"indexSignSum"->Null|>;
SphereHeight[dir_]:=Module[{s2,S,p},
 If[!mhVector[dir],Return[$Failed]];s2=dir.dir;If[s2==0,Return[mhConstant["sphere"]]];
 S=Sqrt[s2];p=dir/S;
 mhIsolated["sphere",{mhPoint["min",-p,-S,{1,1},{S,S}],mhPoint["max",p,S,{-1,-1},{-S,-S}]},{{"min"},{"max"}}]];
TorusHeight[R_,r_,dir_]:=Module[{a,b,c,A2,S2,A,S,ar,rs,diff,saddle,make,pts,mid,z,h},
 If[!mhInt[R,2,10000]||!mhInt[r,1,R-1]||!mhVector[dir],Return[$Failed]];
 {a,b,c}=dir;A2=a^2+b^2;S2=A2+c^2;If[S2==0,Return[mhConstant["torus"]]];
 If[A2==0,z=r Sign[c];h=r Abs[c];Return[<|"surface"->"torus","kind"->"criticalCircles","morse"->False,"criticalPoints"->{},
 "criticalCircles"->{<|"id"->"min-circle","center"->{0,0,-z},"radius"->R,"height"->-h,"transverseHessian"->h,"transverseIndex"->0|>,
 <|"id"->"max-circle","center"->{0,0,z},"radius"->R,"height"->h,"transverseHessian"->-h,"transverseIndex"->1|>},
 "levels"->{{"min-circle"},{"max-circle"}},"indexSignSum"->Null|>]];
 A=Sqrt[A2];S=Sqrt[S2];ar=R A;rs=r S;diff=R^2 A2-r^2 S2;saddle=diff/(ar+rs);
 make[side_,al_,id_,height_]:=Module[{cv=al side A/S,sv=al c/S,rad},rad=R+r cv;
 mhPoint[id,{side rad a/A,side rad b/A,r sv},height,{-side,-al},{-side A rad,-al rs}]];
 pts={make[-1,-1,"min",-(ar+rs)],make[1,-1,"saddle-plus",saddle],make[-1,1,"saddle-minus",-saddle],make[1,1,"max",ar+rs]};
 mid=Which[diff==0,{{"saddle-plus","saddle-minus"}},diff>0,{{"saddle-minus"},{"saddle-plus"}},True,{{"saddle-plus"},{"saddle-minus"}}];
 mhIsolated["torus",pts,Join[{{"min"}},mid,{{"max"}}],<|"saddleSquaredDifference"->ToString[diff]|>]];
