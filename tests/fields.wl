Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Fields.wl"}]];
eval[k_,a_] := Module[{j=1,n,x,d,lo,hi,o,z,axis,r,take,scalar,poly,field,stokes},
 take[m_] := Module[{v=Take[a,{j,j+m-1}]},j+=m;v];
 scalar[] := First[take[1]];
 poly[m_] := Table[take[m+1],{scalar[]}];
 field[m_] := Table[poly[m],{m}];
 stokes[v_] := Join[Lookup[v,{"circulation","curlIntegral"}],v["circulationEdges"]];
 Switch[k,
 "jet",n=scalar[];x=take[n];r=MultivariablePolynomialJet[poly[n],x];Join[{r["value"]},r["gradient"],Flatten[r["hessian"]]],
 "direction",n=scalar[];x=take[n];d=take[n];r=PolynomialDirectional[poly[n],x,d];Lookup[r,{"derivative","tangent"}],
 "field",n=scalar[];x=take[n];r=FieldJet[field[n],x];Join[r["value"],Flatten[r["jacobian"]],{r["divergence"]},r["curl"],{r["determinant"]}],
 "integral",n=scalar[];lo=take[n];hi=take[n];{PolynomialBoxIntegral[poly[n],lo,hi]},
 "rect",lo=take[2];hi=take[2];o=scalar[];r=RectangleTheorems[field[2],lo,hi,o];Join[stokes[r],Lookup[r,{"flux","divergenceIntegral"}],r["fluxEdges"]],
 "box",lo=take[3];hi=take[3];o=scalar[];r=BoxTheorem[field[3],lo,hi,o];Join[Lookup[r,{"flux","divergenceIntegral"}],r["faceFlux"]],
 "stokes",axis=scalar[];z=scalar[];lo=take[2];hi=take[2];o=scalar[];stokes[StokesRectangle[field[3],axis,z,lo,hi,o]],
 _, $Failed]];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"analysis","fields-fixtures.txt"}],"Lines"];
tests=Table[Module[{f=StringSplit[line,"|"]},
 VerificationTest[eval[f[[1]],ToExpression/@StringSplit[f[[2]],","]],StringSplit[f[[3]],","]]],{line,lines}];
report=TestReport[Join[tests,{
 VerificationTest[MultivariablePolynomialJet[{{1,1,4}},{0,0}],$Failed],
 VerificationTest[MultivariablePolynomialJet[{{1001,0,0}},{0,0}],$Failed],
 VerificationTest[PolynomialBoxIntegral[{{1,4,0}},{0,0},{1,1}],"1/5"],
 VerificationTest[RectangleTheorems[{{},{}},{0,0},{1,1},0],$Failed]
}]];
Print[report];If[report["TestsFailedCount"]>0,Exit[1],Exit[0]];
