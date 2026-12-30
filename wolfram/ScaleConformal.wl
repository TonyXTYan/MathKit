BeginPackage["MathKit`ScaleConformal`"];
IsingDecimationCertificate::usage="Exact bounded normalized zero-field 1D Ising decimation.";
ProjectiveCrossRatioCertificate::usage="Exact real projective Möbius cross-ratio certificate.";
TwoPointWeightCertificate::usage="Exact finite chart weight-one two-point covariance.";
Begin["`Private`"];
intQ[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
listQ[x_,n_]:=ListQ[x]&&Length[x]==n;
pow[x_,n_]:=If[n==0,1,x^n];
IsingDecimationCertificate[n_,d_,steps_]:=Catch[Module[{u=n,v=d,b=1,rows={},diag,off,nu,nv},
 If[!intQ[d,1,8]||!intQ[n,-d,d]||!intQ[steps,0,3],Throw[$Failed,scaleFailure]];
 Do[AppendTo[rows,{b,u,v,v+u,v-u,2 v,2 u,v,b pow[n,b-1],pow[d,b-1]}];
  If[i<steps,{diag,off,nu,nv}={v+u,v-u,u^2,v^2};
   If[diag^2+off^2!=2(nv+nu)||2 diag off!=2(nv-nu),Throw[$Failed,scaleFailure]];{u,v,b}={nu,nv,2 b}],{i,0,steps}];
 <|"rows"->rows,"fixedPoints"->{{0,1,0,1},{1,1,2,1}}|>],scaleFailure];
matrix[m_]:=Module[{det},If[!listQ[m,4]||!AllTrue[m,intQ[#,-4,4]&],Throw[$Failed,scaleFailure]];
 det=m[[1]] m[[4]]-m[[2]] m[[3]];If[det==0,Throw[$Failed,scaleFailure]];det];
point[p_]:=If[!listQ[p,2]||!AllTrue[p,intQ[#,-4,4]&]||p==={0,0},Throw[$Failed,scaleFailure],p];
wedge[p_,q_]:=p[[1]] q[[2]]-p[[2]] q[[1]];
image[a_,p_]:={a[[1]]p[[1]]+a[[2]]p[[2]],a[[3]]p[[1]]+a[[4]]p[[2]]};
wedges[p_]:=Flatten[Table[wedge[p[[i]],p[[j]]],{i,1,Length[p]},{j,i+1,Length[p]}]];
equalRatio[a_,b_]:=a[[1]]b[[2]]==b[[1]]a[[2]];
ProjectiveCrossRatioCertificate[m_,points_]:=Catch[Module[{det,p,w,transformed,z,ratio,tr},
 det=matrix[m];If[!listQ[points,4],Throw[$Failed,scaleFailure]];p=point/@points;w=wedges[p];
 If[MemberQ[w,0],Throw[$Failed,scaleFailure]];transformed=image[m,#]&/@p;z=wedges[transformed];
 If[z=!=det w,Throw[$Failed,scaleFailure]];ratio={w[[2]]w[[5]],w[[3]]w[[4]]};tr={z[[2]]z[[5]],z[[3]]z[[4]]};
 If[!equalRatio[ratio,tr],Throw[$Failed,scaleFailure]];
 <|"determinant"->det,"transformed"->transformed,"wedgeProducts"->w,"transformedWedges"->z,"ratio"->ratio,"transformedRatio"->tr|>],scaleFailure];
TwoPointWeightCertificate[m_,p_,q_]:=Catch[Module[{det,x,y,w,u,v,z,corr,tc,dx,dy,weighted},
 det=matrix[m];x=point[p];y=point[q];w=wedge[x,y];u=image[m,x];v=image[m,y];z=wedge[u,v];
 If[MemberQ[{w,x[[2]],y[[2]],u[[2]],v[[2]]},0],Throw[$Failed,scaleFailure]];
 If[z!=det w,Throw[$Failed,scaleFailure]];
 corr={(x[[2]]y[[2]])^2,w^2};tc={(u[[2]]v[[2]])^2,z^2};dx={det x[[2]]^2,u[[2]]^2};dy={det y[[2]]^2,v[[2]]^2};
 weighted={tc[[1]]dx[[1]]dy[[1]],tc[[2]]dx[[2]]dy[[2]]};
 If[!equalRatio[corr,weighted],Throw[$Failed,scaleFailure]];
 <|"determinant"->det,"transformed"->{u,v},"correlator"->corr,"transformedCorrelator"->tc,"derivatives"->{dx,dy},"weighted"->weighted|>],scaleFailure];
End[];EndPackage[];
