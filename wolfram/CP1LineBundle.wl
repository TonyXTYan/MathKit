BeginPackage["MathKit`CP1LineBundle`"];
CP1ChartCertificate::usage="Exact bounded reciprocal CP1 charts, Fubini-Study metric and explicit degree-k connection.";
CP1ClutchingCertificate::usage="Exact anti-aliased monomial equator clutching certificate.";
Begin["`Private`"];
intQ[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
CP1ChartCertificate[a_,b_,d_,k_]:=Catch[Module[{n,q,dd,d2,q2,metric,connection,curvature,cap,complement,overlap=Null,n2,re,im,point,derivative,jac,gm,p,cm,pull,gauge,fm},
 If[!intQ[a,-8,8]||!intQ[b,-8,8]||!intQ[d,1,8]||!intQ[k,-4,4],Throw[$Failed,cpFailure]];
 n=a^2+b^2;q=d^2;dd=n+q;d2=dd^2;q2=q^2;
 metric={q2,d2};connection={-k b d,k a d,dd};curvature={2 k q2,d2};cap={k n,dd};complement={k q,dd};
 If[cap[[1]]+complement[[1]]!=k dd,Throw[$Failed,cpFailure]];
 If[n!=0,n2=n^2;re=q(b^2-a^2);im=2 q a b;
  point={d a,-d b,n};derivative={re,im,n2};jac={q2,n2};gm={n2,d2};
  If[re^2+im^2!=q2 n2||gm[[1]]jac[[1]]metric[[2]]!=metric[[1]]gm[[2]]jac[[2]],Throw[$Failed,cpFailure]];
  p=point[[1]]^2+point[[2]]^2;If[point[[1]]n d!=a p||-point[[2]]n d!=b p,Throw[$Failed,cpFailure]];
  cm={k b d,k a d,dd};pull={cm[[1]]re+cm[[2]]im,-cm[[1]]im+cm[[2]]re,dd n2};gauge={-k b d,k a d,n};fm={2 k n2,d2};
  Do[If[(connection[[i]]n2-pull[[i]])n!=gauge[[i]]pull[[3]],Throw[$Failed,cpFailure]],{i,2}];
  If[fm[[1]]jac[[1]]curvature[[2]]!=curvature[[1]]fm[[2]]jac[[2]],Throw[$Failed,cpFailure]];
  overlap=<|"point"->point,"derivative"->derivative,"jacobianDet"->jac,"metric"->gm,"connection"->cm,"pulledConnection"->pull,"gaugeDifference"->gauge,"curvature"->fm|>];
 <|"metric"->metric,"connection"->connection,"curvature"->curvature,"capFlux"->cap,"complementFlux"->complement,"chernNumber"->k,"gaussianCurvature"->4,"overlap"->overlap|>],cpFailure];
CP1ClutchingCertificate[k_,samples_,orientation_]:=Catch[Module[{phases,increments={},raw,delta,net},
 If[!intQ[k,-4,4]||!intQ[samples,3,32]||!intQ[orientation,-1,1]||orientation==0||2 Abs[k]>=samples,Throw[$Failed,cpFailure]];
 phases=Table[Mod[orientation k j,samples],{j,0,samples}];
 Do[raw=phases[[j+1]]-phases[[j]];delta=Which[2 raw>samples,raw-samples,2 raw< -samples,raw+samples,True,raw];
  If[delta!=orientation k,Throw[$Failed,cpFailure]];AppendTo[increments,delta],{j,samples}];
 net=Total[increments];If[First[phases]!=Last[phases]||net!=orientation k samples,Throw[$Failed,cpFailure]];
 <|"phases"->phases,"increments"->increments,"denominator"->samples,"degree"->Quotient[net,samples]|>],cpFailure];
End[];EndPackage[];
