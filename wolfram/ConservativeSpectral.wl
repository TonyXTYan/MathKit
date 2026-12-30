BeginPackage["MathKit`ConservativeSpectral`"];
BurgersRusanovStep::usage="Exact bounded periodic Rusanov Burgers step.";
SpectralProductAlias::usage="Exact finite Fourier-mode product and grid alias certificate.";
BoundaryLayerProfile::usage="Analytic steady advection-diffusion boundary layer on an equal mesh.";
Begin["`Private`"];
valid[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
arr[a_,lo_,hi_]:=ListQ[a]&&lo<=Length[a]<=hi;
rat[a_,b_:1]:=Module[{v=a/b},If[Denominator[v]==1,ToString[Numerator[v],InputForm],ToString[Numerator[v],InputForm]<>"/"<>ToString[Denominator[v],InputForm]]];
tv[a_]:=Total[Abs[a-RotateLeft[a]]];
BurgersRusanovStep[a_,s_,p_,q_]:=Module[{m,flux,d,u,n},
 If[!valid[s,1,64]||!valid[p,0,64]||!valid[q,1,64]||!arr[a,2,128]||!AllTrue[a,valid[#,-8 s,8 s]&],Return[$Failed]];
 m=Max[Abs[a]];If[p m>q s,Return[$Failed]];
 n=Length[a];flux=a^2+RotateLeft[a]^2-2 m(RotateLeft[a]-a);d=4 q s^2;u=4 q s a-p(flux-RotateRight[flux]);
 If[Total[u] s!=Total[a] d||!AllTrue[u,Abs[#] s<=m d&],Return[$Failed]];
 <|"maxSpeed"->rat[m,s],"courant"->rat[p m,q s],"fluxes"->(rat[#,4 s^2]&/@flux),"next"->(rat[#,d]&/@u),
 "massBefore"->rat[Total[a],s],"massAfter"->rat[Total[u],d],"entropyBefore"->rat[Total[a^2],2 s^2],"entropyAfter"->rat[Total[u^2],2 d^2],
 "totalVariationBefore"->rat[tv[a],s],"totalVariationAfter"->rat[tv[u],d]|>];
SpectralProductAlias[a_,b_,grid_]:=Module[{k,n=grid,full,retained,aliased,diff,collisions=0,x,y,u,v},
 If[!arr[a,1,17]||!OddQ[Length[a]]||!arr[b,Length[a],Length[a]],Return[$Failed]];
 k=(Length[a]-1)/2;If[!valid[n,2 k+1,64]||!AllTrue[Join[a,b],arr[#,2,2]&&AllTrue[#,valid[#,-16,16]&]&],Return[$Failed]];
 full=ConstantArray[{0,0},4 k+1];
 Do[{x,y}=a[[i]];{u,v}=b[[j]];full[[i+j-1]]+={x u-y v,x v+y u},{i,Length[a]},{j,Length[b]}];
 retained=Take[full,{k+1,3 k+1}];aliased=retained;
 Do[If[m!=j&&Mod[m-j,n]==0,aliased[[j+k+1]]+=full[[m+2 k+1]];collisions++],{j,-k,k},{m,-2 k,2 k}];
 diff=aliased-retained;
 <|"band"->k,"grid"->n,"full"->full,"retained"->retained,"aliased"->aliased,"difference"->diff,
 "collisionCount"->collisions,"safePadding"->(n>3 k),"aliasFree"->AllTrue[Flatten[diff],#==0&]|>];
BoundaryLayerProfile[p_,q_,n_]:=Module[{samples},
 If[!valid[q,1,1024]||!valid[p,1,q]||!valid[n,2,4096],Return[$Failed]];
 samples=Table[Which[i==0,0.,i==n,1.,True,N[N[Exp[-(n-i) q/(n p)](1-Exp[-i q/(n p)])/(1-Exp[-q/p]),80],MachinePrecision]],{i,0,n}];
 <|"epsilon"->rat[p,q],"layerStart"->rat[q-p,q],"cellsPerLayer"->rat[n p,q],"fullCells"->Quotient[n p,q],"samples"->samples|>];
End[];EndPackage[];
