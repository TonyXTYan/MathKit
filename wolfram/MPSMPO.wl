(* Exact open chain contraction; bounded Gaussian integer pairs. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"ComplexSchmidt.wl"}]];
ClearAll[mpsMpoExact,mmRead,mmAt,mmContract,mmPair,mmCount,mmRational];
mmPair[z_]:={Re[z],Im[z]};
mmRead[chain_,p_]:=Module[{prev=1,out={},l,r,z},If[!ListQ[chain]||!(2<=Length[chain]<=4),Throw[$Failed,"MPSMPO"]];
 Do[If[!ListQ[s]||Length[s]!=3,Throw[$Failed,"MPSMPO"]];{l,r,z}=s;
 If[!IntegerQ[l]||!IntegerQ[r]||!(1<=l<=2)||!(1<=r<=2)||l!=prev,Throw[$Failed,"MPSMPO"]];prev=r;
 If[!ListQ[z]||Length[z]!=l*p*r||!AllTrue[z,ListQ[#]&&Length[#]==2&&AllTrue[#,IntegerQ[#]&&-2<=#<=2&]&],Throw[$Failed,"MPSMPO"]];
 AppendTo[out,{l,r,(#[[1]]+I #[[2]]&)/@z}],{s,chain}];If[prev!=1,Throw[$Failed,"MPSMPO"]];out];
mmAt[s_,p_,l_,k_,r_]:=s[[3,(l*p+k)*s[[2]]+r+1]];
mmContract[chain_,p_,physical_]:=Module[{v={1},s,k},Do[s=chain[[i]];k=physical[[i]];v=Table[Sum[v[[l+1]]mmAt[s,p,l,k,r],{l,0,s[[1]]-1}],{r,0,s[[2]]-1}],{i,Length[chain]}];First[v]];
mmCount[chain_]:=Total[(#[[1]]#[[2]]&)/@chain];
mmRational[n_,d_]:=With[{q=n/d},{Numerator[q],Denominator[q]}];
mpsMpoExact[mps_,mpo_]:=Catch[Module[{m,o,n,d,basis,psi,dense,applied,l,r,z,s,t,res,dres,ns,e,herm,schmidt=Null,status="zero-state",v},
 m=mmRead[mps,2];o=mmRead[mpo,4];n=Length[m];If[Length[o]!=n,Throw[$Failed,"MPSMPO"]];d=2^n;basis=Table[IntegerDigits[a,2,n],{a,0,d-1}];
 psi=mmContract[m,2,#]&/@basis;dense=Table[mmContract[o,4,2*p+q],{p,basis},{q,basis}];
 applied=Table[s=m[[i]];t=o[[i]];l=s[[1]]t[[1]];r=s[[2]]t[[2]];
 z=Flatten[Table[Sum[mmAt[t,4,Quotient[a,s[[1]]],2*p+u,Quotient[b,s[[2]]]]mmAt[s,2,Mod[a,s[[1]]],u,Mod[b,s[[2]]]],{u,0,1}],{a,0,l-1},{p,0,1},{b,0,r-1}]];
 {l,r,z},{i,n}];
 res=mmContract[applied,2,#]&/@basis;dres=dense.psi;If[res=!=dres,Throw[$Failed,"MPSMPO"]];
 ns=Total[Abs[psi]^2];e=Conjugate[psi].res;herm=dense===ConjugateTranspose[dense];If[herm&&Im[e]!=0,Throw[$Failed,"MPSMPO"]];
 If[ns!=0,If[AnyTrue[Flatten[mmPair/@psi],Abs[#]>16&],status="parent-component-cap",
 v=MathKit`ComplexSchmidt`ComplexSchmidt[Partition[mmPair/@psi,d/2]];If[v===$Failed,Throw[$Failed,"MPSMPO"]];schmidt=KeyTake[v,{"rank","normSquared","determinantNumerator","probabilities"}];status="available"]];
 <|"sites"->n,"dimension"->d,"amplitudes"->(mmPair/@psi),"denseOperator"->Map[mmPair,dense,{2}],"appliedSites"->({#[[1]],#[[2]],mmPair/@#[[3]]}&/@applied),"appliedAmplitudes"->(mmPair/@res),"denseApplied"->(mmPair/@dres),"normSquared"->ns,"expectation"->mmPair[e],"normalizedExpectation"->If[ns==0,Null,mmRational[#,ns]&/@mmPair[e]],"hermitian"->herm,"schmidtStatus"->status,"schmidt"->schmidt,"complexProductCounts"-><|"mps"->d mmCount[m],"mpo"->d*d mmCount[o],"localProduct"->4 mmCount[applied],"applied"->d mmCount[applied],"denseApply"->d*d,"expectation"->d|>|>],"MPSMPO"];
