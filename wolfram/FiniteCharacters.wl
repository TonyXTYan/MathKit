(* Exact bounded complex finite group character certificates. *)
Block[{$Context="Global`"},Get[FileNameJoin[{DirectoryName[$InputFileName],"FiniteAlgebra.wl"}]]];
BeginPackage["MathKit`FiniteCharacters`"];
FiniteRepresentation::usage="FiniteRepresentation[table,identity,inverses,matrices] checks an exact representation.";
FiniteCharacterDecomposition::usage="FiniteCharacterDecomposition[table,identity,inverses,reps,target] checks a candidate irreducible character basis and decomposes regular/supplied characters.";
Begin["`Private`"];
fail[]:=Throw[$Failed,charTag];
valid[x_,a_,b_]:=IntegerQ[x]&&a<=x<=b;
pair[z_]:={Re[z],Im[z]};
inner[a_,b_]:=Conjugate[a].b;
readgroup[t_,e_,inv_]:=Module[{n,seen={},classes={},c,i,g},
 If[!ListQ[t]||!valid[Length[t],1,24],fail[]];n=Length[t];
 If[!TrueQ[Global`CheckFiniteGroupTable[t,e,inv]],fail[]];
 Do[If[MemberQ[seen,i],Continue[]];c=Union[Table[t[[t[[g+1,i+1]]+1,inv[[g+1]]+1]],{g,0,n-1}]];
  seen=Union[seen,c];AppendTo[classes,c],{i,0,n-1}];{t,e,inv,n,classes}];
readrep[m_,n_]:=Module[{d,zq,rowq,matq},
 If[!ListQ[m]||Length[m]!=n||!ListQ[First[m]],fail[]];
 d=Length[First[m]];If[!valid[d,1,8],fail[]];
 zq[z_]:=ListQ[z]&&Length[z]==2&&AllTrue[z,valid[#,-16,16]&];
 rowq[r_]:=ListQ[r]&&Length[r]==d&&AllTrue[r,zq];
 matq[a_]:=ListQ[a]&&Length[a]==d&&AllTrue[a,rowq];
 If[!AllTrue[m,matq],fail[]];{Map[#[[1]]+I #[[2]]&,m,{3}],d}];
certify[g_,m_]:=Module[{t,e,inv,n,classes,rep,d,a,b,ch,cc,ker,z,i,j},
 {t,e,inv,n,classes}=g;{rep,d}=readrep[m,n];
 If[rep[[e+1]]!=IdentityMatrix[d],fail[]];
 Do[If[rep[[a]].rep[[b]]!=rep[[t[[a,b]]+1]],fail[]],{a,n},{b,n}];
 ch=Tr/@rep;cc=ch[[First[#]+1]]&/@classes;
 Do[If[ch[[j+1]]!=cc[[i]],fail[]],{i,Length[classes]},{j,classes[[i]]}];
 If[Conjugate[ch]!=ch[[inv+1]],fail[]];
 ker=Select[Range[0,n-1],rep[[#+1]]==IdentityMatrix[d]&];z=inner[ch,ch];
 If[Im[z]!=0||!IntegerQ[Re[z]/n]||Re[z]<n,fail[]];
 <|"dimension"->d,"character"->(pair/@ch),"classCharacter"->(pair/@cc),"kernel"->ker,"faithful"->(Length[ker]==1),
 "characterNorm"->Re[z]/n,"irreducible"->(Re[z]==n),"productEntriesChecked"->n*n*d*d,"scalarProducts"->n*n*d*d*d,"certificateValid"->True|>];
FiniteRepresentation[t_,e_,inv_,m_]:=Catch[Module[{g=readgroup[t,e,inv]},Join[certify[g,m],<|"conjugacyClasses"->g[[5]]|>]],charTag];
FiniteCharacterDecomposition[t_,e_,inv_,rs_,target_:Null]:=Catch[Module[{g,n,classes,reps,tar,chars,nums,ortho,sd,complete,regular,rm=Null,rr=Null,tm=Null,tr=Null,multiplicity,reconstruct,ch,z,a,b},
 g=readgroup[t,e,inv];n=g[[4]];classes=g[[5]];
 If[!ListQ[rs]||!valid[Length[rs],1,n],fail[]];
 reps=certify[g,#]&/@rs;tar=If[target===Null,Null,certify[g,target]];
 chars=Map[#[[1]]+I #[[2]]&,Lookup[reps,"character"],{2}];
 nums=Table[inner[a,b],{a,chars},{b,chars}];ortho=nums==n IdentityMatrix[Length[reps]];
 sd=Total[Lookup[reps,"dimension"]^2];complete=ortho&&sd==n&&Length[reps]==Length[classes];
 regular=n UnitVector[n,e+1];reconstruct[ms_]:=ms.chars;
 multiplicity[c_]:=Module[{v=inner[#,c]&/@chars},If[!AllTrue[v,Im[#]==0&&Re[#]>=0&&IntegerQ[Re[#]/n]&],fail[]];Re[v]/n];
 If[complete,rm=multiplicity[regular];rr=reconstruct[rm];
  If[rm!=Lookup[reps,"dimension"]||rr!=regular,fail[]];
  If[tar=!=Null,ch=(#[[1]]+I #[[2]]&)/@tar["character"];tm=multiplicity[ch];tr=reconstruct[tm];
    If[tr!=ch||tm.Lookup[reps,"dimension"]!=tar["dimension"],fail[]]]];
 <|"order"->n,"conjugacyClasses"->classes,"representations"->reps,
 "innerProducts"->Map[Function[z,ToString[#,InputForm]&/@(pair[z]/n)],nums,{2}],
 "orthonormal"->ortho,"sumSquaredDimensions"->sd,"complete"->complete,"regularCharacter"->(pair/@regular),
 "regularMultiplicities"->rm,"regularReconstruction"->If[rr===Null,Null,pair/@rr],"target"->tar,
 "targetMultiplicities"->tm,"targetReconstruction"->If[tr===Null,Null,pair/@tr],"certificateValid"->True|>],charTag];
End[];EndPackage[];
