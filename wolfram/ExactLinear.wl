(* Exact bounded rectangular reference systems; no machine arithmetic. *)
BeginPackage["MathKit`ExactLinear`"];
ExactLinearSystem::usage="ExactLinearSystem[A,b] returns exact rectangular system certificates as rational strings.";
ExactMap2::usage="ExactMap2[A,v] gives the exact image and determinant.";
Begin["`Private`"];
validInt[x_] := IntegerQ[x] && -1000 <= x <= 1000;
validMatrix[a_] := MatrixQ[a,validInt] && Length[Dimensions[a]]==2 &&
  AllTrue[Dimensions[a],1<=#<=6&];
validVector[b_,m_] := VectorQ[b,validInt] && Length[b]==m;
str[x_] := ToString[x,InputForm];
ExactLinearSystem[a_,b_] := Module[{m,n,r,k=1,p,piv={},ops={},free,bad,ker,v,part,temp,f,i,j},
  If[!validMatrix[a],Return[$Failed]];
  {m,n}=Dimensions[a];
  If[!validVector[b,m],Return[$Failed]];
  r=MapThread[Join[#1,{#2},#3]&,{a,b,IdentityMatrix[m]}];
  Do[
    If[k>m,Break[]];
    p=SelectFirst[Range[k,m],r[[#,j]]!=0&,Missing[]];
    If[MissingQ[p],Continue[]];
    If[p!=k,AppendTo[ops,{"swap",str[k-1],str[p-1]}]];
    temp=r[[k]];r[[k]]=r[[p]];r[[p]]=temp;
    If[r[[k,j]]!=1,AppendTo[ops,{"scale",str[k-1],str[1/r[[k,j]]]}]];
    r[[k]]=r[[k]]/r[[k,j]];
    Do[If[i!=k && r[[i,j]]!=0,f=r[[i,j]];
      AppendTo[ops,{"subtract",str[i-1],str[k-1],str[f]}]; r[[i]]=r[[i]]-f r[[k]]],{i,m}];
    AppendTo[piv,j]; k++,{j,n}];
  free=Complement[Range[n],piv];
  bad=SelectFirst[Range[m],AllTrue[r[[#,1;;n]],#==0&]&&r[[#,n+1]]!=0&,Missing[]];
  ker=Table[v=UnitVector[n,f];Do[v[[piv[[i]]]]=-r[[i,f]],{i,Length[piv]}];str/@v,{f,free}];
  part=ConstantArray[0,n];Do[part[[piv[[i]]]]=r[[i,n+1]],{i,Length[piv]}];
  <|"rank"->Length[piv],"pivots"->(piv-1),"free"->(free-1),"operations"->ops,
    "reduced"->Map[str,r[[All,1;;n+1]],{2}],"left"->Map[str,r[[All,n+2;;]],{2}],
    "kernel"->ker,"particular"->If[MissingQ[bad],str/@part,Null],
    "witness"->If[MissingQ[bad],Null,str/@r[[bad,n+2;;]]]|>
];
ExactMap2[a_,v_] := If[validMatrix[a]&&Dimensions[a]=={2,2}&&validVector[v,2],
  <|"image"->(str/@(a.v)),"determinant"->str[a[[1,1]]a[[2,2]]-a[[1,2]]a[[2,1]]]|>,$Failed];
End[];EndPackage[];
