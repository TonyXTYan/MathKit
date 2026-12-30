BeginPackage["MathKit`GaussianWick`"];
FormalWickCertificate::usage="Exact bounded formal Wick weighted sum and pairing counts, symmetry only.";
GaussianChainCertificate::usage="Exact finite Dirichlet Gaussian-chain action/covariance and moments.";
Begin["`Private`"];
intQ[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
listQ[a_,lo_,hi_]:=ListQ[a]&&lo<=Length[a]<=hi;
pairCount[n_]:=If[OddQ[n],0,Times@@Range[1,n-1,2]];
wick[cov_,l_]:=Module[{pair,memo=<||>,key,r,w,c,v,z,branches={},moment,count},
 pair[a_List]:=Module[{key=StringRiffle[ToString/@a,","],w=0,c=0,v,z,r},
  If[Length[a]==0,{1,1},If[OddQ[Length[a]],{0,0},
   If[KeyExistsQ[memo,key],memo[key],
    Do[{v,z}=pair[Delete[Rest[a],j-1]];w+=cov[[a[[1]]+1,a[[j]]+1]] v;c+=z,{j,2,Length[a]}];
    r={w,c};AssociateTo[memo,key->r];r]]]];
 {moment,count}=pair[l];
 If[Length[l]>0&&EvenQ[Length[l]],Do[{v,c}=pair[Delete[Rest[l],j-1]];w=cov[[l[[1]]+1,l[[j]]+1]];AppendTo[branches,{j-1,w,v,c,w v}],{j,2,Length[l]}]];
 If[count!=pairCount[Length[l]]||(Length[branches]>0&&Total[branches[[All,5]]]!=moment),Throw[$Failed,wickFailure]];
 <|"momentNumerator"->moment,"pairingCount"->count,"branches"->branches|>];
FormalWickCertificate[cov_,l_]:=Catch[Module[{n},
 If[!listQ[cov,1,8],Throw[$Failed,wickFailure]];n=Length[cov];
 If[!AllTrue[cov,Function[r,listQ[r,n,n]&&AllTrue[r,intQ[#,-8,8]&]]]||cov=!=Transpose[cov]||!listQ[l,0,10]||!AllTrue[l,intQ[#,0,n-1]&],Throw[$Failed,wickFailure]];
 wick[cov,l]],wickFailure];
GaussianChainCertificate[m_,q_,l_]:=Catch[Module[{n,a,theta,det,precision,inv,action,quadratic,w,d},
 If[!intQ[m,0,4]||!listQ[q,1,8]||!AllTrue[q,intQ[#,-8,8]&],Throw[$Failed,wickFailure]];n=Length[q];a=2+m;
 If[!listQ[l,0,4]||!AllTrue[l,intQ[#,0,n-1]&],Throw[$Failed,wickFailure]];
 theta={1,a};Do[AppendTo[theta,a theta[[j]]-theta[[j-1]]];If[theta[[j+1]]<=theta[[j]],Throw[$Failed,wickFailure]],{j,2,n}];
 det=theta[[n+1]];precision=Table[If[i==j,a,If[Abs[i-j]==1,-1,0]],{i,n},{j,n}];
 inv=Table[theta[[Min[i,j]]] theta[[n+1-Max[i,j]]],{i,n},{j,n}];
 Do[If[a inv[[i,j]]-If[i>1,inv[[i-1,j]],0]-If[i<n,inv[[i+1,j]],0]!=If[i==j,det,0],Throw[$Failed,wickFailure]],{i,n},{j,n}];
 action=q[[1]]^2+q[[-1]]^2+m Total[q^2]+Total[Differences[q]^2];quadratic=q.precision.q;
 If[action!=quadratic||action<0,Throw[$Failed,wickFailure]];
 w=wick[inv,l];d=If[OddQ[Length[l]],1,det^Quotient[Length[l],2]];
 Join[<|"continuants"->theta,"determinant"->det,"precision"->precision,"inverseNumerators"->inv,"twiceAction"->action,"normalizationSquared"->{1,det}|>,w,<|"momentDenominator"->d|>]],wickFailure];
End[];EndPackage[];
