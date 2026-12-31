(* Bounded exact integer reference. *)
ClearAll[SequenceWitness,CheckSequenceWitness,QuadraticDelta,PointwisePowerWitness,
 NonuniformPowerWitness,PolynomialInnerProductScaled,FiniteLegendreProjection,
 acIntegerQ,acToleranceQ,acAccepted,acCoefficients,acDot,acBasis,acScale];
acIntegerQ[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
acToleranceQ[p_,q_]:=acIntegerQ[p,1,10^6]&&acIntegerQ[q,1,10^6];
acAccepted[k_,p_,q_,n_]:=If[k==="reciprocal",p(n+1)>q,n>=20||p 2^n>q];
SequenceWitness[k_,p_,q_]:=Module[{n=0},
 If[!MemberQ[{"reciprocal","half-geometric"},k]||!acToleranceQ[p,q],Return[$Failed]];
 If[k==="reciprocal",Quotient[q,p],While[!acAccepted[k,p,q,n],n++];n]];
CheckSequenceWitness[k_,p_,q_,n_]:=If[MemberQ[{"reciprocal","half-geometric"},k]&&
 acToleranceQ[p,q]&&acIntegerQ[n,0,10^12],acAccepted[k,p,q,n],$Failed];
QuadraticDelta[a_,b_,c_,p_,q_]:=Module[{d},
 If[!AllTrue[{a,b,c},acIntegerQ[#,-1000,1000]&]||!acToleranceQ[p,q],Return[$Failed]];
 d=q (Abs[a](2 Abs[c]+1)+Abs[b]+1);If[p>=d,{1,1},{p,d}]];
PointwisePowerWitness[a_,b_,p_,q_]:=If[acIntegerQ[b,1,10^6]&&acIntegerQ[a,0,b]&&acToleranceQ[p,q],
 If[a==b,{1,0},{0,Ceiling[b q/((b-a)p)]}],$Failed];
NonuniformPowerWitness[n_]:=If[acIntegerQ[n,1,10^6],{{2n-1,2n},{1,2}},$Failed];
acScale=2520;
acBasis={{1,0,0,0,0},{-1,2,0,0,0},{1,-6,6,0,0},{-1,12,-30,20,0},{1,-20,90,-140,70}};
acCoefficients[v_]:=If[ListQ[v]&&1<=Length[v]<=5&&AllTrue[v,acIntegerQ[#,-1000,1000]&],
 PadRight[v,5],$Failed];
acDot[a_,b_]:=Sum[a[[i]] b[[j]] Quotient[acScale,i+j-1],{i,1,5},{j,1,5}];
PolynomialInnerProductScaled[a_,b_]:=Module[{x=acCoefficients[a],y=acCoefficients[b]},
 If[x===$Failed||y===$Failed,$Failed,acDot[x,y]]];
FiniteLegendreProjection[input_,m_]:=Module[{a=acCoefficients[input],c,p,r},
 If[a===$Failed||!acIntegerQ[m,0,5],Return[$Failed]];
 c=Table[(2k-1)acDot[a,acBasis[[k]]],{k,m}];
 p=Table[Sum[c[[k]] acBasis[[k,i]],{k,m}],{i,5}];
 r=acScale a-p;
 <|"scale"->acScale,"basisCoefficientsScaled"->c,"projectedScaled"->p,"residualScaled"->r,
 "normSquaredScaled"->acScale^2 acDot[a,a],"projectionNormSquaredScaled"->acDot[p,p],
 "residualNormSquaredScaled"->acDot[r,r],"residualInnerProductsScaled"->Table[acDot[r,acBasis[[k]]],{k,m}]|>];

ClearAll[CheckQuadraticDelta,CheckPointwisePowerWitness];
CheckQuadraticDelta[a_,b_,c_,p_,q_,num_,den_]:=If[
 AllTrue[{a,b,c},acIntegerQ[#,-1000,1000]&]&&acToleranceQ[p,q]&&
 acIntegerQ[num,1,10^13]&&acIntegerQ[den,1,10^13],
 num<=den&&q(Abs[a](2Abs[c]+1)+Abs[b])num<=p den,$Failed];
CheckPointwisePowerWitness[a_,b_,p_,q_,n_]:=If[
 acIntegerQ[b,1,10^6]&&acIntegerQ[a,0,b]&&acToleranceQ[p,q]&&acIntegerQ[n,0,10^12],
 a==b||q b<p(b+n (b-a)),$Failed];
