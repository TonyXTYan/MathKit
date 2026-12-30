(* Exact bounded open Toda and KdV reference. *)
ClearAll[integrableIntegerQ, integrableVecQ, TodaLax, KdvSoliton];
integrableIntegerQ[x_,cap_] := IntegerQ[x] && Abs[x]<=cap;
integrableVecQ[a_,n_] := ListQ[a]&&Length[a]==n&&AllTrue[a,integrableIntegerQ[#,100]&];
TodaLax[a_,b_,scale_] := Module[{n,l,bm,ldot,adot,bdot,p,q,moments={},old=1,cur,oldDot=0,curDot,nxt,nxtDot},
 If[!ListQ[b]||!TrueQ[2<=Length[b]<=4]||!integrableVecQ[b,Length[b]]||!integrableVecQ[a,Length[b]-1]||!integrableIntegerQ[scale,100]||scale<=0,Return[$Failed]];
 n=Length[b];l=Table[Which[i==j,b[[i]],Abs[i-j]==1,a[[Min[i,j]]],True,0],{i,n},{j,n}];
 bm=Table[Which[j==i+1,a[[i]],i==j+1,-a[[j]],True,0],{i,n},{j,n}];
 ldot=bm.l-l.bm;adot=Table[ldot[[i,i+1]],{i,n-1}];bdot=Diagonal[ldot];p=IdentityMatrix[n];
 Do[q=p.l;AppendTo[moments,{m,Tr[q],scale^m,m Tr[p.ldot],scale^(m+1)}];p=q,{m,n}];
 cur=b[[1]];curDot=bdot[[1]];
 Do[nxt=b[[i]] cur-a[[i-1]]^2 old;nxtDot=bdot[[i]] cur+b[[i]] curDot-2 a[[i-1]] adot[[i-1]] old-a[[i-1]]^2 oldDot;
 {old,cur,oldDot,curDot}={cur,nxt,curDot,nxtDot},{i,2,n}];
 <|"L"->l,"B"->bm,"Ldot"->ldot,"aDot"->adot,"bDot"->bdot,"scale"->scale,"derivativeScale"->scale^2,"moments"->moments,"determinant"->{cur,scale^n,curDot,scale^(n+1)}|>];
KdvSoliton[p_,q_,s_] := Module[{z,w,p5,u,ux,uxx,ut,uxxx,nonlinear},
 If[!AllTrue[{p,q,s},integrableIntegerQ[#,20]&]||p<=0||s<=0||Abs[q]>s,Return[$Failed]];
 z=q q;w=s s-z;p5=p^5;
 u=2 p p w;ux=-4 p^3 q w;uxx=-4 p^4 w (s s-3 z);ut=16 p5 q w;uxxx=16 p5 q w (2 s s-3 z);nonlinear=-48 p5 q w w;
 <|"u"->{u,s^4},"ux"->{ux,s^6},"uxx"->{uxx,s^8},"uxxx"->{uxxx,s^10},"ut"->{ut,s^8},"nonlinear"->{nonlinear,s^10},
 "residual"->{ut s s+uxxx+nonlinear,s^10},"speed"->{4 p p,s s},"mass"->{4 p,s},"l2"->{16 p^3,3 s^3},"hamiltonian"->{-32 p5,5 s^5}|>];
