(* Bounded reference solutions, periodic transport, fixed/periodic wave, fixed Laplace. *)
PdeBoundQ[x_, lo_, hi_] := MatchQ[x,_Integer|_Rational|_Real] && TrueQ[lo<=Rationalize[x,0]<=hi];
PdeSumTerms[terms_List] := Module[{s=0.,cor=0.,z,x},
  Do[z=s+x;cor=cor+If[Abs[s]>=Abs[x],(s-z)+x,(x-z)+s];s=z,{x,terms}];s+cor
];
PdeWeighted[weights_List,values_List] := Module[{m=Max[Abs[values]],k},
  k=If[0<m<2^-970,2.^52,1.];PdeSumTerms[(values k) weights]/k
];
PdeDimQ[n_,lo_,hi_] := IntegerQ[n] && lo<=n<=hi;
PdeGridQ[p_,n_] := ListQ[p] && Length[p]===n && PdeDimQ[n,3,16384] && AllTrue[p,PdeBoundQ[#,-10^100,10^100]&];
LogisticReference[x_,r_,t_] := Module[{u=N[x],a=N[r],h=N[t],z,e},
  If[!And[PdeBoundQ[x,0,1],PdeBoundQ[r,-16,16],PdeBoundQ[t,0,32]],Return[$Failed]];
  If[u==0||u==1||a==0||h==0,Return[u]];
  z=N[Log[Rationalize[u,0]/(1-Rationalize[u,0])]]+a h;
  If[z>=0,1/(1+Exp[-z]),e=Exp[z];e/(1+e)]
];
DampedOscillatorReference[x_,v_,omega_,gamma_,t_] := Module[{u=N[x],w=N[v],o=N[omega],g=N[gamma],h=N[t],q,c,s,z,e,slow,fast,a,b,i,j,z0,z2,sgn,cd,sd,d},
  If[!And[PdeBoundQ[x,-10^50,10^50],PdeBoundQ[v,-10^50,10^50],PdeBoundQ[omega,2^-20,16],PdeBoundQ[gamma,0,16],PdeBoundQ[t,0,32]],Return[$Failed]];
  If[h==0,Return[{u,w}]];
  (* Compute the small discriminant from exact represented inputs. *)
  q=N[Sqrt[Abs[Rationalize[o,0]-Rationalize[g,0]](Rationalize[o,0]+Rationalize[g,0])]];
  z0=q h;
  If[z0<1.*^-4,z2=z0^2;sgn=If[Rationalize[o,0]>=Rationalize[g,0],-1,1];
    cd=sgn z2/2+z2^2/24;sd=sgn z2/6+z2^2/120;e=Exp[-g h];s=e h(1+sd);d=e((1-g h)+cd-g h sd);
    Return[{u(e(1+cd)+g s)+w s,w d-o^2 u s}]];
  If[Rationalize[o,0]>=Rationalize[g,0],
    z=q h;e=Exp[-g h];c=e Cos[z];s=e h If[Abs[z]<1.*^-4,1-z^2/6+z^4/120,Sin[z]/z],
    slow=-o^2/(g+q);fast=-g-q;e=Exp[slow h];z=-2 q h;
    If[q h>=.05,a=(w-fast u)/(2 q);b=(slow u-w)/(2 q);i=a e;j=b Exp[fast h];Return[{i+j,slow i+fast j}]];
    c=.5 e(1+Exp[z]);s=e h If[Abs[z]<1.*^-4,1+z/2+z^2/6+z^3/24+z^4/120,N[(Exp[Rationalize[z,0]]-1)/Rationalize[z,0]]]
  ];
  {u(c+g s)+w s,w(c-g s)-o^2 u s}
];
UpwindTransport[p_,c_] := Module[{n=Length[p],a,d,u},
  If[!PdeDimQ[n,3,4096]||!PdeGridQ[p,n]||!PdeBoundQ[c,-1,1],Return[$Failed]];
  a=Abs[N[c]];u=N[p];
  Table[d=u[[Mod[i-1+If[c>=0,-1,1],n]+1]];If[a==0||Rationalize[u[[i]],0]===Rationalize[d,0],u[[i]],If[a==1,d,PdeWeighted[{1-a,a},{u[[i]],d}]]],{i,n}]
];
WaveGridQ[p_,n_,b_] := PdeGridQ[p,n]&&PdeDimQ[n,3,4096]&&MemberQ[{"fixed","periodic"},b]&&If[b==="fixed",TrueQ[Rationalize[First[p],0]==0&&Rationalize[Last[p],0]==0],True];
WaveReference[a_,p_,c_,b_,start_] := Module[{n=Length[p],u,s,h,m,l,r},
  If[!WaveGridQ[p,n,b]||!WaveGridQ[a,n,b]||!PdeBoundQ[c,0,1],Return[$Failed]];
  s=N[c]^2;If[TrueQ[Rationalize[c,0]>0&&Rationalize[s,0]<2^-1021],Return[$Failed]];m=(1-N[c])(1+N[c]);
  u=N[p];h=N[a];
  Table[l=u[[Mod[i-2,n]+1]];r=u[[Mod[i,n]+1]];If[b==="fixed"&&(i==1||i==n),0.,If[start,PdeWeighted[{m,1,.5 s,.5 s},{u[[i]],h[[i]],l,r}],PdeWeighted[{2 m,-1,s,s},{u[[i]],h[[i]],l,r}]]],{i,n}]
];
WaveStart[p_,v_,c_,b_:"fixed"] := WaveReference[v,p,c,b,True];
WaveStep[a_,p_,c_,b_:"fixed"] := WaveReference[a,p,c,b,False];
LaplaceJacobi[p_,rows_,cols_] := Module[{u,out,k,v,res=0.},
  If[!PdeDimQ[rows,3,128]||!PdeDimQ[cols,3,128]||!PdeGridQ[p,rows cols],Return[$Failed]];
  u=N[p];out=u;
  Do[k=(i-1)cols+j;v=PdeSumTerms[{u[[k-1]],u[[k+1]],u[[k-cols]],u[[k+cols]]}]/4;out[[k]]=v;res=Max[res,Abs[v-u[[k]]]],{i,2,rows-1},{j,2,cols-1}];
  {out,res}
];
