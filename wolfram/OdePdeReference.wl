(* Bounded reference solutions; stored binary rationals, source only. *)
PdeStored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
PdeMachine[x_] := PdeStored[N[x,MachinePrecision]];
PdeRounded[x_] := N[x,MachinePrecision];
PdeBoundQ[x_,lo_,hi_] := MatchQ[x,_Integer|_Rational|_Real] && TrueQ[PdeMachine[lo]<=PdeStored[x]<=PdeMachine[hi]];
PdeDimQ[n_,lo_,hi_] := IntegerQ[n] && lo<=n<=hi;
PdeGridQ[p_,n_] := ListQ[p] && Length[p]===n && PdeDimQ[n,3,16384] && AllTrue[p,PdeBoundQ[#,-10^100,10^100]&];
LogisticReference[x_,r_,t_] := Module[{u,a,h,z},
  If[!And[PdeBoundQ[x,0,1],PdeBoundQ[r,-16,16],PdeBoundQ[t,0,32]],Return[$Failed]];
  {u,a,h}=PdeMachine/@{x,r,t};
  If[u==0||u==1||a==0||h==0,Return[PdeRounded[u]]];
  z=Exp[a h];PdeRounded[N[u z/(1-u+u z),450]]
];
DampedOscillatorReference[x_,v_,omega_,gamma_,t_] := Module[{u,w,o,g,h,q,slow,fast,a,b,pos,vel,z,c,s},
  If[!And[PdeBoundQ[x,-10^50,10^50],PdeBoundQ[v,-10^50,10^50],PdeBoundQ[omega,2^-20,16],PdeBoundQ[gamma,0,16],PdeBoundQ[t,0,32]],Return[$Failed]];
  {u,w,o,g,h}=PdeMachine/@{x,v,omega,gamma,t};
  If[h==0,Return[PdeRounded/@{u,w}]];
  (* Exact stored-input formulas; evaluate the exact algebraic coefficients
     before rounding, and evaluate transcendentals with 450-digit working precision. *)
  If[o==g,
    pos=Exp[-g h](u+(w+g u)h);vel=Exp[-g h](w-(g w+o^2 u)h),
    q=Sqrt[Abs[o-g](o+g)];
    If[o>g,
      c=Cos[q h];s=Sin[q h]/q;
      pos=Exp[-g h](u c+(w+g u)s);vel=Exp[-g h](w c-(g w+o^2 u)s),
      slow=-o^2/(g+q);fast=-g-q;
      a=(w-fast u)/(2 q);b=(slow u-w)/(2 q);
      pos=a Exp[slow h]+b Exp[fast h];vel=slow a Exp[slow h]+fast b Exp[fast h]
    ]
  ];
  PdeRounded /@ N[{pos,vel},450]
];
UpwindTransport[p_,c_] := Module[{n=Length[p],a,d,u,q},
  If[!PdeDimQ[n,3,4096]||!PdeGridQ[p,n]||!PdeBoundQ[c,-1,1],Return[$Failed]];
  q=PdeMachine[c];a=Abs[q];u=PdeMachine/@p;
  Table[d=u[[Mod[i-1+If[q>=0,-1,1],n]+1]];PdeRounded[u[[i]]-a u[[i]]+a d],{i,n}]
];
WaveGridQ[p_,n_,b_] := PdeGridQ[p,n]&&PdeDimQ[n,3,4096]&&MemberQ[{"fixed","periodic"},b]&&If[b==="fixed",TrueQ[PdeStored[First[p]]==0&&PdeStored[Last[p]]==0],True];
WaveReference[a_,p_,c_,b_,start_] := Module[{n=Length[p],u,s,h,l,r,q},
  If[!WaveGridQ[p,n,b]||!WaveGridQ[a,n,b]||!PdeBoundQ[c,0,1],Return[$Failed]];
  q=PdeMachine[c];s=q^2;If[q>0&&PdeMachine[PdeRounded[s]]<2^-1021,Return[$Failed]];
  u=PdeMachine/@p;h=PdeMachine/@a;
  Table[l=u[[Mod[i-2,n]+1]];r=u[[Mod[i,n]+1]];
    If[b==="fixed"&&(i==1||i==n),0.,PdeRounded[If[start,u[[i]]+h[[i]]+s (l+r-2 u[[i]])/2,2 u[[i]]-h[[i]]+s (l+r-2 u[[i]])]]],{i,n}]
];
WaveStart[p_,v_,c_,b_:"fixed"] := WaveReference[v,p,c,b,True];
WaveStep[a_,p_,c_,b_:"fixed"] := WaveReference[a,p,c,b,False];
LaplaceJacobi[p_,rows_,cols_] := Module[{u,out,k,v,res=0.},
  If[!PdeDimQ[rows,3,128]||!PdeDimQ[cols,3,128]||!PdeGridQ[p,rows cols],Return[$Failed]];
  u=PdeMachine/@p;out=PdeRounded/@u;
  Do[k=(i-1)cols+j;v=PdeRounded[Total[{u[[k-1]],u[[k+1]],u[[k-cols]],u[[k+cols]]}]/4];out[[k]]=v;res=Max[res,Abs[v-PdeRounded[u[[k]]]]],{i,2,rows-1},{j,2,cols-1}];
  {out,res}
];
