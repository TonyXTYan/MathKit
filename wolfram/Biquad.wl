(* Source-only reference for bounded calibrated second-order sections. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"Signals.wl"}]];
BeginPackage["MathKit`BiquadFilters`"];
Biquad::usage="Biquad[kind,f0,q] returns bounded coefficients and pole radius.";
BiquadResponse::usage="BiquadResponse[kind,f0,q,f] returns complex response, phase and group delay.";
CascadeResponse::usage="CascadeResponse[sections,f] multiplies section responses.";
FilterCascade::usage="FilterCascade[x,sections] executes zero-state recurrence.";
BiquadMetrics::usage="BiquadMetrics[kind,f0,q,n,tolerance] returns finite impulse/energy and tail indicators.";
FilteredLockIn::usage="FilteredLockIn[x,f,phase,sections] reuses the calibrated mixer.";
Begin["`Private`"];
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
req[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
bound[x_,l_,h_] := Module[{v=N[x,MachinePrecision]},req[NumberQ[v]&&TrueQ[Im[v]==0]&&TrueQ[stored[l]<=stored[x]<=stored[h]]&&TrueQ[stored[l]<=stored[v]<=stored[h]]];v];
count[n_,l_,h_] := (req[IntegerQ[n]&&l<=n<=h];n);
half[f_] := {Sin[N[Pi] f],Sin[N[Pi](.5-f)]};
pair[f_] := Module[{s,c},{s,c}=half[Abs[f]];{2 c c-1,If[stored[f]==0,0.,Sign[f]2 s c]}];
total[v_] := Module[{s=0.,c=0.,t},Do[t=s+x;c+=If[Abs[s]>=Abs[x],(s-t)+x,(x-t)+s];s=t,{x,v}];s+c];
section[kind_,f0_,q_] := Module[{f=bound[f0,.005,.495],qq=bound[q,.25,16],s,c,co,al,d,a1,a2,b,delta,rho,rb},
 req[MemberQ[{"lowpass","highpass","bandpass","notch"},kind]];{s,c}=half[f];co=2 c c-1;al=s c/qq;d=1+al;a1=-2 co/d;a2=(1-al)/d;
 b=Switch[kind,"lowpass",{s s/d,2 s s/d,s s/d},"highpass",{c c/d,-2 c c/d,c c/d},"bandpass",{al/d,0.,-al/d},"notch",{1/d,a1,1/d}];
 delta=a1 a1-4 a2;rho=If[stored[delta]<0,Sqrt[a2],(Abs[a1]+Sqrt[delta])/2];
 req[0<=stored[rho]&&stored[rho]+10^-12<1];rb=Max[rho,(Abs[a1]+Sqrt[Max[0.,delta+64 2.^-52]])/2]+10.^-12;
 req[stored[rb]<1];<|"kind"->kind,"f0"->f,"q"->qq,"b"->b,"a1"->a1,"a2"->a2,"rho"->rho,"rhoBound"->rb|>];
Biquad[k_,f_,q_]:=Catch[section[k,f,q],invalid];
sections[s_] := (req[ListQ[s]];count[Length[s],1,8];Map[(req[ListQ[#]&&Length[#]==3];section@@#)&,s]);
run[x_,c_] := Module[{b0,b1,b2,x1=0.,x2=0.,y1=0.,y2=0.,y},{b0,b1,b2}=c["b"];
 Table[y=total[{b0 v,b1 x1,b2 x2,-c["a1"]y1,-c["a2"]y2}];req[TrueQ[Abs[y]<=10.^110]];x2=x1;x1=v;y2=y1;y1=y;y,{v,x}]];
FilterCascade[x_,ss_] := Catch[Module[{v},req[ListQ[x]];count[Length[x],1,32768];v=bound[#,-10.^100,10.^100]&/@x;Fold[run,v,sections[ss]]],invalid];
response[c_,f_] := Module[{ff=bound[f,-.5,.5],u,s,t,co,si,s0,t0,al,diff,dr,di,norm,nr,ni,re,im,mag,z},
 req[stored[ff]==0||Abs[stored[ff]]>=stored[10.^-150]];u=Abs[ff];{s,t}=half[u];{co,si}=pair[ff];{s0,t0}=half[c["f0"]];al=s0 t0/c["q"];
 diff=-2 Sin[N[Pi](u+c["f0"])]Sin[N[Pi](u-c["f0"])];dr=2 diff;di=2 al si;norm=dr dr+di di;
 {nr,ni}=Switch[c["kind"],"lowpass",{4 s0 s0 t t,0.},"highpass",{-4 t0 t0 s s,0.},"bandpass",{0.,2 al si},"notch",{2 diff,0.}];
 re=(nr dr+ni di)/norm;im=(ni dr-nr di)/norm;mag=Abs[re+I im];z=stored[nr]==0&&stored[ni]==0;
 <|"re"->re,"im"->im,"magnitude"->mag,"phase"->If[z,Null,ArcTan[re,im]],"groupDelay"->If[z,Null,(dr 2 al co-di(-2 si))/norm]|>];
BiquadResponse[k_,f0_,q_,f_]:=Catch[response[section[k,f0,q],f],invalid];
CascadeResponse[ss_,f_] := Catch[Module[{re=1.,im=0.,delay=0.,defined=True,r,x,mag},
 Do[r=response[c,f];x=re r["re"]-im r["im"];im=re r["im"]+im r["re"];re=x;If[r["groupDelay"]===Null,defined=False,delay+=r["groupDelay"]],{c,sections[ss]}];
 mag=Abs[re+I im];defined=defined&&stored[mag]!=0;<|"re"->re,"im"->im,"magnitude"->mag,"phase"->If[defined,ArcTan[re,im],Null],"groupDelay"->If[defined,delay,Null]|>],invalid];
BiquadMetrics[k_,f0_,q_,n_:8192,tolerance_:10.^-6] := Catch[Module[{c=section[k,f0,q],nn=count[n,3,32768],tol=bound[tolerance,10.^-12,1],h,energy,rho,key,r,l1,l2},
 h=run[Prepend[ConstantArray[0.,nn],1.],c];energy=total[Take[h,nn]^2];rho=c["rhoBound"];key=Abs[h[[nn+1]]]+rho Abs[h[[nn]]];r=rho^2;l1=key/(1-rho)^2;l2=key^2(1+r)/(1-r)^3;
 <|"impulse"->Take[h,nn],"noiseGain"->energy,"noiseGainUpper"->energy+l2,"tailL1"->l1,"tailEnergy"->l2,"settled"->TrueQ[stored[l1]<=stored[tol]],"enbwUnitCycles"->energy/2,"enbwUnitCyclesUpper"->(energy+l2)/2|>],invalid];
FilteredLockIn[x_,f_,phase_,ss_] := Catch[Module[{cs=sections[ss],ff=bound[f,-.5,.5],r,a,b},
 req[stored[ff]!=0&&Abs[stored[ff]]!=1/2];req[AllTrue[cs,#["kind"]=="lowpass"&]];
 r=MathKit`Signals`LockIn[x,ff,phase,1.];req[AssociationQ[r]];a=Fold[run,r["mixedX"],cs];b=Fold[run,r["mixedY"],cs];
 <|"mixedX"->r["mixedX"],"mixedY"->r["mixedY"],"coherent"->r["coherent"],"filtered"->MapThread[<|"x"->#1,"y"->#2,"amplitude"->Abs[#1+I #2],"phase"->If[stored[#1]==0&&stored[#2]==0,Null,ArcTan[#1,#2]]|>&,{a,b}]|>],invalid];
End[];EndPackage[];
