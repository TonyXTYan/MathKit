(* Exact scalar bounded periodic layered elliptic solution. *)
BeginPackage["MathKit`PeriodicHomogenization`"];
PeriodicLayeredHomogenization::usage="PeriodicLayeredHomogenization[widths,conductivities,periods,left,right,forcing] exact layered solution.";
Begin["`Private`"];
fail[]:=Throw[$Failed,homogTag];
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail[]];
q[a_,b_:1]:=ToString/@{Numerator[a/b],Denominator[a/b]};
PeriodicLayeredHomogenization[ww_,aa_,nn_,left_,right_,forcing_]:=Catch[Module[{w,a,n=bounded[nn,1,64],u0=bounded[left,-1000,1000],u1=bounded[right,-1000,1000],f=bounded[forcing,-1000,1000],delta,ap,v,ell,contrast,s=0,r=0,m=0,raw={{0,0,0}},desc={},start,index,t,rr,mm,qd,qp,qep,ud,ed,hd,bd,bp,fd,fb,maxerr=0,samples,segments,un,en,err,flux,primitive,moment,sl,rl,ml,sh,rh,mh,ql,qh,al},
 If[!ListQ[ww]||!ListQ[aa]||!(2<=Length[ww]<=3)||Length[ww]!=Length[aa],fail[]];
 w=bounded[#,1,16]&/@ww;a=bounded[#,1,64]&/@aa;delta=u1-u0;ap=Times@@a;v=ap/a;ell=2 Total[w] n;contrast=Max[v]-Min[v];
 Do[start=s;index=Length[raw]-1;Do[t=s+w[[k]];r+=v[[k]](t-s);m+=v[[k]](t^2-s^2);s=t;AppendTo[raw,{s,r,m}],{2}];AppendTo[desc,{j,k-1,index,Length[raw]-1,a[[k]]}];If[s-start!=2 w[[k]],fail[]],{j,0,n-1},{k,Length[w]}];
 {rr,mm}={r,m};If[s!=ell||rr<=0,fail[]];qd=2ell rr;qp=2ap ell^2 delta+f mm;qep=2delta ap ell+f rr;ud=2ap ell^2 rr;ed=2ap ell^3;hd=ed rr;bd=qd ap n;bp=(Abs[qp]+3Abs[f]qd)contrast;fd=qp-ell qep;fb=2Abs[f]contrast ell^2/n;If[Abs[fd]>fb,fail[]];
 samples=Table[{s,r,m}=row;un=u0 ud+qp r-f m rr;en=(u0 ell+delta s)2ap ell^2+f s(ell-s)rr;err=un ell-en rr;flux=qp-2f rr s;primitive=r ell-s rr;moment=m ell-s^2 rr;
 If[Abs[primitive]>contrast ell^2/n||Abs[moment]>4contrast ell^3/n||Abs[err]>bp ell^2/n,fail[]];maxerr=Max[maxerr,Abs[err]];
 <|"x"->q[s,ell],"value"->q[un,ud],"effectiveValue"->q[en,ed],"error"->q[err,hd],"flux"->q[flux,qd],"resistancePrimitive"->q[primitive,ap ell^2]|>,{row,raw}];
 If[First[samples]["value"]=!=q[u0]||Last[samples]["value"]=!=q[u1],fail[]];
 segments=Table[{sl,rl,ml}=raw[[row[[3]]+1]];{sh,rh,mh}=raw[[row[[4]]+1]];al=row[[5]];ql=qp-2f rr sl;qh=qp-2f rr sh;
 If[qh-ql!=-2f rr(sh-sl)||rh-rl!=ap/al(sh-sl)||mh-ml!=ap/al(sh^2-sl^2),fail[]];
 <|"period"->row[[1]],"phase"->row[[2]],"start"->row[[3]],"end"->row[[4]],"conductivity"->al,"gradientStart"->q[ql,qd al],"gradientEnd"->q[qh,qd al],"fluxBalanceResidual"->q[0]|>,{row,desc}];
 <|"periods"->n,"phaseWidths"->w,"conductivities"->a,"forcing"->f,"effectiveConductivity"->q[ap ell,rr],"totalResistance"->q[rr,ap ell],"firstResistanceMoment"->q[mm,2ap ell^2],"reciprocalContrast"->q[contrast,ap],"initialFlux"->q[qp,qd],"effectiveInitialFlux"->q[qep,2rr],"initialFluxDifference"->q[fd,qd],"initialFluxDifferenceBound"->q[Abs[f]contrast ell,n rr],"uniformErrorBound"->q[bp,bd],"maxSampleError"->q[maxerr,hd],"samples"->samples,"segments"->segments,"certificateValid"->True|>],homogTag];
End[];EndPackage[];
