BeginPackage["MathKit`ElementaryCalculus`"];
ElementaryIntegral::usage="Bounded analytic signed elementary integral.";
AffineWasherVolume::usage="Nonnegative affine inner and outer radius volume.";
PowerImproperIntegral::usage="Power integral and convergence/analytic tail.";
ElementaryTaylor::usage="Finite Taylor polynomial with analytic remainder formula.";
AlternatingHarmonic::usage="Finite alternating harmonic reference.";
GeometricSeries::usage="Finite geometric sum and analytic convergent tail.";
FlatTaylorCounterexample::usage="Flat smooth function at zero.";
Begin["`Private`"];
minimum=2.^-1022;epsilon=2.^-52;
exact[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
real[x_,lo_,hi_]:=Module[{z},If[!MatchQ[x,_Integer|_Rational|_Real]||!TrueQ[lo<=exact[x]<=hi],Throw[$Failed,elementaryFailure]];z=N[x,MachinePrecision];If[!MachineNumberQ[z]||!TrueQ[lo<=exact[z]<=hi]||(exact[x]!=0&&exact[z]==0),Throw[$Failed,elementaryFailure]];z];
countint[n_,lo_,hi_]:=If[IntegerQ[n]&&lo<=n<=hi,n,Throw[$Failed,elementaryFailure]];
kind[f_]:=If[MemberQ[{"sin","cos","exp"},f],f,Throw[$Failed,elementaryFailure]];
zero[x_]:=exact[x]==0;
sum2[a_,b_]:=Module[{s=a+b,z},z=s-a;{s,(a-(s-z))+(b-z)}];
acc[vs_]:=Module[{s=0.,c=0.,z},Do[z=sum2[s,v];s=z[[1]];c=c+z[[2]],{v,vs}];s+c];
normal[x_]:=If[!zero[x]&&Abs[exact[x]]<exact[minimum],Throw[$Failed,elementaryFailure],If[zero[x],0.,x]];
logbound[l_]:=If[l===Null,0.,If[exact[l]<exact[Log[minimum]],Null,Exp[l]]];
ElementaryIntegral[f_,a_,b_]:=Catch[Module[{g=kind[f],aa=real[a,-40,40],bb=real[b,-40,40],sg,w,we,mid,me,m,e,h,he,half,si,sh,sm,cm,center,factor,v,struct,res},
 If[exact[aa]==exact[bb],Return[<|"value"->0.,"relativeResolved"->True|>]];
 sg=If[exact[aa]<exact[bb],1.,-1.];If[sg<0,{aa,bb}={bb,aa}];
 {w,we}=sum2[bb,-aa];{mid,me}=sum2[aa,bb];{m,e,h,he}={mid/2,me/2,w/2,we/2};
 If[exact[w]<exact[minimum],Throw[$Failed,elementaryFailure]];
 half=h+he;si=If[zero[half],1.,(Sin[h] Cos[he]+Cos[h] Sin[he])/half];sh=If[zero[half],1.,(Sinh[h] Cosh[he]+Cosh[h] Sinh[he])/half];
 sm=Sin[m] Cos[e]+Cos[m] Sin[e];cm=Cos[m] Cos[e]-Sin[m] Sin[e];
 center=Switch[g,"sin",sm,"cos",cm,"exp",Exp[m] Exp[e]];factor=If[g=="exp",sh,si];v=sg*((w center) factor+we center factor);
 struct=g=="sin"&&exact[aa]==-exact[bb];res=struct||g=="exp"||(Abs[exact[center]]>exact[64 epsilon/10^-6]&&Abs[exact[factor]]>exact[64 epsilon/10^-6]);
 If[zero[v]&&!struct&&res,Throw[$Failed,elementaryFailure]];<|"value"->normal[v],"relativeResolved"->res|>],elementaryFailure];
pair[x_]:=If[ListQ[x]&&Length[x]==2,real[#,0,10^90]&/@x,Throw[$Failed,elementaryFailure]];
AffineWasherVolume[length_,outer_,inner_]:=Catch[Module[{l=real[length,0,10^90],rr=pair[outer],r=pair[inner],d,s,mean},
 If[Or@@MapThread[exact[#1]<exact[#2]&,{rr,r}],Throw[$Failed,elementaryFailure]];
 If[AnyTrue[Join[{l},rr,r],!zero[#]&&exact[#]<10^-90&],Throw[$Failed,elementaryFailure]];
 d=rr-r;s=rr+r;mean=(d[[1]] s[[1]]+(d[[1]] s[[2]]+d[[2]] s[[1]])/2+d[[2]] s[[2]])/3;<|"quadraticMean"->mean,"volume"->N[Pi] (l mean)|>],elementaryFailure];
PowerImproperIntegral[p_,radius_]:=Catch[Module[{pp=real[p,-16,16],rr=real[radius,1,10^12],d,l,conv,t},d=1.-pp;l=Log[rr];t=d l;conv=exact[pp]>1;<|"partial"->If[zero[d],l,(2 Exp[t/2] Sinh[t/2])/d],"converges"->conv,"total"->If[conv,1./(pp-1.),Null],"tail"->If[conv,Exp[t]/(pp-1.),Null]|>],elementaryFailure];
ElementaryTaylor[f_,x_,n_]:=Catch[Module[{g=kind[f],xx=real[x,-8,8],nn=countint[n,0,64],t=1.,lf=0.,terms={},v,mass,lr},
 If[!zero[xx]&&Abs[exact[xx]]<10^-140,Throw[$Failed,elementaryFailure]];
 Do[If[k>0,t=t (xx/k)];AppendTo[terms,Switch[g,"exp",t,"sin",If[EvenQ[k],0.,If[Mod[k,4]==1,t,-t]],"cos",If[OddQ[k],0.,If[Mod[k,4]==0,t,-t]]]];lf=lf+Log[N[k+1]],{k,0,nn}];
 v=acc[terms];mass=acc[Abs/@terms];lr=If[zero[xx],Null,(nn+1) Log[Abs[xx]]-lf+If[g=="exp",Max[0.,xx],0.]];
 <|"value"->normal[v],"reference"->Switch[g,"sin",Sin[xx],"cos",Cos[xx],"exp",Exp[xx]],"degree"->nn,"terms"->terms,"logRemainderBound"->lr,"remainderBound"->logbound[lr],"roundoffIndicator"->64 epsilon mass,"relativeResolved"->(Abs[exact[v]]>exact[64 epsilon mass/10^-6]||zero[mass])|>],elementaryFailure];
AlternatingHarmonic[n_]:=Catch[Module[{nn=countint[n,1,4096]},<|"partial"->acc[Table[(-1.)^i/(i+1),{i,0,nn-1}]],"limit"->Log[2.],"remainderBound"->1./(nn+1),"remainderSign"->If[OddQ[nn],-1,1]|>],elementaryFailure];
FlatTaylorCounterexample[x_]:=Catch[Module[{xx=real[x,-2,2],z,l},If[zero[xx],Return[<|"value"->0.,"logValue"->Null,"taylor"->0,"positive"->False|>]];If[Abs[exact[xx]]<10^-140,Throw[$Failed,elementaryFailure]];z=1./xx;l=-(z z);<|"value"->logbound[l],"logValue"->l,"taylor"->0,"positive"->True|>],elementaryFailure];
GeometricSeries[r_,n_]:=Catch[Module[{rr=real[r,-2,2],nn=countint[n,1,128],a,neg,num,part,cv,lr,tail},
 If[zero[rr],Return[<|"partial"->1.,"converges"->True,"total"->1.,"tail"->0.,"logAbsTail"->Null|>]];
 If[exact[rr]==1,Return[<|"partial"->N[nn],"converges"->False,"total"->Null,"tail"->Null,"logAbsTail"->Null|>]];
 a=nn Log[Abs[rr]];neg=exact[rr]<0&&OddQ[nn];num=If[neg,1.+Exp[a],If[a< -1.,1.-Exp[a],-2 Exp[a/2] Sinh[a/2]]];part=num/(1.-rr);cv=Abs[exact[rr]]<1;
 lr=If[cv,a-Log[1.-rr],Null];tail=If[cv,logbound[lr],Null];<|"partial"->If[zero[part],0.,part],"converges"->cv,"total"->If[cv,1./(1.-rr),Null],"tail"->If[tail===Null,Null,If[neg,-tail,tail]],"logAbsTail"->lr|>],elementaryFailure];
End[];
EndPackage[];
