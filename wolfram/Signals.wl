(* Bounded real sampled signals; reuse the normalised complex DFT. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"Fourier.wl"}]];
BeginPackage["MathKit`Signals`"];
WindowWeights::usage="WindowWeights[n,kind] returns a rectangular or periodic Hann window.";
RealSpectrum::usage="RealSpectrum[samples,fs,kind,fftLength] gives a one-sided spectrum.";
AliasFrequency::usage="AliasFrequency[f,fs] folds into (-fs/2,fs/2].";
LowPass::usage="LowPass[samples,alpha,initial] is a causal single-pole filter.";
HighPass::usage="HighPass[samples,alpha] is its complement at zero initial state.";
FilterResponse::usage="FilterResponse[alpha,f] gives complex low/high responses and white noise gain.";
LockIn::usage="LockIn[samples,f,phase,alpha] returns mixer, filtered quadratures and coherent means.";
Begin["`Private`"];
require[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
bound[x_,lo_,hi_] := Module[{v=N[x]},
 require[NumberQ[v]&&TrueQ[Im[v]==0]&&TrueQ[stored[lo]<=stored[x]<=stored[hi]]&&
   TrueQ[stored[lo]<=stored[v]<=stored[hi]]];v];
compensatedTotal[v_] := Module[{s=0.,c=0.,t},
 Do[t=s+x;c=c+If[Abs[s]>=Abs[x],(s-t)+x,(x-t)+s];s=t,{x,v}];s+c];
scaledHypot[x_,y_] := Module[{m=Max[Abs[x],Abs[y]]},
 If[stored[m]==0,0.,m Sqrt[(x/m)^2+(y/m)^2]]];
turnPair[turns_] := Module[{r=Mod[stored[turns],1],q,quadrant,delta,a,c,s},
 q=Round[4 r];quadrant=Mod[q,4];delta=r-q/4;
 If[delta==0,Return[{{1.,0.},{0.,1.},{-1.,0.},{0.,-1.}}[[quadrant+1]]]];
 a=2 N[Pi] N[delta];c=Cos[a];s=Sin[a];
 {{c,s},{-s,c},{-c,-s},{s,-c}}[[quadrant+1]]];
referencePair[ph_] := Which[stored[ph]==0,{1.,0.},Abs[stored[ph]]==stored[N[Pi]],{-1.,0.},
 stored[ph]==stored[N[Pi]/2],{0.,1.},stored[ph]==stored[-N[Pi]/2],{0.,-1.},
 True,{Cos[ph],Sin[ph]}];
conditioning[v_,w_,d_] := Module[{scale=Abs[v]+Abs[w]},If[stored[scale]==0,1.,Abs[d]/scale]];
size[n_] := (require[IntegerQ[n]&&1<=n<=2048];n);
data[x_] := (require[ListQ[x]];size[Length[x]];bound[#,-10.^100,10.^100]&/@x);
weights[n_,kind_] := (size[n];require[MemberQ[{"rectangular","hann"},kind]];
  Table[If[kind=="rectangular"||n==1,1.,Sin[N[Pi] j/n]^2],{j,0,n-1}]);
WindowWeights[n_,kind_:"rectangular"] := Catch[weights[n,kind],invalid];
RealSpectrum[samples_,fs_,kind_:"rectangular",fftLength_:Automatic] := Catch[
 Module[{a=data[samples],rate=bound[fs,10.^-100,10.^100],n,l,w,total,padded,terms,bins,k,x,y,factor},
  n=Length[a];l=If[fftLength===Automatic,n,size[fftLength]];require[l>=n];w=weights[n,kind];total=Total[w];
  padded=PadRight[a w,l];terms=MathKit`Fourier`FourierCoefficients[({#,0.}&/@padded)];
  require[ListQ[terms]];bins=Table[
   {k,x,y}=t;factor=If[k==0||(EvenQ[l]&&k==l/2),1,2];
   <|"frequency"->k/l rate,"x"->x,"y"->y,"amplitude"->factor scaledHypot[x,y] l/total,
     "power"->factor (x*x+y*y) l/n|>,{t,Take[terms,Floor[l/2]+1]}];
  <|"coherentGain"->total/n,"meanSquare"->Total[padded^2]/n,"bins"->bins|>],invalid];
AliasFrequency[f_,fs_] := Catch[Module[{rate=bound[fs,10.^-100,10.^100],v,r,s},
  v=bound[f,-2^30 rate,2^30 rate];s=stored[rate];r=Mod[stored[v],s];
  N[If[r>s/2,r-s,r]]],invalid];
smooth[x_,a_,initial_] := Rest[FoldList[(1-a)#1+a #2&,initial,x]];
LowPass[samples_,alpha_,initial_:0] := Catch[smooth[data[samples],bound[alpha,10.^-12,1],bound[initial,-10.^100,10.^100]],invalid];
HighPass[samples_,alpha_] := Catch[Module[{x=data[samples],a=bound[alpha,10.^-12,1],p,
 low=0.,high=0.,previous=0.,delta,direct,recursive},
 p=1-a;Table[delta=v-previous;direct=v-low;recursive=high+delta;
  high=p If[conditioning[v,low,direct]>=conditioning[high,delta,recursive],direct,recursive];
  low=p low+a v;previous=v;high,{v,x}]],invalid];
FilterResponse[alpha_,f_] := Catch[Module[{a=bound[alpha,10.^-12,1],freq=bound[f,-.5,.5],p,sh,u,v,re,t,norm,ar,ur,x,y},
 p=1-a;sh=Sin[N[Pi] freq];u=(2 p sh) sh;v=p turnPair[freq][[2]];re=a+u;
 t=v/re;norm=1+t^2;ar=a/re;ur=(2 p sh/re) sh;
 x=ar/norm;y=-ar t/norm;<|"low"-><|"x"->x,"y"->y|>,
 "high"-><|"x"->(ur+t^2)/norm,"y"->ar t/norm|>,"noiseGain"->a/(2-a)|>],invalid];
quad[x_,y_] := <|"x"->x,"y"->y,"amplitude"->scaledHypot[x,y],
 "phase"->If[stored[x]==0&&stored[y]==0,0.,ArcTan[x,y]]|>;
LockIn[samples_,f_,phase_,alpha_] := Catch[Module[{x=data[samples],freq=bound[f,-.5,.5],ph=bound[phase,-Pi,Pi],
 a=bound[alpha,10.^-12,1],mx,my,n,cr,sr,c,s,paired},
 n=Length[x];{cr,sr}=referencePair[ph];
 paired=Table[{c,s}=turnPair[stored[freq] j];{2 x[[j+1]](c cr-s sr),-2 x[[j+1]](s cr+c sr)},{j,0,n-1}];
 {mx,my}=Transpose[paired];
 <|"mixedX"->mx,"mixedY"->my,"filtered"->MapThread[quad,{smooth[mx,a,0.],smooth[my,a,0.]}],
 "coherent"->quad[compensatedTotal[mx]/n,compensatedTotal[my]/n]|>],invalid];
End[];EndPackage[];
