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
bound[x_,lo_,hi_] := (require[NumberQ[N[x]]&&TrueQ[Im[N[x]]==0]&&TrueQ[lo<=x<=hi]];N[x]);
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
   <|"frequency"->k/l rate,"x"->x,"y"->y,"amplitude"->factor Sqrt[x*x+y*y] l/total,
     "power"->factor (x*x+y*y) l/n|>,{t,Take[terms,Floor[l/2]+1]}];
  <|"coherentGain"->total/n,"meanSquare"->Total[padded^2]/n,"bins"->bins|>],invalid];
AliasFrequency[f_,fs_] := Catch[Module[{rate=bound[fs,10.^-100,10.^100],v},
  v=bound[f,-2^30 rate,2^30 rate];v=Sign[v] Mod[Abs[v],rate];
  If[v<=-rate/2,v+rate,If[v>rate/2,v-rate,v]]],invalid];
smooth[x_,a_,initial_] := Rest[FoldList[(1-a)#1+a #2&,initial,x]];
LowPass[samples_,alpha_,initial_:0] := Catch[smooth[data[samples],bound[alpha,10.^-12,1],bound[initial,-10.^100,10.^100]],invalid];
HighPass[samples_,alpha_] := Catch[Module[{x=data[samples],a=bound[alpha,10.^-12,1]},x-smooth[x,a,0.]],invalid];
FilterResponse[alpha_,f_] := Catch[Module[{a=bound[alpha,10.^-12,1],angle=2 N[Pi] bound[f,-.5,.5],p,re,im,norm,x,y},
 p=1-a;re=a+2 p Sin[angle/2]^2;im=p Sin[angle];norm=re^2+im^2;
 x=a re/norm;y=-a im/norm;<|"low"-><|"x"->x,"y"->y|>,"high"-><|"x"->1-x,"y"->-y|>,
 "noiseGain"->a/(2-a)|>],invalid];
quad[x_,y_] := <|"x"->x,"y"->y,"amplitude"->Sqrt[x*x+y*y],"phase"->If[x==0&&y==0,0.,ArcTan[x,y]]|>;
LockIn[samples_,f_,phase_,alpha_] := Catch[Module[{x=data[samples],freq=bound[f,-.5,.5],ph=bound[phase,-Pi,Pi],
 a=bound[alpha,10.^-12,1],mx,my,n},
 n=Length[x];mx=Table[2 x[[j+1]] Cos[2 N[Pi] freq j+ph],{j,0,n-1}];
 my=Table[-2 x[[j+1]] Sin[2 N[Pi] freq j+ph],{j,0,n-1}];
 <|"mixedX"->mx,"mixedY"->my,"filtered"->MapThread[quad,{smooth[mx,a,0.],smooth[my,a,0.]}],
 "coherent"->quad[Total[mx]/n,Total[my]/n]|>],invalid];
End[];EndPackage[];
