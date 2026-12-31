(* Finite time-frequency references; load actual existing transform packages. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"Radix2FFT.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"Fourier.wl"}]];
BeginPackage["MathKit`TimeFrequency`"];
FrameWindow::usage="FrameWindow[n,kind] gives bounded periodic window weights.";
STFT::usage="STFT[x,L,hop,F,fs,kind,boundary,center] gives normalized frame spectra and power density.";
InverseSTFT::usage="InverseSTFT[frames,n,L,hop,F,fs,kind,boundary,center] performs weighted overlap-add.";
LinearConvolution::usage="LinearConvolution[a,b] gives bounded zero-padded discrete convolution.";
CircularConvolution::usage="CircularConvolution[a,b] gives equal-length circular convolution.";
Begin["`Private`"];
stored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
require[x_]:=If[!TrueQ[x],Throw[$Failed,tfFailure]];
integer[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
bounded[x_,lim_:1.*^100,min_:1.*^-150]:=MemberQ[{Integer,Real},Head[x]]&&TrueQ[-stored[lim]<=stored[x]<=stored[lim]]&&(stored[x]==0||TrueQ[Abs[stored[x]]>=stored[min]]);
pow2[n_]:=n>0&&BitAnd[n,n-1]==0;
realInput[x_,cap_:16384]:=(require[ListQ[x]&&1<=Length[x]<=cap&&AllTrue[x,bounded]];N[x,MachinePrecision]);
ksum[v_]:=Module[{a=0.,c=0.,t},Do[t=a+x;c+=If[Abs[a]>=Abs[x],(a-t)+x,(x-t)+a];a=t,{x,v}];a+c];
transform[a_,inverse_:False]:=Module[{t,n=Length[a],r},
 If[pow2[n],r=MathKit`Radix2FFT`Radix2FFT[a,inverse];require[r=!=$Failed];Return[r]];
 t=MathKit`Fourier`FourierCoefficients[If[inverse,{#[[1]],-#[[2]]}&/@a,a]];
 require[t=!=$Failed];N[If[inverse,{n #[[2]],-n #[[3]]}&/@t,Rest/@t],MachinePrecision]];
realTransform[a_]:=Module[{n=Length[a],f,r,i},
 f=transform[({#,0.}&/@a)];f[[1]]={ksum[a]/n,0.};
 If[EvenQ[n],f[[n/2+1]]={ksum[Table[(-1)^j a[[j+1]],{j,0,n-1}]]/n,0.}];
 Do[r=(f[[k+1,1]]+f[[n-k+1,1]])/2;i=(f[[k+1,2]]-f[[n-k+1,2]])/2;f[[k+1]]={r,i};f[[n-k+1]]={r,-i},{k,1,Quotient[n-1,2]}];f];
window[n_,kind_]:=(require[integer[n,1,2048]&&MemberQ[{"rectangular","hann","hamming"},kind]];
 Table[Which[kind==="rectangular"||n==1,1.,kind==="hann",N[Sin[Pi j/n]^2,MachinePrecision],True,.08+.92 N[Sin[Pi j/n]^2,MachinePrecision]],{j,0,n-1}]);
FrameWindow[n_,kind_:"hann"]:=Catch[window[n,kind],tfFailure];
plan[n_,l_,hop_,f_,fs_,kind_,boundary_,center_]:=Module[{w,first,last,starts},
 require[integer[n,1,16384]&&integer[l,1,2048]&&integer[hop,1,4096]&&integer[f,l,4096]&&(pow2[f]||f<=256)&&MemberQ[{Integer,Real},Head[fs]]&&TrueQ[stored[1.*^-12]<=stored[fs]<=stored[1.*^12]]&&MemberQ[{"zero","valid"},boundary]&&MemberQ[{True,False},center]&&!(boundary==="valid"&&center)];
 w=window[l,kind];first=If[center,-Quotient[l,2],0];
 last=Which[boundary==="valid",Floor[(n-l)/hop],center,Ceiling[(n-1)/hop],True,Floor[(n-1)/hop]];
 require[last>=0&&(last+1) f<=262144];starts=Table[first+i hop,{i,0,last}];
 <|"starts"->starts,"times"->N[(starts+(l-1)/2)/fs,MachinePrecision],"windowWeights"->w,"windowPower"->ksum[w^2],"frequencyHz"->N[Range[0,Quotient[f,2]] fs/f,MachinePrecision],"backend"->If[pow2[f],"radix2","direct"]|>];
STFT[samples_,l_,hop_,f_:Automatic,fs_:1.,kind_:"hann",boundary_:"zero",center_:True]:=Catch[Module[{x=realInput[samples],ff=If[f===Automatic,l,f],p,w,frames,amplitude,power,density,n},
 n=Length[x];p=plan[n,l,hop,ff,fs,kind,boundary,center];w=p["windowWeights"];
 frames=Table[realTransform[Table[If[j<l&&0<=s+j<n,x[[s+j+1]] w[[j+1]],0.],{j,0,ff-1}]],{s,p["starts"]}];
 amplitude=Table[Table[With[{v=frame[[k+1]],m=Max[Abs[frame[[k+1]]]]},If[stored[m]==0,0.,m Sqrt[Total[(v/m)^2]] Sqrt[If[k==0||EvenQ[ff]&&k==ff/2,1,2] ff/p["windowPower"]]]],{k,0,Quotient[ff,2]}],{frame,frames}];
 power=amplitude^2;density=(amplitude Sqrt[ff/fs])^2;Join[p,<|"frames"->frames,"power"->power,"density"->density,"signalLength"->n,"frameLength"->l,"hop"->hop,"fftLength"->ff,"sampleRate"->N[fs,MachinePrecision],"kind"->kind,"boundary"->boundary,"center"->center,"binWidthHz"->N[fs/ff,MachinePrecision]|>]],tfFailure];
checkFrame[f_,n_]:=Module[{a,r},require[ListQ[f]&&Length[f]==n&&AllTrue[f,ListQ[#]&&Length[#]==2&&AllTrue[#,bounded[#,2.*^100,0.]&]&]];
 a=N[f,MachinePrecision];Do[r=a[[Mod[-k,n]+1]];require[stored[a[[k+1,1]]]==stored[r[[1]]]&&stored[a[[k+1,2]]]==-stored[r[[2]]]],{k,0,n-1}];a];
InverseSTFT[frames_,n_,l_,hop_,f_:Automatic,fs_:1.,kind_:"hann",boundary_:"zero",center_:True]:=Catch[Module[{ff=If[f===Automatic,l,f],p,w,num,cor,coverage,y,sc,start,k,v,t,mincov,maxcov,samples},
 p=plan[n,l,hop,ff,fs,kind,boundary,center];w=p["windowWeights"];require[ListQ[frames]&&Length[frames]==Length[p["starts"]]];
 num=ConstantArray[0.,n];cor=num;coverage=num;
 Do[start=p["starts"][[i]];y=transform[checkFrame[frames[[i]],ff],True];sc=Max[Abs[Flatten[y]]];If[stored[sc]==0,sc=1.];
 require[AllTrue[y,TrueQ[Abs[stored[#[[2]]]]<=stored[1.*^-10 sc]]&]];
 Do[k=start+j;If[0<=k<n,k++;v=w[[j+1]] y[[j+1,1]];t=num[[k]]+v;cor[[k]]+=If[Abs[num[[k]]]>=Abs[v],(num[[k]]-t)+v,(v-t)+num[[k]]];num[[k]]=t;coverage[[k]]+=w[[j+1]]^2],{j,0,l-1}],{i,Length[frames]}];
 mincov=Min[coverage];maxcov=Max[coverage];require[stored[mincov]>stored[1.*^-12 maxcov]];samples=(num+cor)/coverage;
 require[AllTrue[samples,MemberQ[{Real,Integer},Head[#]]&]];<|"samples"->samples,"coverage"->coverage,"minCoverage"->mincov,"maxCoverage"->maxcov,"backend"->p["backend"]|>],tfFailure];
convolve[a0_,b0_,circular_]:=Module[{a=realInput[a0,4096],b=realInput[b0,4096],n,f,sa,sb,x,y,z,samples,scale,direct,corrections=0,referenceResidual,r,d,j,lo,hi},
 require[!circular||Length[a]==Length[b]];n=If[circular,Length[a],Length[a]+Length[b]-1];f=If[circular,n,2^IntegerLength[n-1,2]];If[n==1,f=1];
 require[pow2[f]||f<=256];sa=Max[Abs[a]];sb=Max[Abs[b]];If[stored[sa]==0,sa=1.];If[stored[sb]==0,sb=1.];
 x=realTransform[PadRight[a/sa,f,0.]];y=realTransform[PadRight[b/sb,f,0.]];
 z=transform[Table[{f (x[[k,1]] y[[k,1]]-x[[k,2]] y[[k,2]]),f (x[[k,1]] y[[k,2]]+x[[k,2]] y[[k,1]])},{k,f}],True];
 scale=sa sb;samples=Take[z[[All,1]],n] scale;require[AllTrue[samples,MemberQ[{Real,Integer},Head[#]]&]];
 direct=Length[a] Length[b]<=65536;referenceResidual=If[direct,0.,Null];
 If[direct,Do[lo=If[circular,0,Max[0,k-Length[b]+1]];hi=If[circular,Length[a]-1,Min[k,Length[a]-1]];r=ksum[Table[j=If[circular,Mod[k-i,n],k-i];a[[i+1]] b[[j+1]],{i,lo,hi}]];
 d=Abs[samples[[k+1]]-r];referenceResidual=Max[referenceResidual,d/scale];
 If[stored[d]>stored[5.*^-10 Max[Abs[samples[[k+1]]],Abs[r]]],samples[[k+1]]=r;corrections++],{k,0,n-1}]];
 <|"samples"->samples,"fftLength"->f,"backend"->If[pow2[f],"radix2","direct"],"directReference"->direct,"corrections"->corrections,"referenceResidual"->referenceResidual|>];
LinearConvolution[a_,b_]:=Catch[convolve[a,b,False],tfFailure];
CircularConvolution[a_,b_]:=Catch[convolve[a,b,True],tfFailure];
End[];EndPackage[];
