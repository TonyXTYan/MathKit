BeginPackage["MathKit`Radix2FFT`"];
Radix2FFT::usage="Bounded iterative radix-2 binary64 FFT, normalized forward and unscaled inverse.";
Begin["`Private`"];
maxN=65536;
exactStored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
realQ[x_,lim_]:=MemberQ[{Integer,Rational,Real},Head[x]]&&-lim<=exactStored[x]<=lim;
twiddle[j_,m_,inverse_]:=Module[{q,angle,c,s,x,y},
 q=Quotient[8 j+m,2 m];angle=N[2 Pi (j-q m/4)/m,MachinePrecision];c=Cos[angle];s=Sin[angle];
 {x,y}=Switch[q,0,{c,s},1,{-s,c},_,{-c,-s}];{x,If[inverse,y,-y]}];
Radix2FFT[samples_,inverse_:False]:=Catch[Module[{n,limit,a,j=0,bit,m=2,h,w,i1,i2,xr,xi,yr,yi,wr,wi,tr,ti},
 If[!MemberQ[{True,False},inverse]||!ListQ[samples],Throw[$Failed,fftFailure]];
 n=Length[samples];limit=exactStored[If[inverse,2.*^100,1.*^100]];
 If[n<1||n>maxN||BitAnd[n,n-1]!=0,Throw[$Failed,fftFailure]];
 If[!AllTrue[samples,Function[p,ListQ[p]&&Length[p]==2&&AllTrue[p,realQ[#,limit]&]]],Throw[$Failed,fftFailure]];
 a=Map[SetPrecision[#,MachinePrecision]&,samples,{2}];
 Do[bit=BitShiftRight[n,1];While[BitAnd[j,bit]!=0,j=BitXor[j,bit];bit=BitShiftRight[bit,1]];j=BitXor[j,bit];
  If[i<j,{a[[i+1]],a[[j+1]]}={a[[j+1]],a[[i+1]]}],{i,1,n-1}];
 While[m<=n,h=Quotient[m,2];w=Table[twiddle[jj,m,inverse],{jj,0,h-1}];
  Do[i1=start+jj+1;i2=i1+h;{xr,xi}=a[[i1]];{yr,yi}=a[[i2]];{wr,wi}=w[[jj+1]];tr=yr wr-yi wi;ti=yr wi+yi wr;
   a[[i1]]={xr+tr,xi+ti};a[[i2]]={xr-tr,xi-ti},{start,0,n-1,m},{jj,0,h-1}];
  m*=2];
 If[inverse,a,a/n]],fftFailure];
End[];EndPackage[];
