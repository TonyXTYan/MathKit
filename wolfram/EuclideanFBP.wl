Get[FileNameJoin[{DirectoryName[$InputFileName],"Radix2FFT.wl"}]];
BeginPackage["MathKit`EuclideanFBP`"];
DiskParallelSinogram::usage="DiskParallelSinogram[disks,detectors,angles,halfRange,angleSpan] bounded analytic disk projections.";
RampFilteredProjection::usage="RampFilteredProjection[row,halfRange,filter,padding] actual radix-2 ramp/Hann filter.";
ParallelFilteredBackprojection::usage="ParallelFilteredBackprojection[projections,halfRange,imageSize,imageHalfExtent,angleSpan,filter,padding] bounded Euclidean FBP.";
Begin["`Private`"];
tag=Unique["FBPError"];pi64=N[Pi,MachinePrecision];eps=2.^-52;
fail[s_]:=Throw[Failure["FBPDomain",<|"MessageTemplate"->s|>],tag];
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail["bounded integer"]];
exact[x_]:=If[IntegerQ[x],x,SetPrecision[x,Infinity]];
same[x_,y_]:=exact[x]===exact[y];
real[x_,a_,b_]:=Module[{y},If[!(IntegerQ[x]||(MachineNumberQ[x]&&Head[x]===Real))||!TrueQ[exact[a]<=exact[x]<=exact[b]],fail["bounded finite real"]];y=N[x,MachinePrecision];If[!TrueQ[exact[a]<=exact[y]<=exact[b]],fail["bounded finite real"]];y];
detectorCount[n_]:=Module[{k=bounded[n,8,256]},If[BitAnd[k,k-1]!=0,fail["detector power of two"]];k];
sample[x_]:=Module[{y=real[x,-1.*^60,1.*^60]},If[!same[y,0.]&&Abs[exact[y]]<exact[1.*^-100],fail["sample under-resolution"]];y];
csum[xs_]:=Module[{s=0.,c=0.,t},Do[t=s+v;c+=If[Abs[s]>=Abs[v],(s-t)+v,(v-t)+s];s=t,{v,xs}];s+c];
geometry[n0_,m0_,h0_,span0_]:=Module[{n=detectorCount[n0],m=bounded[m0,2,128],h=real[h0,.001,1000.],span=real[span0,pi64/16,pi64],spacing,step,detectors,angles,cs,ss},
 spacing=2 h/n;step=span/m;detectors=Table[(j-(n-1)/2.) spacing,{j,0,n-1}];angles=Table[(j+.5) step,{j,0,m-1}];
 cs=Table[If[same[span,pi64]&&2j+1==m,0.,Cos[angles[[j+1]]]],{j,0,m-1}];
 ss=Table[If[same[span,pi64]&&2j+1==m,1.,Sin[angles[[j+1]]]],{j,0,m-1}];
 <|"n"->n,"m"->m,"h"->h,"span"->span,"spacing"->spacing,"step"->step,"detectors"->detectors,"angles"->angles,"cs"->cs,"ss"->ss|>];
checkedDisks[ds_,h_]:=Module[{out={},x,y,r,a},
 If[!ListQ[ds]||Length[ds]>16,fail["at most 16 disks"]];
 Do[If[!ListQ[q]||Length[q]!=4,fail["disk quadruple"]];
 {x,y,r,a}={real[q[[1]],-h,h],real[q[[2]],-h,h],real[q[[3]],h/1024,h],real[q[[4]],-1.*^50,1.*^50]};
 If[Sqrt[x*x+y*y]+r>.8 h,fail["disk outside bounded field"]];If[!same[a,0.]&&Abs[exact[a]]<exact[1.*^-50],fail["disk amplitude under-resolution"]];AppendTo[out,{x,y,r,a}],{q,ds}];out];
DiskParallelSinogram[disks_,detectors_,angles_,halfRange_,angleSpan_:pi64]:=Catch[Module[{g=geometry[detectors,angles,halfRange,angleSpan],ds,near=0,projections,terms,x,y,r,a,d,gap,c,s,t},
 ds=checkedDisks[disks,g["h"]];
 projections=Table[c=g["cs"][[i]];s=g["ss"][[i]];
 Table[t=g["detectors"][[j]];terms=Table[{x,y,r,a}=q;d=Abs[csum[{t,-x c,-y s}]];gap=r-d;If[Abs[gap]<=64 eps g["h"],near++];If[gap<=0,0.,2 a Sqrt[gap (r+d)]],{q,ds}];sample[csum[terms]],{j,g["n"]}],{i,g["m"]}];
 <|"projections"->projections,"detectors"->g["detectors"],"angles"->g["angles"],"detectorSpacing"->g["spacing"],"angleStep"->g["step"],"angleSpan"->g["span"],"fullAngle"->same[g["span"],pi64],"nearTangentCount"->near|>],tag];
filterArgs[h_,filter_,padding_]:=Module[{hh=real[h,.001,1000.]},If[!MemberQ[{"ramp","hann"},filter]||!MemberQ[{2,4},padding],fail["ramp/hann and padding 2/4"]];hh];
filterRow[row_,halfRange_,filter_,padding_]:=Module[{n,h,r,p,spacing,maxFrequency,padded,spectrum,frequencyWeights,inverse,filtered,maxImaginary,indicator,b,ramp},
 If[!ListQ[row],fail["projection row"]];n=detectorCount[Length[row]];h=filterArgs[halfRange,filter,padding];r=sample/@row;p=n padding;spacing=2 h/n;maxFrequency=1/(2 spacing);
 padded=Table[{If[i<=n,r[[i]],0.],0.},{i,p}];spectrum=MathKit`Radix2FFT`Radix2FFT[padded];If[spectrum===$Failed,fail["FFT failure"]];
 frequencyWeights=Table[b=Min[k,p-k];ramp=b/(p spacing);If[filter=="hann",ramp If[b==p/2,0.,.5 (1+Cos[2 pi64 b/p])],ramp],{k,0,p-1}];
 inverse=MathKit`Radix2FFT`Radix2FFT[MapThread[#1 #2&,{spectrum,frequencyWeights}],True];If[inverse===$Failed,fail["FFT failure"]];
 filtered=inverse[[1;;n,1]];maxImaginary=Max[Abs[inverse[[All,2]]]];indicator=128 eps (1+Log[2,p]) Max[Abs[r]] maxFrequency Sqrt[p];
 If[!TrueQ[maxImaginary<=indicator]||!VectorQ[filtered,NumberQ],fail["filter residue unresolved"]];
 <|"filtered"->filtered,"fftLength"->p,"detectorSpacing"->spacing,"maxFrequency"->maxFrequency,"frequencyWeights"->frequencyWeights,"maxImaginary"->maxImaginary,"roundoffIndicator"->indicator|>];
RampFilteredProjection[row_,halfRange_,filter_:"ramp",padding_:2]:=Catch[filterRow[row,halfRange,filter,padding],tag];
interp[r_,u_]:=Module[{n=Length[r],j,f},If[exact[u]<0||exact[u]>n-1,fail["pixel outside sampled detector interval"]];If[exact[u]===n-1,Return[Last[r]]];j=Floor[u];f=u-j;(1-f) r[[j+1]]+f r[[j+2]]];
ParallelFilteredBackprojection[projections_,halfRange_,imageSize_,imageHalfExtent_,angleSpan_:pi64,filter_:"ramp",padding_:2]:=Catch[Module[{g,n,extent,rs,grid,image,indicator,maxImaginary,u,x,y},
 If[!ListQ[projections]||Length[projections]==0||!ListQ[First[projections]],fail["sinogram shape"]];
 g=geometry[Length[First[projections]],Length[projections],halfRange,angleSpan];n=bounded[imageSize,8,128];extent=real[imageHalfExtent,g["h"]/1024,g["h"]];
 If[extent (1-1./n) Sqrt[2.]>Last[g["detectors"]] (1-64 eps),fail["image grid outside sampled detector field"]];
 rs=Map[Function[row,If[!ListQ[row]||Length[row]!=g["n"],fail["rectangular sinogram"]];filterRow[row,g["h"],filter,padding]],projections];
 grid=Table[(j-(n-1)/2.) (2 extent/n),{j,0,n-1}];
 image=Table[g["step"] csum[Table[u=csum[{x g["cs"][[i]],y g["ss"][[i]]}]/g["spacing"]+(g["n"]-1)/2.;interp[rs[[i]]["filtered"],u],{i,g["m"]}]],{y,grid},{x,grid}];
 indicator=g["step"] csum[Map[#["roundoffIndicator"]+128 eps g["n"] Max[Abs[#["filtered"]]]&,rs]];maxImaginary=Max[Map[#["maxImaginary"]&,rs]];
 If[!MatrixQ[image,NumberQ]||!NumberQ[indicator],fail["reconstruction unresolved"]];
 <|"image"->image,"grid"->grid,"filteredProjections"->Map[#["filtered"]&,rs],"detectors"->g["detectors"],"angles"->g["angles"],"angleSpan"->g["span"],"angleStep"->g["step"],"fullAngle"->same[g["span"],pi64],"detectorSpacing"->g["spacing"],"fftLength"->First[rs]["fftLength"],"filter"->filter,"padding"->padding,"maxImaginary"->maxImaginary,"roundoffIndicator"->indicator,"relativeResolved"->Map[TrueQ[Abs[#]>1024 indicator]&,image,{2}]|>],tag];
End[];EndPackage[];
