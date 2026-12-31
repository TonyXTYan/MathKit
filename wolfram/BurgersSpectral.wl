(* Source-only actual normalized radix2 Fourier–Galerkin Burgers. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"Radix2FFT.wl"}]];
BeginPackage["MathKit`BurgersSpectral`"];
SpectralBurgersRhs::usage="SpectralBurgersRhs[mean,positiveModes,N,nu] gives retained nonlinear flux, derivative and diagnostics.";
SpectralBurgersSolve::usage="SpectralBurgersSolve[mean,positiveModes,N,nu,dt,steps,recordEvery] performs bounded RK4 with practical stage refusal.";
Begin["`Private`"];
stored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
need[q_]:=If[!TrueQ[q],Throw[$Failed,"burgersSpectral"]];
integer[x_,a_,b_]:=(need[IntegerQ[x]&&a<=x<=b];x);
realnum[x_,a_,b_]:=Module[{v},need[MemberQ[{Integer,Rational,Real},Head[x]]&&TrueQ[stored[a]<=stored[x]<=stored[b]]];v=N[x,MachinePrecision];need[MachineNumberQ[v]&&Head[v]===Real&&TrueQ[stored[a]<=stored[v]<=stored[b]]&&TrueQ[stored[x]==0||stored[v]!=0]];v];
parameter[x_,a_,b_]:=Module[{v=realnum[x,a,b]},need[stored[v]==0||Abs[stored[v]]>=stored[1.*^-100]];v];
checked[mean0_,modes_,n0_,nu0_]:=Module[{mean=parameter[mean0,-64,64],nu=parameter[nu0,0,1],n=integer[n0,8,1024],k,cs},need[ListQ[modes]];k=integer[Length[modes],1,128];need[BitAnd[n,n-1]==0&&n>3 k];need[AllTrue[modes,ListQ[#]&&Length[#]==2&]];cs=Map[parameter[#,-16,16]&,modes,{2}];<|"mean"->mean,"c"->cs,"n"->n,"nu"->nu,"K"->k|>];
maxabs[v_]:=Max[0,Sequence@@(Abs[stored[#]]& /@ v)];
coeff[c_,k_]:=Which[k==0||Abs[k]>Length[c],{0,0},k>0,stored /@ c[[k]],True,{stored[c[[-k,1]]],-stored[c[[-k,2]]]}];
inverse[c_,n_]:=Module[{s=maxabs[Flatten[c]],b,t,x,y},If[s==0,Return[{ConstantArray[0.,n],ConstantArray[0.,n],0,0.}]];b=ConstantArray[{0.,0.},n];Do[{x,y}=stored /@ c[[k]];b[[k+1]]=N[{x,y}/s];b[[n-k+1]]=N[{x,-y}/s],{k,Length[c]}];t=MathKit`Radix2FFT`Radix2FFT[b,True];need[ListQ[t]];{N[s(stored /@ t[[All,1]])],t[[All,1]],s,N[s maxabs[t[[All,2]]]]}];
direct[c_,k_]:=Module[{m=Length[c],terms,q,a,b,x,y},terms=Table[q=k-p;If[p==0||q==0||Abs[q]>m,{0,0},{a,b}=coeff[c,p];{x,y}=coeff[c,q];{a x-b y,a y+b x}],{p,-m,m}];N[Total[terms]]];
flux[c_,normal_,scale_,n_]:=Module[{F,conv={},count=0,threshold=stored[1.*^-8*2*Length[c]],x,y,r,a,b,needA,needB,ex},If[scale==0,Return[{ConstantArray[{0.,0.},Length[c]],0}]];F=MathKit`Radix2FFT`Radix2FFT[N[{stored[#]^2,0}& /@ normal],False];need[ListQ[F]];
 Do[{x,y}=stored /@ F[[k+1]];r=stored /@ F[[n-k+1]];a=(x+r[[1]])/2;b=(y-r[[2]])/2;needA=Abs[a]<=threshold;needB=Abs[b]<=threshold;ex=If[needA||needB,direct[c,k],{0.,0.}];count+=Boole[needA]+Boole[needB];AppendTo[conv,{If[needA,ex[[1]],N[a scale^2]],If[needB,ex[[2]],N[b scale^2]]}],{k,Length[c]}];{conv,count}];
energy[c_,nu_]:=Module[{e,d,tail,rows,k=Length[c],er,dr,tr},rows=Total[#^2]& /@ Map[stored,c,{2}];e=Total[rows];d=2 stored[nu] Total[Table[i^2 rows[[i]],{i,k}]];tail=Total[Drop[rows,Quotient[2 k,3]]];er=N[e];dr=N[d];tr=If[e==0,0.,N[tail/e]];<|"fluctuationEnergy"->er,"dissipation"->dr,"tailFraction"->tr,"energyUnderflow"->TrueQ[(e>0&&stored[er]==0)||(d>0&&stored[dr]==0)||(tail>0&&stored[tr]==0)]|>];
state[mean_,c_,n_,nu_]:=Module[{fluct,normal,scale,imag,conv,count,der,E,actual,x,y,a,b,m=stored[mean],v=stored[nu]},
 {fluct,normal,scale,imag}=inverse[c,n];{conv,count}=flux[c,normal,scale,n];
 der=Table[{x,y}=stored /@ c[[k]];{a,b}=stored /@ conv[[k]];N[{k m y+k b/2-v k^2 x,-k m x-k a/2-v k^2 y}],{k,Length[c]}];E=energy[c,nu];actual=N[2 Total[Flatten[Map[stored,c,{2}] Map[stored,der,{2}]]]];Join[E,<|"fftCalls"->If[scale==0,0,2],"derivative"->der,"convolution"->conv,"directComponents"->count,"fluctuation"->fluct,"imaginaryResidual"->imag,"peakFluctuation"->N[maxabs[fluct]],"energyDerivative"->actual,"energyBalanceResidual"->N[stored[actual]+stored[E["dissipation"]]]|>]];
SpectralBurgersRhs[mean_,modes_,n_,nu_:0]:=Catch[Module[{z=checked[mean,modes,n,nu]},state[z["mean"],z["c"],z["n"],z["nu"]]],"burgersSpectral"];
allowed[c_,z_,dt_,s_]:=maxabs[Flatten[c]]<=16&&stored[s["peakFluctuation"]]<=128&&stored[dt] z["K"](Abs[stored[z["mean"]]]+stored[s["peakFluctuation"]])<=1/4&&stored[dt] stored[z["nu"]] z["K"]^2<=1/2;
add[c_,d_,h_]:=N[Map[stored,c,{2}]+stored[h] Map[stored,d,{2}]];
finalStep[c_,a_,b_,d_,e_,dt_]:=N[Map[stored,c,{2}]+stored[dt/6](Map[stored,a,{2}]+Map[stored,e,{2}])+stored[dt/3](Map[stored,b,{2}]+Map[stored,d,{2}])];
samples[mean_,fluct_]:=Module[{v=N[stored[mean]+(stored /@ fluct)],s=maxabs[fluct]},<|"values"->v,"sampleVisibility"->If[s==0,0.,N[maxabs[(stored /@ v)-stored[mean]-(stored /@ fluct)]/s]]|>];
frame[k_,c_,s_,dt_]:=Join[<|"step"->k,"time"->N[k stored[dt]],"modes"->c|>,KeyTake[s,{"fluctuationEnergy","dissipation","tailFraction","energyUnderflow","energyBalanceResidual","peakFluctuation"}]];
SpectralBurgersSolve[mean0_,modes_,n0_,nu0_,dt0_,steps0_,record0_:1]:=Catch[Module[{z=checked[mean0,modes,n0,nu0],dt=realnum[dt0,1.*^-12,.1],steps=integer[steps0,0,512],record=integer[record0,1,512],mean,c,n,nu,s,accepted=0,reason=Null,frames,transforms,count,a,bc,b,dc,d,ec,e,nxt,q},
 {mean,c,n,nu}=Lookup[z,{"mean","c","n","nu"}];s=state[mean,c,n,nu];frames={frame[0,c,s,dt]};transforms=s["fftCalls"];count=s["directComponents"];
 Do[If[!TrueQ[allowed[c,z,dt,s]],reason="practical step/scale limit";Break[]];a=s["derivative"];bc=add[c,a,dt/2];b=state[mean,bc,n,nu];transforms+=b["fftCalls"];count+=b["directComponents"];If[!TrueQ[allowed[bc,z,dt,b]],reason="practical stage limit";Break[]];
 dc=add[c,b["derivative"],dt/2];d=state[mean,dc,n,nu];transforms+=d["fftCalls"];count+=d["directComponents"];If[!TrueQ[allowed[dc,z,dt,d]],reason="practical stage limit";Break[]];
 ec=add[c,d["derivative"],dt];e=state[mean,ec,n,nu];transforms+=e["fftCalls"];count+=e["directComponents"];If[!TrueQ[allowed[ec,z,dt,e]],reason="practical stage limit";Break[]];
 nxt=finalStep[c,a,b["derivative"],d["derivative"],e["derivative"],dt];q=state[mean,nxt,n,nu];transforms+=q["fftCalls"];count+=q["directComponents"];If[!TrueQ[allowed[nxt,z,dt,q]],reason="practical final stage limit";Break[]];
 c=nxt;s=q;accepted=i;If[Mod[accepted,record]==0||accepted==steps,AppendTo[frames,frame[accepted,c,s,dt]]],{i,steps}];
 If[Last[frames]["step"]!=accepted,AppendTo[frames,frame[accepted,c,s,dt]]];Join[s,samples[mean,s["fluctuation"]],<|"resolved"->(accepted==steps),"reason"->reason,"acceptedSteps"->accepted,"time"->N[accepted stored[dt]],"mean"->mean,"modes"->c,"frames"->frames,"fftCalls"->transforms,"directComponentsTotal"->count|>]],"burgersSpectral"];
End[];EndPackage[];
