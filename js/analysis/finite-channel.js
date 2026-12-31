// Bounded exact joint ticks, numerical channel bounds, and extended Hamming (8,4).
import {finiteInformationMetrics} from './information-tail.js';
function int(x,lo,hi){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer domain');return x===0?0:x;}
function vec(x,n=null){if(!Array.isArray(x)||x.length<1||x.length>8||(n!==null&&x.length!==n))throw new RangeError('weight shape');return Array.from(x,v=>int(v,0,1000));}
function add(a){return a.reduce((s,v)=>s+v,0);}
function compensated(a){let s=0,c=0;for(const x of a){const y=x-c,t=s+y;c=(t-s)-y;s=t;}return s;}
function channel(W){if(!Array.isArray(W)||W.length<1||W.length>8)throw new RangeError('channel shape');const rows=Array.from(W,r=>vec(r)),n=rows[0].length,D=add(rows[0]);if(D<1||D>1000||rows.some(r=>r.length!==n||add(r)!==D))throw new RangeError('common channel row total 1..1000');return {rows,n,D};}
function evaluate(w,C){const p=vec(w,C.rows.length),P=add(p);if(P<1||P>1000)throw new RangeError('prior total 1..1000');const {rows,n,D}=C;
 const joint=p.map((v,i)=>rows[i].map(z=>v*z)),out=Array.from({length:n},(_,j)=>add(joint.map(r=>r[j]))),row=rows.map(r=>finiteInformationMetrics(r,out)),conditionalEntropy=compensated(row.map((r,i)=>p[i]*r.entropy/P)),outputEntropy=finiteInformationMetrics(out,out).entropy,inputEntropy=finiteInformationMetrics(p,p).entropy,mi=compensated(row.map((r,i)=>p[i]===0?0:p[i]*r.klDivergence/P));
 const ds=row.map(r=>r.klDivergence),rawUpper=ds.some(v=>v===null)?null:Math.max(...ds),roundoffCrossing=rawUpper!==null&&rawUpper<mi,upperBound=rawUpper===null?null:Math.max(mi,rawUpper);
 return {priorTicks:p,priorTotal:P,channelTotal:D,jointTicks:joint,jointTotal:P*D,outputTicks:out,inputEntropy,outputEntropy,conditionalEntropy,mutualInformation:mi,rowDivergences:ds,lowerBound:mi,upperBound,dualGap:upperBound===null?null:upperBound-mi,roundoffCrossing};
}
export function finiteChannelInformation(prior,channelWeights){return evaluate(prior,channel(channelWeights));}
export function binaryChannelCapacityGrid(channelWeights,grid=1000){const C=channel(channelWeights);if(C.rows.length!==2)throw new RangeError('binary input required');grid=int(grid,2,1000);
 let lower=-1,upper=Infinity,lowerPriorTicks=null,upperPriorTicks=null,roundoffCrossing=false;
 for(let k=0;k<=grid;k++){const prior=[grid-k,k],r=evaluate(prior,C);if(r.lowerBound>lower){lower=r.lowerBound;lowerPriorTicks=prior;}if(r.upperBound!==null&&r.upperBound<upper){upper=r.upperBound;upperPriorTicks=prior;}roundoffCrossing||=r.roundoffCrossing;}
 roundoffCrossing||=upper<lower;upper=Math.max(upper,lower);return {grid,examined:grid+1,lowerBound:lower,upperBound:upper,dualGap:upper-lower,lowerPriorTicks,upperPriorTicks,roundoffCrossing};
}
function bit(x,i){return (x>>i)&1;}
function parity(x){let v=0;for(let i=0;i<8;i++)v^=bit(x,i);return v;}
function syndrome(x){let s=0;for(let i=1;i<=7;i++)if(bit(x,i-1))s^=i;return s;}
export function secdedEncode(data){data=int(data,0,15);let x=0;[3,5,6,7].forEach((p,i)=>x|=bit(data,i)<<(p-1));const s=syndrome(x);for(const p of [1,2,4])if(s&p)x|=1<<(p-1);return x|(parity(x)<<7);}
export function secdedDecode(word){word=int(word,0,255);const s=syndrome(word),p=parity(word);let corrected=word,correctedPosition=null,status='clean';
 if(s!==0&&p===0)return {status:'detectedDouble',syndrome:s,overallParity:p,corrected:null,correctedPosition:null,data:null};
 if(p===1){correctedPosition=s===0?8:s;corrected=word^(1<<(correctedPosition-1));status='correctedSingle';}
 const data=[3,5,6,7].reduce((d,j,i)=>d|(bit(corrected,j-1)<<i),0);return {status,syndrome:s,overallParity:p,corrected,correctedPosition,data};
}
