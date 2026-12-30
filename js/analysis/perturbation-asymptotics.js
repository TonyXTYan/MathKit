// Exact bounded integer reference certificates for two distinct series.
const integer=(x,lo,hi)=>{if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;};
const D=256*8**5;
/** H=[[gap,eps],[eps,-gap]], eps²/gap²=i/8. Order is the highest power retained. */
export function avoidedCrossingCertificate(gap,i,order){
 gap=integer(gap,1,16);i=integer(i,0,8);order=integer(order,0,4);
 const coefficients=[256],terms=[];let c=256,sum=0,next=0;
 for(let j=0;j<=order+1;j++){
  if(j){const n=c*(3-2*j),d=2*j;if(n%d!==0)throw new Error('coefficient certificate');c=n/d;coefficients.push(c);}
  const term=c*i**j*8**(5-j)||0;
  if(j<=order){terms.push(term);sum+=term;}else next=term;
 }
 const lo=Math.min(sum,sum+next),hi=Math.max(sum,sum+next),radicand=(8+i)*(D*D/8),residual=sum*sum-radicand;
 if(lo<=0||lo*lo>radicand||hi*hi<radicand)throw new Error('square-root enclosure');
 return {coefficientDenominator:256,coefficients,denominator:D,terms,sum,next,lower:lo,upper:hi,residualNumerator:residual,residualDenominator:D*D,positiveLevelLower:gap*lo,positiveLevelUpper:gap*hi};
}
/** x * integral exp(-x*t)/(1+t) dt from 0 to infinity. n terms. */
export function laplaceEndpointCertificate(x,n){
 x=integer(x,1,32);n=integer(n,0,8);
 let den=1,sum=0,fact=1,sign=1;const rows=[[0,den,sum,fact,sign]];
 for(let j=0;j<n;j++){sum=x*(sum+sign*fact);den*=x;fact*=j+1;sign=-sign;rows.push([j+1,den,sum,fact,sign]);}
 const next=sign*fact,lo=Math.min(sum,sum+next),hi=Math.max(sum,sum+next);
 return {rows,denominator:den,sum,next,lower:lo,upper:hi,nextRatioNumerator:n+1,nextRatioDenominator:x};
}
