import {readFileSync} from 'node:fs';
import {performance} from 'node:perf_hooks';
import {parseDigitModel,normalizeDigitPixels,digitForward} from '../js/probability/digits.js';
const m=parseDigitModel(readFileSync(process.argv[2],'utf8'));
const data=readFileSync(0,'utf8').trim().split(/\r?\n/).map(r=>{const a=r.split(',');if(a.length!==65||!a.every(t=>/^[0-9]{1,2}$/.test(t)))throw Error('invalid row');const v=a.map(Number);if(v[64]>9)throw Error('label');return [normalizeDigitPixels(v.slice(0,64)),v[64]];});
function run(){return data.map(([x,y])=>{const f=digitForward(m,x);return [f.prediction,-f.logProbabilities[y],...f.probabilities];});}
let result;
if(process.argv.includes('--bench')){const baseline=run(),times=[];for(let i=0;i<3;i++){const t=performance.now();result=run();times.push(performance.now()-t);if(JSON.stringify(result)!==JSON.stringify(baseline))throw Error('replay mismatch');}times.sort((a,b)=>a-b);console.error('median_ms='+times[1]);}else result=run();
process.stdout.write(result.map(a=>a.join('\t')).join('\n')+'\n');
