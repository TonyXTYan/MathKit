// A deliberately small controlled English language for finite integer models.
// No eval, code execution, unrestricted arithmetic or implicit domains.
const operators = new Set(['and','or','implies']);
const variables = new Set(['x','y','z','w']);
const comparisons = {eq:['equals'],lt:['is','less','than'],le:['is','at','most']};
const symbol = {eq:'=',lt:'<',le:'≤',and:'∧',or:'∨',implies:'→'};
function fail(message) { throw new RangeError(message); }
function tokens(source) {
  if (typeof source !== 'string' || source.length > 2048 || /[^\x09\x0a\x0d\x20-\x7e]/.test(source)) fail('Use at most 2048 ASCII characters of controlled English');
  const result = source.replace(/[(){},:]/g, ' $& ').trim().split(/\s+/);
  if (result.length > 256) fail('Statement exceeds 256 tokens');
  return result;
}
function parse(source) {
  const ts=tokens(source); let i=0;
  function next(){if(i===ts.length) fail('Unexpected end of statement');return ts[i++];}
  function expect(t){if(next()!==t)fail('Expected '+t);}
  function integer(t){if(!/^(0|-?[1-9][0-9]{0,5})$/.test(t))fail('Expected canonical integer in [-999999,999999]');return Number(t);}
  function term(scope){const t=next();if(variables.has(t)){if(!scope.includes(t))fail('Unbound variable '+t);return ['var',t];}return ['int',integer(t)];}
  function formula(scope,depth) {
    if(depth>12)fail('Formula exceeds nesting bound');
    const t=ts[i];
    if(t==='for'||t==='there'){
      const tag=t==='for'?'all':'any';expect(t);expect(t==='for'?'every':'exists');
      const v=next();if(!variables.has(v)||scope.includes(v))fail('Use a fresh variable x, y, z or w');
      expect('in');expect('{');const d=[];
      if(ts[i]!=='}') {for(;;){const n=integer(next());if(d.length>=8||d.includes(n))fail('Domain needs at most eight distinct integers');d.push(n);if(ts[i]!==',')break;expect(',');}}
      expect('}');expect(':');return [tag,v,d,formula([...scope,v],depth+1)];
    }
    if(t==='not'){expect('not');expect('(');const child=formula(scope,depth+1);expect(')');return ['not',child];}
    if(t==='('){expect('(');const a=formula(scope,depth+1),op=next();if(!operators.has(op))fail('Expected and, or or implies');const b=formula(scope,depth+1);expect(')');return [op,a,b];}
    const a=term(scope);let op;
    if(ts[i]==='equals'){expect('equals');op='eq';}
    else {expect('is');if(ts[i]==='less'){expect('less');expect('than');op='lt';}else {expect('at');expect('most');op='le';}}
    return [op,a,term(scope)];
  }
  const ast=formula([],0);if(i!==ts.length)fail('Unexpected trailing text; parenthesise binary connectives');
  function cost(a){switch(a[0]){case'all':case'any':return 1+a[2].length*cost(a[3]);case'not':return 1+cost(a[1]);case'and':case'or':case'implies':return 1+cost(a[1])+cost(a[2]);default:return 1;}}
  if(cost(ast)>8192)fail('Finite evaluation exceeds 8192 nodes');
  return ast;
}
function render(ast,mode) {
  const term=t=>t[0]==='int'?(mode==='lean'?'('+t[1]+' : Int)':String(t[1])):mode==='lean'?'v_'+t[1]:t[1];
  const [op,a,b,c]=ast;
  if(op==='all'||op==='any'){
    const d='{'+b.join(', ')+'}';
    if(mode==='english')return (op==='all'?'for every ':'there exists ')+a+' in '+d+': '+render(c,mode);
    if(mode==='lean')return '((['+b.map(n=>'('+n+' : Int)').join(', ')+'] : List Int).'+(op==='all'?'all':'any')+' (fun v_'+a+' => '+render(c,mode)+'))';
    return (op==='all'?'∀ ':'∃ ')+a+' ∈ '+d+', ('+render(c,mode)+')';
  }
  if(op==='not')return mode==='english'?'not ('+render(a,mode)+')':mode==='lean'?'(!'+render(a,mode)+')':'¬('+render(a,mode)+')';
  if(operators.has(op)){
    const x=render(a,mode),y=render(b,mode);
    if(mode==='lean')return op==='implies'?'((!'+x+') || '+y+')':'('+x+(op==='and'?' && ':' || ')+y+')';
    const scoped=(child,text)=>mode==='notation'&&['all','any'].includes(child[0])?'('+text+')':text;
    return '('+scoped(a,x)+' '+(mode==='english'?op:symbol[op])+' '+scoped(b,y)+')';
  }
  return mode==='lean'?'(decide ('+term(a)+' '+symbol[op]+' '+term(b)+'))':term(a)+' '+(mode==='english'?comparisons[op].join(' '):symbol[op])+' '+term(b);
}
function evaluate(ast,env={}) {
  const [op,a,b,c]=ast;
  if(op==='all'||op==='any'){
    const cases=b.map(value=>({value,proof:evaluate(c,{...env,[a]:value})}));
    return {truth:op==='all'?cases.every(x=>x.proof.truth):cases.some(x=>x.proof.truth),variable:a,cases};
  }
  if(op==='not'){const child=evaluate(a,env);return {truth:!child.truth,children:[child]};}
  if(operators.has(op)){
    const left=evaluate(a,env),right=evaluate(b,env),x=left.truth,y=right.truth;
    return {truth:op==='and'?x&&y:op==='or'?x||y:!x||y,children:[left,right]};
  }
  const val=t=>t[0]==='int'?t[1]:env[t[1]],x=val(a),y=val(b);
  return {truth:op==='eq'?x===y:op==='lt'?x<y:x<=y,operands:[x,y]};
}
export function analyseFiniteStatement(source){
  const ast=parse(source);
  return {ast,english:render(ast,'english'),notation:render(ast,'notation'),lean:render(ast,'lean'),certificate:evaluate(ast),evidence:'exact finite model only'};
}
// Accept only a JSON-like plain certificate; strict structural comparison is order-independent for object keys.
function same(a,b) {
  if(a===b)return true;
  if(a===null||b===null||typeof a!=='object'||typeof b!=='object'||Array.isArray(a)!==Array.isArray(b))return false;
  const proto=Object.getPrototypeOf(b);
  if(Array.isArray(a)?proto!==Array.prototype:proto!==Object.prototype&&proto!==null)return false;
  if(Array.isArray(a)&&a.length!==b.length)return false;
  const ka=Object.keys(a),kb=Object.keys(b);
  return ka.length===kb.length&&ka.every(k=>Object.hasOwn(b,k)&&same(a[k],b[k]));
}
export function checkFiniteCertificate(source,certificate){return same(analyseFiniteStatement(source).certificate,certificate);}
