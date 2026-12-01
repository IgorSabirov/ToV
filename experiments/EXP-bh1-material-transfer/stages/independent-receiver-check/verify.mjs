// Node.js ES module. The simulator has no input from the original repository or run.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';

const masks = [1, 2, 4, 8];
const FULL = 256;
const half = FULL / 2;
const blank = () => Array(4).fill(null);
const word = (ports) => ports.reduce((sum, x, i) => sum + (x === null ? 0 : masks[i]), 0);
const value = (site) => word(site.ports);
const clone = (x) => structuredClone(x);
const point = (label, y) => ({ label, y });
const site = () => ({ ports: blank(), points: [] });
function marked(ring, label) {
  const matches = ring.filter(v => v.points.some(p => p.label === label));
  assert.equal(matches.length, 1);
  return matches[0];
}
function remap(points, f) {
  return points.map(({label,y}) => {
    const next = f(y);
    assert.ok(Number.isInteger(next) && next >= 0 && next < FULL);
    return point(label,next);
  });
}
function split(v,leftMask) {
  const l=site(), r=site();
  for (let i=0; i<4; ++i) (leftMask === masks[i] ? l : r).ports[i] = v.ports[i];
  l.points = remap(v.points.filter(p=>p.y<half), y=>2*y);
  r.points = remap(v.points.filter(p=>p.y>=half), y=>2*(y-half));
  return [l,r];
}
function fuse(l,r) {
  const v=site();
  v.points = [...remap(l.points,y=>y/2), ...remap(r.points,y=>(FULL+y)/2)];
  v.ports = l.ports.map((x,i) => {
    assert.ok(x===null || r.ports[i]===null);
    return x ?? r.ports[i];
  });
  return v;
}
const pair = (a,b) => (a===1 && b===2) || (a===8 && b===4);
function interaction(ring) {
  // The elementary replacements are simultaneous; first place the arbitrary cut outside a pair.
  let aligned=ring;
  if (ring.length>1 && pair(value(ring.at(-1)),value(ring[0]))) {
    aligned=[ring.at(-1), ...ring.slice(0,-1)];
  }
  const result=[];
  for (let i=0; i<aligned.length; ++i) {
    const v=aligned[i];
    const w=value(v);
    if (i+1<aligned.length && pair(w,value(aligned[i+1]))) result.push(fuse(v,aligned[++i]));
    else if (w===3 || w===12) result.push(...split(v,w===3 ? 1 : 8));
    else result.push(clone(v));
  }
  return result;
}
function transport(ring, backwards=false) {
  const n=ring.length;
  const seams=Array.from({length:n},site);
  // Push each occupied port away from its current site. Material marks travel by their own coordinates.
  ring.forEach((v,j)=>{
    const prev=(j+n-1)%n;
    v.ports.forEach((x,k)=>{
      if (x===null) return;
      const useRight = (k%2===1) !== backwards;
      const dst=seams[useRight ? j : prev];
      assert.equal(dst.ports[k],null);
      dst.ports[k]=x;
    });
    for (const p of v.points) {
      const left=p.y<half;
      seams[left ? prev : j].points.push(point(p.label,left ? p.y+half : p.y-half));
    }
  });
  return seams;
}
function cycleLookup(cycles,w) {
  for (const cycle of cycles) {
    const j=cycle.indexOf(w);
    if (j!==-1) return cycle[(j+1)%cycle.length];
  }
  return w;
}
function scatter(ring) {
  let state=clone(ring);
  // Cyclic permutations of local words for a doubly occupied matter neighbour.
  for (const [offset,cycles] of [[-1,[[2,1,9,6],[10,5,13,14]]],
                                  [1,[[1,2,6,9],[5,10,14,13]]]]) {
    const before=state;
    state=before.map((v,j)=>{
      const neighbour=before[(j+offset+before.length)%before.length];
      if (!(neighbour.ports[0]!==null && neighbour.ports[1]!==null)) return clone(v);
      const newWord=cycleLookup(cycles,value(v));
      const out=clone(v);
      masks.forEach((mask,i)=>{
        if (v.ports[i]!==null && !(newWord&mask)) {
          // The experiment does not assign identities across unresolved ADD conversions.
          assert.ok(!v.ports[i].startsWith("id-"),'Unresolved tracer conversion');
        }
        out.ports[i]=(newWord&mask) ? (v.ports[i] ?? "ADD emission") : null;
      });
      return out;
    });
  }
  return state;
}
function reversePorts(ring) {
  return ring.map(v=>({ports:[...v.ports].reverse(),points:clone(v.points)}));
}
function prepare(n,aux,tags,rotation=0) {
  const ring=Array.from({length:n},site);
  ring[0].ports[0]="a1(A)";
  ring[1].ports[1]="b1(B)";
  ring.at(-1).ports[2]=tags.source;
  ring.at(-1).ports[3]="b2(C)";
  if(aux) ring[3].ports[0]=tags.aux;
  ring.at(-1).points=[point('central',128),point('reader',224)];
  if(n>=5) ring[3].points=[point('receiver',32)];
  return [...ring.slice(rotation),...ring.slice(0,rotation)];
}
class SingleArrival {
  // Data-sector specification: six empty cells and a backstop; at most one admission in these runs.
  // The ready/witness outputs have no effect on the first datum and are outside the comparison.
  constructor(){this.incoming=Array(6).fill(null);this.stored=null;}
  advance(){
    if(this.incoming[5]!==null) { assert.equal(this.stored,null); this.stored=this.incoming[5]; }
    this.incoming=[null,...this.incoming.slice(0,5)];
  }
  read(site,connected=true){
    if(connected && site.ports[3]!==null) {
      [site.ports[0],this.incoming[0]]=[this.incoming[0],site.ports[0]];
    }
    const atMouth=this.incoming[0];
    this.advance();
    return {atMouth,atNext:this.incoming[1]};
  }
}
function unfold(n,mode,tags,rotation,override={}) {
  const cfg={aux:mode!=='no_auxiliary', src:mode!=='source_off', c:mode!=='reader_off',
             e:mode!=='a1_M_off', D:mode!=='D_off', inlet:mode!=='inlet_off',...override};
  let x=prepare(n,cfg.aux,tags,rotation);
  const box=new SingleArrival();
  const history=[];
  let endK,sourceInK;
  for(let pass=1;pass<=2;pass++){
    let mid=interaction(x);
    const s=marked(mid,'central'), m=marked(mid,'reader');
    if(pass===2) {
      assert.equal(value(s),4); assert.equal(value(m),3);
      if(!cfg.src) s.ports[2]=null;
      if(!cfg.c) m.ports[1]=null;
      if(!cfg.e) m.ports[0]=null;
    }
    const before=value(marked(mid,'receiver'));
    if(cfg.D) mid=scatter(mid);
    const u=marked(mid,'receiver'), after=value(u);
    const {atMouth,atNext}=box.read(u,cfg.inlet);
    history.push({U_before:before,U_after_D:after,O0:Number(atMouth!==null),O1:Number(atNext!==null)});
    if(atMouth!==null) assert.equal(atMouth,tags.aux);
    if(atNext!==null) assert.equal(atNext,tags.aux);
    x=transport(mid);
    endK=value(marked(x,'central'));
    sourceInK=marked(x,'central').ports[2];
    if(pass===1) {assert.equal(endK,12); assert.equal(atMouth,null);}
  }
  for(let t=0;t<5;t++) box.advance();
  assert.equal(sourceInK,cfg.src ? tags.source : null);
  const captured=cfg.aux && cfg.e && cfg.c && cfg.D && cfg.inlet;
  assert.equal(box.stored,captured ? tags.aux : null);
  return {cuts:history,word_K:endK,last_stored:Number(box.stored!==null)};
}
function baseline(n,rotation,tags) {
  const first=transport(interaction(prepare(n,false,tags,rotation)));
  assert.equal(value(marked(first,'central')),12);
  const mid=interaction(first);
  const readings=[];
  for(const c of [0,1])for(const d of [0,1]){
    const x=clone(mid);
    const s=marked(x,'central'),m=marked(x,'reader');
    assert.equal(value(s),4);assert.equal(value(m),3);
    if(!c) m.ports[1]=null;
    if(!d) s.ports[2]=null;
    const measured = state=>value(marked(state,'reader'));
    const q=transport(x);
    assert.equal(marked(q,'central').ports[2],d ? tags.source : null);
    readings.push([measured(q),measured(transport(scatter(x))),
                   measured(transport(x,true)),measured(transport(reversePorts(x)))]);
  }
  return readings;
}
function endpointCounterexample() {
  let identical=0, distinguished=0;
  for(const enabled of [false,true])for(const d of [false,true])for(const a of [false,true]){
    // Relative to the tag-blind model, a pre-exchange of two occupied input slots changes nothing observable.
    const src=d ? 'id-s' : null, aux=a ? 'id-a' : null;
    const out=(counterfeit)=>{
      let s=src,u=aux,o=null;
      if(counterfeit && enabled && s!==null && u!==null) [s,u]=[u,s];
      if(enabled) [s,o]=[o,s];
      return [s,u,o];
    };
    const reference=out(false), swapped=out(true);
    assert.deepEqual(reference.map(v=>v!==null),swapped.map(v=>v!==null));
    identical++;
    if(reference[2]!==swapped[2]) distinguished++;
  }
  return {occupancy_agreements:identical, different_output_origin:distinguished};
}
function tagPair(nonce){
  return Object.fromEntries(['source','aux'].map(role=>[role,'id-'+createHash('sha256')
    .update(nonce+role).digest('hex').slice(0,24)]));
}
const modes=['on','source_off','reader_off','a1_M_off','no_auxiliary','D_off','inlet_off'];
const [argument, challenge='BH1-independent']=process.argv.slice(2);
const baseBySize={}, auxResults={};
let nativeShots=0, receiverShots=0;
for(let n=3;n<=16;n++){
  for(let rot=0;rot<n;rot++) {
    for(const invert of [false,true]) {
      const ids=tagPair(challenge+'/'+n+'/'+rot);
      if(invert) [ids.source,ids.aux]=[ids.aux,ids.source];
      const shots=baseline(n,rot,ids);
      for(const [i,[direct,collision,inv,reversed]] of shots.entries()){
        const c=Math.floor(i/2),d=i%2;
        assert.deepEqual([direct,collision,inv,reversed],[1,1,2*c+4*d,4*c+2*d]);
      }
      if(baseBySize[n]) assert.deepEqual(shots,baseBySize[n]);
      baseBySize[n]=shots; nativeShots+=shots.length;
      if(n<5) continue;
      for(const mode of modes){
        const result=unfold(n,mode,ids,rot); receiverShots++;
        if(auxResults[mode]) assert.deepEqual(auxResults[mode],result);
        auxResults[mode]=result;
      }
    }
  }
}
const factorial=[];
for(let mask=0;mask<64;mask++){
  const cfg=Object.fromEntries(['src','aux','e','c','D','inlet'].map((name,i)=>[name,Boolean(mask&(1<<i))]));
  const result=unfold(5,'on',tagPair(challenge+'factor'+mask),0,cfg);
  const {U_after_D,O0,O1}=result.cuts[1];
  assert.equal(U_after_D,Number(cfg.aux)*(1+8*Number(cfg.c && cfg.e && cfg.D)));
  assert.equal(O0,Number(cfg.c && cfg.e && cfg.D && cfg.inlet && cfg.aux));
  assert.equal(O1,O0);
  assert.equal(result.word_K,8+4*Number(cfg.src));
  factorial.push({cfg,U_after_D,O1,word_K:result.word_K});
}
// Read the archived observations only after producing the complete independent measurements.
let matches=null;
if(argument && argument!=='-') {
  const original=JSON.parse(readFileSync(argument,'utf8'));
  for(const [n,rows] of Object.entries(baseBySize)){
    assert.deepEqual(rows,original.sizes[n].cuts.map(([q,d,_shell,i,r])=>[q,d,i,r]));
  }
  for(const mode of modes) assert.deepEqual(auxResults[mode],original.auxiliary_receiver[mode]);
  matches={native_four_preparation_tables:Object.keys(baseBySize).length,receiver_modes:modes.length};
}
console.log(JSON.stringify({nativeShots,receiverShots,baseBySize,auxResults,
  factorial_cases:factorial.length,factorial,counterexample:endpointCounterexample(),matches},null,2));
