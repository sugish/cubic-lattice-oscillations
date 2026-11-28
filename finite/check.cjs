// Run with Node.js 18 or later.  No packages are required.
'use strict';
const assert = require('node:assert/strict');

// F4 = F2[A]/(A^2+A+1), with bit encodings 0,1,A,A+1.
const mul = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
const bar = [0,1,3,2];
function hermitian(x,y) {
  return x.reduce((sum,v,i) => sum ^ mul[bar[v]][y[i]],0);
}
function identity(n,a=1) {
  return Array.from({length:n}, (_,i) => Array.from({length:n},(_,j) => i===j?a:0));
}
function unitary(n) {
  const vectors = Array.from({length:4**n},(_,t) =>
    Array.from({length:n},(_,i) => (t>>(2*i))&3)).filter(v=>hermitian(v,v)===1);
  const result=[];
  function extend(columns) {
    if(columns.length===n) {
      result.push(columns[0].map((_,i) => columns.map(c => c[i])));
      return;
    }
    for(const v of vectors) if(columns.every(c=>hermitian(c,v)===0)) extend([...columns,v]);
  }
  extend([]);
  return result;
}
function nullity(matrix) {
  const a=matrix.map(row=>[...row]);
  let rank=0;
  for(let j=0;j<a.length;j++) {
    const pivot=a.findIndex((row,i)=>i>=rank && row[j]!==0);
    if(pivot<0) continue;
    [a[pivot],a[rank]]=[a[rank],a[pivot]];
    const inverse=bar[a[rank][j]];
    for(let k=j;k<a.length;k++) a[rank][k]=mul[a[rank][k]][inverse];
    for(let i=rank+1;i<a.length;i++) {
      const c=a[i][j];
      for(let k=j;k<a.length;k++) a[i][k] ^= mul[c][a[rank][k]];
    }
    rank++;
  }
  return a.length-rank;
}
// The Gerardin unitary Weil character on g tensor h, in even characteristic.
function kernel(g,h) {
  const n=g.length*h.length;
  const a=Array.from({length:n},(_,i) => Array.from({length:n},(_,j) =>
    mul[g[Math.floor(i/h.length)][Math.floor(j/h.length)]][h[i%h.length][j%h.length]] ^ Number(i===j)));
  return (-1)**n * (-2)**nullity(a);
}

// Elements of Z[z]/(z^2+z+1) are represented by [a,b] for a+b*z.
const z=[[1,0],[0,1],[-1,-1]];
const add=([a,b],[c,d])=>[a+c,b+d];
const scale=([a,b],c)=>[a*c,b*c];
const conjugate=([a,b])=>[a-b,-b];
const times=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
function divide([a,b],m) {
  assert.equal(Math.abs(a%m),0); assert.equal(Math.abs(b%m),0);
  return [a/m||0,b/m||0];
}
function project(kernels,sourceCharacter) {
  return kernels.map(row => divide(row.reduce((sum,value,j)=>
    add(sum,scale(conjugate(sourceCharacter[j]),value)),[0,0]),sourceCharacter.length));
}
function inner(f,h) {
  return divide(f.reduce((sum,value,j)=>add(sum,times(conjugate(value),h[j])),[0,0]),f.length);
}
function at(char,group,matrix) {
  const i=group.findIndex(g=>JSON.stringify(g)===JSON.stringify(matrix));
  assert.ok(i>=0); return char[i];
}
function gram(characters) {
  return characters.map(f=>characters.map(h=>inner(f,h)));
}
function coefficientGcd(character) {
  function gcd(a,b){return b===0?Math.abs(a):gcd(b,a%b);}
  return character.flat().reduce(gcd,0);
}
function valuation(n,p) {
  assert.ok(n>0); let v=0;
  while(n%p===0){n/=p; v++;}
  return v;
}
function record(characters,group,n,sourceOrder) {
  return characters.map(char=>{
    const d=at(char,group,identity(n))[0];
    return {dimension:d,centralScalarA:at(char,group,identity(n,2)),
      characterContent:coefficientGcd(char),normalizedDegreeV2V3:[valuation(d,2),valuation(d,3)],
      numeratorAtIdentity:sourceOrder*d, rawNumeratorV2V3:[valuation(sourceOrder*d,2),valuation(sourceOrder*d,3)]};
  });
}
const groups=[unitary(1),unitary(2),unitary(3)];
assert.deepEqual(groups.map(g=>g.length),[3,18,648]);
const [u1,u2,u3]=groups;
const source=[0,1,2].map(e=>u1.map(g=>z[(e*[1,2,3].indexOf(g[0][0]))%3]));
const firstKernels=u2.map(h=>u1.map(g=>kernel(g,h)));
const secondKernels=u3.map(h=>u2.map(g=>kernel(g,h)));
const first=source.map(char=>project(firstKernels,char));
const second=first.map(char=>project(secondKernels,char));
const degree1=record(first,u2,2,3), degree2=record(second,u3,3,18);
assert.deepEqual(degree1.map(r=>r.dimension),[2,1,1]);
assert.deepEqual(degree2.map(r=>r.dimension),[9,6,6]);
for(const [characters,diagonal] of [[first,[1,1,1]],[second,[2,1,1]]]) {
  assert.deepEqual(gram(characters),diagonal.map((d,i)=>diagonal.map((_,j)=>[i===j?d:0,0])));
}
for(const list of [first,second]) for(let i=0;i<list[1].length;i++) {
  assert.deepEqual(list[1][i],conjugate(list[2][i]).map(x=>x||0));
}
// The centre embeds in both tensor factors with the same scalar action.
for(const [list,group,n] of [[first,u2,2],[second,u3,3]]) for(let j=0;j<3;j++) {
  const d=at(list[j],group,identity(n))[0];
  assert.deepEqual(at(list[j],group,identity(n,2)),scale(z[j],d));
}
function fixedSpaceWeights(char,group) {
  const n=group[0].length;
  const sums=Array.from({length:n+1},()=>[0,0]);
  for(let i=0;i<group.length;i++) {
    const dim=nullity(group[i].map((row,j)=>row.map((v,k)=>v^Number(j===k))));
    sums[dim]=add(sums[dim],conjugate(char[i]));
  }
  return sums;
}
const rankTwoWeights=first.map(char=>fixedSpaceWeights(char,u2));
assert.deepEqual(rankTwoWeights,[[[2,0],[-4,0],[2,0]],[[4,0],[-5,0],[1,0]],[[4,0],[-5,0],[1,0]]]);
function differenceWitness(char,group) {
  const i=char.findIndex(([a,b])=>Math.abs(b)===1);
  assert.ok(i>=0);
  return {matrix:group[i],trace:char[i],conjugateTrace:conjugate(char[i])};
}
const witnesses=[[first,u2],[second,u3]].map(([chars,group])=>differenceWitness(chars[1],group));
const rankThreeWeights=second.map(char=>fixedSpaceWeights(char,u3));
assert.deepEqual(rankThreeWeights,[[[288,0],[270,0],[81,0],[9,0]],
  [[-24,0],[0,0],[18,0],[6,0]],[[-24,0],[0,0],[18,0],[6,0]]]);
const reverseKernel=u2.map((_,j)=>secondKernels.map(row=>row[j]));
assert.deepEqual(project(reverseKernel,second[1]),first[1]);
const reverseFirst=u1.map((_,j)=>firstKernels.map(row=>row[j]));
assert.deepEqual(project(reverseFirst,first[1]),source[1]);
const id4Kernel=u3.map(g=>kernel(g,identity(4)));
const thirdAtIdentity=second.map(char=>project([id4Kernel],char)[0]);
assert.deepEqual(thirdAtIdentity,[[96,0],[45,0],[45,0]]);
function diagonal(entries) {
  return entries.map((v,i)=>entries.map((_,j)=>i===j?v:0));
}
const thirdProbeMatrices=[[[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,2,0]],
  diagonal([1,1,1,1,2]),diagonal([1,1,1,2,2])];
const thirdProbes=thirdProbeMatrices.map(matrix=>{
  const rows=[u3.map(g=>kernel(g,matrix))];
  return {matrix,trace:project(rows,second[1])[0],conjugateTrace:project(rows,second[2])[0]};
});
assert.deepEqual(thirdProbes.map(entry=>entry.trace),[[0,1],[-35,25],[3,-7]]);
for(const e of thirdProbes) assert.deepEqual(e.conjugateTrace,conjugate(e.trace));
const norm=([a,b])=>a*a-a*b+b*b;
assert.deepEqual(thirdProbes.slice(1).map(probe=>norm(probe.trace)),[2725,79]);

// These are finite tests of the symbolic identities proved in README.md.
function vBig(n,p) {
  assert.ok(n>0n); let count=0;
  while(n%p===0n) {n/=p;count++;} return count;
}
for(let n=3;n<=100;n++) {
  const t=(-2n)**BigInt(n);
  const d2=(t-1n)*(t-4n)/18n;
  assert.equal(d2*18n,4n-5n*t+t*t);
  assert.equal(vBig(d2,2n),1);
  assert.equal(vBig(d2,3n),valuation(n,3)+valuation(n-2,3));
  if(n<4) continue;
  const sign=n%2===0?1n:-1n;
  const d3=sign*(t-1n)*(t+2n)**2n/108n;
  assert.equal(d3*648n,sign*(-24n+18n*t*t+6n*t**3n));
  assert.equal(vBig(d3,2n),0);
  assert.equal(vBig(d3,3n),valuation(n,3)+2*valuation(n-1,3));
}
console.log(JSON.stringify({groupOrders:groups.map(g=>g.length),characterOrder:['1','z','z^2'],
  firstLift:degree1,secondLift:degree2,firstGram:gram(first),secondGram:gram(second),
  rankTwoFixedSpaceSums:rankTwoWeights,rankThreeFixedSpaceSums:rankThreeWeights,witnesses,
  thirdAtIdentity,thirdProbes,valuationChecksThroughRank:100},null,2));
