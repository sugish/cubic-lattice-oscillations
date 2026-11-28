// Two successive norm-p representation correspondences on every decomposable
// Hermitian ideal lattice of ranks 1, 2, 3 over Q(sqrt(-23)). All embeddings,
// including nonprimitive ones, modulo source isometries. Run with Node.js.
"use strict";
const assert = require("node:assert/strict");
const classes = [0, 1, 2];
const norms = [1, 2, 2];
const bases = [[[1,0],[0,1]], [[2,0],[0,1]], [[2,0],[-1,1]]];
function tuples(n, min = 0) {
    if (!n) return [[]];
    return classes.filter(i => i >= min).flatMap(i => tuples(n-1,i).map(t => [i,...t]));
}
const lines = tuples(1), planes = tuples(2), spaces = tuples(3);
function shifted(type) {
    return type.map(i => (i+1)%3).sort().join("");
}
function choices(p, source, target) {
    const den = norms[source], volume = den * norms[target], limit = p * volume;
    const out = Array.from({length:p+1}, () => []);
    const vmax = Math.floor(Math.sqrt(4*limit/23));
    for (let v=-vmax; v<=vmax; v++) {
        const bnd = Math.floor(Math.sqrt(4*limit - 23*v*v));
        for (let u=Math.ceil((-v-bnd)/2); u<=Math.floor((-v+bnd)/2); u++) {
            const ok = bases[source].every(([a,b]) => {
                const x = u*a-6*v*b, y=u*b+v*a+v*b;
                if (x%den || y%den) return false;
                if (target===0) return true;
                return (x + (target===2 ? y : 0)) % (2*den) === 0;
            });
            if (!ok) continue;
            const energy = (u*u+u*v+6*v*v)/volume;
            assert.ok(Number.isInteger(energy));
            out[energy].push([u,v]);
        }
    }
    return out;
}
function countFrames(xlist, ylist, space) {
    const [s,t,u]=space.map(i=>2/norms[i]);
    let count=0;
    for (const [a,b,c,d,e,f] of xlist) {
        const A=s*(a+b), B=6*s*b, C=t*(c+d), D=6*t*d, E=u*(e+f), F=6*u*f;
        const G=-s*b, H=s*a, I=-t*d, J=t*c, K=-u*f, L=u*e;
        for (const y of ylist) {
            if (A*y[0]+B*y[1]+C*y[2]+D*y[3]+E*y[4]+F*y[5]) continue;
            if (!(G*y[0]+H*y[1]+I*y[2]+J*y[3]+K*y[4]+L*y[5])) count++;
        }
    }
    return count;
}
function equivariant(matrix, targets, sources) {
    const shift = ts => ts.map(t => ts.findIndex(v => v.join("") === shifted(t)));
    const row = shift(targets), col = shift(sources);
    targets.forEach((t,i) => sources.forEach((s,j) => {
        assert.equal(matrix[row[i]][col[j]], matrix[i][j]);
    }));
}
function compute(p) {
    const maps = classes.map(i => classes.map(j => choices(p,i,j)));
    const first = planes.map(([a,b])=>classes.map(j=>{
        let count=0;
        for(let k=0;k<=p;k++) count+=maps[j][a][k].length*maps[j][b][p-k].length;
        assert.equal(count%2,0);
        return count/2;
    }));
    const second = spaces.map(space=>{
        const lists=classes.map(j=>{
            const [xs,ys,zs]=space.map(i=>maps[j][i]);
            const list=[];
            for(let a=0;a<=p;a++) for(let b=0;a+b<=p;b++)
                for(const x of xs[a]) for(const y of ys[b]) for(const z of zs[p-a-b])
                    list.push([...x,...y,...z]);
            return list;
        });
        return planes.map(([a,b])=>{
            const n=countFrames(lists[a],lists[b],space);
            const aut=a===b ? 8 : 4;
            assert.equal(n%aut,0);
            return n/aut;
        });
    });
    const composite=second.map(row=>classes.map(j=>row.reduce((v,n,i)=>v+n*first[i][j],0)));
    equivariant(first,planes,lines);
    equivariant(second,spaces,planes);
    equivariant(composite,spaces,lines);
    const qs=[0,1,2].map(j=>spaces.findIndex(t=>t.every(c=>c===j)));
    const homogeneous=qs.map(i=>composite[i]);
    assert.equal(homogeneous[0][1],homogeneous[0][2]);
    const varyingEigenvalue=homogeneous[0][0]-homogeneous[0][1];
    const traceImage=composite.map(r=>2*r[0]-r[1]-r[2]);
    assert.equal(traceImage[spaces.findIndex(t=>String(t)==="0,1,2")],0);
    return {scale:p,first,second,composite,traceImage,homogeneous,varyingEigenvalue};
}
const scales=process.argv.length>2 ? process.argv.slice(2).map(Number) : [1,5,13,59];
for(const p of scales) assert.ok(Number.isSafeInteger(p) && p>0 && p<=150);
console.log(JSON.stringify({lines,planes,spaces,results:scales.map(compute)},null,2));
