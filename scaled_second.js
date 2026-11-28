// Exact degree-p similitudes O + I_j -> O + O + I_i for discriminant -23.
// Coordinates (u,v) denote u+v*w, w^2=w-6. The metric on I is norm/N(I).
// Source automorphisms, but no target automorphisms, are quotiented in the output.
// All embeddings are counted, including nonprimitive ones.
"use strict";

const assert = require("node:assert/strict");

const ideals = [[[1, 0], [0, 1]], [[2, 0], [0, 1]], [[2, 0], [-1, 1]]];
const idealNorm = [1, 2, 2];
const norm = (a, b) => a * a + a * b + 6 * b * b;

function inIdeal(x, y, den, target) {
    const [[a, b], [c, d]] = ideals[target];
    const determinant = den * (a * d - b * c);
    return (d * x - c * y) % determinant === 0 && (a * y - b * x) % determinant === 0;
}

function lineMaps(p, source, target) {
    const den = idealNorm[source];
    const multiplier = den * idealNorm[target];
    const limit = p * multiplier;
    const vmax = Math.floor(Math.sqrt(4 * limit / 23));
    const choices = Array.from({length: p + 1}, () => []);
    for (let v = -vmax; v <= vmax; v++) {
        const bound = Math.floor(Math.sqrt(4 * limit - 23 * v * v));
        for (let u = Math.ceil((-bound - v) / 2); u <= Math.floor((bound - v) / 2); u++) {
            if (!ideals[source].every(([a, b]) =>
                inIdeal(u * a - 6 * v * b, u * b + v * a + v * b, den, target))) continue;
            const energy = norm(u, v) / multiplier;
            assert.ok(Number.isInteger(energy));
            choices[energy].push([u, v]);
        }
    }
    return choices;
}

function columnVectors(p, source, target) {
    const ordinary = lineMaps(p, source, 0);
    const last = lineMaps(p, source, target);
    const vectors = [];
    for (let a = 0; a <= p; a++) {
        for (let b = 0; a + b <= p; b++) {
            for (const x of ordinary[a]) for (const y of ordinary[b])
                for (const z of last[p-a-b]) vectors.push([...x, ...y, ...z]);
        }
    }
    return vectors;
}

// The numerator of twice the Hermitian product is an element of O with two coefficients.
// Denominators of columns are constant on a count and cannot affect orthogonality.
function pairs(columnsX, columnsY, target) {
    let count = 0;
    const t = 2 / idealNorm[target];
    for (const [a,b,c,d,e,f] of columnsX) {
        const real = [2*(a+b),12*b,2*(c+d),12*d,t*(e+f),6*t*f];
        const omega = [-2*b,2*a,-2*d,2*c,-t*f,t*e];
        for (const y of columnsY) {
            if (real[0]*y[0] + real[1]*y[1] + real[2]*y[2] + real[3]*y[3] +
                real[4]*y[4] + real[5]*y[5] !== 0) continue;
            if (omega[0]*y[0] + omega[1]*y[1] + omega[2]*y[2] + omega[3]*y[3] +
                omega[4]*y[4] + omega[5]*y[5] === 0) count++;
        }
    }
    return count;
}

// Independent orthogonality test via polarization of the quadratic norm.
// Equalities for x+y and x+w*y force both rational coordinates of h(x,y) to vanish.
function pairsByPolarization(columnsX, columnsY, target) {
    const t = 2 / idealNorm[target];
    const totalNorm = (a,b,c,d,e,f) => 2*norm(a,b) + 2*norm(c,d) + t*norm(e,f);
    const nx = totalNorm(...columnsX[0]);
    const ny = totalNorm(...columnsY[0]);
    let count = 0;
    for (const [a,b,c,d,e,f] of columnsX) for (const [u,v,q,r,s,t0] of columnsY) {
        if (totalNorm(a+u,b+v,c+q,d+r,e+s,f+t0) !== nx + ny) continue;
        if (totalNorm(a-6*v,b+u+v,c-6*r,d+q+r,e-6*t0,f+s+t0) === nx + 6*ny) count++;
    }
    return count;
}

function countAt(p) {
    const parametrized = [];
    const counts = [];
    const columnSizes = [];
    for (let i = 0; i < 3; i++) {
        const x = columnVectors(p, 0, i);
        parametrized[i] = [];
        counts[i] = [];
        columnSizes[i] = [];
        for (let j = 0; j < 3; j++) {
            const y = j === 0 ? x : columnVectors(p, j, i);
            columnSizes[i][j] = [x.length, y.length];
            const n = pairs(x, y, i);
            if (x.length && y.length) assert.equal(n, pairsByPolarization(x, y, i));
            const automorphisms = j === 0 ? 8 : 4;
            assert.equal(n % automorphisms, 0);
            parametrized[i][j] = n;
            counts[i][j] = n / automorphisms;
        }
    }
    const conj = [0, 2, 1];
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++)
        assert.equal(counts[i][j], counts[conj[i]][conj[j]]);
    return {scale:p, counts, parametrized, columnSizes};
}

const requested = process.argv.slice(2).map(Number);
const scales = requested.length ? requested : [1, 2, 3, 5, 7, 13, 59];
for (const p of scales) assert.ok(Number.isSafeInteger(p) && p >= 1 && p <= 100);
const results = scales.map(countAt);
const atOne = results.find(x => x.scale === 1);
if (atOne) assert.deepEqual(atOne.counts, [[3,0,0],[1,2,0],[1,0,2]]);
process.stdout.write(JSON.stringify({order:["O","(2,w)","(2,w-1)"], results}, null, 2) + "\n");
