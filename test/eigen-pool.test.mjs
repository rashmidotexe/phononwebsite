import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, it } from 'node:test';

import { solveComplexHermitianWithEigenWasm, solvePackedHermitianValues } from '../src/eigenwasm.js';
import { solvePacked } from '../src/eigenpool.js';
import {
    buildMixingEndpoint,
    computeMixedPhonon,
    computeReferenceEigenvalues,
    sampleMixingPair,
} from '../src/mixingphonons.js';

// the eigenvalues of a step on several workers (eigenpool.js): the same numbers as
// one solve after the other

const __dirname = dirname(fileURLToPath(import.meta.url));

function endpoint(file, name) {
    return buildMixingEndpoint(JSON.parse(gunzipSync(readFileSync(join(__dirname, 'fixtures', 'mixing', file)))), { name: name });
}

function randomHermitian(size, seed) {
    let state = seed;
    let random = () => {
        state = (state * 1103515245 + 12345) % 2147483648;
        return state / 2147483648 - 0.5;
    };
    let real = [];
    let imag = [];
    for (let i = 0; i < size; i++) {
        real.push(new Float64Array(size));
        imag.push(new Float64Array(size));
    }
    for (let i = 0; i < size; i++) {
        for (let j = 0; j <= i; j++) {
            let re = random();
            let im = i === j ? 0 : random();
            real[i][j] = re;
            real[j][i] = re;
            imag[i][j] = im;
            imag[j][i] = -im;
        }
    }
    return { real: real, imag: imag };
}

function pack(matrix) {
    let size = matrix.real.length;
    let re = new Float64Array(size * (size + 1) / 2);
    let im = new Float64Array(re.length);
    for (let r = 0, v = 0; r < size; r++) {
        for (let c = 0; c <= r; c++, v++) {
            re[v] = matrix.real[r][c];
            im[v] = matrix.imag[r][c];
        }
    }
    return { size: size, re: re, im: im };
}

class InlinePool {
    // the pool's calls on this thread; solves finish out of order
    constructor(size) {
        this.size = size;
        this.solves = 0;
        this.aborts = 0;
        this.active = 0;
        this.mostActive = 0;
    }

    solve(packed, size, weights) {
        this.solves++;
        this.active++;
        this.mostActive = Math.max(this.mostActive, this.active);
        let delay = (this.solves * 7) % 3;
        return new Promise((resolve) => setTimeout(resolve, delay))
            .then(() => solvePacked(packed, size, weights))
            .finally(() => this.active--);
    }

    abort() {
        this.aborts++;
    }
}

describe('eigenvalues on several workers', () => {
    it('solves the packed lower triangle to the last bit', async () => {
        for (let [size, seed] of [[1, 3], [2, 5], [9, 7], [60, 11], [150, 13]]) {
            let matrix = randomHermitian(size, seed);
            let full = (await solveComplexHermitianWithEigenWasm(matrix.real, matrix.imag, { vectors: 'none' })).values;
            let packed = await solvePackedHermitianValues(pack(matrix), size);
            assert.deepEqual(packed, full, `size ${size}`);
            // the solve with vectors (the one before the in-place solve) agrees too
            let withVectors = (await solveComplexHermitianWithEigenWasm(matrix.real, matrix.imag, { vectors: 'flat' })).values;
            withVectors.forEach((v, n) => assert.ok(Math.abs(v - full[n]) < 1e-12, `size ${size}`));
        }
    });

    it('gives the bands and mode weights of a step on one worker', async () => {
        let sampled = sampleMixingPair(endpoint('phonondb-SrTiO3-mp-5229.json.gz', 'SrTiO3'),
            endpoint('phonondb-Li3ClO-mp-985585.json.gz', 'Li3ClO'));
        let pool = new InlinePool(3);
        for (let x of [0, 0.4, 1]) {
            let alone = await computeMixedPhonon(sampled, x, x, { vectors: false });
            let pooled = await computeMixedPhonon(sampled, x, x, { vectors: false, pool: pool });
            assert.deepEqual(pooled.eigenvalues, alone.eigenvalues, `x ${x}`);
            alone.mode_weights.weights.forEach((row, k) => row.forEach((shares, n) => shares.forEach((w, t) =>
                assert.ok(Math.abs(w - pooled.mode_weights.weights[k][n][t]) < 1e-12, `x ${x}`))));
            let values = await computeMixedPhonon(sampled, x, x, { vectors: false, weights: false, pool: pool });
            assert.deepEqual(values.eigenvalues, alone.eigenvalues, `x ${x}`);
            assert.equal(values.mode_weights, null);
        }
        assert.ok(pool.mostActive > 1 && pool.mostActive <= 3, `at most 3 at once: ${pool.mostActive}`);
        assert.deepEqual(await computeReferenceEigenvalues(sampled, { pool: pool }), await computeReferenceEigenvalues(sampled));
        assert.equal(pool.aborts, 0);
    });

    it('stops the workers when a step is cancelled', async () => {
        let sampled = sampleMixingPair(endpoint('phonondb-NaCl-mp-22862.json.gz', 'NaCl'),
            endpoint('phonondb-CaF2-mp-2741.json.gz', 'CaF2'));
        let pool = new InlinePool(2);
        let stop = new Error('cancelled');
        await assert.rejects(computeMixedPhonon(sampled, 0.5, 0.5, {
            vectors: false,
            pool: pool,
            progress: (done) => {
                if (done >= 3) {
                    throw stop;
                }
            },
        }), (error) => error === stop);
        assert.equal(pool.aborts, 1);
    });
});
