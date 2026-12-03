import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, it } from 'node:test';

import { computeMixedPhonon } from '../src/mixingphonons.js';
import {
    createMixingRunner,
    MixingCancelled,
    packMixedData,
    samplePair,
    summarizePair,
    unpackMixedData,
} from '../src/mixingjobs.js';

// the mixing page runs the mixing in a worker: what crosses to the page, progress
// and cancellation

const __dirname = dirname(fileURLToPath(import.meta.url));

function loadFixture(name) {
    return JSON.parse(gunzipSync(readFileSync(join(__dirname, 'fixtures', 'mixing', name))));
}

const RAWS = [loadFixture('phonondb-CsCl-mp-22865.json.gz'), loadFixture('phonondb-AlN-wurtzite-mp-661.json.gz')];
const ENTRIES = [{ name: 'CsCl' }, { name: 'AlN' }];

describe('mixing off the main thread', () => {
    it('packs a mixture into typed arrays and back unchanged', async () => {
        let sampled = samplePair(RAWS, ENTRIES, [null, null]);
        let data = await computeMixedPhonon(sampled, 0.4, 0.4);
        let packed = packMixedData(data);
        assert.ok(packed.eigenvalues instanceof Float64Array);
        assert.ok(packed.vectors instanceof Float64Array);
        assert.equal(packed.vectors.length, data.eigenvalues.length * 3 * data.natoms * data.natoms * 6);
        // what a worker sends: a structured clone
        let back = unpackMixedData(structuredClone(packed));
        assert.deepEqual(back, data);
    });

    it('summarizes the pair with what the page shows', () => {
        let sampled = samplePair(RAWS, ENTRIES, [null, null]);
        let summary = structuredClone(summarizePair(sampled));
        assert.equal(summary.union.world, 'hex');
        assert.equal(summary.union.map1.length, sampled.union.map1.length);
        assert.deepEqual(summary.endpoint1.siteTypes, sampled.endpoint1.siteTypes);
        assert.equal(summary.endpoint1.nac, !!sampled.endpoint1.nac);
        assert.equal(summary.nqpoints, sampled.qpoints.length);
    });

    it('reports progress and stops when the progress callback throws', async () => {
        let sampled = samplePair(RAWS, ENTRIES, [null, null]);
        let calls = [];
        await computeMixedPhonon(sampled, 0.5, 0.5, { progress: (done, total) => calls.push([done, total]) });
        let nq = sampled.qpoints.length;
        assert.equal(calls.length, 2 * nq);
        assert.deepEqual(calls[calls.length - 1], [2 * nq, 2 * nq]);
        assert.ok(calls.every(([done], i) => done === i + 1));
        let stopped = computeMixedPhonon(sampled, 0.5, 0.5, {
            progress: (done) => { if (done === 3) { throw new MixingCancelled(); } },
        });
        await assert.rejects(stopped, MixingCancelled);
    });

    it('mixes on the page itself where there are no workers', async () => {
        assert.equal(typeof Worker, 'undefined');
        let runner = createMixingRunner();
        let progress = [];
        let pair = await runner.setPair(RAWS, ENTRIES, [null, null], {}, (done, total) => progress.push(done / total));
        assert.equal(pair.reference.length, pair.summary.nqpoints);
        assert.equal(progress[progress.length - 1], 1);
        // the bands without displacements; those of one q-point on request
        let data = await runner.mix(0.3, 0.3);
        let sampled = samplePair(RAWS, ENTRIES, [null, null]);
        let full = await computeMixedPhonon(sampled, 0.3, 0.3);
        assert.deepEqual(data.eigenvalues, full.eigenvalues);
        assert.ok(data.vectors.every((modes) => modes.length === 0));
        assert.deepEqual(await runner.vectors(0.3, 0.3, 2), full.vectors[2]);
        runner.dispose();
    });

    it('computes the bands without displacements, with the mode weights', async () => {
        let sampled = samplePair(RAWS, ENTRIES, [null, null]);
        let full = await computeMixedPhonon(sampled, 0.4, 0.4);
        let bands = await computeMixedPhonon(sampled, 0.4, 0.4, { vectors: false });
        assert.deepEqual(bands.eigenvalues, full.eigenvalues);
        // the share of each atom type in every mode, as the plot takes it from the displacements
        let numbers = bands.mode_weights.atom_numbers;
        full.vectors.forEach((modes, k) => modes.forEach((atoms, n) => {
            let totals = numbers.map(() => 0);
            let all = 0;
            atoms.forEach((axes, a) => {
                let w = axes.reduce((sum, c) => sum + c[0] * c[0] + c[1] * c[1], 0);
                totals[numbers.indexOf(full.atom_numbers[a])] += w;
                all += w;
            });
            totals.forEach((w, t) => assert.ok(Math.abs(w / all - bands.mode_weights.weights[k][n][t]) < 1e-12));
        }));
        // one q-point: the same displacements as the full computation
        let k = Math.floor(sampled.qpoints.length / 2);
        let one = await computeMixedPhonon(sampled, 0.4, 0.4, { vectors: k });
        assert.deepEqual(one.vectors[k], full.vectors[k]);
        assert.deepEqual(one.eigenvalues[k], full.eigenvalues[k]);
        // what the worker sends of the bands: no displacements, the weights as a typed array
        let packed = packMixedData(bands);
        assert.equal(packed.vectors.length, 0);
        assert.equal(packed.weights.length, bands.eigenvalues.length * bands.eigenvalues[0].length * numbers.length);
        assert.deepEqual(unpackMixedData(structuredClone(packed)), bands);
    });

    it('computes the eigenvalues alone when the mode weights are not wanted', async () => {
        let sampled = samplePair(RAWS, ENTRIES, [null, null]);
        let bands = await computeMixedPhonon(sampled, 0.4, 0.4, { vectors: false });
        let values = await computeMixedPhonon(sampled, 0.4, 0.4, { vectors: false, weights: false });
        assert.equal(values.mode_weights, null);
        assert.ok(values.vectors.every((modes) => modes.length === 0));
        values.eigenvalues.forEach((row, k) => row.forEach((w, n) => assert.ok(Math.abs(w - bands.eigenvalues[k][n]) < 1e-6)));
        let packed = packMixedData(values);
        assert.equal(packed.weights.length, 0);
        assert.deepEqual(unpackMixedData(structuredClone(packed)), values);
        // the runner passes the choice on
        let runner = createMixingRunner();
        await runner.setPair(RAWS, ENTRIES, [null, null], {});
        assert.equal((await runner.mix(0.4, 0.4, null, false)).mode_weights, null);
        assert.ok((await runner.mix(0.4, 0.4, null, true)).mode_weights);
        runner.dispose();
    });
});
