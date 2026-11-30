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
        let pair = await runner.setPair(RAWS, ENTRIES, [null, null], (done, total) => progress.push(done / total));
        assert.equal(pair.reference.length, pair.summary.nqpoints);
        assert.equal(progress[progress.length - 1], 1);
        let data = await runner.mix(0.3, 0.3);
        let sampled = samplePair(RAWS, ENTRIES, [null, null]);
        assert.deepEqual(data, await computeMixedPhonon(sampled, 0.3, 0.3));
        runner.dispose();
    });
});
