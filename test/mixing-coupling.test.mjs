import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, it } from 'node:test';

import { computeMixedPhonon, fullMatrix } from '../src/mixingphonons.js';
import { preparePair, samplePair } from '../src/mixingjobs.js';
import { getNeighbourShells } from '../src/dynamicalmatrix.js';

const FIXTURES = join(dirname(fileURLToPath(import.meta.url)), 'fixtures', 'mixing');
const read = (name) => JSON.parse(gunzipSync(readFileSync(join(FIXTURES, name))));
const ALN = 'phonondb-AlN-mp-1700.json.gz';
const CATIO3 = 'phonondb-CaTiO3-mp-4019.json.gz';
const GAP = 'phonondb-GaP-mp-2490.json.gz';
const ENTRIES = [{ name: 'A' }, { name: 'B' }];

function gammaIndices(sampled) {
    return sampled.qpoints.map((q, k) => (q.every((v) => Math.abs(v) < 1e-9) ? k : -1)).filter((k) => k >= 0);
}

function acoustic(data, sampled) {
    // the largest of the three lowest |frequencies| at Gamma
    return Math.max(...gammaIndices(sampled).map((k) => data.eigenvalues[k].map(Math.abs).sort((a, b) => a - b)[2]));
}

function largestDifference(a, b) {
    let worst = 0;
    a.forEach((row, k) => row.forEach((v, n) => { worst = Math.max(worst, Math.abs(v - b[k][n])); }));
    return worst;
}

describe('neighbour coupling: force constants of one shell scaled', () => {
    it('finds the neighbour shells of zinc blende AlN', () => {
        let raw = read(ALN);
        raw.dynamical_matrix.primitive_lattice = raw.dynamical_matrix.primitive_lattice || raw.lattice;
        let shells = getNeighbourShells(raw.dynamical_matrix).shells;
        // Al-N bonds a sqrt(3)/4, then Al-Al / N-N a / sqrt(2)
        assert.ok(Math.abs(shells[0].min - 1.90) < 0.01, 'nearest ' + shells[0].min);
        assert.ok(shells[0].max - shells[0].min < 1e-6);
        assert.ok(Math.abs(shells[1].min / shells[0].min - Math.sqrt(8 / 3)) < 1e-3, 'second ' + shells[1].min);
    });

    it('leaves the bands unchanged at 100 %', () => {
        let plain = samplePair([read(ALN), read(ALN)], ENTRIES, [null, null]);
        let unit = samplePair([read(ALN), read(ALN)], ENTRIES, [null, null], { shell: 1, factor: 1 });
        plain.matrices1.forEach((matrix, k) => {
            assert.equal(largestDifference(fullMatrix(matrix).real, fullMatrix(unit.matrices1[k]).real), 0);
        });
    });

    it('softens AlN at 50 % nearest-neighbour coupling, acoustic modes at 0, unscaled bands as reference', async () => {
        let pair = await preparePair([read(ALN), read(ALN)], ENTRIES, [null, null],
            { single: true, coupling: { shell: 1, factor: 0.5 } });
        let plain = await preparePair([read(ALN), read(ALN)], ENTRIES, [null, null], { single: true });
        let data = await computeMixedPhonon(pair.sampled, 0);
        assert.ok(acoustic(data, pair.sampled) < 0.05, 'acoustic ' + acoustic(data, pair.sampled));
        // the reference of material 1 alone is its unscaled bands
        assert.ok(largestDifference(pair.reference, plain.reference) < 1e-9);
        let top = Math.max(...data.eigenvalues.flat());
        let topPlain = Math.max(...plain.reference.flat());
        assert.ok(top < topPlain - 100, top + ' vs ' + topPlain);
    });

    it('keeps the acoustic modes at 0 in a low-symmetry cell (Pnma CaTiO3)', async () => {
        for (let [shell, factor] of [[1, 0.5], [1, 0], [2, 1.5], [3, 0.2]]) {
            let pair = await preparePair([read(CATIO3), read(CATIO3)], ENTRIES, [null, null],
                { single: true, coupling: { shell: shell, factor: factor } });
            let data = await computeMixedPhonon(pair.sampled, 0);
            assert.ok(acoustic(data, pair.sampled) < 0.05, `shell ${shell} x ${factor}: ` + acoustic(data, pair.sampled));
        }
    });

    it('scales both materials of a mixture; x = 0 is the scaled material 1, the reference unscaled', async () => {
        let coupling = { shell: 1, factor: 0.6 };
        let pair = await preparePair([read(ALN), read(GAP)], ENTRIES, [null, null], { coupling: coupling });
        let plain = await preparePair([read(ALN), read(GAP)], ENTRIES, [null, null], {});
        let alone = await preparePair([read(ALN), read(ALN)], ENTRIES, [null, null], { single: true, coupling: coupling });
        let end = await computeMixedPhonon(pair.sampled, 0);
        let endAlone = await computeMixedPhonon(alone.sampled, 0);
        let mid = await computeMixedPhonon(pair.sampled, 0.5);
        // (the acoustic modes at Gamma carry about 1e-5 cm-1 of rounding)
        assert.ok(largestDifference(end.eigenvalues, endAlone.eigenvalues) < 1e-3);
        assert.ok(acoustic(mid, pair.sampled) < 0.05, 'acoustic ' + acoustic(mid, pair.sampled));
        // the reference: material 1 with its force constants unchanged, so the
        // frequency axis keeps its range and the change shows
        assert.ok(largestDifference(pair.reference, plain.reference) < 1e-9);
        assert.ok(Math.max(...end.eigenvalues.flat()) < Math.max(...pair.reference.flat()) - 50);
    });
});
