import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, it } from 'node:test';

import {
    buildTightBindingModel,
    computeTightBindingBands,
    unsupportedElements,
} from '../src/tightbinding.js';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
const read = (path) => JSON.parse(gunzipSync(readFileSync(join(ROOT, path))));

function structureOf(raw) {
    return { lattice: raw.lattice, positions: raw.atom_pos_car, species: raw.atom_types };
}

async function bandsOf(raw, options = {}) {
    let model = buildTightBindingModel(structureOf(raw), options);
    return computeTightBindingBands(model, raw.qpoints);
}

describe('tight-binding bands (Harrison sp3, nearest neighbours)', () => {
    it('gives silicon its valence-band width and four bonds per atom', async () => {
        let si = read('data/mixing/phonondb/mp-149.json.gz');
        let model = buildTightBindingModel(structureOf(si));
        assert.equal(model.bonds.length, 8);
        assert.equal(model.electrons, 8);
        let bands = await bandsOf(si);
        // about 12 eV (photoemission 12.5 eV)
        assert.ok(Math.abs(bands.valenceWidth - 11.76) < 0.05, 'width ' + bands.valenceWidth);
        assert.equal(bands.filled, 4);
        // the top of the valence band at 0, at Gamma
        let top = Math.max(...bands.eigenvalues.map((values) => values[3]));
        assert.ok(Math.abs(top) < 1e-9);
        assert.ok(si.qpoints[bands.vbmIndex].every((v) => Math.abs(v) < 1e-9));
    });

    it('closes the gap as the hopping drops', async () => {
        let gap = async (hopping) => (await bandsOf(read('data/mixing/phonondb/mp-2490.json.gz'), { hopping: hopping })).gap;
        let g100 = await gap(1);
        let g70 = await gap(0.7);
        let g50 = await gap(0.5);
        assert.ok(g100 > 3 && g100 < 5, 'GaP ' + g100);
        assert.ok(g70 < g100 - 2, g70 + ' vs ' + g100);
        assert.ok(g50 < 0.05, 'GaP at 50 %: ' + g50);
    });

    it('finds the bonds of wurtzite (slightly different axial and basal bonds)', async () => {
        let gan = read('test/fixtures/mixing/phonondb-GaN-wurtzite-mp-804.json.gz');
        let model = buildTightBindingModel(structureOf(gan));
        // 4 atoms, 4 bonds each
        assert.equal(model.bonds.length, 16);
        let bands = await bandsOf(gan);
        assert.ok(bands.gap > 3, 'GaN ' + bands.gap);
    });

    it('mixes the on-site energies of a virtual crystal, x = 0 and 1 the end-members', async () => {
        let alas = read('data/mixing/phonondb/mp-2172.json.gz');
        let structure = structureOf(alas);
        let pure = await computeTightBindingBands(buildTightBindingModel(structure), alas.qpoints);
        let mixed = (x) => computeTightBindingBands(buildTightBindingModel(
            Object.assign({}, structure, { species: alas.atom_types.map((type) => [type, type === 'Al' ? 'Ga' : type]) }),
            { x: x }), alas.qpoints);
        let start = await mixed(0);
        assert.ok(Math.abs(start.gap - pure.gap) < 1e-9);
        let middle = await mixed(0.5);
        let end = await mixed(1);
        assert.ok(middle.gap < start.gap && middle.gap > end.gap, [start.gap, middle.gap, end.gap].join(' '));
    });

    it('names the elements it has no term values for', () => {
        assert.deepEqual(unsupportedElements(['Cu', 'Ga', 'S', 'S', 'Ti']), ['Cu', 'Ti']);
        assert.throws(() => buildTightBindingModel({ lattice: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], positions: [[0, 0, 0]], species: ['Cu'] }));
    });
});
