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
    commensurateSupercell,
    frozenPhononStructure,
    frozenPhononShifts,
    supercellPath,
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

    it('splits the top of the valence band linearly when the optical phonon at Gamma is frozen in', async () => {
        let si = read('data/mixing/phonondb/mp-149.json.gz');
        let structure = Object.assign({ reduced: si.atom_pos_red }, structureOf(si));
        // the two sublattices against each other along x
        let mode = { q: [0, 0, 0], vectors: [[[1, 0], [0, 0], [0, 0]], [[-1, 0], [0, 0], [0, 0]]], atomPhase: true };
        let atGamma = async (amplitude) => {
            let frozen = frozenPhononStructure(structure, mode, amplitude, [1, 1, 1]);
            assert.ok(Math.abs(Math.max(...frozen.displacements.map((u) => Math.hypot(...u))) - Math.abs(amplitude)) < 1e-12);
            let model = buildTightBindingModel(frozen, { displacements: frozen.displacements });
            return (await computeTightBindingBands(model, [[0, 0, 0]], { zero: 0 })).eigenvalues[0];
        };
        let flat = await atGamma(1e-9);
        let small = await atGamma(0.01);
        let large = await atGamma(0.02);
        // the threefold top splits; the shift of the highest state doubles with the displacement
        let shift = (bands) => bands[3] - flat[3];
        assert.ok(shift(small) > 0.05, 'shift ' + shift(small));
        assert.ok(Math.abs(shift(large) / shift(small) - 2) < 0.1, shift(large) / shift(small));
        // a C2 rotation about z turns +u into -u: the same energies at Gamma
        let opposite = await atGamma(-0.02);
        large.forEach((value, n) => assert.ok(Math.abs(value - opposite[n]) < 1e-9));
    });

    it('freezes a zone-boundary phonon in its supercell, whose undistorted bands are those of the cell', async () => {
        assert.deepEqual(commensurateSupercell([0.5, 0, 0.5]), [2, 1, 2]);
        assert.deepEqual(commensurateSupercell([0.5, 0.25, 0.75]), [2, 4, 4]);
        assert.equal(commensurateSupercell([0.225, 0, 0.225]), null);
        let si = read('data/mixing/phonondb/mp-149.json.gz');
        let structure = Object.assign({ reduced: si.atom_pos_red }, structureOf(si));
        let pure = await computeTightBindingBands(buildTightBindingModel(structureOf(si)), si.qpoints);
        let supercell = commensurateSupercell([0.5, 0, 0.5]);
        let mode = { q: [0.5, 0, 0.5], vectors: [[[1, 0], [0, 0], [0, 0]], [[0, 0], [0, 0], [0, 0]]], atomPhase: true };
        let frozen = frozenPhononStructure(structure, mode, 0.1, supercell);
        assert.equal(frozen.positions.length, 8);
        // atoms of neighbouring cells along a1 move in opposite directions
        assert.ok(Math.abs(frozen.displacements[0][0] + frozen.displacements[4][0]) < 1e-12);
        let path = supercellPath(si.qpoints, supercell);
        let undistorted = await computeTightBindingBands(buildTightBindingModel(frozen), path);
        assert.ok(Math.abs(undistorted.gap - pure.gap) < 1e-6, undistorted.gap + ' vs ' + pure.gap);
        let distorted = await computeTightBindingBands(
            buildTightBindingModel(frozen, { displacements: frozen.displacements }), path, { zero: undistorted.offset });
        assert.ok(distorted.gap < undistorted.gap - 0.02, distorted.gap + ' vs ' + undistorted.gap);
        // a mode that does not move the atoms
        assert.equal(frozenPhononStructure(structure, { q: [0, 0, 0], vectors: [[[0, 0], [0, 0], [0, 0]], [[0, 0], [0, 0], [0, 0]]] }, 0.1, [1, 1, 1]), null);
    });

    it('measures the band-edge shifts of a frozen mode in both directions, reusing the reference', async () => {
        let si = read('data/mixing/phonondb/mp-149.json.gz');
        let structure = Object.assign({ reduced: si.atom_pos_red }, structureOf(si));
        let optical = { q: [0, 0, 0], vectors: [[[1, 0], [0, 0], [0, 0]], [[-1, 0], [0, 0], [0, 0]]], atomPhase: true };
        let result = await frozenPhononShifts(structure, optical, 0.05, [1, 1, 1], si.qpoints);
        let [plus, minus] = result.shifts;
        assert.equal(plus.amplitude, 0.05);
        assert.equal(minus.amplitude, -0.05);
        // the top of the valence band rises with the optical phonon, whichever way
        assert.ok(plus.dvbm > 0.5 && minus.dvbm > 0.5, plus.dvbm + ' ' + minus.dvbm);
        assert.ok(Math.abs(plus.dvbm - minus.dvbm) < 1e-9);
        assert.ok(Math.abs(plus.dgap - (plus.dcbm - plus.dvbm)) < 1e-9);
        // the same numbers as the bands of the frozen structure itself
        let frozen = frozenPhononStructure(structure, optical, 0.05, [1, 1, 1]);
        let bands = await computeTightBindingBands(buildTightBindingModel(frozen, { displacements: frozen.displacements }), si.qpoints);
        assert.ok(Math.abs(bands.gap - plus.gap) < 1e-9);
        // a second mode on the same supercell reuses the reference
        let again = await frozenPhononShifts(structure, optical, 0.05, [1, 1, 1], si.qpoints, { reference: result.reference });
        assert.equal(again.reference, result.reference);
        // cancelled: null
        assert.equal(await frozenPhononShifts(structure, optical, 0.05, [1, 1, 1], si.qpoints, { cancelled: () => true }), null);
    });

    it('names the elements it has no term values for', () => {
        assert.deepEqual(unsupportedElements(['Cu', 'Ga', 'S', 'S', 'Ti']), ['Cu', 'Ti']);
        assert.throws(() => buildTightBindingModel({ lattice: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], positions: [[0, 0, 0]], species: ['Cu'] }));
    });
});
