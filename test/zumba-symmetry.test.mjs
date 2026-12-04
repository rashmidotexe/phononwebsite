import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, it } from 'node:test';

import { CrystalSymmetry, CHARACTER_TABLES, irrepName } from '../src/zumbasymmetry.js';
import { operationGeometry, describeOperation, SymmetryOperationView } from '../src/zumbasymmetryview.js';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const disp = JSON.parse(fs.readFileSync(path.join(ROOT, 'zumbadb/ZMO_dispersion.json'), 'utf8'));
const geo = JSON.parse(fs.readFileSync(path.join(ROOT, 'zumbadb/ZMO_pol_x_ei_x_es_x.json'), 'utf8'));

function decode(vc) {
    const raw = Buffer.from(vc.data, 'base64');
    const i16 = new Int16Array(raw.buffer, raw.byteOffset, raw.length / 2);
    const [nq, nm, na] = vc.shape;
    return Array.from({ length: nq }, (_, q) => Array.from({ length: nm }, (_, n) => Array.from({ length: na }, (_, a) =>
        [0, 1, 2].map((x) => {
            const o = (((q * nm + n) * na + a) * 3 + x) * 2;
            return [i16[o] / vc.scale, i16[o + 1] / vc.scale];
        }))));
}
const vectors = decode(disp.vectors_compressed);
const sym = new CrystalSymmetry({
    lattice: geo.lattice, positions: geo.atom_pos_red, masses: disp.masses,
    rotations: disp.symmetry.rotations, translations: disp.symmetry.translations,
});
const strip = (s) => s.replace(/<[^>]+>/g, '');
// first occurrence of each label (Gamma is at 0 and again before A)
const labelIndex = {};
disp.highsym_qpts.forEach(([i, l]) => { const key = l === 'GAMMA' ? 'G' : l; if (!(key in labelIndex)) labelIndex[key] = i; });
const analyseAt = (k) => sym.analyse(disp.qpoints[k], vectors[k], disp.eigenvalues[k]);

describe('ZMO symmetry analysis', () => {
    it('reads P6_3mc with 12 operations', () => {
        assert.equal(disp.symmetry.number, 186);
        assert.equal(sym.ops.length, 12);
    });

    it('finds the little co-groups at the high-symmetry points', () => {
        const expected = { G: 'C6v', M: 'C2v', K: 'C3v', A: 'C6v', L: 'C2v', H: 'C3v' };
        for (const [label, group] of Object.entries(expected)) {
            const a = analyseAt(labelIndex[label]);
            assert.equal(a.groupName, group, label);
            assert.ok(a.representationOk, `representation closes at ${label}`);
        }
        // a point inside Gamma-M
        assert.equal(analyseAt(labelIndex.G + 5).groupName, 'Cs');
        // Gamma-A keeps the full point group
        assert.equal(analyseAt(labelIndex.A - 5).groupName, 'C6v');
    });

    it('has orthogonal character tables for the classes it builds', () => {
        for (const label of ['G', 'M', 'K']) {
            const a = analyseAt(labelIndex[label]);
            const t = a.table;
            const size = t.classes.map((_, c) => a.classOf.filter((x) => x === c).length);
            assert.equal(size.reduce((s, x) => s + x, 0), a.ops.length);
            t.irreps.forEach((ir1, i) => t.irreps.forEach((ir2, j) => {
                const s = ir1.chars.reduce((acc, x, c) => acc + size[c] * x * ir2.chars[c], 0);
                assert.equal(s, i === j ? a.ops.length : 0, `${label} ${ir1.name} ${ir2.name}`);
            }));
        }
        assert.ok(CHARACTER_TABLES.C6v.irreps.every((ir) => ir.chars.length === 6));
    });

    it('labels the geometry Gamma modes as the Raman tab does', () => {
        const a = sym.analyse([0, 0, 0], geo.vectors[geo.gamma_index || 0], geo.eigenvalues[geo.gamma_index || 0]);
        a.modes.forEach((m, n) => {
            const name = strip(irrepName(a, n)).replace(/(\d)/, '_$1');
            const raman = geo.mode_symmetry[n];
            if (raman !== 'dark') assert.equal(name, raman, `mode ${n}`);
            assert.ok(m.weight > 0.95, `mode ${n} weight ${m.weight}`);
        });
    });

    it('gives zero helicity on the mirror line Gamma-M and circular modes on Gamma-A', () => {
        const gm = analyseAt(labelIndex.G + 10);
        assert.ok(gm.modes.every((m) => Math.abs(m.helicity) < 1e-3));
        const ga = analyseAt(labelIndex.A - 10);
        assert.ok(ga.modes.some((m) => Math.abs(Math.abs(m.helicity) - 1) < 0.05));
        assert.ok(ga.modes.every((m) => m.pam !== null));
    });
});

describe('ZMO symmetry operations in 3D', () => {
    const A = [0, 1, 2].map((i) => [geo.lattice[0][i], geo.lattice[1][i], geo.lattice[2][i]]);
    const mulv = (M, v) => M.map((row) => row[0] * v[0] + row[1] * v[1] + row[2] * v[2]);
    const inv = (() => {
        const L = geo.lattice;   // solve x = A f for f
        return (x) => {
            const det = (M) => M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
            const d = det(A);
            return [0, 1, 2].map((j) => det(A.map((row, i) => row.map((v, k) => (k === j ? x[i] : v)))) / d);
        };
    })();

    it('places every element so that the full operation maps the crystal on itself', () => {
        const centre = [1.3, -0.7, 2.1];
        for (const op of sym.ops) {
            const g = operationGeometry(op, geo.lattice, centre);
            for (const tau of geo.atom_pos_red) {
                const x = mulv(A, tau);
                let y;
                const rel = x.map((v, i) => v - g.point[i]);
                if (g.kind === 'identity') y = x;
                else if (g.kind === 'rotation') y = mulv(op.Rcart, rel).map((v, i) => v + g.point[i] + g.tpar[i]);
                else y = mulv(op.Rcart, rel).map((v, i) => v + g.point[i] + g.tpar[i]);
                const expected = mulv(A, mulv(op.R, tau).map((v, i) => v + op.t[i]));
                const f = inv(y.map((v, i) => v - expected[i]));
                assert.ok(f.every((v) => Math.abs(v - Math.round(v)) < 1e-6), `op ${op.index}: ${f}`);
            }
        }
    });

    it('names the screw axes and glide planes of P6_3mc', () => {
        const symbols = sym.ops.map((op) => strip(describeOperation(op, geo.lattice).symbol));
        assert.equal(symbols.filter((s) => s === 'E').length, 1);
        assert.equal(symbols.filter((s) => s === 'm').length, 3);
        assert.equal(symbols.filter((s) => s === 'c-glide').length, 3);
        assert.equal(symbols.filter((s) => /\(63\)|\(6₃\)/.test(s)).length, 2);
        assert.equal(symbols.filter((s) => /\(2₁\)/.test(s)).length, 1);
    });

    it('interpolates from the start to the image of each atom', () => {
        const atompos = [[0.5, 0.2, -1.0], [1.0, -2.0, 0.3]];
        const viewer = {
            atompos: atompos.map(([x, y, z]) => ({ x, y, z })),
            vibrationComponents: atompos.map(() => [[0.1, 0], [0, 0], [0.2, 0]]),
            amplitude: 1, scene: { add() {} }, atommeshes: [], atomInstanceRefs: [], arrows: false,
        };
        const view = new SymmetryOperationView(viewer);
        const op = sym.ops.find((o) => o.det > 0 && o.order === 6);
        view.op = op; view.lattice = geo.lattice;
        view.geometry = operationGeometry(op, geo.lattice, [0, 0, 0]);
        view.equilibrium = atompos; view.snapshot = atompos.map(() => [0.1, 0, 0.2]);
        const start = view.frameAt(0), end = view.frameAt(1);
        start.positions.forEach((p, i) => p.forEach((v, x) => assert.ok(Math.abs(v - atompos[i][x] - view.snapshot[i][x]) < 1e-9)));
        end.vectors.forEach((w) => {
            const expected = mulv(op.Rcart, [0.1, 0, 0.2]);
            w.forEach((v, x) => assert.ok(Math.abs(v - expected[x]) < 1e-9));
        });
    });
});
