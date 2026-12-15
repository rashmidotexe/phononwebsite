import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, it } from 'node:test';

import { OrientedRaman, symmetricEigen, lightVectors, geometryFor, powderDirections } from '../src/zumbaoriented.js';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const data = JSON.parse(fs.readFileSync(path.join(ROOT, 'zumbadb/ZMO_oriented.json'), 'utf8'));
const model = new OrientedRaman(data);

describe('ZMO oriented Raman', () => {
    it('diagonalises a symmetric matrix', () => {
        const A = [[4, 1, 2], [1, 3, 0], [2, 0, 5]];
        const { values, vectors } = symmetricEigen(A);
        vectors.forEach((v, j) => {
            const Av = A.map((row) => row.reduce((s, x, k) => s + x * v[k], 0));
            Av.forEach((x, i) => assert.ok(Math.abs(x - values[j] * v[i]) < 1e-10));
        });
        assert.ok(values[0] <= values[1] && values[1] <= values[2]);
    });

    it('reproduces the dynmat.x TO frequencies', () => {
        const f = model.modes(null).map((m) => m.f);
        assert.equal(f.length, 75);
        // zmo_0.modes (asr = crystal): 60.6, 129.6 and 815.0 cm-1 within the ASR difference
        assert.ok(Math.abs(f[0] - 60.7) < 0.4 && Math.abs(f[2] - 129.6) < 0.4 && Math.abs(f[74] - 815.0) < 0.4);
    });

    it('shifts only polar modes with the direction of q', () => {
        const to = model.modes(null), lx = model.modes([1, 0, 0]), lz = model.modes([0, 0, 1]);
        const top = (ms) => Math.max(...ms.map((m) => m.f));
        assert.ok(top(lx) >= top(to) - 1e-6 && top(lz) >= top(to) - 1e-6);
        // q along c: the A1 (z-polar) modes harden, E1 stay TO
        const longitudinal = lz.map((m) => model.longitudinal(m, [0, 0, 1])).filter((x) => x !== null);
        assert.ok(longitudinal.some((x) => x > 0.95) && longitudinal.some((x) => x < 0.05));
    });

    it('labels the presets in Porto notation and gives the strongest line of x(yy)x', () => {
        const v = lightVectors(90, 0);
        assert.deepEqual(v.ea.map((x) => Math.round(x) + 0), [0, 1, 0]);
        assert.deepEqual(v.eb.map((x) => Math.round(x) + 0), [0, 0, 1]);
        const lines = model.lines(geometryFor(v, 'a')).sort((a, b) => b.I - a.I);
        assert.ok(Math.abs(lines[0].f - 442.4) < 0.2, `strongest at ${lines[0].f}`);
    });

    it('rotates the polarizations about the light', () => {
        const v0 = lightVectors(30, 20, 0), v90 = lightVectors(30, 20, 90);
        v90.ea.forEach((x, i) => assert.ok(Math.abs(x - v0.eb[i]) < 1e-12));
        const dot = v0.k.reduce((s, x, i) => s + x * v0.ea[i], 0) + v0.k.reduce((s, x, i) => s + x * v0.eb[i], 0);
        assert.ok(Math.abs(dot) < 1e-12);
    });

    it('averages the powder over a hemisphere', () => {
        const dirs = powderDirections(50);
        assert.equal(dirs.length, 50);
        assert.ok(dirs.every((d) => d.q[2] > 0 && Math.abs(Math.hypot(...d.q) - 1) < 1e-12));
        const raw = model.powder(false, dirs);
        assert.equal(raw.length, 75);
        assert.ok(raw.every((l) => l.I >= 0));
    });
});

describe('ZMO Raman tab geometries', async () => {
    const { GeometryModel, anglesFor, portoLabel } = await import('../src/zumbageometry.js');
    const disp = JSON.parse(fs.readFileSync(path.join(ROOT, 'zumbadb/ZMO_dispersion.json'), 'utf8'));
    const geo = new GeometryModel({ data, symmetry: disp.symmetry });

    it('turns every Porto geometry into angles and back', () => {
        for (const k of 'xyz') for (const a of 'xyz') for (const b of 'xyz') {
            if (a === k || b === k) continue;
            assert.equal(portoLabel(anglesFor(k, a, b)), `${k}(${a},${b})${k}`);
        }
        assert.equal(portoLabel({ theta: 45, phi: 0, alpha: 0, beta: 0 }), null);
    });

    it('follows the C6v selection rules on the axes', () => {
        const active = (k, a, b) => {
            const r = geo.compute(anglesFor(k, a, b));
            return new Set(r.labels.filter((_, n) => r.active[n]));
        };
        assert.deepEqual([...active('x', 'z', 'z')], ['A_1']);
        assert.deepEqual([...active('x', 'y', 'z')], ['E_1']);
        assert.deepEqual([...active('z', 'x', 'y')], ['E_2']);
        assert.deepEqual([...active('z', 'x', 'x')].sort(), ['A_1', 'E_2']);
    });

    it('gives 78 modes with the acoustic ones first and mixed modes off the axes', () => {
        const r = geo.compute({ theta: 45, phi: 0, alpha: 0, beta: 0 });
        assert.equal(r.freqs.length, 78);
        assert.deepEqual(r.labels.slice(0, 3), ['acoustic', 'acoustic', 'acoustic']);
        assert.ok(r.lf.some((x) => x !== null && x > 0.05 && x < 0.95));
        assert.ok(r.mix.some(Boolean));
    });
});
