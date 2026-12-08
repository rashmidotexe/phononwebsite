import assert from 'node:assert/strict';
import { describe, it } from 'node:test';

import { PhononHighcharts } from '../src/phononhighcharts.js';
import { MixingHighcharts } from '../src/mixingwebpage.js';
import { colorStep, MAX_COLORS, quantizeColor, weightShadeBuckets } from '../src/weightbuckets.js';

const COLORS = { 8: 0xff0d0d, 29: 0xc88033, 31: 0xc28f8f, 16: 0xffff30 };

function makePhonon(nk, nbands, ntypes, seed = 1) {
    let random = () => {
        seed = (seed * 16807) % 2147483647;
        return seed / 2147483647;
    };
    let distances = [];
    let eigenvalues = [];
    let shares = [];
    for (let k = 0; k < nk; k++) {
        // a break in the path after q-point 9: the same distance twice
        distances.push(k < 10 ? k * 0.1 : (k - 1) * 0.1);
        let values = [];
        let weights = [];
        for (let n = 0; n < nbands; n++) {
            values.push(10 * n + 5 * Math.sin(k + n));
            let w = [];
            for (let t = 0; t < ntypes; t++) {
                w.push(random());
            }
            let total = w.reduce((a, b) => a + b, 0);
            weights.push(w.map((v) => v / total));
        }
        eigenvalues.push(values);
        shares.push(weights);
    }
    let atomNumbers = Object.keys(COLORS).map(Number).slice(0, ntypes);
    return {
        distances,
        eigenvalues,
        line_breaks: [[0, 10], [10, nk]],
        highsym_qpts: {},
        atom_numbers: atomNumbers,
        vec: [[]],
        ensureAllEigenvectors: () => false,
        atomTypeWeightsCache: { atomNumbers, weights: shares },
    };
}

function setUp(chart, phonon, hidden = []) {
    chart.setModeWeightsOptions({
        enabled: true,
        getAtomColorHex: (z) => COLORS[z],
        getAtomLabel: (z) => String(z),
    });
    chart.atomTypeLegend = chart.getAtomTypeLegend(phonon);
    chart.syncLegendVisibility(true);
    hidden.forEach((z) => { chart.legendVisibility[z] = false; });
    chart.getGraph(phonon);
    return chart.highcharts;
}

function rgb(hex) {
    let value = parseInt(hex.slice(1), 16);
    return [(value >> 16) & 255, (value >> 8) & 255, value & 255];
}

function intervalsOf(series) {
    // every [x0, y0, x1, y1] drawn by the weight series, with its colour and width
    let found = new Map();
    series.forEach((s) => {
        for (let i = 1; i < s.data.length; i++) {
            let a = s.data[i - 1];
            let b = s.data[i];
            if (a[1] === null || b[1] === null) {
                continue;
            }
            let key = [a[0], a[1], b[0], b[1]].map((v) => v.toFixed(9)).join(' ');
            assert.ok(!found.has(key), 'interval drawn twice: ' + key);
            found.set(key, { color: s.color, lineWidth: s.lineWidth });
        }
    });
    return found;
}

function compareWithPhononPage(ntypes, hidden) {
    let phonon = makePhonon(20, 12, ntypes);
    let reference = setUp(new PhononHighcharts(null), phonon, hidden).filter((s) => s.isWeightSeries);
    let mixing = setUp(new MixingHighcharts(null), phonon, hidden).filter((s) => s.isWeightSeries);
    assert.ok(mixing.length <= MAX_COLORS + 1, 'series: ' + mixing.length);
    let drawn = intervalsOf(mixing);
    assert.equal(drawn.size, reference.length);
    let worstColor = 0;
    let worstWidth = 0;
    reference.forEach((s) => {
        let [a, b] = s.data;
        let key = [a[0], a[1], b[0], b[1]].map((v) => v.toFixed(9)).join(' ');
        let shade = drawn.get(key);
        assert.ok(shade, 'interval missing: ' + key);
        let c0 = rgb(s.color);
        let c1 = rgb(shade.color);
        for (let i = 0; i < 3; i++) {
            worstColor = Math.max(worstColor, Math.abs(c0[i] - c1[i]));
        }
        worstWidth = Math.max(worstWidth, Math.abs(s.lineWidth - shade.lineWidth));
    });
    return { worstColor, worstWidth, series: mixing.length };
}

describe('mode-weight shading in few series', () => {
    it('rounds colour channels to the smallest step that keeps few colours', () => {
        assert.equal(quantizeColor(0x123456, 1), 0x123456);
        assert.equal(quantizeColor(0x0709ff, 8), 0x0808ff);
        assert.equal(colorStep([0x000000, 0x000001, 0x000002], 3), 1);
        assert.equal(colorStep([0x000000, 0x000001, 0x000002], 2), 2);
        assert.equal(colorStep([0x000000, 0x000001, -1], 2), 1);
    });

    it('draws every interval once, with the colours of the phonon page up to the steps', () => {
        for (let ntypes = 2; ntypes <= 4; ntypes++) {
            let { worstColor, worstWidth } = compareWithPhononPage(ntypes, []);
            assert.ok(worstColor <= 8, ntypes + ' types: ' + worstColor);
            assert.equal(worstWidth, 0);
        }
    });

    it('keeps the widths of a single visible type within a quarter step', () => {
        let { worstColor, worstWidth } = compareWithPhononPage(3, [16, 29]);
        assert.equal(worstColor, 0);
        assert.ok(worstWidth <= 8 / 32 / 2 + 1e-12, 'width ' + worstWidth);
    });

    it('keeps one clickable series per band with its q indices', () => {
        let phonon = makePhonon(20, 12, 2);
        let series = setUp(new MixingHighcharts(null), phonon);
        let bands = series.filter((s) => !s.isWeightSeries && !s.isLegendSeries);
        assert.equal(bands.length, 12);
        bands.forEach((s, n) => {
            assert.equal(s.bandIndex, n);
            let points = s.data.filter((p) => p.y !== null);
            assert.deepEqual(points.map((p) => p.kIndex), Array.from({ length: 20 }, (_, k) => k));
        });
        assert.equal(series.filter((s) => s.isLegendSeries).length, 2);
    });

    it('joins consecutive intervals of one shade and leaves no line across a path break', () => {
        let distances = [0, 1, 2, 2, 3];
        let eigenvalues = distances.map(() => [1]);
        let weights = distances.map(() => [[0.25, 0.75]]);
        let buckets = weightShadeBuckets({
            eigenvalues, distances,
            segments: [[0, 3], [3, 5]],
            weights, visible: [0, 1], colors: [0xff0000, 0x0000ff],
            lineWidthMin: 1.5, lineWidthScale: 8,
        });
        assert.equal(buckets.length, 1);
        assert.deepEqual(buckets[0].data, [[0, 1], [1, 1], [2, 1], [2, null], [2, 1], [3, 1]]);
        assert.equal(buckets[0].color, '#4000bf');
    });

    it('draws no shading when every atom type is hidden', () => {
        let phonon = makePhonon(20, 4, 2);
        let series = setUp(new MixingHighcharts(null), phonon, [8, 16]);
        assert.equal(series.filter((s) => s.isWeightSeries).length, 0);
    });
});
