/*
 * zumbaorientedview.js  —  the "Oriented" plot view of the ZMO page
 *
 * Polarized Raman spectra of an oriented single crystal for any direction of
 * the light (polar angle theta from c, azimuth phi from x = a towards y) and
 * any rotation psi of the polarizations about it, two graphs (parallel along
 * e_a or e_b, or crossed) and a powder spectrum, with or without the
 * long-range field. Mode lines are coloured by irrep; polar modes are TO, LO
 * or mixed for q along the light. A sketch shows the crystal axes, q and the
 * two polarizations; a line list gives every Raman line. Clicking a line
 * animates its displacement pattern for that q in the 3D view.
 *
 * Adapted from the "Raman spectra of oriented samples" section of the
 * CuInSe2 / CuInS2 zone-folding explorer.
 */
import { Complex } from './legacycomplex.js';
import {
    OrientedRaman, lightVectors, geometryFor, powderDirections, lorentzian, MEV_PER_CMM1,
} from './zumbaoriented.js';
import { CrystalSymmetry, CHARACTER_TABLES } from './zumbasymmetry.js';

const IRREPS = CHARACTER_TABLES.C6v.irreps.map((ir) => ir.name.replace(/<[^>]+>/g, ''));
const IRREP_HTML = CHARACTER_TABLES.C6v.irreps.map((ir) => ir.name);
const IRREP_COLOURS = { A1: '#0072B2', A2: '#E69F00', B1: '#009E73', B2: '#CC79A7', E1: '#D55E00', E2: '#56B4E9' };
const MIXED = '#8c8c8c';
const POL_TEXT = {
    a: 'parallel, e ⊥ c',
    b: 'parallel, e towards c',
    x: 'crossed',
};
const PRESETS = [
    { theta: 0, phi: 0, label: 'c axis, (0001) face' },
    { theta: 90, phi: 0, label: 'x ∥ a, (21̄1̄0) face' },
    { theta: 90, phi: 90, label: 'y ⊥ a, (01̄10) face' },
];
const XMAX = 850;
const ALLOW = 5e-4;                 // a line counts as allowed above this (strongest powder line = 1)

function axisName(v) {
    const names = [['x', [1, 0, 0]], ['y', [0, 1, 0]], ['z', [0, 0, 1]]];
    for (const [n, a] of names) {
        if (a.every((x, i) => Math.abs(x - v[i]) < 1e-4)) return [n, 1];
        if (a.every((x, i) => Math.abs(x + v[i]) < 1e-4)) return [n, -1];
    }
    return null;
}

export function installOrientedView({ page, viewer, container, dataUrl, loadSymmetry, Highcharts = globalThis.Highcharts }) {
    const state = {
        theta: 90, phi: 0, psi: 0,
        pol: ['a', 'b'],
        powder: true, field: true, sticks: true,
        scale: 'lin', fwhm: 4, unit: 'cm',
        picked: null,
    };
    let model = null, sym = null, I0 = 1, charts = [], powderCache = new Map();
    let pending = null, loading = null, active = false;
    let override = null;                    // {k, n, u, q} for the 3D view

    container.innerHTML = `
        <div class="ori-wrap">
            <p class="ori-lede">Backscattering from an oriented crystal: the phonon wave vector q is along the light, so polar modes appear as TO, LO or mixed modes. Two polarizations, one graph each, and the powder spectrum. Vertical lines mark the modes, coloured by symmetry; click one to animate it.</p>
            <div class="ori-top">
                <div class="ori-controls">
                    <div class="ori-row"><span class="ori-k">Light along:</span><span class="ori-presets">${PRESETS.map((p, i) => `<button type="button" data-preset="${i}">${p.label}</button>`).join('')}</span></div>
                    <div class="ori-row"><span class="ori-k">or any direction:</span></div>
                    ${['theta', 'phi', 'psi'].map((k) => `
                    <div class="ori-row ori-ang">
                        <label for="ori-${k}">${{ theta: 'polar angle θ from c', phi: 'azimuth φ from x (a) towards y', psi: 'rotate the polarizations by ψ about the light' }[k]}</label>
                        <input type="range" id="ori-${k}" data-ang="${k}" min="0" max="${k === 'phi' ? 360 : k === 'psi' ? 180 : 90}" step="0.5">
                        <input type="number" class="ori-num" data-angn="${k}" min="0" max="${k === 'phi' ? 360 : k === 'psi' ? 180 : 90}" step="0.5" aria-label="${k}">
                    </div>`).join('')}
                    <div class="ori-row ori-k ori-qvec"></div>
                </div>
                <figure class="ori-sketch"><canvas width="190" height="190" aria-label="Crystal axes, q and the two polarizations. Drag to rotate, double-click to reset."></canvas>
                    <figcaption>a, c: crystal axes · <span style="color:#16a34a">q</span> · <span style="color:#2563eb">e<sub>a</sub></span> · <span style="color:#d97706">e<sub>b</sub></span></figcaption></figure>
            </div>
            ${[0, 1].map((i) => `
            <div class="ori-glab"><b>Graph ${i + 1}</b> <select data-pol="${i}" aria-label="Polarization of graph ${i + 1}"></select> <span class="ori-porto" data-porto="${i}"></span></div>
            <div class="ori-chart" data-chart="${i}"></div>`).join('')}
            <div class="ori-glab ori-powlab"><b>Powder</b> <span class="ori-powtext"></span> <span class="ori-status"></span></div>
            <div class="ori-chart" data-chart="2"></div>
            <div class="ori-legend">${IRREPS.map((n, i) => `<span><i style="background:${IRREP_COLOURS[n]}"></i>${IRREP_HTML[i]}</span>`).join('')}<span><i style="background:${MIXED}"></i>mixed</span>
                <button type="button" class="ori-strong">Strongest line</button></div>
            <div class="ori-pick"></div>
            <details class="ori-more"><summary>More options</summary>
                <div class="ori-row">
                    <label><input type="checkbox" data-opt="powder" checked> powder spectrum</label>
                    <label>powder <select data-opt="field"><option value="1">with the long-range field (TO, LO, mixed)</option><option value="0">TO only</option></select></label>
                    <label><input type="checkbox" data-opt="sticks" checked> mode lines</label>
                </div>
                <div class="ori-row">
                    <label>Intensity scale <select data-opt="scale"><option value="lin">linear</option><option value="sqrt">square root</option><option value="log">logarithmic</option></select></label>
                    <label>Line width <input type="number" data-opt="fwhm" min="0.5" max="20" step="0.5" value="4" style="width:4.5em"> cm⁻¹ (FWHM)</label>
                    <label>Units <select data-opt="unit"><option value="cm">cm⁻¹</option><option value="mev">meV</option></select></label>
                    <button type="button" class="ori-agr">Export the graphs (xmgrace)</button>
                </div>
            </details>
            <details class="ori-tabdet" open><summary>Line list</summary><div class="ori-tablewrap"><table class="ori-table"></table></div></details>
            <details><summary>How to read the geometry labels (Porto notation)</summary>
                <p>A geometry k<sub>i</sub>(e<sub>i</sub> e<sub>s</sub>)k<sub>s</sub> gives, in the crystal axes, the direction of the incident light, its polarization, the polarization of the detected light and the direction of the scattered light. In backscattering k<sub>s</sub> = −k<sub>i</sub> (written with a bar), and the phonon wave vector q is along k<sub>i</sub>. Here x is along the hexagonal a axis, y is perpendicular to it in the basal plane and z is the c axis, as in the Raman tab.</p>
            </details>
            <details><summary>Data and limits</summary>
                <p>LDA (Quantum ESPRESSO, ph.x) at Γ: force constants, ε<sub>∞</sub>, Born effective charges and the Raman tensor dχ/du, with a simple acoustic sum rule on the force constants and the charges. The long-range term (8π/Ω)(q·Z*)(q·Z*)/(q·ε<sub>∞</sub>·q) is added for q along the light, so the frequencies of polar modes depend on the direction of q, not on its length. Intensities are |e<sub>s</sub>·R·e<sub>i</sub>|² with R = Σ dχ/du·u, times the Stokes factor (n + 1)/ω at 300 K, in units of the strongest line of the TO-only powder spectrum. The electro-optic contribution of LO modes is not included. Powder: unpolarized backscattering averaged over 160 directions of q.</p>
            </details>
        </div>`;
    const $ = (sel) => container.querySelector(sel);
    const $$ = (sel) => [...container.querySelectorAll(sel)];

    // ------------------------------------------------------------ data
    function ensureModel() {
        if (model) return Promise.resolve(model);
        if (!loading) {
            loading = Promise.all([fetch(dataUrl).then((r) => r.json()), loadSymmetry()]).then(([data, symmetry]) => {
                model = new OrientedRaman(data);
                if (symmetry) {
                    const L = data.lattice;
                    const inv = invert3(L.map((row) => row.slice()));
                    const red = data.positions.map((p) => [0, 1, 2].map((j) => p[0] * inv[0][j] + p[1] * inv[1][j] + p[2] * inv[2][j]));
                    sym = new CrystalSymmetry({ lattice: L, positions: red, masses: data.masses, rotations: symmetry.rotations, translations: symmetry.translations });
                }
                // unit: strongest line of the TO-only powder spectrum
                const pw = model.powder(false);
                I0 = Math.max(...mergeLines(pw).map((l) => l.I)) || 1;
                return model;
            });
        }
        return loading;
    }

    function invert3(m) {
        const d = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        return [
            [(m[1][1] * m[2][2] - m[1][2] * m[2][1]) / d, (m[0][2] * m[2][1] - m[0][1] * m[2][2]) / d, (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / d],
            [(m[1][2] * m[2][0] - m[1][0] * m[2][2]) / d, (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / d, (m[0][2] * m[1][0] - m[0][0] * m[1][2]) / d],
            [(m[1][0] * m[2][1] - m[1][1] * m[2][0]) / d, (m[0][1] * m[2][0] - m[0][0] * m[2][1]) / d, (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / d],
        ];
    }

    function mergeLines(raw, tol = 0.05) {
        const out = [];
        [...raw].sort((a, b) => a.f - b.f).forEach((l) => {
            const p = out[out.length - 1];
            if (p && Math.abs(p.f - l.f) < tol) { p.I += l.I; if (l.mode && (!p.mode || l.I > p.Imax)) { p.mode = l.mode; p.Imax = l.I; } } else out.push({ ...l, Imax: l.I });
        });
        return out;
    }

    // C6v irrep weights of a mode (mixed for LO or mixed TO-LO modes)
    const weightCache = new WeakMap();
    function irrepWeights(mode) {
        if (!sym) return null;
        if (weightCache.has(mode)) return weightCache.get(mode);
        const e = [];
        for (let s = 0; s < model.nat; s++) e.push([0, 1, 2].map((x) => [mode.e[3 * s + x], 0]));
        const table = CHARACTER_TABLES.C6v;
        const ops = sym.ops;
        const tr = ops.map((op) => {
            const g = sym.apply(op, [0, 0, 0], e);
            let t = 0;
            for (let s = 0; s < e.length; s++) for (let x = 0; x < 3; x++) t += e[s][x][0] * g[s][x][0];
            return t;
        });
        const w = table.irreps.map((ir) => ir.chars[0] / ops.length * ops.reduce((acc, op, g) => acc + ir.chars[table.kind(op, {})] * tr[g], 0));
        weightCache.set(mode, w);
        return w;
    }

    function irrepOf(line) {
        const ws = (line.modes || [line.mode]).map(irrepWeights).filter(Boolean);
        if (!ws.length) return { name: null, html: '', colour: MIXED };
        const w = IRREPS.map((_, i) => ws.reduce((a, x) => a + x[i], 0) / ws.length);
        const order = w.map((x, i) => [x, i]).sort((a, b) => b[0] - a[0]);
        if (order[0][0] > 0.95) return { name: IRREPS[order[0][1]], html: IRREP_HTML[order[0][1]], colour: IRREP_COLOURS[IRREPS[order[0][1]]] };
        const parts = order.filter(([x]) => x > 0.05);
        return {
            name: 'mixed',
            html: parts.map(([x, i]) => `${IRREP_HTML[i]} ${(100 * x).toFixed(0)} %`).join(' + '),
            colour: MIXED,
        };
    }

    const ltText = (lf) => (lf === null || lf === undefined ? '' : lf > 0.95 ? 'LO' : lf < 0.05 ? 'TO' : `mixed TO–LO (${(100 * lf).toFixed(0)} % LO)`);

    // ------------------------------------------------------------ geometry text
    function porto(pol) {
        const v = lightVectors(state.theta, state.phi, state.psi);
        const k = axisName(v.k), a = axisName(v.ea), b = axisName(v.eb);
        if (k && a && b) {
            const e = pol === 'a' ? a[0] + a[0] : pol === 'b' ? b[0] + b[0] : a[0] + b[0];
            return k[1] > 0 ? `${k[0]}(${e})${k[0]}̄` : `${k[0]}̄(${e})${k[0]}`;
        }
        return `θ = ${+state.theta.toFixed(1)}°, φ = ${+state.phi.toFixed(1)}°${state.psi ? `, ψ = ${+state.psi.toFixed(1)}°` : ''}`;
    }

    function polText(pol) {
        if (state.psi % 180) {
            const d = (x) => `${+(((x % 180) + 180) % 180).toFixed(1)}°`;
            return pol === 'a' ? `parallel, e at ψ = ${d(state.psi)} from e ⊥ c` : pol === 'b' ? `parallel, e at ψ + 90° = ${d(state.psi + 90)}` : 'crossed';
        }
        if (pol === 'b' && Math.abs(state.theta - 90) < 0.01) return 'parallel, e along c';
        if (pol === 'b' && Math.abs(state.theta) < 0.01) return 'parallel, e ⊥ c (rotated by 90°)';
        return POL_TEXT[pol];
    }

    // ------------------------------------------------------------ charts
    const xs = Float64Array.from({ length: Math.round(XMAX / 0.5) + 1 }, (_, i) => i * 0.5);
    const xconv = (f) => (state.unit === 'mev' ? f * MEV_PER_CMM1 : f);
    const ytrans = (y) => (state.scale === 'sqrt' ? Math.sqrt(Math.max(y, 0)) : state.scale === 'log' ? Math.max(y, 1e-4) : y);

    function makeChart(i) {
        const el = $(`[data-chart="${i}"]`);
        return Highcharts.chart(el, {
            chart: { type: 'line', zoomType: 'x', height: 220, animation: false, spacingTop: 6 },
            accessibility: { enabled: false },
            title: { text: null }, credits: { enabled: false }, legend: { enabled: false },
            xAxis: { title: { text: null }, min: 0 },
            yAxis: { title: { text: 'Intensity' } },
            tooltip: { enabled: false },
            plotOptions: {
                series: {
                    animation: false, marker: { enabled: false }, states: { hover: { lineWidthPlus: 0 }, inactive: { opacity: 1 } },
                    cursor: 'pointer',
                    point: { events: { click() { pickAt(i, this.x); return false; } } },
                },
            },
            series: [],
        });
    }

    function graphLines(i) {
        if (i === 2) return powderLines();
        const geo = geometryFor(lightVectors(state.theta, state.phi, state.psi), state.pol[i]);
        return model.lines(geo).map((l) => ({ ...l, I: l.I / I0, q: geo.q }));
    }

    function powderLines() {
        // with the field: computed in the background (computePowder), null until then
        return powderCache.get(`${state.field}`) || null;
    }

    let powderRunning = false;
    function computePowder() {
        if (powderCache.has('true') || powderRunning) return;
        powderRunning = true;
        const dirs = powderDirections();
        const raw = [];
        let i = 0;
        const status = $('.ori-status');
        const step = () => {
            const t0 = performance.now();
            while (i < dirs.length && performance.now() - t0 < 25) {
                const d = dirs[i++];
                for (const mode of model.modes(d.q)) raw.push({ f: mode.f, I: model.intensity(mode, d.pairs) / dirs.length / I0, mode, q: d.q });
            }
            status.textContent = i < dirs.length ? `averaging over q… ${Math.round(100 * i / dirs.length)} %` : '';
            if (i < dirs.length) { setTimeout(step, 0); return; }
            // clear the per-direction modes, keep the TO set
            for (const d of dirs) model.cache.delete(d.q.map((x) => x.toFixed(6)).join(','));
            powderCache.set('true', raw);
            if (active) draw();
        };
        setTimeout(step, 0);
    }

    // the powder spectrum does not depend on the light direction: keep it per line width
    let powderSpec = { key: null, spec: null };
    function powderSpectrum(lines) {
        const key = `${state.field}|${state.fwhm}|${lines.length}`;
        if (powderSpec.key !== key) powderSpec = { key, spec: lorentzian(lines, xs, state.fwhm) };
        return powderSpec.spec;
    }

    function stickSeries(lines) {
        const byColour = new Map();
        for (const l of lines) {
            if (!(l.I >= ALLOW)) continue;
            const ir = irrepOf(l);
            if (ir.name === 'A2' || ir.name === 'B1' || ir.name === 'B2') continue;
            if (!byColour.has(ir.colour)) byColour.set(ir.colour, []);
            const x = xconv(l.f);
            byColour.get(ir.colour).push([x, ytrans(state.scale === 'log' ? 1e-4 : 0)], [x, ytrans(l.I)], [x, null]);
        }
        return [...byColour.entries()].map(([colour, data]) => ({
            type: 'line', data, color: colour, lineWidth: 1.6, zIndex: 3, enableMouseTracking: true, connectNulls: false,
        }));
    }

    function drawChart(i) {
        const chart = charts[i];
        const lines = graphLines(i);
        if (!lines) { chart.update({ series: [] }, true, true); return; }
        const isPowderField = i === 2 && state.field;
        const spec = i === 2 ? powderSpectrum(lines) : lorentzian(lines, xs, state.fwhm);
        const data = Array.from(xs, (x, j) => [xconv(x), ytrans(spec[j])]);
        const series = [{ type: 'line', data, color: i === 2 ? '#374151' : '#1f2937', lineWidth: 1.4, zIndex: 2 }];
        if (state.sticks && !isPowderField) series.push(...stickSeries(lines));
        if (isPowderField && state.sticks) series.push(...stickSeries(powderCache.get('false') || []).map((s) => ({ ...s, dashStyle: 'Dot', lineWidth: 1 })));
        chart.update({
            xAxis: { title: { text: state.unit === 'mev' ? 'Energy (meV)' : 'Raman shift (cm⁻¹)' }, max: xconv(XMAX) },
            yAxis: {
                type: state.scale === 'log' ? 'logarithmic' : 'linear',
                min: state.scale === 'log' ? 1e-4 : 0,
                title: { text: state.scale === 'sqrt' ? '√Intensity' : 'Intensity' },
            },
            series,
        }, true, true, false);
    }

    function draw() {
        if (!model) return;
        if (!charts.length) charts = [0, 1, 2].map(makeChart);
        if (!powderCache.has('false')) {
            powderCache.set('false', mergeLines(model.powder(false)).map((l) => ({ ...l, I: l.I / I0, modes: [l.mode] })));
        }
        if (state.powder && state.field) computePowder();
        drawChart(0); drawChart(1);
        $('[data-chart="2"]').style.display = state.powder ? '' : 'none';
        $('.ori-powlab').style.display = state.powder ? '' : 'none';
        if (state.powder) drawChart(2);
        syncText();
        renderTable();
        drawSketch();
    }

    function scheduleDraw() {
        if (pending) return;
        pending = requestAnimationFrame(() => { pending = null; draw(); });
    }

    // ------------------------------------------------------------ text, table
    function syncText() {
        $$('[data-ang]').forEach((el) => { el.value = state[el.dataset.ang]; });
        $$('[data-angn]').forEach((el) => { if (container.ownerDocument.activeElement !== el) el.value = +state[el.dataset.angn].toFixed(2); });
        $$('[data-preset]').forEach((b) => {
            const p = PRESETS[Number(b.dataset.preset)];
            b.setAttribute('aria-pressed', String(Math.abs(p.theta - state.theta) < 0.01 && Math.abs(p.phi - state.phi) < 0.01 && !state.psi));
        });
        $$('[data-pol]').forEach((sel) => {
            const i = Number(sel.dataset.pol);
            sel.innerHTML = ['a', 'b', 'x'].map((p) => `<option value="${p}"${state.pol[i] === p ? ' selected' : ''}>${polText(p)}</option>`).join('');
        });
        $$('[data-porto]').forEach((el) => { el.textContent = porto(state.pol[Number(el.dataset.porto)]); });
        const k = lightVectors(state.theta, state.phi, state.psi).k;
        $('.ori-qvec').textContent = `q along (${k.map((x) => (Math.abs(x) < 5e-4 ? 0 : x).toFixed(3)).join(', ')})`;
        $('.ori-powtext').textContent = state.field ? 'unpolarized, averaged over q, with the long-range field (dotted: TO lines)' : 'unpolarized, TO only';
    }

    function renderTable() {
        const L1 = graphLines(0), L2 = graphLines(1);
        const pw = powderCache.get('false') || [];
        const rows = L1.map((l, j) => {
            const l2 = L2.find((x) => Math.abs(x.f - l.f) < 0.05) || { I: 0 };
            // the TO powder line of the same mode: same frequency for non-polar
            // modes, the nearest of the same irrep for polar ones
            const name = irrepOf(l).name;
            const lp = pw.reduce((best, x) => (Math.abs(x.f - l.f) < (l.lf === null ? 0.05 : 40)
                && irrepOf(x).name === name && (!best || Math.abs(x.f - l.f) < Math.abs(best.f - l.f)) ? x : best), null);
            return { l, I1: l.I, I2: l2.I, Ip: lp ? lp.I : 0, j };
        }).filter((r) => Math.max(r.I1, r.I2, r.Ip) >= ALLOW);
        const fmt = (x) => (x < ALLOW ? '·' : x >= 0.1 ? x.toFixed(2) : x.toFixed(3));
        const unit = state.unit === 'mev' ? 'meV' : 'cm⁻¹';
        $('.ori-table').innerHTML = `<thead><tr><th>${unit}</th><th>irrep</th><th>for this q</th><th>graph 1</th><th>graph 2</th><th>powder (TO)</th></tr></thead><tbody>${rows.map((r) => {
            const ir = irrepOf(r.l);
            const sel = state.picked && Math.abs(state.picked.f - r.l.f) < 0.05 ? ' class="ori-sel"' : '';
            return `<tr data-f="${r.l.f}"${sel}><td>${xconv(r.l.f).toFixed(state.unit === 'mev' ? 2 : 1)}</td><td><i class="ori-dot" style="background:${ir.colour}"></i>${ir.html}</td><td>${ltText(r.l.lf)}</td><td>${fmt(r.I1)}</td><td>${fmt(r.I2)}</td><td>${fmt(r.Ip)}</td></tr>`;
        }).join('')}</tbody>`;
        $$('.ori-table tbody tr').forEach((tr) => tr.addEventListener('click', () => pickLine(L1.find((l) => Math.abs(l.f - Number(tr.dataset.f)) < 1e-6))));
    }

    // ------------------------------------------------------------ picking
    function pickAt(i, x) {
        const f = state.unit === 'mev' ? x / MEV_PER_CMM1 : x;
        let lines = graphLines(i);
        if (i === 2) lines = state.field ? null : lines;
        if (!lines) {
            // powder with the field: the TO line nearest, at a direction where it lies closest
            const raw = powderCache.get('true') || [];
            const best = raw.reduce((b, l) => (l.I >= ALLOW / 160 && (!b || Math.abs(l.f - f) < Math.abs(b.f - f)) ? l : b), null);
            if (best) pickLine({ f: best.f, I: best.I, mode: best.mode, modes: [best.mode], lf: model.longitudinal(best.mode, best.q), q: best.q });
            return;
        }
        const candidates = lines.filter((l) => l.I >= ALLOW);
        const best = (candidates.length ? candidates : lines).reduce((b, l) => (!b || Math.abs(l.f - f) < Math.abs(b.f - f) ? l : b), null);
        if (best) pickLine(best);
    }

    function pickLine(line) {
        if (!line || !page.phonon) return;
        state.picked = line;
        const gamma = page.phonon.gamma_index || 0;
        const freqs = page.phonon.eigenvalues[gamma] || [];
        let n = 0;
        freqs.forEach((f, j) => { if (Math.abs(f - line.f) < Math.abs(freqs[n] - line.f)) n = j; });
        const u = line.mode.u;
        const norm = Math.sqrt(u.reduce((s, x) => s + x * x, 0)) || 1;
        override = { k: gamma, n, u: Array.from({ length: model.nat }, (_, s) => [0, 1, 2].map((x) => u[3 * s + x] / norm)), q: line.q || null };
        page.selectModeByBandIndex(gamma, n);
        // kinetic-energy share per species
        const share = {};
        model.data.atom_types.forEach((t, s) => { share[t] = (share[t] || 0) + [0, 1, 2].reduce((a, x) => a + line.mode.e[3 * s + x] ** 2, 0); });
        const ir = irrepOf(line);
        $('.ori-pick').innerHTML = `<b>3D view:</b> ${xconv(line.f).toFixed(state.unit === 'mev' ? 2 : 1)} ${state.unit === 'mev' ? 'meV' : 'cm⁻¹'}, ${ir.html || '?'}${line.lf !== null && line.lf !== undefined ? `, ${ltText(line.lf)}` : ''}${line.q ? ` for q along (${line.q.map((x) => x.toFixed(2)).join(', ')})` : ' (TO)'}. Kinetic energy on ${Object.entries(share).map(([t, x]) => `${t} ${(100 * x).toFixed(0)} %`).join(', ')}.`;
        renderTable();
    }

    // the picked line replaces the vibration of the geometry's Gamma mode it was matched to
    const innerGetVibrations = page.getVibrations.bind(page);
    page.getVibrations = function (nx, ny, nz) {
        const result = innerGetVibrations(nx, ny, nz);
        if (!override || page.k !== override.k || page.n !== override.n) { override = null; return result; }
        const out = [];
        for (let c = 0; c < nx * ny * nz; c++) {
            for (let s = 0; s < override.u.length; s++) out.push(override.u[s].map((x) => Complex(x, 0)));
        }
        return out.length === result.length ? out : result;
    };
    const innerQ = viewer.qDirectionHook;
    viewer.qDirectionHook = (k) => (override && override.q && k === override.k && page.n === override.n
        ? override.q : innerQ ? innerQ(k) : null);

    // ------------------------------------------------------------ sketch
    const sketch = { yaw: -0.6, pitch: 0.35 };
    function drawSketch() {
        const canvas = $('.ori-sketch canvas');
        const ctx = canvas.getContext('2d');
        const W = canvas.width, H = canvas.height, cx = W / 2, cy = H / 2 + 8, R = 62;
        ctx.clearRect(0, 0, W, H);
        const cy_ = Math.cos(sketch.yaw), sy = Math.sin(sketch.yaw), cp = Math.cos(sketch.pitch), sp = Math.sin(sketch.pitch);
        const proj = (v) => {
            const x1 = cy_ * v[0] + sy * v[1], y1 = -sy * v[0] + cy_ * v[1];
            const z2 = cp * v[2] - sp * y1;
            return [cx + R * x1, cy - R * z2];
        };
        const arrow = (v, colour, label, width = 2) => {
            const [x, y] = proj(v);
            ctx.strokeStyle = colour; ctx.fillStyle = colour; ctx.lineWidth = width;
            ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(x, y); ctx.stroke();
            const a = Math.atan2(y - cy, x - cx);
            ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x - 8 * Math.cos(a - 0.4), y - 8 * Math.sin(a - 0.4)); ctx.lineTo(x - 8 * Math.cos(a + 0.4), y - 8 * Math.sin(a + 0.4)); ctx.fill();
            const lx = x + 6 * Math.cos(a) - 4, ly = y + 12 * Math.sin(a) + 4;
            ctx.font = '13px sans-serif'; ctx.fillText(label[0], lx, ly);
            if (label[1]) { ctx.font = '9px sans-serif'; ctx.fillText(label.slice(1), lx + 8, ly + 3); }
        };
        // hexagonal prism outline (basal hexagon at +-0.55 c)
        ctx.strokeStyle = '#c3c9d1'; ctx.lineWidth = 1;
        for (const z of [-0.55, 0.55]) {
            ctx.beginPath();
            for (let j = 0; j <= 6; j++) { const t = j * Math.PI / 3; const [x, y] = proj([0.6 * Math.cos(t), 0.6 * Math.sin(t), z]); j ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
            ctx.stroke();
        }
        arrow([0.9, 0, 0], '#6b7280', 'a', 1.2);
        arrow([0, 0, 1], '#6b7280', 'c', 1.2);
        const v = lightVectors(state.theta, state.phi, state.psi);
        arrow(v.k, '#16a34a', 'q');
        arrow(v.ea.map((x) => 0.7 * x), '#2563eb', 'ea');
        arrow(v.eb.map((x) => 0.7 * x), '#d97706', 'eb');
    }
    (() => {
        const canvas = $('.ori-sketch canvas');
        let drag = null;
        canvas.addEventListener('pointerdown', (ev) => { drag = [ev.clientX, ev.clientY, sketch.yaw, sketch.pitch]; canvas.setPointerCapture(ev.pointerId); });
        canvas.addEventListener('pointermove', (ev) => {
            if (!drag) return;
            sketch.yaw = drag[2] + (ev.clientX - drag[0]) * 0.01;
            sketch.pitch = Math.max(-1.4, Math.min(1.4, drag[3] + (ev.clientY - drag[1]) * 0.01));
            drawSketch();
        });
        canvas.addEventListener('pointerup', () => { drag = null; });
        canvas.addEventListener('dblclick', () => { sketch.yaw = -0.6; sketch.pitch = 0.35; drawSketch(); });
    })();

    // ------------------------------------------------------------ export
    function exportAgr() {
        const sets = [];
        const unit = state.unit === 'mev' ? 'meV' : 'cm\\S-1\\N';
        [0, 1, 2].forEach((i) => {
            if (i === 2 && !state.powder) return;
            const lines = graphLines(i);
            if (!lines) return;
            const spec = i === 2 ? powderSpectrum(lines) : lorentzian(lines, xs, state.fwhm);
            const name = i === 2 ? `powder${state.field ? ' (long-range field)' : ' (TO only)'}` : `${porto(state.pol[i])} ${polText(state.pol[i])}`;
            sets.push({ name, data: Array.from(xs, (x, j) => `${xconv(x).toFixed(3)} ${spec[j].toExponential(6)}`) });
        });
        let out = '# Grace project file\n# ZMO (Zn2Mo3O8) Raman spectra of an oriented sample, LDA\n';
        out += `@    xaxis  label "Raman shift (${unit})"\n@    yaxis  label "Intensity (strongest TO powder line = 1)"\n`;
        sets.forEach((s, i) => { out += `@    s${i} legend "${s.name.replace(/"/g, "'")}"\n@    s${i} line linewidth 1.5\n`; });
        sets.forEach((s, i) => { out += `@target G0.S${i}\n@type xy\n${s.data.join('\n')}\n&\n`; });
        const blob = new Blob([out], { type: 'text/plain' });
        const a = container.ownerDocument.createElement('a');
        a.href = URL.createObjectURL(blob);
        a.download = `ZMO_raman_theta${state.theta}_phi${state.phi}_psi${state.psi}.agr`;
        container.ownerDocument.body.appendChild(a); a.click(); a.remove();
        setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    }

    // ------------------------------------------------------------ events
    $$('[data-preset]').forEach((b) => b.addEventListener('click', () => {
        const p = PRESETS[Number(b.dataset.preset)];
        Object.assign(state, { theta: p.theta, phi: p.phi, psi: 0 });
        scheduleDraw();
    }));
    $$('[data-ang]').forEach((el) => el.addEventListener('input', () => { state[el.dataset.ang] = Number(el.value); scheduleDraw(); }));
    $$('[data-angn]').forEach((el) => el.addEventListener('change', () => {
        const v = Number(el.value);
        if (Number.isFinite(v)) { state[el.dataset.angn] = Math.max(Number(el.min), Math.min(Number(el.max), v)); scheduleDraw(); }
    }));
    $$('[data-pol]').forEach((sel) => sel.addEventListener('change', () => { state.pol[Number(sel.dataset.pol)] = sel.value; scheduleDraw(); }));
    $$('[data-opt]').forEach((el) => el.addEventListener('change', () => {
        const k = el.dataset.opt;
        state[k] = el.type === 'checkbox' ? el.checked : k === 'fwhm' ? Math.max(0.5, Number(el.value) || 4) : k === 'field' ? el.value === '1' : el.value;
        scheduleDraw();
    }));
    $('.ori-agr').addEventListener('click', exportAgr);
    $('.ori-strong').addEventListener('click', () => {
        const lines = [0, 1].flatMap((i) => graphLines(i));
        pickLine(lines.reduce((b, l) => (!b || l.I > b.I ? l : b), null));
    });

    return {
        activate() {
            active = true;
            ensureModel().then(() => { if (active) { draw(); charts.forEach((c) => c.reflow()); } })
                .catch((err) => { $('.ori-status').textContent = 'Could not load the data.'; console.error(err); });
        },
        deactivate() { active = false; },
        reflow() { charts.forEach((c) => c.reflow()); },
        state,
    };
}
