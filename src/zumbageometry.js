/*
 * zumbageometry.js  —  scattering geometries of any orientation for the ZMO Raman tab
 *
 * A geometry is the light direction (polar angle theta from c, azimuth phi
 * from x = a towards y) and the angles alpha, beta of the incident and
 * scattered polarizations in the plane perpendicular to it, counted from
 * e_a (perpendicular to c) towards e_b = k x e_a. Light along x with
 * alpha = beta = 0 is x(y,y)x, alpha = beta = 90 is x(z,z)x.
 *
 * Its modes are computed for q along the light (zumbaoriented.js), so polar
 * modes come out as TO, LO or mixed, and labelled by their C6v irrep(s).
 * This module also provides the slider controls of a geometry panel, the
 * sketch of the axes, q and the polarizations, and the extras under the
 * Raman table: powder spectrum, xmgrace export, notes.
 */
import { OrientedRaman, lightVectors, powderDirections, lorentzian } from './zumbaoriented.js';
import { CrystalSymmetry, CHARACTER_TABLES } from './zumbasymmetry.js';

const TABLE = CHARACTER_TABLES.C6v;
// irrep keys as in mode_symmetry[] (A_1, E_2, ...) and as HTML
const KEYS = TABLE.irreps.map((ir) => ir.name.replace(/<[^>]+>/g, '').replace(/^([A-Z])(\d)$/, '$1_$2'));
const HTML = TABLE.irreps.map((ir) => ir.name);
const SILENT = new Set(['A_2', 'B_1', 'B_2']);

const unit = (a) => { const n = Math.hypot(...a); return a.map((x) => x / n); };
const AXES = { x: [1, 0, 0], y: [0, 1, 0], z: [0, 0, 1] };

export function polarization(v, angle) {
    const t = angle * Math.PI / 180, c = Math.cos(t), s = Math.sin(t);
    return v.ea.map((x, i) => c * x + s * v.eb[i]);
}

export function geometryVectors(g) {
    const v = lightVectors(g.theta, g.phi);
    return { q: v.k, ei: polarization(v, g.alpha), es: polarization(v, g.beta), ea: v.ea, eb: v.eb };
}

// crystal axis along v (either sign), or null
function axisOf(v) {
    for (const [n, a] of Object.entries(AXES)) {
        if (Math.abs(Math.abs(a[0] * v[0] + a[1] * v[1] + a[2] * v[2]) - 1) < 1e-6) return n;
    }
    return null;
}

// Porto label in the format of the 27 files, x(y,z)x, or null off the axes
export function portoLabel(g) {
    const { q, ei, es } = geometryVectors(g);
    const k = axisOf(q), a = axisOf(ei), b = axisOf(es);
    return k && a && b ? `${k}(${a},${b})${k}` : null;
}

const deg = (x) => `${+x.toFixed(1)}°`;
export function describeGeometry(g) {
    return portoLabel(g) || `θ ${deg(g.theta)} φ ${deg(g.phi)}, eᵢ ${deg(g.alpha)} eₛ ${deg(g.beta)}`;
}

// the angles of a Porto geometry (prop, ei, es axes)
export function anglesFor(prop, ei, es) {
    const [theta, phi] = { x: [90, 0], y: [90, 90], z: [0, 0] }[prop];
    const v = lightVectors(theta, phi);
    const angle = (e) => {
        const a = AXES[e];
        const t = Math.atan2(a.reduce((s, x, i) => s + x * v.eb[i], 0), a.reduce((s, x, i) => s + x * v.ea[i], 0)) * 180 / Math.PI;
        return Math.round(((t % 180) + 180) % 180);
    };
    return { theta, phi, alpha: angle(ei), beta: angle(es) };
}

export const characterText = (lf) => (lf === null || lf === undefined ? ''
    : lf > 0.95 ? 'LO' : lf < 0.05 ? 'TO' : `mixed (${(100 * lf).toFixed(0)} % LO)`);

function invert3(m) {
    const d = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    return [
        [(m[1][1] * m[2][2] - m[1][2] * m[2][1]) / d, (m[0][2] * m[2][1] - m[0][1] * m[2][2]) / d, (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / d],
        [(m[1][2] * m[2][0] - m[1][0] * m[2][2]) / d, (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / d, (m[0][2] * m[1][0] - m[0][0] * m[1][2]) / d],
        [(m[1][0] * m[2][1] - m[1][1] * m[2][0]) / d, (m[0][1] * m[2][0] - m[0][0] * m[2][1]) / d, (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / d],
    ];
}

export class GeometryModel {
    constructor({ data, symmetry = null }) {
        this.raman = new OrientedRaman(data);
        this.nat = this.raman.nat;
        this.sym = null;
        if (symmetry) {
            const L = data.lattice, inv = invert3(L);
            const red = data.positions.map((p) => [0, 1, 2].map((j) => p[0] * inv[0][j] + p[1] * inv[1][j] + p[2] * inv[2][j]));
            this.sym = new CrystalSymmetry({ lattice: L, positions: red, masses: data.masses, rotations: symmetry.rotations, translations: symmetry.translations });
        }
        this.weightCache = new WeakMap();
    }

    // C6v irrep weights of a mode (they sum to 1)
    irrepWeights(mode) {
        if (!this.sym) return null;
        if (this.weightCache.has(mode)) return this.weightCache.get(mode);
        const e = [];
        for (let s = 0; s < this.nat; s++) e.push([0, 1, 2].map((x) => [mode.e[3 * s + x], 0]));
        const ops = this.sym.ops;
        const tr = ops.map((op) => {
            const g = this.sym.apply(op, [0, 0, 0], e);
            let t = 0;
            for (let s = 0; s < e.length; s++) for (let x = 0; x < 3; x++) t += e[s][x][0] * g[s][x][0];
            return t;
        });
        const w = TABLE.irreps.map((ir) => ir.chars[0] / ops.length * ops.reduce((acc, op, i) => acc + ir.chars[TABLE.kind(op, {})] * tr[i], 0));
        this.weightCache.set(mode, w);
        return w;
    }

    // label (dominant irrep) and, for a mixed mode, the mix as HTML
    classify(mode) {
        const w = this.irrepWeights(mode);
        if (!w) return { label: '?', mix: null };
        const order = w.map((x, i) => [x, i]).sort((a, b) => b[0] - a[0]);
        const mix = order[0][0] > 0.95 ? null
            : order.filter(([x]) => x > 0.05).map(([x, i]) => `${HTML[i]} ${(100 * x).toFixed(0)} %`).join(' + ');
        return { label: KEYS[order[0][1]], mix };
    }

    // every mode of geometry g, in the layout of the 27 Raman files
    compute(g) {
        const { q, ei, es } = geometryVectors(g);
        const pairs = [{ ei, es, w: 1 }];
        const modes = this.raman.allModes(q);
        const out = { g: { ...g }, q, ei, es, modes, freqs: [], intensities: [], vectors: [], labels: [], mix: [], lf: [] };
        modes.forEach((m, n) => {
            const acoustic = n < 3;
            out.freqs.push(m.f);
            out.intensities.push(acoustic ? 0 : this.raman.intensity(m, pairs));
            const norm = Math.sqrt(m.u.reduce((s, x) => s + x * x, 0)) || 1;
            out.vectors.push(Array.from({ length: this.nat }, (_, s) => [0, 1, 2].map((x) => [m.u[3 * s + x] / norm, 0])));
            const c = acoustic ? { label: 'acoustic', mix: null } : this.classify(m);
            out.labels.push(c.label);
            out.mix.push(c.mix);
            out.lf.push(acoustic ? null : this.raman.longitudinal(m, q));
        });
        const max = Math.max(...out.intensities);
        out.active = out.intensities.map((I) => max > 0 && I > 1e-4 * max);
        return out;
    }
}

// ------------------------------------------------------------------ controls
const ROWS = [
    { key: 'theta', label: 'θ', max: 90, title: 'Polar angle of the light from the c axis' },
    { key: 'phi', label: 'φ', max: 360, title: 'Azimuth of the light from x (a) towards y' },
    { key: 'alpha', label: 'e<sub>i</sub>', max: 180, title: 'Incident polarization: angle from eₐ (⊥ c and ⊥ light) towards e_b' },
    { key: 'beta', label: 'e<sub>s</sub>', max: 180, title: 'Scattered polarization: angle from eₐ (⊥ c and ⊥ light) towards e_b' },
];

/*
 * Replace a geometry panel's dropdowns: light along x / y / z buttons and
 * sliders for theta, phi and the two polarization angles. onInput runs while
 * a slider moves, onChange once it is released (or after a button or a
 * typed value).
 */
export function installGeometryControls(container, state, { onInput, onChange }) {
    container.innerHTML = `
        <div class="geo-row geo-presets"><span>light along</span>${['x', 'y', 'z'].map((a) => `<button type="button" data-dir="${a}">${a}</button>`).join('')}</div>
        ${ROWS.map((r) => `
        <div class="geo-row" title="${r.title}">
            <label>${r.label}</label>
            <input type="range" min="0" max="${r.max}" step="0.5" data-key="${r.key}" aria-label="${r.title}">
            <input type="number" min="0" max="${r.max}" step="0.5" data-num="${r.key}" aria-label="${r.title}">
        </div>`).join('')}
        <div class="geo-axes"></div>`;
    const sync = () => {
        container.querySelectorAll('[data-key]').forEach((el) => { el.value = state[el.dataset.key]; });
        container.querySelectorAll('[data-num]').forEach((el) => {
            if (el.ownerDocument.activeElement !== el) el.value = +state[el.dataset.num].toFixed(1);
        });
        const { q } = geometryVectors(state);
        const dir = axisOf(q);
        container.querySelectorAll('[data-dir]').forEach((b) => b.setAttribute('aria-pressed', String(b.dataset.dir === dir)));
        const { ei, es } = geometryVectors(state);
        const name = (v) => axisOf(v) || `(${v.map((x) => (Math.abs(x) < 5e-4 ? 0 : x).toFixed(2)).join(', ')})`;
        container.querySelector('.geo-axes').innerHTML = `q ∥ ${name(q)} · e<sub>i</sub> ∥ ${name(ei)} · e<sub>s</sub> ∥ ${name(es)}`;
    };
    container.querySelectorAll('[data-dir]').forEach((b) => b.addEventListener('click', () => {
        const [theta, phi] = { x: [90, 0], y: [90, 90], z: [0, 0] }[b.dataset.dir];
        Object.assign(state, { theta, phi });
        sync(); onChange();
    }));
    container.querySelectorAll('[data-key]').forEach((el) => {
        el.addEventListener('input', () => { state[el.dataset.key] = Number(el.value); sync(); onInput(); });
        el.addEventListener('change', () => onChange());
    });
    container.querySelectorAll('[data-num]').forEach((el) => el.addEventListener('change', () => {
        const v = Number(el.value);
        if (!Number.isFinite(v)) return;
        state[el.dataset.num] = Math.max(0, Math.min(Number(el.max), v));
        sync(); onChange();
    }));
    sync();
    return { sync };
}

// ------------------------------------------------------------------ sketch
/*
 * Crystal axes (hexagonal prism, a and c), q and the two polarizations of a
 * geometry; drag to rotate, double-click to reset.
 */
export function installSketch(canvas, getVectors) {
    const view = { yaw: -0.6, pitch: 0.35 };
    const draw = () => {
        const ctx = canvas.getContext('2d');
        const W = canvas.width, H = canvas.height, cx = W / 2, cy = H / 2 + 6, R = W * 0.32;
        ctx.clearRect(0, 0, W, H);
        const cyw = Math.cos(view.yaw), syw = Math.sin(view.yaw), cp = Math.cos(view.pitch), sp = Math.sin(view.pitch);
        const proj = (v) => {
            const x1 = cyw * v[0] + syw * v[1], y1 = -syw * v[0] + cyw * v[1];
            return [cx + R * x1, cy - R * (cp * v[2] - sp * y1)];
        };
        const arrow = (v, colour, label, sub = '', width = 2) => {
            const [x, y] = proj(v);
            ctx.strokeStyle = colour; ctx.fillStyle = colour; ctx.lineWidth = width;
            ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(x, y); ctx.stroke();
            const a = Math.atan2(y - cy, x - cx);
            ctx.beginPath(); ctx.moveTo(x, y);
            ctx.lineTo(x - 7 * Math.cos(a - 0.4), y - 7 * Math.sin(a - 0.4));
            ctx.lineTo(x - 7 * Math.cos(a + 0.4), y - 7 * Math.sin(a + 0.4)); ctx.fill();
            const lx = x + 6 * Math.cos(a) - 4, ly = y + 11 * Math.sin(a) + 4;
            ctx.font = '12px sans-serif'; ctx.fillText(label, lx, ly);
            if (sub) { ctx.font = '9px sans-serif'; ctx.fillText(sub, lx + 7, ly + 3); }
        };
        ctx.strokeStyle = '#c3c9d1'; ctx.lineWidth = 1;
        for (const z of [-0.55, 0.55]) {
            ctx.beginPath();
            for (let j = 0; j <= 6; j++) {
                const t = j * Math.PI / 3, [x, y] = proj([0.6 * Math.cos(t), 0.6 * Math.sin(t), z]);
                if (j) ctx.lineTo(x, y); else ctx.moveTo(x, y);
            }
            ctx.stroke();
        }
        arrow([0.9, 0, 0], '#6b7280', 'a', '', 1.2);
        arrow([0, 0, 1], '#6b7280', 'c', '', 1.2);
        const v = getVectors();
        arrow(v.q, '#16a34a', 'q');
        arrow(v.ei.map((x) => 0.7 * x), '#2563eb', 'e', 'i');
        arrow(v.es.map((x) => 0.55 * x), '#dc2626', 'e', 's');
    };
    let drag = null;
    canvas.addEventListener('pointerdown', (ev) => { drag = [ev.clientX, ev.clientY, view.yaw, view.pitch]; canvas.setPointerCapture(ev.pointerId); });
    canvas.addEventListener('pointermove', (ev) => {
        if (!drag) return;
        view.yaw = drag[2] + (ev.clientX - drag[0]) * 0.01;
        view.pitch = Math.max(-1.4, Math.min(1.4, drag[3] + (ev.clientY - drag[1]) * 0.01));
        draw();
    });
    canvas.addEventListener('pointerup', () => { drag = null; });
    canvas.addEventListener('dblclick', () => { view.yaw = -0.6; view.pitch = 0.35; draw(); });
    draw();
    return { draw };
}

// ------------------------------------------------------------------ extras
const XS = Float64Array.from({ length: 1801 }, (_, i) => i * 0.5);   // 0 - 900 cm-1
const FWHM = 4;                                                     // as the Raman chart (half width 2)

/*
 * The block under the Raman table: powder spectrum (TO only, or averaged
 * over q with the long-range field), xmgrace export of the two geometries
 * and the powder, the strongest line of geometry 1, and notes.
 */
export function createRamanExtras({ model, getResults, onStrongest, Highcharts = globalThis.Highcharts }) {
    const el = document.createElement('div');
    el.className = 'geo-extras';
    el.innerHTML = `
        <div class="geo-tools">
            <button type="button" class="geo-strong">Animate the strongest line of geometry 1</button>
            <button type="button" class="geo-agr">Export the spectra (xmgrace)</button>
        </div>
        <div class="geo-powlab"><b>Powder</b>
            <select class="geo-field" aria-label="Powder spectrum">
                <option value="1">averaged over q, with the long-range field (TO, LO, mixed)</option>
                <option value="0">TO only</option>
            </select>
            <span class="geo-status"></span></div>
        <div class="geo-powder"></div>
        <details><summary>Geometry angles and Porto notation</summary>
            <p>The light comes in along q, at a polar angle θ from the c axis and an azimuth φ from x (the a axis) towards y, and is scattered back (backscattering), so the phonon wave vector is along the light. The polarizations lie in the plane perpendicular to it: e<sub>i</sub> and e<sub>s</sub> give their angles from e<sub>a</sub>, the direction perpendicular to both the light and c, towards e<sub>b</sub> = q × e<sub>a</sub>. For light along x, 0° is y and 90° is z; along y, 0° is x and 90° is z; along z, 0° is y and 90° is x.</p>
            <p>When the light and both polarizations are along crystal axes the geometry is given in Porto notation, k(e<sub>i</sub>,e<sub>s</sub>)k: x is along the hexagonal a axis, y perpendicular to it in the basal plane and z the c axis.</p>
        </details>
        <details><summary>How the spectra are computed</summary>
            <p>LDA (Quantum ESPRESSO, ph.x) at Γ: force constants, ε<sub>∞</sub>, Born effective charges and the Raman tensor dχ/du, with a simple acoustic sum rule. For q along the light the long-range term (8π/Ω)(q·Z*)(q·Z*)/(q·ε<sub>∞</sub>·q) is added, so polar modes are TO, LO or mixed depending on the direction of q. Intensities are |e<sub>s</sub>·R·e<sub>i</sub>|² with R = Σ dχ/du·u, times the Stokes factor (n + 1)/ω at 300 K; the electro-optic contribution of LO modes is not included. Symmetry labels come from projecting each mode on the C6v irreps. Powder: unpolarized backscattering averaged over 160 directions of q.</p>
        </details>`;
    const status = el.querySelector('.geo-status');
    let chart = null, withField = true;
    const powder = new Map();
    let running = false;

    const curve = (lines) => {
        const y = lorentzian(lines, XS, FWHM);
        return Array.from(XS, (x, i) => [x, y[i]]);
    };
    function toLines() {
        if (!powder.has('to')) {
            const raw = model.raman.powder(false);
            powder.set('to', raw.map((l) => ({ f: l.f, I: l.I })));
        }
        return powder.get('to');
    }
    function averaged() {
        if (powder.has('field') || running) return;
        running = true;
        const dirs = powderDirections(), raw = [];
        let i = 0;
        const step = () => {
            const t0 = performance.now();
            while (i < dirs.length && performance.now() - t0 < 25) {
                const d = dirs[i++];
                for (const m of model.raman.modes(d.q)) raw.push({ f: m.f, I: model.raman.intensity(m, d.pairs) / dirs.length });
            }
            status.textContent = i < dirs.length ? `averaging over q… ${Math.round(100 * i / dirs.length)} %` : '';
            if (i < dirs.length) { setTimeout(step, 0); return; }
            powder.set('field', raw);
            running = false;
            draw();
        };
        setTimeout(step, 0);
    }
    function draw() {
        if (!el.isConnected) return;
        const host = el.querySelector('.geo-powder');
        if (!chart) {
            chart = Highcharts.chart(host, {
                chart: { height: 200, animation: false, spacingTop: 4 },
                accessibility: { enabled: false },
                title: { text: null }, credits: { enabled: false },
                legend: { enabled: true, align: 'right', verticalAlign: 'top', floating: true, itemStyle: { fontWeight: 'normal', fontSize: '11px' } },
                xAxis: { title: { text: 'Raman shift (cm⁻¹)' }, min: 0, max: 900 },
                yAxis: { title: { text: 'Intensity' }, min: 0, labels: { enabled: false } },
                tooltip: { enabled: false },
                plotOptions: { series: { animation: false, marker: { enabled: false }, enableMouseTracking: false, lineWidth: 1.3 } },
                series: [],
            });
        }
        const series = [{ name: 'TO only', data: curve(toLines()), color: '#7f8c8d', dashStyle: withField ? 'ShortDot' : 'Solid' }];
        if (withField) {
            if (powder.has('field')) series.unshift({ name: 'averaged over q', data: curve(powder.get('field')), color: '#2c3e50' });
            else averaged();
        }
        while (chart.series.length) chart.series[0].remove(false);
        series.forEach((s) => chart.addSeries(s, false));
        chart.redraw(false);
        chart.reflow();
    }

    function exportAgr() {
        const sets = [];
        const results = getResults();
        results.forEach((r, i) => {
            if (!r) return;
            const lines = r.freqs.map((f, n) => ({ f, I: r.intensities[n] }));
            sets.push({ name: `geometry ${i + 1}: ${describeGeometry(r.g)}`, data: curve(lines) });
        });
        sets.push({ name: 'powder, TO only', data: curve(toLines()) });
        if (powder.has('field')) sets.push({ name: 'powder, averaged over q', data: curve(powder.get('field')) });
        let out = '# Grace project file\n# ZMO (Zn2Mo3O8) Raman spectra, LDA, FWHM 4 cm-1\n';
        out += '@    xaxis  label "Raman shift (cm\\S-1\\N)"\n@    yaxis  label "Intensity (arb. units)"\n';
        sets.forEach((s, i) => { out += `@    s${i} legend "${s.name.replace(/"/g, "'")}"\n`; });
        sets.forEach((s, i) => { out += `@target G0.S${i}\n@type xy\n${s.data.map(([x, y]) => `${x.toFixed(1)} ${y.toExponential(6)}`).join('\n')}\n&\n`; });
        const a = document.createElement('a');
        a.href = URL.createObjectURL(new Blob([out], { type: 'text/plain' }));
        a.download = 'ZMO_raman.agr';
        document.body.appendChild(a); a.click(); a.remove();
        setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    }

    el.querySelector('.geo-field').addEventListener('change', (ev) => { withField = ev.target.value === '1'; draw(); });
    el.querySelector('.geo-agr').addEventListener('click', exportAgr);
    el.querySelector('.geo-strong').addEventListener('click', onStrongest);
    return { element: el, draw };
}
