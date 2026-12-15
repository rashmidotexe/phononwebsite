/*
 * zumbadispersionsymmetry.js  —  symmetry analysis on the ZMO Dispersion tab
 *
 * Adds to the dispersion chart the little co-group of q along the path (top
 * axis), a tooltip with the irrep of each mode and an optional colouring of
 * the bands by irrep, pseudo-angular momentum, helicity, cycloidicity or l_z.
 * Under the chart a panel shows, for the selected mode, q, its little
 * co-group with the character table, the irrep and the angular-momentum
 * properties, and lists the operations of the little group; each one can be
 * played in the 3D viewer (zumbasymmetryview.js).
 *
 * The analysis itself is in zumbasymmetry.js. Path q-points are analysed in
 * the background once and shared by the 27 geometries (they differ only at
 * their own Gamma point, k = 0, which is analysed when it is loaded).
 *
 * Inspired by Atharv Maheshwari's phononwebsite fork (point groups along the
 * path, q-vector alignment, helical properties).
 */
import { CrystalSymmetry, irrepName, pointGroupName } from './zumbasymmetry.js';
import { SymmetryOperationView, describeOperation } from './zumbasymmetryview.js';

const stripTags = (s) => String(s).replace(/<[^>]+>/g, '');
const signed = (x, digits = 2) => {
    const text = Math.abs(x).toFixed(digits);
    if (Number(text) === 0) return text;
    return (x < 0 ? '−' : '+') + text;
};
const complexText = ([re, im]) => {
    const r = Math.abs(re) < 5e-3 ? 0 : re, i = Math.abs(im) < 5e-3 ? 0 : im;
    if (!i) return signed(r);
    if (!r) return `${signed(i)}i`;
    return `${signed(r)} ${i < 0 ? '−' : '+'} ${Math.abs(i).toFixed(2)}i`;
};
const GROUP_HTML = (name) => (name ? name.replace(/^C(\w+)$/, 'C<sub>$1</sub>') : '?');
const POINT_LABELS = { GAMMA: 'Γ', G: 'Γ' };
const pointLabel = (label) => POINT_LABELS[String(label).toUpperCase()] || label;

// ---------------------------------------------------------------- colouring
const IRREP_COLOURS = {
    'A1': '#0072B2', "A'": '#0072B2',
    'A2': '#E69F00', "A''": '#E69F00',
    'B1': '#009E73', 'B2': '#CC79A7',
    'E1': '#D55E00', 'E': '#D55E00', 'E2': '#56B4E9',
};
const MIXED_COLOUR = '#8c8c8c';
const PAM_COLOURS = { '-2': '#5e3c99', '-1': '#2166ac', '0': '#8c8c8c', '1': '#b2182b', '2': '#e08214', '3': '#1b7837' };
const BASE_GREY = '#c9ced6';

function mix(c1, c2, t) {
    const a = parseInt(c1.slice(1), 16), b = parseInt(c2.slice(1), 16);
    const ch = (v, s) => (v >> s) & 255;
    const out = [16, 8, 0].map((s) => Math.round(ch(a, s) + (ch(b, s) - ch(a, s)) * t));
    return '#' + out.map((v) => v.toString(16).padStart(2, '0')).join('');
}
const diverging = (v) => (v < 0 ? mix('#f2f2f2', '#2166ac', Math.min(1, -v)) : mix('#f2f2f2', '#b2182b', Math.min(1, v)));
const sequential = (v) => mix('#ece7f2', '#54278f', Math.max(0, Math.min(1, v)));

export const COLOUR_MODES = {
    none: { label: 'none' },
    irrep: {
        label: 'irrep',
        categorical: true,
        value: (a, n) => {
            const name = irrepName(a, n);
            return name ? stripTags(name) : null;
        },
        colour: (key) => IRREP_COLOURS[key] || MIXED_COLOUR,
    },
    pam: {
        label: 'pseudo-angular momentum m',
        categorical: true,
        value: (a, n) => (a.modes[n].pam === null || !a.modes[n].pamExact ? null : String(a.modes[n].pam)),
        colour: (key) => PAM_COLOURS[key] || MIXED_COLOUR,
    },
    helicity: {
        label: 'helicity l·q̂ (ħ)',
        range: [-1, 1],
        value: (a, n) => a.modes[n].helicity,
        colour: diverging,
    },
    cycloidicity: {
        label: 'cycloidicity |q̂ × l| (ħ)',
        range: [0, 1],
        value: (a, n) => a.modes[n].cycloidicity,
        colour: sequential,
    },
    lz: {
        label: 'l<sub>z</sub> along c (ħ)',
        range: [-1, 1],
        value: (a, n) => a.modes[n].l[2],
        colour: diverging,
    },
};

const NOTES = `
<p><b>Little co-group.</b> The point operations R of P6<sub>3</sub>mc (#186, 6mm) that leave q unchanged up to a reciprocal lattice vector. It is C<sub>6v</sub> on Γ–A, C<sub>2v</sub> at M and L, C<sub>3v</sub> at K and H and C<sub>s</sub> on the other lines. The top axis of the chart gives it at the high-symmetry points and on each line.</p>
<p><b>Irrep.</b> Each eigenvector e (displacement × √m) is projected on the irreducible representations, w<sub>Γ</sub> = d<sub>Γ</sub>/|G| Σ<sub>g</sub> χ<sub>Γ</sub>(g)* ⟨e|D(g)|e⟩, with D(g) the operation {R|t} acting on the mode (gauge e<sup>2πi q·t</sup>, so the screw and glide translations of P6<sub>3</sub>mc give an ordinary representation). The weight is 1 for a pure irrep.</p>
<p><b>Degenerate modes.</b> A degenerate set is first rotated to the eigenbasis of the rotation C<sub>n</sub> about c (circular modes), or of a mirror without one. The properties below refer to that basis, and the 3D view animates it when "circular basis" is ticked. On the k<sub>z</sub> = π/c plane (A, L, H) time reversal and the 6<sub>3</sub> screw make all bands pairwise degenerate. At H the pair can join two irreps (A<sub>1</sub> ⊕ A<sub>2</sub>) and is labelled by its content.</p>
<p><b>Classes.</b> In C<sub>6v</sub>, σ<sub>v</sub> are the true mirrors (m of P6<sub>3</sub>mc) and σ<sub>d</sub> the c-glides. In C<sub>2v</sub>, x is along q and z along c, so σ<sub>v</sub>(xz) is the plane that contains q. The C<sub>s</sub> plane contains c.</p>
<p><b>Angular momentum.</b> l = Σ<sub>κ</sub> Im(e<sub>κ</sub>* × e<sub>κ</sub>) in units of ħ (|l| ≤ 1; ±1 for fully circular motion). Helicity is l·q̂, the part along the wavevector; cycloidicity is |q̂ × l|, the part across it. Both vanish at q = 0 by definition. The pseudo-angular momentum m comes from the C<sub>n</sub> eigenvalue e<sup>−2πi m/n</sup> and is defined only where the little group has a rotation about c.</p>
<p><b>Operations.</b> Selecting an operation plays it on the supercell: ghost atoms and arrows keep the starting pattern, the axis or plane is drawn at its copy nearest the centre. At the end the crystal is mapped on itself and the mode on ⟨e|D(g)|e⟩ times itself (for a non-degenerate mode). The supercell shows the real part of the vibration at phase 0.</p>
<p><b>Γ of the geometry.</b> The first point (k = 1) is the Γ point of the selected Porto geometry, with its LO–TO splitting; its q arrow in the 3D view points along the phonon propagation direction of that geometry.</p>`;

export function installDispersionSymmetry({ page, chart, viewer, panel, gammaDirection = null }) {
    const opView = new SymmetryOperationView(viewer);
    const cache = new WeakMap();           // phonon.vec[k] -> analysis
    let dispersion = null;
    let sym = null;
    let symPhonon = null;
    let colourMode = 'none';
    let circularBasis = true;
    let queue = [];
    let queuePhonon = null;
    let timer = null;
    let renderPending = false;
    let currentOp = null;

    // ------------------------------------------------------------ analysis
    function symmetryFor(phonon) {
        if (!dispersion || !dispersion.symmetry || !dispersion.masses || !phonon || !phonon.lat) return null;
        if (sym && symPhonon && symPhonon.lat === phonon.lat) return sym;
        try {
            sym = new CrystalSymmetry({
                lattice: phonon.lat,
                positions: phonon.atom_pos_red,
                masses: dispersion.masses,
                rotations: dispersion.symmetry.rotations,
                translations: dispersion.symmetry.translations,
            });
            symPhonon = phonon;
        } catch (err) {
            console.error('Symmetry analysis unavailable:', err);
            sym = null;
        }
        return sym;
    }

    function analysisAt(phonon, k, compute = true) {
        const vec = phonon && phonon.vec && phonon.vec[k];
        if (!vec || !vec.length) return null;
        let a = cache.get(vec);
        if (!a && compute) {
            const s = symmetryFor(phonon);
            if (!s) return null;
            a = s.analyse(phonon.kpoints[k], vec, phonon.eigenvalues[k]);
            cache.set(vec, a);
        }
        return a || null;
    }

    function pending(phonon) {
        if (!phonon || !phonon.vec) return 0;
        let missing = 0;
        for (let k = 0; k < phonon.vec.length; k++) if (phonon.vec[k] && !cache.has(phonon.vec[k])) missing += 1;
        return missing;
    }

    function startBackground(phonon) {
        if (queuePhonon === phonon) return;
        queuePhonon = phonon;
        queue = [];
        for (let k = 0; k < (phonon.vec || []).length; k++) if (phonon.vec[k] && !cache.has(phonon.vec[k])) queue.push(k);
        if (timer) clearTimeout(timer);
        if (!queue.length) return;
        const total = queue.length;
        const step = () => {
            timer = null;
            if (queuePhonon !== phonon) return;
            const t0 = performance.now();
            while (queue.length && performance.now() - t0 < 12) analysisAt(phonon, queue.shift());
            setStatus(queue.length ? `analysing the path… ${Math.round(100 * (1 - queue.length / total))}%` : '');
            if (queue.length) {
                timer = setTimeout(step, 0);
            } else if (page.phonon === phonon) {
                if (colourMode !== 'none') redrawChart();
                scheduleRender();
            }
        };
        timer = setTimeout(step, 0);
    }

    // ---------------------------------------------------------------- chart
    function groupLabels(phonon) {
        const s = symmetryFor(phonon);
        if (!s || !phonon.highsym_qpts) return new Map();
        const dists = Object.keys(phonon.highsym_qpts).map(Number).filter(Number.isFinite).sort((a, b) => a - b);
        const labels = new Map();
        const groupAtDistance = (x) => {
            let best = 0;
            phonon.distances.forEach((d, k) => { if (Math.abs(d - x) < Math.abs(phonon.distances[best] - x)) best = k; });
            const q = phonon.kpoints[best];
            const ops = s.littleGroup(q);
            return { name: GROUP_HTML(pointGroupName(ops)), k: best };
        };
        dists.forEach((x) => labels.set(x, `<b>${groupAtDistance(x).name}</b>`));
        for (let i = 0; i + 1 < dists.length; i++) {
            if (dists[i + 1] - dists[i] < 1e-6) continue;
            const mid = 0.5 * (dists[i] + dists[i + 1]);
            labels.set(mid, groupAtDistance(mid).name);
        }
        return labels;
    }

    function colourSeries(phonon) {
        const mode = COLOUR_MODES[colourMode];
        if (!mode || !mode.value) return [];
        const buckets = new Map();
        for (let k = 0; k < phonon.eigenvalues.length; k++) {
            const a = analysisAt(phonon, k, false);
            if (!a) continue;
            const x = phonon.distances[k];
            for (let n = 0; n < a.modes.length; n++) {
                let v = mode.value(a, n);
                if (v === null || v === undefined || Number.isNaN(v)) continue;
                let key = v;
                if (!mode.categorical) {
                    if (Math.abs(v) < 0.05) continue;           // leave near-zero values on the grey bands
                    key = (Math.round(v * 10) / 10).toFixed(1);
                }
                if (!buckets.has(key)) buckets.set(key, []);
                buckets.get(key).push([x, phonon.eigenvalues[k][n]]);
            }
        }
        return [...buckets.entries()].map(([key, data]) => ({
            type: 'scatter',
            name: `symmetry ${key}`,
            isSymmetrySeries: true,
            color: mode.categorical ? mode.colour(key) : mode.colour(Number(key)),
            data,
            turboThreshold: 0,
            marker: { radius: 2.6, symbol: 'circle', lineWidth: 0 },
            enableMouseTracking: false,
            showInLegend: false,
            zIndex: 6,
            states: { inactive: { opacity: 1 }, hover: { enabled: false } },
        }));
    }

    function tooltipFormatter() {
        const phonon = page.phonon;
        const k = this.point && this.point.options ? this.point.options.kIndex : null;
        const n = this.series && this.series.options ? this.series.options.bandIndex : null;
        let html = `${(Math.round(this.y * 100) / 100)} cm<sup>-1</sup>`;
        if (!phonon || !Number.isFinite(k) || !Number.isFinite(n)) return html;
        const a = analysisAt(phonon, k, false);
        if (!a) return html;
        const m = a.modes[n];
        const name = irrepName(a, n);
        html += `<br>${GROUP_HTML(a.groupName)}${name ? ' · ' + name : ''}`;
        if (m.pam !== null && m.pamExact) html += ` · m = ${signed(m.pam, 0)}`;
        if (a.qhat) html += `<br>l·q̂ ${signed(m.helicity)} · |q̂×l| ${m.cycloidicity.toFixed(2)}`;
        return html;
    }

    chart.chartOptionsHook = (options, phonon) => {
        if (!symmetryFor(phonon)) return options;
        analysisAt(phonon, phonon.gamma_index || 0);     // the geometry's own Gamma, now
        startBackground(phonon);

        const labels = groupLabels(phonon);
        const out = { ...options };
        out.xAxis = [
            { ...options.xAxis, crosshair: { color: '#b8c0cc', dashStyle: 'Dash', width: 1 } },
            {
                linkedTo: 0,
                opposite: true,
                tickPositions: [...labels.keys()].sort((a, b) => a - b),
                lineWidth: 0,
                tickLength: 0,
                gridLineWidth: 0,
                title: { text: null },
                labels: {
                    useHTML: true,
                    style: { fontSize: '11px', color: '#4b5563' },
                    formatter() {
                        const label = labels.get(this.value) || '';
                        // the line groups (between the points) only when there is room
                        if (!label.startsWith('<b>') && this.axis && this.axis.len < 600) return '';
                        return label;
                    },
                },
            },
        ];
        out.tooltip = { ...(options.tooltip || {}), useHTML: true, formatter: tooltipFormatter };
        out.chart = { ...(options.chart || {}), marginTop: 34 };
        if (colourMode !== 'none' && !chart.showModeWeights) {
            out.series = options.series
                .map((s) => (s.isWeightSeries || s.isLegendSeries ? s : { ...s, color: BASE_GREY }))
                .concat(colourSeries(phonon));
        }
        return out;
    };

    function redrawChart() {
        if (!chart.phonon || !chart.chart) return;
        chart.update(chart.phonon, chart.currentOptions || {});
        if (chart.selectModePoint && page.phonon) chart.selectModePoint(page.phonon, page.k, page.n);
    }

    // ------------------------------------------------- circular basis in 3D
    function adaptedDisplacement(phonon, k, n) {
        const a = analysisAt(phonon, k);
        if (!a || !a.modes[n] || a.modes[n].degeneracy < 2 || !sym) return null;
        const raw = phonon.vec[k][n];
        const e = a.modes[n].vector;
        const u = e.map((atom, i) => atom.map(([r, im]) => [r / Math.sqrt(sym.masses[i]), im / Math.sqrt(sym.masses[i])]));
        const normOf = (v) => Math.sqrt(v.reduce((s, atom) => s + atom.reduce((t, [r, im]) => t + r * r + im * im, 0), 0));
        const f = normOf(raw) / (normOf(u) || 1);
        return u.map((atom) => atom.map(([r, im]) => [r * f, im * f]));
    }

    const originalGetVibrations = page.getVibrations.bind(page);
    page.getVibrations = function (nx, ny, nz) {
        const phonon = page.phonon;
        let swapped = null;
        if (circularBasis && phonon && phonon.vec && phonon.vec[page.k] && symmetryFor(phonon)) {
            swapped = adaptedDisplacement(phonon, page.k, page.n);
        }
        let result;
        if (swapped) {
            const row = phonon.vec[page.k];
            const saved = row[page.n];
            row[page.n] = swapped;
            try { result = originalGetVibrations(nx, ny, nz); } finally { row[page.n] = saved; }
        } else {
            result = originalGetVibrations(nx, ny, nz);
        }
        scheduleRender();
        return result;
    };

    // q arrow and q cameras in the 3D view
    viewer.showQVectorHud = true;
    viewer.qDirectionHook = (k) => {
        const phonon = page.phonon;
        const s = symmetryFor(phonon);
        if (!phonon || !s || !phonon.kpoints[k]) return null;
        const qhat = s.qHat(phonon.kpoints[k]);
        if (qhat) return qhat;
        if (k === (phonon.gamma_index || 0) && gammaDirection) {
            const axis = gammaDirection();
            if (Array.isArray(axis)) return axis;
            return { x: [1, 0, 0], y: [0, 1, 0], z: [0, 0, 1] }[axis] || null;
        }
        return null;
    };

    // ---------------------------------------------------------------- panel
    panel.innerHTML = `
        <div class="sym-head">
            <span class="sym-title">Symmetry</span>
            <label>Colour bands by
                <select class="sym-colour">${Object.entries(COLOUR_MODES).map(([k, m]) => `<option value="${k}">${stripTags(m.label)}</option>`).join('')}</select>
            </label>
            <span class="sym-legend"></span>
            <label class="sym-circ" title="Animate degenerate modes in the eigenbasis of the rotation about c (circular modes)">
                <input type="checkbox" class="sym-circular" checked> circular basis
            </label>
            <span class="sym-status"></span>
        </div>
        <div class="sym-body">
            <div class="sym-summary"></div>
            <div class="sym-table"></div>
            <div class="sym-ops"></div>
            <div class="sym-opbar" hidden>
                <button type="button" class="sym-play" aria-label="Play or pause">❚❚</button>
                <input type="range" class="sym-slider" min="0" max="1" step="0.01" value="0" aria-label="Progress of the operation">
                <button type="button" class="sym-close">close</button>
                <div class="sym-optext"></div>
            </div>
            <details class="sym-notes"><summary>Definitions and conventions</summary>${NOTES}</details>
        </div>`;
    const $ = (sel) => panel.querySelector(sel);
    const colourSelect = $('.sym-colour');
    const slider = $('.sym-slider');
    const playButton = $('.sym-play');

    colourSelect.addEventListener('change', () => {
        colourMode = colourSelect.value;
        renderLegend();
        redrawChart();
    });
    $('.sym-circular').addEventListener('change', (ev) => {
        circularBasis = ev.target.checked;
        if (page.phonon) page.selectModeByBandIndex(page.k, page.n, false);
    });
    slider.addEventListener('input', () => {
        const s = Number(slider.value);       // pausing resets the slider to the clock
        opView.pause();
        opView.setProgress(s);
    });
    playButton.addEventListener('click', () => (opView.playing ? opView.pause() : opView.play()));
    $('.sym-close').addEventListener('click', closeOperation);
    opView.onProgress = (s, playing) => {
        slider.value = String(s);
        playButton.textContent = playing ? '❚❚' : '▶';
    };

    function setStatus(text) {
        $('.sym-status').textContent = text;
    }

    function renderLegend() {
        const mode = COLOUR_MODES[colourMode];
        const el = $('.sym-legend');
        if (!mode || !mode.value) { el.innerHTML = ''; return; }
        if (mode.categorical) {
            const keys = colourMode === 'irrep'
                ? ['A1 / A\'', 'A2 / A\'\'', 'B1', 'B2', 'E1 / E', 'E2']
                : ['-2', '-1', '0', '1', '2', '3'];
            const colourKey = (key) => (colourMode === 'irrep' ? key.split(' / ')[0] : key);
            el.innerHTML = keys.map((key) => `<span class="sym-chip"><i style="background:${mode.colour(colourKey(key))}"></i>${key}</span>`).join('')
                + (colourMode === 'irrep' ? `<span class="sym-chip"><i style="background:${MIXED_COLOUR}"></i>mixed</span>` : '');
        } else {
            const [lo, hi] = mode.range;
            const stops = Array.from({ length: 11 }, (_, i) => mode.colour(lo + (hi - lo) * i / 10)).join(',');
            el.innerHTML = `<span class="sym-bar-label">${lo}</span><span class="sym-bar" style="background:linear-gradient(90deg,${stops})"></span><span class="sym-bar-label">${hi}</span>`;
        }
    }

    function scheduleRender() {
        if (renderPending) return;
        renderPending = true;
        setTimeout(() => { renderPending = false; render(); }, 0);
    }

    function closeOperation() {
        currentOp = null;
        opView.hide();
        $('.sym-opbar').hidden = true;
        panel.querySelectorAll('.sym-op').forEach((b) => b.classList.remove('sym-op-active'));
    }

    function render() {
        const phonon = page.phonon;
        const summary = $('.sym-summary');
        if (!phonon || !symmetryFor(phonon)) {
            summary.innerHTML = '<p class="sym-muted">No symmetry data for this structure.</p>';
            $('.sym-table').innerHTML = '';
            $('.sym-ops').innerHTML = '';
            return;
        }
        const k = page.k, n = page.n;
        const a = analysisAt(phonon, k);
        if (!a || !a.modes[n]) return;
        const m = a.modes[n];
        const q = phonon.kpoints[k];
        const label = phonon.highsym_qpts && phonon.highsym_qpts[phonon.distances[k]];
        const isGeometryGamma = k === (phonon.gamma_index || 0);
        const name = irrepName(a, n);
        const freq = Math.abs(phonon.eigenvalues[k][n]) < 5e-3 ? 0 : phonon.eigenvalues[k][n];

        const where = isGeometryGamma ? 'Γ of this geometry' : label ? pointLabel(label) : '';
        const rows = [];
        rows.push(['q (reduced)', `(${q.map((x) => Number(x).toFixed(4)).join(', ')})${where ? ` <span class="sym-pt">${where}</span>` : ''}`]);
        rows.push(['Little co-group', `${GROUP_HTML(a.groupName)} (${a.ops.length} operations)${a.representationOk ? '' : ' <span class="sym-warn">representation check failed</span>'}`]);
        rows.push(['Mode', `band ${page.getEnergyOrderFromBandIndex(k, n) + 1}, ${freq.toFixed(2)} cm<sup>-1</sup>${m.degeneracy > 1 ? `, ${m.degeneracy}-fold degenerate` : ''}`]);
        if (name) rows.push(['Irrep', `<b>${name}</b> <span class="sym-muted">(weight ${m.weight.toFixed(2)})</span>`]);
        if (m.pam !== null) rows.push(['Pseudo-angular momentum', m.pamExact ? `m = ${signed(m.pam, 0)} <span class="sym-muted">(C<sub>${a.principal}</sub> eigenvalue)</span>` : '<span class="sym-muted">not an eigenmode of C<sub>n</sub></span>']);
        rows.push(['Angular momentum l', `(${m.l.map((x) => signed(x)).join(', ')}) ħ, |l| = ${Math.hypot(...m.l).toFixed(2)}`]);
        if (a.qhat) {
            rows.push(['Helicity l·q̂', `${signed(m.helicity)} ħ`]);
            rows.push(['Cycloidicity |q̂ × l|', `${m.cycloidicity.toFixed(2)} ħ`]);
        }
        summary.innerHTML = `<table class="sym-props">${rows.map(([h, v]) => `<tr><th>${h}</th><td>${v}</td></tr>`).join('')}</table>`
            + (m.degeneracy > 1 ? `<p class="sym-muted">Values for the symmetry-adapted partner of the degenerate set${circularBasis ? ', which the 3D view animates' : ''}.</p>` : '');

        renderTable(a, n, isGeometryGamma || Math.hypot(...q) < 1e-8);
        renderOps(a, n);
    }

    function renderTable(a, n, atGamma) {
        const el = $('.sym-table');
        if (!a.table || !a.representationOk) { el.innerHTML = ''; return; }
        const t = a.table;
        const m = a.modes[n];
        // character of the degenerate set: trace of D(g) over the set, per class
        const setChars = t.classes.map((_, c) => {
            let sum = 0, count = 0;
            a.ops.forEach((op, g) => {
                if (a.classOf[g] !== c) return;
                sum += m.partners.reduce((acc, p) => acc + a.modes[p].chars[g][0], 0);
                count += 1;
            });
            return count ? sum / count : 0;
        });
        // the mode's irrep, and lighter the other irreps of its degenerate set
        const own = m.weight > 0.9 ? m.irrep : null;
        const content = new Set(m.content || []);
        const showActivity = atGamma && t.irreps.some((ir) => ir.raman || ir.ir);
        const head = t.classes.map((c, i) => `<th class="sym-class" data-class="${i}" title="Play an operation of this class">${c}</th>`).join('');
        const body = t.irreps.map((ir, i) => `<tr class="${i === own ? 'sym-row-active' : content.has(i) ? 'sym-row-set' : ''}"><th>${ir.name}</th>${ir.chars.map((x) => `<td>${x}</td>`).join('')}<td class="sym-basis">${ir.basis || ''}</td>${showActivity ? `<td>${[ir.raman ? 'Raman' : '', ir.ir ? 'IR' : ''].filter(Boolean).join(', ')}</td>` : ''}</tr>`).join('');
        const chiRow = `<tr class="sym-chi"><th title="Trace of D(g) over the degenerate set of the selected mode">χ (mode)</th>${setChars.map((x) => `<td>${Math.abs(x) < 5e-3 ? '0' : x.toFixed(2).replace(/\.00$/, '')}</td>`).join('')}<td></td>${showActivity ? '<td></td>' : ''}</tr>`;
        el.innerHTML = `<table class="sym-ct"><thead><tr><th>${GROUP_HTML(a.groupName)}</th>${head}<th>basis</th>${showActivity ? '<th>activity</th>' : ''}</tr></thead><tbody>${body}${chiRow}</tbody></table>`;
        el.querySelectorAll('.sym-class').forEach((th) => th.addEventListener('click', () => {
            const c = Number(th.dataset.class);
            const g = a.ops.findIndex((op, j) => a.classOf[j] === c && !(op.det > 0 && op.order === 0));
            if (g >= 0) showOperation(a, g);
        }));
    }

    function renderOps(a, n) {
        const el = $('.sym-ops');
        const lattice = page.phonon.lat;
        el.innerHTML = '<span class="sym-ops-label">Operations of the little group:</span> ' + a.ops.map((op, g) => {
            const d = describeOperation(op, lattice);
            const cls = a.table ? stripTags(a.table.classes[a.classOf[g]]) : '';
            const active = currentOp && currentOp.index === op.index ? ' sym-op-active' : '';
            return `<button type="button" class="sym-op${active}" data-op="${g}" title="${d.text}${cls ? ` (class ${cls})` : ''}">${d.symbol}</button>`;
        }).join('');
        el.querySelectorAll('.sym-op').forEach((b) => b.addEventListener('click', () => showOperation(a, Number(b.dataset.op))));
        if (currentOp) {
            const g = a.ops.findIndex((op) => op.index === currentOp.index);
            if (g >= 0) {
                updateOpText(a, n, g);
                opView.refresh();
            } else {
                closeOperation();
            }
        }
    }

    function updateOpText(a, n, g) {
        const op = a.ops[g];
        const d = describeOperation(op, page.phonon.lat);
        const m = a.modes[n];
        const value = m.chars[g];
        const modulus = Math.hypot(...value);
        let meaning = '';
        if (m.degeneracy === 1 || (m.weight > 0.9 && a.table && a.table.irreps[m.irrep].chars[0] === 1)) {
            meaning = modulus > 0.95 ? 'the mode is mapped onto itself times this number' : '';
        } else if (modulus < 0.95) {
            meaning = 'the mode is mixed with its degenerate partner';
        } else {
            meaning = 'this partner is an eigenmode of the operation';
        }
        $('.sym-optext').innerHTML = `<b>${d.symbol}</b>: ${d.text}. ⟨e|D(g)|e⟩ = ${complexText(value)}${meaning ? ` (${meaning})` : ''}.`;
    }

    function showOperation(a, g) {
        const op = a.ops[g];
        currentOp = op;
        $('.sym-opbar').hidden = false;
        panel.querySelectorAll('.sym-op').forEach((b) => b.classList.toggle('sym-op-active', Number(b.dataset.op) === g));
        updateOpText(a, page.n, g);
        if (op.det > 0 && op.order === 0) {
            opView.hide();
            currentOp = op;
            return;
        }
        opView.show(op, page.phonon.lat);
    }

    renderLegend();

    return {
        setDispersion(disp) {
            dispersion = disp;
        },
        // the panel is shown in the Dispersion view only
        setVisible(visible) {
            panel.style.display = visible ? '' : 'none';
            if (!visible) closeOperation();
        },
        render,
    };
}
