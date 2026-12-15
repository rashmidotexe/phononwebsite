/*
 * zumbamain.js  —  entry point for zumba.html
 *
 * Two scattering geometries of any orientation (zumbageometry.js): the
 * light direction (theta, phi) and the two polarization angles are set with
 * sliders, and the modes are computed for q along the light, so polar modes
 * are TO, LO or mixed. Geometry 1 drives the lattice animation, the Raman
 * spectrum and the mode table; geometry 2 is the orange dashed overlay.
 * Symmetry labels come from projecting each mode on the C6v irreps.
 *
 * Resonance tab: exciton-phonon resonant Raman vs excitation energy
 * (zumbaresonance.js), with its own Porto dropdown in place of the
 * Geometry 1/2 panels while it is shown.
 */

import $ from 'jquery';
import * as THREE from 'three';
import Highcharts from 'highcharts';
import jsyaml from 'js-yaml';
import Detector from '../libs/Detector.js';
import '../libs/CCapture.js';
import GIFLib from '../libs/gif.js';
import { Complex } from './legacycomplex.js';

if (THREE.ColorManagement && typeof THREE.ColorManagement.enabled === 'boolean') {
    THREE.ColorManagement.enabled = false;
}
function resolveGifConstructor(mod) {
    if (typeof mod === 'function')                { return mod; }
    if (mod && typeof mod.default === 'function') { return mod.default; }
    if (mod && typeof mod.GIF === 'function')     { return mod.GIF; }
    return null;
}
globalThis.THREE      = THREE;
globalThis.$          = $;
globalThis.jQuery     = $;
globalThis.Highcharts = Highcharts;
globalThis.Complex    = Complex;
globalThis.jsyaml     = jsyaml;
globalThis.GIF        = resolveGifConstructor(GIFLib);

import { ZumbaDB }    from './zumbadb.js';
import { PhononJson } from './phononjson.js';
import { VibCrystal, PhononHighcharts, PhononWebpage } from './phononwebsite.js';
import { ResonanceView } from './zumbaresonance.js';
import { installResonanceTab } from './zumbaresonancetab.js';
import { installDispersionSymmetry } from './zumbadispersionsymmetry.js';
import {
    GeometryModel, installGeometryControls, installSketch, createRamanExtras,
    describeGeometry, anglesFor, geometryVectors, characterText,
} from './zumbageometry.js';

function makeFilename(pol, ei, es) {
    return `zumbadb/ZMO_pol_${pol}_ei_${ei}_es_${es}.json`;
}

// The full-path dispersion (matdyn) is one file shared by the 27 geometries;
// its vectors are decoded once.
const DISPERSION_URL = 'zumbadb/ZMO_dispersion.json';
let dispersionPromise = null;
function loadDispersion() {
    if (!dispersionPromise) {
        dispersionPromise = fetch(DISPERSION_URL)
            .then(res => res.json())
            .then(data => ({ ...data, vectors: new PhononJson().decodeCompressedVectors(data.vectors_compressed) }))
            .catch(err => { console.error('Could not load the dispersion:', err); return null; });
    }
    return dispersionPromise;
}

// The geometry's own Gamma point (its LO-TO frequencies, Raman intensities and
// symmetries) goes first as gamma_index 0, in a line segment of its own, so it
// shows as points at x = 0 ahead of the dispersion path.
function withDispersion(geom, disp) {
    if (!disp || !disp.vectors) return geom;
    const gi = geom.gamma_index || 0;
    return {
        ...geom,
        qpoints:      [geom.qpoints[gi], ...disp.qpoints],
        distances:    [0, ...disp.distances],
        eigenvalues:  [geom.eigenvalues[gi], ...disp.eigenvalues],
        vectors:      [geom.vectors[gi], ...disp.vectors],
        highsym_qpts: disp.highsym_qpts.map(([i, label]) => [i + 1, label]),
        line_breaks:  [[0, 1], ...(disp.line_breaks || [[0, disp.qpoints.length]]).map(([a, b]) => [a + 1, b + 1])],
        gamma_index:  0,
    };
}

function getModeSymmetry() {
    return g1Result ? g1Result.labels : [];
}
const isActive = (n) => !!(g1Result && g1Result.active[n]);

function formatSymLabel(sym) {
    if (!sym || sym === '?') return '?';
    if (sym.toLowerCase() === 'dark') return 'Silent';
    return sym.replace(/_(\w+)/, '<sub>$1</sub>');
}

const v = new VibCrystal($('#vibcrystal'));
const d = new PhononHighcharts($('#highcharts'), $('#raman-spectrum'));
const p = new PhononWebpage(v, d);
// the 27 geometries are one material: keep a Raman-tab zoom across them
p.keepRamanZoom = true;

p.setMaterialsList(        $('#mat')              );
p.setMaterialsFilterInput( $('#materials_filter') );
p.setReferencesList(       $('#ref')              );
p.setAtomPositions(        $('#atompos')          );
p.setLattice(              $('#lattice')          );
p.setRepetitionsInput(     $('#nx'), $('#ny'), $('#nz') );
p.setModeSelectionInput(   $('#kindex'), $('#nindex'), $('#modeselect') );
p.setModeWeightsToggle(    $('#mode_weights_plot') );
p.setUpdateButton(         $('#update')           );
p.setFileInput(            $('#file-input')       );
p.setTitle(                $('#name')             );

v.setCameraDirectionButton($('#camerax'), 'x');
v.setCameraDirectionButton($('#cameray'), 'y');
v.setCameraDirectionButton($('#cameraz'), 'z');
v.setCameraDirectionButton($('#cameraq'), 'q');
v.setCameraDirectionButton($('#cameraqperp'), 'q-perp');
v.setDisplayCombo(        $('#displaystyle')            );
v.setCellCheckbox(        $('#drawcell')                );
v.setShadingCheckbox(     $('#drawshading')             );
v.setWebmButton(          $('#webmbutton')              );
v.setGifButton(           $('#gifbutton')               );
v.setArrowsCheckbox(      $('#drawvectors')             );
v.setArrowsInput(         $('#vectors_amplitude_range') );
v.setSpeedInput(          $('#speed_range')             );
v.setAmplitudeInput(      $('#amplitude_box'), $('#amplitude_range') );
v.setPlayPause(           $('#playpause')               );
v.setAdvancedAppearanceControls(
    $('#appearance_atom_list'), $('#displaystyle'),
    $('#atom_color_input'),     $('#arrow_color_input'),
    $('#bond_color_input'),     $('#bond_color_by_atom_checkbox'),
    $('#atom_radius_input'),    $('#bond_radius_input'),
    $('#arrow_radius_input'),   $('#bond_rules_list'),
    $('#bond_add_atom_a'),      $('#bond_add_atom_b'),
    $('#bond_add_cutoff_input'),
    $('#bond_add_button'),
    $('#appearance_reset_atom_button'),
    $('#appearance_reset_bonds_button'),
    $('#appearance_reset_vectors_button'),
);
v.setAppearanceUpdatedCallback(() => p.refreshAppearanceUI());

if (!Detector.webgl) { Detector.addGetWebGLMessage(); }

let comparisonPhonon = null;
let comparisonLabel  = null;
let showGeometry2    = true;

// the two geometries (angles in degrees) and their computed modes
const g1 = anglesFor('x', 'y', 'y');
const g2 = anglesFor('x', 'z', 'z');
let g1Result = null, g2Result = null;
let env = null;          // {model, disp, template} once loaded
let extras = null;       // powder spectrum, export and notes under the table

function computeRamanCurve(phonon) {
    if (!phonon || !phonon.raman_intensities) return null;
    const gi  = phonon.gamma_index || 0;
    const frq = phonon.eigenvalues[gi];
    const int = phonon.raman_intensities;
    const g   = 2.0;
    const maxF = Math.max(...frq) + 50;

    let hasIntensity = false;
    for (let i = 0; i < frq.length; i++) {
        if (int[i] > 0) { hasIntensity = true; break; }
    }
    if (!hasIntensity) return null;

    const data = [];
    for (let w = 0; w < maxF; w++) {
        let I = 0;
        for (let i = 0; i < frq.length; i++) {
            if (int[i] > 0) {
                const dw = w - frq[i];
                I += int[i] * g * g / (dw * dw + g * g);
            }
        }
        data.push([w, I]);
    }
    return data;
}

function overlayComparisonRaman() {
    if (typeof Highcharts === 'undefined') return;
    const chart = Highcharts.charts.find(
        c => c && c.renderTo && c.renderTo.id === 'raman-spectrum-chart'
    );
    if (!chart) return;

    const old = chart.series.find(s => s.options._isComparison);
    if (old) old.remove(false);

    if (!comparisonPhonon || !showGeometry2) { chart.redraw(); return; }

    const data = computeRamanCurve(comparisonPhonon);
    if (!data) { chart.redraw(); return; }

    chart.addSeries({
        _isComparison: true,
        name:      'Geometry 2: ' + (comparisonLabel || ''),
        type:      'line',
        data:      data,
        color:     '#e67e22',
        dashStyle: 'ShortDash',
        marker:    { enabled: false },
        enableMouseTracking: false,
    }, true);
}

function fixActiveModesDots() {
    if (typeof Highcharts === 'undefined') return;
    const chart = Highcharts.charts.find(c => c && c.renderTo && c.renderTo.id === 'raman-spectrum-chart');
    if (!chart) return;

    const phonon = p.phonon;
    if (!phonon || !phonon.eigenvalues) return;
    
    const gi  = phonon.gamma_index || 0;
    const frq = phonon.eigenvalues[gi];
    if (!frq) return;

    chart.series.forEach(s => {
        if (s.options._isComparison || s.options.isWeightSeries || s.options.isLegendSeries) return;
        if (s.type !== 'scatter' && !(s.options && s.options.type === 'scatter')) return;

        s.points.forEach(point => {
            // Each point already carries its own mode index (set when the
            // series was built in plotRaman()); matching by closest
            // frequency instead was fragile whenever two modes of different
            // symmetry land within 0.1 cm-1 of each other.
            const modeIdx = point.modeIndex;

            if (modeIdx !== undefined && modeIdx !== null) {
                const show = isActive(modeIdx);

                point.update({
                    marker: {
                        radius:    show ? 4 : 1,
                        symbol:    'diamond',
                        fillColor: show ? '#e74c3c' : '#000000',
                        lineColor: show ? '#c0392b' : '#333333',
                        lineWidth: 1,
                        enabled:   true
                    }
                }, false);
            }
        });
    });

    chart.redraw();
}

function rebuildRamanTable() {
    const wrapper = document.getElementById('raman-table-container');
    if (!wrapper) return false;

    const phonon = p.phonon;
    if (!phonon) return false;

    const gi    = phonon.gamma_index || 0;
    const freqs = phonon.eigenvalues[gi];
    const int1  = phonon.raman_intensities;    
    if (!freqs) return false;

    const int2 = (comparisonPhonon && comparisonPhonon.raman_intensities)
        ? comparisonPhonon.raman_intensities
        : null;

    const symLabels = getModeSymmetry();

    let maxI1 = 0, maxI2 = 0;
    if (int1) { for (let i = 0; i < int1.length; i++) { if (int1[i] > maxI1) maxI1 = int1[i]; } }
    if (int2) { for (let i = 0; i < int2.length; i++) { if (int2[i] > maxI2) maxI2 = int2[i]; } }

    const rows = freqs.map((f, i) => ({ f, i })).sort((a, b) => a.f - b.f);

    const g1Porto  = describeGeometry(g1);
    const g1Header = `Intensity<br><small style="font-weight:normal">${g1Porto}</small>`;
    const g2Header = comparisonLabel
        ? `Intensity<br><small style="font-weight:normal">${comparisonLabel}</small>`
        : 'Intensity (G2)';

    const thStyle = 'padding:10px; text-align:center; background:#2c3e50; color:white;';
    const tdStyle = 'padding:8px; text-align:center;';

    let bodyRows = rows.map(({ f, i }, rowIdx) => {
        const sym      = symLabels[i] || '?';
        const active   = isActive(i);
        const bg       = active ? '#fff3f3' : (rowIdx % 2 === 0 ? '#f9f9f9' : 'white');

        const freqCell = `<td style="${tdStyle}">
            <span style="color:#3498db;text-decoration:underline;cursor:pointer;font-weight:bold;"
                  onclick="window.app.selectModeByBandIndex(${gi}, ${i})"
                  title="Visualize this phonon mode">
                ${f.toFixed(2)}
            </span>
        </td>`;

        const i1 = (int1 && int1[i] > 0 && maxI1 > 0) ? (int1[i] / maxI1).toFixed(3) : '—';
        const i2 = int2
            ? ((int2[i] > 0 && maxI2 > 0) ? (int2[i] / maxI2).toFixed(3) : '—')
            : '<span style="color:#ccc">—</span>';

        const symColor  = active ? '#27ae60' : '#999';
        const symWeight = active ? 'bold' : 'normal';
        const mix = g1Result && g1Result.mix[i];
        const symCell = `<td style="${tdStyle}color:${symColor};font-weight:${symWeight};">${mix || formatSymLabel(sym)}</td>`;
        const qCell = `<td style="${tdStyle}">${g1Result ? characterText(g1Result.lf[i]) : ''}</td>`;

        return `<tr data-band-index="${i}" style="border-bottom:1px solid #eee; background:${bg}; transition: background 0.2s;">
            <td style="${tdStyle}">${i + 1}</td>
            ${freqCell}
            <td style="${tdStyle}">${i1}</td>
            <td style="${tdStyle}">${i2}</td>
            ${symCell}
            ${qCell}
        </tr>`;
    }).join('');

    wrapper.innerHTML = `
        <div style="max-height:400px; overflow-y:auto; margin-top:16px; border:1px solid #ccc;">
            <table style="width:100%; border-collapse:collapse; font-size:14px; font-family:sans-serif;">
                <thead style="position:sticky; top:0; z-index:10;">
                    <tr>
                        <th style="${thStyle}">Mode #</th>
                        <th style="${thStyle}">Frequency (cm⁻¹)</th>
                        <th style="${thStyle}">${g1Header}</th>
                        <th style="${thStyle}">${g2Header}</th>
                        <th style="${thStyle}">Symmetry</th>
                        <th style="${thStyle}" title="For q along the light of geometry 1">TO / LO</th>
                    </tr>
                </thead>
                <tbody>${bodyRows}</tbody>
            </table>
        </div>`;
    if (extras) wrapper.appendChild(extras.element);

    return true;
}

const _origPlotRaman = p.plotRaman.bind(p);
p.plotRaman = function () {
    _origPlotRaman();

    if (!rebuildRamanTable()) {
        let tries = 0;
        const poll = setInterval(() => {
            if (rebuildRamanTable() || ++tries > 20) clearInterval(poll);
        }, 80);
    }
    setTimeout(() => {
        fixActiveModesDots();
        overlayComparisonRaman();
        setPageTitle();
    }, 0);
};

const _origSelectMode = p.selectModeByBandIndex.bind(p);

p.selectModeByBandIndex = function (gamma_index, band_index) {
    if (!d || !d.chart) {
        console.warn("Chart not ready, skipping original mode selection.");
        return; 
    }


    _origSelectMode(gamma_index, band_index);

    const phonon = p.phonon;
    if (!phonon || !phonon.eigenvalues) return;
    if (gamma_index !== (phonon.gamma_index || 0)) {
        // a mode away from Gamma has no Raman line or symmetry label
        if (d.chart.xAxis && d.chart.xAxis[0]) d.chart.xAxis[0].removePlotLine('selected-mode-line');
        document.querySelectorAll('#raman-table-container tbody tr').forEach(tr => tr.style.borderLeft = 'none');
        return;
    }

    const freq = phonon.eigenvalues[gamma_index][band_index];
    const modeColor = isActive(band_index) ? '#e74c3c' : '#000000';

    if (d.chart.xAxis && d.chart.xAxis[0]) {
        d.chart.xAxis[0].removePlotLine('selected-mode-line');
        d.chart.xAxis[0].addPlotLine({
            id: 'selected-mode-line',
            value: freq,
            color: modeColor,
            width: 2,
            zIndex: 5
        });
    }

    const tbody = document.querySelector('#raman-table-container tbody');
    if (tbody) {
        tbody.querySelectorAll('tr').forEach(tr => tr.style.borderLeft = 'none');
        const row = tbody.querySelector(`tr[data-band-index="${band_index}"]`);
        if (row) {
            row.style.borderLeft = `5px solid ${modeColor}`;
            row.scrollIntoView({ behavior: 'smooth', block: 'nearest' });
        }
    }
};

window.app = p;

// The resonance phonons (08_excph_raman) are the same LDA calculation as the
// Raman-tab ones up to the acoustic sum rule (<0.5 cm-1 apart). A selected
// peak is animated in geometry 1 set to the peak's Porto geometry, so polar
// modes have the same LO/TO character, matched by symmetry and frequency.
const RESONANCE_MATCH_CM = 1.0;

function matchResonanceMode(peak, syms) {
    const k = p.phonon.gamma_index || 0;
    const freqs = p.phonon.eigenvalues[k] || [];
    let best = -1, bestCost = Infinity;
    for (let n = 0; n < freqs.length; n++) {
        if (syms[n] !== peak.sym && syms[n] !== 'dark') continue;
        const cost = Math.abs(freqs[n] - peak.freq) + (syms[n] === peak.sym ? 0 : RESONANCE_MATCH_CM);
        if (cost < bestCost) { best = n; bestCost = cost; }
    }
    if (best >= 0 && Math.abs(freqs[best] - peak.freq) < RESONANCE_MATCH_CM) p.selectModeByBandIndex(k, best);
}

function animateResonancePeak(peak, g) {
    if (!peak || !g || !env) return;
    const a = anglesFor(g.prop, g.ei, g.es);
    if (p.phonon && g1Result && Object.keys(a).every((key) => Math.abs(g1[key] - a[key]) < 1e-9)) {
        matchResonanceMode(peak, g1Result.labels);
        return;
    }
    Object.assign(g1, a);
    controls1.sync();
    applyGeometry1(true, () => matchResonanceMode(peak, g1Result.labels));
}

const resonanceView = new ResonanceView({
    view:         document.getElementById('resonance-view'),
    menu:         document.getElementById('resonance-menu'),
    dataUrl:      'zumbadb/resonance/ZMO_resonance.json',
    ramanFileFor: makeFilename,
    onPeakSelect: animateResonancePeak,
});

installResonanceTab(p, resonanceView);

// Symmetry analysis of the dispersion (little groups, irreps, character
// tables, angular momentum, symmetry operations in 3D), shown under the
// chart in the Dispersion view. At the geometry's own Gamma point the q
// arrow follows the propagation direction of the Porto geometry.
const dispersionSymmetry = installDispersionSymmetry({
    page: p, chart: d, viewer: v,
    panel: document.getElementById('symmetry-panel'),
    gammaDirection: () => geometryVectors(g1).q,
});
{
    const setPlotViewWithResonance = p.setPlotView.bind(p);
    p.setPlotView = function (view) {
        setPlotViewWithResonance(view);
        const on = p.activePlotView === 'dispersion';
        const area = document.getElementById('plot-chart-area');
        const changed = !!area && area.classList.contains('symmetry-active') !== on;
        if (area) area.classList.toggle('symmetry-active', on);
        dispersionSymmetry.setVisible(on);
        if (changed && d.chart) requestAnimationFrame(() => d.chart && d.chart.reflow());
        if (p.activePlotView === 'raman' && extras) requestAnimationFrame(() => extras.draw());
    };
}

function setPageTitle() {
    const el = document.getElementById('name');
    if (el) el.innerHTML = 'Zn<sub>2</sub>Mo<sub>3</sub>O<sub>8</sub>';
}
// ------------------------------------------------------------ geometries
// The modes are computed from the Gamma-point data (ZMO_oriented.json); the
// structure and the dispersion path come from one of the 27 Raman files.
const ORIENTED_URL = 'zumbadb/ZMO_oriented.json';
const TEMPLATE_URL = makeFilename('x', 'y', 'y');

function showGeometryName(i, g) {
    const label = describeGeometry(g);
    document.getElementById(`m${i}-notation`).textContent = label;
    document.getElementById(`m${i}-name`).textContent = label;
    return label;
}

// full: reload the page with the geometry (3D view, dispersion); otherwise
// only the Raman chart and table follow, while a slider moves
let g1Reload = null;
function applyGeometry1(full, onLoaded = null) {
    if (!env) return;
    clearTimeout(g1Reload);
    g1Result = env.model.compute(g1);
    const label = showGeometryName(1, g1);
    sketch1.draw();
    if (!full && p.phonon && p.phonon.eigenvalues) {
        const gi = p.phonon.gamma_index || 0;
        p.phonon.eigenvalues[gi] = g1Result.freqs.slice();
        if (p.phonon.stored_eigenvalues) p.phonon.stored_eigenvalues[gi] = g1Result.freqs.slice();
        p.phonon.raman_intensities = g1Result.intensities;
        p.plotRaman();
        g1Reload = setTimeout(() => applyGeometry1(true), 400);
        return;
    }
    const geom = {
        ...env.template,
        qpoints: [[0, 0, 0]], eigenvalues: [g1Result.freqs], vectors: [g1Result.vectors], gamma_index: 0,
        raman_intensities: g1Result.intensities, mode_symmetry: g1Result.labels, porto_label: label,
    };
    const keep = p.phonon && p.k === (p.phonon.gamma_index || 0) ? p.n : null;
    dispersionSymmetry.setDispersion(env.disp);
    p.loadURL({ data: withDispersion(geom, env.disp), name: label }, () => {
        p.loadCallback();
        if (onLoaded) onLoaded();
        else if (keep !== null) p.selectModeByBandIndex(0, keep);
    });
    rebuildRamanTable();
    fixActiveModesDots();
    setPageTitle();
}

function applyGeometry2() {
    if (!env) return;
    g2Result = env.model.compute(g2);
    comparisonLabel = showGeometryName(2, g2);
    comparisonPhonon = { eigenvalues: [g2Result.freqs], raman_intensities: g2Result.intensities, gamma_index: 0 };
    overlayComparisonRaman();
    rebuildRamanTable();
}

function perFrame(fn) {
    let pending = false;
    return () => {
        if (pending) return;
        pending = true;
        requestAnimationFrame(() => { pending = false; fn(); });
    };
}

const controls1 = installGeometryControls(document.getElementById('m1-controls'), g1, {
    onInput: perFrame(() => applyGeometry1(false)),
    onChange: () => applyGeometry1(true),
});
installGeometryControls(document.getElementById('m2-controls'), g2, {
    onInput: perFrame(applyGeometry2),
    onChange: applyGeometry2,
});
const sketch1 = installSketch(document.getElementById('m1-sketch'), () => geometryVectors(g1));
showGeometryName(1, g1);
showGeometryName(2, g2);

const toggle = document.getElementById('g2-toggle');
if (toggle) {
    toggle.addEventListener('change', function () {
        showGeometry2 = toggle.checked;
        overlayComparisonRaman();
    });
}

function strongestLine() {
    if (!g1Result || !p.phonon) return;
    let best = 0;
    g1Result.intensities.forEach((I, n) => { if (I > g1Result.intensities[best]) best = n; });
    p.selectModeByBandIndex(p.phonon.gamma_index || 0, best);
}

p.materialsIndex = [];
if (p.dom_mat) { p.dom_mat.empty(); }
if (p.dom_ref) { p.dom_ref.empty(); }

const zumbaSource = new ZumbaDB();
zumbaSource.get_materials(function (materials) {
    for (let i = 0; i < materials.length; i++) {
        p.materialsIndex.push(materials[i]);
    }
    p.renderMaterialsMenu();

    Promise.all([
        fetch(ORIENTED_URL).then(res => res.json()),
        loadDispersion(),
        fetch(TEMPLATE_URL).then(res => res.json()),
    ]).then(([data, disp, template]) => {
        env = { model: new GeometryModel({ data, symmetry: disp && disp.symmetry }), disp, template };
        extras = createRamanExtras({
            model: env.model,
            getResults: () => [g1Result, showGeometry2 ? g2Result : null],
            onStrongest: strongestLine,
        });
        applyGeometry2();
        applyGeometry1(true);
    }).catch(err => console.error('Could not load the Raman data:', err));
});
