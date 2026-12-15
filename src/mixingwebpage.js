import { MaterialsProjectDB } from './mpdb.js';
import { LocalPhononDB } from './localphonondb.js';
import { PhononJson } from './phononjson.js';
import { PhononHighcharts } from './phononhighcharts.js';
import { weightShadeBuckets } from './weightbuckets.js';
import { PhononWebpage } from './phononwebpage.js';
import {
    getParentFamily,
    getWorldMixing,
} from './mixingphonons.js';
import { createMixingRunner, MixingCancelled } from './mixingjobs.js';
import { getNeighbourShells } from './dynamicalmatrix.js';
import {
    buildTightBindingModel,
    computeTightBindingBands,
    unsupportedElements,
    MAX_TIGHT_BINDING_ATOMS,
    commensurateSupercell,
    frozenPhononStructure,
    frozenPhononShifts,
    supercellPath,
} from './tightbinding.js';

const ELPH_BUTTON = "Rank the phonons by their effect on the bands";
// the largest displacement of the table when the frozen-phonon slider is at 0
const ELPH_AMPLITUDE = 0.05;
import { loadMaterialsProjectDielectric } from './mpdielectric.js';
import * as utils from './utils.js';

class RawPhononJson extends PhononJson {
    /*
    reuse the PhononJson download/decompression and keep the parsed json as is
    */
    getFromJson(json, callback) {
        this.raw = json;
        callback();
    }
}

function loadRawJson(url) {
    return new Promise(function(resolve, reject) {
        let loader = new RawPhononJson();
        loader.getFromURL(url, function() { resolve(loader.raw); }, {
            onError: function(error) {
                reject(new Error(error && error.message ? error.message : 'Unable to load ' + url));
            }
        });
    });
}

export class MixingHighcharts extends PhononHighcharts {
    /*
    dispersion plot with the bands of material 1 drawn as a dotted reference
    underneath the mixed bands
    */

    getGraph(phonon) {
        /*
        one series per band, its path segments separated by gaps, instead of one per
        band and segment: a common cell of 156 sites has 468 bands on 7 segments,
        and Highcharts takes seconds to draw thousands of series. The mode-weight
        shading, which the phonon page draws as one series per band and q-interval,
        is drawn as one series per shade (weightShadeBuckets).
        */
        this.highcharts = [];
        let eival = phonon.eigenvalues;
        let dists = phonon.distances;
        let markerRadius = dists.length === 1 ? 5 : 1;
        let segments = [];
        phonon.line_breaks.forEach(([start, end]) => {
            segments.push(...this.getPlotSegments(phonon, start, end));
        });
        let weighted = this.showModeWeights;
        if (weighted) {
            this.ensureAtomTypeWeights(phonon);
        }
        for (let n = 0; n < eival[0].length; n++) {
            let data = [];
            segments.forEach(([start, end]) => {
                if (data.length) {
                    data.push({ x: data[data.length - 1].x, y: null });
                }
                for (let k = start; k < end; k++) {
                    data.push({ x: dists[k], y: eival[k][n], kIndex: k });
                }
            });
            this.highcharts.push({
                name: n + "",
                bandIndex: n,
                color: weighted ? '#94a3b8' : '#0066FF',
                lineWidth: weighted ? 0.8 : 2,
                zIndex: 5,
                showInLegend: false,
                marker: { radius: markerRadius, symbol: "circle" },
                turboThreshold: 0,
                data: data
            });
        }

        if (weighted) {
            this.weightSegments = segments;
            this.highcharts.push(...this.getWeightSeries(phonon));
            for (let i = 0; i < this.atomTypeLegend.length; i++) {
                let atomType = this.atomTypeLegend[i];
                this.highcharts.push({
                    id: 'legend-' + atomType.atomNumber,
                    name: atomType.label,
                    atomNumber: atomType.atomNumber,
                    isLegendSeries: true,
                    color: atomType.color,
                    data: [],
                    enableMouseTracking: false,
                    showInLegend: true,
                    lineWidth: 8,
                    marker: { enabled: false },
                    states: { inactive: { opacity: 1 } },
                    events: {
                        legendItemClick: function() {
                            return this.chart.userOptions.__phononHighcharts.handleLegendToggle(atomType.atomNumber);
                        }
                    }
                });
            }
        }

        let reference = phonon.reference_eigenvalues;
        if (!reference) {
            return;
        }

        let nbands = reference[0].length;
        for (let n = 0; n < nbands; n++) {
            let data = [];
            for (let i = 0; i < phonon.line_breaks.length; i++) {
                if (data.length) {
                    data.push([data[data.length - 1][0], null]);
                }
                for (let k = phonon.line_breaks[i][0]; k < phonon.line_breaks[i][1]; k++) {
                    data.push([dists[k], reference[k][n]]);
                }
            }
            this.highcharts.push({
                name: 'reference',
                isReferenceSeries: true,
                color: '#555555',
                dashStyle: 'Dot',
                lineWidth: 1.5,
                zIndex: 4,
                enableMouseTracking: false,
                showInLegend: false,
                states: { inactive: { opacity: 1 } },
                marker: { enabled: false },
                turboThreshold: 0,
                data: data
            });
        }
    }

    getWeightShadeKey() {
        let visible = this.getVisibleAtomTypeIndices();
        return visible.map((t) => this.atomTypeLegend[t].atomNumber + ':' + this.getAtomTypeColor(t)).join(',');
    }

    getAtomTypeColor(t) {
        return this.getAtomColorHex ? Number(this.getAtomColorHex(this.atomTypeLegend[t].atomNumber)) : 0x0066ff;
    }

    getWeightSeries(phonon) {
        /*
        the mode-weight shading of the bands, one scatter series (drawn as lines, no
        sorting in x needed) per shade
        */
        let cache = this.ensureAtomTypeWeights(phonon);
        this.weightShadeKey = this.getWeightShadeKey();
        let segments = this.weightSegments || [];
        let buckets = weightShadeBuckets({
            eigenvalues: phonon.eigenvalues,
            distances: phonon.distances,
            segments: segments,
            weights: cache.weights,
            visible: this.getVisibleAtomTypeIndices(),
            colors: this.atomTypeLegend.map((entry, t) => this.getAtomTypeColor(t)),
            lineWidthMin: this.weightLineWidthMin,
            lineWidthScale: this.weightLineWidthScale,
        });
        return buckets.map((bucket) => ({
            type: 'scatter',
            name: 'weights',
            isWeightSeries: true,
            color: bucket.color,
            lineWidth: bucket.lineWidth,
            zIndex: 3,
            enableMouseTracking: false,
            showInLegend: false,
            states: { inactive: { opacity: 1 }, hover: { enabled: false } },
            marker: { enabled: false },
            turboThreshold: 0,
            data: bucket.data
        }));
    }

    rebuildWeightSeries() {
        /*
        the shades depend on the atom types shown and their colours: the shading
        series are drawn again when those change
        */
        if (!this.chart || !this.phonon || !this.showModeWeights) {
            return;
        }
        if (this.weightShadeKey === this.getWeightShadeKey()) {
            return;
        }
        this.chart.series
            .filter((series) => series.options.isWeightSeries)
            .forEach((series) => series.remove(false));
        this.getWeightSeries(this.phonon).forEach((options) => {
            this.chart.addSeries(options, false);
        });
        this.chart.redraw(false);
    }

    updateWeightedSeriesStyles() {
        this.rebuildWeightSeries();
    }

    refreshWeightedSeriesColors() {
        this.rebuildWeightSeries();
    }
}

export class MixingWebpage extends PhononWebpage {
    /*
    Phonon page restricted to the curated list of 2-atom zinc blende / diamond,
    2-atom rocksalt, 3-atom fluorite and antifluorite, 4-atom wurtzite /
    lonsdaleite, 8-atom chalcopyrite, ternary wurtzite (beta-NaFeO2, enargite and
    Cu2SiS3 type) and cation-ordered ternary rocksalt (alpha-NaFeO2,
    gamma-LiFeO2, Li2ZrO3 type, ...), fluorite (scheelite, CaUO4 type, ...) and
    antifluorite (MgAgAs type half-Heuslers LiMgN, LiZnAs; Li5SiP3) materials, and ABX3 perovskites and
    antiperovskites (the 5-atom cell, cubic or polar, and the supercells of the
    octahedral tilts: Pnma, R-3c, ...), the 2H, 1T and 3R polytypes of the
    transition-metal dichalcogenides, and rutiles (with the CaCl2-type
    distortion) with the trirutiles and other cation orderings on them,
    corundums with the ilmenites and A3BX6 ordering, CsCl-type binaries, and the
    zinc-blende-derived Li3Bi-type (D0_3) binaries with the full and inverse
    Heuslers on them (all four fcc sites filled; the half-Heuslers fill three and
    are listed with the antifluorites) in
    data/mixing/models.json, drawn from the PhononDB (A. Togo) and Materials
    Project (G. Petretto et al.) databases. Materials mix within their family; a
    binary with force constants (PhononDB) can also be mixed with an ordered
    ternary on its lattice (zinc blende with chalcopyrite, the others with their
    ternaries), folded into the cell of the ternary. Materials of different
    structures on the same lattice (the fcc-site families, or perovskite,
    antiperovskite and CsCl) mix site by site on a common cell, with a vacancy
    on every site only one of them fills (getWorldMixing).

    Material 1 is picked in the regular list, material 2 in the second list and
    the character slider sets the fraction x of material 2 in the virtual
    crystal (see mixingphonons.js).
    */

    constructor(visualizer, dispersion) {
        super(visualizer, dispersion);
        this.mixingList = 'data/mixing/models.json';
        // copies of the PhononDB files outside the LFS-tracked data/phonondb2017
        this.phonondbRoot = 'data/mixing/phonondb';
        this.material1 = null;
        this.material2 = null;
        this.character = 0;
        // site masses follow the character unless tuned separately
        this.massLinked = true;
        this.massCharacter = 0;
        this.material2FilterQuery = '';
        this.rawCache = new Map();
        this.pairCache = null;
        this.mixToken = 0;
        // the mixing runs in a worker (mixingjobs.js), one per pair of materials
        this.mixer = null;
        // the slider step being computed ({ started, done, total }), and whether the
        // slider moved meanwhile (the step to run next uses the latest values)
        this.mixRunning = null;
        this.mixAgain = false;
        // the force constants of one neighbour shell (1: nearest) times factor, in
        // both materials (dynamicalmatrix.js); factor 1 leaves them as they are
        this.coupling = { shell: 1, factor: 1 };
        // the electronic bands (tightbinding.js): factor of all tight-binding hoppings,
        // and the largest displacement (A, signed) of the selected phonon frozen in
        this.hopping = 1;
        this.frozenAmplitude = 0;
        this.electronicKey = null;
        this.electronicToken = 0;
        // the bands of the undistorted supercell, kept while the amplitude changes
        this.electronicReference = null;
        // the electron-phonon table: { phonon, hopping, amplitude, rows, running }
        this.elph = null;
        this.elphToken = 0;
    }

    setElectronPhononInput(dom_block, dom_button, dom_status, dom_table) {
        /*
        the table of the phonons at the labelled points of the path ranked by how
        much they move the band gap when frozen in; a row selects and freezes its mode
        */
        this.dom_elph_block = dom_block;
        this.dom_elph_button = dom_button;
        this.dom_elph_status = dom_status;
        this.dom_elph_table = dom_table;
        dom_button.text(ELPH_BUTTON);
        dom_button.on('click', () => this.computeElectronPhononTable());
        dom_table.on('click', 'tr[data-k]', (event) => {
            let row = event.currentTarget;
            this.freezeMode(Number(row.dataset.k), Number(row.dataset.n), Number(row.dataset.amplitude));
        });
    }

    resetElectronPhononTable() {
        // a new structure or hopping: the table no longer applies (a running one stops)
        this.elphToken += 1;
        this.elph = null;
        if (this.dom_elph_table) {
            this.dom_elph_table.empty();
            this.dom_elph_status.html("");
            this.dom_elph_button.text(ELPH_BUTTON);
        }
    }

    freezeMode(k, n, amplitude) {
        this.frozenAmplitude = amplitude;
        if (this.dom_frozen_range) {
            this.dom_frozen_range.val(amplitude);
        }
        this.selectModeByBandIndex(k, n, true);
        this.drawElectronPhononTable();
    }

    async modeVectorsAt(phonon, k) {
        // the displacements of all modes at q-point k
        if (typeof phonon.computeQpointEigenvectors === 'function') {
            return phonon.computeQpointEigenvectors(k);
        }
        return phonon.vec ? phonon.vec[k] : null;
    }

    async computeElectronPhononTable() {
        if (this.elph && this.elph.running) {
            // a second click stops it, keeping the rows so far
            this.elphToken += 1;
            this.elph.running = false;
            this.dom_elph_button.text(ELPH_BUTTON);
            this.dom_elph_status.html(this.describeElectronPhononTable(true));
            return;
        }
        let phonon = this.phonon;
        let input = this.getElectronicStructure();
        if (!phonon || !input.structure) {
            return;
        }
        let token = ++this.elphToken;
        let cancelled = () => token !== this.elphToken || this.phonon !== phonon;
        let hopping = this.hopping;
        let amplitude = Math.abs(this.frozenAmplitude) >= 0.01 ? Math.abs(this.frozenAmplitude) : ELPH_AMPLITUDE;
        let natoms = input.structure.species.length;
        // each labelled point of the path once, the cheapest (smallest supercell) first
        let points = [];
        let seen = new Set();
        phonon.kpoints.forEach((q, k) => {
            let label = this.qpointLabel(phonon, k);
            if (!label || seen.has(label)) {
                return;
            }
            seen.add(label);
            let supercell = commensurateSupercell(q);
            let atoms = supercell ? supercell[0] * supercell[1] * supercell[2] * natoms : Infinity;
            points.push({ k: k, q: q, label: label, supercell: supercell, atoms: atoms });
        });
        let todo = points.filter((point) => point.atoms <= MAX_TIGHT_BINDING_ATOMS).sort((a, b) => a.atoms - b.atoms);
        let skipped = points.filter((point) => point.atoms > MAX_TIGHT_BINDING_ATOMS).map((point) => point.label);
        let isGamma = (q) => q.every((value) => Math.abs(value) < 1e-9);
        // a mode at Gamma below this (cm-1) is acoustic: a rigid translation, no change
        const ACOUSTIC = 10;
        let wanted = (point, n) => !(isGamma(point.q) && Math.abs(phonon.eigenvalues[point.k][n]) < ACOUSTIC);
        let total = todo.reduce((sum, point) =>
            sum + phonon.eigenvalues[point.k].filter((value, n) => wanted(point, n)).length, 0);
        this.elph = {
            phonon: phonon, hopping: hopping, amplitude: amplitude, rows: [], running: true,
            skipped: skipped, done: 0, total: total,
        };
        let elph = this.elph;
        this.dom_elph_button.text("Stop");
        this.drawElectronPhononTable();
        let structure = Object.assign({ reduced: phonon.atom_pos_red }, input.structure);
        try {
            for (let point of todo) {
                let modes = await this.modeVectorsAt(phonon, point.k);
                if (cancelled()) {
                    return;
                }
                let reference = null;
                let order = this.getEnergyOrderedBandIndices(point.k);
                for (let rank = 0; rank < order.length; rank++) {
                    let n = order[rank];
                    if (!wanted(point, n)) {
                        continue;
                    }
                    this.dom_elph_status.html("Computing mode " + (elph.done + 1) + " of " + elph.total +
                        " (mode " + (rank + 1) + " at " + point.label + ", a " + point.atoms + "-atom cell) …");
                    let result = await frozenPhononShifts(structure,
                        { q: point.q, vectors: modes[n], atomPhase: !!phonon.addatomphase },
                        amplitude, point.supercell, phonon.kpoints,
                        { x: input.x, hopping: hopping, reference: reference, cancelled: cancelled });
                    if (!result || cancelled()) {
                        return;
                    }
                    reference = result.reference;
                    elph.done += 1;
                    if (!result.shifts) {
                        continue;
                    }
                    // the half period that moves the gap more
                    let size = (shift) => (shift.dgap === null ? 0 : Math.abs(shift.dgap));
                    let [plus, minus] = result.shifts;
                    elph.rows.push({
                        k: point.k, n: n, label: point.label, rank: rank + 1, atoms: point.atoms,
                        frequency: phonon.eigenvalues[point.k][n],
                        shift: size(minus) > size(plus) + 1e-6 ? minus : plus,
                    });
                    this.drawElectronPhononTable();
                }
            }
        } catch (error) {
            if (!cancelled()) {
                console.error(error);
                this.dom_elph_status.html("the table could not be computed");
            }
            return;
        } finally {
            if (token === this.elphToken) {
                elph.running = false;
                this.dom_elph_button.text(ELPH_BUTTON);
            }
        }
        if (token === this.elphToken) {
            this.dom_elph_status.html(this.describeElectronPhononTable(false));
        }
    }

    describeElectronPhononTable(stopped) {
        let elph = this.elph;
        if (!elph) {
            return "";
        }
        let text = (stopped ? "Stopped after " + elph.done + " of " + elph.total + " modes. " : "") +
            "Each mode is frozen in with a largest displacement of " + elph.amplitude.toFixed(2) +
            " Å, in both directions; the direction u that changes the band gap more is listed, largest change first. " +
            "Changes of the band gap, the valence-band top (VB) and the conduction-band bottom (CB) are in eV " +
            "against the undistorted structure, at " + Math.round(elph.hopping * 100) + " % hopping. " +
            "Acoustic modes at Γ only move the crystal and are left out. Click a row to show the mode.";
        if (elph.skipped.length) {
            text += " Not included: " + elph.skipped.join(", ") + " (the supercell would have more than " +
                MAX_TIGHT_BINDING_ATOMS + " atoms).";
        }
        return text;
    }

    drawElectronPhononTable() {
        let elph = this.elph;
        let table = this.dom_elph_table;
        if (!table) {
            return;
        }
        table.empty();
        if (!elph || !elph.rows.length) {
            return;
        }
        let signed = (value) => (value === null ? "–" : Math.abs(value) < 0.005 ? "0.00"
            : (value > 0 ? "+" : "−") + Math.abs(value).toFixed(2));
        let size = (row) => (row.shift.dgap === null ? -1 : Math.abs(row.shift.dgap));
        let rows = elph.rows.slice().sort((a, b) => size(b) - size(a));
        let html = "<thead><tr><th>q</th><th>mode</th><th>cm<sup>-1</sup></th>" +
            "<th>u (Å)</th><th>Δ gap</th><th>Δ VB top</th><th>Δ CB bottom</th></tr></thead><tbody>";
        rows.forEach((row) => {
            let selected = row.k === this.k && row.n === this.n && Math.abs(this.frozenAmplitude - row.shift.amplitude) < 1e-9;
            html += '<tr data-k="' + row.k + '" data-n="' + row.n + '" data-amplitude="' + row.shift.amplitude + '"' +
                (selected ? ' class="selected"' : '') + '>' +
                "<td>" + row.label + "</td>" +
                "<td>" + row.rank + "</td>" +
                "<td>" + Math.round(row.frequency) + "</td>" +
                "<td>" + signed(row.shift.amplitude) + "</td>" +
                "<td>" + signed(row.shift.dgap) + "</td>" +
                "<td>" + signed(row.shift.dvbm) + "</td>" +
                "<td>" + signed(row.shift.dcbm) + "</td></tr>";
        });
        table.html(html + "</tbody>");
    }

    setElectronicInput(dom_chart, dom_range, dom_value, dom_note, dom_frozen_range, dom_frozen_value) {
        /*
        the electronic bands of the structure shown, from an empirical tight-binding
        model; the slider of its hopping parameter, and that of the amplitude of the
        selected phonon frozen into the structure
        */
        this.dom_electronic_chart = dom_chart;
        this.dom_hopping_range = dom_range;
        this.dom_hopping_value = dom_value;
        this.dom_electronic_note = dom_note;
        dom_range.on('input', () => {
            this.hopping = Number(dom_range.val()) / 100;
            this.updateElectronicBands();
        });
        this.hopping = Number(dom_range.val()) / 100;
        if (dom_frozen_range) {
            this.dom_frozen_range = dom_frozen_range;
            this.dom_frozen_value = dom_frozen_value;
            dom_frozen_range.on('input', () => {
                this.frozenAmplitude = Number(dom_frozen_range.val());
                this.updateElectronicBands();
                if (this.elph && this.elph.rows.length) {
                    this.drawElectronPhononTable();
                }
            });
            this.frozenAmplitude = Number(dom_frozen_range.val());
        }
    }

    update(dispersion = true) {
        super.update(dispersion);
        if (dispersion) {
            this.updateElectronicBands();
        }
    }

    selectModeByBandIndex(k, n, syncChart = true) {
        super.selectModeByBandIndex(k, n, syncChart);
        // the frozen phonon is the selected mode
        this.updateElectronicBands();
        if (this.elph && this.elph.rows.length) {
            this.drawElectronPhononTable();
        }
    }

    getElectronicStructure() {
        /*
        the structure shown, with the species of each site of a virtual crystal;
        a reason instead when the model does not apply
        */
        let phonon = this.phonon;
        if (!phonon || !phonon.lat || !phonon.atom_pos_car || !phonon.kpoints) {
            return { reason: "" };
        }
        if (phonon.mixed_union) {
            return { reason: "not available for a mixture of two structures on a common cell" };
        }
        let species = phonon.site_species || phonon.atom_types;
        let missing = unsupportedElements(species.flat());
        if (missing.length) {
            return { reason: "not available: the model has no sp parameters for " + missing.join(", ") };
        }
        if (species.length > MAX_TIGHT_BINDING_ATOMS) {
            return { reason: "not available for cells of more than " + MAX_TIGHT_BINDING_ATOMS + " atoms" };
        }
        return {
            structure: { lattice: phonon.lat, positions: phonon.atom_pos_car, species: species },
            x: phonon.site_species ? phonon.mixing_x || 0 : 0,
        };
    }

    getFrozenPhonon(phonon, input) {
        /*
        the selected mode frozen in: the undistorted supercell it is periodic in, the
        displacements of its atoms and the path in the supercell's reciprocal
        coordinates; or a reason it cannot be
        */
        let q = phonon.kpoints[this.k];
        let { supercell, atoms, reason } = this.frozenSupercell(phonon, input);
        if (reason) {
            return { reason: reason };
        }
        let modes = phonon.vec ? phonon.vec[this.k] : null;
        let vectors = modes ? modes[this.n] : null;
        let frozen = vectors && phonon.atom_pos_red ? frozenPhononStructure(
            Object.assign({ reduced: phonon.atom_pos_red }, input.structure),
            { q: q, vectors: vectors, atomPhase: !!phonon.addatomphase },
            this.frozenAmplitude, supercell) : null;
        if (!frozen) {
            return { waiting: true };
        }
        return {
            structure: { lattice: frozen.lattice, positions: frozen.positions, species: frozen.species },
            displacements: frozen.displacements,
            supercell: supercell,
            atoms: atoms,
            path: supercellPath(phonon.kpoints, supercell),
        };
    }

    frozenSupercell(phonon, input) {
        // the supercell the selected mode is periodic in, or why there is none to use
        let supercell = commensurateSupercell(phonon.kpoints[this.k]);
        let atoms = supercell ? supercell[0] * supercell[1] * supercell[2] * input.structure.species.length : Infinity;
        if (atoms > MAX_TIGHT_BINDING_ATOMS) {
            return {
                reason: "its q-point needs a supercell of more than " + MAX_TIGHT_BINDING_ATOMS +
                    " atoms; select a mode at Γ or at a zone-boundary point",
            };
        }
        return { supercell: supercell, atoms: atoms };
    }

    describeSelectedMode(phonon) {
        let order = this.getEnergyOrderFromBandIndex(this.k, this.n) + 1;
        let label = this.qpointLabel(phonon, this.k);
        let q = phonon.kpoints[this.k].map((value) => Number(value.toFixed(3))).join(", ");
        let frequency = phonon.eigenvalues[this.k][this.n];
        return "Mode " + order + " at " + (label || "q = (" + q + ")") +
            " (" + Math.round(frequency) + " cm<sup>-1</sup>)";
    }

    async electronicReferenceBands(phonon, frozen, x, hopping, cancelled) {
        // the bands of the undistorted supercell, computed once per supercell and hopping
        let cached = this.electronicReference;
        let supercell = frozen.supercell.join("x");
        if (cached && cached.phonon === phonon && cached.hopping === hopping && cached.x === x && cached.supercell === supercell) {
            return cached.bands;
        }
        let bands = await computeTightBindingBands(
            buildTightBindingModel(frozen.structure, { x: x, hopping: hopping }), frozen.path, { cancelled: cancelled });
        if (bands) {
            this.electronicReference = { phonon: phonon, hopping: hopping, x: x, supercell: supercell, bands: bands };
        }
        return bands;
    }

    async updateElectronicBands() {
        if (!this.dom_electronic_chart) {
            return;
        }
        let phonon = this.phonon;
        let hopping = this.hopping;
        let amplitude = this.frozenAmplitude || 0;
        // the frozen phonon depends on the selected mode and its displacements
        // (those of a mixture arrive after the mode is selected)
        let key = {
            phonon: phonon || null,
            hopping: hopping,
            amplitude: amplitude,
            k: amplitude ? this.k : null,
            n: amplitude ? this.n : null,
            modes: amplitude && phonon && phonon.vec ? phonon.vec[this.k] : null,
            mode: this.dom_frozen_value ? this.k + "," + this.n : null,
        };
        if (this.electronicKey && Object.keys(key).every((name) => this.electronicKey[name] === key[name])) {
            return;
        }
        this.electronicKey = key;
        if (this.elph && (this.elph.phonon !== phonon || this.elph.hopping !== hopping)) {
            this.resetElectronPhononTable();
        }
        let token = ++this.electronicToken;
        let cancelled = () => token !== this.electronicToken;
        let percent = Math.round(hopping * 100);
        let input = this.getElectronicStructure();
        let ranges = [this.dom_hopping_range, this.dom_frozen_range].filter(Boolean);
        if (!input.structure) {
            ranges.forEach((range) => range.prop('disabled', true));
            this.dom_hopping_value.html(input.reason);
            if (this.dom_frozen_value) {
                this.dom_frozen_value.html("");
            }
            this.dom_electronic_chart.hide();
            this.dom_electronic_note.text("");
            if (this.dom_elph_block) {
                this.dom_elph_block.hide();
            }
            return;
        }
        ranges.forEach((range) => range.prop('disabled', false));
        if (this.dom_elph_block) {
            this.dom_elph_block.show();
        }
        let mode = this.describeSelectedMode(phonon);
        let frozen = amplitude ? this.getFrozenPhonon(phonon, input) : null;
        if (this.dom_frozen_value) {
            if (!amplitude) {
                let reason = this.frozenSupercell(phonon, input).reason;
                this.dom_frozen_value.html(reason
                    ? mode + " selected; it cannot be frozen in: " + reason
                    : mode + " selected; move the slider to displace the atoms along it");
            } else if (frozen.waiting) {
                this.dom_frozen_value.html(mode + ": computing its displacements");
            } else if (frozen.reason) {
                this.dom_frozen_value.html(mode + " cannot be frozen in: " + frozen.reason);
            }
        }
        try {
            let x = input.x;
            let bands;
            let reference;
            let distorted = frozen && frozen.structure;
            if (distorted) {
                reference = await this.electronicReferenceBands(phonon, frozen, x, hopping, cancelled);
                bands = reference && await computeTightBindingBands(
                    buildTightBindingModel(frozen.structure, { x: x, hopping: hopping, displacements: frozen.displacements }),
                    frozen.path, { cancelled: cancelled, zero: reference.offset });
            } else {
                bands = await computeTightBindingBands(
                    buildTightBindingModel(input.structure, { x: x, hopping: hopping }), phonon.kpoints, { cancelled: cancelled });
                reference = bands && hopping !== 1
                    ? await computeTightBindingBands(buildTightBindingModel(input.structure, { x: x }), phonon.kpoints, { cancelled: cancelled })
                    : null;
            }
            if (!bands || cancelled()) {
                return;
            }
            this.dom_electronic_chart.show();
            this.drawElectronicBands(phonon, bands, reference);
            this.dom_hopping_value.html(percent + " % of the hopping parameters" + this.describeGap(phonon, bands));
            if (distorted && this.dom_frozen_value) {
                this.dom_frozen_value.html(this.describeFrozenPhonon(mode, amplitude, frozen, bands, reference));
            }
            let note = "Electronic bands from an empirical tight-binding model (Harrison: s and p orbitals, " +
                "nearest-neighbour hoppings V = η ħ²/(m d²) from the bond lengths, free-atom on-site energies; " +
                "no spin–orbit coupling, no d states). It is built from the structure; the phonon data enter only " +
                "through the frozen phonon. Valence-band widths are realistic; band gaps are not quantitative. " +
                (x && phonon.site_species ? "In a mixture the on-site energies of each site are interpolated with the character. " : "");
            if (distorted) {
                note += "The selected phonon is frozen in: the atoms are displaced along the mode (its pattern at the " +
                    "moment the displacements are largest) and the hoppings follow the new bond lengths and directions" +
                    (frozen.atoms > input.structure.species.length
                        ? "; its q-point needs a supercell, whose bands are folded onto the path" : "") +
                    ". The dotted lines are the undistorted structure" + (hopping !== 1 ? " at the same hopping" : "") +
                    ", and energies are relative to its valence-band top (dashed line). The distortion lowers the " +
                    "symmetry, so points of the path that were equivalent may no longer be.";
            } else {
                note += "Energies are relative to the top of the valence band (dashed line). " +
                    "The hopping slider multiplies all hoppings and leaves the on-site energies unchanged" +
                    (reference ? "; the dotted lines are the bands at 100 %." : ".");
            }
            this.dom_electronic_note.text(note);
        } catch (error) {
            if (token === this.electronicToken) {
                console.error(error);
                this.dom_hopping_value.html("the electronic bands could not be computed");
                this.dom_electronic_chart.hide();
            }
        }
    }

    describeFrozenPhonon(mode, amplitude, frozen, bands, reference) {
        let signed = (value) => (Math.abs(value) < 0.005 ? "0.00" : (value > 0 ? "+" : "−") + Math.abs(value).toFixed(2));
        let gap = (value) => (value === null ? "–" : value <= 0.005 ? "0" : value.toFixed(2));
        let [n1, n2, n3] = frozen.supercell;
        let text = mode + " frozen in, largest displacement " + signed(amplitude) + " Å" +
            (n1 * n2 * n3 > 1
                ? " (" + n1 + " × " + n2 + " × " + n3 + " supercell, " + frozen.atoms + " atoms)" : "");
        if (bands.fractional || reference.gap === null || bands.gap === null) {
            return text;
        }
        return text + ": band gap " + gap(reference.gap) + " → " + gap(bands.gap) + " eV; valence-band top " +
            signed(bands.vbm - reference.vbm) + " eV, conduction-band bottom " + signed(bands.cbm - reference.cbm) + " eV";
    }

    qpointLabel(phonon, k) {
        // the label of q index k when it is a high-symmetry point
        let label = phonon.highsym_qpts ? phonon.highsym_qpts[phonon.distances[k]] : null;
        if (!label) {
            return null;
        }
        return String(label).replace(/\$/g, "").replace("\\Gamma", "Γ").replace("GAMMA", "Γ")
            .replace("\\Sigma", "Σ").replace("_", "");
    }

    describeGap(phonon, bands) {
        if (bands.fractional) {
            return " (a fractional number of electrons: no band gap given)";
        }
        if (bands.gap === null) {
            return "";
        }
        if (bands.gap <= 0.005) {
            return "; no band gap";
        }
        let top = this.qpointLabel(phonon, bands.vbmIndex);
        let bottom = this.qpointLabel(phonon, bands.cbmIndex);
        let kind;
        if (bands.vbmIndex === bands.cbmIndex || (top && top === bottom)) {
            kind = "direct" + (top ? ", at " + top : "");
        } else if (top && bottom) {
            kind = "indirect, " + top + " → " + bottom;
        } else if (top || bottom) {
            // one edge between the labelled points of the path
            kind = "indirect, " + (top ? "valence-band top at " + top : "conduction-band bottom at " + bottom);
        } else {
            kind = "indirect";
        }
        return "; band gap " + bands.gap.toFixed(2) + " eV (" + kind + ")";
    }

    drawElectronicBands(phonon, bands, reference) {
        let dists = phonon.distances;
        let breaks = phonon.line_breaks || [[0, dists.length]];
        let seriesOf = (eigenvalues, style) => {
            let series = [];
            for (let n = 0; n < eigenvalues[0].length; n++) {
                let data = [];
                breaks.forEach(([start, end]) => {
                    if (data.length) {
                        data.push([data[data.length - 1][0], null]);
                    }
                    for (let k = start; k < end; k++) {
                        data.push([dists[k], eigenvalues[k][n]]);
                    }
                });
                series.push(Object.assign({ data: data, showInLegend: false, marker: { enabled: false }, turboThreshold: 0 }, style));
            }
            return series;
        };
        let series = seriesOf(bands.eigenvalues, {
            color: '#0066FF', lineWidth: 2, zIndex: 5,
            states: { hover: { lineWidthPlus: 0 } },
        });
        if (reference) {
            series = series.concat(seriesOf(reference.eigenvalues, {
                color: '#555555', dashStyle: 'Dot', lineWidth: 1.5, zIndex: 4,
                enableMouseTracking: false, states: { inactive: { opacity: 1 } },
            }));
        }
        let ticks = Object.keys(phonon.highsym_qpts || {}).map(Number).filter(Number.isFinite).sort((a, b) => a - b);
        let self = this;
        if (this.electronicChart) {
            this.electronicChart.destroy();
            this.electronicChart = null;
        }
        this.electronicChart = globalThis.Highcharts.chart(this.dom_electronic_chart[0], {
            chart: { type: 'line', zoomType: 'xy' },
            accessibility: { enabled: false },
            title: { text: 'Electronic bands (tight-binding model)', style: { fontSize: '16px' } },
            xAxis: {
                tickPositions: ticks,
                plotLines: ticks.map((value) => ({ value: value, color: '#555555', width: 1, zIndex: 6 })),
                lineWidth: 0, minorGridLineWidth: 0, lineColor: 'transparent', minorTickLength: 0, tickLength: 0,
                labels: {
                    style: { fontSize: '20px' },
                    formatter: function() {
                        let k = phonon.qindex ? phonon.qindex[this.value] : undefined;
                        return k === undefined ? '' : (self.qpointLabel(phonon, k) || '');
                    },
                },
            },
            yAxis: {
                title: { text: 'Energy (eV)' },
                plotLines: [{ value: 0, color: '#000000', width: 1, dashStyle: 'Dash' }],
            },
            tooltip: { formatter: function() { return Math.round(this.y * 100) / 100 + ' eV'; } },
            legend: { enabled: false },
            plotOptions: { line: { animation: false }, series: { animation: false } },
            series: series,
        });
    }

    setMaterial2List(dom_mat2, dom_note) { this.dom_mat2 = dom_mat2; this.dom_mat2_note = dom_note; }

    setMaterial2FilterInput(dom_input) {
        dom_input.on('input', () => {
            this.material2FilterQuery = dom_input.val() || '';
            this.renderMaterial2Menu();
        });
    }

    setMixingNote(dom_note) { this.dom_mixing_note = dom_note; }

    setCouplingInput(dom_shell, dom_range, dom_value) {
        /*
        neighbour coupling: the shell and the factor (percent) its force constants are
        multiplied by. The label follows the slider; the bands are recomputed when it
        is released, since a new factor means sampling the pair again
        */
        this.dom_coupling_range = dom_range;
        this.dom_coupling_shell = dom_shell;
        this.dom_coupling_value = dom_value;
        let read = () => ({ shell: Number(dom_shell.val()) || 1, factor: Number(dom_range.val()) / 100 });
        let apply = () => {
            let coupling = read();
            if (coupling.shell === this.coupling.shell && coupling.factor === this.coupling.factor) {
                return;
            }
            this.coupling = coupling;
            this.updateCouplingLabel();
            this.refreshMixing(true);
        };
        dom_range.on('input', () => {
            this.updateCouplingLabel(read());
        });
        dom_range.on('change', apply);
        dom_shell.on('change', apply);
        this.coupling = read();
        this.updateCouplingLabel();
    }

    materialHasForceConstants(url) {
        let material = url ? this.findMaterial(url) : null;
        return !!material && (material.source === "phonondb" || material.source === "zumba");
    }

    couplingAvailable() {
        // only force constants can be scaled shell by shell (not a Materials Project file)
        return !!this.material1 && this.materialHasForceConstants(this.material1.url) &&
            (!this.material2 || this.materialHasForceConstants(this.material2.url));
    }

    getCoupling() {
        // the coupling to apply, null when the force constants stay as they are
        return this.coupling.factor !== 1 && this.couplingAvailable() ? this.coupling : null;
    }

    pairKey() {
        // the sampled pair: both materials and the coupling (material 1 alone: "self")
        let coupling = this.getCoupling();
        return this.material1.url + "::" + (this.material2 ? this.material2.url : "self") +
            (coupling ? "::" + coupling.shell + ":" + coupling.factor : "");
    }

    async loadCouplingShells(urls) {
        // the neighbour shells of each material, from its force constants
        let key = urls.join("::");
        if (this.couplingShellsLoading === key) {
            return;
        }
        this.couplingShellsLoading = key;
        try {
            let raws = await Promise.all(urls.map((url) => this.getRawJson(url)));
            let shells = raws.map((raw) => {
                let payload = raw.dynamical_matrix;
                if (!payload || !payload.force_constants_compact) {
                    return null;
                }
                if (!payload.primitive_lattice) {
                    payload.primitive_lattice = raw.lattice;
                }
                return getNeighbourShells(payload).shells;
            });
            this.couplingShells = { key: key, shells: shells };
            this.updateCouplingLabel();
        } catch (error) {
            console.log("Neighbour shells unavailable:", error);
        } finally {
            if (this.couplingShellsLoading === key) {
                this.couplingShellsLoading = null;
            }
        }
    }

    updateCouplingLabel(coupling = this.coupling) {
        if (!this.dom_coupling_value) {
            return;
        }
        let available = this.couplingAvailable();
        if (this.dom_coupling_range) {
            this.dom_coupling_range.prop('disabled', !available);
            this.dom_coupling_shell.prop('disabled', !available);
        }
        if (this.material1 && !available) {
            this.dom_coupling_value.html("needs force constants: available for PhononDB materials only");
            return;
        }
        let percent = Math.round(coupling.factor * 100);
        let shellName = ["nearest-neighbour", "second-neighbour", "third-neighbour"][coupling.shell - 1] || "shell " + coupling.shell;
        let text = percent + " % of the " + shellName + " force constants";
        // bond lengths of that shell in each material
        let urls = [this.material1, this.material2].filter(Boolean).map((material) => material.url);
        let known = this.couplingShells && this.couplingShells.key === urls.join("::") ? this.couplingShells.shells : null;
        if (known) {
            let lengths = known.map((shells, k) => {
                let shell = shells && shells[coupling.shell - 1];
                if (!shell) {
                    return null;
                }
                let range = shell.max - shell.min < 0.005 ? shell.min.toFixed(2) : shell.min.toFixed(2) + "–" + shell.max.toFixed(2);
                let name = k === 0 ? this.material1.name : this.material2.name;
                return (urls.length > 1 ? utils.format_formula_html(name) + " " : "") + range + " Å";
            }).filter(Boolean);
            if (lengths.length) {
                text += " (" + lengths.join(", ") + ")";
            }
        } else if (available && this.material1) {
            this.loadCouplingShells(urls);
        }
        this.dom_coupling_value.html(text);
    }

    updateMixingNote(nacMode, sampled = null) {
        if (!this.dom_mixing_note) {
            return;
        }
        // the dipole-dipole term is normally recomputed from the mixed Born charges and
        // dielectric tensor; only the fallback, where it is interpolated, is flagged,
        // with its cause: a PhononDB file without Born charges, or Materials Project
        // charges that could not be loaded
        let note = "";
        let union = sampled && sampled.union;
        if (union && this.material2) {
            // two structures on a common lattice: say which sites only one of them fills
            let only1 = union.map2.filter((i) => i < 0).length;
            let only2 = union.map1.filter((i) => i < 0).length;
            let shared = union.map1.length - only1 - only2;
            let parts = [];
            if (only1) {
                parts.push(only1 + " only in " + sampled.endpoint1.name);
            }
            if (only2) {
                parts.push(only2 + " only in " + sampled.endpoint2.name);
            }
            note = "Mixed site by site on a common cell of " + union.map1.length + " sites";
            if (parts.length) {
                let last = parts.pop();
                note += ": " + shared + " atoms are in both materials, " +
                    (parts.length ? parts.join(", ") + " and " : "") + last + ". " +
                    "An atom present in only one material fades in or out with the slider: " +
                    "its mass, force constants and Born charge are scaled by that material's share of the mixture. ";
            } else {
                note += ". ";
            }
            if (sampled.coarsePath) {
                note += "For a cell this large the band path is sampled more coarsely, and each change of the slider takes several seconds (up to about 45 for the largest cells); a new slider position replaces one still being computed. ";
            }
        }
        if (nacMode === 'interpolated' && this.material2) {
            let missing = sampled ? [sampled.endpoint1, sampled.endpoint2].filter((endpoint) => !endpoint.nac) : [];
            let phonondb = missing.filter((endpoint) => endpoint.evaluate || endpoint.anyQ);
            note += (phonondb.length && phonondb.length === missing.length
                ? "LO–TO splitting interpolated: no Born charges in the PhononDB file of " +
                    phonondb.map((endpoint) => endpoint.name).join(" and ") + "."
                : "LO–TO splitting interpolated: the Materials Project Born charges could not be loaded.");
        }
        let coupling = sampled ? this.getCoupling() : null;
        if (coupling) {
            note += (note && !note.endsWith(" ") ? " " : "") +
                "The force constants between atoms of the chosen neighbour shell are multiplied by " +
                coupling.factor.toFixed(2) + (this.material2 ? " in both materials" : "") +
                ", and each atom's on-site term is adjusted so that the acoustic modes stay at zero at Γ. " +
                "The long-range dipole-dipole term is not scaled. " +
                "The dotted lines are the bands of " + this.material1.name + " with its force constants unchanged. ";
        }
        this.dom_mixing_note.text(note);
    }

    setCharacterInput(dom_range, dom_value) {
        this.dom_character_value = dom_value;
        dom_range.on('input', () => {
            this.character = Number(dom_range.val()) / 100;
            this.updateCharacterLabel();
            if (this.massLinked) {
                this.setMassCharacter(this.character);
            }
            if (this.material2) {
                this.refreshMixing(false);
            }
        });
        this.character = Number(dom_range.val()) / 100;
        this.updateCharacterLabel();
    }

    setMassInput(dom_toggle, dom_range, dom_value) {
        /*
        mass slider: disabled and following the character slider by default,
        independent once "tune mass separately" is checked
        */
        this.dom_mass_range = dom_range;
        this.dom_mass_value = dom_value;
        dom_toggle.on('change', () => {
            this.massLinked = !dom_toggle.prop('checked');
            dom_range.prop('disabled', this.massLinked);
            if (this.massLinked && this.massCharacter !== this.character) {
                this.setMassCharacter(this.character);
                if (this.material2) {
                    this.refreshMixing(false);
                }
            }
            this.updateMassLabel();
        });
        dom_range.on('input', () => {
            if (this.massLinked) {
                return;
            }
            this.setMassCharacter(Number(dom_range.val()) / 100);
            if (this.material2) {
                this.refreshMixing(false);
            }
        });
        this.massLinked = !dom_toggle.prop('checked');
        dom_range.prop('disabled', this.massLinked);
        this.setMassCharacter(this.massLinked ? this.character : Number(dom_range.val()) / 100);
    }

    setMassCharacter(fraction) {
        this.massCharacter = fraction;
        if (this.dom_mass_range) {
            this.dom_mass_range.val(Math.round(fraction * 100));
        }
        this.updateMassLabel();
    }

    getMassFraction() {
        return this.massLinked ? this.character : this.massCharacter;
    }

    updateMassLabel() {
        if (!this.dom_mass_value) {
            return;
        }
        let percent = Math.round(this.getMassFraction() * 100);
        let pair = this.pairCache && this.material2 && this.pairCache.key === this.pairKey()
            ? this.pairCache.sampled
            : null;
        if (!pair) {
            this.dom_mass_value.html(this.massLinked ? "follows character %" : percent + " %");
            return;
        }
        // site masses of the virtual crystal, e.g. "Ga 69.72 · P/As 51.35 amu"
        let y = this.getMassFraction();
        let e1 = pair.endpoint1;
        let e2 = pair.endpoint2;
        // one entry per distinct site (2 in zinc blende, A / B / anion in chalcopyrite)
        let sites = [];
        let add = (entry) => {
            if (sites.indexOf(entry) < 0) {
                sites.push(entry);
            }
        };
        if (pair.union) {
            // two structures on a common cell: the sites of the union, a vacancy ("–")
            // where only one of them has an atom, occupied with the character x
            let x = this.character;
            pair.union.map1.forEach((i1, s) => {
                let i2 = pair.union.map2[s];
                let mass = i1 >= 0 && i2 >= 0 ? (1 - y) * e1.siteMasses[i1] + y * e2.siteMasses[i2]
                    : i1 >= 0 ? (1 - x) * e1.siteMasses[i1] : x * e2.siteMasses[i2];
                let t1 = i1 >= 0 ? e1.siteTypes[i1] : "–";
                let t2 = i2 >= 0 ? e2.siteTypes[i2] : "–";
                add((t1 === t2 ? t1 : t1 + "/" + t2) + " " + mass.toFixed(2));
            });
        } else {
            e1.siteTypes.forEach((type, s) => {
                let mass = (1 - y) * e1.siteMasses[s] + y * e2.siteMasses[s];
                let types = type === e2.siteTypes[s] ? type : type + "/" + e2.siteTypes[s];
                add(types + " " + mass.toFixed(2));
            });
        }
        let prefix = this.massLinked ? "" : percent + " % " + utils.format_formula_html(this.material2.name) + ": ";
        this.dom_mass_value.html(prefix + sites.join(" · ") + " amu");
    }

    updateCharacterLabel() {
        if (!this.dom_character_value) {
            return;
        }
        let percent = Math.round(this.character * 100);
        let name = this.material2 ? utils.format_formula_html(this.material2.name) : 'material 2';
        this.dom_character_value.html(percent + " % " + name);
    }

    updateMenu() {
        let self = this;

        this.materialsIndex = [];
        if (this.dom_mat) { this.dom_mat.empty(); }
        if (this.dom_ref) { this.dom_ref.empty(); }

        let phonondb = new LocalPhononDB();
        let mpdb = new MaterialsProjectDB();

        function getReference(db) {
            return db.author+", "+"<a href="+db.url+">"+db.name+"</a> ("+db.year+")";
        }

        function makeMaterial(entry) {
            let m = {
                id: entry.id,
                name: entry.name,
                type: "json",
                link: "https://materialsproject.org/materials/mp-"+entry.id,
                // only materials of the same structure family can be mixed
                family: entry.family || "zincblende",
                spacegroup: entry.spacegroup,
            };
            if (entry.source === "zumba") {
                // a calculation of this site (the Zumba page), shipped with the page
                m.source = "zumba";
                m.reference = getReference({ author: "QE DFPT", url: "zumba.html", name: "Zumba", year: 2026 });
                m.link = "zumba.html";
                m.url = entry.url;
            } else if (entry.source === phonondb.name) {
                m.source = phonondb.name;
                m.reference = getReference(phonondb);
                // zinc blende files ship with the page, the others come from the upstream site
                m.url = (m.family === "zincblende" ? self.phonondbRoot : phonondb.root)+"/mp-"+entry.id+".json.gz";
            } else {
                m.source = mpdb.name;
                m.reference = getReference(mpdb);
                m.url = "https://materialsproject-parsed.s3.amazonaws.com/ph-bandstructures/dfpt/mp-"+entry.id+".json.gz";
            }
            return m;
        }

        function addMaterials(entries) {
            for (let i=0; i<entries.length; i++) {
                self.materialsIndex.push(makeMaterial(entries[i]));
            }
            self.renderMaterialsMenu();
        }

        $.get(this.mixingList, function(entries) {
            addMaterials(entries.filter((entry) => entry.source === phonondb.name || entry.source === "zumba"));

            //materials project entries are only listed if the OpenData bucket is reachable
            let mpEntries = entries.filter((entry) => entry.source === mpdb.name);
            mpdb.checkAvailability(function(isAvailable) {
                if (isAvailable) {
                    addMaterials(mpEntries);
                } else {
                    console.log("Skipping Materials Project phonons because the OpenData bucket is unreachable from this browser.");
                }
            });
        });
    }

    renderMaterialsMenu() {
        super.renderMaterialsMenu();

        let materialsHeading = document.querySelector("#material-list h3");
        if (materialsHeading && this.dom_mat) {
            materialsHeading.textContent = "Choose material 1 (" + this.dom_mat.children().length + "):";
        }
        // the base list shows the formula only: tag every family but zinc blende,
        // the same compound is often listed in several
        let materials = this.getMenuMaterials();
        let items = this.dom_mat ? this.dom_mat.children() : [];
        for (let i = 0; i < items.length && i < materials.length; i++) {
            let tag = this.getFamilyTag(materials[i]);
            if (tag) {
                items[i].querySelector("a").insertAdjacentHTML("beforeend", tag);
            }
        }
        this.markSelectedMaterials();
        this.renderMaterial2Menu();
        // whether material 1 has force constants is known once the list is in
        this.updateCouplingLabel();
    }

    getMenuMaterials() {
        // materials of the material 1 list, in the order they are shown
        return this.materialsIndex
            .filter((material) => this.materialMatchesFilter(material, this.getMaterialFilterTokens()))
            .filter((material) => this.isReferenceEnabled(this.getMaterialReferenceKey(material)))
            .sort(this.compareMaterialsForMenu.bind(this));
    }

    getFamilyTag(material) {
        /*
        the structure family; ternary rocksalts, (anti)fluorites and tilted or polar
        perovskites also name their space group,
        e.g. LiDyS2 is listed in the alpha-NaFeO2 (R-3m) and gamma-LiFeO2
        (I4_1/amd) orderings
        */
        let family = material && material.family ? material.family : "";
        let tag = "";
        if (family === "zincblende") {
            // diamond (Si, C: Fd-3m) is zinc blende with one species
            tag = material.spacegroup === "Fd-3m" ? "diamond" : "zinc blende";
        } else if (family === "chalcopyrite") {
            tag = "chalcopyrite";
        } else if (family.indexOf("wurtzite") === 0) {
            tag = "wurtzite";
        } else if (family.indexOf("tmd-") === 0) {
            // the polytype of a transition-metal dichalcogenide: 2H, 1T, 3R
            tag = family.slice(4);
        } else if (family === "rutile-AB2X6") {
            tag = "trirutile";
        } else if (family === "corundum-ABX3") {
            tag = "ilmenite";
        } else if (family === "cscl") {
            tag = "CsCl type";
        } else if (family === "heusler") {
            tag = "Li<sub>3</sub>Bi type";
        } else if (family === "heusler-A2BX") {
            tag = "Heusler";
        } else if (family === "heusler-A2BX-inverse") {
            tag = "inverse Heusler";
        } else if (family === "antifluorite-ABX-F43m") {
            // MgAgAs type: zinc blende with the octahedral site filled
            tag = "half-Heusler";
        } else if (family === "zmo") {
            // the Zumba calculation (QE DFPT) of this site
            tag = "Zumba";
        } else {
            let spacegroup = (material.spacegroup || "").replace(/_(\d)/g, "<sub>$1</sub>");
            for (let parent of ["rocksalt", "fluorite", "antifluorite", "perovskite", "antiperovskite", "rutile", "corundum"]) {
                if (family === parent) {
                    // the cubic cell is the default; a polar 5-atom perovskite names its group
                    let cubic = !spacegroup || spacegroup === "Fm-3m" || spacegroup === "Pm-3m" ||
                        spacegroup === "P4<sub>2</sub>/mnm" || spacegroup === "R-3c";
                    tag = parent + (cubic ? "" : " " + spacegroup);
                } else if (family.indexOf(parent + "-") === 0) {
                    tag = parent + (spacegroup ? " " + spacegroup : "");
                }
            }
        }
        return tag ? ' <span class="family-tag">' + tag + '</span>' : "";
    }

    materialMatchesFilter(material, tokens) {
        // a filter token may also name the structure family, e.g. "wurtzite", or a
        // word of its tag ("heusler" finds the full, inverse and half-Heuslers)
        let tag = this.getFamilyTag(material).replace(/<[^>]*>/g, "").toLowerCase();
        return tokens.every((token) =>
            super.materialMatchesFilter(material, [token]) ||
            (token.length > 2 && (material.family || "").indexOf(token) === 0) ||
            (token.length > 2 && tag.indexOf(token.toLowerCase()) !== -1)
        );
    }

    getReferenceIndices() {
        let indices = new Map();
        let sorted = this.materialsIndex.slice().sort(this.compareMaterialsForMenu.bind(this));
        for (let i = 0; i < sorted.length; i++) {
            let key = this.getMaterialReferenceKey(sorted[i]);
            if (!indices.has(key)) {
                indices.set(key, indices.size + 1);
            }
        }
        return indices;
    }

    renderMaterial2Menu() {
        let dom_mat2 = this.dom_mat2;
        if (!dom_mat2) {
            return;
        }
        dom_mat2.empty();

        let tokens = this.material2FilterQuery
            .toLowerCase()
            .split(/[\s,]+/)
            .filter((token) => token.length > 0);
        let referenceIndices = this.getReferenceIndices();
        let material1 = this.material1 ? this.findMaterial(this.material1.url) : null;
        let materials = this.materialsIndex
            .filter((material) => this.canMix(material1, material))
            .filter((material) => this.materialMatchesFilter(material, tokens))
            .filter((material) => this.isReferenceEnabled(this.getMaterialReferenceKey(material)))
            .sort(this.compareMaterialsForMenu.bind(this));

        let addItem = (label, material) => {
            let li = document.createElement("LI");
            let a = document.createElement("A");
            a.innerHTML = label;
            a.onclick = () => { this.selectMaterial2(material); };
            if ((this.material2 ? this.material2.url : null) === (material ? material.url : null)) {
                li.className = "selected";
            }
            li.appendChild(a);
            dom_mat2.append(li);
        };

        addItem("None", null);
        for (let i = 0; i < materials.length; i++) {
            let m = materials[i];
            let index = referenceIndices.get(this.getMaterialReferenceKey(m));
            addItem(utils.format_formula_html(m.name) + this.getFamilyTag(m) + " [" + index + "]", m);
        }
        if (this.dom_mat2_note) {
            this.dom_mat2_note.html(this.getMaterial2Note(material1, referenceIndices));
        }
    }

    getMaterial2Note(material1, referenceIndices) {
        /*
        explain the pairs canMix leaves out: folding a binary into a ternary cell
        needs its force constants, which only the PhononDB entries carry
        */
        let FAMILY_NAMES = {
            zincblende: ["zinc blende", "Chalcopyrites"],
            wurtzite: ["wurtzite", "Ternary wurtzites"],
            rocksalt: ["rocksalt", "Ternary rocksalts"],
            fluorite: ["fluorite", "Ternary fluorites"],
            antifluorite: ["antifluorite", "Ternary antifluorites"],
            perovskite: ["5-atom perovskite", "Tilted perovskites"],
            antiperovskite: ["5-atom antiperovskite", "Tilted antiperovskites"],
            rutile: ["rutile", "Ordered rutiles"],
            corundum: ["corundum", "Ilmenites and ordered corundums"],
            heusler: ["Li<sub>3</sub>Bi-type compound", "Full and inverse Heuslers"],
        };
        let family1 = material1 ? material1.family : "zincblende";
        let parent = FAMILY_NAMES[family1] ? family1 : getParentFamily(family1);
        if (!FAMILY_NAMES[parent]) {
            return "";
        }
        let reference = this.materialsIndex.find((m) => m.family === parent && m.source === "phonondb");
        let index = reference ? referenceIndices.get(this.getMaterialReferenceKey(reference)) : null;
        let phonondb = "PhononDB" + (index ? " [" + index + "]" : "");
        let [binaryName, ternaryName] = FAMILY_NAMES[parent];
        if (family1 === parent) {
            let hasTernaries = this.materialsIndex.some((m) => getParentFamily(m.family) === parent);
            if (!material1 || material1.source === "phonondb" || !hasTernaries) {
                return "";
            }
            return ternaryName + " are listed only when material 1 is a " + phonondb + " "
                + binaryName + ": mixing them requires its force constants.";
        }
        let hasMpBinaries = this.materialsIndex.some((m) => m.family === parent && m.source !== "phonondb");
        if (!hasMpBinaries) {
            return "";
        }
        return "Only " + phonondb + " " + binaryName + "s are listed: mixing with a "
            + (ternaryName.charAt(0).toLowerCase() + ternaryName.slice(1)).replace(/s$/, "") + " requires their force constants.";
    }

    markSelectedMaterials() {
        if (!this.dom_mat || !this.material1) {
            return;
        }
        let url = this.material1.url;
        let sorted = this.getMenuMaterials();
        let items = this.dom_mat.children();
        for (let i = 0; i < items.length && i < sorted.length; i++) {
            items[i].className = sorted[i].url === url ? "selected" : "";
        }
    }

    loadRamanDatabase() {
        // the mixing page shows no Raman spectra (and has no chart to draw them in)
        return Promise.resolve();
    }

    loadExperimentalRaman() {
        return Promise.resolve();
    }

    canMix(material1, material2) {
        /*
        materials of the same structure family mix directly; a binary can be
        folded into the cell of an ordered ternary on its lattice (zinc blende ->
        chalcopyrite, wurtzite -> ternary wurtzites) when its force constants are
        available (PhononDB), the Materials Project files only cover the band path
        */
        let family1 = material1 ? material1.family : "zincblende";
        if (family1 === material2.family) {
            return true;
        }
        let binary = getParentFamily(material2.family) === family1 ? material1
            : getParentFamily(family1) === material2.family ? material2
            : null;
        // folding into a larger cell evaluates D off the band path: force constants
        // (PhononDB, the Zumba calculation)
        let hasForceConstants = (material) => material.source === "phonondb" || material.source === "zumba";
        if (binary) {
            return hasForceConstants(binary);
        }
        // other structures on a common lattice, with vacancies on the sites only one
        // of them fills; a material folded into the other's cell needs force constants
        let plan = getWorldMixing(family1 || "zincblende", material2.family || "zincblende");
        if (!plan || !material1) {
            return false;
        }
        return plan.options.some((option) => (!option.fold1 || hasForceConstants(material1)) &&
            (!option.fold2 || hasForceConstants(material2)));
    }

    findMaterial(url) {
        for (let i = 0; i < this.materialsIndex.length; i++) {
            if (this.materialsIndex[i].url === url) {
                return this.materialsIndex[i];
            }
        }
        return null;
    }

    loadURL(url_vars, callback) {
        /*
        clicking material 1 (or the default material) selects material 1
        */
        let url = url_vars.json;
        let entry = this.findMaterial(url);
        let name = entry ? entry.name : String(url_vars.name || '').replace(/\s*\[\d+\]\s*$/, '').replace(/<[^>]+>/g, '');
        this.material1 = {
            url: url,
            name: name,
            link: url_vars.link,
            url_vars: url_vars,
        };
        // drop a material 2 that cannot be mixed with the new material 1
        let material2 = this.material2 ? this.findMaterial(this.material2.url) : null;
        if (material2 && !this.canMix(this.findMaterial(url), material2)) {
            this.material2 = null;
            this.updateCharacterLabel();
            this.updateMassLabel();
        }
        this.markSelectedMaterials();
        this.renderMaterial2Menu();
        this.refreshMixing(true, callback);
    }

    enforceVisualizationLimits() {
        // the mixed cell (up to 864 sites) is replaced at every slider step, not by a
        // change of the repetitions: too many atoms shows one cell instead of an alert
        return super.enforceVisualizationLimits(true);
    }

    loadCallback() {
        super.loadCallback();
        if (!this.material2 && this.material1 && this.material1.name) {
            // the menu name (cation first: NaCl, PbTe) rather than the formula stored
            // in the file (ClNa, TePb)
            this.name = utils.format_formula_html(this.material1.name);
            this.updatePage();
        }
    }

    selectMaterial2(material) {
        this.material2 = material ? { url: material.url, name: material.name } : null;
        this.renderMaterial2Menu();
        this.updateCharacterLabel();
        this.updateMassLabel();
        this.refreshMixing(true);
    }

    getRawJson(url) {
        if (!this.rawCache.has(url)) {
            let promise = loadRawJson(url);
            promise.catch(() => { this.rawCache.delete(url); });
            this.rawCache.set(url, promise);
        }
        return this.rawCache.get(url);
    }

    async getMaterialsProjectDielectric(url, raw) {
        /*
        Born charges and dielectric tensor of a Materials Project material, from
        the MP DFPT phonon collection; null (long-range term interpolated) if the
        collection cannot be loaded
        */
        let match = /mp-(\d+)\.json\.gz$/.exec(url);
        if (raw.dynamical_matrix || !match) {
            return null;
        }
        try {
            let table = await loadMaterialsProjectDielectric();
            return table.get(Number(match[1])) || null;
        } catch (error) {
            console.log("Materials Project Born charges unavailable, interpolating the LO-TO term:", error);
            return null;
        }
    }

    async getSampledPair(onProgress) {
        /*
        the summary of the pair (summarizePair) and the bands of material 1; the
        pair itself (its dynamical matrices on the common path) stays in the worker
        */
        let key = this.pairKey();
        if (this.pairCache && this.pairCache.key === key) {
            return this.pairCache;
        }
        // material 1 alone with a scaled coupling: given as both materials, shown at x = 0
        let material2 = this.material2 || this.material1;
        let raws = await Promise.all([this.getRawJson(this.material1.url), this.getRawJson(material2.url)]);
        let dielectric1 = await this.getMaterialsProjectDielectric(this.material1.url, raws[0]);
        let dielectric2 = await this.getMaterialsProjectDielectric(material2.url, raws[1]);
        // the list entries (with the family: a file-frame family like the Zumba Zn2Mo3O8
        // cannot be recognised from the cell alone)
        let entry1 = Object.assign({}, this.findMaterial(this.material1.url), { name: this.material1.name });
        let entry2 = Object.assign({}, this.findMaterial(material2.url), { name: material2.name });
        if (key !== this.pairKey()) {
            throw new MixingCancelled();
        }
        let options = { coupling: this.getCoupling(), single: !this.material2 };
        // a new pair: a new worker (the previous one, and anything it still computes, goes)
        if (this.mixer) {
            this.mixer.dispose();
        }
        this.pairCache = null;
        let mixer = createMixingRunner();
        this.mixer = mixer;
        let result = await mixer.setPair(raws, [entry1, entry2], [dielectric1, dielectric2], options, onProgress);
        if (mixer !== this.mixer) {
            throw new MixingCancelled();
        }
        this.pairCache = { key: key, sampled: result.summary, reference: result.reference };
        return this.pairCache;
    }

    setMixProgress(fraction) {
        let progress = document.getElementById('progress');
        if (progress) {
            progress.style.width = fraction === null ? '0%' : (100 * Math.max(0, Math.min(1, fraction))) + '%';
        }
    }

    shouldCancelMix() {
        /*
        a slider move during a step: stop the step if it still has a while to go
        (more than half a second, from its progress so far), otherwise let it finish
        and draw it, so that a mixture of small cells follows the slider
        */
        let running = this.mixRunning;
        if (!running || !running.total || !running.done) {
            return false;
        }
        let elapsed = Date.now() - running.started;
        let remaining = elapsed * (running.total - running.done) / running.done;
        return remaining > 500;
    }

    getMixingTitle() {
        let percent = Math.round(this.character * 100);
        let mass = this.massLinked ? "" : ", mass " + Math.round(this.massCharacter * 100) + " %";
        let familyName = this.pairCache ? this.pairCache.sampled.endpoint1.family : "";
        let union = this.pairCache ? this.pairCache.sampled.union : null;
        let family = ["wurtzite", "rocksalt", "fluorite", "antifluorite", "perovskite", "antiperovskite", "rutile", "corundum"]
            .find((name) => familyName.indexOf(name) === 0);
        if (familyName.indexOf("tmd-") === 0) {
            family = familyName.slice(4);
        } else if (familyName === "cscl") {
            family = "CsCl type";
        } else if (familyName === "heusler") {
            family = "Li<sub>3</sub>Bi type";
        } else if (familyName.indexOf("heusler-") === 0) {
            family = "Heusler";
        } else if (familyName === "antifluorite-ABX-F43m") {
            family = "half-Heusler";
        }
        if (union) {
            // two structures on a common cell
            family = union.world === "fcc" ? "common fcc cell" : union.world === "hex" ? "common close-packed cell" : "common cubic cell";
        }
        let coupling = this.getCoupling();
        let couplingText = coupling ? ["nearest", "second", "third"][coupling.shell - 1] + "-neighbour coupling " +
            Math.round(coupling.factor * 100) + " %" : "";
        if (!this.material2) {
            // material 1 alone, its force constants scaled
            return utils.format_formula_html(this.material1.name) + " (" + couplingText + ")";
        }
        family = family ? family + ", " : "";
        return utils.format_formula_html(this.material1.name) +
            " + " + utils.format_formula_html(this.material2.name) +
            " (" + family + percent + " % " + utils.format_formula_html(this.material2.name) + mass +
            (couplingText ? ", " + couplingText : "") + ")";
    }

    async refreshMixing(pairChanged, callback) {
        if (!this.material1) {
            return;
        }

        this.updateCouplingLabel();
        if (!this.material2 && !this.getCoupling()) {
            // plain material 1, as on the phonon page
            this.mixToken += 1;
            if (this.mixer) {
                this.mixer.dispose();
                this.mixer = null;
            }
            this.pairCache = null;
            this.mixRunning = null;
            this.mixAgain = false;
            this.setMixProgress(null);
            this.updateMixingNote(null);
            super.loadURL(this.material1.url_vars, callback);
            return;
        }

        if (!pairChanged && this.mixRunning) {
            // a slider move during a step: run once more with the latest values when
            // it ends, and stop it now if it is a long one
            this.mixAgain = true;
            if (this.mixer && this.shouldCancelMix()) {
                this.mixer.cancel();
            }
            return;
        }

        let token = ++this.mixToken;
        // a plain material 1 load still in flight must not replace the mixture
        this.beginLoad();
        // material 1 alone (a scaled coupling): the pair of it with itself at x = 0
        let x = this.material2 ? this.character : 0;
        let massFraction = this.material2 ? this.getMassFraction() : 0;
        if (pairChanged) {
            this.mixAgain = false;
            if (this.mixRunning && this.mixer) {
                // a step of the previous call is not wanted any more
                this.mixer.cancel();
            }
            this.startLoadingFeedback(this.material1.name + (this.material2 ? " + " + this.material2.name : ""));
        }
        let running = { started: Date.now(), done: 0, total: 0 };
        this.mixRunning = running;
        // a new pair: the bands of material 1 are the first half of the bar
        let pairShare = pairChanged && !(this.pairCache && this.pairCache.key === this.pairKey()) ? 0.5 : 0;

        try {
            let pair = await this.getSampledPair((done, total) => {
                if (token === this.mixToken) {
                    this.setMixProgress(pairShare * done / total);
                }
            });
            if (token !== this.mixToken) {
                return;
            }
            running.started = Date.now();
            // the mode weights need every eigenvector: only when they are shown (the
            // eigenvalues alone are several times faster for a large cell)
            let data = await this.mixer.mix(x, massFraction, (done, total) => {
                running.done = done;
                running.total = total;
                if (token === this.mixToken) {
                    this.setMixProgress(pairShare + (1 - pairShare) * done / total);
                }
            }, this.showModeWeightsOnPlot);
            if (token !== this.mixToken) {
                return;
            }

            let phonon = new PhononJson();
            phonon.getFromInternalJson(data, () => {});
            // alloy eigenvectors are in the atom gauge: animate with the atomic phase
            phonon.addatomphase = true;
            phonon.reference_eigenvalues = pair.reference;
            // the electronic bands of the virtual crystal: the species of each site
            phonon.site_species = data.site_species || null;
            phonon.mixing_x = data.mixing_x || 0;
            phonon.mixed_union = !!data.site_index;
            this.attachMixedVectors(phonon, data, x, massFraction);

            this.phonon = phonon;
            this.k = Math.min(this.k, phonon.kpoints.length - 1);
            // a mixture of two structures has fewer bands at 0 and 100 % (no vacancy sites)
            this.n = Math.min(this.n, data.eigenvalues[0].length - 1);
            delete this.link;
            if (pairChanged) {
                this.finishLoadingFeedback();
                this.loadCallback();
            } else {
                this.update();
            }
            this.name = this.getMixingTitle();
            this.updateMixingNote(data.nac_mode, pair.sampled);
            this.updateMassLabel();
            this.updatePage();
            if (callback) {
                callback();
            }
        } catch (error) {
            if (token === this.mixToken && !(error instanceof MixingCancelled)) {
                console.error(error);
                this.failLoadingFeedback({ message: error.message });
            }
        } finally {
            if (token === this.mixToken) {
                this.mixRunning = null;
                this.setMixProgress(null);
                if (this.mixAgain) {
                    // the slider moved meanwhile: its latest values
                    this.mixAgain = false;
                    this.refreshMixing(false);
                }
            }
        }
    }

    setModeWeightsToggle(dom_checkbox) {
        /*
        as on the phonon page; a mixture computed without the mode weights (the box
        was off) is computed again with them when the box is ticked
        */
        super.setModeWeightsToggle(dom_checkbox);
        if (!dom_checkbox || !dom_checkbox.length) {
            return;
        }
        dom_checkbox.off('change');
        dom_checkbox.on('change', () => {
            this.showModeWeightsOnPlot = !!dom_checkbox.prop('checked');
            if (this.showModeWeightsOnPlot && this.phonon && this.phonon.mixedWithoutWeights) {
                this.refreshMixing(false);
                return;
            }
            this.runWithProgressFeedback(() => {
                this.refreshDispersionAppearance();
            });
        });
    }

    attachMixedVectors(phonon, data, x, massFraction) {
        /*
        A mixture comes with its frequencies and mode weights only: the displacements
        of every mode at every q-point took most of the memory of a large cell (about
        1 GB for 192 sites). Those of the q-point shown are computed when it is shown
        (about a second for the largest cells) and drawn when they arrive; meanwhile
        the atoms stand still. The last few q-points are kept.
        */
        const KEEP = 4;
        let natoms = data.natoms;
        let nmodes = data.eigenvalues.length ? data.eigenvalues[0].length : 0;
        let still = new Array(nmodes).fill(new Array(natoms).fill([[0, 0], [0, 0], [0, 0]]));
        let ready = new Set();
        let requested = new Set();
        phonon.vec = data.vectors.map((modes, k) => {
            if (modes && modes.length) {
                ready.add(k);
                return modes;
            }
            return still;
        });
        let mixer = this.mixer;
        // unit norm per mode, as PhononJson.normalizeEigenvectors
        let normalize = (modes) => {
            modes.forEach((atoms) => {
                let norm = 0;
                atoms.forEach((axes) => axes.forEach((c) => { norm += c[0] * c[0] + c[1] * c[1]; }));
                if (norm > 0) {
                    let scale = 1 / Math.sqrt(norm);
                    atoms.forEach((axes) => axes.forEach((c) => { c[0] *= scale; c[1] *= scale; }));
                }
            });
            return modes;
        };
        // the displacements of any q-point, outside the cache of those shown (the
        // electron-phonon table goes through several q-points)
        phonon.computeQpointEigenvectors = (k) => {
            if (ready.has(k)) {
                return Promise.resolve(phonon.vec[k]);
            }
            if (!mixer || !mixer.vectors) {
                return Promise.reject(new Error('No displacements for this q-point'));
            }
            return mixer.vectors(x, massFraction, k).then(normalize);
        };
        phonon.ensureQpointEigenvectors = (k) => {
            if (ready.has(k)) {
                return true;
            }
            if (requested.has(k) || !mixer || !mixer.vectors) {
                return false;
            }
            requested.add(k);
            mixer.vectors(x, massFraction, k).then((modes) => {
                requested.delete(k);
                if (this.phonon !== phonon) {
                    return;
                }
                normalize(modes);
                if (ready.size >= KEEP) {
                    let oldest = ready.values().next().value;
                    ready.delete(oldest);
                    phonon.vec[oldest] = still;
                }
                phonon.vec[k] = modes;
                ready.add(k);
                if (this.k === k) {
                    this.selectModeByBandIndex(this.k, this.n, false);
                }
            }).catch((error) => {
                requested.delete(k);
                if (!(error instanceof MixingCancelled)) {
                    console.error(error);
                }
            });
            return false;
        };
        phonon.ensureAllEigenvectors = () => false;
        // computed without the mode weights (setModeWeightsToggle computes them)
        phonon.mixedWithoutWeights = !data.mode_weights;
        if (data.mode_weights) {
            // in the order of the atom types in phonon.atom_numbers, as
            // PhononHighcharts.ensureAtomTypeWeights builds it from the displacements
            let numbers = data.mode_weights.atom_numbers;
            let order = [];
            phonon.atom_numbers.forEach((number) => {
                if (!order.includes(number)) {
                    order.push(number);
                }
            });
            let index = order.map((number) => numbers.indexOf(number));
            phonon.atomTypeWeightsCache = {
                atomNumbers: order,
                weights: data.mode_weights.weights.map((shares) => shares.map((share) => index.map((t) => share[t]))),
            };
            // the weights do not come from phonon.vec here: keep them
            phonon.invalidateEigenvectorCaches = () => {};
        }
    }
}
