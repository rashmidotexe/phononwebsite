/*
Running the mixing of two materials off the page's main thread.

A mixture of two large cells takes seconds per slider step; in a worker
(mixingworker.js) the page stays responsive meanwhile, shows the progress, and a
slider move cancels the step still running. Without workers (or when the worker
cannot start) the same calls run on the page itself, as before.

The worker keeps the sampled pair (the end-members' dynamical matrices on the
common path, sampleMixingPair); the page gets only what it shows: a summary of the
pair, the bands of material 1, and each mixture, with its eigenvalues and mode
weights sent as flat typed arrays (transferred, not copied). The displacements of
a q-point are computed when the page shows it (vectors()): those of every q-point
would take most of the memory of a large cell.
*/
import { initEigenWasmSolver } from './eigenwasm.js';
import {
    buildMixingEndpoint,
    sampleMixingPair,
    computeMixedPhonon,
    computeReferenceEigenvalues,
} from './mixingphonons.js';

export class MixingCancelled extends Error {
    constructor() {
        super('mixing cancelled');
        this.name = 'MixingCancelled';
    }
}

function summarizeEndpoint(endpoint) {
    return {
        name: endpoint.name,
        family: endpoint.family,
        siteTypes: endpoint.siteTypes.slice(),
        siteMasses: endpoint.siteMasses.slice(),
        // only whether they are there (the mixing note)
        nac: !!endpoint.nac,
        evaluate: !!endpoint.evaluate,
        anyQ: !!endpoint.anyQ,
    };
}

export function summarizePair(sampled) {
    /*
    what the page shows of a sampled pair: names, families, site species and masses,
    the sites of a common cell, and whether its path is sampled coarsely
    */
    let union = sampled.union;
    return {
        endpoint1: summarizeEndpoint(sampled.endpoint1),
        endpoint2: summarizeEndpoint(sampled.endpoint2),
        union: union ? { world: union.world, map1: union.map1.slice(), map2: union.map2.slice() } : null,
        coarsePath: !!sampled.coarsePath,
        nqpoints: sampled.qpoints.length,
    };
}

export function samplePair(raws, entries, dielectrics, coupling = null) {
    let endpoint1 = buildMixingEndpoint(raws[0], entries[0], dielectrics[0], coupling);
    let endpoint2 = buildMixingEndpoint(raws[1], entries[1], dielectrics[1], coupling);
    // only the short-range parts are mixed: of the full D(q), material 1's alone
    // for its reference bands (preparePair drops it after them)
    let sampled = sampleMixingPair(endpoint1, endpoint2, { firstOnly: true });
    if (!sampled.qpoints.length) {
        throw new Error('The two materials have no high-symmetry segment in common.');
    }
    return sampled;
}

export function matrixRows(sampled) {
    // the size of D(q) of a sampled pair (its largest: every site of a common cell)
    return 3 * (sampled.union ? sampled.union.map1.length : sampled.endpoint1.siteTypes.length);
}

export async function preparePair(raws, entries, dielectrics, options = {}, onProgress = null) {
    /*
    the sampled pair, its summary and the bands drawn as the reference.
    options.coupling ({ shell, factor }) scales the force constants of one
    neighbour shell in both materials; the reference is then material 1 with its
    force constants unchanged, so that the change shows against it (scaled with
    the rest, it would rescale the frequency axis and hide it). options.single:
    material 1 alone, given as both materials and shown at x = 0.
    options.poolFor(rows): an eigenvalue pool (eigenpool.js) for matrices of that
    size, or null.
    */
    let coupling = options.coupling && options.coupling.factor !== 1 ? options.coupling : null;
    // the solver module sums the dipole-dipole term of the sampling too (gonze.js)
    await initEigenWasmSolver();
    let sampled = samplePair(raws, entries, dielectrics, coupling);
    let referencePair = coupling ? samplePair(raws, entries, dielectrics, null) : sampled;
    let reference = await computeReferenceEigenvalues(referencePair, {
        progress: (done, total) => onProgress && onProgress(done, total),
        pool: options.poolFor ? options.poolFor(matrixRows(referencePair)) : null,
    });
    if (sampled.recomputeNac) {
        // a mixture then starts from the short-range parts (and rebuilds the
        // dipole-dipole term): the full D(q) of both materials, as large again, were
        // only needed for the reference bands
        sampled.matrices1 = null;
        sampled.matrices2 = null;
    }
    return { sampled: sampled, summary: summarizePair(sampled), reference: reference };
}

export function packModes(modes, natoms) {
    // the displacements [mode][atom][axis][re, im] of one q-point as a Float64Array
    let flat = new Float64Array(modes.length * natoms * 6);
    let v = 0;
    for (let n = 0; n < modes.length; n++) {
        let atoms = modes[n];
        for (let a = 0; a < natoms; a++) {
            let axes = atoms[a];
            for (let d = 0; d < 3; d++) {
                flat[v++] = axes[d][0];
                flat[v++] = axes[d][1];
            }
        }
    }
    return flat;
}

export function unpackModes(flat, nmodes, natoms, offset = 0) {
    let modes = new Array(nmodes);
    let v = offset;
    for (let n = 0; n < nmodes; n++) {
        let atoms = new Array(natoms);
        for (let a = 0; a < natoms; a++) {
            atoms[a] = [
                [flat[v], flat[v + 1]],
                [flat[v + 2], flat[v + 3]],
                [flat[v + 4], flat[v + 5]],
            ];
            v += 6;
        }
        modes[n] = atoms;
    }
    return modes;
}

export function packMixedData(data) {
    /*
    the eigenvalues [q][mode], displacements [q][mode][atom][axis][re, im] (when
    they were computed at every q-point; the band steps of the page leave them out)
    and mode weights [q][mode][type] of a mixture as Float64Arrays; everything else
    as it is
    */
    let nq = data.eigenvalues.length;
    let nmodes = nq ? data.eigenvalues[0].length : 0;
    let natoms = data.natoms;
    let eigenvalues = new Float64Array(nq * nmodes);
    let withVectors = nq > 0 && data.vectors.every((modes) => modes.length === nmodes);
    let vectors = new Float64Array(withVectors ? nq * nmodes * natoms * 6 : 0);
    let ntypes = data.mode_weights ? data.mode_weights.atom_numbers.length : 0;
    let weights = new Float64Array(data.mode_weights ? nq * nmodes * ntypes : 0);
    let e = 0;
    let w = 0;
    for (let k = 0; k < nq; k++) {
        let values = data.eigenvalues[k];
        for (let n = 0; n < nmodes; n++) {
            eigenvalues[e++] = values[n];
            if (data.mode_weights) {
                let shares = data.mode_weights.weights[k][n];
                for (let t = 0; t < ntypes; t++) {
                    weights[w++] = shares[t];
                }
            }
        }
        if (withVectors) {
            vectors.set(packModes(data.vectors[k], natoms), k * nmodes * natoms * 6);
        }
    }
    let rest = Object.assign({}, data);
    delete rest.eigenvalues;
    delete rest.vectors;
    if (data.mode_weights) {
        rest.mode_weights = { atom_numbers: data.mode_weights.atom_numbers };
    }
    return { data: rest, shape: [nq, nmodes, natoms, ntypes], eigenvalues: eigenvalues, vectors: vectors, weights: weights };
}

export function unpackMixedData(packed) {
    let [nq, nmodes, natoms, ntypes = 0] = packed.shape;
    let flatValues = packed.eigenvalues;
    let withVectors = packed.vectors.length > 0;
    let flatWeights = packed.weights;
    let eigenvalues = [];
    let vectors = [];
    let weights = [];
    let e = 0;
    let w = 0;
    for (let k = 0; k < nq; k++) {
        let values = new Array(nmodes);
        let shares = new Array(nmodes);
        for (let n = 0; n < nmodes; n++) {
            values[n] = flatValues[e++];
            if (flatWeights && flatWeights.length) {
                shares[n] = Array.from(flatWeights.subarray(w, w + ntypes));
                w += ntypes;
            }
        }
        eigenvalues.push(values);
        vectors.push(withVectors ? unpackModes(packed.vectors, nmodes, natoms, k * nmodes * natoms * 6) : []);
        weights.push(shares);
    }
    let data = Object.assign({}, packed.data, { eigenvalues: eigenvalues, vectors: vectors });
    if (packed.data.mode_weights && flatWeights) {
        data.mode_weights = { atom_numbers: packed.data.mode_weights.atom_numbers, weights: weights };
    }
    return data;
}

class InlineMixing {
    /*
    the same calls as the worker, on the page itself (no Worker available)
    */
    constructor() {
        this.sampled = null;
    }

    async setPair(raws, entries, dielectrics, options, onProgress) {
        this.sampled = null;
        let pair = await preparePair(raws, entries, dielectrics, options, onProgress);
        this.sampled = pair.sampled;
        return { summary: pair.summary, reference: pair.reference };
    }

    async mix(x, massFraction, onProgress, weights = true) {
        // the bands: frequencies and (weights) mode weights, no displacements (vectors())
        return computeMixedPhonon(this.sampled, x, massFraction, {
            vectors: false,
            weights: weights,
            progress: (done, total) => onProgress && onProgress(done, total),
        });
    }

    async vectors(x, massFraction, k) {
        // the displacements [mode][atom][axis][re, im] of the mixture at q-point k
        return (await computeMixedPhonon(this.sampled, x, massFraction, { vectors: k })).vectors[k];
    }

    cancel() {
        // nothing runs concurrently on the page: each step finishes
    }

    dispose() {
        this.sampled = null;
    }
}

class WorkerMixing {
    /*
    one worker per pair of materials: a new pair starts a new worker, so the old
    pair's matrices are freed with it and its unfinished work stops at once
    */
    constructor(url) {
        this.worker = new Worker(url, { type: 'module' });
        this.nextId = 0;
        this.pending = new Map();
        this.worker.onmessage = (event) => this.receive(event.data);
        this.worker.onerror = (event) => {
            let error = new Error(event && event.message ? event.message : 'The mixing worker failed');
            this.failAll(error);
        };
    }

    request(message, onProgress, transfer = []) {
        let id = ++this.nextId;
        return new Promise((resolve, reject) => {
            this.pending.set(id, { resolve: resolve, reject: reject, onProgress: onProgress });
            this.worker.postMessage(Object.assign({ id: id }, message), transfer);
        });
    }

    receive(message) {
        let job = this.pending.get(message.id);
        if (!job) {
            return;
        }
        if (message.type === 'progress') {
            if (job.onProgress) {
                job.onProgress(message.done, message.total);
            }
            return;
        }
        this.pending.delete(message.id);
        if (message.type === 'error') {
            job.reject(new Error(message.message));
        } else if (message.type === 'cancelled') {
            job.reject(new MixingCancelled());
        } else if (message.type === 'mix') {
            job.resolve(unpackMixedData(message.packed));
        } else if (message.type === 'vectors') {
            job.resolve(unpackModes(message.flat, message.nmodes, message.natoms));
        } else {
            job.resolve(message.result);
        }
    }

    failAll(error) {
        let jobs = Array.from(this.pending.values());
        this.pending.clear();
        jobs.forEach((job) => job.reject(error));
    }

    setPair(raws, entries, dielectrics, options, onProgress) {
        return this.request({ type: 'pair', raws: raws, entries: entries, dielectrics: dielectrics, options: options }, onProgress);
    }

    mix(x, massFraction, onProgress, weights = true) {
        let promise = this.request({ type: 'mix', x: x, massFraction: massFraction, weights: weights }, onProgress);
        this.running = this.nextId;
        return promise;
    }

    vectors(x, massFraction, k) {
        // dropped by the worker (MixingCancelled) once a newer step has started
        return this.request({ type: 'vectors', x: x, massFraction: massFraction, k: k, after: this.running || 0 });
    }

    cancel() {
        // the step still running stops at its next pause (within about 0.1 s)
        if (this.running && this.pending.has(this.running)) {
            this.worker.postMessage({ type: 'cancel', id: this.running });
        }
    }

    dispose() {
        this.worker.terminate();
        this.failAll(new MixingCancelled());
    }
}

export function createMixingRunner() {
    if (typeof Worker === 'undefined') {
        return new InlineMixing();
    }
    try {
        return new WorkerMixing(new URL('./mixingworker.js', import.meta.url));
    } catch (error) {
        console.log('Mixing worker unavailable, mixing on the page:', error);
        return new InlineMixing();
    }
}
