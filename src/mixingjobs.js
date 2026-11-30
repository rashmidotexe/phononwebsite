/*
Running the mixing of two materials off the page's main thread.

A mixture of two large cells takes seconds per slider step; in a worker
(mixingworker.js) the page stays responsive meanwhile, shows the progress, and a
slider move cancels the step still running. Without workers (or when the worker
cannot start) the same calls run on the page itself, as before.

The worker keeps the sampled pair (the end-members' dynamical matrices on the
common path, sampleMixingPair); the page gets only what it shows: a summary of the
pair, the bands of material 1, and each mixture, with its eigenvalues and
eigenvectors sent as flat typed arrays (transferred, not copied).
*/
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

export function samplePair(raws, entries, dielectrics) {
    let endpoint1 = buildMixingEndpoint(raws[0], entries[0], dielectrics[0]);
    let endpoint2 = buildMixingEndpoint(raws[1], entries[1], dielectrics[1]);
    let sampled = sampleMixingPair(endpoint1, endpoint2);
    if (!sampled.qpoints.length) {
        throw new Error('The two materials have no high-symmetry segment in common.');
    }
    return sampled;
}

export function packMixedData(data) {
    /*
    the eigenvalues [q][mode] and displacements [q][mode][atom][axis][re, im] of a
    mixture as two Float64Arrays; everything else as it is
    */
    let nq = data.eigenvalues.length;
    let nmodes = nq ? data.eigenvalues[0].length : 0;
    let natoms = data.natoms;
    let eigenvalues = new Float64Array(nq * nmodes);
    let vectors = new Float64Array(nq * nmodes * natoms * 6);
    let e = 0;
    let v = 0;
    for (let k = 0; k < nq; k++) {
        let values = data.eigenvalues[k];
        let modes = data.vectors[k];
        for (let n = 0; n < nmodes; n++) {
            eigenvalues[e++] = values[n];
            let atoms = modes[n];
            for (let a = 0; a < natoms; a++) {
                let axes = atoms[a];
                for (let d = 0; d < 3; d++) {
                    vectors[v++] = axes[d][0];
                    vectors[v++] = axes[d][1];
                }
            }
        }
    }
    let rest = Object.assign({}, data);
    delete rest.eigenvalues;
    delete rest.vectors;
    return { data: rest, shape: [nq, nmodes, natoms], eigenvalues: eigenvalues, vectors: vectors };
}

export function unpackMixedData(packed) {
    let [nq, nmodes, natoms] = packed.shape;
    let flatValues = packed.eigenvalues;
    let flatVectors = packed.vectors;
    let eigenvalues = [];
    let vectors = [];
    let e = 0;
    let v = 0;
    for (let k = 0; k < nq; k++) {
        let values = new Array(nmodes);
        let modes = new Array(nmodes);
        for (let n = 0; n < nmodes; n++) {
            values[n] = flatValues[e++];
            let atoms = new Array(natoms);
            for (let a = 0; a < natoms; a++) {
                atoms[a] = [
                    [flatVectors[v], flatVectors[v + 1]],
                    [flatVectors[v + 2], flatVectors[v + 3]],
                    [flatVectors[v + 4], flatVectors[v + 5]],
                ];
                v += 6;
            }
            modes[n] = atoms;
        }
        eigenvalues.push(values);
        vectors.push(modes);
    }
    return Object.assign({}, packed.data, { eigenvalues: eigenvalues, vectors: vectors });
}

class InlineMixing {
    /*
    the same calls as the worker, on the page itself (no Worker available)
    */
    constructor() {
        this.sampled = null;
    }

    async setPair(raws, entries, dielectrics, onProgress) {
        this.sampled = null;
        let sampled = samplePair(raws, entries, dielectrics);
        let reference = await computeReferenceEigenvalues(sampled, {
            progress: (done, total) => onProgress && onProgress(done, total),
        });
        this.sampled = sampled;
        return { summary: summarizePair(sampled), reference: reference };
    }

    async mix(x, massFraction, onProgress) {
        return computeMixedPhonon(this.sampled, x, massFraction, {
            progress: (done, total) => onProgress && onProgress(done, total),
        });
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
        } else {
            job.resolve(message.result);
        }
    }

    failAll(error) {
        let jobs = Array.from(this.pending.values());
        this.pending.clear();
        jobs.forEach((job) => job.reject(error));
    }

    setPair(raws, entries, dielectrics, onProgress) {
        return this.request({ type: 'pair', raws: raws, entries: entries, dielectrics: dielectrics }, onProgress);
    }

    mix(x, massFraction, onProgress) {
        let promise = this.request({ type: 'mix', x: x, massFraction: massFraction }, onProgress);
        this.running = this.nextId;
        return promise;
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
