/*
Worker of the mixing page (see mixingjobs.js). It holds one sampled pair and
answers:

    { id, type: 'pair', raws, entries, dielectrics, options } -> { type: 'pair', result: { summary, reference } }
    { id, type: 'mix', x, massFraction, weights }     -> { type: 'mix', packed }
                                                         (the bands: frequencies, and mode weights unless weights: false)
    { id, type: 'vectors', x, massFraction, k, after } -> { type: 'vectors', flat, nmodes, natoms }
                                                         (the displacements at q-point k; dropped
                                                         once a step newer than mix `after` starts)
    { id, type: 'cancel' }                             stops mix id at its next pause

with { type: 'progress', done, total } along the way, { type: 'error', message }
on failure and { type: 'cancelled' } for a step that was stopped. A long step
pauses about every 0.1 s, so that a cancel (or a newer step) is read in time.
*/
import { EigenPool } from './eigenpool.js';
import { computeMixedPhonon } from './mixingphonons.js';
import { MixingCancelled, matrixRows, packMixedData, packModes, preparePair } from './mixingjobs.js';

const PAUSE_MS = 100;
// the eigenvalues of a large cell on several cores (eigenpool.js): at most this
// many workers, and one core left for the page
const POOL_WORKERS = 4;
// below this many rows of D a solve takes a few ms: no pool
const POOL_MIN_ROWS = 300;

let pool = null;

function poolFor(rows) {
    if (rows < POOL_MIN_ROWS || typeof Worker === 'undefined') {
        return null;
    }
    let cores = (self.navigator && self.navigator.hardwareConcurrency) || 2;
    let count = Math.max(1, Math.min(POOL_WORKERS, cores - 1));
    if (count < 2) {
        return null;
    }
    if (!pool) {
        pool = new EigenPool(count, new URL('./eigenworker.js', import.meta.url));
    }
    return pool;
}

let sampled = null;
// the pair is set before any step runs
let pairReady = Promise.resolve();
let cancelled = new Set();
let newestMix = 0;

function pause() {
    return new Promise((resolve) => setTimeout(resolve, 0));
}

function progressFor(id, isMix) {
    let last = Date.now();
    return async (done, total) => {
        let now = Date.now();
        if (now - last < PAUSE_MS && done < total) {
            return;
        }
        last = now;
        self.postMessage({ id: id, type: 'progress', done: done, total: total });
        if (isMix) {
            await pause();
            if (cancelled.has(id) || newestMix > id) {
                throw new MixingCancelled();
            }
        }
    };
}

function fail(id, error) {
    if (error instanceof MixingCancelled) {
        self.postMessage({ id: id, type: 'cancelled' });
    } else {
        console.error(error);
        self.postMessage({ id: id, type: 'error', message: error && error.message ? error.message : String(error) });
    }
}

async function setPair(message) {
    sampled = null;
    // the workers of the last pair hold memory sized for its matrices
    if (pool) {
        pool.terminate();
        pool = null;
    }
    let options = Object.assign({}, message.options || {}, { poolFor: poolFor });
    let pair = await preparePair(message.raws, message.entries, message.dielectrics, options,
        progressFor(message.id, false));
    sampled = pair.sampled;
    self.postMessage({ id: message.id, type: 'pair', result: { summary: pair.summary, reference: pair.reference } });
}

async function mix(message) {
    await pairReady;
    if (cancelled.has(message.id) || newestMix > message.id) {
        throw new MixingCancelled();
    }
    if (!sampled) {
        throw new Error('No pair of materials to mix');
    }
    let rows = matrixRows(sampled);
    let data = await computeMixedPhonon(sampled, message.x, message.massFraction,
        { vectors: false, weights: message.weights !== false, progress: progressFor(message.id, true), pool: poolFor(rows) });
    let packed = packMixedData(data);
    self.postMessage({ id: message.id, type: 'mix', packed: packed },
        [packed.eigenvalues.buffer, packed.vectors.buffer, packed.weights.buffer]);
}

async function vectors(message) {
    await pairReady;
    let stale = () => newestMix > message.after;
    if (stale()) {
        throw new MixingCancelled();
    }
    if (!sampled) {
        throw new Error('No pair of materials to mix');
    }
    let data = await computeMixedPhonon(sampled, message.x, message.massFraction, {
        vectors: message.k,
        progress: async () => {
            await pause();
            if (stale()) {
                throw new MixingCancelled();
            }
        },
    });
    let modes = data.vectors[message.k];
    let flat = packModes(modes, data.natoms);
    self.postMessage({ id: message.id, type: 'vectors', flat: flat, nmodes: modes.length, natoms: data.natoms }, [flat.buffer]);
}

self.onmessage = (event) => {
    let message = event.data;
    if (message.type === 'cancel') {
        cancelled.add(message.id);
        return;
    }
    if (message.type === 'pair') {
        pairReady = setPair(message).catch((error) => fail(message.id, error));
        return;
    }
    if (message.type === 'mix') {
        newestMix = Math.max(newestMix, message.id);
        mix(message).catch((error) => fail(message.id, error)).finally(() => cancelled.delete(message.id));
        return;
    }
    if (message.type === 'vectors') {
        vectors(message).catch((error) => fail(message.id, error));
    }
};
