/*
Worker of the mixing page (see mixingjobs.js). It holds one sampled pair and
answers:

    { id, type: 'pair', raws, entries, dielectrics } -> { type: 'pair', result: { summary, reference } }
    { id, type: 'mix', x, massFraction }              -> { type: 'mix', packed }
                                                         (the bands: frequencies and mode weights)
    { id, type: 'vectors', x, massFraction, k, after } -> { type: 'vectors', flat, nmodes, natoms }
                                                         (the displacements at q-point k; dropped
                                                         once a step newer than mix `after` starts)
    { id, type: 'cancel' }                             stops mix id at its next pause

with { type: 'progress', done, total } along the way, { type: 'error', message }
on failure and { type: 'cancelled' } for a step that was stopped. A long step
pauses about every 0.1 s, so that a cancel (or a newer step) is read in time.
*/
import { computeMixedPhonon, computeReferenceEigenvalues } from './mixingphonons.js';
import { MixingCancelled, packMixedData, packModes, samplePair, summarizePair } from './mixingjobs.js';

const PAUSE_MS = 100;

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
    let pair = samplePair(message.raws, message.entries, message.dielectrics);
    let reference = await computeReferenceEigenvalues(pair, { progress: progressFor(message.id, false) });
    sampled = pair;
    self.postMessage({ id: message.id, type: 'pair', result: { summary: summarizePair(pair), reference: reference } });
}

async function mix(message) {
    await pairReady;
    if (cancelled.has(message.id) || newestMix > message.id) {
        throw new MixingCancelled();
    }
    if (!sampled) {
        throw new Error('No pair of materials to mix');
    }
    let data = await computeMixedPhonon(sampled, message.x, message.massFraction,
        { vectors: false, progress: progressFor(message.id, true) });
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
