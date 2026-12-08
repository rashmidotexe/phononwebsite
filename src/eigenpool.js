/*
Eigenvalues of several large hermitian matrices at once, one per worker
(eigenworker.js): the mixing worker builds D(q) for one q-point after the other
and hands each to the next free worker, so a step of a large common cell runs on
several cores. A matrix travels as its lower triangle (packHermitian in
mixingphonons.js), transferred, not copied.

    pool.solve(packed, size, weights) -> Promise of { values, weights }
        values: the eigenvalues, ascending (as solveComplexHermitianWithEigenWasm)
        weights: null, or { factors, groups, ngroups } -> the share of each atom
        type in every mode (modeWeights)
    pool.abort()      stops every solve (the workers are replaced)
    pool.terminate()  ends the workers
*/
import { solveComplexHermitianWithEigenWasm, solvePackedHermitianValues } from './eigenwasm.js';

export function unpackHermitian(packed, size) {
    let real = [];
    let imag = [];
    for (let row = 0; row < size; row++) {
        real.push(new Float64Array(size));
        imag.push(new Float64Array(size));
    }
    let v = 0;
    for (let row = 0; row < size; row++) {
        for (let col = 0; col <= row; col++, v++) {
            real[row][col] = packed.re[v];
            imag[row][col] = packed.im[v];
            real[col][row] = packed.re[v];
            imag[col][row] = -packed.im[v];
        }
    }
    return { real: real, imag: imag };
}

export function modeWeights(flat, size, factors, groups, ngroups) {
    /*
    the share of each atom type in every mode, from the mass-weighted eigenvectors
    (flat: (mode size + row) 2 + re/im): the displacement of atom a is the
    eigenvector component times factors[a], groups[a] its type
    */
    let natoms = size / 3;
    let shares = new Array(size);
    for (let n = 0; n < size; n++) {
        let totals = new Array(ngroups).fill(0);
        let all = 0;
        for (let a = 0; a < natoms; a++) {
            let w = 0;
            for (let d = 0; d < 3; d++) {
                let offset = 2 * (n * size + 3 * a + d);
                let re = flat[offset] * factors[a];
                let im = flat[offset + 1] * factors[a];
                w += re * re + im * im;
            }
            totals[groups[a]] += w;
            all += w;
        }
        shares[n] = all > 0 ? totals.map((t) => t / all) : totals;
    }
    return shares;
}

export async function solvePacked(packed, size, weights) {
    // one solve, as a pool worker does it
    if (!weights) {
        return { values: await solvePackedHermitianValues(packed, size), weights: null };
    }
    let matrix = unpackHermitian(packed, size);
    let solution = await solveComplexHermitianWithEigenWasm(matrix.real, matrix.imag, { vectors: 'flat' });
    return {
        values: solution.values,
        weights: modeWeights(solution.vectors, size, weights.factors, weights.groups, weights.ngroups),
    };
}

export class EigenPool {
    constructor(count, url) {
        this.count = count;
        this.url = url;
        this.workers = [];
        this.idle = [];
        this.queue = [];
        this.jobs = new Map();
        this.nextId = 1;
    }

    get size() {
        return this.count;
    }

    spawn() {
        let worker = new Worker(this.url, { type: 'module' });
        worker.onmessage = (event) => {
            let message = event.data;
            let job = this.jobs.get(message.id);
            this.jobs.delete(message.id);
            this.release(worker);
            if (!job) {
                return;
            }
            if (message.type === 'error') {
                job.reject(new Error(message.message));
            } else {
                job.resolve({ values: message.values, weights: message.weights });
            }
        };
        worker.onerror = (event) => {
            event.preventDefault();
            let message = event.message || 'Eigen worker failed';
            this.drop(worker, new Error(message));
        };
        this.workers.push(worker);
        return worker;
    }

    drop(worker, error) {
        // a worker that failed: its job fails, a new worker takes its place
        worker.terminate();
        this.workers = this.workers.filter((w) => w !== worker);
        this.idle = this.idle.filter((w) => w !== worker);
        for (let [id, job] of this.jobs) {
            if (job.worker === worker) {
                this.jobs.delete(id);
                job.reject(error);
            }
        }
        this.next();
    }

    release(worker) {
        this.idle.push(worker);
        this.next();
    }

    next() {
        while (this.queue.length) {
            let worker = this.idle.pop() || (this.workers.length < this.count ? this.spawn() : null);
            if (!worker) {
                return;
            }
            let job = this.queue.shift();
            job.worker = worker;
            this.jobs.set(job.id, job);
            worker.postMessage(job.message, job.transfer);
        }
    }

    solve(packed, size, weights = null) {
        return new Promise((resolve, reject) => {
            let id = this.nextId++;
            let message = { id: id, size: size, re: packed.re, im: packed.im, weights: weights };
            this.queue.push({ id: id, message: message, transfer: [packed.re.buffer, packed.im.buffer], resolve: resolve, reject: reject });
            this.next();
        });
    }

    abort() {
        // a solve cannot be stopped inside WebAssembly: the busy workers go
        let error = new Error('Eigen pool aborted');
        this.queue.forEach((job) => job.reject(error));
        this.queue = [];
        let busy = new Set();
        for (let job of this.jobs.values()) {
            busy.add(job.worker);
            job.reject(error);
        }
        this.jobs.clear();
        busy.forEach((worker) => worker.terminate());
        this.workers = this.workers.filter((w) => !busy.has(w));
    }

    terminate() {
        this.abort();
        this.workers.forEach((worker) => worker.terminate());
        this.workers = [];
        this.idle = [];
    }
}
