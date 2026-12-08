import createEigenModule from './eigen_solver.generated.mjs';
import createEigenSimdModule from './eigen_solver_simd.generated.mjs';

// a module of one function returning a v128 constant: valid only where the browser
// has WebAssembly SIMD (Chrome 91, Firefox 89, Safari 16.4 and later)
const SIMD_PROBE = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0,
    10, 10, 1, 8, 0, 65, 0, 253, 15, 253, 98, 11]);

export function hasWasmSimd() {
    try {
        return typeof WebAssembly === 'object' && WebAssembly.validate(SIMD_PROBE);
    } catch (error) {
        return false;
    }
}

async function createSolverModule() {
    // the SIMD build (about 1.5 times faster) where it runs, the plain one otherwise
    if (hasWasmSimd()) {
        try {
            return await createEigenSimdModule();
        } catch (error) {
            console.log('Eigen SIMD solver unavailable, using the plain build:', error);
        }
    }
    return createEigenModule();
}

let modulePromise = null;
let moduleInstance = null;
let solveHermitianEigen = null;
let solveHermitianValues = null;
let matrixBuffer = null;
let solveBufferValues = null;
let rankUpdater = null;

export async function initEigenWasmSolver() {
    if (moduleInstance) {
        return moduleInstance;
    }
    if (!modulePromise) {
        modulePromise = createSolverModule()
            .then((module) => {
                moduleInstance = module;
                solveHermitianEigen = module.cwrap(
                    'solve_hermitian_eigen',
                    'number',
                    ['number', 'number', 'number', 'number']
                );
                // the eigenvalues alone (builds of the solver before it have none)
                solveHermitianValues = typeof module._solve_hermitian_eigenvalues === 'function'
                    ? module.cwrap('solve_hermitian_eigenvalues', 'number', ['number', 'number', 'number'])
                    : null;
                // the matrix written straight into the solver's own buffer (one copy)
                if (typeof module._matrix_buffer === 'function' && module.HEAPF64) {
                    matrixBuffer = module.cwrap('matrix_buffer', 'number', ['number']);
                    solveBufferValues = module.cwrap('solve_buffer_eigenvalues', 'number', ['number', 'number']);
                }
                if (typeof module._hermitian_rank_update === 'function' && module.HEAPF64) {
                    rankUpdater = createRankUpdater(module);
                }
                return moduleInstance;
            })
            .catch((error) => {
                modulePromise = null;
                throw error;
            });
    }
    return modulePromise;
}

export async function solveComplexHermitianWithEigenWasm(matrixReal, matrixImag, options = {}) {
    /*
    eigenvalues and eigenvectors of a hermitian matrix given as its real and
    imaginary parts. options.vectors: 'nested' (default) vectors[mode][row] = [re, im];
    'flat' one Float64Array, (mode size + row) 2 + (0: re, 1: im); 'none' no vectors
    (not computed at all: several times faster for large matrices)
    */
    let vectorsMode = options.vectors || 'nested';
    let module = await initEigenWasmSolver();
    let size = matrixReal.length;
    if (!size) {
        return {
            values: [],
            vectors: [],
        };
    }

    if (vectorsMode === 'none' && solveBufferValues) {
        return {
            values: solveBuffered(module, size, (heap, base) => {
                // the lower triangle, column-major: (row, col) at 2 (col size + row)
                for (let row = 0; row < size; row++) {
                    let re = matrixReal[row];
                    let im = matrixImag[row];
                    for (let col = 0; col <= row; col++) {
                        let offset = base + 2 * (col * size + row);
                        heap[offset] = re[col];
                        heap[offset + 1] = im[col];
                    }
                }
            }),
            vectors: null,
        };
    }

    let matrixPtr = module._malloc(size * size * 16);
    let valuesPtr = module._malloc(size * 8);
    let valuesOnly = vectorsMode === 'none' && solveHermitianValues;
    let vectorsPtr = valuesOnly ? 0 : module._malloc(size * size * 16);

    try {
        for (let col = 0; col < size; col++) {
            for (let row = 0; row < size; row++) {
                let offset = 16 * (col * size + row);
                module.setValue(matrixPtr + offset, matrixReal[row][col], 'double');
                module.setValue(matrixPtr + offset + 8, matrixImag[row][col], 'double');
            }
        }

        let status = valuesOnly ? solveHermitianValues(size, matrixPtr, valuesPtr)
            : solveHermitianEigen(size, matrixPtr, valuesPtr, vectorsPtr);
        if (status !== 0) {
            throw new Error(`Eigen wasm solver failed with status ${status}`);
        }

        let values = [];
        for (let modeIndex = 0; modeIndex < size; modeIndex++) {
            values.push(module.getValue(valuesPtr + modeIndex * 8, 'double'));
        }
        if (vectorsMode === 'none') {
            return { values: values, vectors: null };
        }
        if (vectorsMode === 'flat') {
            let flat = new Float64Array(2 * size * size);
            for (let i = 0; i < flat.length; i++) {
                flat[i] = module.getValue(vectorsPtr + 8 * i, 'double');
            }
            return { values: values, vectors: flat };
        }
        let vectors = [];
        for (let modeIndex = 0; modeIndex < size; modeIndex++) {
            let vector = [];
            for (let row = 0; row < size; row++) {
                let offset = 16 * (modeIndex * size + row);
                vector.push([
                    module.getValue(vectorsPtr + offset, 'double'),
                    module.getValue(vectorsPtr + offset + 8, 'double'),
                ]);
            }
            vectors.push(vector);
        }

        return {
            values: values,
            vectors: vectors,
        };
    } finally {
        if (vectorsPtr) {
            module._free(vectorsPtr);
        }
        module._free(valuesPtr);
        module._free(matrixPtr);
    }
}

function solveBuffered(module, size, fill) {
    // fill(heap, base) writes the lower triangle into the solver's matrix
    let matrixPtr = matrixBuffer(size);
    let valuesPtr = module._malloc(size * 8);
    try {
        // the heap view only now: the buffer may have grown the memory
        fill(module.HEAPF64, matrixPtr / 8);
        let status = solveBufferValues(size, valuesPtr);
        if (status !== 0) {
            throw new Error(`Eigen wasm solver failed with status ${status}`);
        }
        return Array.from(module.HEAPF64.subarray(valuesPtr / 8, valuesPtr / 8 + size));
    } finally {
        module._free(valuesPtr);
    }
}

export async function solvePackedHermitianValues(packed, size) {
    /*
    the eigenvalues (ascending) of a hermitian matrix of size rows given by its lower
    triangle, row by row: packed.re[v], packed.im[v] with v = row (row + 1) / 2 + col,
    col <= row (packHermitian in mixingphonons.js)
    */
    let module = await initEigenWasmSolver();
    if (!size) {
        return [];
    }
    if (!solveBufferValues) {
        let real = [];
        let imag = [];
        for (let row = 0; row < size; row++) {
            real.push(new Float64Array(size));
            imag.push(new Float64Array(size));
            for (let col = 0; col <= row; col++) {
                let v = row * (row + 1) / 2 + col;
                real[row][col] = packed.re[v];
                imag[row][col] = packed.im[v];
                real[col][row] = packed.re[v];
                imag[col][row] = -packed.im[v];
            }
        }
        return (await solveComplexHermitianWithEigenWasm(real, imag, { vectors: 'none' })).values;
    }
    return solveBuffered(module, size, (heap, base) => {
        let re = packed.re;
        let im = packed.im;
        let v = 0;
        for (let row = 0; row < size; row++) {
            for (let col = 0; col <= row; col++, v++) {
                let offset = base + 2 * (col * size + row);
                heap[offset] = re[v];
                heap[offset + 1] = im[v];
            }
        }
    });
}

function createRankUpdater(module) {
    /*
    sum = W W^H over the first `positive` columns of W, minus it over the others
    (lower triangle; Eigen's rankUpdate). columns(size, count) and sum(size) give
    the offsets of W (size x count) and of the sum (size x size) in heap(), both
    column-major with interleaved re, im; fill W, then update(size, count, positive),
    then read the sum. heap() again after columns() or sum(): they may grow the memory.
    */
    let columnsBuffer = module.cwrap('rank_columns_buffer', 'number', ['number', 'number']);
    let sumBuffer = module.cwrap('rank_sum_buffer', 'number', ['number']);
    let update = module.cwrap('hermitian_rank_update', 'number', ['number', 'number', 'number']);
    return {
        heap: () => module.HEAPF64,
        columns: (size, count) => columnsBuffer(size, count) / 8,
        sum: (size) => sumBuffer(size) / 8,
        update: (size, count, positive) => {
            let status = update(size, count, positive);
            if (status !== 0) {
                throw new Error(`Eigen wasm rank update failed with status ${status}`);
            }
        },
    };
}

export function getRankUpdater() {
    // the rank update of the solver module, or null until initEigenWasmSolver has run
    return rankUpdater;
}
