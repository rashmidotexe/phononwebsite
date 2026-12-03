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
