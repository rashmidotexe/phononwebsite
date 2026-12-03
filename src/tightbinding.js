/*
Empirical tight-binding bands of the electrons (Harrison's sp3 model).

The phonon files carry no electronic Hamiltonian, so the model is built from the
structure alone: one s and three p orbitals per atom, Slater-Koster hoppings
between nearest neighbours only,

    V_ll'm = eta_ll'm hbar^2 / (m d^2)

with Harrison's universal coefficients eta and the bond length d of the crystal,
and the on-site energies of the free atoms (Herman-Skillman term values). Both
are from W. A. Harrison, Electronic Structure and the Properties of Solids
(Freeman 1980, Dover 1989), the Solid State Table of the Elements. No spin-orbit
coupling, no d states.

The model gives realistic valence-band widths of the sp-bonded semiconductors but
not quantitative band gaps (they come out too large, often at the wrong point of
the zone). The hopping factor multiplies all four hoppings and leaves the on-site
energies as they are: the tight-binding hopping parameter itself.

A virtual crystal of two materials mixes the on-site energies of each site
linearly with x; the hoppings follow the bond lengths of the mixed structure.

A frozen phonon displaces the atoms along one mode. The bonds are those of the
undistorted crystal; their lengths and directions, and so the hoppings, follow
the displaced atoms. A mode at q other than Gamma is frozen in the smallest
diagonal supercell in which it is periodic.
*/
import { solveComplexHermitianWithEigenWasm } from './eigenwasm.js';

// hbar^2 / m in eV A^2
const HBAR2_OVER_M = 7.62;
// Harrison's universal coefficients (Froyen and Harrison 1979)
export const HARRISON_ETA = { ss: -1.40, sp: 1.84, pps: 3.24, ppp: -0.81 };
// s and p term values in eV (Harrison, Solid State Table of the Elements)
export const TERM_VALUES = {
    Be: [-8.17, -4.14], B: [-12.54, -6.64], C: [-17.52, -8.97], N: [-23.04, -11.47], O: [-29.14, -14.13],
    Mg: [-6.86, -2.99], Al: [-10.11, -4.86], Si: [-13.55, -6.52], P: [-17.10, -8.33], S: [-20.80, -10.27],
    Zn: [-8.40, -3.38], Ga: [-11.37, -4.90], Ge: [-14.38, -6.36], As: [-17.33, -7.91], Se: [-20.32, -9.53],
    Cd: [-7.70, -3.38], In: [-10.12, -4.69], Sn: [-12.50, -5.94], Sb: [-14.80, -7.24], Te: [-17.11, -8.59],
    Hg: [-7.68, -3.48],
};
// valence electrons in the s and p shells
const VALENCE = {
    Be: 2, Mg: 2, Zn: 2, Cd: 2, Hg: 2,
    B: 3, Al: 3, Ga: 3, In: 3,
    C: 4, Si: 4, Ge: 4, Sn: 4,
    N: 5, P: 5, As: 5, Sb: 5,
    O: 6, S: 6, Se: 6, Te: 6,
};
// bonds up to this factor times the shortest one are nearest neighbours (the
// slightly different bonds of wurtzite, chalcopyrite, distorted cells)
const NEIGHBOUR_TOLERANCE = 1.15;
// above this many atoms the page does not compute the bands (a few seconds)
export const MAX_TIGHT_BINDING_ATOMS = 64;

export function unsupportedElements(types) {
    // the elements of a structure Harrison's table has no sp term values for
    return Array.from(new Set(types.filter((type) => !TERM_VALUES[type])));
}

function cross(a, b) {
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
}

function neighbourBonds(lattice, positions) {
    /*
    bonds i -> j + R (R in lattice vectors) of length up to NEIGHBOUR_TOLERANCE times
    the shortest. The nearest images give an upper bound of the shortest distance,
    which sets how many cells a bond can span along each axis; the pairs are then
    scanned without being stored (a 64-atom supercell has about a million)
    */
    let n = positions.length;
    let volume = Math.abs(lattice[0][0] * (lattice[1][1] * lattice[2][2] - lattice[1][2] * lattice[2][1]) -
        lattice[0][1] * (lattice[1][0] * lattice[2][2] - lattice[1][2] * lattice[2][0]) +
        lattice[0][2] * (lattice[1][0] * lattice[2][1] - lattice[1][1] * lattice[2][0]));
    // spacing of the lattice planes along each axis
    let spacing = [0, 1, 2].map((i) => {
        let normal = cross(lattice[(i + 1) % 3], lattice[(i + 2) % 3]);
        return volume / Math.hypot(...normal);
    });
    let scan = (range, visit) => {
        for (let a = 0; a < n; a++) {
            for (let b = 0; b < n; b++) {
                let dx = positions[b][0] - positions[a][0];
                let dy = positions[b][1] - positions[a][1];
                let dz = positions[b][2] - positions[a][2];
                for (let i = -range[0]; i <= range[0]; i++) {
                    for (let j = -range[1]; j <= range[1]; j++) {
                        for (let k = -range[2]; k <= range[2]; k++) {
                            let x = dx + i * lattice[0][0] + j * lattice[1][0] + k * lattice[2][0];
                            let y = dy + i * lattice[0][1] + j * lattice[1][1] + k * lattice[2][1];
                            let z = dz + i * lattice[0][2] + j * lattice[1][2] + k * lattice[2][2];
                            let d = Math.sqrt(x * x + y * y + z * z);
                            if (d > 1e-6) {
                                visit(a, b, i, j, k, x, y, z, d);
                            }
                        }
                    }
                }
            }
        }
    };
    let bound = Infinity;
    scan([1, 1, 1], (a, b, i, j, k, x, y, z, d) => { bound = Math.min(bound, d); });
    // a bond no longer than bound * tolerance spans at most this many cells (plus
    // one for positions anywhere in the cell)
    let range = spacing.map((d) => Math.ceil(bound * NEIGHBOUR_TOLERANCE / d) + 1);
    let shortest = Infinity;
    scan(range, (a, b, i, j, k, x, y, z, d) => { shortest = Math.min(shortest, d); });
    let cutoff = shortest * NEIGHBOUR_TOLERANCE;
    let bonds = [];
    scan(range, (a, b, i, j, k, x, y, z, d) => {
        if (d <= cutoff) {
            bonds.push({ a: a, b: b, R: [i, j, k], v: [x, y, z], d: d });
        }
    });
    return bonds;
}

function slaterKoster(v, d, factor) {
    // the 4x4 block <a, s x y z| H |b, s x y z> of a bond a -> b along v
    let scale = factor * HBAR2_OVER_M / (d * d);
    let ss = scale * HARRISON_ETA.ss;
    let sp = scale * HARRISON_ETA.sp;
    let pps = scale * HARRISON_ETA.pps;
    let ppp = scale * HARRISON_ETA.ppp;
    let l = v.map((c) => c / d);
    let block = [[ss, l[0] * sp, l[1] * sp, l[2] * sp]];
    for (let m = 0; m < 3; m++) {
        let row = [-l[m] * sp];
        for (let q = 0; q < 3; q++) {
            row.push(l[m] * l[q] * (pps - ppp) + (m === q ? ppp : 0));
        }
        block.push(row);
    }
    return block;
}

export function buildTightBindingModel(structure, options = {}) {
    /*
    structure: { lattice (rows, A), positions (cartesian, A), species: per site
    [type] or [type1, type2] with options.x the share of type2 }.
    options.hopping: factor of all hoppings (1: Harrison's).
    options.displacements: cartesian displacement of each atom (A), applied to
    the bonds of the undistorted structure.
    */
    let x = options.x || 0;
    let hopping = options.hopping === undefined ? 1 : options.hopping;
    let species = structure.species.map((types) => (Array.isArray(types) ? types : [types]));
    let missing = unsupportedElements(species.flat());
    if (missing.length) {
        throw new Error('No sp term values for ' + missing.join(', '));
    }
    let mix = (types, value) => (types.length > 1 ? (1 - x) * value(types[0]) + x * value(types[1]) : value(types[0]));
    let onsite = species.map((types) => [0, 1].map((orbital) => mix(types, (type) => TERM_VALUES[type][orbital])));
    let electrons = species.reduce((sum, types) => sum + mix(types, (type) => VALENCE[type]), 0);
    let displacements = options.displacements || null;
    let bonds = neighbourBonds(structure.lattice, structure.positions).map((bond) => {
        if (displacements) {
            bond.v = bond.v.map((c, axis) => c + displacements[bond.b][axis] - displacements[bond.a][axis]);
            bond.d = Math.hypot(bond.v[0], bond.v[1], bond.v[2]);
        }
        return Object.assign(bond, { block: slaterKoster(bond.v, bond.d, hopping) });
    });
    return { natoms: species.length, onsite: onsite, bonds: bonds, electrons: electrons, hopping: hopping };
}

function hamiltonian(model, q) {
    // H(q) in the cell gauge: sum over bonds of the block times exp(2 pi i q.R)
    let size = 4 * model.natoms;
    let real = Array.from({ length: size }, () => new Array(size).fill(0));
    let imag = Array.from({ length: size }, () => new Array(size).fill(0));
    model.onsite.forEach(([es, ep], a) => {
        real[4 * a][4 * a] = es;
        for (let m = 1; m < 4; m++) {
            real[4 * a + m][4 * a + m] = ep;
        }
    });
    model.bonds.forEach((bond) => {
        let phase = 2 * Math.PI * (q[0] * bond.R[0] + q[1] * bond.R[1] + q[2] * bond.R[2]);
        let c = Math.cos(phase);
        let s = Math.sin(phase);
        for (let m = 0; m < 4; m++) {
            for (let p = 0; p < 4; p++) {
                real[4 * bond.a + m][4 * bond.b + p] += bond.block[m][p] * c;
                imag[4 * bond.a + m][4 * bond.b + p] += bond.block[m][p] * s;
            }
        }
    });
    return { real: real, imag: imag };
}

// a long computation lets the page handle input and repaint about this often
const YIELD_MS = 30;

function yieldToPage() {
    // a task, not an animation frame (which waits for a repaint, or forever in a
    // background tab); not clamped like nested timeouts
    if (typeof MessageChannel === 'function') {
        return new Promise((resolve) => {
            let channel = new MessageChannel();
            channel.port1.onmessage = () => {
                channel.port1.close();
                resolve();
            };
            channel.port2.postMessage(null);
        });
    }
    return new Promise((resolve) => setTimeout(resolve, 0));
}

export async function computeTightBindingBands(model, qpoints, options = {}) {
    /*
    the bands along the path (qpoints in reduced coordinates of the reciprocal
    lattice), in eV, the top of the valence band at 0; with the band gap: its size
    and the q indices of the valence-band maximum and conduction-band minimum.
    Two electrons per band: the lowest electrons / 2 bands are filled.
    options.zero: the energy put at 0 instead of the top of the valence band (that
    of another structure, to compare the band edges). options.cancelled: checked
    before each q-point; the result is null when it returns true.
    */
    let raw = [];
    let lastYield = Date.now();
    // q and q + G give the same H (the cell gauge), and -q its complex conjugate:
    // the same energies. In a supercell many points of the path coincide so
    // (126 -> 78 for the 64-atom cell of the W point of silicon)
    let solved = new Map();
    let wrap = (q) => q.map((value) => {
        let w = Math.round((((value % 1) + 1) % 1) * 1e6) / 1e6;
        return w === 1 ? 0 : w;
    }).join(',');
    for (let q of qpoints) {
        let forward = wrap(q);
        let backward = wrap(q.map((value) => -value));
        let key = forward < backward ? forward : backward;
        if (solved.has(key)) {
            raw.push(solved.get(key));
            continue;
        }
        if (Date.now() - lastYield > YIELD_MS) {
            // a slider moved meanwhile can then cancel this computation
            await yieldToPage();
            lastYield = Date.now();
        }
        if (options.cancelled && options.cancelled()) {
            return null;
        }
        let { real, imag } = hamiltonian(model, q);
        let solution = await solveComplexHermitianWithEigenWasm(real, imag, { vectors: 'none' });
        let values = Array.from(solution.values).sort((a, b) => a - b);
        solved.set(key, values);
        raw.push(values);
    }
    let nbands = raw.length ? raw[0].length : 0;
    let filled = Math.round(model.electrons / 2);
    let fractional = Math.abs(model.electrons / 2 - filled) > 1e-6;
    let vbm = -Infinity;
    let cbm = Infinity;
    let vbmIndex = 0;
    let cbmIndex = 0;
    raw.forEach((values, k) => {
        if (filled > 0 && values[filled - 1] > vbm) {
            vbm = values[filled - 1];
            vbmIndex = k;
        }
        if (filled < nbands && values[filled] < cbm) {
            cbm = values[filled];
            cbmIndex = k;
        }
    });
    let top = Number.isFinite(vbm) ? vbm : 0;
    let zero = options.zero === undefined ? top : options.zero;
    return {
        eigenvalues: raw.map((values) => values.map((value) => value - zero)),
        filled: filled,
        fractional: fractional,
        gap: Number.isFinite(cbm) && Number.isFinite(vbm) ? cbm - vbm : null,
        vbmIndex: vbmIndex,
        cbmIndex: cbmIndex,
        valenceWidth: Number.isFinite(vbm) ? vbm - Math.min(...raw.map((values) => values[0])) : null,
        // the band edges before the shift, and the shift
        vbm: Number.isFinite(vbm) ? vbm : null,
        cbm: Number.isFinite(cbm) ? cbm : null,
        offset: zero,
    };
}

export function commensurateSupercell(q, maxRepeat = 8) {
    /*
    the smallest diagonal supercell [n1, n2, n3] in which a mode at q (reduced
    coordinates) is periodic: n_i q_i whole numbers; null when one would need more
    than maxRepeat cells along an axis
    */
    let size = q.map((value) => {
        for (let n = 1; n <= maxRepeat; n++) {
            if (Math.abs(n * value - Math.round(n * value)) < 1e-4) {
                return n;
            }
        }
        return null;
    });
    return size.includes(null) ? null : size;
}

export function frozenPhononStructure(structure, mode, amplitude, supercell) {
    /*
    the supercell of a structure { lattice, positions (cartesian), reduced
    (positions in lattice coordinates), species } and the displacements of a
    frozen phonon: mode { q (reduced), vectors (per atom, cartesian [re, im] for
    x, y, z), atomPhase (the phase of each atom includes q . its position) }.
    The displacement of atom i in cell R is Re(c e_i exp(2 pi i q.(R [+ r_i]))), the
    global phase c chosen to make the pattern as large as possible, scaled so the
    largest displacement is |amplitude| (A); the sign of amplitude picks the half
    period. Returns null when the mode does not move the atoms.
    */
    let [n1, n2, n3] = supercell;
    let lattice = structure.lattice;
    let positions = [];
    let species = [];
    let complex = [];
    for (let i = 0; i < n1; i++) {
        for (let j = 0; j < n2; j++) {
            for (let k = 0; k < n3; k++) {
                structure.positions.forEach((position, a) => {
                    positions.push([0, 1, 2].map((c) => position[c] + i * lattice[0][c] + j * lattice[1][c] + k * lattice[2][c]));
                    species.push(structure.species[a]);
                    let phase = mode.q[0] * i + mode.q[1] * j + mode.q[2] * k;
                    if (mode.atomPhase) {
                        phase += mode.q[0] * structure.reduced[a][0] + mode.q[1] * structure.reduced[a][1] + mode.q[2] * structure.reduced[a][2];
                    }
                    let c = Math.cos(2 * Math.PI * phase);
                    let s = Math.sin(2 * Math.PI * phase);
                    complex.push(mode.vectors[a].map(([re, im]) => [re * c - im * s, re * s + im * c]));
                });
            }
        }
    }
    // the global phase that maximises the sum of the squared real parts:
    // exp(-i arg(sum z^2) / 2)
    let sumRe = 0;
    let sumIm = 0;
    complex.forEach((atom) => atom.forEach(([re, im]) => {
        sumRe += re * re - im * im;
        sumIm += 2 * re * im;
    }));
    let angle = -Math.atan2(sumIm, sumRe) / 2;
    let cg = Math.cos(angle);
    let sg = Math.sin(angle);
    let displacements = complex.map((atom) => atom.map(([re, im]) => re * cg - im * sg));
    let largest = Math.max(...displacements.map((u) => Math.hypot(u[0], u[1], u[2])));
    if (!(largest > 1e-12)) {
        return null;
    }
    let scale = amplitude / largest;
    return {
        lattice: lattice.map((row, axis) => row.map((c) => c * supercell[axis])),
        positions: positions,
        species: species,
        displacements: displacements.map((u) => u.map((c) => c * scale)),
    };
}

export function supercellPath(qpoints, supercell) {
    // the path in reduced coordinates of the reciprocal lattice of the supercell
    return qpoints.map((q) => q.map((value, axis) => value * supercell[axis]));
}

export async function frozenPhononShifts(structure, mode, amplitude, supercell, qpoints, options = {}) {
    /*
    the change of the band gap and of the two band edges when a mode is frozen in
    with a largest displacement of +amplitude and of -amplitude (A), against the
    undistorted supercell. options: x, hopping (as buildTightBindingModel),
    reference (the bands of the undistorted supercell on this path, to reuse),
    cancelled (as computeTightBindingBands). Returns { reference, shifts: [+, -] }
    with each shift { amplitude, gap, dgap, dvbm, dcbm } (eV), null for a mode that
    does not move the atoms, or null when cancelled.
    */
    let path = supercellPath(qpoints, supercell);
    let modelOptions = { x: options.x || 0, hopping: options.hopping === undefined ? 1 : options.hopping };
    let reference = options.reference || null;
    let shifts = [];
    for (let signed of [amplitude, -amplitude]) {
        let frozen = frozenPhononStructure(structure, mode, signed, supercell);
        if (!frozen) {
            return { reference: reference, shifts: null };
        }
        if (!reference) {
            reference = await computeTightBindingBands(buildTightBindingModel(frozen, modelOptions), path,
                { cancelled: options.cancelled });
            if (!reference) {
                return null;
            }
        }
        let bands = await computeTightBindingBands(
            buildTightBindingModel(frozen, Object.assign({ displacements: frozen.displacements }, modelOptions)), path,
            { cancelled: options.cancelled, zero: reference.offset });
        if (!bands) {
            return null;
        }
        let edges = bands.gap !== null && reference.gap !== null && !bands.fractional;
        shifts.push({
            amplitude: signed,
            gap: bands.gap,
            dgap: edges ? bands.gap - reference.gap : null,
            dvbm: edges ? bands.vbm - reference.vbm : null,
            dcbm: edges ? bands.cbm - reference.cbm : null,
        });
    }
    return { reference: reference, shifts: shifts };
}
