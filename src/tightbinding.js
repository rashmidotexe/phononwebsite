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
    the shortest, found among the images within the range that the shortest
    distance could need
    */
    let n = positions.length;
    let volume = Math.abs(lattice[0][0] * (lattice[1][1] * lattice[2][2] - lattice[1][2] * lattice[2][1]) -
        lattice[0][1] * (lattice[1][0] * lattice[2][2] - lattice[1][2] * lattice[2][0]) +
        lattice[0][2] * (lattice[1][0] * lattice[2][1] - lattice[1][1] * lattice[2][0]));
    // spacing of the lattice planes along each axis: how many cells a bond can span
    let spacing = [0, 1, 2].map((i) => {
        let normal = cross(lattice[(i + 1) % 3], lattice[(i + 2) % 3]);
        return volume / Math.hypot(...normal);
    });
    let candidates = [];
    let shortest = Infinity;
    // the shortest bond is no longer than the longest lattice vector
    let reach = Math.max(...lattice.map((row) => Math.hypot(...row)));
    let range = spacing.map((d) => Math.ceil(reach * NEIGHBOUR_TOLERANCE / d) + 1);
    for (let a = 0; a < n; a++) {
        for (let b = 0; b < n; b++) {
            for (let i = -range[0]; i <= range[0]; i++) {
                for (let j = -range[1]; j <= range[1]; j++) {
                    for (let k = -range[2]; k <= range[2]; k++) {
                        let v = [0, 1, 2].map((c) => positions[b][c] + i * lattice[0][c] + j * lattice[1][c] + k * lattice[2][c] - positions[a][c]);
                        let d = Math.hypot(v[0], v[1], v[2]);
                        if (d < 1e-6) {
                            continue;
                        }
                        candidates.push({ a: a, b: b, R: [i, j, k], v: v, d: d });
                        shortest = Math.min(shortest, d);
                    }
                }
            }
        }
    }
    return candidates.filter((bond) => bond.d <= shortest * NEIGHBOUR_TOLERANCE);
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
    let bonds = neighbourBonds(structure.lattice, structure.positions).map((bond) =>
        Object.assign(bond, { block: slaterKoster(bond.v, bond.d, hopping) }));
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

export async function computeTightBindingBands(model, qpoints) {
    /*
    the bands along the path (qpoints in reduced coordinates of the reciprocal
    lattice), in eV, the top of the valence band at 0; with the band gap: its size
    and the q indices of the valence-band maximum and conduction-band minimum.
    Two electrons per band: the lowest electrons / 2 bands are filled.
    */
    let raw = [];
    for (let q of qpoints) {
        let { real, imag } = hamiltonian(model, q);
        let solution = await solveComplexHermitianWithEigenWasm(real, imag, { vectors: 'none' });
        raw.push(Array.from(solution.values).sort((a, b) => a - b));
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
    let zero = Number.isFinite(vbm) ? vbm : 0;
    return {
        eigenvalues: raw.map((values) => values.map((value) => value - zero)),
        filled: filled,
        fractional: fractional,
        gap: Number.isFinite(cbm) && Number.isFinite(vbm) ? cbm - vbm : null,
        vbmIndex: vbmIndex,
        cbmIndex: cbmIndex,
        valenceWidth: Number.isFinite(vbm) ? vbm - Math.min(...raw.map((values) => values[0])) : null,
        // the band energies before the shift, for a reference drawn on the same scale
        offset: zero,
    };
}
