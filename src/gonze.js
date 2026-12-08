import { getRankUpdater } from './eigenwasm.js';

function determinant3x3(matrix) {
    return matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]);
}

function invert3x3(matrix) {
    let det = determinant3x3(matrix);
    if (Math.abs(det) < 1e-16) {
        return null;
    }
    let invDet = 1 / det;
    return [
        [
            (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1]) * invDet,
            (matrix[0][2] * matrix[2][1] - matrix[0][1] * matrix[2][2]) * invDet,
            (matrix[0][1] * matrix[1][2] - matrix[0][2] * matrix[1][1]) * invDet,
        ],
        [
            (matrix[1][2] * matrix[2][0] - matrix[1][0] * matrix[2][2]) * invDet,
            (matrix[0][0] * matrix[2][2] - matrix[0][2] * matrix[2][0]) * invDet,
            (matrix[0][2] * matrix[1][0] - matrix[0][0] * matrix[1][2]) * invDet,
        ],
        [
            (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]) * invDet,
            (matrix[0][1] * matrix[2][0] - matrix[0][0] * matrix[2][1]) * invDet,
            (matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]) * invDet,
        ],
    ];
}

function multiplyRowByMatrix(row, matrix) {
    return [
        row[0] * matrix[0][0] + row[1] * matrix[1][0] + row[2] * matrix[2][0],
        row[0] * matrix[0][1] + row[1] * matrix[1][1] + row[2] * matrix[2][1],
        row[0] * matrix[0][2] + row[1] * matrix[1][2] + row[2] * matrix[2][2],
    ];
}

function multiplyMatrixByVector(matrix, vector) {
    return [
        matrix[0][0] * vector[0] + matrix[0][1] * vector[1] + matrix[0][2] * vector[2],
        matrix[1][0] * vector[0] + matrix[1][1] * vector[1] + matrix[1][2] * vector[2],
        matrix[2][0] * vector[0] + matrix[2][1] * vector[1] + matrix[2][2] * vector[2],
    ];
}

function dot3(left, right) {
    return left[0] * right[0] + left[1] * right[1] + left[2] * right[2];
}

function complexScaleAssign(target, scale) {
    target[0] *= scale;
    target[1] *= scale;
}

function createComplexBlockTensor(natoms) {
    let tensor = [];
    for (let i = 0; i < natoms; i++) {
        let row = [];
        for (let j = 0; j < natoms; j++) {
            let block = [];
            for (let alpha = 0; alpha < 3; alpha++) {
                let components = [];
                for (let beta = 0; beta < 3; beta++) {
                    components.push([0, 0]);
                }
                block.push(components);
            }
            row.push(block);
        }
        tensor.push(row);
    }
    return tensor;
}

function getDielectricPart(q, dielectric) {
    let total = 0;
    for (let i = 0; i < 3; i++) {
        for (let j = 0; j < 3; j++) {
            total += q[i] * dielectric[i][j] * q[j];
        }
    }
    return total;
}

function getKKTensor(gVector, qCart, qDirectionCart, dielectric, lambda, tolerance) {
    let qK = [
        gVector[0] + qCart[0],
        gVector[1] + qCart[1],
        gVector[2] + qCart[2],
    ];
    let norm = Math.sqrt(dot3(qK, qK));
    let kk = [
        [0, 0, 0],
        [0, 0, 0],
        [0, 0, 0],
    ];

    if (norm < tolerance) {
        if (!qDirectionCart) {
            return kk;
        }
        let dielectricPart = getDielectricPart(qDirectionCart, dielectric);
        if (!(Math.abs(dielectricPart) > 1e-16)) {
            return kk;
        }
        for (let i = 0; i < 3; i++) {
            for (let j = 0; j < 3; j++) {
                kk[i][j] = qDirectionCart[i] * qDirectionCart[j] / dielectricPart;
            }
        }
        return kk;
    }

    let dielectricPart = getDielectricPart(qK, dielectric);
    if (!(Math.abs(dielectricPart) > 1e-16)) {
        return kk;
    }
    let l2 = 4 * lambda * lambda;
    let prefactor = Math.exp(-dielectricPart / l2) / dielectricPart;
    for (let i = 0; i < 3; i++) {
        for (let j = 0; j < 3; j++) {
            kk[i][j] = qK[i] * qK[j] * prefactor;
        }
    }
    return kk;
}

function getDdTensorPart(gList, qCart, qDirectionCart, dielectric, positionsCar, lambda, tolerance) {
    let natoms = positionsCar.length;
    // sum over G of KK(G + q) exp(2 pi i G.(r_i - r_j)); the phase factorizes into
    // exp(2 pi i G.r_i) exp(-2 pi i G.r_j), so only one cos/sin per atom and G
    let sumReal = new Float64Array(natoms * natoms * 9);
    let sumImag = new Float64Array(natoms * natoms * 9);
    let cosAtom = new Float64Array(natoms);
    let sinAtom = new Float64Array(natoms);

    for (let gIndex = 0; gIndex < gList.length; gIndex++) {
        let gVector = gList[gIndex];
        let kk = getKKTensor(gVector, qCart, qDirectionCart, dielectric, lambda, tolerance);
        if (kk.every((row) => row.every((value) => value === 0))) {
            continue;
        }
        for (let i = 0; i < natoms; i++) {
            let phase = 2 * Math.PI * dot3(positionsCar[i], gVector);
            cosAtom[i] = Math.cos(phase);
            sinAtom[i] = Math.sin(phase);
        }
        for (let i = 0; i < natoms; i++) {
            for (let j = 0; j < natoms; j++) {
                let cosPhase = cosAtom[i] * cosAtom[j] + sinAtom[i] * sinAtom[j];
                let sinPhase = sinAtom[i] * cosAtom[j] - cosAtom[i] * sinAtom[j];
                let offset = (i * natoms + j) * 9;
                for (let alpha = 0; alpha < 3; alpha++) {
                    for (let beta = 0; beta < 3; beta++) {
                        let value = kk[alpha][beta];
                        sumReal[offset + alpha * 3 + beta] += value * cosPhase;
                        sumImag[offset + alpha * 3 + beta] += value * sinPhase;
                    }
                }
            }
        }
    }

    let ddPart = createComplexBlockTensor(natoms);
    for (let i = 0; i < natoms; i++) {
        for (let j = 0; j < natoms; j++) {
            let offset = (i * natoms + j) * 9;
            for (let alpha = 0; alpha < 3; alpha++) {
                for (let beta = 0; beta < 3; beta++) {
                    ddPart[i][j][alpha][beta][0] = sumReal[offset + alpha * 3 + beta];
                    ddPart[i][j][alpha][beta][1] = sumImag[offset + alpha * 3 + beta];
                }
            }
        }
    }
    return ddPart;
}

function multiplyBorns(ddIn, born) {
    let natoms = born.length;
    let dd = createComplexBlockTensor(natoms);

    for (let i = 0; i < natoms; i++) {
        for (let j = 0; j < natoms; j++) {
            for (let alpha = 0; alpha < 3; alpha++) {
                for (let beta = 0; beta < 3; beta++) {
                    let target = dd[i][j][alpha][beta];
                    for (let alphaPrime = 0; alphaPrime < 3; alphaPrime++) {
                        for (let betaPrime = 0; betaPrime < 3; betaPrime++) {
                            let zz = born[i][alphaPrime][alpha] * born[j][betaPrime][beta];
                            target[0] += ddIn[i][j][alphaPrime][betaPrime][0] * zz;
                            target[1] += ddIn[i][j][alphaPrime][betaPrime][1] * zz;
                        }
                    }
                }
            }
        }
    }

    return dd;
}

export function reducedLatticeBasis(lattice) {
    /*
    an LLL-reduced basis (delta 0.99) of the lattice spanned by the rows of
    `lattice`, and the integer matrix U (det +-1) with basis = U lattice: short,
    nearly orthogonal rows, the same lattice whatever basis it came in
    */
    let b = lattice.map((row) => row.slice());
    let U = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let dot = (p, q) => p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    let k = 1;
    for (let guard = 0; k < 3 && guard < 10000; guard++) {
        // Gram-Schmidt of the current rows
        let star = [];
        let mu = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
        for (let i = 0; i < 3; i++) {
            let v = b[i].slice();
            for (let j = 0; j < i; j++) {
                mu[i][j] = dot(b[i], star[j]) / dot(star[j], star[j]);
                v = v.map((value, d) => value - mu[i][j] * star[j][d]);
            }
            star.push(v);
        }
        // size reduction of row k
        for (let j = k - 1; j >= 0; j--) {
            let r = Math.round(mu[k][j]);
            if (r !== 0) {
                b[k] = b[k].map((value, d) => value - r * b[j][d]);
                U[k] = U[k].map((value, d) => value - r * U[j][d]);
                for (let l = 0; l < j; l++) {
                    mu[k][l] -= r * mu[j][l];
                }
                mu[k][j] -= r;
            }
        }
        // Lovasz condition (the Gram-Schmidt rows do not change in the size reduction)
        if (dot(star[k], star[k]) >= (0.99 - mu[k][k - 1] * mu[k][k - 1]) * dot(star[k - 1], star[k - 1])) {
            k += 1;
        } else {
            [b[k], b[k - 1]] = [b[k - 1], b[k]];
            [U[k], U[k - 1]] = [U[k - 1], U[k]];
            k = Math.max(k - 1, 1);
        }
    }
    return { basis: b, U: U };
}

function getQCart(direction, primitiveLattice) {
    let inverseLattice = invert3x3(primitiveLattice);
    if (!inverseLattice) {
        return null;
    }
    return multiplyMatrixByVector(inverseLattice, direction);
}

function reduceIntoZone(qpoint, primitiveLattice) {
    /*
    The G list is a sphere about G = 0, so the truncated sum over q + G is accurate
    only for q near the origin: a q several reciprocal vectors out (a folded cell is
    sampled at q + g far outside the first zone, and the reduced coordinates of a
    skewed common cell can be large) loses terms, and D(q + G) no longer equals D(q)
    up to the gauge phase. Evaluate at q0 = q - G0 instead, G0 the reciprocal lattice
    vector nearest to q (cartesian; from the rounded reduced q, then moving to a
    shorter neighbour while there is one), and restore
        D(q)_ij = exp(2 pi i G0.(r_j - r_i)) D(q0)_ij
    which the infinite sum satisfies. On the zone boundary several G0 are equally
    near; the sum is then averaged over all of them, so that the same set of points
    is evaluated whichever representative of q (and whichever basis of the cell) the
    caller uses. Returns the representatives: q0 (reduced) and G0 (cartesian, or null
    for q itself).
    */
    // the search runs in an LLL-reduced basis of the reciprocal lattice (rows: the
    // reciprocal vectors, the columns of L^-1), where the nearest G0 and the equally
    // near ones lie within a step or two of the rounded q whatever basis the cell
    // came in; q' = q U^-1 there, and a shift m' there is m' U in the cell's basis
    let inverse = invert3x3(primitiveLattice);
    let reciprocal = [0, 1, 2].map((k) => [inverse[0][k], inverse[1][k], inverse[2][k]]);
    let { basis, U } = reducedLatticeBasis(reciprocal);
    let toReduced = invert3x3(U).map((row) => row.map(Math.round));
    let q = multiplyRowByMatrix(qpoint, toReduced);
    let length = (shift) => {
        let c = multiplyRowByMatrix(q.map((v, k) => v - shift[k]), basis);
        return c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
    };
    let shift = q.map((v) => Math.round(v));
    let best = length(shift);
    let zero = length([0, 0, 0]);
    if (zero <= best) {
        shift = [0, 0, 0];
        best = zero;
    }
    for (let improved = true; improved;) {
        improved = false;
        for (let a = -2; a <= 2; a++) {
            for (let b = -2; b <= 2; b++) {
                for (let c = -2; c <= 2; c++) {
                    let trial = [shift[0] + a, shift[1] + b, shift[2] + c];
                    let value = length(trial);
                    if (value < best * (1 - 1e-9)) {
                        best = value;
                        shift = trial;
                        improved = true;
                    }
                }
            }
        }
    }
    // the equally near ones: neighbours of the nearest
    let out = [];
    for (let a = -2; a <= 2; a++) {
        for (let b = -2; b <= 2; b++) {
            for (let c = -2; c <= 2; c++) {
                let trial = [shift[0] + a, shift[1] + b, shift[2] + c];
                if (length(trial) <= best * (1 + 1e-9)) {
                    // back in the basis of the cell
                    let G = multiplyRowByMatrix(trial, U).map(Math.round);
                    let none = G.every((v) => v === 0);
                    out.push({
                        reduced: none ? qpoint : qpoint.map((v, k) => v - G[k]),
                        shift: none ? null : getQCart(G, primitiveLattice),
                    });
                }
            }
        }
    }
    return out;
}

function shiftPhase(shift, positionsCar, i, j) {
    // exp(2 pi i G0.(r_j - r_i)) as [cos, sin]
    let angle = 2 * Math.PI * (shift[0] * (positionsCar[j][0] - positionsCar[i][0]) +
        shift[1] * (positionsCar[j][1] - positionsCar[i][1]) + shift[2] * (positionsCar[j][2] - positionsCar[i][2]));
    return [Math.cos(angle), Math.sin(angle)];
}

export function getGonzeReciprocalCorrection(payload, qpoint, qDirection = null) {
    if (!payload.nac || payload.nac.method !== 'gonze') {
        return null;
    }
    if (!getQCart(qpoint, payload.primitive_lattice)) {
        return null;
    }
    let qDirectionCart = qDirection ? getQCart(qDirection, payload.primitive_lattice) : null;
    let natoms = payload.masses.length;
    let zones = reduceIntoZone(qpoint, payload.primitive_lattice);
    let dd = null;
    for (let zone of zones) {
        let ddPart = getDdTensorPart(
            payload.nac.g_list,
            getQCart(zone.reduced, payload.primitive_lattice),
            qDirectionCart,
            payload.nac.dielectric,
            payload.nac.positions_car,
            payload.nac.lambda,
            payload.nac.q_direction_tolerance || 1e-5
        );
        let part = multiplyBorns(ddPart, payload.nac.born);
        if (!dd) {
            dd = createComplexBlockTensor(natoms);
        }
        for (let i = 0; i < natoms; i++) {
            for (let j = 0; j < natoms; j++) {
                let [c, sn] = zone.shift ? shiftPhase(zone.shift, payload.nac.positions_car, i, j) : [1, 0];
                for (let alpha = 0; alpha < 3; alpha++) {
                    for (let beta = 0; beta < 3; beta++) {
                        let value = part[i][j][alpha][beta];
                        dd[i][j][alpha][beta][0] += (value[0] * c - value[1] * sn) / zones.length;
                        dd[i][j][alpha][beta][1] += (value[0] * sn + value[1] * c) / zones.length;
                    }
                }
            }
        }
    }

    for (let i = 0; i < natoms; i++) {
        for (let alpha = 0; alpha < 3; alpha++) {
            for (let beta = 0; beta < 3; beta++) {
                dd[i][i][alpha][beta][0] -= payload.nac.dd_q0.real[i][alpha][beta];
                dd[i][i][alpha][beta][1] -= payload.nac.dd_q0.imag[i][alpha][beta];
            }
        }
    }

    for (let i = 0; i < natoms; i++) {
        for (let j = 0; j < natoms; j++) {
            let scale = payload.nac.nac_factor / Math.sqrt(payload.masses[i] * payload.masses[j]);
            for (let alpha = 0; alpha < 3; alpha++) {
                for (let beta = 0; beta < 3; beta++) {
                    complexScaleAssign(dd[i][j][alpha][beta], scale);
                }
            }
        }
    }

    return dd;
}

// ---------------------------------------------------------------------------
// real-space part of the Ewald dipole-dipole sum (Gonze & Lee, PRB 55, 10355
// (1997), eqs. 71-75). phonopy keeps only the damped reciprocal-space sum, with an
// Ewald parameter lambda chosen per cell: that sum alone depends on lambda, the
// rest of the dipole interaction staying in the short-range force constants.
// Adding the real-space remainder gives the full dipole-dipole term, independent
// of lambda, so a mixture can subtract and rebuild all of it.
// ---------------------------------------------------------------------------

function erfc(x) {
    /*
    complementary error function to ~1e-15: Taylor series of erf below 3, Lentz
    continued fraction above
    */
    if (x < 0) {
        return 2 - erfc(-x);
    }
    if (x < 3) {
        let term = x;
        let sum = x;
        let x2 = x * x;
        for (let n = 1; n < 200; n++) {
            term *= -x2 / n;
            let add = term / (2 * n + 1);
            sum += add;
            if (Math.abs(add) < 1e-17 * Math.abs(sum)) {
                break;
            }
        }
        return 1 - (2 / Math.sqrt(Math.PI)) * sum;
    }
    // erfc(x) = exp(-x^2)/sqrt(pi) * 1/(x + (1/2)/(x + 1/(x + (3/2)/(x + ...))))
    let tiny = 1e-300;
    let f = x;
    let c = x;
    let d = 0;
    for (let n = 1; n < 300; n++) {
        let a = n / 2;
        d = x + a * d;
        d = Math.abs(d) < tiny ? tiny : d;
        c = x + a / c;
        c = Math.abs(c) < tiny ? tiny : c;
        d = 1 / d;
        let delta = c * d;
        f *= delta;
        if (Math.abs(delta - 1) < 1e-16) {
            break;
        }
    }
    return Math.exp(-x * x) / Math.sqrt(Math.PI) / f;
}

function getRealSpaceTerms(payload) {
    /*
    the real-space Ewald terms of the payload, cached on it: for every atom pair
    i <= j and lattice vector R with d = R + r_j - r_i inside the cutoff, the tensor
    Z_i^T H(d) Z_j / sqrt(m_i m_j) (units of the reciprocal part), and the q = 0
    row sums that keep the acoustic sum rule. Term t: atoms termI[t], termJ[t],
    lattice vector vectors[termR[t]], block blocks[9 t .. 9 t + 8]. The pair (j, i)
    with -R is the same term transposed, with the conjugate phase (H(-d) = H(d)),
    and is not stored. The terms are counted first, then written straight into
    typed arrays (a large common cell has millions).
    */
    if (payload.nac._realSpace) {
        return payload.nac._realSpace;
    }
    let nac = payload.nac;
    let lattice = payload.primitive_lattice;
    let positions = nac.positions_car;
    let born = nac.born;
    let natoms = positions.length;
    let dielectric = nac.dielectric;
    let inv = invert3x3(dielectric);
    let sqrtDet = Math.sqrt(determinant3x3(dielectric));
    // lambda multiplies G without 2 pi: the Gaussian width in real space is 2 pi lambda
    let ewald = 2 * Math.PI * nac.lambda;
    // erfc(4.5) = 2e-10, exp(-4.5^2) = 2e-9: terms beyond are below 1e-9 of the sum
    let yMax = 4.5;
    // cutoff in the metric d.eps^-1.d; in cartesian length at most yMax/ewald times the
    // square root of the largest eigenvalue of eps (at most its largest absolute row sum)
    let epsMax = Math.max.apply(null, dielectric.map((row) => Math.abs(row[0]) + Math.abs(row[1]) + Math.abs(row[2])));
    let reach = (yMax / ewald) * Math.sqrt(epsMax);
    let volume = Math.abs(determinant3x3(lattice));
    let cross = (p, q) => [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]];
    // how many lattice planes of each family the cutoff spans
    let planes = [0, 1, 2].map((k) => {
        let normal = cross(lattice[(k + 1) % 3], lattice[(k + 2) % 3]);
        return reach / (volume / Math.sqrt(dot3(normal, normal)));
    });
    // d = f L (rows of L the lattice vectors): f = d L^-1
    let fractional = invert3x3(lattice);
    let scale = nac.unit_conversion;
    let factor = (ewald * ewald * ewald) / sqrtDet;
    let invSqrtMass = payload.masses.map((mass) => 1 / Math.sqrt(mass));
    let rowSums = [];
    for (let i = 0; i < natoms; i++) {
        rowSums.push(new Float64Array(9));
    }
    let vectors = [];
    let vectorIndex = new Map();
    let count = 0;
    let termI = null;
    let termJ = null;
    let termR = null;
    let blocks = null;
    let H = new Float64Array(9);
    let ZH = new Float64Array(9);
    let lo = [0, 0, 0];
    let hi = [0, 0, 0];
    // pass 0 counts the terms, pass 1 computes them
    for (let pass = 0; pass < 2; pass++) {
        if (pass === 1) {
            termI = new Int32Array(count);
            termJ = new Int32Array(count);
            termR = new Int32Array(count);
            blocks = new Float64Array(9 * count);
            count = 0;
        }
        for (let i = 0; i < natoms; i++) {
            let Zi = born[i];
            for (let j = i; j < natoms; j++) {
                let Zj = born[j];
                let e0 = positions[j][0] - positions[i][0];
                let e1 = positions[j][1] - positions[i][1];
                let e2 = positions[j][2] - positions[i][2];
                // the lattice vectors n L with |f + n| (plane spacing) inside the cutoff on
                // every axis: the only ones that can bring R + r_j - r_i within reach
                for (let k = 0; k < 3; k++) {
                    let f = e0 * fractional[0][k] + e1 * fractional[1][k] + e2 * fractional[2][k];
                    lo[k] = Math.ceil(-f - planes[k]);
                    hi[k] = Math.floor(-f + planes[k]);
                }
                let weight = scale * invSqrtMass[i] * invSqrtMass[j];
                let sumWeightI = scale * invSqrtMass[i] * invSqrtMass[i];
                let sumWeightJ = scale * invSqrtMass[j] * invSqrtMass[j];
                for (let a = lo[0]; a <= hi[0]; a++) {
                    for (let b = lo[1]; b <= hi[1]; b++) {
                        for (let c = lo[2]; c <= hi[2]; c++) {
                            let R0 = a * lattice[0][0] + b * lattice[1][0] + c * lattice[2][0];
                            let R1 = a * lattice[0][1] + b * lattice[1][1] + c * lattice[2][1];
                            let R2 = a * lattice[0][2] + b * lattice[1][2] + c * lattice[2][2];
                            let d0 = R0 + e0;
                            let d1 = R1 + e1;
                            let d2 = R2 + e2;
                            let r0 = inv[0][0] * d0 + inv[0][1] * d1 + inv[0][2] * d2;
                            let r1 = inv[1][0] * d0 + inv[1][1] * d1 + inv[1][2] * d2;
                            let r2 = inv[2][0] * d0 + inv[2][1] * d1 + inv[2][2] * d2;
                            let length = Math.sqrt(d0 * r0 + d1 * r1 + d2 * r2);
                            let y = ewald * length;
                            if (length < 1e-8 || y > yMax) {
                                continue;
                            }
                            if (pass === 0) {
                                count++;
                                continue;
                            }
                            let gauss = (2 / Math.sqrt(Math.PI)) * Math.exp(-y * y);
                            let tail = erfc(y);
                            let along = (3 * tail / (y * y * y) + gauss * (3 / (y * y) + 2)) / (length * length);
                            let isotropic = tail / (y * y * y) + gauss / (y * y);
                            // H in the cartesian axes, then Z_i^T H Z_j
                            H[0] = factor * (along * r0 * r0 - isotropic * inv[0][0]);
                            H[1] = factor * (along * r0 * r1 - isotropic * inv[0][1]);
                            H[2] = factor * (along * r0 * r2 - isotropic * inv[0][2]);
                            H[3] = factor * (along * r1 * r0 - isotropic * inv[1][0]);
                            H[4] = factor * (along * r1 * r1 - isotropic * inv[1][1]);
                            H[5] = factor * (along * r1 * r2 - isotropic * inv[1][2]);
                            H[6] = factor * (along * r2 * r0 - isotropic * inv[2][0]);
                            H[7] = factor * (along * r2 * r1 - isotropic * inv[2][1]);
                            H[8] = factor * (along * r2 * r2 - isotropic * inv[2][2]);
                            // (Z_i^T H)[alpha][r]
                            for (let alpha = 0; alpha < 3; alpha++) {
                                for (let r = 0; r < 3; r++) {
                                    ZH[alpha * 3 + r] = Zi[0][alpha] * H[r] + Zi[1][alpha] * H[3 + r] + Zi[2][alpha] * H[6 + r];
                                }
                            }
                            let key = (a + 1024) * 4194304 + (b + 1024) * 2048 + (c + 1024);
                            let index = vectorIndex.get(key);
                            if (index === undefined) {
                                index = vectors.length;
                                vectorIndex.set(key, index);
                                vectors.push([R0, R1, R2]);
                            }
                            termI[count] = i;
                            termJ[count] = j;
                            termR[count] = index;
                            let o = 9 * count;
                            count++;
                            let sumsI = rowSums[i];
                            let sumsJ = rowSums[j];
                            for (let alpha = 0; alpha < 3; alpha++) {
                                for (let beta = 0; beta < 3; beta++) {
                                    let value = ZH[alpha * 3] * Zj[0][beta] + ZH[alpha * 3 + 1] * Zj[1][beta] +
                                        ZH[alpha * 3 + 2] * Zj[2][beta];
                                    blocks[o + alpha * 3 + beta] = value * weight;
                                    // acoustic sum rule: q = 0 sums with the unweighted charges
                                    sumsI[alpha * 3 + beta] += value * sumWeightI;
                                    if (j !== i) {
                                        // the pair (j, i) with -R: the transposed block
                                        sumsJ[beta * 3 + alpha] += value * sumWeightJ;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    payload.nac._realSpace = {
        vectors: vectors,
        count: count,
        termI: termI,
        termJ: termJ,
        termR: termR,
        blocks: blocks,
        rowSums: rowSums,
    };
    return payload.nac._realSpace;
}

export function getGonzeRealSpaceRemainder(payload, qpoint) {
    /*
    the rest of the Ewald dipole-dipole sum beside the reciprocal part of
    getGonzeReciprocalCorrection, for the same payload and lambda:
    -sum_R Z_i^T H(R + r_j - r_i) Z_j exp(2 pi i q.(R + r_j - r_i)), with the q = 0
    row sums taken off the diagonal blocks (acoustic sum rule; the self term of the
    Ewald sum cancels there). Same units and block layout as the reciprocal part.
    */
    let qCart = getQCart(qpoint, payload.primitive_lattice);
    let { vectors, count, termI, termJ, termR, blocks, rowSums } = getRealSpaceTerms(payload);
    let positions = payload.nac.positions_car;
    let natoms = positions.length;
    let cosR = new Float64Array(vectors.length);
    let sinR = new Float64Array(vectors.length);
    for (let n = 0; n < vectors.length; n++) {
        let phase = 2 * Math.PI * dot3(qCart, vectors[n]);
        cosR[n] = Math.cos(phase);
        sinR[n] = Math.sin(phase);
    }
    let cosAtom = positions.map((r) => Math.cos(2 * Math.PI * dot3(qCart, r)));
    let sinAtom = positions.map((r) => Math.sin(2 * Math.PI * dot3(qCart, r)));
    let out = createComplexBlockTensor(natoms);
    for (let t = 0; t < count; t++) {
        let i = termI[t];
        let j = termJ[t];
        let r = termR[t];
        let o = 9 * t;
        // exp(2 pi i q.(R + r_j - r_i)) = e(R) e(r_j) / e(r_i)
        let cosA = cosAtom[j] * cosAtom[i] + sinAtom[j] * sinAtom[i];
        let sinA = sinAtom[j] * cosAtom[i] - cosAtom[j] * sinAtom[i];
        let cos = cosR[r] * cosA - sinR[r] * sinA;
        let sin = sinR[r] * cosA + cosR[r] * sinA;
        let target = out[i][j];
        let mirror = out[j][i];
        for (let alpha = 0; alpha < 3; alpha++) {
            for (let beta = 0; beta < 3; beta++) {
                let value = blocks[o + alpha * 3 + beta];
                target[alpha][beta][0] -= value * cos;
                target[alpha][beta][1] -= value * sin;
                if (j !== i) {
                    // the pair (j, i) with -R (getRealSpaceTerms)
                    mirror[beta][alpha][0] -= value * cos;
                    mirror[beta][alpha][1] += value * sin;
                }
            }
        }
    }
    for (let i = 0; i < natoms; i++) {
        let sums = rowSums[i];
        for (let alpha = 0; alpha < 3; alpha++) {
            for (let beta = 0; beta < 3; beta++) {
                // hermitian part, as for phonopy's dd_q0
                out[i][i][alpha][beta][0] += (sums[alpha * 3 + beta] + sums[beta * 3 + alpha]) / 2;
            }
        }
    }
    return out;
}

export function getGonzeDipoleDipole(payload, qpoint, qDirection = null) {
    // the full (lambda-independent) Ewald dipole-dipole term: reciprocal + real space
    let reciprocal = getGonzeReciprocalCorrection(payload, qpoint, qDirection);
    let remainder = getGonzeRealSpaceRemainder(payload, qpoint);
    for (let i = 0; i < reciprocal.length; i++) {
        for (let j = 0; j < reciprocal.length; j++) {
            for (let alpha = 0; alpha < 3; alpha++) {
                for (let beta = 0; beta < 3; beta++) {
                    reciprocal[i][j][alpha][beta][0] += remainder[i][j][alpha][beta][0];
                    reciprocal[i][j][alpha][beta][1] += remainder[i][j][alpha][beta][1];
                }
            }
        }
    }
    return reciprocal;
}

// ---------------------------------------------------------------------------
// the same dipole-dipole term, added straight into a dynamical matrix
// ({real, imag} rows of 3 natoms): for the large cells of the mixing page. Every
// term of the reciprocal sum is K(G + q) = k k^T p with k = G + q (or the q
// direction at G = -q), so with u_i = Z_i^T k exp(2 pi i G.r_i) it is
// p u_i u_j^*: hermitian, only i <= j is summed, and Z_i^T G and the phases of
// the atoms are kept per payload (they do not depend on q).
// ---------------------------------------------------------------------------

function getReciprocalCache(payload) {
    if (payload.nac._reciprocal) {
        return payload.nac._reciprocal;
    }
    let nac = payload.nac;
    let positions = nac.positions_car;
    let born = nac.born;
    let natoms = positions.length;
    let gList = nac.g_list;
    let nG = gList.length;
    // Z_i^T G (3 per atom) and exp(2 pi i G.r_i) (cos, sin) per G and atom
    let zg = new Float64Array(nG * natoms * 3);
    let phase = new Float64Array(nG * natoms * 2);
    for (let g = 0; g < nG; g++) {
        let G = gList[g];
        for (let i = 0; i < natoms; i++) {
            let Z = born[i];
            let o = (g * natoms + i) * 3;
            for (let a = 0; a < 3; a++) {
                zg[o + a] = Z[0][a] * G[0] + Z[1][a] * G[1] + Z[2][a] * G[2];
            }
            let r = positions[i];
            let angle = 2 * Math.PI * (G[0] * r[0] + G[1] * r[1] + G[2] * r[2]);
            phase[(g * natoms + i) * 2] = Math.cos(angle);
            phase[(g * natoms + i) * 2 + 1] = Math.sin(angle);
        }
    }
    nac._reciprocal = { zg: zg, phase: phase };
    return nac._reciprocal;
}

function reciprocalTerm(k, qDirectionCart, dielectric, tolerance, l2) {
    // p of the term at k = G + q: { p, direction } (direction: k = 0, the q
    // direction instead), or null for a term left out
    if (Math.sqrt(k[0] * k[0] + k[1] * k[1] + k[2] * k[2]) < tolerance) {
        if (!qDirectionCart) {
            return null;
        }
        let part = getDielectricPart(qDirectionCart, dielectric);
        if (!(Math.abs(part) > 1e-16)) {
            return null;
        }
        return { p: 1 / part, direction: true };
    }
    let part = getDielectricPart(k, dielectric);
    if (!(Math.abs(part) > 1e-16)) {
        return null;
    }
    let p = Math.exp(-part / l2) / part;
    return p === 0 ? null : { p: p, direction: false };
}

function addZoneByRankUpdate(ranks, payload, zone, qCart, zq, zd, qDirectionCart, sumRe, sumIm, weight) {
    /*
    the sum over G at one representative q0 of addReciprocalDipoleDipole, as
    sum_G sign u_G u_G^H with the columns sqrt|p| u_G (those with p > 0 first),
    added with the gauge phase of the representative and its weight to the blocks
    i <= j of sumRe, sumIm
    */
    let nac = payload.nac;
    let natoms = payload.masses.length;
    let size = 3 * natoms;
    let gList = nac.g_list;
    let { zg, phase } = getReciprocalCache(payload);
    let tolerance = nac.q_direction_tolerance || 1e-5;
    let l2 = 4 * nac.lambda * nac.lambda;
    let terms = [];
    for (let g = 0; g < gList.length; g++) {
        let G = gList[g];
        let term = reciprocalTerm([G[0] + qCart[0], G[1] + qCart[1], G[2] + qCart[2]], qDirectionCart,
            nac.dielectric, tolerance, l2);
        if (term) {
            term.g = g;
            terms.push(term);
        }
    }
    if (!terms.length) {
        return;
    }
    // the positive terms first, each part in the order of the G list
    let positive = terms.filter((term) => term.p > 0);
    let ordered = positive.concat(terms.filter((term) => !(term.p > 0)));
    let columns = ranks.columns(size, ordered.length);
    let sum = ranks.sum(size);
    let heap = ranks.heap();
    ordered.forEach((term, column) => {
        let g = term.g;
        let sqrtP = Math.sqrt(Math.abs(term.p));
        let base = columns + 2 * column * size;
        for (let i = 0; i < natoms; i++) {
            let c = phase[(g * natoms + i) * 2] * sqrtP;
            let s = phase[(g * natoms + i) * 2 + 1] * sqrtP;
            for (let a = 0; a < 3; a++) {
                let v = term.direction ? zd[i * 3 + a] : zg[(g * natoms + i) * 3 + a] + zq[i * 3 + a];
                heap[base + 2 * (i * 3 + a)] = v * c;
                heap[base + 2 * (i * 3 + a) + 1] = v * s;
            }
        }
    });
    ranks.update(size, ordered.length, positive.length);
    heap = ranks.heap();
    for (let i = 0; i < natoms; i++) {
        for (let j = i; j < natoms; j++) {
            let [c, sn] = zone.shift && i !== j ? shiftPhase(zone.shift, nac.positions_car, i, j) : [1, 0];
            for (let a = 0; a < 3; a++) {
                let x = 3 * i + a;
                for (let b = 0; b < 3; b++) {
                    let y = 3 * j + b;
                    // the term x y is u_x conj(u_y): the conjugate of the lower entry (y, x)
                    let re;
                    let im;
                    if (y >= x) {
                        re = heap[sum + 2 * (x * size + y)];
                        im = -heap[sum + 2 * (x * size + y) + 1];
                    } else {
                        re = heap[sum + 2 * (y * size + x)];
                        im = heap[sum + 2 * (y * size + x) + 1];
                    }
                    let index = x * size + y;
                    sumRe[index] += weight * (re * c - im * sn);
                    sumIm[index] += weight * (re * sn + im * c);
                }
            }
        }
    }
}

export function addReciprocalDipoleDipole(payload, qpoint, qDirection, matrix, factor) {
    // factor x getGonzeReciprocalCorrection(payload, qpoint, qDirection), added to matrix
    let nac = payload.nac;
    let natoms = payload.masses.length;
    if (!qpoint || !getQCart(qpoint, payload.primitive_lattice)) {
        return;
    }
    let qDirectionCart = qDirection ? getQCart(qDirection, payload.primitive_lattice) : null;
    let dielectric = nac.dielectric;
    let born = nac.born;
    let tolerance = nac.q_direction_tolerance || 1e-5;
    let l2 = 4 * nac.lambda * nac.lambda;
    let gList = nac.g_list;
    let { zg, phase } = getReciprocalCache(payload);
    let size = 3 * natoms;
    // Z_i^T of the q direction
    let zd = qDirectionCart ? new Float64Array(natoms * 3) : null;
    if (zd) {
        for (let i = 0; i < natoms; i++) {
            let Z = born[i];
            for (let a = 0; a < 3; a++) {
                zd[i * 3 + a] = Z[0][a] * qDirectionCart[0] + Z[1][a] * qDirectionCart[1] + Z[2][a] * qDirectionCart[2];
            }
        }
    }
    let zones = reduceIntoZone(qpoint, payload.primitive_lattice);
    // the blocks i <= j: the sum at each representative q0, with its gauge phase,
    // averaged over the representatives
    let sumRe = new Float64Array(size * size);
    let sumIm = new Float64Array(size * size);
    // the sum over G as one rank update in WebAssembly (Eigen) where the solver
    // module is loaded; the same sum term by term otherwise
    let ranks = getRankUpdater();
    let accRe = ranks ? null : new Float64Array(size * size);
    let accIm = ranks ? null : new Float64Array(size * size);
    let zq = new Float64Array(natoms * 3);
    let uRe = new Float64Array(size);
    let uIm = new Float64Array(size);
    for (let zone of zones) {
        let qCart = getQCart(zone.reduced, payload.primitive_lattice);
        // Z_i^T q
        for (let i = 0; i < natoms; i++) {
            let Z = born[i];
            for (let a = 0; a < 3; a++) {
                zq[i * 3 + a] = Z[0][a] * qCart[0] + Z[1][a] * qCart[1] + Z[2][a] * qCart[2];
            }
        }
        if (ranks) {
            addZoneByRankUpdate(ranks, payload, zone, qCart, zq, zd, qDirectionCart, sumRe, sumIm, 1 / zones.length);
            continue;
        }
        accRe.fill(0);
        accIm.fill(0);
        for (let g = 0; g < gList.length; g++) {
            let G = gList[g];
            let k0 = G[0] + qCart[0];
            let k1 = G[1] + qCart[1];
            let k2 = G[2] + qCart[2];
            let p;
            let useDirection = false;
            if (Math.sqrt(k0 * k0 + k1 * k1 + k2 * k2) < tolerance) {
                if (!qDirectionCart) {
                    continue;
                }
                let part = getDielectricPart(qDirectionCart, dielectric);
                if (!(Math.abs(part) > 1e-16)) {
                    continue;
                }
                p = 1 / part;
                useDirection = true;
            } else {
                let part = getDielectricPart([k0, k1, k2], dielectric);
                if (!(Math.abs(part) > 1e-16)) {
                    continue;
                }
                p = Math.exp(-part / l2) / part;
            }
            if (p === 0) {
                continue;
            }
            let sqrtP = Math.sqrt(Math.abs(p));
            let sign = p < 0 ? -1 : 1;
            for (let i = 0; i < natoms; i++) {
                let c = phase[(g * natoms + i) * 2];
                let s = phase[(g * natoms + i) * 2 + 1];
                for (let a = 0; a < 3; a++) {
                    let v = useDirection ? zd[i * 3 + a] : zg[(g * natoms + i) * 3 + a] + zq[i * 3 + a];
                    uRe[i * 3 + a] = v * c * sqrtP;
                    uIm[i * 3 + a] = v * s * sqrtP;
                }
            }
            // acc_xy += sign u_x conj(u_y), for the blocks i <= j
            for (let i = 0; i < natoms; i++) {
                for (let x = 3 * i; x < 3 * i + 3; x++) {
                    let ar = uRe[x] * sign;
                    let ai = uIm[x] * sign;
                    let row = x * size;
                    for (let y = 3 * i; y < size; y++) {
                        let br = uRe[y];
                        let bi = uIm[y];
                        accRe[row + y] += ar * br + ai * bi;
                        accIm[row + y] += ai * br - ar * bi;
                    }
                }
            }
        }
        let weight = 1 / zones.length;
        for (let i = 0; i < natoms; i++) {
            for (let j = i; j < natoms; j++) {
                let [c, sn] = zone.shift && i !== j ? shiftPhase(zone.shift, nac.positions_car, i, j) : [1, 0];
                for (let a = 0; a < 3; a++) {
                    for (let b = 0; b < 3; b++) {
                        let index = (3 * i + a) * size + 3 * j + b;
                        sumRe[index] += weight * (accRe[index] * c - accIm[index] * sn);
                        sumIm[index] += weight * (accRe[index] * sn + accIm[index] * c);
                    }
                }
            }
        }
    }
    let ddQ0 = nac.dd_q0;
    for (let i = 0; i < natoms; i++) {
        for (let j = i; j < natoms; j++) {
            let scale = factor * nac.nac_factor / Math.sqrt(payload.masses[i] * payload.masses[j]);
            for (let a = 0; a < 3; a++) {
                for (let b = 0; b < 3; b++) {
                    let re = sumRe[(3 * i + a) * size + 3 * j + b];
                    let im = sumIm[(3 * i + a) * size + 3 * j + b];
                    if (i === j) {
                        re -= ddQ0.real[i][a][b];
                        im -= ddQ0.imag[i][a][b];
                        matrix.real[3 * i + a][3 * j + b] += scale * re;
                        matrix.imag[3 * i + a][3 * j + b] += scale * im;
                    } else {
                        matrix.real[3 * i + a][3 * j + b] += scale * re;
                        matrix.imag[3 * i + a][3 * j + b] += scale * im;
                        // the block j i: the hermitian conjugate
                        matrix.real[3 * j + b][3 * i + a] += scale * re;
                        matrix.imag[3 * j + b][3 * i + a] -= scale * im;
                    }
                }
            }
        }
    }
}

export function addGonzeRealSpaceRemainder(payload, qpoint, matrix, factor) {
    // factor x getGonzeRealSpaceRemainder(payload, qpoint), added to matrix
    let qCart = getQCart(qpoint, payload.primitive_lattice);
    let { vectors, count, termI, termJ, termR, blocks, rowSums } = getRealSpaceTerms(payload);
    let positions = payload.nac.positions_car;
    let natoms = positions.length;
    let cosR = new Float64Array(vectors.length);
    let sinR = new Float64Array(vectors.length);
    for (let n = 0; n < vectors.length; n++) {
        let angle = 2 * Math.PI * dot3(qCart, vectors[n]);
        cosR[n] = Math.cos(angle);
        sinR[n] = Math.sin(angle);
    }
    let cosAtom = positions.map((r) => Math.cos(2 * Math.PI * dot3(qCart, r)));
    let sinAtom = positions.map((r) => Math.sin(2 * Math.PI * dot3(qCart, r)));
    for (let t = 0; t < count; t++) {
        let i = termI[t];
        let j = termJ[t];
        let r = termR[t];
        let o = 9 * t;
        let cosA = cosAtom[j] * cosAtom[i] + sinAtom[j] * sinAtom[i];
        let sinA = sinAtom[j] * cosAtom[i] - cosAtom[j] * sinAtom[i];
        let cos = (cosR[r] * cosA - sinR[r] * sinA) * factor;
        let sin = (sinR[r] * cosA + cosR[r] * sinA) * factor;
        for (let alpha = 0; alpha < 3; alpha++) {
            let rowRe = matrix.real[3 * i + alpha];
            let rowIm = matrix.imag[3 * i + alpha];
            for (let beta = 0; beta < 3; beta++) {
                let value = blocks[o + alpha * 3 + beta];
                rowRe[3 * j + beta] -= value * cos;
                rowIm[3 * j + beta] -= value * sin;
            }
        }
        if (j !== i) {
            // the pair (j, i) with -R (getRealSpaceTerms): transposed, conjugate phase
            for (let beta = 0; beta < 3; beta++) {
                let rowRe = matrix.real[3 * j + beta];
                let rowIm = matrix.imag[3 * j + beta];
                for (let alpha = 0; alpha < 3; alpha++) {
                    let value = blocks[o + alpha * 3 + beta];
                    rowRe[3 * i + alpha] -= value * cos;
                    rowIm[3 * i + alpha] += value * sin;
                }
            }
        }
    }
    for (let i = 0; i < natoms; i++) {
        let sums = rowSums[i];
        for (let alpha = 0; alpha < 3; alpha++) {
            for (let beta = 0; beta < 3; beta++) {
                matrix.real[3 * i + alpha][3 * i + beta] += factor * (sums[alpha * 3 + beta] + sums[beta * 3 + alpha]) / 2;
            }
        }
    }
}

export function addGonzeDipoleDipole(payload, qpoint, qDirection, matrix, factor) {
    // factor x getGonzeDipoleDipole(payload, qpoint, qDirection), added to matrix
    addReciprocalDipoleDipole(payload, qpoint, qDirection, matrix, factor);
    addGonzeRealSpaceRemainder(payload, qpoint, matrix, factor);
}
