/*
 * zumbasymmetry.js  —  symmetry analysis of the ZMO phonon modes
 *
 * Space-group operations {R|t} (spglib, reduced coordinates: x' = R x + t)
 * act on a phonon eigenvector at q, with the QE phase convention
 * u_{l kappa} = e_kappa exp(i q.R_l) (no phase from the atomic positions), as
 *
 *     (D(g) e)_{kappa'} = R_cart e_kappa exp(-2 pi i q.L_kappa) exp(2 pi i q.t)
 *
 * where atom kappa goes to kappa' + L_kappa. The factor exp(2 pi i q.t) is a
 * gauge that turns the small representation into an ordinary representation
 * of the little co-group whenever q.(R t' - t') stays integer, which holds for
 * P6_3mc (its fractional translations are along c and its rotations keep c);
 * closes() checks it numerically. Each mode is then projected onto the
 * irreducible representations of the little co-group,
 *
 *     w_Gamma = d_Gamma / |G| sum_g chi_Gamma(g)* <e|D(g)|e>,
 *
 * which is 1 for the irrep the mode belongs to, also inside degenerate pairs.
 *
 * The phonon angular momentum l = sum_kappa Im(e_kappa* x e_kappa) (units of
 * hbar) uses eigenvectors (displacements times sqrt(m)). Inside a degenerate
 * pair it depends on the basis, so the pair is first rotated to the circular
 * basis of the principal rotation C_n about c; its eigenvalues
 * exp(-2 pi i m / n) give the pseudo-angular momentum m.
 */

const TWO_PI = 2 * Math.PI;
const ZHAT = [0, 0, 1];

// ---------------------------------------------------------------- 3x3 algebra
const mul33 = (A, B) => A.map((row) => [0, 1, 2].map((j) => row[0] * B[0][j] + row[1] * B[1][j] + row[2] * B[2][j]));
const mulv = (A, v) => A.map((row) => row[0] * v[0] + row[1] * v[1] + row[2] * v[2]);
const transpose = (A) => [0, 1, 2].map((i) => [A[0][i], A[1][i], A[2][i]]);
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = (a) => Math.sqrt(dot(a, a));
function det33(A) {
    return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
         - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
         + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
}
function inv33(A) {
    const d = det33(A);
    return [
        [(A[1][1] * A[2][2] - A[1][2] * A[2][1]) / d, (A[0][2] * A[2][1] - A[0][1] * A[2][2]) / d, (A[0][1] * A[1][2] - A[0][2] * A[1][1]) / d],
        [(A[1][2] * A[2][0] - A[1][0] * A[2][2]) / d, (A[0][0] * A[2][2] - A[0][2] * A[2][0]) / d, (A[0][2] * A[1][0] - A[0][0] * A[1][2]) / d],
        [(A[1][0] * A[2][1] - A[1][1] * A[2][0]) / d, (A[0][1] * A[2][0] - A[0][0] * A[2][1]) / d, (A[0][0] * A[1][1] - A[0][1] * A[1][0]) / d],
    ];
}
const isInteger = (x, tol) => Math.abs(x - Math.round(x)) < tol;

// rotation angle (0..pi) and axis of a proper Cartesian rotation
function axisAngle(R) {
    const c = Math.max(-1, Math.min(1, (R[0][0] + R[1][1] + R[2][2] - 1) / 2));
    const angle = Math.acos(c);
    if (angle < 1e-6) return { angle: 0, axis: ZHAT };
    let axis;
    if (Math.PI - angle < 1e-6) {
        // R = 2 n n^T - 1: take the largest column of R + 1
        const S = [0, 1, 2].map((i) => [0, 1, 2].map((j) => R[i][j] + (i === j ? 1 : 0)));
        let best = 0;
        for (let j = 1; j < 3; j++) if (norm(S.map((r) => r[j])) > norm(S.map((r) => r[best]))) best = j;
        axis = S.map((r) => r[best]);
    } else {
        axis = [R[2][1] - R[1][2], R[0][2] - R[2][0], R[1][0] - R[0][1]];
    }
    const n = norm(axis);
    return { angle, axis: axis.map((x) => x / n) };
}

// ------------------------------------------------------------- complex helpers
// a mode is [atom][axis] = [re, im]
function modeDot(a, b) {
    // a^dagger b
    let re = 0, im = 0;
    for (let i = 0; i < a.length; i++) {
        for (let x = 0; x < 3; x++) {
            const [ar, ai] = a[i][x], [br, bi] = b[i][x];
            re += ar * br + ai * bi;
            im += ar * bi - ai * br;
        }
    }
    return [re, im];
}
function modeNormalize(a) {
    const n = Math.sqrt(modeDot(a, a)[0]);
    return n > 0 ? a.map((atom) => atom.map(([r, i]) => [r / n, i / n])) : a;
}
function modeCombination(basis, coeffs) {
    // sum_j coeffs[j] basis[j]
    return basis[0].map((atom, i) => atom.map((_, x) => {
        let re = 0, im = 0;
        for (let j = 0; j < basis.length; j++) {
            const [cr, ci] = coeffs[j], [br, bi] = basis[j][i][x];
            re += cr * br - ci * bi;
            im += cr * bi + ci * br;
        }
        return [re, im];
    }));
}

/*
 * Eigen-decomposition of a small Hermitian matrix H (entries [re, im]):
 * Jacobi on the real symmetric embedding [[Re, -Im], [Im, Re]], whose
 * eigenvalues come in pairs; one complex vector is kept per pair.
 */
export function hermitianEigen(H) {
    const n = H.length, N = 2 * n;
    const A = Array.from({ length: N }, (_, i) => Array.from({ length: N }, (_, j) => {
        const [re, im] = H[i % n][j % n];
        if ((i < n) === (j < n)) return re;
        return i < n ? -im : im;
    }));
    const V = Array.from({ length: N }, (_, i) => Array.from({ length: N }, (_, j) => (i === j ? 1 : 0)));
    for (let sweep = 0; sweep < 100; sweep++) {
        let off = 0;
        for (let p = 0; p < N; p++) for (let q = p + 1; q < N; q++) off += A[p][q] * A[p][q];
        if (off < 1e-24) break;
        for (let p = 0; p < N; p++) {
            for (let q = p + 1; q < N; q++) {
                if (Math.abs(A[p][q]) < 1e-15) continue;
                const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
                const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
                const c = 1 / Math.sqrt(t * t + 1), s = t * c;
                for (let k = 0; k < N; k++) {
                    const akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (let k = 0; k < N; k++) {
                    const apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
                for (let k = 0; k < N; k++) {
                    const vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    const order = Array.from({ length: N }, (_, i) => i).sort((a, b) => A[a][a] - A[b][b]);
    const values = [], vectors = [];
    for (const j of order) {
        // complex candidate, made orthogonal to the vectors already kept
        let v = Array.from({ length: n }, (_, i) => [V[i][j], V[i + n][j]]);
        for (const w of vectors) {
            let re = 0, im = 0;
            for (let i = 0; i < n; i++) {
                re += w[i][0] * v[i][0] + w[i][1] * v[i][1];
                im += w[i][0] * v[i][1] - w[i][1] * v[i][0];
            }
            v = v.map((vi, i) => [vi[0] - (re * w[i][0] - im * w[i][1]), vi[1] - (re * w[i][1] + im * w[i][0])]);
        }
        const nv = Math.sqrt(v.reduce((s, [r, i]) => s + r * r + i * i, 0));
        if (nv < 1e-6) continue;
        vectors.push(v.map(([r, i]) => [r / nv, i / nv]));
        values.push(A[j][j]);
        if (vectors.length === n) break;
    }
    return { values, vectors };
}

// ------------------------------------------------------------ character tables
// Classes are recognised by kind(op, ctx) -> class index. sigma_v of C6v is
// the class of true mirrors (the "m" of P6_3mc), sigma_d the c-glides. In C2v
// (M, L) x lies along q and z along c, so sigma_v(xz) is the mirror that
// contains q. Cs: the mirror contains q and c.
const ROT = (op) => (op.det < 0 ? 'sigma' : ({ 0: 'E', 2: 'C2', 3: 'C3', 6: 'C6' })[op.order]);

export const CHARACTER_TABLES = {
    C1: {
        classes: ['E'],
        kind: () => 0,
        irreps: [{ name: 'A', chars: [1], basis: 'all' }],
    },
    Cs: {
        classes: ['E', 'σ'],
        kind: (op) => (op.det < 0 ? 1 : 0),
        irreps: [
            { name: "A'", chars: [1, 1], basis: 'x, z, R<sub>y</sub>' },
            { name: "A''", chars: [1, -1], basis: 'y, R<sub>x</sub>, R<sub>z</sub>' },
        ],
    },
    C2v: {
        classes: ['E', 'C<sub>2</sub>', 'σ<sub>v</sub>(xz)', "σ<sub>v</sub>'(yz)"],
        kind: (op, ctx) => {
            if (op.det > 0) return op.order === 2 ? 1 : 0;
            return Math.abs(dot(op.normal, ctx.qhat)) < 1e-6 ? 2 : 3;
        },
        irreps: [
            { name: 'A<sub>1</sub>', chars: [1, 1, 1, 1], basis: 'z' },
            { name: 'A<sub>2</sub>', chars: [1, 1, -1, -1], basis: 'R<sub>z</sub>' },
            { name: 'B<sub>1</sub>', chars: [1, -1, 1, -1], basis: 'x, R<sub>y</sub>' },
            { name: 'B<sub>2</sub>', chars: [1, -1, -1, 1], basis: 'y, R<sub>x</sub>' },
        ],
    },
    C3v: {
        classes: ['E', '2C<sub>3</sub>', '3σ<sub>v</sub>'],
        kind: (op) => ({ E: 0, C3: 1, sigma: 2 })[ROT(op)],
        irreps: [
            { name: 'A<sub>1</sub>', chars: [1, 1, 1], basis: 'z' },
            { name: 'A<sub>2</sub>', chars: [1, 1, -1], basis: 'R<sub>z</sub>' },
            { name: 'E', chars: [2, -1, 0], basis: '(x, y), (R<sub>x</sub>, R<sub>y</sub>)' },
        ],
    },
    C6v: {
        classes: ['E', '2C<sub>6</sub>', '2C<sub>3</sub>', 'C<sub>2</sub>', '3σ<sub>v</sub>', '3σ<sub>d</sub>'],
        kind: (op) => {
            const k = ROT(op);
            if (k === 'sigma') return op.pureTranslation ? 4 : 5;
            return { E: 0, C6: 1, C3: 2, C2: 3 }[k];
        },
        irreps: [
            { name: 'A<sub>1</sub>', chars: [1, 1, 1, 1, 1, 1], basis: 'z', raman: true, ir: true },
            { name: 'A<sub>2</sub>', chars: [1, 1, 1, 1, -1, -1], basis: 'R<sub>z</sub>' },
            { name: 'B<sub>1</sub>', chars: [1, -1, 1, -1, 1, -1], basis: '' },
            { name: 'B<sub>2</sub>', chars: [1, -1, 1, -1, -1, 1], basis: '' },
            { name: 'E<sub>1</sub>', chars: [2, 1, -1, -2, 0, 0], basis: '(x, y), (R<sub>x</sub>, R<sub>y</sub>)', raman: true, ir: true },
            { name: 'E<sub>2</sub>', chars: [2, -1, -1, 2, 0, 0], basis: '(x<sup>2</sup>−y<sup>2</sup>, xy)', raman: true },
        ],
    },
};

// point group from the rotation parts, counted by type (as Atharv Maheshwari's
// identifyPointGroupSymbol); only the subgroups of 6mm can occur here
export function pointGroupName(ops) {
    const count = { E: 0, C2: 0, C3: 0, C6: 0, sigma: 0, other: 0 };
    for (const op of ops) count[ROT(op) || 'other'] += 1;
    const sig = `${count.E},${count.C2},${count.C3},${count.C6},${count.sigma},${count.other}`;
    return {
        '1,0,0,0,0,0': 'C1', '1,0,0,0,1,0': 'Cs', '1,1,0,0,0,0': 'C2', '1,0,2,0,0,0': 'C3',
        '1,1,2,2,0,0': 'C6', '1,1,0,0,2,0': 'C2v', '1,0,2,0,3,0': 'C3v', '1,1,2,2,6,0': 'C6v',
    }[sig] || null;
}

// ----------------------------------------------------------------- the crystal
export class CrystalSymmetry {
    constructor({ lattice, positions, masses, rotations, translations, tol = 1e-4 }) {
        this.lattice = lattice;
        this.positions = positions;
        this.masses = masses;
        this.tol = tol;
        const A = transpose(lattice);           // columns a_i: x_cart = A x_red
        const Ainv = inv33(A);
        const Binv = transpose(A);              // reduced q from cartesian (b_i without 2 pi)
        this.recip = Ainv;                      // rows b_i, b_i . a_j = delta_ij
        this.toReducedQ = (qc) => mulv(Binv, qc);

        this.ops = rotations.map((R, index) => {
            const t = translations[index];
            const Rcart = mul33(A, mul33(R, Ainv));
            const det = Math.round(det33(R));
            const proper = det > 0 ? Rcart : Rcart.map((row) => row.map((x) => -x));
            const { angle, axis } = axisAngle(proper);
            const order = angle < 1e-6 ? 0 : Math.round(TWO_PI / angle);
            const map = positions.map((tau) => {
                const x = mulv(R, tau).map((v, i) => v + t[i]);
                for (let j = 0; j < positions.length; j++) {
                    const d = x.map((v, i) => v - positions[j][i]);
                    if (d.every((v) => isInteger(v, 1e-3))) return { to: j, L: d.map(Math.round) };
                }
                throw new Error(`operation ${index} does not map atom onto the crystal`);
            });
            return {
                index, R, t, Rcart, det, order, angle,
                axis,                                   // rotation axis (or mirror normal for det -1)
                normal: det < 0 ? axis : null,
                pureTranslation: t.every((v) => isInteger(v, 1e-6)),
                Rq: transpose(inv33(R)),                // acts on reduced q
                map,
            };
        });
        this.byKey = new Map(this.ops.map((op) => [this.opKey(op.R, op.t), op]));
    }

    opKey(R, t) {
        return R.flat().join(',') + '|' + t.map((v) => (((Math.round(v * 1e6) / 1e6) % 1) + 1) % 1).map((v) => v.toFixed(5)).join(',');
    }

    product(g1, g2) {
        // {R1|t1}{R2|t2} = {R1 R2 | R1 t2 + t1}
        const R = mul33(g1.R, g2.R);
        const t = mulv(g1.R, g2.t).map((v, i) => v + g1.t[i]);
        return this.byKey.get(this.opKey(R, t));
    }

    qCart(q) {
        return [0, 1, 2].map((x) => q[0] * this.recip[0][x] + q[1] * this.recip[1][x] + q[2] * this.recip[2][x]);
    }

    qHat(q) {
        const c = this.qCart(q);
        const n = norm(c);
        return n > 1e-9 ? c.map((x) => x / n) : null;
    }

    littleGroup(q) {
        return this.ops.filter((op) => mulv(op.Rq, q).every((v, i) => isInteger(v - q[i], this.tol)));
    }

    apply(op, q, mode) {
        // D(g) e, gauge-fixed (see header)
        const qt = dot(q, op.t);
        const out = new Array(mode.length);
        for (let k = 0; k < mode.length; k++) {
            const { to, L } = op.map[k];
            const phase = TWO_PI * (qt - dot(q, L));
            const c = Math.cos(phase), s = Math.sin(phase);
            const re = mode[k].map((v) => v[0]), im = mode[k].map((v) => v[1]);
            const Rre = mulv(op.Rcart, re), Rim = mulv(op.Rcart, im);
            out[to] = [0, 1, 2].map((x) => [c * Rre[x] - s * Rim[x], s * Rre[x] + c * Rim[x]]);
        }
        return out;
    }

    // largest deviation of D(g1)D(g2) from D(g1 g2) on a test vector
    closureError(q, ops = this.littleGroup(q)) {
        const v = this.positions.map((_, k) => [0, 1, 2].map((x) => [Math.sin(1 + k + 3 * x), Math.cos(2 * k - x)]));
        let err = 0;
        for (const g1 of ops) {
            for (const g2 of ops) {
                const g12 = this.product(g1, g2);
                if (!g12) return Infinity;
                const a = this.apply(g1, q, this.apply(g2, q, v));
                const b = this.apply(g12, q, v);
                for (let k = 0; k < v.length; k++) for (let x = 0; x < 3; x++) {
                    err = Math.max(err, Math.abs(a[k][x][0] - b[k][x][0]), Math.abs(a[k][x][1] - b[k][x][1]));
                }
            }
        }
        return err;
    }

    eigenvector(displacement) {
        // e = u sqrt(m), normalised
        return modeNormalize(displacement.map((atom, k) => atom.map(([r, i]) => {
            const s = Math.sqrt(this.masses[k]);
            return [r * s, i * s];
        })));
    }

    // principal proper rotation along c with the smallest positive angle
    principalRotation(ops) {
        let best = null;
        for (const op of ops) {
            if (op.det < 0 || op.order < 2 || Math.abs(Math.abs(op.axis[2]) - 1) > 1e-6) continue;
            // counter-clockwise about +c
            const ccw = op.order === 2 || op.axis[2] > 0;
            if (ccw && (!best || op.order > best.order)) best = op;
        }
        return best;
    }

    /*
     * Analyse every mode at one q. displacements: [mode][atom][axis][re, im].
     * Returns the little group, its character table and, per mode, the irrep,
     * the projection weights, l, helicity, cycloidicity and pseudo-angular
     * momentum.
     */
    analyse(q, displacements, freqs, { degeneracyTol = 0.05 } = {}) {
        const ops = this.littleGroup(q);
        const groupName = pointGroupName(ops);
        const table = groupName ? CHARACTER_TABLES[groupName] : null;
        const qhat = this.qHat(q);
        const ctx = { qhat: qhat || [1, 0, 0] };
        const classOf = table ? ops.map((op) => table.kind(op, ctx)) : [];
        // q-points are stored to 8 decimals
        const representationOk = this.closureError(q, ops) < 1e-4;

        const vectors = displacements.map((u) => this.eigenvector(u));

        // Degenerate sets are rotated to the eigenbasis of one operation: the
        // principal rotation C_n along c (circular modes, pseudo-angular
        // momentum) or, without one, a mirror. That separates partners of
        // different irreps that stick together, as on the k_z = pi/c plane.
        const Cn = this.principalRotation(ops);
        const adapter = Cn || ops.find((op) => op.det < 0) || null;
        const adapted = vectors.slice();
        const sets = [];
        const setOf = new Array(vectors.length);
        const seen = new Array(vectors.length).fill(false);
        for (let n = 0; n < vectors.length; n++) {
            if (seen[n]) continue;
            const set = [];
            for (let m = n; m < vectors.length; m++) {
                if (!seen[m] && Math.abs(freqs[m] - freqs[n]) < degeneracyTol) { set.push(m); seen[m] = true; }
            }
            set.forEach((m) => { setOf[m] = sets.length; });
            sets.push(set);
            if (!adapter || set.length === 1) continue;
            const basis = set.map((m) => vectors[m]);
            const images = basis.map((e) => this.apply(adapter, q, e));
            const M = basis.map((a) => images.map((b) => modeDot(a, b)));
            // M is unitary: diagonalise the Hermitian (M + M^dag)/2 + 0.37 (M - M^dag)/2i
            const H = M.map((row, i) => row.map((mij, j) => {
                const mji = M[j][i];
                const re = 0.5 * (mij[0] + mji[0]) + 0.37 * 0.5 * (mij[1] + mji[1]);
                const im = 0.5 * (mij[1] - mji[1]) - 0.37 * 0.5 * (mij[0] - mji[0]);
                return [re, im];
            }));
            hermitianEigen(H).vectors.forEach((c, j) => {
                adapted[set[j]] = modeNormalize(modeCombination(basis, c));
            });
        }

        const modes = adapted.map((e) => {
            const chars = ops.map((op) => modeDot(e, this.apply(op, q, e)));
            let weights = null, irrep = null;
            if (table && representationOk) {
                weights = table.irreps.map((ir) => {
                    let w = 0;
                    ops.forEach((_, g) => { w += ir.chars[classOf[g]] * chars[g][0]; });
                    return (ir.chars[0] / ops.length) * w;
                });
                irrep = weights.indexOf(Math.max(...weights));
            }

            const l = [0, 0, 0];
            for (const [x, y, z] of e) {
                // Im(a* b) = a_re b_im - a_im b_re
                l[0] += 2 * (y[0] * z[1] - y[1] * z[0]);
                l[1] += 2 * (z[0] * x[1] - z[1] * x[0]);
                l[2] += 2 * (x[0] * y[1] - x[1] * y[0]);
            }

            let pam = null, pamExact = false;
            if (Cn) {
                const lambda = chars[ops.indexOf(Cn)];
                const m = -Math.atan2(lambda[1], lambda[0]) * Cn.order / TWO_PI;
                const mi = Math.round(m);
                pamExact = Math.abs(m - mi) < 1e-2 && Math.abs(Math.hypot(...lambda) - 1) < 1e-2;
                pam = ((mi % Cn.order) + Cn.order) % Cn.order;
                if (pam > Cn.order / 2) pam -= Cn.order;
            }

            return {
                vector: e,                              // symmetry-adapted eigenvector
                chars, weights, irrep, weight: irrep === null ? null : weights[irrep],
                l,
                helicity: qhat ? dot(l, qhat) : null,
                cycloidicity: qhat ? norm(cross(qhat, l)) : null,
                pam, pamExact,
            };
        });
        modes.forEach((mode, n) => {
            const set = sets[setOf[n]];
            mode.degeneracy = set.length;
            mode.partners = set;
            // irrep content of the whole degenerate set, for sets that one
            // operation cannot split into single irreps (e.g. at H)
            if (table && representationOk) {
                mode.content = [];
                table.irreps.forEach((ir, i) => {
                    const count = Math.round(set.reduce((acc, m) => acc + modes[m].weights[i], 0) / ir.chars[0]);
                    for (let c = 0; c < count; c++) mode.content.push(i);
                });
            }
        });

        return {
            q, qhat, ops, groupName, table, classOf, representationOk,
            principal: Cn ? Cn.order : null,
            modes,
        };
    }
}

// the mode's irrep, or the content of its degenerate set when the mode
// itself is a mixture (weight below 0.9)
export function irrepName(analysis, n) {
    const m = analysis.modes[n];
    if (!analysis.table || m.irrep === null) return null;
    if (m.weight > 0.9 || !m.content || !m.content.length) return analysis.table.irreps[m.irrep].name;
    return m.content.map((i) => analysis.table.irreps[i].name).join(' ⊕ ');
}
