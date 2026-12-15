/*
 * zumbaoriented.js  —  Raman spectra of oriented ZMO samples, any geometry
 *
 * From the Gamma-point data of zumbadb/ZMO_oriented.json (ph.x force
 * constants, eps_inf, Born charges Z*, Raman tensor dchi/du) the modes are
 * computed for the phonon wave vector q along the light (backscattering):
 *
 *     D = (Phi + Phi_NA(q)) / sqrt(m m'),   Phi_NA = (8 pi / Omega) (q.Z*_s)(q.Z*_t) / (q.eps.q)
 *
 * (Rydberg units, e^2 = 2), so polar modes come out as TO, LO or mixed. The
 * Raman tensor of a mode is R = sum_s,b dchi/du_sb u_sb with u = e/sqrt(m)
 * and its intensity |e_s.R.e_i|^2 times the Stokes factor (n + 1)/omega.
 * A powder spectrum averages unpolarized backscattering over the directions
 * of q, with or without the long-range field.
 *
 * The approach follows the "Raman spectra of oriented samples" section of
 * the CuInSe2 / CuInS2 zone-folding explorer. Used by the Raman tab
 * (zumbageometry.js), whose two geometries take any light direction.
 */

export const AMU_RY = 911.44424310865645;
export const RY_TO_CMM1 = 109737.31570111268;
const C_CM = 2.99792458e10;               // cm/s
const H_OVER_K = 6.62607015e-34 / 1.380649e-23;
export const MEV_PER_CMM1 = 0.12398419843320026;

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = (a) => { const n = Math.hypot(a[0], a[1], a[2]); return n > 0 ? a.map((x) => x / n) : a; };
function det3(L) {
    return L[0][0] * (L[1][1] * L[2][2] - L[1][2] * L[2][1]) - L[0][1] * (L[1][0] * L[2][2] - L[1][2] * L[2][0])
        + L[0][2] * (L[1][0] * L[2][1] - L[1][1] * L[2][0]);
}

/*
 * Real symmetric eigenproblem (Householder tridiagonalisation and QL, as in
 * JAMA). A is n x n (array of rows, overwritten copy). Returns ascending
 * eigenvalues d and eigenvectors as columns of V (V[i][j], component i of j).
 */
export function symmetricEigen(A) {
    const n = A.length;
    const V = A.map((row) => Float64Array.from(row));
    const d = new Float64Array(n), e = new Float64Array(n);
    for (let j = 0; j < n; j++) d[j] = V[n - 1][j];
    for (let i = n - 1; i > 0; i--) {
        let scale = 0, h = 0;
        for (let k = 0; k < i; k++) scale += Math.abs(d[k]);
        if (scale === 0) {
            e[i] = d[i - 1];
            for (let j = 0; j < i; j++) { d[j] = V[i - 1][j]; V[i][j] = 0; V[j][i] = 0; }
        } else {
            for (let k = 0; k < i; k++) { d[k] /= scale; h += d[k] * d[k]; }
            let f = d[i - 1], g = Math.sqrt(h);
            if (f > 0) g = -g;
            e[i] = scale * g; h -= f * g; d[i - 1] = f - g;
            for (let j = 0; j < i; j++) e[j] = 0;
            for (let j = 0; j < i; j++) {
                f = d[j]; V[j][i] = f; g = e[j] + V[j][j] * f;
                for (let k = j + 1; k <= i - 1; k++) { g += V[k][j] * d[k]; e[k] += V[k][j] * f; }
                e[j] = g;
            }
            f = 0;
            for (let j = 0; j < i; j++) { e[j] /= h; f += e[j] * d[j]; }
            const hh = f / (h + h);
            for (let j = 0; j < i; j++) e[j] -= hh * d[j];
            for (let j = 0; j < i; j++) {
                f = d[j]; g = e[j];
                for (let k = j; k <= i - 1; k++) V[k][j] -= (f * e[k] + g * d[k]);
                d[j] = V[i - 1][j]; V[i][j] = 0;
            }
        }
        d[i] = h;
    }
    for (let i = 0; i < n - 1; i++) {
        V[n - 1][i] = V[i][i]; V[i][i] = 1;
        const h = d[i + 1];
        if (h !== 0) {
            for (let k = 0; k <= i; k++) d[k] = V[k][i + 1] / h;
            for (let j = 0; j <= i; j++) {
                let g = 0;
                for (let k = 0; k <= i; k++) g += V[k][i + 1] * V[k][j];
                for (let k = 0; k <= i; k++) V[k][j] -= g * d[k];
            }
        }
        for (let k = 0; k <= i; k++) V[k][i + 1] = 0;
    }
    for (let j = 0; j < n; j++) { d[j] = V[n - 1][j]; V[n - 1][j] = 0; }
    V[n - 1][n - 1] = 1;
    e[0] = 0;
    // QL
    for (let i = 1; i < n; i++) e[i - 1] = e[i];
    e[n - 1] = 0;
    let f = 0, tst1 = 0;
    const eps = Math.pow(2, -52);
    for (let l = 0; l < n; l++) {
        tst1 = Math.max(tst1, Math.abs(d[l]) + Math.abs(e[l]));
        let m = l;
        while (m < n) { if (Math.abs(e[m]) <= eps * tst1) break; m++; }
        if (m > l) {
            do {
                let g = d[l];
                let p = (d[l + 1] - g) / (2 * e[l]);
                let r = Math.hypot(p, 1);
                if (p < 0) r = -r;
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                const dl1 = d[l + 1];
                let h = g - d[l];
                for (let i = l + 2; i < n; i++) d[i] -= h;
                f += h;
                p = d[m];
                let c = 1, c2 = c, c3 = c, s = 0, s2 = 0;
                const el1 = e[l + 1];
                for (let i = m - 1; i >= l; i--) {
                    c3 = c2; c2 = c; s2 = s;
                    g = c * e[i]; h = c * p;
                    r = Math.hypot(p, e[i]);
                    e[i + 1] = s * r; s = e[i] / r; c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    for (let k = 0; k < n; k++) {
                        h = V[k][i + 1];
                        V[k][i + 1] = s * V[k][i] + c * h;
                        V[k][i] = c * V[k][i] - s * h;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p; d[l] = c * p;
            } while (Math.abs(e[l]) > eps * tst1);
        }
        d[l] += f; e[l] = 0;
    }
    // sort ascending
    const order = Array.from({ length: n }, (_, i) => i).sort((a, b) => d[a] - d[b]);
    return {
        values: order.map((i) => d[i]),
        vectors: order.map((j) => Float64Array.from({ length: n }, (_, i) => V[i][j])),   // vectors[mode][component]
    };
}

export function stokesFactor(f, temperature = 300) {
    if (!(f > 1)) return 0;
    const nu = f * C_CM;
    return (1 / Math.expm1(H_OVER_K * nu / temperature) + 1) / nu;
}

// light along (theta from c, phi from x towards y); e_a perpendicular to c and
// to the light, e_b = k x e_a in the plane of k and c; both turned by psi about k
export function lightVectors(theta, phi, psi = 0) {
    const t = theta * Math.PI / 180, p = phi * Math.PI / 180;
    const k = [Math.sin(t) * Math.cos(p), Math.sin(t) * Math.sin(p), Math.cos(t)];
    let ea = [-Math.sin(p), Math.cos(p), 0];
    let eb = cross(k, ea);
    if (psi) {
        const s = psi * Math.PI / 180, cs = Math.cos(s), sn = Math.sin(s);
        const a2 = ea.map((x, i) => cs * x + sn * eb[i]);
        const b2 = ea.map((x, i) => -sn * x + cs * eb[i]);
        ea = a2; eb = b2;
    }
    return { k, ea, eb };
}

// geometry of one graph: parallel along e_a ('a'), parallel along e_b ('b') or crossed ('x')
export function geometryFor(vectors, pol) {
    const { k, ea, eb } = vectors;
    if (pol === 'a') return { q: k, pairs: [{ ei: ea, es: ea, w: 1 }] };
    if (pol === 'b') return { q: k, pairs: [{ ei: eb, es: eb, w: 1 }] };
    return { q: k, pairs: [{ ei: ea, es: eb, w: 1 }] };
}

// Fibonacci directions on the upper hemisphere (q and -q are equivalent) with
// unpolarized backscattering: (1/2) sum over a, b perpendicular to q
export function powderDirections(n = 160) {
    const out = [], golden = Math.PI * (3 - Math.sqrt(5));
    for (let i = 0; i < n; i++) {
        const z = (i + 0.5) / n, r = Math.sqrt(1 - z * z), ph = i * golden;
        const q = [r * Math.cos(ph), r * Math.sin(ph), z];
        const a = unit(cross(q, Math.abs(q[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0]));
        const b = cross(q, a);
        out.push({ q, pairs: [{ ei: a, es: a, w: 0.5 }, { ei: a, es: b, w: 0.5 }, { ei: b, es: a, w: 0.5 }, { ei: b, es: b, w: 0.5 }] });
    }
    return out;
}

export class OrientedRaman {
    constructor(data) {
        this.data = data;
        this.nat = data.masses.length;
        this.n = 3 * this.nat;
        this.masses = data.masses;
        this.phi = data.force_constants;
        this.eps = data.eps_inf;
        this.zstar = data.born_charges;
        this.raman = data.raman_tensor;
        this.volume = Math.abs(det3(data.lattice));
        this.temperature = data.temperature || 300;
        this.cache = new Map();
    }

    // optical modes for the unit vector q (null: no long-range field, TO only)
    modes(q) {
        return this.allModes(q).slice(3);
    }

    // all 3 nat modes, the three acoustic ones first
    allModes(q) {
        const key = q ? q.map((x) => x.toFixed(6)).join(',') : 'TO';
        if (this.cache.has(key)) return this.cache.get(key);
        // slider drags visit many directions: keep the TO set and the last few
        if (this.cache.size > 12) {
            for (const k of this.cache.keys()) { if (k !== 'TO') { this.cache.delete(k); break; } }
        }
        const { n, nat, masses } = this;
        const m = Array.from({ length: n }, (_, i) => masses[Math.floor(i / 3)]);
        let qz = null, fac = 0;
        if (q) {
            const qq = unit(q);
            qz = new Float64Array(n);
            for (let s = 0; s < nat; s++) for (let b = 0; b < 3; b++) {
                let v = 0;
                for (let a = 0; a < 3; a++) v += qq[a] * this.zstar[s][a][b];
                qz[3 * s + b] = v;
            }
            let qeq = 0;
            for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) qeq += qq[a] * this.eps[a][b] * qq[b];
            fac = 8 * Math.PI / this.volume / qeq;
        }
        const D = Array.from({ length: n }, (_, i) => {
            const row = new Float64Array(n);
            for (let j = 0; j < n; j++) {
                const f = this.phi[i][j] + (qz ? fac * qz[i] * qz[j] : 0);
                row[j] = f / Math.sqrt(m[i] * m[j]) / AMU_RY;
            }
            return row;
        });
        const { values, vectors } = symmetricEigen(D);
        const modes = values.map((w2, nu) => {
            const f = Math.sign(w2) * Math.sqrt(Math.abs(w2)) * RY_TO_CMM1;
            const e = vectors[nu];
            const u = Float64Array.from(e, (x, i) => x / Math.sqrt(m[i]));
            // Raman tensor R_ab = sum_sb dchi_ab/du_sb u_sb
            const R = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
            for (let s = 0; s < nat; s++) for (let g = 0; g < 3; g++) {
                const x = u[3 * s + g];
                if (!x) continue;
                const T = this.raman[s][g];
                for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) R[a][b] += T[a][b] * x;
            }
            // dipole of the mode, for its longitudinal fraction
            const P = [0, 0, 0];
            for (let s = 0; s < nat; s++) for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) P[a] += this.zstar[s][a][b] * u[3 * s + b];
            return { f, e, u, R, P };
        });
        this.cache.set(key, modes);
        return modes;
    }

    intensity(mode, pairs) {
        let I = 0;
        for (const { ei, es, w } of pairs) {
            let v = 0;
            for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) v += es[a] * mode.R[a][b] * ei[b];
            I += w * v * v;
        }
        return I * stokesFactor(mode.f, this.temperature);
    }

    // longitudinal fraction |q.P|^2/|P|^2 of a polar mode, null for a non-polar one
    longitudinal(mode, q) {
        const p2 = dot(mode.P, mode.P);
        const n2 = mode.u.reduce((s, x) => s + x * x, 0) * AMU_RY;
        if (!(p2 > 1e-4 * n2)) return null;
        if (!q) return 0;
        const qp = dot(unit(q), mode.P);
        return qp * qp / p2;
    }

    // lines {f, I, mode, lf} of one geometry; degenerate modes (within tol) merged
    lines(geo, tol = 0.05) {
        const modes = this.modes(geo.q || null);
        const out = [];
        for (const mode of modes) {
            const I = this.intensity(mode, geo.pairs);
            const lf = this.longitudinal(mode, geo.q);
            const last = out[out.length - 1];
            if (last && Math.abs(last.f - mode.f) < tol) {
                last.I += I; last.modes.push(mode);
                if (I > last.Imax) { last.Imax = I; last.mode = mode; }
                continue;
            }
            out.push({ f: mode.f, I, Imax: I, mode, modes: [mode], lf });
        }
        return out;
    }

    // powder: list of {f, I} over all directions (raw, to be broadened)
    powder(withField = true, directions = powderDirections()) {
        if (!withField) {
            const raw = [];
            for (const mode of this.modes(null)) {
                let I = 0;
                for (const d of directions) I += this.intensity(mode, d.pairs);
                raw.push({ f: mode.f, I: I / directions.length, mode });
            }
            return raw;
        }
        const raw = [];
        for (const d of directions) {
            for (const mode of this.modes(d.q)) raw.push({ f: mode.f, I: this.intensity(mode, d.pairs) / directions.length, mode, q: d.q });
        }
        return raw;
    }
}

export function lorentzian(lines, xs, fwhm) {
    const g = fwhm / 2, out = new Float64Array(xs.length);
    for (const l of lines) {
        if (!(l.I > 0)) continue;
        for (let i = 0; i < xs.length; i++) { const d = xs[i] - l.f; out[i] += l.I * g * g / (d * d + g * g); }
    }
    return out;
}
