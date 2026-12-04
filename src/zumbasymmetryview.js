/*
 * zumbasymmetryview.js  —  shows one space-group operation in the 3D viewer
 *
 * The operation {R|t} is drawn as its symmetry element (rotation or screw
 * axis, mirror or glide plane), placed at the copy nearest the centre of the
 * displayed supercell, and applied step by step: an atom at x moves to
 *
 *     R(s theta)(x - p) + p + s t_par         (rotation / screw, 0 <= s <= 1)
 *     x - 2 s ((x - p).n) n + s t_par         (mirror / glide)
 *
 * with p a point on the element and t_par the screw or glide part. The
 * displacement arrows of the selected mode turn with the atoms. Translucent
 * ghosts keep the starting atoms and arrows, so at s = 1 the moved pattern can
 * be compared with the original one: the crystal is mapped onto itself and the
 * mode onto <e|D(g)|e> times itself (for a non-degenerate mode).
 */
import * as THREE from 'three';

const ZHAT = [0, 0, 1];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const norm = (a) => Math.sqrt(dot(a, a));
const mulv = (A, v) => A.map((row) => row[0] * v[0] + row[1] * v[1] + row[2] * v[2]);

function solve33(M, b) {
    const d = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    const col = (j, v) => M.map((row, i) => row.map((x, k) => (k === j ? v[i] : x)));
    const det = (A) => A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
                     - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
                     + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
    return [0, 1, 2].map((j) => det(col(j, b)) / d);
}

// Rodrigues rotation by angle about the unit axis
function rotate(v, axis, angle) {
    const c = Math.cos(angle), s = Math.sin(angle);
    const k = axis, kv = dot(k, v);
    const kxv = [k[1] * v[2] - k[2] * v[1], k[2] * v[0] - k[0] * v[2], k[0] * v[1] - k[1] * v[0]];
    return [0, 1, 2].map((i) => v[i] * c + kxv[i] * s + k[i] * kv * (1 - c));
}

const SUBSCRIPT = '₀₁₂₃₄₅₆₇₈₉';

/*
 * Cartesian geometry of an operation: kind ('identity' | 'rotation' |
 * 'mirror'), axis or normal, angle, the intrinsic screw/glide part t_par and
 * a point p of the element, chosen near `centre` among the copies obtained by
 * adding lattice translations.
 */
export function operationGeometry(op, lattice, centre = [0, 0, 0]) {
    const A = [0, 1, 2].map((i) => [lattice[0][i], lattice[1][i], lattice[2][i]]);   // columns a_i
    const Rc = op.Rcart;
    if (op.det > 0 && op.order === 0) {
        return { kind: 'identity', tpar: [0, 0, 0], point: centre.slice() };
    }
    const base = mulv(A, op.t);
    let best = null;
    for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) for (let k = -1; k <= 1; k++) {
        // x' = Rc x + tc, written about the centre c: x' - c = Rc (x - c) + (Rc c - c + tc)
        const tc = add(add(base, mulv(A, [i, j, k])), sub(mulv(Rc, centre), centre));
        let tpar, point, dist;
        if (op.det > 0) {
            const a = op.axis;
            tpar = scale(a, dot(tc, a));
            const tperp = sub(tc, tpar);
            // (1 - R + a a^T) p = t_perp has the solution with p perpendicular to a
            const M = [0, 1, 2].map((r) => [0, 1, 2].map((c) => (r === c ? 1 : 0) - Rc[r][c] + a[r] * a[c]));
            const p = solve33(M, tperp);
            point = p; dist = norm(p);
        } else {
            const n = op.normal;
            const tperp = scale(n, dot(tc, n));
            tpar = sub(tc, tperp);
            point = scale(tperp, 0.5); dist = norm(point);
        }
        // shortest screw/glide part, element near the centre; between +t and -t
        // prefer the shift along +axis (rotations) or +c (glides)
        const ref = op.det > 0 ? op.axis : ZHAT;
        const cost = norm(tpar) * 100 + dist + (dot(tpar, ref) < -1e-6 ? 0.5 : 0);
        if (!best || cost < best.cost - 1e-9) best = { cost, tpar, point: add(point, centre) };
    }
    return {
        kind: op.det > 0 ? 'rotation' : 'mirror',
        axis: op.det > 0 ? op.axis : null,
        normal: op.det < 0 ? op.normal : null,
        angle: op.det > 0 ? op.angle : 0,
        tpar: best.tpar,
        point: best.point,
    };
}

// short label and one-line description of an operation of P6_3mc-like groups
export function describeOperation(op, lattice) {
    const g = operationGeometry(op, lattice);
    const c = norm(lattice[2]);
    const tpar = norm(g.tpar);
    if (g.kind === 'identity') {
        return { symbol: 'E', text: 'identity', geometry: g };
    }
    if (g.kind === 'rotation') {
        const n = op.order;
        const alongC = Math.abs(Math.abs(dot(g.axis, ZHAT)) - 1) < 1e-6;
        const sense = n > 2 && alongC ? (dot(g.axis, ZHAT) > 0 ? '⁺' : '⁻') : '';
        const deg = Math.round(op.angle * 180 / Math.PI);
        let symbol = `C<sub>${n}</sub>${sense}`;
        let text = `rotation by ${deg}° about ${alongC ? 'c' : 'an in-plane axis'}`;
        if (tpar > 1e-6) {
            const m = Math.round((tpar / c) * n * (sense === '⁻' ? -1 : 1));
            const screw = `${n}${SUBSCRIPT[((m % n) + n) % n]}`;
            symbol += ` (${screw})`;
            text = `screw axis ${screw}: ${text} and a shift of ${(tpar / c).toFixed(2)} c`;
        }
        return { symbol, text, geometry: g };
    }
    const phi = Math.round(Math.atan2(g.normal[1], g.normal[0]) * 180 / Math.PI);
    const phiN = ((phi % 180) + 180) % 180;
    if (tpar > 1e-6) {
        return {
            symbol: 'c-glide',
            text: `glide plane containing c (normal at ${phiN}° from x), reflection and a shift of ${(tpar / c).toFixed(2)} c`,
            geometry: g,
        };
    }
    return { symbol: 'm', text: `mirror plane containing c (normal at ${phiN}° from x)`, geometry: g };
}

export class SymmetryOperationView {
    constructor(viewer) {
        this.viewer = viewer;
        this.op = null;
        this.geometry = null;
        this.progress = 0;
        this.playing = false;
        this.frameId = null;
        this.group = null;
        this.onProgress = null;      // (s) => void, for a slider
        this.lastTime = null;
        this.phase = 0;              // autoplay clock in seconds
    }

    get active() {
        return !!this.op;
    }

    show(op, lattice) {
        this.op = op;
        this.lattice = lattice;
        // a rebuilt scene (new supercell, arrows, appearance) drops the overlay
        this.viewer.onStructureRebuilt = () => this.refresh();
        this.refresh();
        this.setProgress(0);
        this.play();
    }

    // rebuild the ghosts and the element (new mode, new supercell)
    refresh() {
        const v = this.viewer;
        if (!this.op || !v.scene || !v.atompos || !v.atompos.length) return;
        this.removeOverlay();
        // atom positions are centred on the supercell's geometric centre, so
        // the element copy nearest the origin is the one in the middle
        this.geometry = operationGeometry(this.op, this.lattice, [0, 0, 0]);
        this.equilibrium = v.atompos.map((p) => [p.x, p.y, p.z]);
        // the vibration frozen at phase 0
        const amp = v.amplitude || 0.2;
        this.snapshot = (v.vibrationComponents || []).map((c) => [c[0][0] * amp, c[1][0] * amp, c[2][0] * amp]);
        if (this.snapshot.length !== this.equilibrium.length) {
            this.snapshot = this.equilibrium.map(() => [0, 0, 0]);
        }
        this.group = this.buildOverlay();
        v.scene.add(this.group);
        this.applyFrame();
    }

    buildOverlay() {
        const v = this.viewer;
        const group = new THREE.Group();
        group.name = 'symmetry-operation';
        const extent = Math.max(4, ...this.equilibrium.map((p) => norm(p))) * 2.2;

        // ghosts of the starting atoms
        (v.atommeshes || []).forEach((mesh) => {
            const ghost = new THREE.InstancedMesh(
                mesh.geometry.clone(),
                new THREE.MeshLambertMaterial({ color: mesh.material.color, transparent: true, opacity: 0.22, depthWrite: false }),
                mesh.count,
            );
            ghost.frustumCulled = false;
            const m = new THREE.Matrix4();
            v.atomInstanceRefs.forEach((ref, i) => {
                if (ref.mesh !== mesh) return;
                const [x, y, z] = this.equilibrium[i];
                ghost.setMatrixAt(ref.instanceId, m.makeTranslation(x, y, z));
            });
            group.add(ghost);
        });

        // ghosts of the starting arrows
        if (v.arrows) {
            const k = v.arrowScale / Math.max(v.amplitude, 1e-6);
            const pts = [];
            this.equilibrium.forEach((p, i) => {
                const u = this.snapshot[i];
                pts.push(p[0], p[1], p[2], p[0] + u[0] * k, p[1] + u[1] * k, p[2] + u[2] * k);
            });
            const geo = new THREE.BufferGeometry();
            geo.setAttribute('position', new THREE.Float32BufferAttribute(pts, 3));
            group.add(new THREE.LineSegments(geo, new THREE.LineBasicMaterial({ color: 0x555555, transparent: true, opacity: 0.55 })));
        }

        const g = this.geometry;
        const colour = g.kind === 'mirror' ? 0x7c3aed : ({ 2: 0x2563eb, 3: 0x16a34a, 6: 0xdb2777 })[this.op.order] || 0x444444;
        const p = new THREE.Vector3(...g.point);
        if (g.kind === 'rotation') {
            const axis = new THREE.Vector3(...g.axis);
            const rod = new THREE.Mesh(
                new THREE.CylinderGeometry(0.07, 0.07, extent, 12),
                new THREE.MeshBasicMaterial({ color: colour }),
            );
            rod.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), axis);
            rod.position.copy(p);
            group.add(rod);
        } else if (g.kind === 'mirror') {
            const plane = new THREE.Mesh(
                new THREE.PlaneGeometry(extent, extent),
                new THREE.MeshBasicMaterial({ color: colour, transparent: true, opacity: 0.16, side: THREE.DoubleSide, depthWrite: false }),
            );
            plane.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), new THREE.Vector3(...g.normal));
            plane.position.copy(p);
            const edges = new THREE.LineSegments(
                new THREE.EdgesGeometry(plane.geometry),
                new THREE.LineBasicMaterial({ color: colour }),
            );
            edges.quaternion.copy(plane.quaternion);
            edges.position.copy(p);
            group.add(plane, edges);
        }
        const tlen = norm(g.tpar);
        if (tlen > 1e-6) {
            group.add(new THREE.ArrowHelper(new THREE.Vector3(...g.tpar).normalize(), p, tlen, colour, 0.5, 0.3));
        }
        return group;
    }

    // position and arrow of every atom at progress s
    frameAt(s) {
        const g = this.geometry;
        const positions = [], vectors = [];
        for (let i = 0; i < this.equilibrium.length; i++) {
            const x = this.equilibrium[i], u = this.snapshot[i];
            let y = x, w = u;
            if (g.kind === 'rotation') {
                y = add(add(rotate(sub(x, g.point), g.axis, s * g.angle), g.point), scale(g.tpar, s));
                w = rotate(u, g.axis, s * g.angle);
            } else if (g.kind === 'mirror') {
                const n = g.normal;
                y = add(sub(x, scale(n, 2 * s * dot(sub(x, g.point), n))), scale(g.tpar, s));
                w = sub(u, scale(n, 2 * s * dot(u, n)));
            }
            positions.push(add(y, w));
            vectors.push(w);
        }
        return { positions, vectors };
    }

    applyFrame() {
        const v = this.viewer;
        if (!this.op || !this.equilibrium) return;
        v.symmetryFrame = this.frameAt(this.progress);
        v.needsRender = true;
        if (typeof v.startAnimationLoop === 'function') v.startAnimationLoop();
    }

    setProgress(s) {
        this.progress = Math.max(0, Math.min(1, s));
        this.applyFrame();
        if (this.onProgress) this.onProgress(this.progress, this.playing);
    }

    play() {
        if (this.playing) return;
        this.playing = true;
        this.lastTime = null;
        // keep the clock where the slider is
        this.phase = this.progress * 1.6;
        const tick = (now) => {
            if (!this.playing) return;
            if (this.lastTime !== null) this.phase += (now - this.lastTime) / 1000;
            this.lastTime = now;
            // 1.6 s forward, 0.8 s at the image, 0.5 s back at the start
            const cycle = this.phase % 2.9;
            const s = cycle < 1.6 ? cycle / 1.6 : cycle < 2.4 ? 1 : 0;
            this.progress = s;
            this.applyFrame();
            if (this.onProgress) this.onProgress(s, true);
            this.frameId = requestAnimationFrame(tick);
        };
        this.frameId = requestAnimationFrame(tick);
    }

    pause() {
        this.playing = false;
        if (this.frameId !== null) cancelAnimationFrame(this.frameId);
        this.frameId = null;
        if (this.onProgress) this.onProgress(this.progress, false);
    }

    removeOverlay() {
        if (!this.group) return;
        this.group.traverse((obj) => {
            if (obj.geometry) obj.geometry.dispose();
            if (obj.material) obj.material.dispose();
        });
        if (this.group.parent) this.group.parent.remove(this.group);
        this.group = null;
    }

    hide() {
        this.pause();
        this.removeOverlay();
        this.op = null;
        this.viewer.onStructureRebuilt = null;
        this.viewer.symmetryFrame = null;
        this.viewer.needsRender = true;
        if (typeof this.viewer.startAnimationLoop === 'function') this.viewer.startAnimationLoop();
    }
}
