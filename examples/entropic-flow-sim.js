/**
 * Simulation behind entropic-flow-demo.html
 *
 * Particles slide on a sphere under the entropic force F = -α ∇V computed by
 * EntropicMeshflow. A black hole sits at one point of the sphere and sources a
 * Gaussian scalar field φ. The library turns φ into an induced metric, a
 * relative entropy density and the entropic potential V.
 *
 * The black hole laws are the standard Schwarzschild ones in units
 * G = c = ħ = k_B = 1. The field profile and the scale that maps the horizon
 * onto the sphere are choices made for this demo.
 */

(function (global) {
    'use strict';

    const CT = typeof module !== 'undefined' && module.exports
        ? { ...require('../src/mesh.js'), ...require('../src/mesh-entropic-flow.js') }
        : global.ExtendedThermodynamics;
    const { TriangleMesh, EntropicMeshflow } = CT;

    const { PI, sqrt, exp, cos, sin, min, max, random } = Math;

    const SPHERE_RADIUS = 1.5;
    const HORIZON_SCALE = 0.02; // sphere units per unit of r_H
    const MAX_MASS = 30;        // keeps the ring outside the horizon and on the sphere
    const MAX_TRAIL = 300;
    const MAX_STEP = 0.02;      // longest integration step

    // ----- 3-vectors -----

    const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    const cross = (a, b) => [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]
    ];
    const combine = (s, a, t, b) => [s * a[0] + t * b[0], s * a[1] + t * b[1], s * a[2] + t * b[2]];
    const norm = a => sqrt(dot(a, a));
    const unit = a => combine(1 / norm(a), a, 0, a);
    const distance = (a, b) => norm(combine(1, a, -1, b));
    /** Part of v tangent to the unit sphere at n. */
    const tangent = (v, n) => combine(1, v, -dot(v, n), n);

    /** Sphere mesh: the library's icosahedron, subdivided and pushed outward. */
    function createSphereMesh(radius, subdivisions) {
        const base = TriangleMesh.createIcosahedron(radius);
        const vertices = [];
        for (let i = 0; i < base.nVertices; i++) vertices.push(Array.from(base.getVertex(i)));
        let faces = [];
        for (let f = 0; f < base.nFaces; f++) faces.push(Array.from(base.faces.slice(3 * f, 3 * f + 3)));

        for (let s = 0; s < subdivisions; s++) {
            const midpoints = new Map();
            const midpoint = (i, j) => {
                const key = i < j ? `${i},${j}` : `${j},${i}`;
                if (!midpoints.has(key)) {
                    const m = unit(combine(1, vertices[i], 1, vertices[j]));
                    midpoints.set(key, vertices.push(combine(radius, m, 0, m)) - 1);
                }
                return midpoints.get(key);
            };
            faces = faces.flatMap(([a, b, c]) => {
                const ab = midpoint(a, b), bc = midpoint(b, c), ca = midpoint(c, a);
                return [[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]];
            });
        }
        return new TriangleMesh(new Float64Array(vertices.flat()), new Uint32Array(faces.flat()));
    }

    /** Schwarzschild black hole whose mass can change with time. */
    class BlackHole {
        constructor(mass) {
            this.M0 = mass;
            this.M = mass;
        }

        get horizonRadius() { return 2 * this.M; }
        get temperature() { return this.M > 0 ? 1 / (8 * PI * this.M) : Infinity; }
        get entropy() { return 4 * PI * this.M * this.M; }

        /**
         * Hawking evaporation, dM/dt = -rate · M0³ / M², solved exactly.
         * `rate` is the initial fractional mass loss; the hole is gone at
         * t = 1 / (3 rate).
         */
        evaporate(rate, dt) {
            this.M = Math.cbrt(max(0, this.M ** 3 - 3 * rate * this.M0 ** 3 * dt));
        }

        accrete(rate, dt) {
            this.M = min(MAX_MASS, this.M + rate * dt);
        }
    }

    class EntropicFlowSimulation {
        /**
         * @param {Object} [options]
         * @param {number} [options.mass=10]
         * @param {'static'|'evaporating'|'accreting'|'flrw'} [options.mode='evaporating']
         * @param {number} [options.subdivisions=3] - Icosahedron subdivisions
         */
        constructor(options = {}) {
            this.radius = SPHERE_RADIUS;
            this.mesh = createSphereMesh(SPHERE_RADIUS, options.subdivisions ?? 3);
            this.flow = new EntropicMeshflow(this.mesh, { mass: 1, coupling: 1 });
            this._buildFaceNeighbors();

            this.mode = options.mode || 'evaporating';
            this.blackHole = new BlackHole(options.mass ?? 10);
            this.holeNormal = unit([0.35, 0.45, -0.8]);
            this.evaporationRate = 0.005;
            this.accretionRate = 0.5;
            this.time = 0;
            this.particles = [];
            this.updateField();
        }

        // ----- Parameters -----

        get coupling() { return this.flow.coupling; }
        set coupling(alpha) { this.flow.coupling = alpha; }

        get damping() { return this.flow.damping; }
        set damping(gamma) { this.flow.damping = gamma; }

        setMass(mass) {
            this.blackHole = new BlackHole(mass);
            this.updateField();
        }

        setMode(mode) {
            this.mode = mode;
            this.reset();
        }

        // ----- Geometry and field -----

        get hasHole() { return this.mode !== 'flrw' && this.blackHole.M > 0; }
        get holePosition() { return combine(this.radius, this.holeNormal, 0, this.holeNormal); }

        /** Horizon radius in sphere units. */
        get horizonOnSphere() {
            return this.hasHole ? HORIZON_SCALE * this.blackHole.horizonRadius : 0;
        }

        /**
         * Distance from the hole where φ is steepest and V peaks. Particles
         * inside it are pushed into the hole, particles outside it away.
         */
        get ringRadius() {
            // Maximum over d of |dφ/ds|, with s the arc length on the sphere
            const w2 = (2 * this.horizonOnSphere) ** 2;
            const R2 = this.radius ** 2;
            const b = w2 + 4 * R2;
            return sqrt((b - sqrt(b * b - 8 * R2 * w2)) / 2);
        }

        /** Entropic potential V at the vertices. */
        get potential() { return this.flow.entropicPotential; }

        /**
         * Matter-dominated FLRW scale factor, a = (1 + t/10)^(2/3). The sphere
         * is then in comoving coordinates.
         */
        get scaleFactor() { return this.mode === 'flrw' ? Math.cbrt(1 + this.time / 10) ** 2 : 1; }
        get hubbleRate() { return this.mode === 'flrw' ? 2 / (3 * (10 + this.time)) : 0; }

        /** φ = w exp(-(d/w)²), with d the distance to the hole and w = 2 r_H. */
        updateField() {
            const width = 2 * this.horizonOnSphere;
            const hole = this.holePosition;
            this.flow.updateField(width > 0
                ? p => width * exp(-((distance(p, hole) / width) ** 2))
                : () => 0);
        }

        // ----- Particles -----

        /**
         * @param {number[]} direction - Any vector pointing to the start position
         * @param {number[]} velocity - Only its tangential part is used
         */
        addParticle(direction, velocity = [0, 0, 0]) {
            const normal = unit(direction);
            const start = { normal, velocity: tangent(velocity, normal) };
            const particle = { start };
            this._restart(particle);
            this.particles.push(particle);
            return particle;
        }

        /** Particle at the given distance from the hole, moving around it. */
        addOrbitingParticle(dist, angle = 0, speed = 0.1) {
            const n = this.holeNormal;
            const u = unit(cross(n, [0, 1, 0]));
            const v = cross(n, u);
            const out = combine(cos(angle), u, sin(angle), v);
            const theta = 2 * Math.asin(min(1, dist / (2 * this.radius)));
            const around = cross(n, out);
            return this.addParticle(combine(cos(theta), n, sin(theta), out), combine(speed, around, 0, n));
        }

        addRandomParticle() {
            const randomVector = () => {
                const z = 2 * random() - 1, phi = 2 * PI * random();
                const s = sqrt(1 - z * z);
                return [s * cos(phi), s * sin(phi), z];
            };
            let direction;
            do {
                direction = randomVector();
            } while (this._isCaptured(direction));
            return this.addParticle(direction, combine(0.05 + 0.1 * random(), randomVector(), 0, direction));
        }

        clearParticles() { this.particles = []; }

        aliveCount() { return this.particles.filter(p => p.alive).length; }

        /** Back to t = 0: initial mass, and every particle at its start. */
        reset() {
            this.time = 0;
            this.blackHole.M = this.blackHole.M0;
            this.updateField();
            this.particles.forEach(p => this._restart(p));
        }

        // ----- Time evolution -----

        step(dt) {
            const n = max(1, Math.ceil(dt / MAX_STEP - 1e-9));
            for (let i = 0; i < n; i++) this._substep(dt / n);
            for (const p of this.particles) {
                if (!p.alive) continue;
                p.trail.push(p.position);
                if (p.trail.length > MAX_TRAIL) p.trail.shift();
            }
        }

        _substep(dt) {
            const oldMass = this.blackHole.M;
            if (this.mode === 'evaporating') this.blackHole.evaporate(this.evaporationRate, dt);
            if (this.mode === 'accreting') this.blackHole.accrete(this.accretionRate, dt);
            if (this.blackHole.M !== oldMass) this.updateField();
            this.time += dt;

            // Comoving velocities also feel the Hubble drag 2H
            const drag = exp(-(this.damping / this.flow.mass + 2 * this.hubbleRate) * dt);
            for (const p of this.particles) {
                if (p.alive) this._move(p, dt, drag);
            }
        }

        _move(p, dt, drag) {
            p.face = this._locateFace(p.normal, p.face);
            const force = this.flow.getForce({ face: p.face });
            const kicked = combine(drag, p.velocity, dt / this.flow.mass, force);
            const v = tangent(kicked, p.normal);

            // Follow the great circle, carrying the velocity along with it
            const speed = norm(v);
            if (speed > 1e-12) {
                const angle = speed * dt / this.radius;
                const heading = combine(1 / speed, v, 0, v);
                const n = p.normal;
                p.normal = unit(combine(cos(angle), n, sin(angle), heading));
                p.velocity = combine(speed * cos(angle), heading, -speed * sin(angle), n);
            } else {
                p.velocity = v;
            }
            p.position = combine(this.radius, p.normal, 0, p.normal);

            if (this._isCaptured(p.normal)) p.alive = false;
        }

        _isCaptured(normal) {
            const position = combine(this.radius, normal, 0, normal);
            return this.hasHole && distance(position, this.holePosition) < this.horizonOnSphere;
        }

        _restart(p) {
            p.normal = p.start.normal;
            p.velocity = p.start.velocity;
            p.position = combine(this.radius, p.normal, 0, p.normal);
            p.face = this._locateFace(p.normal, 0);
            p.trail = [p.position];
            p.alive = !this._isCaptured(p.normal);
        }

        // ----- Finding the face under a particle -----

        _buildFaceNeighbors() {
            const { faces, nFaces } = this.mesh;
            const faceAcross = new Map(); // directed edge "i,j" → face that has it
            for (let f = 0; f < nFaces; f++) {
                for (let k = 0; k < 3; k++) {
                    faceAcross.set(`${faces[3 * f + k]},${faces[3 * f + (k + 1) % 3]}`, f);
                }
            }
            this._neighbors = new Int32Array(3 * nFaces);
            for (let f = 0; f < nFaces; f++) {
                for (let k = 0; k < 3; k++) {
                    this._neighbors[3 * f + k] =
                        faceAcross.get(`${faces[3 * f + (k + 1) % 3]},${faces[3 * f + k]}`);
                }
            }
        }

        /** Walk from face to face towards the one that `normal` points through. */
        _locateFace(normal, start) {
            let face = start;
            for (let i = 0; i < this.mesh.nFaces; i++) {
                let next = -1;
                let worst = -1e-12;
                for (let k = 0; k < 3; k++) {
                    const a = this.mesh.getVertex(this.mesh.faces[3 * face + k]);
                    const b = this.mesh.getVertex(this.mesh.faces[3 * face + (k + 1) % 3]);
                    const side = dot(cross(a, b), normal);
                    if (side < worst) {
                        worst = side;
                        next = this._neighbors[3 * face + k];
                    }
                }
                if (next < 0) return face;
                face = next;
            }
            return face;
        }
    }

    const EntropicFlowSim = { EntropicFlowSimulation, BlackHole, createSphereMesh };

    if (typeof module !== 'undefined' && module.exports) {
        module.exports = EntropicFlowSim;
    } else {
        global.EntropicFlowSim = EntropicFlowSim;
    }

})(typeof window !== 'undefined' ? window : global);
