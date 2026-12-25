/**
 * Coordinate-Free Riemannian Geometry via Geometric Calculus
 * 
 * Curvature is computed without Christoffel symbols, using:
 *   - Connection bivector ω instead of Γᵏᵢⱼ
 *   - Curvature 2-form Ω instead of Rˡᵢⱼₖ
 *   - Frame inner products instead of gᵢⱼ
 * 
 * Master Equations:
 *   Metric:        g_ij = e_i · e_j,    e^i · e_j = δ^i_j
 *   Connection:    ω_i = ½ e^j ∧ (∂_i e_j)
 *   Covariant:     ∇_u w = (∂_u w^j) e_j + w^j ∇_u e_j
 *   Curvature:     Ω = dω + ω ∧ ω
 *   Riemann:       [∇_u, ∇_v]w = Ω(u,v) × w
 *   Geodesic:      ∇_v v = 0
 *   Bianchi:       ∇ ∧ Ω = 0
 * 
 * @module riemannian-ga
 * @license MIT
 */

(function (global) {
    'use strict';

    // ============================================================================
    // IMPORT SHARED UTILITIES
    // ============================================================================

    let Utils;
    if (typeof require !== 'undefined') {
        Utils = require('../utils.js');
    } else {
        Utils = global.ContactThermoUtils || {};
    }

    const {
        EPSILON, abs, sqrt, sin, cos, tan, atan2, acos, PI,
        dot, norm, normalize, vecAdd, vecSub, vecScale, cross3,
        matVecMul, det2x2, inv2x2, det3x3, inv3x3, invertMatrix
    } = Utils;

    // Generic geometric-algebra layer, used to give the concrete low-dimensional
    // bivector classes a closed-form exponential / rotor (research gap G3) by
    // delegating to Algebra.exp rather than reimplementing it.
    let GA;
    if (typeof require !== 'undefined') {
        GA = require('../algebra/multivector.js');
    } else {
        GA = global.GA;
    }

    // Guard: the bivector exp()/rotor() helpers delegate to the generic GA
    // layer. If that module was never loaded (e.g. browser bundle without GA,
    // or a require path issue) `new GA.Algebra(...)` throws an opaque
    // TypeError; surface an actionable message instead.
    function requireGA() {
        if (!GA || typeof GA.Algebra !== 'function') {
            throw new Error(
                'GA module not loaded — require(\'../algebra/multivector\') ' +
                '(or set global.GA) before calling Bivector3D/Bivector4D.exp()/rotor()'
            );
        }
        return GA;
    }

    // Lazily-built Cl(3,0,0) / Cl(4,0,0) carriers (product-table precompute is
    // done once and reused across all exp/rotor calls).
    let _cl3 = null, _cl4 = null;
    const cl3 = () => (_cl3 || (_cl3 = new (requireGA()).Algebra(3, 0, 0)));
    const cl4 = () => (_cl4 || (_cl4 = new (requireGA()).Algebra(4, 0, 0)));

    /**
     * Exponential of a general (possibly non-simple) bivector Multivector via
     * scaling-and-squaring of the Taylor series. Uses only the generic
     * geometric product / addition, so it is exact up to floating point for any
     * grade-2 element (unlike the scalar-B² closed form, which assumes the
     * bivector is simple). exp(B) = exp(B / 2^k)^(2^k).
     */
    function expSeriesMultivector(algebra, B) {
        let maxCoeff = 0;
        for (const v of Object.values(B.coeffs)) maxCoeff = Math.max(maxCoeff, abs(v));
        const k = maxCoeff > 0.5 ? Math.ceil(Math.log2(maxCoeff / 0.5)) : 0;
        const scaled = B.scale(1 / Math.pow(2, k));

        // Taylor series exp(scaled) = Σ scaled^i / i!
        let result = algebra.scalar(1);
        let term = algebra.scalar(1);
        for (let i = 1; i <= 24; i++) {
            term = term.mul(scaled).scale(1 / i);
            result = result.add(term);
        }
        // Square k times.
        for (let i = 0; i < k; i++) result = result.mul(result);
        return result;
    }

    // ============================================================================
    // BIVECTOR CLASSES
    // ============================================================================

    /**
     * Bivector in 2D (single component: e₁₂)
     * 
     * In 2D, bivectors are pseudoscalars — just one component representing
     * oriented area in the e₁∧e₂ plane.
     */
    class Bivector2D {
        constructor(e12 = 0.0) {
            this.e12 = e12;
        }

        toString() {
            return `Bivector2D(${this.e12.toFixed(6)} e₁₂)`;
        }

        add(other) {
            return new Bivector2D(this.e12 + other.e12);
        }

        sub(other) {
            return new Bivector2D(this.e12 - other.e12);
        }

        scale(s) {
            return new Bivector2D(this.e12 * s);
        }

        neg() {
            return new Bivector2D(-this.e12);
        }

        norm() {
            return abs(this.e12);
        }

        /**
         * Compute ω × v = ½(ωv - vω) for 2D.
         * 
         * In 2D, the bivector e₁₂ acts on vectors by 90° rotation:
         * e₁₂ × e₁ = e₂,  e₁₂ × e₂ = -e₁
         * 
         * So for ω = ω₁₂ e₁₂ and v = (v¹, v²):
         *     ω × v = ω₁₂ (v² e₁ - v¹ e₂) = (ω₁₂ v², -ω₁₂ v¹)
         * 
         * @param {number[]} v - 2D vector [v¹, v²]
         * @returns {number[]} Rotated vector
         */
        commutatorWithVector(v) {
            const b = this.e12;
            return [b * v[1], -b * v[0]];
        }
    }

    /**
     * Bivector in 3D (three components: e₂₃, e₃₁, e₁₂)
     * 
     * Represents oriented planes. The components correspond to:
     * - e₂₃: YZ plane (rotation around X)
     * - e₃₁: ZX plane (rotation around Y)
     * - e₁₂: XY plane (rotation around Z)
     */
    class Bivector3D {
        constructor(e23 = 0.0, e31 = 0.0, e12 = 0.0) {
            this.e23 = e23;
            this.e31 = e31;
            this.e12 = e12;
        }

        static fromArray(arr) {
            return new Bivector3D(arr[0], arr[1], arr[2]);
        }

        static fromWedge(u, v) {
            // u ∧ v = (u₂v₃ - u₃v₂) e₂₃ + (u₃v₁ - u₁v₃) e₃₁ + (u₁v₂ - u₂v₁) e₁₂
            return new Bivector3D(
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0]
            );
        }

        toArray() {
            return [this.e23, this.e31, this.e12];
        }

        toString() {
            return `Bivector3D(${this.e23.toFixed(4)} e₂₃ + ${this.e31.toFixed(4)} e₃₁ + ${this.e12.toFixed(4)} e₁₂)`;
        }

        add(other) {
            return new Bivector3D(
                this.e23 + other.e23,
                this.e31 + other.e31,
                this.e12 + other.e12
            );
        }

        sub(other) {
            return new Bivector3D(
                this.e23 - other.e23,
                this.e31 - other.e31,
                this.e12 - other.e12
            );
        }

        scale(s) {
            return new Bivector3D(this.e23 * s, this.e31 * s, this.e12 * s);
        }

        neg() {
            return new Bivector3D(-this.e23, -this.e31, -this.e12);
        }

        normSquared() {
            return this.e23 * this.e23 + this.e31 * this.e31 + this.e12 * this.e12;
        }

        norm() {
            return sqrt(this.normSquared());
        }

        /**
         * Compute B × v = ½(Bv - vB) in 3D.
         * 
         * The bivector acts on vectors by rotation in its plane.
         * This is equivalent to cross product with the dual vector:
         * 
         * B × v = B* × v where B* is the Hodge dual (axial vector)
         * 
         * For B = b₂₃ e₂₃ + b₃₁ e₃₁ + b₁₂ e₁₂:
         * B × v = (b₂₃, b₃₁, b₁₂) × (v¹, v², v³)  [as cross product]
         * 
         * @param {number[]} v - 3D vector
         * @returns {number[]} Rotated vector
         */
        commutatorWithVector(v) {
            // Dual of bivector is axial vector: B* = (b₂₃, b₃₁, b₁₂)
            // Cross product gives rotation
            return cross3([this.e23, this.e31, this.e12], v);
        }

        /**
         * Compute B₁ × B₂ = ½(B₁B₂ - B₂B₁).
         * 
         * For bivectors in 3D, this gives another bivector (Lie bracket).
         */
        commutatorWithBivector(other) {
            // [B₁, B₂] using dual vectors and cross product
            const b1 = [this.e23, this.e31, this.e12];
            const b2 = [other.e23, other.e31, other.e12];
            const result = cross3(b1, b2);
            return new Bivector3D(result[0], result[1], result[2]);
        }

        /**
         * Compute B₁ · B₂ (scalar inner product).
         */
        innerWithBivector(other) {
            return this.e23 * other.e23 + this.e31 * other.e31 + this.e12 * other.e12;
        }

        /**
         * Convert to a grade-2 Multivector in Cl(3,0,0). Components map to the
         * literal blades: e23 → e₂∧e₃, e31 → e₃∧e₁, e12 → e₁∧e₂ (signs handled
         * by the outer product).
         */
        toMultivector(algebra = cl3()) {
            const e = i => algebra.e(i);
            return e(2).wedge(e(3)).scale(this.e23)
                .add(e(3).wedge(e(1)).scale(this.e31))
                .add(e(1).wedge(e(2)).scale(this.e12));
        }

        /**
         * Closed-form exponential exp(B) as a rotor (grade 0 + grade 2)
         * Multivector. 3D bivectors are always simple (B² is a negative
         * scalar), so the generic Algebra.exp is exact — hence delegation
         * rather than reimplementation (research gap G3).
         */
        exp(algebra = cl3()) {
            return algebra.exp(this.toMultivector(algebra));
        }

        /**
         * Rotor implementing a rotation by `angle` in this bivector's plane,
         * in the Hestenes convention R = exp(−(angle/2) B̂). Sandwiching a
         * vector, R v R̃, then rotates it counter-clockwise by `angle` (e.g.
         * e₁ ↦ e₂ for a +90° rotation in the e₁e₂ plane). Returns a
         * Multivector. See docs/PHASE1_GA_CONTACT_FORM.md for the resolution of
         * the rotor sign convention vs Algebra.rotor.
         */
        rotor(angle, algebra = cl3()) {
            const nrm = this.norm();
            if (nrm < EPSILON) return algebra.scalar(1);
            const Bhat = this.scale(1 / nrm).toMultivector(algebra);
            return algebra.exp(Bhat.scale(-angle / 2));
        }
    }

    /**
     * Bivector in 4D (six components: e₁₂, e₁₃, e₁₄, e₂₃, e₂₄, e₃₄)
     * 
     * Represents oriented planes in 4D. Used for 3D manifolds embedded in R⁴.
     * 
     * Components correspond to planes:
     * - e₁₂: X-Y plane
     * - e₁₃: X-Z plane
     * - e₁₄: X-W plane
     * - e₂₃: Y-Z plane
     * - e₂₄: Y-W plane
     * - e₃₄: Z-W plane
     */
    class Bivector4D {
        constructor(e12 = 0, e13 = 0, e14 = 0, e23 = 0, e24 = 0, e34 = 0) {
            this.e12 = e12;
            this.e13 = e13;
            this.e14 = e14;
            this.e23 = e23;
            this.e24 = e24;
            this.e34 = e34;
        }

        static fromArray(arr) {
            return new Bivector4D(arr[0], arr[1], arr[2], arr[3], arr[4], arr[5]);
        }

        /**
         * Create bivector from wedge product of two 4D vectors.
         * u ∧ v = Σᵢ<ⱼ (uᵢvⱼ - uⱼvᵢ) eᵢⱼ
         */
        static fromWedge(u, v) {
            return new Bivector4D(
                u[0] * v[1] - u[1] * v[0],  // e₁₂
                u[0] * v[2] - u[2] * v[0],  // e₁₃
                u[0] * v[3] - u[3] * v[0],  // e₁₄
                u[1] * v[2] - u[2] * v[1],  // e₂₃
                u[1] * v[3] - u[3] * v[1],  // e₂₄
                u[2] * v[3] - u[3] * v[2]   // e₃₄
            );
        }

        toArray() {
            return [this.e12, this.e13, this.e14, this.e23, this.e24, this.e34];
        }

        toString() {
            return `Bivector4D(${this.e12.toFixed(4)} e₁₂ + ${this.e13.toFixed(4)} e₁₃ + ` +
                `${this.e14.toFixed(4)} e₁₄ + ${this.e23.toFixed(4)} e₂₃ + ` +
                `${this.e24.toFixed(4)} e₂₄ + ${this.e34.toFixed(4)} e₃₄)`;
        }

        add(other) {
            return new Bivector4D(
                this.e12 + other.e12, this.e13 + other.e13, this.e14 + other.e14,
                this.e23 + other.e23, this.e24 + other.e24, this.e34 + other.e34
            );
        }

        sub(other) {
            return new Bivector4D(
                this.e12 - other.e12, this.e13 - other.e13, this.e14 - other.e14,
                this.e23 - other.e23, this.e24 - other.e24, this.e34 - other.e34
            );
        }

        scale(s) {
            return new Bivector4D(
                this.e12 * s, this.e13 * s, this.e14 * s,
                this.e23 * s, this.e24 * s, this.e34 * s
            );
        }

        neg() {
            return this.scale(-1);
        }

        normSquared() {
            return this.e12 * this.e12 + this.e13 * this.e13 + this.e14 * this.e14 +
                this.e23 * this.e23 + this.e24 * this.e24 + this.e34 * this.e34;
        }

        norm() {
            return sqrt(this.normSquared());
        }

        /**
         * Compute B × v = ½(Bv - vB) in 4D.
         * 
         * For a bivector B acting on vector v, the commutator product rotates v
         * in the planes specified by B. In 4D each plane rotates two coordinates.
         * 
         * Convention: eᵢⱼ × eᵢ = eⱼ, eᵢⱼ × eⱼ = -eᵢ
         * This matches the cross product dual interpretation.
         * 
         * @param {number[]} v - 4D vector [v₁, v₂, v₃, v₄]
         * @returns {number[]} Rotated vector
         */
        commutatorWithVector(v) {
            // In 4D, bivector action: B × v where B = Σ bᵢⱼ eᵢⱼ
            // eᵢⱼ × eᵢ = eⱼ (positive), eᵢⱼ × eⱼ = -eᵢ (negative)
            // 
            // For e12: e12 × e1 = +e2, e12 × e2 = -e1
            // For e13: e13 × e1 = +e3, e13 × e3 = -e1
            // etc.
            return [
                // v[0] component: affected by e12 (from e2), e13 (from e3), e14 (from e4)
                -this.e12 * v[1] - this.e13 * v[2] - this.e14 * v[3],
                // v[1] component: affected by e12 (from e1), e23 (from e3), e24 (from e4)
                this.e12 * v[0] - this.e23 * v[2] - this.e24 * v[3],
                // v[2] component: affected by e13 (from e1), e23 (from e2), e34 (from e4)
                this.e13 * v[0] + this.e23 * v[1] - this.e34 * v[3],
                // v[3] component: affected by e14 (from e1), e24 (from e2), e34 (from e3)
                this.e14 * v[0] + this.e24 * v[1] + this.e34 * v[2]
            ];
        }

        /**
         * Compute B₁ × B₂ = ½(B₁B₂ - B₂B₁) for bivectors.
         * In 4D this gives another bivector (Lie bracket of so(4)).
         */
        commutatorWithBivector(other) {
            // Lie bracket [B₁, B₂] in so(4)
            // This is more complex than 3D; computed via explicit expansion
            return new Bivector4D(
                this.e13 * other.e23 - this.e23 * other.e13 +
                this.e14 * other.e24 - this.e24 * other.e14,  // e₁₂

                -this.e12 * other.e23 + this.e23 * other.e12 +
                this.e14 * other.e34 - this.e34 * other.e14,  // e₁₃

                -this.e12 * other.e24 + this.e24 * other.e12 -
                this.e13 * other.e34 + this.e34 * other.e13,  // e₁₄

                this.e12 * other.e13 - this.e13 * other.e12 +
                this.e24 * other.e34 - this.e34 * other.e24,  // e₂₃

                this.e12 * other.e14 - this.e14 * other.e12 -
                this.e23 * other.e34 + this.e34 * other.e23,  // e₂₄

                this.e13 * other.e14 - this.e14 * other.e13 +
                this.e23 * other.e24 - this.e24 * other.e23   // e₃₄
            );
        }

        /**
         * Compute B₁ · B₂ (scalar inner product).
         */
        innerWithBivector(other) {
            return this.e12 * other.e12 + this.e13 * other.e13 + this.e14 * other.e14 +
                this.e23 * other.e23 + this.e24 * other.e24 + this.e34 * other.e34;
        }

        /**
         * Convert to a grade-2 Multivector in Cl(4,0,0). Components map to the
         * literal blades eᵢⱼ = eᵢ∧eⱼ.
         */
        toMultivector(algebra = cl4()) {
            const e = i => algebra.e(i);
            return e(1).wedge(e(2)).scale(this.e12)
                .add(e(1).wedge(e(3)).scale(this.e13))
                .add(e(1).wedge(e(4)).scale(this.e14))
                .add(e(2).wedge(e(3)).scale(this.e23))
                .add(e(2).wedge(e(4)).scale(this.e24))
                .add(e(3).wedge(e(4)).scale(this.e34));
        }

        /**
         * A bivector is *simple* (decomposable) iff B ∧ B = 0. General 4D
         * bivectors are not simple, so the scalar-B² closed form does not apply
         * to them; `exp()` uses this test to pick the correct method.
         */
        isSimple() {
            const mv = this.toMultivector();
            return mv.wedge(mv).isZero();
        }

        /**
         * Closed-form / series exponential exp(B) as a Multivector (research
         * gap G3). For a simple bivector (B∧B = 0) the generic Algebra.exp is
         * exact and is reused directly. For a general non-simple 4D bivector it
         * falls back to scaling-and-squaring of the Taylor series (still built
         * only from the generic geometric product / addition).
         */
        exp(algebra = cl4()) {
            const mv = this.toMultivector(algebra);
            if (mv.wedge(mv).isZero()) {
                return algebra.exp(mv);
            }
            return expSeriesMultivector(algebra, mv);
        }
    }

    // ============================================================================
    // TANGENT FRAME
    // ============================================================================

    /**
     * Tangent frame at a point on a manifold.
     * 
     * Stores both the frame {eᵢ} and reciprocal frame {eⁱ} satisfying eⁱ · eⱼ = δⁱⱼ
     */
    class TangentFrame {
        /**
         * @param {number[][]} frameVectors - Array of tangent vectors [e₁, e₂, ...]
         * @param {number} ambientDim - Dimension of ambient space (default: same as tangent dim)
         */
        constructor(frameVectors, ambientDim = null) {
            this.dim = frameVectors.length;
            this.ambientDim = ambientDim || frameVectors[0].length;
            this.frame = frameVectors;  // {eᵢ}
            this.reciprocal = this._computeReciprocal();  // {eⁱ}
        }

        /**
         * Compute the reciprocal frame satisfying eⁱ · eⱼ = δⁱⱼ
         */
        _computeReciprocal() {
            const dim = this.dim;

            // Build metric tensor g_ij = e_i · e_j
            const g = [];
            for (let i = 0; i < dim; i++) {
                g[i] = [];
                for (let j = 0; j < dim; j++) {
                    g[i][j] = dot(this.frame[i], this.frame[j]);
                }
            }

            // Compute inverse metric g^ij
            let gInv;
            if (dim === 2) {
                gInv = inv2x2(g);
            } else if (dim === 3) {
                gInv = inv3x3(g);
            } else {
                gInv = invertMatrix(g);
            }

            // Reciprocal frame: e^i = g^ij e_j
            const reciprocal = [];
            for (let i = 0; i < dim; i++) {
                const ei_up = new Array(this.ambientDim).fill(0);
                for (let j = 0; j < dim; j++) {
                    for (let k = 0; k < this.ambientDim; k++) {
                        ei_up[k] += gInv[i][j] * this.frame[j][k];
                    }
                }
                reciprocal.push(ei_up);
            }

            return reciprocal;
        }

        /**
         * Get the metric tensor g_ij = e_i · e_j
         */
        metric() {
            const g = [];
            for (let i = 0; i < this.dim; i++) {
                g[i] = [];
                for (let j = 0; j < this.dim; j++) {
                    g[i][j] = dot(this.frame[i], this.frame[j]);
                }
            }
            return g;
        }

        /**
         * Get the inverse metric g^ij = e^i · e^j
         */
        metricInverse() {
            const gInv = [];
            for (let i = 0; i < this.dim; i++) {
                gInv[i] = [];
                for (let j = 0; j < this.dim; j++) {
                    gInv[i][j] = dot(this.reciprocal[i], this.reciprocal[j]);
                }
            }
            return gInv;
        }

        /**
         * Lower index: convert contravariant vector to covariant
         * v_i = g_ij v^j = e_i · v
         */
        lower(v) {
            const result = [];
            for (let i = 0; i < this.dim; i++) {
                result[i] = dot(this.frame[i], v);
            }
            return result;
        }

        /**
         * Raise index: convert covariant vector to contravariant
         * v^i = g^ij v_j = e^i · v
         */
        raise(v) {
            const result = [];
            for (let i = 0; i < this.dim; i++) {
                result[i] = dot(this.reciprocal[i], v);
            }
            return result;
        }
    }

    // ============================================================================
    // ABSTRACT MANIFOLD
    // ============================================================================

    /**
     * Abstract base class for Riemannian manifolds.
     * 
     * Subclasses must implement:
     *   - frame(coords) → TangentFrame
     *   - Optional: embedding(coords) → point in ambient space
     */
    class RiemannianManifold {
        constructor(dim, ambientDim = null) {
            this.dim = dim;
            this.ambientDim = ambientDim || dim;
        }

        /**
         * Get tangent frame at coordinates.
         * @abstract
         * @param {number[]} coords - Coordinate values
         * @returns {TangentFrame}
         */
        frame(coords) {
            throw new Error('Subclass must implement frame()');
        }

        /**
         * Get metric tensor at coordinates.
         * @param {number[]} coords
         * @returns {number[][]} Metric matrix g_ij
         */
        metric(coords) {
            return this.frame(coords).metric();
        }

        /**
         * Get inverse metric at coordinates.
         * @param {number[]} coords
         * @returns {number[][]} Inverse metric g^ij
         */
        metricInverse(coords) {
            return this.frame(coords).metricInverse();
        }

        /**
         * Numerically differentiate frame vectors.
         * @param {number[]} coords
         * @param {number} h - Step size
         * @returns {number[][][]} ∂_i e_j as 3D array [i][j][component]
         */
        frameDerivatives(coords, h = 1e-6) {
            const derivatives = [];

            for (let i = 0; i < this.dim; i++) {
                derivatives[i] = [];

                // Coordinates shifted in direction i
                const coordsPlus = [...coords];
                const coordsMinus = [...coords];
                coordsPlus[i] += h;
                coordsMinus[i] -= h;

                const framePlus = this.frame(coordsPlus);
                const frameMinus = this.frame(coordsMinus);

                for (let j = 0; j < this.dim; j++) {
                    // ∂_i e_j via central difference
                    derivatives[i][j] = vecScale(
                        vecSub(framePlus.frame[j], frameMinus.frame[j]),
                        1 / (2 * h)
                    );
                }
            }

            return derivatives;
        }
    }

    // ============================================================================
    // CONNECTION BIVECTOR
    // ============================================================================

    /**
     * Computes the connection bivector ωᵢ at each coordinate direction.
     * 
     * The connection bivector encodes how the frame rotates:
     *   ωᵢ = ½ eʲ ∧ (∂ᵢeⱼ)
     * 
     * This REPLACES Christoffel symbols entirely.
     */
    class ConnectionBivector {
        /**
         * @param {RiemannianManifold} manifold
         */
        constructor(manifold) {
            this.manifold = manifold;
        }

        /**
         * Create a zero bivector of appropriate dimension.
         */
        _zeroBivector() {
            if (this.manifold.ambientDim === 3) {
                return new Bivector3D(0, 0, 0);
            } else if (this.manifold.ambientDim === 4) {
                return new Bivector4D(0, 0, 0, 0, 0, 0);
            }
            throw new Error(`Unsupported ambient dimension: ${this.manifold.ambientDim}`);
        }

        /**
         * Create bivector from wedge product of appropriate dimension.
         */
        _bivectorFromWedge(u, v) {
            if (this.manifold.ambientDim === 3) {
                return Bivector3D.fromWedge(u, v);
            } else if (this.manifold.ambientDim === 4) {
                return Bivector4D.fromWedge(u, v);
            }
            throw new Error(`Unsupported ambient dimension: ${this.manifold.ambientDim}`);
        }

        /**
         * Compute connection bivectors at given coordinates.
         * 
         * Returns Bivector3D for 2D surfaces in 3D, Bivector4D for 3D manifolds in 4D.
         * 
         * @param {number[]} coords - Point on manifold
         * @param {number} h - Step size for numerical derivatives
         * @returns {Bivector3D[]|Bivector4D[]} Array [ω₀, ω₁, ...] of connection bivectors
         */
        computeAt(coords, h = 1e-6) {
            const frame = this.manifold.frame(coords);
            const frameDerivs = this.manifold.frameDerivatives(coords, h);
            const dim = this.manifold.dim;

            const omegas = [];

            for (let i = 0; i < dim; i++) {
                // ω_i = ½ Σⱼ eʲ ∧ (∂ᵢeⱼ)
                let omega_i = this._zeroBivector();

                for (let j = 0; j < dim; j++) {
                    const ej_recip = frame.reciprocal[j];  // eʲ (reciprocal frame)
                    const d_i_ej = frameDerivs[i][j];      // ∂ᵢeⱼ

                    // eʲ ∧ (∂ᵢeⱼ)
                    const wedge_contrib = this._bivectorFromWedge(ej_recip, d_i_ej);
                    omega_i = omega_i.add(wedge_contrib.scale(0.5));
                }

                omegas.push(omega_i);
            }

            return omegas;
        }

        /**
         * Get connection along a tangent direction.
         * ω(u) = uⁱ ωᵢ
         * 
         * @param {number[]} coords - Point on manifold
         * @param {number[]} u - Tangent vector (in coordinate basis)
         * @returns {Bivector3D|Bivector4D}
         */
        along(coords, u, h = 1e-6) {
            const omegas = this.computeAt(coords, h);

            let result = this._zeroBivector();
            for (let i = 0; i < omegas.length; i++) {
                result = result.add(omegas[i].scale(u[i]));
            }
            return result;
        }

        /**
         * Connection term of ∇_u w: how the coordinate frame changes along u.
         *
         *   ∇_u w = (∂_u wʲ) eⱼ + wʲ ∇_u eⱼ
         *
         * Returns eᵏ · (wʲ ∇_u eⱼ). A coordinate frame stretches as well as
         * rotates, and a bivector can only rotate, so ω(u) × w is not enough.
         * The term comes from the metric, which also covers manifolds without
         * an embedding:
         *
         *   eₗ · ∇ᵢeⱼ = ½ (∂ᵢgₗⱼ + ∂ⱼgₗᵢ - ∂ₗgᵢⱼ)
         *
         * @param {number[]} coords - Point on manifold
         * @param {number[]} u - Direction (coordinate components)
         * @param {number[]} w - Vector (coordinate components)
         * @param {number} h - Step size for numerical derivatives
         * @returns {number[]} Coordinate components
         */
        frameChange(coords, u, w, h = 1e-5) {
            const dim = coords.length;

            // dg[l][i][j] = ∂ₗ gᵢⱼ
            const dg = coords.map((_, l) => {
                const plus = [...coords];
                const minus = [...coords];
                plus[l] += h;
                minus[l] -= h;
                const gPlus = this.manifold.metric(plus);
                const gMinus = this.manifold.metric(minus);
                return gPlus.map((row, i) => row.map((g, j) => (g - gMinus[i][j]) / (2 * h)));
            });

            const lowered = new Array(dim).fill(0);
            for (let l = 0; l < dim; l++) {
                for (let i = 0; i < dim; i++) {
                    for (let j = 0; j < dim; j++) {
                        lowered[l] += 0.5 * (dg[i][l][j] + dg[j][l][i] - dg[l][i][j]) * u[i] * w[j];
                    }
                }
            }
            return matVecMul(this.manifold.metricInverse(coords), lowered);
        }
    }

    // ============================================================================
    // CURVATURE 2-FORM
    // ============================================================================

    /**
     * Computes the curvature 2-form via Cartan structure equation:
     *   Ω = dω + ω ∧ ω
     * 
     * This REPLACES the Riemann tensor entirely.
     */
    class Curvature2Form {
        /**
         * @param {RiemannianManifold} manifold
         */
        constructor(manifold) {
            this.manifold = manifold;
            this.connection = new ConnectionBivector(manifold);
        }

        /**
         * Curvature operators from the Cartan structure equation, F = dA + A ∧ A.
         * 
         * Aᵢ is the connection as a matrix on coordinate components,
         * Aᵢ w = eᵏ · (wʲ ∇ᵢeⱼ), so
         * 
         *   [∇ᵢ, ∇ⱼ] w = F[i][j] w,   F[i][j] = ∂ᵢAⱼ - ∂ⱼAᵢ + AᵢAⱼ - AⱼAᵢ
         * 
         * @param {number[]} coords
         * @param {number} h - Step size for numerical derivatives
         * @returns {number[][][][]} F[i][j][k][m]: component k of F[i][j] e_m
         * @private
         */
        _curvatureOperators(coords, h) {
            const axes = coords.map((_, i) => coords.map((_, j) => (i === j ? 1 : 0)));

            // A(c)[i][m][k]: component k of ∇ᵢe_m
            const A = c => axes.map(ei => axes.map(em => this.connection.frameChange(c, ei, em, h)));
            const here = A(coords);
            const dA = axes.map(ei => {
                const plus = A(coords.map((c, k) => c + h * ei[k]));
                const minus = A(coords.map((c, k) => c - h * ei[k]));
                return plus.map((Aj, j) => Aj.map((col, m) =>
                    col.map((a, k) => (a - minus[j][m][k]) / (2 * h))));
            });

            // Component k of Aᵢ Aⱼ e_m
            const product = (i, j, k, m) =>
                here[j][m].reduce((sum, a, l) => sum + here[i][l][k] * a, 0);

            return axes.map((_, i) => axes.map((_, j) => axes.map((_, k) => axes.map((_, m) =>
                dA[i][j][m][k] - dA[j][i][m][k] + product(i, j, k, m) - product(j, i, k, m)))));
        }

        /**
         * Compute the curvature 2-form Ω = dω + ω ∧ ω as tangent bivectors.
         * 
         * Ω_ij is defined by [∇ᵢ, ∇ⱼ] w = Ω_ij × w with B × w = ½(Bw - wB), so
         * Ω₁₂ = K e₁ ∧ e₂ on a surface. `commutatorWithVector` of the bivector
         * classes has the opposite sign to this product.
         * 
         * @param {number[]} coords
         * @param {number} h - Step size for numerical derivatives
         * @returns {Bivector3D[][]|Bivector4D[][]} Matrix of curvature bivectors
         */
        compute(coords, h = 1e-4) {
            const { frame } = this.manifold.frame(coords);
            const gInv = this.manifold.metricInverse(coords);

            return this._curvatureOperators(coords, h).map(row => row.map(F => {
                // Ω = ½ Ωᵏˡ e_k ∧ e_l with Ωᵏˡ = Fᵏ_m gᵐˡ
                let Omega = this.connection._zeroBivector();
                for (let k = 0; k < frame.length; k++) {
                    for (let l = k + 1; l < frame.length; l++) {
                        Omega = Omega.add(this.connection
                            ._bivectorFromWedge(frame[k], frame[l])
                            .scale(dot(F[k], gInv[l])));
                    }
                }
                return Omega;
            }));
        }

        /**
         * Compute Gaussian curvature K via sectional curvature.
         * 
         * K = Ω(e₁, e₂) · (e₁ ∧ e₂) / |e₁ ∧ e₂|²
         * 
         * @param {number[]} coords
         * @returns {number} Gaussian curvature
         */
        gaussianCurvature(coords, h = 1e-5) {
            // Use appropriate method based on manifold type
            if (this.manifold.ambientDim === 3) {
                // 2D surface in 3D: use shape operator
                return this.gaussianCurvatureViaShapeOperator(coords, h);
            } else {
                // 2D manifold in 2D: use metric-based method
                return this.gaussianCurvatureViaMetric(coords, h);
            }
        }

        /**
         * Compute Gaussian curvature K via metric tensor derivatives.
         * 
         * For 2D manifolds not embedded in 3D, use the formula:
         * K = -1/(2√g) [∂₁(√g Γ²₁₂/g₂₂) - ∂₂(√g Γ¹₁₂/g₁₁) + ...]
         * 
         * Simplified for orthogonal metrics: K = -(1/2√g)[∂₁₁g₂₂ + ∂₂₂g₁₁ - ...]/(2g)
         * 
         * @param {number[]} coords
         * @returns {number}
         */
        gaussianCurvatureViaMetric(coords, h = 1e-5) {
            // Compute metric
            const g = this.manifold.metric(coords);
            const g11 = g[0][0], g22 = g[1][1], g12 = g[0][1];
            const detG = g11 * g22 - g12 * g12;

            if (abs(detG) < EPSILON) return 0;

            // For conformal metric g = λ²I: K = -Δ(ln λ) / λ²
            // where Δ is the Euclidean Laplacian

            // Check if metric is conformal (g11 ≈ g22, g12 ≈ 0)
            const isConformal = abs(g11 - g22) < EPSILON && abs(g12) < EPSILON;

            if (isConformal) {
                // λ² = g11
                const lambda2 = g11;

                // Compute λ at surrounding points
                const g_xp = this.manifold.metric([coords[0] + h, coords[1]])[0][0];
                const g_xm = this.manifold.metric([coords[0] - h, coords[1]])[0][0];
                const g_yp = this.manifold.metric([coords[0], coords[1] + h])[0][0];
                const g_ym = this.manifold.metric([coords[0], coords[1] - h])[0][0];

                // ln(λ) = 0.5 * ln(g11)
                const lnLambda = 0.5 * Math.log(lambda2);
                const lnLambda_xp = 0.5 * Math.log(g_xp);
                const lnLambda_xm = 0.5 * Math.log(g_xm);
                const lnLambda_yp = 0.5 * Math.log(g_yp);
                const lnLambda_ym = 0.5 * Math.log(g_ym);

                // Laplacian Δ(ln λ) = ∂²(ln λ)/∂x² + ∂²(ln λ)/∂y²
                const d2_lnLambda_x = (lnLambda_xp - 2 * lnLambda + lnLambda_xm) / (h * h);
                const d2_lnLambda_y = (lnLambda_yp - 2 * lnLambda + lnLambda_ym) / (h * h);
                const laplacian = d2_lnLambda_x + d2_lnLambda_y;

                // K = -Δ(ln λ) / λ²
                return -laplacian / lambda2;
            }

            // For general orthogonal metrics, use Brioschi formula
            const g_0p = this.manifold.metric([coords[0] + h, coords[1]]);
            const g_0m = this.manifold.metric([coords[0] - h, coords[1]]);
            const g_1p = this.manifold.metric([coords[0], coords[1] + h]);
            const g_1m = this.manifold.metric([coords[0], coords[1] - h]);

            // First derivatives
            const d1_g11 = (g_0p[0][0] - g_0m[0][0]) / (2 * h);
            const d1_g22 = (g_0p[1][1] - g_0m[1][1]) / (2 * h);
            const d2_g11 = (g_1p[0][0] - g_1m[0][0]) / (2 * h);
            const d2_g22 = (g_1p[1][1] - g_1m[1][1]) / (2 * h);

            // Second derivatives
            const d11_g22 = (g_0p[1][1] - 2 * g22 + g_0m[1][1]) / (h * h);
            const d22_g11 = (g_1p[0][0] - 2 * g11 + g_1m[0][0]) / (h * h);

            // Brioschi formula for orthogonal metrics
            const sqrtG = sqrt(detG);
            const K = -(1 / (2 * sqrtG)) * (
                (d11_g22 - d1_g11 * d1_g22 / (2 * g11) - d1_g22 * d1_g22 / (2 * g22)) / sqrtG +
                (d22_g11 - d2_g11 * d2_g22 / (2 * g22) - d2_g11 * d2_g11 / (2 * g11)) / sqrtG
            );

            return K;
        }

        /**
         * Compute Gaussian curvature K via shape operator (Weingarten map).
         * 
         * For a 2D surface in 3D, compute K = det(S) where S is the shape operator:
         * S(v) = -∇_v n  (how the normal changes in direction v)
         * 
         * This is the most reliable method for embedded surfaces.
         * 
         * @param {number[]} coords
         * @returns {number} Gaussian curvature
         */
        gaussianCurvatureViaShapeOperator(coords, h = 1e-5) {
            if (this.manifold.dim !== 2 || this.manifold.ambientDim !== 3) {
                throw new Error('Shape operator method requires 2D surface in 3D');
            }

            // Helper: compute unit normal at a point
            const computeNormal = (c) => {
                const f = this.manifold.frame(c);
                const e1 = f.frame[0];
                const e2 = f.frame[1];
                const cross = cross3(e1, e2);
                const n = norm(cross);
                return n > EPSILON ? vecScale(cross, 1 / n) : [0, 0, 1];
            };

            // Normal at this point
            const n0 = computeNormal(coords);
            const frame = this.manifold.frame(coords);
            const e1up = frame.reciprocal[0];
            const e2up = frame.reciprocal[1];

            // Compute dn/dtheta and dn/dphi
            const c0_plus = [coords[0] + h, coords[1]];
            const c0_minus = [coords[0] - h, coords[1]];
            const c1_plus = [coords[0], coords[1] + h];
            const c1_minus = [coords[0], coords[1] - h];

            const dn_d0 = vecScale(vecSub(computeNormal(c0_plus), computeNormal(c0_minus)), 1 / (2 * h));
            const dn_d1 = vecScale(vecSub(computeNormal(c1_plus), computeNormal(c1_minus)), 1 / (2 * h));

            // Shape operator components: S^j_i = -(dn/dx^i) · e^j
            const S = [
                [-dot(dn_d0, e1up), -dot(dn_d0, e2up)],
                [-dot(dn_d1, e1up), -dot(dn_d1, e2up)]
            ];

            // Gaussian curvature K = det(S)
            return S[0][0] * S[1][1] - S[0][1] * S[1][0];
        }

        /**
         * Compute Gaussian curvature via the Cartan curvature 2-form.
         * 
         * K = e₁ · (Ω₁₂ × e₂) / |e₁ ∧ e₂|²
         * 
         * Works from the metric alone, so it needs no embedding.
         * 
         * @param {number[]} coords
         * @returns {number}
         */
        gaussianCurvatureViaCartan(coords, h = 1e-4) {
            if (this.manifold.dim !== 2) {
                throw new Error('Gaussian curvature only defined for 2D');
            }

            const F12 = this._curvatureOperators(coords, h)[0][1];
            const g = this.manifold.metric(coords);
            return (g[0][0] * F12[0][1] + g[0][1] * F12[1][1]) / det2x2(g);
        }

        /**
         * Compute scalar curvature R.
         * 
         * For 2D: R = 2K (twice Gaussian curvature)
         * Otherwise: R = gʲᵐ eⁱ · ([∇ᵢ, ∇ⱼ] e_m)
         * 
         * @param {number[]} coords
         * @returns {number}
         */
        scalarCurvature(coords, h) {
            if (this.manifold.dim === 2) {
                return 2 * this.gaussianCurvature(coords, h);
            }
            const F = this._curvatureOperators(coords, h || 1e-4);
            const gInv = this.manifold.metricInverse(coords);
            return F.reduce((sum, Fi, i) => sum + Fi.reduce((s, Fij, j) => s + dot(gInv[j], Fij[i]), 0), 0);
        }
    }

    // ============================================================================
    // GA COVARIANT DERIVATIVE
    // ============================================================================

    /**
     * Covariant derivative of scalar and vector fields:
     *   ∇_u w = (∂_u wʲ) eⱼ + wʲ ∇_u eⱼ
     */
    class GACovariantDerivative {
        /**
         * @param {RiemannianManifold} manifold
         */
        constructor(manifold) {
            this.manifold = manifold;
            this.connection = new ConnectionBivector(manifold);
        }

        /**
         * Covariant derivative of a scalar field.
         * ∇f = gradient (no connection needed)
         * 
         * @param {Function} f - Scalar field f(coords) → number
         * @param {number[]} coords
         * @param {number[]} u - Direction vector
         * @param {number} h
         * @returns {number} Directional derivative
         */
        scalarDerivative(f, coords, u, h = 1e-6) {
            // ∂_u f = uⁱ ∂_i f
            let result = 0;
            for (let i = 0; i < coords.length; i++) {
                const coordsPlus = [...coords];
                const coordsMinus = [...coords];
                coordsPlus[i] += h;
                coordsMinus[i] -= h;

                const df_di = (f(coordsPlus) - f(coordsMinus)) / (2 * h);
                result += u[i] * df_di;
            }
            return result;
        }

        /**
         * Covariant derivative of a vector field.
         * ∇_u V = (∂_u Vʲ) eⱼ + Vʲ ∇_u eⱼ
         * 
         * @param {Function} V - Vector field V(coords) → number[] (in coordinate basis)
         * @param {number[]} coords
         * @param {number[]} u - Direction
         * @param {number} h
         * @returns {number[]} Covariant derivative (coordinate components)
         */
        vectorDerivative(V, coords, u, h = 1e-6) {
            const dim = coords.length;

            // Component derivative: ∂_u V = uⁱ ∂_i V
            const partialV = new Array(dim).fill(0);
            for (let i = 0; i < dim; i++) {
                const coordsPlus = [...coords];
                const coordsMinus = [...coords];
                coordsPlus[i] += h;
                coordsMinus[i] -= h;

                const Vplus = V(coordsPlus);
                const Vminus = V(coordsMinus);

                for (let j = 0; j < dim; j++) {
                    partialV[j] += u[i] * (Vplus[j] - Vminus[j]) / (2 * h);
                }
            }

            return vecAdd(partialV, this.connection.frameChange(coords, u, V(coords)));
        }

        /**
         * Connection term of ∇_v v, that is vʲ ∇_v eⱼ. Along a geodesic
         * it equals -v̇.
         * 
         * @param {number[]} coords - Current position
         * @param {number[]} v - Velocity (coordinate components)
         * @param {number} h
         * @returns {number[]} Coordinate components
         */
        selfDerivative(coords, v, h = 1e-5) {
            return this.connection.frameChange(coords, v, v, h);
        }
    }

    // ============================================================================
    // CONCRETE MANIFOLDS
    // ============================================================================

    /**
     * 2-Sphere with radius R.
     * 
     * Coordinates: (θ, φ) where θ ∈ [0, π], φ ∈ [0, 2π)
     * Embedding: (R sin θ cos φ, R sin θ sin φ, R cos θ)
     * Metric: ds² = R²(dθ² + sin²θ dφ²)
     * Gaussian curvature: K = 1/R² (constant)
     */
    class Sphere2D extends RiemannianManifold {
        constructor(R = 1.0) {
            super(2, 3);  // 2D surface in 3D
            this.R = R;
        }

        /**
         * Embedding map: (θ, φ) → (x, y, z)
         */
        embedding(coords) {
            const [theta, phi] = coords;
            const R = this.R;
            return [
                R * sin(theta) * cos(phi),
                R * sin(theta) * sin(phi),
                R * cos(theta)
            ];
        }

        /**
         * Tangent frame at (θ, φ).
         * e_θ = ∂r/∂θ, e_φ = ∂r/∂φ
         */
        frame(coords) {
            const [theta, phi] = coords;
            const R = this.R;

            // Avoid singularities at poles
            const sinTheta = abs(sin(theta)) > EPSILON ? sin(theta) : EPSILON;

            // e_θ = R(cos θ cos φ, cos θ sin φ, -sin θ)
            const e_theta = [
                R * cos(theta) * cos(phi),
                R * cos(theta) * sin(phi),
                -R * sin(theta)
            ];

            // e_φ = R(-sin θ sin φ, sin θ cos φ, 0)
            const e_phi = [
                -R * sinTheta * sin(phi),
                R * sinTheta * cos(phi),
                0
            ];

            return new TangentFrame([e_theta, e_phi], 3);
        }

        /**
         * Theoretical Gaussian curvature: K = 1/R²
         */
        theoreticalCurvature() {
            return 1 / (this.R * this.R);
        }
    }

    /**
     * Torus with major radius R and minor radius r.
     * 
     * Coordinates: (θ, φ) where θ, φ ∈ [0, 2π)
     * θ = angle around the tube
     * φ = angle around the central axis
     * 
     * Embedding: ((R + r cos θ) cos φ, (R + r cos θ) sin φ, r sin θ)
     * Gaussian curvature: K = cos θ / (r(R + r cos θ))
     */
    class Torus2D extends RiemannianManifold {
        constructor(R = 2.0, r = 1.0) {
            super(2, 3);
            this.R = R;  // Major radius
            this.r = r;  // Minor radius
        }

        embedding(coords) {
            const [theta, phi] = coords;
            const { R, r } = this;
            const rho = R + r * cos(theta);
            return [
                rho * cos(phi),
                rho * sin(phi),
                r * sin(theta)
            ];
        }

        frame(coords) {
            const [theta, phi] = coords;
            const { R, r } = this;
            const rho = R + r * cos(theta);

            // e_θ = ∂r/∂θ = (-r sin θ cos φ, -r sin θ sin φ, r cos θ)
            const e_theta = [
                -r * sin(theta) * cos(phi),
                -r * sin(theta) * sin(phi),
                r * cos(theta)
            ];

            // e_φ = ∂r/∂φ = (-(R + r cos θ) sin φ, (R + r cos θ) cos φ, 0)
            const e_phi = [
                -rho * sin(phi),
                rho * cos(phi),
                0
            ];

            return new TangentFrame([e_theta, e_phi], 3);
        }

        theoreticalCurvature(coords) {
            const [theta] = coords;
            const { R, r } = this;
            return cos(theta) / (r * (R + r * cos(theta)));
        }
    }

    /**
     * Hyperbolic half-plane (Poincaré model).
     * 
     * Coordinates: (x, y) where y > 0
     * Metric: ds² = (dx² + dy²) / y²
     * Gaussian curvature: K = -1 (constant)
     */
    class HyperbolicPlane extends RiemannianManifold {
        constructor() {
            super(2, 2);
        }

        frame(coords) {
            const [x, y] = coords;
            const yVal = abs(y) > EPSILON ? y : EPSILON;

            // For metric ds² = (dx² + dy²)/y², the frame vectors should give g_ij = δ_ij/y²
            // This means |e_x| = |e_y| = 1/y
            // Frame: e_x = (1/y)∂_x, e_y = (1/y)∂_y
            // In coordinate representation: e_x = [1/y, 0], e_y = [0, 1/y]
            const e_x = [1 / yVal, 0];
            const e_y = [0, 1 / yVal];

            return new TangentFrame([e_x, e_y], 2);
        }

        /**
         * Override metric for standard Poincaré form: g = (1/y²)I
         */
        metric(coords) {
            const [x, y] = coords;
            const yVal = abs(y) > EPSILON ? y : EPSILON;
            const g = 1 / (yVal * yVal);
            return [[g, 0], [0, g]];
        }

        /**
         * For conformal metric g = (1/y²)I, K = -y² Δ(ln(1/y)) = -y² * (1/y²) = -1
         */
        theoreticalCurvature() {
            return -1;
        }
    }

    // ============================================================================
    // 3D MANIFOLD CLASSES
    // ============================================================================

    /**
     * 3-Sphere (S³) embedded in R⁴.
     * 
     * Coordinates: (χ, θ, φ) where χ, θ ∈ [0, π], φ ∈ [0, 2π)
     * 
     * Embedding:
     *   x = R sin(χ) sin(θ) cos(φ)
     *   y = R sin(χ) sin(θ) sin(φ)
     *   z = R sin(χ) cos(θ)
     *   w = R cos(χ)
     * 
     * Metric: ds² = R²(dχ² + sin²χ (dθ² + sin²θ dφ²))
     * 
     * Curvature: Constant sectional curvature K = 1/R²
     *            Ricci = 2/R² · g, Scalar R = 6/R²
     */
    class Sphere3D extends RiemannianManifold {
        constructor(R = 1.0) {
            super(3, 4);  // 3D manifold in 4D ambient space
            this.R = R;
        }

        /**
         * Embedding map: (χ, θ, φ) → (x, y, z, w)
         */
        embedding(coords) {
            const [chi, theta, phi] = coords;
            const R = this.R;
            const sinChi = sin(chi);
            const cosChi = cos(chi);
            const sinTheta = sin(theta);
            const cosTheta = cos(theta);

            return [
                R * sinChi * sinTheta * cos(phi),  // x
                R * sinChi * sinTheta * sin(phi),  // y
                R * sinChi * cosTheta,             // z
                R * cosChi                         // w
            ];
        }

        /**
         * Tangent frame at (χ, θ, φ).
         * e_χ = ∂r/∂χ, e_θ = ∂r/∂θ, e_φ = ∂r/∂φ
         */
        frame(coords) {
            const [chi, theta, phi] = coords;
            const R = this.R;

            // Regularize for numerical stability
            const sinChi = abs(sin(chi)) > EPSILON ? sin(chi) : EPSILON;
            const cosChi = cos(chi);
            const sinTheta = abs(sin(theta)) > EPSILON ? sin(theta) : EPSILON;
            const cosTheta = cos(theta);
            const cosPhi = cos(phi);
            const sinPhi = sin(phi);

            // e_χ = ∂/∂χ [R sin(χ) sin(θ) cos(φ), R sin(χ) sin(θ) sin(φ), R sin(χ) cos(θ), R cos(χ)]
            const e_chi = [
                R * cosChi * sinTheta * cosPhi,
                R * cosChi * sinTheta * sinPhi,
                R * cosChi * cosTheta,
                -R * sinChi
            ];

            // e_θ = ∂/∂θ
            const e_theta = [
                R * sinChi * cosTheta * cosPhi,
                R * sinChi * cosTheta * sinPhi,
                -R * sinChi * sinTheta,
                0
            ];

            // e_φ = ∂/∂φ
            const e_phi = [
                -R * sinChi * sinTheta * sinPhi,
                R * sinChi * sinTheta * cosPhi,
                0,
                0
            ];

            return new TangentFrame([e_chi, e_theta, e_phi], 4);
        }

        /**
         * Theoretical sectional curvature: K = 1/R²
         */
        theoreticalCurvature() {
            return 1 / (this.R * this.R);
        }

        /**
         * Theoretical scalar curvature: R = 6K = 6/R²
         */
        theoreticalScalarCurvature() {
            return 6 / (this.R * this.R);
        }
    }

    /**
     * 3-Torus (T³) - product of three circles S¹ × S¹ × S¹.
     * 
     * Coordinates: (θ₁, θ₂, θ₃) ∈ [0, 2π)³
     * 
     * Embedding in R⁴ using Clifford torus style:
     *   x = r₁ cos(θ₁)
     *   y = r₁ sin(θ₁)
     *   z = r₂ cos(θ₂)
     *   w = r₂ sin(θ₂) + r₃ f(θ₃)  (or flat representation)
     * 
     * For flat T³, we use a diagonal metric: ds² = r₁²dθ₁² + r₂²dθ₂² + r₃²dθ₃²
     * 
     * Curvature: K = 0 (flat)
     */
    class Torus3D extends RiemannianManifold {
        constructor(r1 = 1.0, r2 = 1.0, r3 = 1.0) {
            super(3, 4);  // 3D manifold in 4D ambient space
            this.r1 = r1;
            this.r2 = r2;
            this.r3 = r3;
        }

        /**
         * Embedding map: (θ₁, θ₂, θ₃) → R⁴
         * 
         * We use a Clifford-style embedding where T³ lives on a "hypertorus".
         */
        embedding(coords) {
            const [t1, t2, t3] = coords;
            const { r1, r2, r3 } = this;

            // Clifford-style: embed as product of circles in orthogonal planes
            // Combined embedding that spans 4D
            return [
                r1 * cos(t1),
                r1 * sin(t1),
                r2 * cos(t2) + r3 * cos(t3) * 0.1,  // Slight coupling for non-degeneracy
                r2 * sin(t2) + r3 * sin(t3) * 0.1
            ];
        }

        /**
         * Tangent frame at (θ₁, θ₂, θ₃).
         * 
         * For a flat torus, the frame vectors are simply circle tangents.
         */
        frame(coords) {
            const [t1, t2, t3] = coords;
            const { r1, r2, r3 } = this;

            // e_1 = ∂/∂θ₁
            const e_1 = [
                -r1 * sin(t1),
                r1 * cos(t1),
                0,
                0
            ];

            // e_2 = ∂/∂θ₂
            const e_2 = [
                0,
                0,
                -r2 * sin(t2),
                r2 * cos(t2)
            ];

            // e_3 = ∂/∂θ₃ (coupled term)
            const e_3 = [
                0,
                0,
                -r3 * sin(t3) * 0.1,
                r3 * cos(t3) * 0.1
            ];

            return new TangentFrame([e_1, e_2, e_3], 4);
        }

        /**
         * Theoretical curvature: K = 0 (flat)
         */
        theoreticalCurvature() {
            return 0;
        }
    }

    /**
     * Hyperbolic 3-space (H³) in upper half-space model.
     * 
     * Coordinates: (x, y, z) where z > 0
     * 
     * Metric: ds² = (dx² + dy² + dz²) / z²
     * 
     * Curvature: Constant negative sectional curvature K = -1
     *            Scalar curvature R = -6
     */
    class HyperbolicSpace3D extends RiemannianManifold {
        constructor() {
            super(3, 3);  // 3D manifold in 3D coordinates (no embedding)
        }

        /**
         * For the upper half-space model, coordinates ARE positions.
         */
        embedding(coords) {
            return coords.slice();
        }

        /**
         * Tangent frame for conformal metric g = (1/z²) I.
         * 
         * The natural frame is orthonormal w.r.t. the hyperbolic metric:
         * e_i = z · ê_i where ê_i are standard basis vectors.
         */
        frame(coords) {
            const [x, y, z] = coords;
            const zSafe = abs(z) > EPSILON ? z : EPSILON;

            // For the conformal metric g = (1/z²)δᵢⱼ,
            // the coordinate basis has |e_i|² = 1/z²
            // Using scaled frame: e_i = (1/z) ê_i gives |e_i|² = 1
            // But for connection computation, use coordinate frame:
            const e_x = [1, 0, 0];
            const e_y = [0, 1, 0];
            const e_z = [0, 0, 1];

            // Create frame with conformal scaling built into metric
            const frame = new TangentFrame([e_x, e_y, e_z], 3);

            // Override metric computation for conformal factor
            const zInv2 = 1 / (zSafe * zSafe);
            frame.metric = () => [
                [zInv2, 0, 0],
                [0, zInv2, 0],
                [0, 0, zInv2]
            ];
            frame.metricInverse = () => [
                [zSafe * zSafe, 0, 0],
                [0, zSafe * zSafe, 0],
                [0, 0, zSafe * zSafe]
            ];

            // Recompute reciprocal with conformal metric
            frame.reciprocal = [
                vecScale(e_x, zSafe * zSafe),
                vecScale(e_y, zSafe * zSafe),
                vecScale(e_z, zSafe * zSafe)
            ];

            return frame;
        }

        /**
         * Theoretical sectional curvature: K = -1
         */
        theoreticalCurvature() {
            return -1;
        }

        /**
         * Theoretical scalar curvature: R = 6K = -6
         */
        theoreticalScalarCurvature() {
            return -6;
        }
    }

    // ============================================================================
    // EXPORTS
    // ============================================================================

    const RiemannianGA = {
        // Bivector classes
        Bivector2D,
        Bivector3D,
        Bivector4D,

        // Frame and manifold
        TangentFrame,
        RiemannianManifold,

        // Connection and curvature (replace Christoffel/Riemann)
        ConnectionBivector,
        Curvature2Form,

        // Covariant derivative
        GACovariantDerivative,

        // 2D Manifolds
        Sphere2D,
        Torus2D,
        HyperbolicPlane,

        // 3D Manifolds (NEW)
        Sphere3D,
        Torus3D,
        HyperbolicSpace3D,

        // Utilities
        EPSILON,
        dot,
        cross3,
        norm,
        normalize,
        vecAdd,
        vecSub,
        vecScale,
        invertMatrix
    };

    // Export for different module systems
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = RiemannianGA;
    }
    if (typeof global !== 'undefined') {
        global.RiemannianGA = RiemannianGA;
    }
    if (typeof window !== 'undefined') {
        window.RiemannianGA = RiemannianGA;
    }

})(typeof globalThis !== 'undefined' ? globalThis : this);
