/**
 * Contact Hamiltonian Module
 * 
 * Contact Hamiltonian dynamics for dissipative systems.
 * Extracted from index.js for modular organization.
 * 
 * @module contact/hamiltonian
 * @license MIT
 */

(function (global) {
    'use strict';

    const { sqrt, exp, log } = Math;

    // ============================================================================
    // CONTACT HAMILTONIAN DYNAMICS
    // ============================================================================

    /**
     * ContactHamiltonian: Dynamics on contact manifolds
     * 
     * Given H: M → ℝ, the contact Hamiltonian vector field X_H satisfies:
     *   ι_{X_H} α = -H
     *   ι_{X_H} dα = dH - (RH)α
     * 
     * where R is the Reeb field
     */
    class ContactHamiltonian {
        /**
         * @param {ContactManifold} manifold
         * @param {Function} H - Hamiltonian function H(coords) → number
         * @param {Function} [dH] - Gradient of H as {coord: partial_H}
         */
        constructor(manifold, H, dH = null) {
            this.manifold = manifold;
            this.H = H;
            this._dH = dH;
        }

        /**
         * Evaluate Hamiltonian at a point
         */
        evaluate(pt) {
            return this.H(pt.coords);
        }

        /**
         * Numerical gradient of H
         */
        gradient(pt, h = 1e-7) {
            if (this._dH) {
                return this._dH(pt.coords);
            }

            const grad = {};
            const coords = pt.coords;
            for (const c of this.manifold._allCoords) {
                const original = coords[c];
                // Perturb via an immutable spread rather than mutating and
                // restoring coords in place: H may retain a reference to the
                // object it is passed, so handing it a fresh copy avoids
                // corrupting the caller's point mid-differentiation.
                const plus = this.H({ ...coords, [c]: original + h });
                const minus = this.H({ ...coords, [c]: original - h });
                grad[c] = (plus - minus) / (2 * h);
            }
            return grad;
        }

        /**
         * Reeb component: RH = ∂H/∂u
         */
        reebComponent(pt) {
            const grad = this.gradient(pt);
            return grad[this.manifold.fiberCoord];
        }

        /**
         * Contact Hamiltonian vector field X_H
         * 
         * For canonical α = du - p_a dx^a:
         *   ẋ^a = ∂H/∂p_a
         *   ṗ_a = -∂H/∂x^a - p_a · ∂H/∂u
         *   u̇ = p_a · ∂H/∂p_a - H
         */
        vectorField(pt) {
            const grad = this.gradient(pt);
            const RH = grad[this.manifold.fiberCoord];
            const Hval = this.H(pt.coords);

            const X = {};
            const n = this.manifold.n;

            // ẋ^a = ∂H/∂p_a
            for (let i = 0; i < n; i++) {
                const pCoord = this.manifold.momentaCoords[i];
                const xCoord = this.manifold.baseCoords[i];
                X[xCoord] = grad[pCoord];
            }

            // ṗ_a = -∂H/∂x^a - p_a · RH
            for (let i = 0; i < n; i++) {
                const pCoord = this.manifold.momentaCoords[i];
                const xCoord = this.manifold.baseCoords[i];
                const p = pt.get(pCoord);
                X[pCoord] = -grad[xCoord] - p * RH;
            }

            // u̇ = p · ∂_p H - H
            let pDotDpH = 0;
            for (let i = 0; i < n; i++) {
                const pCoord = this.manifold.momentaCoords[i];
                pDotDpH += pt.get(pCoord) * grad[pCoord];
            }
            X[this.manifold.fiberCoord] = pDotDpH - Hval;

            return X;
        }

        /**
         * Flow the point under contact Hamiltonian dynamics
         * @param {ContactPoint} pt - Initial point
         * @param {number} dt - Time step
         * @param {number} steps - Number of steps
         */
        flow(pt, dt, steps = 1) {
            let current = pt.clone();
            const trajectory = [current.clone()];

            for (let i = 0; i < steps; i++) {
                // RK4 integration
                const k1 = this.vectorField(current);

                const pt2 = current.add(k1, dt / 2);
                const k2 = this.vectorField(pt2);

                const pt3 = current.add(k2, dt / 2);
                const k3 = this.vectorField(pt3);

                const pt4 = current.add(k3, dt);
                const k4 = this.vectorField(pt4);

                // Combined step
                const combined = {};
                for (const c of this.manifold.allCoords) {
                    combined[c] = (k1[c] + 2 * k2[c] + 2 * k3[c] + k4[c]) / 6;
                }

                current = current.add(combined, dt);
                trajectory.push(current.clone());
            }

            return trajectory;
        }

        /**
         * Check if Hamiltonian is preserved (contact case: H changes along Reeb)
         */
        hamiltonianEvolution(trajectory) {
            return trajectory.map(pt => this.evaluate(pt));
        }
    }

    // ============================================================================
    // EXTENDED THERMODYNAMIC HAMILTONIAN
    // ============================================================================

    /**
     * ThermodynamicHamiltonian: Contact Hamiltonian for extended thermodynamics
     * 
     * Combines kinetic, potential, and thermodynamic terms
     */
    class ThermodynamicHamiltonian extends ContactHamiltonian {
        /**
         * @param {ContactManifold} manifold - Grand or Holographic manifold
         * @param {Object} params - Physical parameters
         */
        constructor(manifold, params = {}) {
            // Default parameters
            const {
                mass = 1,
                potential = () => 0,
                thermalCoupling = 1,
                scalingDimension = 0
            } = params;

            // Build Hamiltonian function
            const H = coords => {
                let result = 0;

                // Kinetic term: ½m|k|² = ½m(k₁² + k₂² + k₃²)
                if ('k1' in coords) {
                    const k1 = coords.k1 || 0;
                    const k2 = coords.k2 || 0;
                    const k3 = coords.k3 || 0;
                    result += 0.5 * mass * (k1 * k1 + k2 * k2 + k3 * k3);
                }

                // Frequency-time coupling: ω
                if ('omega' in coords) {
                    result -= coords.omega;  // -ω for E = ℏω
                }

                // Dilatation term: Δ·ℓ contribution
                if ('Delta' in coords && 'ell' in coords) {
                    result += scalingDimension * coords.Delta;
                }

                // Thermal term: T·S coupling
                if ('T' in coords && 'S' in coords) {
                    result -= thermalCoupling * coords.T * coords.S;
                }

                // External potential
                result += potential(coords);

                return result;
            };

            super(manifold, H);
            this.params = params;
        }

        /**
         * Create dispersion relation Hamiltonian
         * H = ω - c|k| (massless) or H = ω - √(c²|k|² + m²c⁴) (massive)
         */
        static dispersionRelation(manifold, c = 1, mass = 0) {
            const H = coords => {
                const k1 = coords.k1 || 0;
                const k2 = coords.k2 || 0;
                const k3 = coords.k3 || 0;
                const omega = coords.omega || 0;
                const kSq = k1 * k1 + k2 * k2 + k3 * k3;

                if (mass === 0) {
                    return omega - c * sqrt(kSq);
                } else {
                    return omega - sqrt(c * c * kSq + mass * mass * c * c * c * c);
                }
            };

            return new ContactHamiltonian(manifold, H);
        }

        /**
         * Create thermodynamic equation of state Hamiltonian
         * For ideal gas: PV = NkT → H involves (T, S, ℓ)
         */
        static equationOfState(manifold, type = 'ideal') {
            const H = coords => {
                const T = coords.T || 0;
                const S = coords.S || 0;
                const ell = coords.ell || 0;
                const lambda = exp(ell);

                if (type === 'ideal') {
                    // F = U - TS, with U ∝ T and V ∝ λ³
                    return 1.5 * T - T * S + T * log(lambda * lambda * lambda);
                } else if (type === 'van_der_waals') {
                    // Van der Waals with constants a, b
                    const a = 1, b = 0.1;
                    const V = lambda * lambda * lambda;
                    return T / (V - b) - a / (V * V) - T * S;
                }
                return 0;
            };

            return new ContactHamiltonian(manifold, H);
        }
    }

    // ============================================================================
    // EXPORTS
    // ============================================================================

    const Hamiltonian = {
        ContactHamiltonian,
        ThermodynamicHamiltonian
    };

    // Export for different module systems
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = Hamiltonian;
    } else if (typeof define === 'function' && define.amd) {
        define([], () => Hamiltonian);
    } else {
        global.ContactHamiltonian = Hamiltonian;
    }

})(typeof window !== 'undefined' ? window : global);
