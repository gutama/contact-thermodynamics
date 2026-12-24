/**
 * Spacetime Metric
 *
 * Covariant and contravariant spacetime metrics, and the relativistic mass-shell
 * Hamiltonian built on them. Extracted from index.js.
 *
 * @module physics/spacetime-metric
 * @license MIT
 */

(function (global) {
    'use strict';

    // Gated on module.exports, not `typeof require`, which AMD loaders also define.
    let mat4Inv;
    if (typeof module !== 'undefined' && module.exports) {
        ({ mat4Inv } = require('../algebra/matrix4.js'));
    } else {
        ({ mat4Inv } = global.Matrix4);
    }

    const { sin, exp } = Math;

    /**
     * SpacetimeMetric: Encapsulates g_μν(x) for GR coupling
     * 
     * Kinematics from α (contact structure)
     * Curvature from g_μν inside H
     */
    class SpacetimeMetric {
        /**
         * @param {Function} metricFunc - (x) => 4x4 covariant metric g_μν
         * @param {Function} [inverseFunc] - (x) => 4x4 contravariant metric g^μν
         */
        constructor(metricFunc, inverseFunc = null) {
            this.g = metricFunc;
            this._gInv = inverseFunc;
        }

        /**
         * Covariant metric g_μν at point x
         */
        covariant(x) {
            return this.g(x);
        }

        /**
         * Contravariant metric g^μν at point x (numerical inversion if not provided)
         */
        contravariant(x) {
            if (this._gInv) {
                return this._gInv(x);
            }
            return this.invertMatrix(this.g(x));
        }

        /**
         * 4x4 matrix inversion
         */
        invertMatrix(m) {
            return mat4Inv(m, 'Singular metric');
        }

        /**
         * Minkowski metric (flat spacetime, signature +---)
         */
        static minkowski() {
            return new SpacetimeMetric(
                x => [
                    [1, 0, 0, 0],
                    [0, -1, 0, 0],
                    [0, 0, -1, 0],
                    [0, 0, 0, -1]
                ],
                x => [
                    [1, 0, 0, 0],
                    [0, -1, 0, 0],
                    [0, 0, -1, 0],
                    [0, 0, 0, -1]
                ]
            );
        }

        /**
         * Schwarzschild metric (spherical coords: t, r, θ, φ)
         * @param {number} M - Mass parameter (in geometric units, G=c=1)
         */
        static schwarzschild(M = 1) {
            return new SpacetimeMetric(x => {
                const [t, r, theta, phi] = x;
                const f = 1 - 2 * M / r;
                const sinTheta2 = sin(theta) ** 2;
                return [
                    [f, 0, 0, 0],
                    [0, -1 / f, 0, 0],
                    [0, 0, -r * r, 0],
                    [0, 0, 0, -r * r * sinTheta2]
                ];
            });
        }

        /**
         * FLRW metric (cosmological, comoving coords: t, χ, θ, φ)
         * @param {Function} a - Scale factor a(t)
         * @param {number} k - Curvature: +1 (closed), 0 (flat), -1 (open)
         */
        static flrw(a, k = 0) {
            return new SpacetimeMetric(x => {
                const [t, chi, theta, phi] = x;
                const aT = a(t);
                const a2 = aT * aT;
                let Sk2;
                if (k === 0) Sk2 = chi * chi;
                else if (k === 1) Sk2 = sin(chi) ** 2;
                else Sk2 = ((exp(chi) - exp(-chi)) / 2) ** 2; // sinh²χ

                const sinTheta2 = sin(theta) ** 2;
                return [
                    [1, 0, 0, 0],
                    [0, -a2, 0, 0],
                    [0, 0, -a2 * Sk2, 0],
                    [0, 0, 0, -a2 * Sk2 * sinTheta2]
                ];
            });
        }
    }

    /**
     * RelativisticHamiltonian: Mass-shell constraint for contact dynamics
     * 
     * H = ½ g^μν(x)(p_μ - qA_μ)(p_ν - qA_ν) + ½m² = 0
     * 
     * Couples contact kinematics with spacetime curvature
     */
    class RelativisticHamiltonian {
        /**
         * @param {SpacetimeMetric} metric
         * @param {number} mass
         * @param {Function} [gaugePotential] - A_μ(x) for EM coupling
         * @param {number} [charge] - Charge q
         */
        constructor(metric, mass = 1, gaugePotential = null, charge = 0) {
            this.metric = metric;
            this.m = mass;
            this.A = gaugePotential || (x => [0, 0, 0, 0]);
            this.q = charge;
        }

        /**
         * Evaluate Hamiltonian at spacetime point with 4-momentum
         * H = ½(g^μν(p_μ - qA_μ)(p_ν - qA_ν) + m²) = 0 on shell
         * 
         * With signature (+,-,-,-), on shell: p₀² - |p|² = m²
         * So g^μν p_μ p_ν = p₀² - |p|² should equal m² (not -m²)
         * Thus H = ½(g^μν p_μ p_ν - m²) = 0 on shell
         * 
         * @param {number[]} x - Spacetime coordinates [x⁰, x¹, x², x³]
         * @param {number[]} p - 4-momentum [p₀, p₁, p₂, p₃]
         */
        evaluate(x, p) {
            const gInv = this.metric.contravariant(x);
            const A = this.A(x);

            let H = 0;
            for (let mu = 0; mu < 4; mu++) {
                for (let nu = 0; nu < 4; nu++) {
                    const pMinusA_mu = p[mu] - this.q * A[mu];
                    const pMinusA_nu = p[nu] - this.q * A[nu];
                    H += 0.5 * gInv[mu][nu] * pMinusA_mu * pMinusA_nu;
                }
            }
            // Mass shell: g^μν p_μ p_ν = m² → H = ½(g^μν p_μ p_ν - m²) = 0
            H -= 0.5 * this.m * this.m;

            return H;
        }

        /**
         * Hamilton-Jacobi PDE residual
         * ½ g^μν(∂_μA - qA_μ)(∂_νA - qA_ν) + ½m² = 0
         * @param {number[]} x - Spacetime point
         * @param {Function} actionFunc - A(x)
         * @param {Function} gradA - ∂_μA(x)
         */
        hjResidual(x, actionFunc, gradA) {
            const dA = gradA(x);
            return this.evaluate(x, dA);
        }

        /**
         * Geodesic equations from variational principle
         * Returns Hamilton's equations for (x^μ, p_μ)
         */
        geodesicEquations(x, p) {
            const h = 1e-7;
            const dHdx = [];
            const dHdp = [];

            // ∂H/∂x^μ
            for (let mu = 0; mu < 4; mu++) {
                const xPlus = [...x]; xPlus[mu] += h;
                const xMinus = [...x]; xMinus[mu] -= h;
                dHdx.push((this.evaluate(xPlus, p) - this.evaluate(xMinus, p)) / (2 * h));
            }

            // ∂H/∂p_μ
            for (let mu = 0; mu < 4; mu++) {
                const pPlus = [...p]; pPlus[mu] += h;
                const pMinus = [...p]; pMinus[mu] -= h;
                dHdp.push((this.evaluate(x, pPlus) - this.evaluate(x, pMinus)) / (2 * h));
            }

            // ẋ^μ = ∂H/∂p_μ, ṗ_μ = -∂H/∂x^μ
            return {
                xDot: dHdp,
                pDot: dHdx.map(d => -d)
            };
        }

        /**
         * Integrate geodesic
         * @param {number[]} x0 - Initial position
         * @param {number[]} p0 - Initial momentum
         * @param {number} dtau - Proper time step
         * @param {number} steps
         */
        integrateGeodesic(x0, p0, dtau, steps) {
            let x = [...x0];
            let p = [...p0];
            const trajectory = [{ x: [...x], p: [...p], tau: 0 }];

            for (let i = 0; i < steps; i++) {
                // RK4
                const k1 = this.geodesicEquations(x, p);

                const x2 = x.map((xi, mu) => xi + 0.5 * dtau * k1.xDot[mu]);
                const p2 = p.map((pi, mu) => pi + 0.5 * dtau * k1.pDot[mu]);
                const k2 = this.geodesicEquations(x2, p2);

                const x3 = x.map((xi, mu) => xi + 0.5 * dtau * k2.xDot[mu]);
                const p3 = p.map((pi, mu) => pi + 0.5 * dtau * k2.pDot[mu]);
                const k3 = this.geodesicEquations(x3, p3);

                const x4 = x.map((xi, mu) => xi + dtau * k3.xDot[mu]);
                const p4 = p.map((pi, mu) => pi + dtau * k3.pDot[mu]);
                const k4 = this.geodesicEquations(x4, p4);

                x = x.map((xi, mu) => xi + dtau / 6 * (k1.xDot[mu] + 2 * k2.xDot[mu] + 2 * k3.xDot[mu] + k4.xDot[mu]));
                p = p.map((pi, mu) => pi + dtau / 6 * (k1.pDot[mu] + 2 * k2.pDot[mu] + 2 * k3.pDot[mu] + k4.pDot[mu]));

                trajectory.push({ x: [...x], p: [...p], tau: (i + 1) * dtau });
            }

            return trajectory;
        }
    }

    // ============================================================================
    // EXPORTS
    // ============================================================================

    const SpacetimeMetricModule = {
        SpacetimeMetric,
        RelativisticHamiltonian
    };

    // Export for different module systems
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = SpacetimeMetricModule;
    } else if (typeof define === 'function' && define.amd) {
        define([], () => SpacetimeMetricModule);
    } else {
        global.SpacetimeMetricModule = SpacetimeMetricModule;
    }

})(typeof window !== 'undefined' ? window : global);
