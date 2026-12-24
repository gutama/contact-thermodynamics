/**
 * Spacetime Connection
 *
 * Coordinate-based Christoffel symbols, covariant derivative and parallel
 * transport for a SpacetimeMetric. Extracted from index.js.
 *
 * @module physics/spacetime-connection
 * @license MIT
 */

(function (global) {
    'use strict';

    // Gated on module.exports, not `typeof require`, which AMD loaders also define.
    let mat4Det;
    if (typeof module !== 'undefined' && module.exports) {
        ({ mat4Det } = require('../algebra/matrix4.js'));
    } else {
        ({ mat4Det } = global.Matrix4);
    }

    const { abs, sqrt } = Math;

    /**
     * ChristoffelSymbols: Compute connection coefficients from a metric
     * 
     * Γᵏᵢⱼ = ½ gᵏˡ(∂ᵢgⱼˡ + ∂ⱼgᵢˡ - ∂ˡgᵢⱼ)
     * 
     * Essential for:
     * - Geodesic equation: ẍ^μ + Γ^μ_αβ ẋ^α ẋ^β = 0
     * - Covariant derivatives
     * - Parallel transport
     */
    class ChristoffelSymbols {
        /**
         * @param {SpacetimeMetric} metric - The spacetime metric
         * @param {number} h - Step size for numerical differentiation
         */
        constructor(metric, h = 1e-7) {
            this.metric = metric;
            this.h = h;
            this.dim = 4; // Spacetime dimension
        }

        /**
         * Compute ∂gᵢⱼ/∂xˡ using central differences
         */
        _partialMetric(x, l) {
            const xPlus = [...x];
            const xMinus = [...x];
            xPlus[l] += this.h;
            xMinus[l] -= this.h;

            const gPlus = this.metric.covariant(xPlus);
            const gMinus = this.metric.covariant(xMinus);

            const result = [];
            for (let i = 0; i < this.dim; i++) {
                result[i] = [];
                for (let j = 0; j < this.dim; j++) {
                    result[i][j] = (gPlus[i][j] - gMinus[i][j]) / (2 * this.h);
                }
            }
            return result;
        }

        /**
         * Compute all Christoffel symbols Γᵏᵢⱼ at given coordinates
         * 
         * @param {number[]} x - Spacetime coordinates [x⁰, x¹, x², x³]
         * @returns {number[][][]} Γ[k][i][j] = Γᵏᵢⱼ
         */
        computeAt(x) {
            const gInv = this.metric.contravariant(x);

            // Precompute all metric partial derivatives
            const partials = [];
            for (let l = 0; l < this.dim; l++) {
                partials[l] = this._partialMetric(x, l);
            }

            // Compute Γᵏᵢⱼ = ½ gᵏˡ(∂ᵢgⱼˡ + ∂ⱼgᵢˡ - ∂ˡgᵢⱼ)
            const gamma = [];
            for (let k = 0; k < this.dim; k++) {
                gamma[k] = [];
                for (let i = 0; i < this.dim; i++) {
                    gamma[k][i] = [];
                    for (let j = 0; j < this.dim; j++) {
                        let sum = 0;
                        for (let l = 0; l < this.dim; l++) {
                            sum += gInv[k][l] * (
                                partials[i][j][l] +  // ∂ᵢgⱼˡ
                                partials[j][i][l] -  // ∂ⱼgᵢˡ
                                partials[l][i][j]    // ∂ˡgᵢⱼ
                            );
                        }
                        gamma[k][i][j] = 0.5 * sum;
                    }
                }
            }
            return gamma;
        }

        /**
         * Compute Riemann curvature tensor R^ρ_σμν (for verification)
         * 
         * R^ρ_σμν = ∂_μΓ^ρ_νσ - ∂_νΓ^ρ_μσ + Γ^ρ_μλ Γ^λ_νσ - Γ^ρ_νλ Γ^λ_μσ
         */
        riemannAt(x) {
            const h = this.h;
            const gammaAt = this.computeAt(x);

            // Compute partial derivatives of Christoffel symbols
            const dGamma = [];
            for (let mu = 0; mu < this.dim; mu++) {
                const xPlus = [...x]; xPlus[mu] += h;
                const xMinus = [...x]; xMinus[mu] -= h;
                const gammaPlus = this.computeAt(xPlus);
                const gammaMinus = this.computeAt(xMinus);

                dGamma[mu] = [];
                for (let rho = 0; rho < this.dim; rho++) {
                    dGamma[mu][rho] = [];
                    for (let alpha = 0; alpha < this.dim; alpha++) {
                        dGamma[mu][rho][alpha] = [];
                        for (let beta = 0; beta < this.dim; beta++) {
                            dGamma[mu][rho][alpha][beta] =
                                (gammaPlus[rho][alpha][beta] - gammaMinus[rho][alpha][beta]) / (2 * h);
                        }
                    }
                }
            }

            // Compute Riemann tensor
            const R = [];
            for (let rho = 0; rho < this.dim; rho++) {
                R[rho] = [];
                for (let sigma = 0; sigma < this.dim; sigma++) {
                    R[rho][sigma] = [];
                    for (let mu = 0; mu < this.dim; mu++) {
                        R[rho][sigma][mu] = [];
                        for (let nu = 0; nu < this.dim; nu++) {
                            let val = dGamma[mu][rho][nu][sigma] - dGamma[nu][rho][mu][sigma];
                            for (let lambda = 0; lambda < this.dim; lambda++) {
                                val += gammaAt[rho][mu][lambda] * gammaAt[lambda][nu][sigma];
                                val -= gammaAt[rho][nu][lambda] * gammaAt[lambda][mu][sigma];
                            }
                            R[rho][sigma][mu][nu] = val;
                        }
                    }
                }
            }
            return R;
        }

        /**
         * Compute Ricci tensor R_μν
         */
        ricciAt(x) {
            const R = this.riemannAt(x);
            const Ric = [];
            for (let mu = 0; mu < this.dim; mu++) {
                Ric[mu] = [];
                for (let nu = 0; nu < this.dim; nu++) {
                    let sum = 0;
                    for (let rho = 0; rho < this.dim; rho++) {
                        sum += R[rho][mu][rho][nu];
                    }
                    Ric[mu][nu] = sum;
                }
            }
            return Ric;
        }

        /**
         * Compute Ricci scalar R
         */
        ricciScalarAt(x) {
            const Ric = this.ricciAt(x);
            const gInv = this.metric.contravariant(x);
            let R = 0;
            for (let mu = 0; mu < this.dim; mu++) {
                for (let nu = 0; nu < this.dim; nu++) {
                    R += gInv[mu][nu] * Ric[mu][nu];
                }
            }
            return R;
        }
    }

    /**
     * CovariantDerivative: Covariant derivative operator on spacetime
     * 
     * For a vector field V^j:
     *   ∇ᵢV^j = ∂ᵢV^j + Γʲᵢₖ V^k
     * 
     * For a covector field (1-form) ω_j:
     *   ∇ᵢω_j = ∂ᵢω_j - Γᵏᵢⱼ ω_k
     */
    class CovariantDerivative {
        /**
         * @param {SpacetimeMetric} metric
         * @param {number} h - Step size for numerical differentiation
         */
        constructor(metric, h = 1e-7) {
            this.metric = metric;
            this.christoffel = new ChristoffelSymbols(metric, h);
            this.h = h;
            this.dim = 4;
        }

        /**
         * Compute covariant derivative of contravariant vector field
         * ∇ᵢV^j = ∂ᵢV^j + Γʲᵢₖ V^k
         * 
         * @param {Function} V_func - (x) => [V⁰, V¹, V², V³]
         * @param {number[]} x - Point to evaluate at
         * @returns {number[][]} ∇V[i][j] = ∇ᵢV^j
         */
        ofVector(V_func, x) {
            const gamma = this.christoffel.computeAt(x);
            const V = V_func(x);

            const nablaV = [];
            for (let i = 0; i < this.dim; i++) {
                nablaV[i] = [];

                // Compute ∂ᵢV^j
                const xPlus = [...x]; xPlus[i] += this.h;
                const xMinus = [...x]; xMinus[i] -= this.h;
                const VPlus = V_func(xPlus);
                const VMinus = V_func(xMinus);

                for (let j = 0; j < this.dim; j++) {
                    let term = (VPlus[j] - VMinus[j]) / (2 * this.h);  // ∂ᵢV^j
                    for (let k = 0; k < this.dim; k++) {
                        term += gamma[j][i][k] * V[k];  // Γʲᵢₖ V^k
                    }
                    nablaV[i][j] = term;
                }
            }
            return nablaV;
        }

        /**
         * Divergence of vector field: div V = ∇ᵢV^i
         * 
         * Uses formula: div V = (1/√g) ∂ᵢ(√g V^i)
         */
        divergence(V_func, x) {
            const g = this.metric.covariant(x);
            const detG = this._det4x4(g);
            const sqrtG = sqrt(abs(detG));

            let div = 0;
            for (let i = 0; i < this.dim; i++) {
                const xPlus = [...x]; xPlus[i] += this.h;
                const xMinus = [...x]; xMinus[i] -= this.h;

                const gPlus = this.metric.covariant(xPlus);
                const gMinus = this.metric.covariant(xMinus);
                const sqrtGPlus = sqrt(abs(this._det4x4(gPlus)));
                const sqrtGMinus = sqrt(abs(this._det4x4(gMinus)));

                const VPlus = V_func(xPlus);
                const VMinus = V_func(xMinus);

                div += (sqrtGPlus * VPlus[i] - sqrtGMinus * VMinus[i]) / (2 * this.h);
            }
            return div / sqrtG;
        }

        /**
         * Laplace-Beltrami operator on scalar field
         * Δf = div(grad f) = (1/√g) ∂ᵢ(√g g^ij ∂ⱼf)
         */
        laplacian(f_func, x) {
            // Gradient: (grad f)^i = g^ij ∂ⱼf
            const grad_f = (coords) => {
                const gInv = this.metric.contravariant(coords);
                const df = [];
                for (let j = 0; j < this.dim; j++) {
                    const xPlus = [...coords]; xPlus[j] += this.h;
                    const xMinus = [...coords]; xMinus[j] -= this.h;
                    df[j] = (f_func(xPlus) - f_func(xMinus)) / (2 * this.h);
                }
                const gradF = [];
                for (let i = 0; i < this.dim; i++) {
                    gradF[i] = 0;
                    for (let j = 0; j < this.dim; j++) {
                        gradF[i] += gInv[i][j] * df[j];
                    }
                }
                return gradF;
            };

            return this.divergence(grad_f, x);
        }

        _det4x4(m) {
            return mat4Det(m);
        }
    }

    /**
     * ParallelTransport: Transport vectors along curves preserving the connection
     * 
     * Solves: dV^k/dt + Γᵏᵢⱼ (dx^i/dt) V^j = 0
     */
    class ParallelTransport {
        /**
         * @param {SpacetimeMetric} metric
         * @param {number} h - Step size for numerical differentiation
         */
        constructor(metric, h = 1e-7) {
            this.metric = metric;
            this.christoffel = new ChristoffelSymbols(metric, h);
            this.dim = 4;
        }

        /**
         * Transport vector along a parameterized curve
         * 
         * @param {Function} curve - γ(t) => [x⁰, x¹, x², x³]
         * @param {number[]} V_initial - Initial vector V^μ(t₀)
         * @param {number} t_start - Starting parameter
         * @param {number} t_end - Ending parameter
         * @param {number} n_steps - Number of integration steps
         * @returns {Object[]} Array of {t, x, V} at each step
         */
        transport(curve, V_initial, t_start, t_end, n_steps = 100) {
            const dt = (t_end - t_start) / n_steps;

            let V = [...V_initial];
            const trajectory = [{ t: t_start, x: curve(t_start), V: [...V] }];

            for (let step = 0; step < n_steps; step++) {
                const t = t_start + step * dt;
                const x = curve(t);

                const dxdt = this._curveTangent(curve, t);

                // RK4 integration of parallel transport equation
                const k1 = this._transportRHS(x, V, dxdt);

                const x2 = curve(t + dt / 2);
                const dxdt2 = this._curveTangent(curve, t + dt / 2);
                const V2 = V.map((v, i) => v + 0.5 * dt * k1[i]);
                const k2 = this._transportRHS(x2, V2, dxdt2);

                const V3 = V.map((v, i) => v + 0.5 * dt * k2[i]);
                const k3 = this._transportRHS(x2, V3, dxdt2);

                const x4 = curve(t + dt);
                const dxdt4 = this._curveTangent(curve, t + dt);
                const V4 = V.map((v, i) => v + dt * k3[i]);
                const k4 = this._transportRHS(x4, V4, dxdt4);

                // Combine RK4 steps
                V = V.map((v, i) => v + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));

                trajectory.push({ t: t + dt, x: curve(t + dt), V: [...V] });
            }

            return trajectory;
        }

        /**
         * Curve tangent dx^i/dt at parameter t (central differences)
         */
        _curveTangent(curve, t, h = 1e-6) {
            const xPlus = curve(t + h);
            const xMinus = curve(t - h);
            const dxdt = [];
            for (let i = 0; i < this.dim; i++) {
                dxdt[i] = (xPlus[i] - xMinus[i]) / (2 * h);
            }
            return dxdt;
        }

        /**
         * RHS of parallel transport equation: dV^k/dt = -Γᵏᵢⱼ (dx^i/dt) V^j
         */
        _transportRHS(x, V, dxdt) {
            const gamma = this.christoffel.computeAt(x);
            const dVdt = [];

            for (let k = 0; k < this.dim; k++) {
                let sum = 0;
                for (let i = 0; i < this.dim; i++) {
                    for (let j = 0; j < this.dim; j++) {
                        sum += gamma[k][i][j] * dxdt[i] * V[j];
                    }
                }
                dVdt[k] = -sum;
            }
            return dVdt;
        }

        /**
         * Compute holonomy around a closed loop
         * 
         * @param {Function} loop - Closed curve γ(t), γ(0) = γ(1)
         * @param {number} n_steps - Integration steps
         * @returns {number[][]} Holonomy transformation matrix
         */
        holonomy(loop, n_steps = 200) {
            // Transport each basis vector around the loop
            const holonomyMatrix = [];

            for (let mu = 0; mu < this.dim; mu++) {
                const e_mu = Array(this.dim).fill(0);
                e_mu[mu] = 1;

                const result = this.transport(loop, e_mu, 0, 1, n_steps);
                holonomyMatrix[mu] = result[result.length - 1].V;
            }

            // Transpose to get transformation matrix
            const H = [];
            for (let i = 0; i < this.dim; i++) {
                H[i] = [];
                for (let j = 0; j < this.dim; j++) {
                    H[i][j] = holonomyMatrix[j][i];
                }
            }
            return H;
        }
    }

    // ============================================================================
    // EXPORTS
    // ============================================================================

    const SpacetimeConnection = {
        ChristoffelSymbols,
        CovariantDerivative,
        ParallelTransport
    };

    // Export for different module systems
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = SpacetimeConnection;
    } else if (typeof define === 'function' && define.amd) {
        define([], () => SpacetimeConnection);
    } else {
        global.SpacetimeConnection = SpacetimeConnection;
    }

})(typeof window !== 'undefined' ? window : global);
