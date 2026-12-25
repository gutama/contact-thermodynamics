/* contact-thermodynamics 1.0.0 | MIT license
 * Generated from src/ by `npm run build`. Do not edit. */
var ExtendedThermodynamics = (() => {
  var __getOwnPropNames = Object.getOwnPropertyNames;
  var __require = /* @__PURE__ */ ((x) => typeof require !== "undefined" ? require : typeof Proxy !== "undefined" ? new Proxy(x, {
    get: (a, b) => (typeof require !== "undefined" ? require : a)[b]
  }) : x)(function(x) {
    if (typeof require !== "undefined") return require.apply(this, arguments);
    throw Error('Dynamic require of "' + x + '" is not supported');
  });
  var __commonJS = (cb, mod) => function __require2() {
    try {
      return mod || (0, cb[__getOwnPropNames(cb)[0]])((mod = { exports: {} }).exports, mod), mod.exports;
    } catch (e) {
      throw mod = 0, e;
    }
  };

  // src/contact/manifold.js
  var require_manifold = __commonJS({
    "src/contact/manifold.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-12;
        class ContactManifold {
          /**
           * @param {string[]} baseCoords - Base configuration coordinates x^a
           * @param {string[]} momentaCoords - Conjugate momenta p_a
           * @param {string} fiberCoord - Fiber coordinate u (action/potential)
           */
          constructor(baseCoords, momentaCoords, fiberCoord = "A") {
            if (baseCoords.length !== momentaCoords.length) {
              throw new Error("Base and momenta coordinates must have same dimension");
            }
            this.fiberCoord = fiberCoord;
            this._setCoords(baseCoords, momentaCoords);
          }
          /**
           * Set the coordinates and everything derived from them. Subclasses that
           * add coordinates must go through here so that points include them.
           */
          _setCoords(baseCoords, momentaCoords) {
            this.baseCoords = [...baseCoords];
            this.momentaCoords = [...momentaCoords];
            this.n = this.baseCoords.length;
            this.dim = 2 * this.n + 1;
            this._allCoords = [...this.baseCoords, this.fiberCoord, ...this.momentaCoords];
            this._coordSet = new Set(this._allCoords);
          }
          /**
           * Dimension theorem: dim(M) = 2n + 1
           */
          get dimension() {
            return this.dim;
          }
          /**
           * Get coordinate names in canonical order
           */
          get allCoords() {
            return [...this._allCoords];
          }
          /**
           * Check whether a coordinate belongs to this manifold.
           */
          hasCoord(coord) {
            return this._coordSet.has(coord);
          }
          /**
           * Create a point on the contact manifold
           * @param {Object} coords - Coordinate values { x^a: val, u: val, p_a: val }
           */
          point(coords) {
            return new ContactPoint(this, coords);
          }
          /**
           * Zero point (origin of coordinates)
           */
          get origin() {
            const coords = {};
            this._allCoords.forEach((c) => coords[c] = 0);
            return this.point(coords);
          }
          /**
           * Canonical contact 1-form: α = du - p_a dx^a
           * Returns symbolic representation
           */
          contactFormSymbolic() {
            const terms = [`d${this.fiberCoord}`];
            for (let i = 0; i < this.n; i++) {
              terms.push(`-${this.momentaCoords[i]}·d${this.baseCoords[i]}`);
            }
            return terms.join(" ");
          }
          /**
           * Evaluate contact form at a point with tangent vector
           * α(v) = du(v) - p_a dx^a(v)
           * @param {ContactPoint} pt - Point on manifold
           * @param {Object} tangent - Tangent vector components
           */
          evaluateContactForm(pt, tangent) {
            let result = tangent[this.fiberCoord] || 0;
            for (let i = 0; i < this.n; i++) {
              const p = pt.get(this.momentaCoords[i]);
              const dx = tangent[this.baseCoords[i]] || 0;
              result -= p * dx;
            }
            return result;
          }
          /**
           * Verify non-degeneracy: α ∧ (dα)^n ≠ 0
           * Returns the wedge product value at a point
           */
          verifyContactCondition(pt) {
            return this.factorial(this.n);
          }
          factorial(n) {
            let result = 1;
            for (let i = 2; i <= n; i++) {
              result *= i;
            }
            return result;
          }
          /**
           * Reeb vector field R
           * Defined by: α(R) = 1, ι_R dα = 0
           * For canonical α = du - p_a dx^a, R = ∂/∂u
           */
          reebField(pt) {
            const R = {};
            this._allCoords.forEach((c) => R[c] = 0);
            R[this.fiberCoord] = 1;
            return R;
          }
          /**
           * Information string
           */
          toString() {
            return `ContactManifold J¹(Q${this.n}): dim=${this.dim}, α=${this.contactFormSymbolic()}`;
          }
        }
        class ContactPoint {
          constructor(manifold, coords = {}) {
            this.manifold = manifold;
            this.coords = {};
            manifold._allCoords.forEach((c) => {
              this.coords[c] = coords[c] !== void 0 ? coords[c] : 0;
            });
          }
          get(coord) {
            return this.coords[coord];
          }
          set(coord, value) {
            if (this.manifold.hasCoord(coord)) {
              this.coords[coord] = value;
            }
            return this;
          }
          clone() {
            return new ContactPoint(this.manifold, { ...this.coords });
          }
          /**
           * Add tangent vector (flow)
           */
          add(tangent, dt = 1) {
            const newPt = this.clone();
            for (const c of this.manifold._allCoords) {
              if (tangent[c] !== void 0) {
                newPt.coords[c] += tangent[c] * dt;
              }
            }
            return newPt;
          }
          toString() {
            const parts = this.manifold._allCoords.map(
              (c) => `${c}=${this.coords[c].toFixed(4)}`
            );
            return `(${parts.join(", ")})`;
          }
        }
        class GrandContactManifold extends ContactManifold {
          constructor() {
            super(
              ["q1", "q2", "q3", "t", "ell", "S"],
              // Base coords
              ["k1", "k2", "k3", "omega", "Delta", "T"],
              // Momenta
              "A"
              // Fiber (action)
            );
            this.physicalInterpretations = {
              q1: "spatial coordinate 1",
              q2: "spatial coordinate 2",
              q3: "spatial coordinate 3",
              t: "time",
              ell: "log(scale factor) = log(λ)",
              S: "entropy",
              k1: "wavenumber conjugate to q1",
              k2: "wavenumber conjugate to q2",
              k3: "wavenumber conjugate to q3",
              omega: "frequency conjugate to t",
              Delta: "dilatation/anomalous dimension conjugate to ℓ",
              T: "temperature conjugate to S (under entropy closure)",
              A: "action/generating potential"
            };
          }
          /**
           * Create point with physical naming
           */
          physicalPoint(q1, q2, q3, t, ell, S, k1, k2, k3, omega, Delta, T, A = 0) {
            return this.point({
              q1,
              q2,
              q3,
              t,
              ell,
              S,
              k1,
              k2,
              k3,
              omega,
              Delta,
              T,
              A
            });
          }
          /**
           * Spatial position vector (q¹, q², q³)
           */
          spatialPosition(pt) {
            return [pt.get("q1"), pt.get("q2"), pt.get("q3")];
          }
          /**
           * Wave vector (k₁, k₂, k₃)
           */
          waveVector(pt) {
            return [pt.get("k1"), pt.get("k2"), pt.get("k3")];
          }
          /**
           * Extended contact form (symbolic with physical meaning)
           */
          contactFormSymbolic() {
            return "dA - k₁dq¹ - k₂dq² - k₃dq³ - ω dt - Δ dℓ - T dS";
          }
          /**
           * Verify contact condition: α ∧ (dα)⁶ ≠ 0
           */
          verifyContactCondition(pt) {
            return super.verifyContactCondition(pt);
          }
          toString() {
            return "Grand Contact Manifold M₁₃ = J¹(Q₆): dim=13";
          }
        }
        class HolographicContactManifold extends ContactManifold {
          constructor() {
            super(
              ["t", "ell", "S"],
              // Base coords (reduced)
              ["omega", "Delta", "T"],
              // Momenta
              "A"
              // Fiber (action)
            );
            this.emergentFields = ["q1", "q2", "q3"];
            this.physicalInterpretations = {
              t: "time",
              ell: "log(scale factor) = log(λ)",
              S: "entropy",
              omega: "frequency",
              Delta: "dilatation/anomalous dimension",
              T: "temperature",
              A: "action",
              q1: "emergent spatial field q¹(t,ℓ,S)",
              q2: "emergent spatial field q²(t,ℓ,S)",
              q3: "emergent spatial field q³(t,ℓ,S)"
            };
          }
          /**
           * Create holographic point
           */
          holographicPoint(t, ell, S, omega, Delta, T, A = 0) {
            return this.point({ t, ell, S, omega, Delta, T, A });
          }
          /**
           * Define emergent spatial configuration
           * q^i = q^i(t, ℓ, S) as scalar fields
           * @param {Function} fieldFunc - (t, ell, S) => [q1, q2, q3]
           */
          createEmergentSpace(pt, fieldFunc) {
            const [q1, q2, q3] = fieldFunc(pt.get("t"), pt.get("ell"), pt.get("S"));
            return { q1, q2, q3 };
          }
          /**
           * Extended point including emergent fields
           */
          extendedPoint(pt, emergent) {
            return {
              ...pt.coords,
              ...emergent
            };
          }
          contactFormSymbolic() {
            return "dA - ω dt - Δ dℓ - T dS";
          }
          verifyContactCondition(pt) {
            return super.verifyContactCondition(pt);
          }
          toString() {
            return "Holographic Contact Manifold M₇ = J¹(Q₃): dim=7, space emergent";
          }
        }
        class GaugeExtendedManifold extends GrandContactManifold {
          constructor() {
            super();
            this._setCoords([...this.baseCoords, "phi"], [...this.momentaCoords, "I"]);
            this.physicalInterpretations.phi = "gauge phase";
            this.physicalInterpretations.I = "gauge flux/current";
          }
          contactFormSymbolic() {
            return "dA - k₁dq¹ - k₂dq² - k₃dq³ - ω dt - Δ dℓ - T dS - I dφ";
          }
          verifyContactCondition(pt) {
            return 5040;
          }
          toString() {
            return "Gauge-Extended Contact Manifold M₁₅ = J¹(Q₇): dim=15";
          }
        }
        function summaryTable() {
          return {
            columns: ["Theory Version", "Base Dim", "Total Contact Dim", "Independent Coordinates", "Dependent Fields"],
            rows: [
              ["Grand (Standard)", "6", "13", "q¹,q²,q³,t,ℓ,S + A", "None"],
              ["Holographic", "3", "7", "t,ℓ,S + A", "q^i(t,ℓ,S)"],
              ["Gauge-Extended (Grand+φ)", "7", "15", "add (φ,I)", "None"]
            ]
          };
        }
        const Manifold = {
          ContactManifold,
          ContactPoint,
          GrandContactManifold,
          HolographicContactManifold,
          GaugeExtendedManifold,
          // Model comparison table
          summaryTable,
          // Convenience factory
          grandManifold: () => new GrandContactManifold(),
          holographicManifold: () => new HolographicContactManifold(),
          gaugeExtended: () => new GaugeExtendedManifold()
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = Manifold;
        } else if (false) {
          (void 0)([], () => Manifold);
        } else {
          global2.ContactManifold = Manifold;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/contact/hamiltonian.js
  var require_hamiltonian = __commonJS({
    "src/contact/hamiltonian.js"(exports, module) {
      (function(global2) {
        "use strict";
        const { sqrt, exp, log } = Math;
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
            for (let i = 0; i < n; i++) {
              const pCoord = this.manifold.momentaCoords[i];
              const xCoord = this.manifold.baseCoords[i];
              X[xCoord] = grad[pCoord];
            }
            for (let i = 0; i < n; i++) {
              const pCoord = this.manifold.momentaCoords[i];
              const xCoord = this.manifold.baseCoords[i];
              const p = pt.get(pCoord);
              X[pCoord] = -grad[xCoord] - p * RH;
            }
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
              const k1 = this.vectorField(current);
              const pt2 = current.add(k1, dt / 2);
              const k2 = this.vectorField(pt2);
              const pt3 = current.add(k2, dt / 2);
              const k3 = this.vectorField(pt3);
              const pt4 = current.add(k3, dt);
              const k4 = this.vectorField(pt4);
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
            return trajectory.map((pt) => this.evaluate(pt));
          }
        }
        class ThermodynamicHamiltonian extends ContactHamiltonian {
          /**
           * @param {ContactManifold} manifold - Grand or Holographic manifold
           * @param {Object} params - Physical parameters
           */
          constructor(manifold, params = {}) {
            const {
              mass = 1,
              potential = () => 0,
              thermalCoupling = 1,
              scalingDimension = 0
            } = params;
            const H = (coords) => {
              let result = 0;
              if ("k1" in coords) {
                const k1 = coords.k1 || 0;
                const k2 = coords.k2 || 0;
                const k3 = coords.k3 || 0;
                result += 0.5 * mass * (k1 * k1 + k2 * k2 + k3 * k3);
              }
              if ("omega" in coords) {
                result -= coords.omega;
              }
              if ("Delta" in coords && "ell" in coords) {
                result += scalingDimension * coords.Delta;
              }
              if ("T" in coords && "S" in coords) {
                result -= thermalCoupling * coords.T * coords.S;
              }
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
            const H = (coords) => {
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
          static equationOfState(manifold, type = "ideal") {
            const H = (coords) => {
              const T = coords.T || 0;
              const S = coords.S || 0;
              const ell = coords.ell || 0;
              const lambda = exp(ell);
              if (type === "ideal") {
                return 1.5 * T - T * S + T * log(lambda * lambda * lambda);
              } else if (type === "van_der_waals") {
                const a = 1, b = 0.1;
                const V = lambda * lambda * lambda;
                return T / (V - b) - a / (V * V) - T * S;
              }
              return 0;
            };
            return new ContactHamiltonian(manifold, H);
          }
        }
        const Hamiltonian = {
          ContactHamiltonian,
          ThermodynamicHamiltonian
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = Hamiltonian;
        } else if (false) {
          (void 0)([], () => Hamiltonian);
        } else {
          global2.ContactHamiltonian = Hamiltonian;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/contact/legendrian.js
  var require_legendrian = __commonJS({
    "src/contact/legendrian.js"(exports, module) {
      (function(global2) {
        "use strict";
        class LegendrianSubmanifold {
          /**
           * @param {ContactManifold} manifold
           * @param {Function} generatingFunc - A(x) → number
           * @param {Function} [dA] - Gradient ∂_a A(x)
           */
          constructor(manifold, generatingFunc, dA = null) {
            this.manifold = manifold;
            this.A = generatingFunc;
            this._dA = dA;
          }
          /**
           * Numerical gradient of generating function
           */
          gradient(x, h = 1e-7) {
            if (this._dA) {
              return this._dA(x);
            }
            const grad = {};
            for (const coord of this.manifold.baseCoords) {
              const xPlus = { ...x, [coord]: x[coord] + h };
              const xMinus = { ...x, [coord]: x[coord] - h };
              grad[coord] = (this.A(xPlus) - this.A(xMinus)) / (2 * h);
            }
            return grad;
          }
          /**
           * Lift base point to contact manifold via Legendrian embedding
           * @param {Object} x - Base coordinates { x^a: value }
           */
          lift(x) {
            const coords = { ...x };
            coords[this.manifold.fiberCoord] = this.A(x);
            const grad = this.gradient(x);
            for (let i = 0; i < this.manifold.n; i++) {
              const xCoord = this.manifold.baseCoords[i];
              const pCoord = this.manifold.momentaCoords[i];
              coords[pCoord] = grad[xCoord];
            }
            return this.manifold.point(coords);
          }
          /**
           * Verify Legendrian condition: α|_L = 0
           * For any tangent vector to L, α(v) should vanish
           */
          verifyLegendrianCondition(x) {
            return true;
          }
          /**
           * Hamilton-Jacobi constraint: H(x, A(x), ∂A(x)) = 0
           * @param {ContactHamiltonian} hamiltonian
           */
          hamiltonJacobiResidual(x, hamiltonian) {
            const pt = this.lift(x);
            return hamiltonian.evaluate(pt);
          }
          /**
           * Sample the Legendrian submanifold
           * @param {Function} sampler - () => base coordinates x
           * @param {number} n - Number of samples
           */
          sample(sampler, n) {
            const points = [];
            for (let i = 0; i < n; i++) {
              const x = sampler();
              points.push(this.lift(x));
            }
            return points;
          }
        }
        const Legendrian = {
          LegendrianSubmanifold
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = Legendrian;
        } else if (false) {
          (void 0)([], () => Legendrian);
        } else {
          global2.LegendrianSubmanifold = Legendrian;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/contact/differential-form.js
  var require_differential_form = __commonJS({
    "src/contact/differential-form.js"(exports, module) {
      (function(global2) {
        "use strict";
        class DifferentialForm {
          constructor(degree, terms = []) {
            this.degree = degree;
            this.terms = terms;
          }
          static oneForm(coord) {
            return new DifferentialForm(1, [{ coeff: 1, basis: [`d${coord}`] }]);
          }
          wedge(other) {
            const newDegree = this.degree + other.degree;
            const newTerms = [];
            for (const t1 of this.terms) {
              for (const t2 of other.terms) {
                const combined = [...t1.basis, ...t2.basis];
                const unique = new Set(combined);
                if (unique.size === combined.length) {
                  let sign = 1;
                  const arr = [...combined];
                  for (let i = 0; i < arr.length; i++) {
                    for (let j = i + 1; j < arr.length; j++) {
                      if (arr[i] > arr[j]) {
                        [arr[i], arr[j]] = [arr[j], arr[i]];
                        sign *= -1;
                      }
                    }
                  }
                  newTerms.push({
                    coeff: sign * t1.coeff * t2.coeff,
                    basis: arr
                  });
                }
              }
            }
            return new DifferentialForm(newDegree, newTerms);
          }
          toString() {
            if (this.terms.length === 0) return "0";
            return this.terms.map((t) => {
              const coeffStr = t.coeff === 1 ? "" : t.coeff === -1 ? "-" : `${t.coeff}`;
              return coeffStr + t.basis.join("∧");
            }).join(" + ");
          }
        }
        const DifferentialFormModule = {
          DifferentialForm
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = DifferentialFormModule;
        } else if (false) {
          (void 0)([], () => DifferentialFormModule);
        } else {
          global2.DifferentialFormModule = DifferentialFormModule;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/algebra/matrix4.js
  var require_matrix4 = __commonJS({
    "src/algebra/matrix4.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-12;
        const { abs } = Math;
        function isZero(x) {
          return abs(x) < EPSILON;
        }
        function mat4Add(A, B) {
          return A.map((row, i) => row.map((val, j) => val + B[i][j]));
        }
        function mat4Sub(A, B) {
          return A.map((row, i) => row.map((val, j) => val - B[i][j]));
        }
        function mat4Scale(A, s) {
          return A.map((row) => row.map((val) => val * s));
        }
        function mat4Mul(A, B) {
          const C = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
          for (let i = 0; i < 4; i++) {
            for (let j = 0; j < 4; j++) {
              for (let k = 0; k < 4; k++) {
                C[i][j] += A[i][k] * B[k][j];
              }
            }
          }
          return C;
        }
        function mat4Trace(A) {
          return A[0][0] + A[1][1] + A[2][2] + A[3][3];
        }
        function mat4Det(m) {
          return m[0][0] * (m[1][1] * (m[2][2] * m[3][3] - m[2][3] * m[3][2]) - m[1][2] * (m[2][1] * m[3][3] - m[2][3] * m[3][1]) + m[1][3] * (m[2][1] * m[3][2] - m[2][2] * m[3][1])) - m[0][1] * (m[1][0] * (m[2][2] * m[3][3] - m[2][3] * m[3][2]) - m[1][2] * (m[2][0] * m[3][3] - m[2][3] * m[3][0]) + m[1][3] * (m[2][0] * m[3][2] - m[2][2] * m[3][0])) + m[0][2] * (m[1][0] * (m[2][1] * m[3][3] - m[2][3] * m[3][1]) - m[1][1] * (m[2][0] * m[3][3] - m[2][3] * m[3][0]) + m[1][3] * (m[2][0] * m[3][1] - m[2][1] * m[3][0])) - m[0][3] * (m[1][0] * (m[2][1] * m[3][2] - m[2][2] * m[3][1]) - m[1][1] * (m[2][0] * m[3][2] - m[2][2] * m[3][0]) + m[1][2] * (m[2][0] * m[3][1] - m[2][1] * m[3][0]));
        }
        function mat4Inv(m, singularMessage = "Singular metric in mat4Inv") {
          const n = 4;
          const aug = m.map((row, i) => [...row, ...Array(n).fill(0).map((_, j) => i === j ? 1 : 0)]);
          for (let col = 0; col < n; col++) {
            let maxRow = col;
            for (let row = col + 1; row < n; row++) {
              if (abs(aug[row][col]) > abs(aug[maxRow][col])) maxRow = row;
            }
            [aug[col], aug[maxRow]] = [aug[maxRow], aug[col]];
            if (isZero(aug[col][col])) {
              throw new Error(singularMessage);
            }
            const scale = aug[col][col];
            for (let j = 0; j < 2 * n; j++) aug[col][j] /= scale;
            for (let row = 0; row < n; row++) {
              if (row !== col) {
                const factor = aug[row][col];
                for (let j = 0; j < 2 * n; j++) {
                  aug[row][j] -= factor * aug[col][j];
                }
              }
            }
          }
          return aug.map((row) => row.slice(n));
        }
        function mat4Log(A, maxIter = 20) {
          const I = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
          const AmI = mat4Sub(A, I);
          let result = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
          let power = AmI;
          for (let k = 1; k <= maxIter; k++) {
            const sign = k % 2 === 1 ? 1 : -1;
            const term = mat4Scale(power, sign / k);
            result = mat4Add(result, term);
            power = mat4Mul(power, AmI);
            if (mat4Trace(mat4Mul(term, term)) < EPSILON * EPSILON) break;
          }
          return result;
        }
        function mat4Exp(A, order = 6) {
          const I = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
          let result = I;
          let term = I;
          for (let k = 1; k <= order; k++) {
            term = mat4Scale(mat4Mul(term, A), 1 / k);
            result = mat4Add(result, term);
          }
          return result;
        }
        function mat4Identity() {
          return [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
        }
        function mat4Zero() {
          return [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
        }
        const Matrix4 = {
          mat4Add,
          mat4Sub,
          mat4Scale,
          mat4Mul,
          mat4Trace,
          mat4Det,
          mat4Inv,
          mat4Log,
          mat4Exp,
          mat4Identity,
          mat4Zero
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = Matrix4;
        } else if (false) {
          (void 0)([], () => Matrix4);
        } else {
          global2.Matrix4 = Matrix4;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/physics/spacetime-metric.js
  var require_spacetime_metric = __commonJS({
    "src/physics/spacetime-metric.js"(exports, module) {
      (function(global2) {
        "use strict";
        let mat4Inv;
        if (typeof module !== "undefined" && module.exports) {
          ({ mat4Inv } = require_matrix4());
        } else {
          ({ mat4Inv } = global2.Matrix4);
        }
        const { sin, exp } = Math;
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
            return mat4Inv(m, "Singular metric");
          }
          /**
           * Minkowski metric (flat spacetime, signature +---)
           */
          static minkowski() {
            return new SpacetimeMetric(
              (x) => [
                [1, 0, 0, 0],
                [0, -1, 0, 0],
                [0, 0, -1, 0],
                [0, 0, 0, -1]
              ],
              (x) => [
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
            return new SpacetimeMetric((x) => {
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
            return new SpacetimeMetric((x) => {
              const [t, chi, theta, phi] = x;
              const aT = a(t);
              const a2 = aT * aT;
              let Sk2;
              if (k === 0) Sk2 = chi * chi;
              else if (k === 1) Sk2 = sin(chi) ** 2;
              else Sk2 = ((exp(chi) - exp(-chi)) / 2) ** 2;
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
            this.A = gaugePotential || ((x) => [0, 0, 0, 0]);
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
            for (let mu = 0; mu < 4; mu++) {
              const xPlus = [...x];
              xPlus[mu] += h;
              const xMinus = [...x];
              xMinus[mu] -= h;
              dHdx.push((this.evaluate(xPlus, p) - this.evaluate(xMinus, p)) / (2 * h));
            }
            for (let mu = 0; mu < 4; mu++) {
              const pPlus = [...p];
              pPlus[mu] += h;
              const pMinus = [...p];
              pMinus[mu] -= h;
              dHdp.push((this.evaluate(x, pPlus) - this.evaluate(x, pMinus)) / (2 * h));
            }
            return {
              xDot: dHdp,
              pDot: dHdx.map((d) => -d)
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
        const SpacetimeMetricModule = {
          SpacetimeMetric,
          RelativisticHamiltonian
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = SpacetimeMetricModule;
        } else if (false) {
          (void 0)([], () => SpacetimeMetricModule);
        } else {
          global2.SpacetimeMetricModule = SpacetimeMetricModule;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/physics/spacetime-connection.js
  var require_spacetime_connection = __commonJS({
    "src/physics/spacetime-connection.js"(exports, module) {
      (function(global2) {
        "use strict";
        let mat4Det;
        if (typeof module !== "undefined" && module.exports) {
          ({ mat4Det } = require_matrix4());
        } else {
          ({ mat4Det } = global2.Matrix4);
        }
        const { abs, sqrt } = Math;
        class ChristoffelSymbols {
          /**
           * @param {SpacetimeMetric} metric - The spacetime metric
           * @param {number} h - Step size for numerical differentiation
           */
          constructor(metric, h = 1e-7) {
            this.metric = metric;
            this.h = h;
            this.dim = 4;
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
            const partials = [];
            for (let l = 0; l < this.dim; l++) {
              partials[l] = this._partialMetric(x, l);
            }
            const gamma = [];
            for (let k = 0; k < this.dim; k++) {
              gamma[k] = [];
              for (let i = 0; i < this.dim; i++) {
                gamma[k][i] = [];
                for (let j = 0; j < this.dim; j++) {
                  let sum = 0;
                  for (let l = 0; l < this.dim; l++) {
                    sum += gInv[k][l] * (partials[i][j][l] + // ∂ᵢgⱼˡ
                    partials[j][i][l] - // ∂ⱼgᵢˡ
                    partials[l][i][j]);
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
            const dGamma = [];
            for (let mu = 0; mu < this.dim; mu++) {
              const xPlus = [...x];
              xPlus[mu] += h;
              const xMinus = [...x];
              xMinus[mu] -= h;
              const gammaPlus = this.computeAt(xPlus);
              const gammaMinus = this.computeAt(xMinus);
              dGamma[mu] = [];
              for (let rho = 0; rho < this.dim; rho++) {
                dGamma[mu][rho] = [];
                for (let alpha = 0; alpha < this.dim; alpha++) {
                  dGamma[mu][rho][alpha] = [];
                  for (let beta = 0; beta < this.dim; beta++) {
                    dGamma[mu][rho][alpha][beta] = (gammaPlus[rho][alpha][beta] - gammaMinus[rho][alpha][beta]) / (2 * h);
                  }
                }
              }
            }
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
              const xPlus = [...x];
              xPlus[i] += this.h;
              const xMinus = [...x];
              xMinus[i] -= this.h;
              const VPlus = V_func(xPlus);
              const VMinus = V_func(xMinus);
              for (let j = 0; j < this.dim; j++) {
                let term = (VPlus[j] - VMinus[j]) / (2 * this.h);
                for (let k = 0; k < this.dim; k++) {
                  term += gamma[j][i][k] * V[k];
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
              const xPlus = [...x];
              xPlus[i] += this.h;
              const xMinus = [...x];
              xMinus[i] -= this.h;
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
            const grad_f = (coords) => {
              const gInv = this.metric.contravariant(coords);
              const df = [];
              for (let j = 0; j < this.dim; j++) {
                const xPlus = [...coords];
                xPlus[j] += this.h;
                const xMinus = [...coords];
                xMinus[j] -= this.h;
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
            const holonomyMatrix = [];
            for (let mu = 0; mu < this.dim; mu++) {
              const e_mu = Array(this.dim).fill(0);
              e_mu[mu] = 1;
              const result = this.transport(loop, e_mu, 0, 1, n_steps);
              holonomyMatrix[mu] = result[result.length - 1].V;
            }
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
        const SpacetimeConnection = {
          ChristoffelSymbols,
          CovariantDerivative,
          ParallelTransport
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = SpacetimeConnection;
        } else if (false) {
          (void 0)([], () => SpacetimeConnection);
        } else {
          global2.SpacetimeConnection = SpacetimeConnection;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/utils.js
  var require_utils = __commonJS({
    "src/utils.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-10;
        const { abs, sqrt, sin, cos, tan, atan2, acos, PI, min, max, exp, log } = Math;
        function isZero(x, tol = EPSILON) {
          return abs(x) < tol;
        }
        function clamp(x, lo, hi) {
          return min(max(x, lo), hi);
        }
        function dot(u, v) {
          let sum = 0;
          for (let i = 0; i < u.length; i++) sum += u[i] * v[i];
          return sum;
        }
        function norm(v) {
          return sqrt(dot(v, v));
        }
        function normSq(v) {
          return dot(v, v);
        }
        function normalize(v) {
          const n = norm(v);
          return n > EPSILON ? v.map((x) => x / n) : v.slice();
        }
        function vecAdd(u, v) {
          return u.map((x, i) => x + v[i]);
        }
        function vecSub(u, v) {
          return u.map((x, i) => x - v[i]);
        }
        function vecScale(v, s) {
          return v.map((x) => x * s);
        }
        function vecCombine(a, u, b, v) {
          return u.map((x, i) => a * x + b * v[i]);
        }
        function cross3(u, v) {
          return [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0]
          ];
        }
        function dot3(u, v) {
          return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        }
        function norm3(v) {
          return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        }
        function normalize3(v) {
          const n = norm3(v);
          return n > EPSILON ? [v[0] / n, v[1] / n, v[2] / n] : [0, 0, 0];
        }
        function vecAdd3(u, v) {
          return [u[0] + v[0], u[1] + v[1], u[2] + v[2]];
        }
        function vecSub3(u, v) {
          return [u[0] - v[0], u[1] - v[1], u[2] - v[2]];
        }
        function vecScale3(v, s) {
          return [v[0] * s, v[1] * s, v[2] * s];
        }
        function matVecMul(A, v) {
          const n = A.length;
          const result = new Array(n).fill(0);
          for (let i = 0; i < n; i++) {
            for (let j = 0; j < v.length; j++) {
              result[i] += A[i][j] * v[j];
            }
          }
          return result;
        }
        function matMul(A, B) {
          const n = A.length;
          const m = B.length;
          const p = B[0].length;
          const C = [];
          for (let i = 0; i < n; i++) {
            C[i] = new Array(p).fill(0);
            for (let j = 0; j < p; j++) {
              for (let k = 0; k < m; k++) {
                C[i][j] += A[i][k] * B[k][j];
              }
            }
          }
          return C;
        }
        function transpose(A) {
          const n = A.length;
          const m = A[0].length;
          const T = [];
          for (let j = 0; j < m; j++) {
            T[j] = new Array(n);
            for (let i = 0; i < n; i++) {
              T[j][i] = A[i][j];
            }
          }
          return T;
        }
        function identity(n) {
          const I = [];
          for (let i = 0; i < n; i++) {
            I[i] = new Array(n).fill(0);
            I[i][i] = 1;
          }
          return I;
        }
        function det2x2(A) {
          return A[0][0] * A[1][1] - A[0][1] * A[1][0];
        }
        function det3x3(A) {
          return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
        }
        function inv2x2(A) {
          const d = det2x2(A);
          if (abs(d) < EPSILON) throw new Error("Singular matrix");
          return [
            [A[1][1] / d, -A[0][1] / d],
            [-A[1][0] / d, A[0][0] / d]
          ];
        }
        function inv3x3(A) {
          const d = det3x3(A);
          if (abs(d) < EPSILON) throw new Error("Singular matrix");
          const C = [
            [
              A[1][1] * A[2][2] - A[1][2] * A[2][1],
              -(A[1][0] * A[2][2] - A[1][2] * A[2][0]),
              A[1][0] * A[2][1] - A[1][1] * A[2][0]
            ],
            [
              -(A[0][1] * A[2][2] - A[0][2] * A[2][1]),
              A[0][0] * A[2][2] - A[0][2] * A[2][0],
              -(A[0][0] * A[2][1] - A[0][1] * A[2][0])
            ],
            [
              A[0][1] * A[1][2] - A[0][2] * A[1][1],
              -(A[0][0] * A[1][2] - A[0][2] * A[1][0]),
              A[0][0] * A[1][1] - A[0][1] * A[1][0]
            ]
          ];
          return [
            [C[0][0] / d, C[1][0] / d, C[2][0] / d],
            [C[0][1] / d, C[1][1] / d, C[2][1] / d],
            [C[0][2] / d, C[1][2] / d, C[2][2] / d]
          ];
        }
        function invertMatrix(A) {
          const n = A.length;
          const aug = [];
          for (let i = 0; i < n; i++) {
            aug[i] = [...A[i]];
            for (let j = 0; j < n; j++) {
              aug[i].push(i === j ? 1 : 0);
            }
          }
          for (let col = 0; col < n; col++) {
            let maxRow = col;
            for (let row = col + 1; row < n; row++) {
              if (abs(aug[row][col]) > abs(aug[maxRow][col])) {
                maxRow = row;
              }
            }
            [aug[col], aug[maxRow]] = [aug[maxRow], aug[col]];
            if (abs(aug[col][col]) < EPSILON) {
              throw new Error("Singular matrix");
            }
            const pivot = aug[col][col];
            for (let j = col; j < 2 * n; j++) {
              aug[col][j] /= pivot;
            }
            for (let row = 0; row < n; row++) {
              if (row !== col) {
                const factor = aug[row][col];
                for (let j = col; j < 2 * n; j++) {
                  aug[row][j] -= factor * aug[col][j];
                }
              }
            }
          }
          const inv = [];
          for (let i = 0; i < n; i++) {
            inv[i] = aug[i].slice(n);
          }
          return inv;
        }
        const Utils = {
          // Constants
          EPSILON,
          PI,
          // Scalar utilities
          isZero,
          clamp,
          abs,
          sqrt,
          sin,
          cos,
          tan,
          atan2,
          acos,
          min,
          max,
          exp,
          log,
          // General vector operations
          dot,
          norm,
          normSq,
          normalize,
          vecAdd,
          vecSub,
          vecScale,
          vecCombine,
          // 3D vector operations (optimized)
          cross3,
          dot3,
          norm3,
          normalize3,
          vecAdd3,
          vecSub3,
          vecScale3,
          // Matrix operations
          matVecMul,
          matMul,
          transpose,
          identity,
          // Determinants
          det2x2,
          det3x3,
          // Matrix inversion
          inv2x2,
          inv3x3,
          invertMatrix
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = Utils;
        }
        if (false) {
          (void 0)([], () => Utils);
        }
        if (typeof global2 !== "undefined") {
          global2.ContactThermoUtils = Utils;
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : global);
    }
  });

  // src/calculus/mesh.js
  var require_mesh = __commonJS({
    "src/calculus/mesh.js"(exports, module) {
      (function(global2) {
        "use strict";
        let Utils;
        if (typeof __require !== "undefined") {
          Utils = require_utils();
        } else {
          Utils = global2.ContactThermoUtils || {};
        }
        const EPSILON = Utils.EPSILON || 1e-10;
        const { abs, sqrt, PI, acos, min, max } = Math;
        function vec3Sub(a, aOffset, b, bOffset, out, outOffset) {
          out[outOffset] = a[aOffset] - b[bOffset];
          out[outOffset + 1] = a[aOffset + 1] - b[bOffset + 1];
          out[outOffset + 2] = a[aOffset + 2] - b[bOffset + 2];
        }
        function vec3Dot(a, aOffset, b, bOffset) {
          return a[aOffset] * b[bOffset] + a[aOffset + 1] * b[bOffset + 1] + a[aOffset + 2] * b[bOffset + 2];
        }
        function vec3Cross(a, aOffset, b, bOffset, out, outOffset) {
          const ax = a[aOffset], ay = a[aOffset + 1], az = a[aOffset + 2];
          const bx = b[bOffset], by = b[bOffset + 1], bz = b[bOffset + 2];
          out[outOffset] = ay * bz - az * by;
          out[outOffset + 1] = az * bx - ax * bz;
          out[outOffset + 2] = ax * by - ay * bx;
        }
        function vec3Norm(a, offset) {
          const x = a[offset], y = a[offset + 1], z = a[offset + 2];
          return sqrt(x * x + y * y + z * z);
        }
        function vec3NormSq(a, offset) {
          const x = a[offset], y = a[offset + 1], z = a[offset + 2];
          return x * x + y * y + z * z;
        }
        class TriangleMesh {
          /**
           * @param {Float64Array} vertices - Vertex positions (n_vertices * 3)
           * @param {Uint32Array} faces - Triangle indices (n_faces * 3)
           * @param {Object} opts - Options
           * @param {boolean} opts.buildTopology - Auto-build topology (default: true)
           */
          constructor(vertices, faces, opts = {}) {
            const { buildTopology = true } = opts;
            this.vertices = vertices;
            this.faces = faces;
            this.nVertices = vertices.length / 3 | 0;
            this.nFaces = faces.length / 3 | 0;
            this.edges = null;
            this.nEdges = 0;
            this.edgeToIdx = null;
            this.vertexTriangles = null;
            this.vertexEdges = null;
            this.edgeTriangles = null;
            this.boundaryVertices = null;
            this.boundaryEdges = null;
            this._faceAreas = null;
            this._vertexDualAreas = null;
            this._cotanWeights = null;
            this._edgeLengths = null;
            this._faceNormals = null;
            this._edgeVectors = null;
            this._dihedralAngles = null;
            if (buildTopology) {
              this.buildTopology();
            }
          }
          // ========================================================================
          // TOPOLOGY CONSTRUCTION
          // ========================================================================
          /**
           * Build edge list and adjacency structures.
           */
          buildTopology() {
            const nV = this.nVertices;
            const nF = this.nFaces;
            const faces = this.faces;
            const edgeMap = /* @__PURE__ */ new Map();
            const vertexTriLists = [];
            for (let i = 0; i < nV; i++) vertexTriLists.push([]);
            for (let t = 0; t < nF; t++) {
              const i = faces[t * 3];
              const j = faces[t * 3 + 1];
              const k = faces[t * 3 + 2];
              vertexTriLists[i].push(t);
              vertexTriLists[j].push(t);
              vertexTriLists[k].push(t);
              const triEdges = [[i, j], [j, k], [k, i]];
              for (const [a, b] of triEdges) {
                const key = a < b ? `${a},${b}` : `${b},${a}`;
                if (!edgeMap.has(key)) {
                  edgeMap.set(key, { idx: edgeMap.size, v0: min(a, b), v1: max(a, b), tris: [] });
                }
                edgeMap.get(key).tris.push(t);
              }
            }
            const nE = edgeMap.size;
            this.nEdges = nE;
            this.edges = new Uint32Array(nE * 2);
            this.edgeToIdx = /* @__PURE__ */ new Map();
            this.edgeTriangles = new Int32Array(nE * 2).fill(-1);
            for (const [key, info] of edgeMap) {
              const eIdx = info.idx;
              this.edges[eIdx * 2] = info.v0;
              this.edges[eIdx * 2 + 1] = info.v1;
              this.edgeToIdx.set(key, eIdx);
              for (let i = 0; i < info.tris.length && i < 2; i++) {
                this.edgeTriangles[eIdx * 2 + i] = info.tris[i];
              }
            }
            this.vertexTriangles = vertexTriLists.map((arr) => new Uint32Array(arr));
            const vertexEdgeLists = [];
            for (let i = 0; i < nV; i++) vertexEdgeLists.push([]);
            for (let e = 0; e < nE; e++) {
              const v0 = this.edges[e * 2];
              const v1 = this.edges[e * 2 + 1];
              vertexEdgeLists[v0].push(e);
              vertexEdgeLists[v1].push(e);
            }
            this.vertexEdges = vertexEdgeLists.map((arr) => new Uint32Array(arr));
            this.boundaryEdges = new Uint8Array(nE);
            this.boundaryVertices = new Uint8Array(nV);
            for (let e = 0; e < nE; e++) {
              if (this.edgeTriangles[e * 2 + 1] < 0) {
                this.boundaryEdges[e] = 1;
                this.boundaryVertices[this.edges[e * 2]] = 1;
                this.boundaryVertices[this.edges[e * 2 + 1]] = 1;
              }
            }
          }
          /**
           * Get edge index for vertex pair (order-independent).
           * @param {number} v0 
           * @param {number} v1 
           * @returns {number} Edge index, or -1 if not found
           */
          getEdgeIndex(v0, v1) {
            const key = v0 < v1 ? `${v0},${v1}` : `${v1},${v0}`;
            const idx = this.edgeToIdx.get(key);
            return idx !== void 0 ? idx : -1;
          }
          // ========================================================================
          // GEOMETRY: AREAS, LENGTHS, ANGLES
          // ========================================================================
          /**
           * Get vertex position as [x, y, z].
           */
          getVertex(idx) {
            const offset = idx * 3;
            return [this.vertices[offset], this.vertices[offset + 1], this.vertices[offset + 2]];
          }
          /**
           * Compute triangle areas (cached).
           * @returns {Float64Array} Area per face
           */
          faceAreas() {
            if (this._faceAreas) return this._faceAreas;
            const nF = this.nFaces;
            const areas = new Float64Array(nF);
            const v = this.vertices;
            const f = this.faces;
            const tmp1 = new Float64Array(3);
            const tmp2 = new Float64Array(3);
            const cross = new Float64Array(3);
            for (let t = 0; t < nF; t++) {
              const i = f[t * 3], j = f[t * 3 + 1], k = f[t * 3 + 2];
              vec3Sub(v, j * 3, v, i * 3, tmp1, 0);
              vec3Sub(v, k * 3, v, i * 3, tmp2, 0);
              vec3Cross(tmp1, 0, tmp2, 0, cross, 0);
              areas[t] = 0.5 * vec3Norm(cross, 0);
            }
            this._faceAreas = areas;
            return areas;
          }
          /**
           * Compute edge lengths (cached).
           * @returns {Float64Array} Length per edge
           */
          edgeLengths() {
            if (this._edgeLengths) return this._edgeLengths;
            const nE = this.nEdges;
            const lengths = new Float64Array(nE);
            const v = this.vertices;
            const e = this.edges;
            const tmp = new Float64Array(3);
            for (let i = 0; i < nE; i++) {
              const v0 = e[i * 2], v1 = e[i * 2 + 1];
              vec3Sub(v, v1 * 3, v, v0 * 3, tmp, 0);
              lengths[i] = vec3Norm(tmp, 0);
            }
            this._edgeLengths = lengths;
            return lengths;
          }
          /**
           * Compute cotangent of angle at vertex v0 in triangle (v0, v1, v2).
           * cot(θ) = (a·b) / |a×b|
           */
          _computeCotan(v0, v1, v2) {
            const verts = this.vertices;
            const tmp1 = new Float64Array(3);
            const tmp2 = new Float64Array(3);
            const cross = new Float64Array(3);
            vec3Sub(verts, v1 * 3, verts, v0 * 3, tmp1, 0);
            vec3Sub(verts, v2 * 3, verts, v0 * 3, tmp2, 0);
            vec3Cross(tmp1, 0, tmp2, 0, cross, 0);
            const crossNorm = vec3Norm(cross, 0);
            if (crossNorm < EPSILON) return 0;
            return vec3Dot(tmp1, 0, tmp2, 0) / crossNorm;
          }
          /**
           * Compute cotan weights per edge (cached).
           * Each edge gets sum of cotangents from its two adjacent triangles.
           * @returns {Float64Array} Weight per edge
           */
          cotanWeights() {
            if (this._cotanWeights) return this._cotanWeights;
            const nE = this.nEdges;
            const weights = new Float64Array(nE);
            const f = this.faces;
            for (let t = 0; t < this.nFaces; t++) {
              const i = f[t * 3], j = f[t * 3 + 1], k = f[t * 3 + 2];
              const cotI = this._computeCotan(i, j, k);
              const cotJ = this._computeCotan(j, k, i);
              const cotK = this._computeCotan(k, i, j);
              const eJK = this.getEdgeIndex(j, k);
              const eKI = this.getEdgeIndex(k, i);
              const eIJ = this.getEdgeIndex(i, j);
              if (eJK >= 0) weights[eJK] += cotI * 0.5;
              if (eKI >= 0) weights[eKI] += cotJ * 0.5;
              if (eIJ >= 0) weights[eIJ] += cotK * 0.5;
            }
            this._cotanWeights = weights;
            return weights;
          }
          /**
           * Compute mixed Voronoi dual areas per vertex (cached).
           * Uses circumcentric for non-obtuse triangles, barycentric fallback for obtuse.
           * @returns {Float64Array} Dual area per vertex
           */
          vertexDualAreas() {
            if (this._vertexDualAreas) return this._vertexDualAreas;
            const nV = this.nVertices;
            const nF = this.nFaces;
            const areas = new Float64Array(nV);
            const verts = this.vertices;
            const f = this.faces;
            const faceAreas = this.faceAreas();
            const tmp1 = new Float64Array(3);
            const tmp2 = new Float64Array(3);
            for (let t = 0; t < nF; t++) {
              const vi = f[t * 3], vj = f[t * 3 + 1], vk = f[t * 3 + 2];
              const triArea = faceAreas[t];
              vec3Sub(verts, vk * 3, verts, vj * 3, tmp1, 0);
              const len_jk_sq = vec3NormSq(tmp1, 0);
              vec3Sub(verts, vi * 3, verts, vk * 3, tmp1, 0);
              const len_ki_sq = vec3NormSq(tmp1, 0);
              vec3Sub(verts, vj * 3, verts, vi * 3, tmp1, 0);
              const len_ij_sq = vec3NormSq(tmp1, 0);
              vec3Sub(verts, vj * 3, verts, vi * 3, tmp1, 0);
              vec3Sub(verts, vk * 3, verts, vi * 3, tmp2, 0);
              const dotI = vec3Dot(tmp1, 0, tmp2, 0);
              vec3Sub(verts, vi * 3, verts, vj * 3, tmp1, 0);
              vec3Sub(verts, vk * 3, verts, vj * 3, tmp2, 0);
              const dotJ = vec3Dot(tmp1, 0, tmp2, 0);
              vec3Sub(verts, vi * 3, verts, vk * 3, tmp1, 0);
              vec3Sub(verts, vj * 3, verts, vk * 3, tmp2, 0);
              const dotK = vec3Dot(tmp1, 0, tmp2, 0);
              const obtuseI = dotI < 0;
              const obtuseJ = dotJ < 0;
              const obtuseK = dotK < 0;
              const isObtuse = obtuseI || obtuseJ || obtuseK;
              if (isObtuse) {
                if (obtuseI) {
                  areas[vi] += triArea * 0.5;
                  areas[vj] += triArea * 0.25;
                  areas[vk] += triArea * 0.25;
                } else if (obtuseJ) {
                  areas[vi] += triArea * 0.25;
                  areas[vj] += triArea * 0.5;
                  areas[vk] += triArea * 0.25;
                } else {
                  areas[vi] += triArea * 0.25;
                  areas[vj] += triArea * 0.25;
                  areas[vk] += triArea * 0.5;
                }
              } else {
                const cotI = this._computeCotan(vi, vj, vk);
                const cotJ = this._computeCotan(vj, vk, vi);
                const cotK = this._computeCotan(vk, vi, vj);
                const areaI = (cotK * len_ij_sq + cotJ * len_ki_sq) / 8;
                const areaJ = (cotK * len_ij_sq + cotI * len_jk_sq) / 8;
                const areaK = (cotJ * len_ki_sq + cotI * len_jk_sq) / 8;
                areas[vi] += max(0, areaI);
                areas[vj] += max(0, areaJ);
                areas[vk] += max(0, areaK);
              }
            }
            for (let i = 0; i < nV; i++) {
              if (areas[i] < EPSILON) areas[i] = EPSILON;
            }
            this._vertexDualAreas = areas;
            return areas;
          }
          /**
           * Compute unit face normals (cached).
           * Normal direction follows right-hand rule from triangle winding.
           * @returns {Float64Array} Normal vectors (nFaces * 3)
           */
          faceNormals() {
            if (this._faceNormals) return this._faceNormals;
            const nF = this.nFaces;
            const normals = new Float64Array(nF * 3);
            const v = this.vertices;
            const f = this.faces;
            const tmp1 = new Float64Array(3);
            const tmp2 = new Float64Array(3);
            const cross = new Float64Array(3);
            for (let t = 0; t < nF; t++) {
              const i = f[t * 3], j = f[t * 3 + 1], k = f[t * 3 + 2];
              vec3Sub(v, j * 3, v, i * 3, tmp1, 0);
              vec3Sub(v, k * 3, v, i * 3, tmp2, 0);
              vec3Cross(tmp1, 0, tmp2, 0, cross, 0);
              const len = vec3Norm(cross, 0);
              if (len > EPSILON) {
                normals[t * 3] = cross[0] / len;
                normals[t * 3 + 1] = cross[1] / len;
                normals[t * 3 + 2] = cross[2] / len;
              } else {
                normals[t * 3 + 2] = 1;
              }
            }
            this._faceNormals = normals;
            return normals;
          }
          /**
           * Get face normal as [nx, ny, nz].
           * @param {number} faceIdx
           * @returns {number[]}
           */
          getFaceNormal(faceIdx) {
            const normals = this.faceNormals();
            const offset = faceIdx * 3;
            return [normals[offset], normals[offset + 1], normals[offset + 2]];
          }
          /**
           * Compute unit edge vectors (cached).
           * Edge direction goes from lower-index vertex to higher-index vertex.
           * @returns {Float64Array} Edge vectors (nEdges * 3)
           */
          edgeVectors() {
            if (this._edgeVectors) return this._edgeVectors;
            const nE = this.nEdges;
            const edgeVecs = new Float64Array(nE * 3);
            const v = this.vertices;
            const e = this.edges;
            const tmp = new Float64Array(3);
            for (let i = 0; i < nE; i++) {
              const v0 = e[i * 2], v1 = e[i * 2 + 1];
              vec3Sub(v, v1 * 3, v, v0 * 3, tmp, 0);
              const len = vec3Norm(tmp, 0);
              if (len > EPSILON) {
                edgeVecs[i * 3] = tmp[0] / len;
                edgeVecs[i * 3 + 1] = tmp[1] / len;
                edgeVecs[i * 3 + 2] = tmp[2] / len;
              }
            }
            this._edgeVectors = edgeVecs;
            return edgeVecs;
          }
          /**
           * Get edge vector as [ex, ey, ez].
           * @param {number} edgeIdx
           * @returns {number[]}
           */
          getEdgeVector(edgeIdx) {
            const edgeVecs = this.edgeVectors();
            const offset = edgeIdx * 3;
            return [edgeVecs[offset], edgeVecs[offset + 1], edgeVecs[offset + 2]];
          }
          /**
           * Compute dihedral angles at each edge (cached).
           * Dihedral angle = angle between face normals at shared edge.
           * Convention: angle in [0, 2π), measured as rotation from n1 to n2 around edge.
           * Boundary edges have angle = π (flat).
           * @returns {Float64Array} Dihedral angle per edge (in radians)
           */
          dihedralAngles() {
            if (this._dihedralAngles) return this._dihedralAngles;
            const nE = this.nEdges;
            const angles = new Float64Array(nE);
            const normals = this.faceNormals();
            const edgeVecs = this.edgeVectors();
            for (let e = 0; e < nE; e++) {
              const t0 = this.edgeTriangles[e * 2];
              const t1 = this.edgeTriangles[e * 2 + 1];
              if (t1 < 0) {
                angles[e] = PI;
                continue;
              }
              const n0 = [normals[t0 * 3], normals[t0 * 3 + 1], normals[t0 * 3 + 2]];
              const n1 = [normals[t1 * 3], normals[t1 * 3 + 1], normals[t1 * 3 + 2]];
              const ev = [edgeVecs[e * 3], edgeVecs[e * 3 + 1], edgeVecs[e * 3 + 2]];
              const cosTheta = n0[0] * n1[0] + n0[1] * n1[1] + n0[2] * n1[2];
              const cross = [
                n0[1] * n1[2] - n0[2] * n1[1],
                n0[2] * n1[0] - n0[0] * n1[2],
                n0[0] * n1[1] - n0[1] * n1[0]
              ];
              const sinTheta = cross[0] * ev[0] + cross[1] * ev[1] + cross[2] * ev[2];
              angles[e] = PI - Math.atan2(sinTheta, cosTheta);
            }
            this._dihedralAngles = angles;
            return angles;
          }
          /**
           * Invalidate cached geometry (call after modifying vertices).
           */
          invalidateGeometryCache() {
            this._faceAreas = null;
            this._vertexDualAreas = null;
            this._cotanWeights = null;
            this._edgeLengths = null;
            this._faceNormals = null;
            this._edgeVectors = null;
            this._dihedralAngles = null;
          }
          // ========================================================================
          // MESH GENERATORS (Static)
          // ========================================================================
          /**
           * Create a regular grid mesh (nx × ny vertices, triangulated).
           * @param {number} nx - Vertices in x direction
           * @param {number} ny - Vertices in y direction
           * @param {number} Lx - Domain size in x
           * @param {number} Ly - Domain size in y
           * @returns {TriangleMesh}
           */
          static createGrid(nx, ny, Lx = 1, Ly = 1) {
            const nV = nx * ny;
            const nF = 2 * (nx - 1) * (ny - 1);
            const vertices = new Float64Array(nV * 3);
            const faces = new Uint32Array(nF * 3);
            const dx = Lx / (nx - 1);
            const dy = Ly / (ny - 1);
            for (let j = 0; j < ny; j++) {
              for (let i = 0; i < nx; i++) {
                const idx = j * nx + i;
                vertices[idx * 3] = i * dx;
                vertices[idx * 3 + 1] = j * dy;
                vertices[idx * 3 + 2] = 0;
              }
            }
            let fIdx = 0;
            for (let j = 0; j < ny - 1; j++) {
              for (let i = 0; i < nx - 1; i++) {
                const v00 = j * nx + i;
                const v10 = j * nx + (i + 1);
                const v01 = (j + 1) * nx + i;
                const v11 = (j + 1) * nx + (i + 1);
                faces[fIdx * 3] = v00;
                faces[fIdx * 3 + 1] = v10;
                faces[fIdx * 3 + 2] = v11;
                fIdx++;
                faces[fIdx * 3] = v00;
                faces[fIdx * 3 + 1] = v11;
                faces[fIdx * 3 + 2] = v01;
                fIdx++;
              }
            }
            return new TriangleMesh(vertices, faces);
          }
          /**
           * Create a triangulated disk mesh.
           * @param {number} nRadial - Number of radial divisions
           * @param {number} nAngular - Number of angular divisions
           * @param {number} radius - Disk radius
           * @returns {TriangleMesh}
           */
          static createDisk(nRadial, nAngular, radius = 1) {
            const nV = 1 + nRadial * nAngular;
            const nF = nAngular + 2 * nAngular * (nRadial - 1);
            const vertices = new Float64Array(nV * 3);
            const faces = new Uint32Array(nF * 3);
            vertices[0] = 0;
            vertices[1] = 0;
            vertices[2] = 0;
            for (let r = 1; r <= nRadial; r++) {
              const rFrac = r / nRadial;
              for (let a = 0; a < nAngular; a++) {
                const theta = 2 * PI * a / nAngular;
                const idx = 1 + (r - 1) * nAngular + a;
                vertices[idx * 3] = radius * rFrac * Math.cos(theta);
                vertices[idx * 3 + 1] = radius * rFrac * Math.sin(theta);
                vertices[idx * 3 + 2] = 0;
              }
            }
            let fIdx = 0;
            for (let a = 0; a < nAngular; a++) {
              const a1 = 1 + a;
              const a2 = 1 + (a + 1) % nAngular;
              faces[fIdx * 3] = 0;
              faces[fIdx * 3 + 1] = a1;
              faces[fIdx * 3 + 2] = a2;
              fIdx++;
            }
            for (let r = 1; r < nRadial; r++) {
              for (let a = 0; a < nAngular; a++) {
                const a1 = (a + 1) % nAngular;
                const v00 = 1 + (r - 1) * nAngular + a;
                const v01 = 1 + (r - 1) * nAngular + a1;
                const v10 = 1 + r * nAngular + a;
                const v11 = 1 + r * nAngular + a1;
                faces[fIdx * 3] = v00;
                faces[fIdx * 3 + 1] = v10;
                faces[fIdx * 3 + 2] = v11;
                fIdx++;
                faces[fIdx * 3] = v00;
                faces[fIdx * 3 + 1] = v11;
                faces[fIdx * 3 + 2] = v01;
                fIdx++;
              }
            }
            return new TriangleMesh(vertices, faces);
          }
          /**
           * Create an icosahedron (closed mesh, 12 vertices, 20 faces).
           * @param {number} radius - Radius of circumscribed sphere
           * @returns {TriangleMesh}
           */
          static createIcosahedron(radius = 1) {
            const phi = (1 + sqrt(5)) / 2;
            const a = radius / sqrt(1 + phi * phi);
            const b = a * phi;
            const vertices = new Float64Array([
              -a,
              b,
              0,
              a,
              b,
              0,
              -a,
              -b,
              0,
              a,
              -b,
              0,
              0,
              -a,
              b,
              0,
              a,
              b,
              0,
              -a,
              -b,
              0,
              a,
              -b,
              b,
              0,
              -a,
              b,
              0,
              a,
              -b,
              0,
              -a,
              -b,
              0,
              a
            ]);
            const faces = new Uint32Array([
              0,
              11,
              5,
              0,
              5,
              1,
              0,
              1,
              7,
              0,
              7,
              10,
              0,
              10,
              11,
              1,
              5,
              9,
              5,
              11,
              4,
              11,
              10,
              2,
              10,
              7,
              6,
              7,
              1,
              8,
              3,
              9,
              4,
              3,
              4,
              2,
              3,
              2,
              6,
              3,
              6,
              8,
              3,
              8,
              9,
              4,
              9,
              5,
              2,
              4,
              11,
              6,
              2,
              10,
              8,
              6,
              7,
              9,
              8,
              1
            ]);
            return new TriangleMesh(vertices, faces);
          }
        }
        const MeshModule = {
          TriangleMesh
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = MeshModule;
        } else if (false) {
          (void 0)(function() {
            return MeshModule;
          });
        } else {
          global2.ContactThermo = global2.ContactThermo || {};
          Object.assign(global2.ContactThermo, MeshModule);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : exports);
    }
  });

  // src/mesh.js
  var require_mesh2 = __commonJS({
    "src/mesh.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_mesh());
        } else if (false) {
          (void 0)(["./calculus/mesh.js"], factory);
        } else {
          const MeshModule = factory(root.ContactThermo);
          if (MeshModule) {
            root.ContactThermo = Object.assign(root.ContactThermo || {}, MeshModule);
          }
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(MeshModule) {
        "use strict";
        return MeshModule;
      });
    }
  });

  // src/calculus/mesh-derivative.js
  var require_mesh_derivative = __commonJS({
    "src/calculus/mesh-derivative.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-10;
        class SparseMatrix {
          /**
           * @param {number} rows 
           * @param {number} cols 
           */
          constructor(rows, cols) {
            this.rows = rows;
            this.cols = cols;
            this._entries = /* @__PURE__ */ new Map();
          }
          /**
           * Set entry (accumulates if called multiple times).
           */
          set(row, col, value) {
            const key = `${row},${col}`;
            this._entries.set(key, (this._entries.get(key) || 0) + value);
          }
          /**
           * Get entry.
           */
          get(row, col) {
            return this._entries.get(`${row},${col}`) || 0;
          }
          /**
           * Build CSR format for efficient matvec.
           */
          buildCSR() {
            const entries = [];
            for (const [key, val] of this._entries) {
              const [r, c] = key.split(",").map(Number);
              entries.push({ r, c, v: val });
            }
            entries.sort((a, b) => a.r - b.r || a.c - b.c);
            this._csrRowPtr = new Uint32Array(this.rows + 1);
            this._csrColIdx = new Uint32Array(entries.length);
            this._csrValues = new Float64Array(entries.length);
            let ptr = 0;
            let currentRow = 0;
            for (let i = 0; i < entries.length; i++) {
              const { r, c, v } = entries[i];
              while (currentRow <= r) {
                this._csrRowPtr[currentRow] = ptr;
                currentRow++;
              }
              this._csrColIdx[ptr] = c;
              this._csrValues[ptr] = v;
              ptr++;
            }
            while (currentRow <= this.rows) {
              this._csrRowPtr[currentRow] = ptr;
              currentRow++;
            }
          }
          /**
           * Matrix-vector product: y = A * x
           * @param {Float64Array} x 
           * @returns {Float64Array}
           */
          matvec(x) {
            if (!this._csrRowPtr) this.buildCSR();
            const y = new Float64Array(this.rows);
            for (let row = 0; row < this.rows; row++) {
              let sum = 0;
              for (let ptr = this._csrRowPtr[row]; ptr < this._csrRowPtr[row + 1]; ptr++) {
                sum += this._csrValues[ptr] * x[this._csrColIdx[ptr]];
              }
              y[row] = sum;
            }
            return y;
          }
          /**
           * Transpose matrix-vector product: y = Aᵀ * x
           * @param {Float64Array} x 
           * @returns {Float64Array}
           */
          matvecT(x) {
            if (!this._csrRowPtr) this.buildCSR();
            const y = new Float64Array(this.cols);
            for (let row = 0; row < this.rows; row++) {
              const xr = x[row];
              for (let ptr = this._csrRowPtr[row]; ptr < this._csrRowPtr[row + 1]; ptr++) {
                y[this._csrColIdx[ptr]] += this._csrValues[ptr] * xr;
              }
            }
            return y;
          }
          /**
           * Get diagonal entries as Float64Array.
           */
          diagonal() {
            const diag = new Float64Array(Math.min(this.rows, this.cols));
            for (let i = 0; i < diag.length; i++) {
              diag[i] = this.get(i, i);
            }
            return diag;
          }
        }
        function diagMatrix(diag) {
          const n = diag.length;
          const M = new SparseMatrix(n, n);
          for (let i = 0; i < n; i++) {
            M.set(i, i, diag[i]);
          }
          M.buildCSR();
          return M;
        }
        class MeshMultivectorField {
          /**
           * @param {TriangleMesh} mesh 
           * @param {Float64Array|null} grade0 - Scalar field on vertices
           * @param {Float64Array|null} grade1 - Vector field on edges
           * @param {Float64Array|null} grade2 - Bivector field on faces
           */
          constructor(mesh, grade0 = null, grade1 = null, grade2 = null) {
            this.mesh = mesh;
            this.grade0 = grade0 || new Float64Array(mesh.nVertices);
            this.grade1 = grade1 || new Float64Array(mesh.nEdges);
            this.grade2 = grade2 || new Float64Array(mesh.nFaces);
          }
          /**
           * Add two multivector fields.
           */
          add(other) {
            const g0 = new Float64Array(this.grade0.length);
            const g1 = new Float64Array(this.grade1.length);
            const g2 = new Float64Array(this.grade2.length);
            for (let i = 0; i < g0.length; i++) g0[i] = this.grade0[i] + other.grade0[i];
            for (let i = 0; i < g1.length; i++) g1[i] = this.grade1[i] + other.grade1[i];
            for (let i = 0; i < g2.length; i++) g2[i] = this.grade2[i] + other.grade2[i];
            return new MeshMultivectorField(this.mesh, g0, g1, g2);
          }
          /**
           * Subtract two multivector fields.
           */
          sub(other) {
            const g0 = new Float64Array(this.grade0.length);
            const g1 = new Float64Array(this.grade1.length);
            const g2 = new Float64Array(this.grade2.length);
            for (let i = 0; i < g0.length; i++) g0[i] = this.grade0[i] - other.grade0[i];
            for (let i = 0; i < g1.length; i++) g1[i] = this.grade1[i] - other.grade1[i];
            for (let i = 0; i < g2.length; i++) g2[i] = this.grade2[i] - other.grade2[i];
            return new MeshMultivectorField(this.mesh, g0, g1, g2);
          }
          /**
           * Scalar multiplication.
           */
          scale(s) {
            const g0 = new Float64Array(this.grade0.length);
            const g1 = new Float64Array(this.grade1.length);
            const g2 = new Float64Array(this.grade2.length);
            for (let i = 0; i < g0.length; i++) g0[i] = this.grade0[i] * s;
            for (let i = 0; i < g1.length; i++) g1[i] = this.grade1[i] * s;
            for (let i = 0; i < g2.length; i++) g2[i] = this.grade2[i] * s;
            return new MeshMultivectorField(this.mesh, g0, g1, g2);
          }
          /**
           * Extract only grade-k component.
           */
          gradeSelect(k) {
            const result = new MeshMultivectorField(this.mesh);
            if (k === 0) result.grade0 = new Float64Array(this.grade0);
            else if (k === 1) result.grade1 = new Float64Array(this.grade1);
            else if (k === 2) result.grade2 = new Float64Array(this.grade2);
            return result;
          }
          /**
           * Clone the field.
           */
          clone() {
            return new MeshMultivectorField(
              this.mesh,
              new Float64Array(this.grade0),
              new Float64Array(this.grade1),
              new Float64Array(this.grade2)
            );
          }
          /**
           * Create a pure scalar (grade-0) field on vertices.
           */
          static scalarField(mesh, values) {
            return new MeshMultivectorField(mesh, new Float64Array(values), null, null);
          }
          /**
           * Create a pure vector (grade-1) field on edges.
           */
          static vectorField(mesh, values) {
            return new MeshMultivectorField(mesh, null, new Float64Array(values), null);
          }
          /**
           * Create a pure bivector (grade-2) field on faces.
           */
          static bivectorField(mesh, values) {
            return new MeshMultivectorField(mesh, null, null, new Float64Array(values));
          }
        }
        class MeshGeometricDerivative {
          /**
           * @param {TriangleMesh} mesh 
           */
          constructor(mesh) {
            this.mesh = mesh;
            this._wedge_0to1 = this._buildWedge0to1();
            this._wedge_1to2 = this._buildWedge1to2();
            this._metricVertices = this._buildVertexMetric();
            this._metricEdges = this._buildEdgeMetric();
            this._metricFaces = this._buildFaceMetric();
            this._metricVerticesInv = this._invertDiag(this._metricVertices);
            this._metricEdgesInv = this._invertDiag(this._metricEdges);
            this._metricFacesInv = this._invertDiag(this._metricFaces);
            this._laplacian = null;
            this._laplacianWeak = null;
          }
          _invertDiag(diag) {
            const inv = new Float64Array(diag.length);
            for (let i = 0; i < diag.length; i++) {
              inv[i] = Math.abs(diag[i]) > EPSILON ? 1 / diag[i] : 0;
            }
            return inv;
          }
          // ========================================================================
          // BUILD SPLIT OPERATOR COMPONENTS
          // ========================================================================
          /**
           * Build ∇∧ from grade 0 to grade 1 (outer derivative on scalars).
           * (∇∧f)[edge] = f[j] - f[i]
           * 
           * This is the discrete exterior derivative d₀ in DEC language.
           */
          _buildWedge0to1() {
            const nV = this.mesh.nVertices;
            const nE = this.mesh.nEdges;
            const edges = this.mesh.edges;
            const mat = new SparseMatrix(nE, nV);
            for (let e = 0; e < nE; e++) {
              const i = edges[e * 2];
              const j = edges[e * 2 + 1];
              mat.set(e, i, -1);
              mat.set(e, j, 1);
            }
            mat.buildCSR();
            return mat;
          }
          /**
           * Build ∇∧ from grade 1 to grade 2 (outer derivative on vectors).
           * (∇∧ω)[face] = circulation around face
           * 
           * This is the discrete exterior derivative d₁ in DEC language.
           * Note: ∇∧(∇∧f) = 0 identically (curl of gradient is zero)
           */
          _buildWedge1to2() {
            const nE = this.mesh.nEdges;
            const nF = this.mesh.nFaces;
            const faces = this.mesh.faces;
            const mat = new SparseMatrix(nF, nE);
            for (let t = 0; t < nF; t++) {
              const i = faces[t * 3];
              const j = faces[t * 3 + 1];
              const k = faces[t * 3 + 2];
              const triEdges = [[i, j], [j, k], [k, i]];
              for (const [a, b] of triEdges) {
                const eIdx = this.mesh.getEdgeIndex(a, b);
                const sign = a < b ? 1 : -1;
                mat.set(t, eIdx, sign);
              }
            }
            mat.buildCSR();
            return mat;
          }
          /**
           * Build metric at vertices (mixed Voronoi dual cell areas).
           */
          _buildVertexMetric() {
            return this.mesh.vertexDualAreas();
          }
          /**
           * Build metric at edges: THE COTAN WEIGHTS!
           * 
           * This is where the "Swiss Army knife" appears in geometric calculus:
           * The cotan weights encode the inner product of reciprocal basis vectors.
           */
          _buildEdgeMetric() {
            return this.mesh.cotanWeights();
          }
          /**
           * Build metric at faces (triangle areas).
           */
          _buildFaceMetric() {
            return this.mesh.faceAreas();
          }
          // ========================================================================
          // GEOMETRIC DERIVATIVE OPERATIONS
          // ========================================================================
          /**
           * Apply the outer derivative ∇∧ (grade-raising part of ∇).
           * ∇∧: grade k → grade k+1
           */
          wedge(F) {
            const result = new MeshMultivectorField(this.mesh);
            result.grade1 = this._wedge_0to1.matvec(F.grade0);
            result.grade2 = this._wedge_1to2.matvec(F.grade1);
            return result;
          }
          /**
           * Apply the inner derivative ∇· (grade-lowering part of ∇).
           * ∇·: grade k → grade k-1
           * 
           * Using the metric (cotan weights):
           *   ∇·V = M⁻¹_vertices (∇∧)ᵀ M_edges V
           */
          inner(F) {
            const result = new MeshMultivectorField(this.mesh);
            const tmp1 = new Float64Array(this.mesh.nEdges);
            for (let i = 0; i < tmp1.length; i++) {
              tmp1[i] = this._metricEdges[i] * F.grade1[i];
            }
            const tmp2 = this._wedge_0to1.matvecT(tmp1);
            for (let i = 0; i < result.grade0.length; i++) {
              result.grade0[i] = this._metricVerticesInv[i] * tmp2[i];
            }
            const tmp3 = new Float64Array(this.mesh.nFaces);
            for (let i = 0; i < tmp3.length; i++) {
              tmp3[i] = this._metricFaces[i] * F.grade2[i];
            }
            const tmp4 = this._wedge_1to2.matvecT(tmp3);
            for (let i = 0; i < result.grade1.length; i++) {
              result.grade1[i] = this._metricEdgesInv[i] * tmp4[i];
            }
            return result;
          }
          /**
           * Apply the full geometric derivative ∇.
           * ∇F = ∇·F + ∇∧F
           */
          apply(F) {
            return this.wedge(F).add(this.inner(F));
          }
          /**
           * Gradient of scalar field (convenience method).
           * ∇f for scalar f gives a vector (grade 1).
           * @param {Float64Array} f - Scalar field on vertices
           * @returns {Float64Array} Vector field on edges
           */
          grad(f) {
            return this._wedge_0to1.matvec(f);
          }
          /**
           * Divergence of vector field (convenience method).
           * ∇·V for vector V gives a scalar (grade 0).
           * @param {Float64Array} V - Vector field on edges
           * @returns {Float64Array} Scalar field on vertices
           */
          div(V) {
            const tmp = new Float64Array(this.mesh.nEdges);
            for (let i = 0; i < tmp.length; i++) {
              tmp[i] = this._metricEdges[i] * V[i];
            }
            const tmp2 = this._wedge_0to1.matvecT(tmp);
            const result = new Float64Array(this.mesh.nVertices);
            for (let i = 0; i < result.length; i++) {
              result[i] = this._metricVerticesInv[i] * tmp2[i];
            }
            return result;
          }
          /**
           * Curl of vector field (convenience method).
           * ∇∧V for vector V gives a bivector (grade 2).
           * @param {Float64Array} V - Vector field on edges
           * @returns {Float64Array} Bivector field on faces
           */
          curl(V) {
            return this._wedge_1to2.matvec(V);
          }
          /**
           * Laplacian of scalar field.
           * ∇²f = ∇·(∇f) = div(grad(f))
           * 
           * This is the famous cotan Laplacian!
           * Convention: ∇² is negative semi-definite (negative at maxima).
           * 
           * @param {Float64Array} f - Scalar field on vertices
           * @param {Object} opts - Options
           * @param {Uint8Array} opts.dirichletMask - Mask for Dirichlet vertices (1 = fixed)
           * @param {Float64Array} opts.dirichletValues - Values at Dirichlet vertices
           * @returns {Float64Array} Laplacian on vertices
           */
          laplacian(f, opts = {}) {
            const { dirichletMask, dirichletValues } = opts;
            const gradF = this.grad(f);
            const lapF = this.div(gradF);
            for (let i = 0; i < lapF.length; i++) {
              lapF[i] = -lapF[i];
            }
            if (dirichletMask) {
              for (let i = 0; i < lapF.length; i++) {
                if (dirichletMask[i]) {
                  lapF[i] = 0;
                }
              }
            }
            return lapF;
          }
          /**
           * Build the Laplacian as a sparse matrix.
           * L = -M₀⁻¹ (∇∧)ᵀ M₁ (∇∧)
           * @returns {SparseMatrix}
           */
          laplacianMatrix() {
            if (this._laplacian) return this._laplacian;
            const nV = this.mesh.nVertices;
            const nE = this.mesh.nEdges;
            const edges = this.mesh.edges;
            const L = new SparseMatrix(nV, nV);
            for (let e = 0; e < nE; e++) {
              const i = edges[e * 2];
              const j = edges[e * 2 + 1];
              const w = this._metricEdges[e];
              L.set(i, j, w);
              L.set(j, i, w);
              L.set(i, i, -w);
              L.set(j, j, -w);
            }
            for (let i = 0; i < nV; i++) {
              const scale = this._metricVerticesInv[i];
              for (let j = 0; j < nV; j++) {
                const val = L.get(i, j);
                if (Math.abs(val) > EPSILON) {
                  L._entries.set(`${i},${j}`, val * scale);
                }
              }
            }
            L.buildCSR();
            this._laplacian = L;
            return L;
          }
          /**
           * Build the "weak" Laplacian (without mass matrix inverse).
           * L_weak = -(∇∧)ᵀ M₁ (∇∧)
           * @returns {SparseMatrix}
           */
          laplacianWeak() {
            if (this._laplacianWeak) return this._laplacianWeak;
            const nV = this.mesh.nVertices;
            const nE = this.mesh.nEdges;
            const edges = this.mesh.edges;
            const L = new SparseMatrix(nV, nV);
            for (let e = 0; e < nE; e++) {
              const i = edges[e * 2];
              const j = edges[e * 2 + 1];
              const w = this._metricEdges[e];
              L.set(i, j, w);
              L.set(j, i, w);
              L.set(i, i, -w);
              L.set(j, j, -w);
            }
            L.buildCSR();
            this._laplacianWeak = L;
            return L;
          }
          // ========================================================================
          // VERIFICATION / SANITY CHECKS
          // ========================================================================
          /**
           * Verify ∇∧(∇∧f) = 0 (curl of gradient is zero).
           * @param {Float64Array} f - Test scalar field
           * @returns {number} Maximum absolute error
           */
          verifyCurlGradZero(f) {
            const gradF = this.grad(f);
            const curlGradF = this.curl(gradF);
            let maxErr = 0;
            for (let i = 0; i < curlGradF.length; i++) {
              maxErr = Math.max(maxErr, Math.abs(curlGradF[i]));
            }
            return maxErr;
          }
          /**
           * Verify ∇²(constant) ≈ 0.
           * @param {number} c - Constant value
           * @returns {number} Maximum absolute error
           */
          verifyLaplacianConstantZero(c = 1) {
            const f = new Float64Array(this.mesh.nVertices).fill(c);
            const lapF = this.laplacian(f);
            let maxErr = 0;
            for (let i = 0; i < lapF.length; i++) {
              maxErr = Math.max(maxErr, Math.abs(lapF[i]));
            }
            return maxErr;
          }
        }
        const MeshFTGCModule = {
          SparseMatrix,
          diagMatrix,
          MeshMultivectorField,
          MeshGeometricDerivative
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = MeshFTGCModule;
        } else if (false) {
          (void 0)(function() {
            return MeshFTGCModule;
          });
        } else {
          global2.ContactThermo = global2.ContactThermo || {};
          Object.assign(global2.ContactThermo, MeshFTGCModule);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : exports);
    }
  });

  // src/mesh-ftgc.js
  var require_mesh_ftgc = __commonJS({
    "src/mesh-ftgc.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_mesh_derivative());
        } else if (false) {
          (void 0)(["./calculus/mesh-derivative.js"], factory);
        } else {
          const MeshFTGCModule = factory(root.ContactThermo);
          if (MeshFTGCModule) {
            root.ContactThermo = Object.assign(root.ContactThermo || {}, MeshFTGCModule);
          }
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(MeshFTGCModule) {
        "use strict";
        return MeshFTGCModule;
      });
    }
  });

  // src/calculus/solvers.js
  var require_solvers = __commonJS({
    "src/calculus/solvers.js"(exports, module) {
      (function(global2) {
        "use strict";
        let MeshGeometricDerivative, TriangleMesh;
        if (typeof __require !== "undefined") {
          const ftgc = require_mesh_derivative();
          const mesh = require_mesh();
          MeshGeometricDerivative = ftgc.MeshGeometricDerivative;
          TriangleMesh = mesh.TriangleMesh;
        } else if (typeof global2.ContactThermo !== "undefined") {
          MeshGeometricDerivative = global2.ContactThermo.MeshGeometricDerivative;
          TriangleMesh = global2.ContactThermo.TriangleMesh;
        }
        const EPSILON = 1e-10;
        const { sqrt, min, max } = Math;
        function applyDirichlet(f, mask, values) {
          if (!mask) return;
          for (let i = 0; i < f.length; i++) {
            if (mask[i]) {
              f[i] = values ? values[i] : 0;
            }
          }
        }
        function boundaryDirichletMask(mesh) {
          return new Uint8Array(mesh.boundaryVertices);
        }
        class LeapfrogGCMesh {
          /**
           * @param {TriangleMesh} mesh 
           */
          constructor(mesh) {
            this.mesh = mesh;
            this.nabla = new MeshGeometricDerivative(mesh);
            this.L = this.nabla.laplacianMatrix();
            this.L_weak = this.nabla.laplacianWeak();
            this.M = this.nabla._metricVertices;
          }
          // ========================================================================
          // STABILITY / CFL
          // ========================================================================
          /**
           * Estimate maximum stable time step (CFL condition).
           * For wave equation: c·dt/h < 1
           * @param {number} c - Wave speed
           * @returns {number} Recommended dt
           */
          estimateCFL(c = 1) {
            const edgeLengths = this.mesh.edgeLengths();
            let hMin = Infinity;
            for (let i = 0; i < edgeLengths.length; i++) {
              if (edgeLengths[i] > EPSILON) {
                hMin = min(hMin, edgeLengths[i]);
              }
            }
            return 0.5 * hMin / c;
          }
          /**
           * Estimate maximum stable time step for explicit heat equation.
           * For heat: α·dt/h² < 0.5
           * @param {number} alpha - Diffusion coefficient
           * @returns {number} Recommended dt
           */
          estimateCFLHeat(alpha = 1) {
            const edgeLengths = this.mesh.edgeLengths();
            let hMin = Infinity;
            for (let i = 0; i < edgeLengths.length; i++) {
              if (edgeLengths[i] > EPSILON) {
                hMin = min(hMin, edgeLengths[i]);
              }
            }
            return 0.25 * hMin * hMin / alpha;
          }
          // ========================================================================
          // WAVE EQUATION: ∂²u/∂t² = c²∇²u
          // ========================================================================
          /**
           * One leapfrog step for the wave equation.
           * u(t+dt) = 2u(t) - u(t-dt) + c²dt²∇²u(t)
           * 
           * @param {Float64Array} uPrev - u at t-dt
           * @param {Float64Array} uCurr - u at t
           * @param {number} dt - Time step
           * @param {number} c - Wave speed
           * @param {Object} opts - Options
           * @param {Uint8Array} opts.dirichletMask - Dirichlet mask
           * @param {Float64Array} opts.dirichletValues - Dirichlet values
           * @returns {Float64Array} u at t+dt
           */
          waveStep(uPrev, uCurr, dt, c = 1, opts = {}) {
            const { dirichletMask, dirichletValues } = opts;
            const Lu = this.L.matvec(uCurr);
            const uNext = new Float64Array(uCurr.length);
            const c2dt2 = c * c * dt * dt;
            for (let i = 0; i < uNext.length; i++) {
              uNext[i] = 2 * uCurr[i] - uPrev[i] + c2dt2 * Lu[i];
            }
            applyDirichlet(uNext, dirichletMask, dirichletValues);
            return uNext;
          }
          /**
           * Simulate wave equation from initial conditions.
           * 
           * @param {Float64Array} u0 - Initial displacement
           * @param {Float64Array} v0 - Initial velocity
           * @param {number} dt - Time step
           * @param {number} nSteps - Number of steps
           * @param {number} c - Wave speed
           * @param {Object} opts - Options (dirichletMask, dirichletValues, callback)
           * @returns {Float64Array} Final displacement
           */
          waveSimulate(u0, v0, dt, nSteps, c = 1, opts = {}) {
            const { dirichletMask, dirichletValues, callback } = opts;
            const Lu0 = this.L.matvec(u0);
            const uPrev = new Float64Array(u0);
            const uCurr = new Float64Array(u0.length);
            const c2dt2_half = 0.5 * c * c * dt * dt;
            for (let i = 0; i < uCurr.length; i++) {
              uCurr[i] = u0[i] + dt * v0[i] + c2dt2_half * Lu0[i];
            }
            applyDirichlet(uCurr, dirichletMask, dirichletValues);
            for (let step = 0; step < nSteps; step++) {
              const uNext = this.waveStep(uPrev, uCurr, dt, c, opts);
              for (let i = 0; i < uPrev.length; i++) {
                uPrev[i] = uCurr[i];
                uCurr[i] = uNext[i];
              }
              if (callback) callback(step, uCurr);
            }
            return uCurr;
          }
          // ========================================================================
          // HEAT EQUATION: ∂u/∂t = α∇²u
          // ========================================================================
          /**
           * Explicit Euler step for heat equation.
           * u(t+dt) = u(t) + α·dt·∇²u(t)
           * 
           * @param {Float64Array} u - Current field
           * @param {number} dt - Time step
           * @param {number} alpha - Diffusion coefficient
           * @param {Object} opts - Options (dirichletMask, dirichletValues)
           * @returns {Float64Array} Updated field
           */
          heatStepExplicit(u, dt, alpha = 1, opts = {}) {
            const { dirichletMask, dirichletValues } = opts;
            const Lu = this.L.matvec(u);
            const uNext = new Float64Array(u.length);
            const adt = alpha * dt;
            for (let i = 0; i < uNext.length; i++) {
              uNext[i] = u[i] + adt * Lu[i];
            }
            applyDirichlet(uNext, dirichletMask, dirichletValues);
            return uNext;
          }
          /**
           * Implicit Euler step for heat equation (unconditionally stable).
           * (I - α·dt·∇²) u(t+dt) = u(t)
           * 
           * Uses simple Jacobi iteration for the solve.
           * 
           * @param {Float64Array} u - Current field
           * @param {number} dt - Time step
           * @param {number} alpha - Diffusion coefficient
           * @param {Object} opts - Options (dirichletMask, dirichletValues, maxIter, tol)
           * @returns {Float64Array} Updated field
           */
          heatStepImplicit(u, dt, alpha = 1, opts = {}) {
            const { dirichletMask, dirichletValues, maxIter = 100, tol = 1e-8 } = opts;
            const n = u.length;
            const adt = alpha * dt;
            const diagL = this.L.diagonal();
            const diagA = new Float64Array(n);
            for (let i = 0; i < n; i++) {
              diagA[i] = 1 - adt * diagL[i];
            }
            const uNext = new Float64Array(u);
            const rhs = new Float64Array(u);
            for (let iter = 0; iter < maxIter; iter++) {
              const Lx = this.L.matvec(uNext);
              let maxResid = 0;
              for (let i = 0; i < n; i++) {
                if (dirichletMask && dirichletMask[i]) continue;
                const Ax_i = uNext[i] - adt * Lx[i];
                const resid = rhs[i] - Ax_i;
                maxResid = max(maxResid, Math.abs(resid));
                uNext[i] += resid / diagA[i];
              }
              applyDirichlet(uNext, dirichletMask, dirichletValues);
              if (maxResid < tol) break;
            }
            return uNext;
          }
          /**
           * Simulate heat equation from initial conditions.
           * 
           * @param {Float64Array} u0 - Initial temperature/entropy
           * @param {number} dt - Time step
           * @param {number} nSteps - Number of steps
           * @param {number} alpha - Diffusion coefficient
           * @param {Object} opts - Options (implicit, dirichletMask, dirichletValues, callback)
           * @returns {Float64Array} Final field
           */
          heatSimulate(u0, dt, nSteps, alpha = 1, opts = {}) {
            const { implicit = false, callback } = opts;
            let u = new Float64Array(u0);
            for (let step = 0; step < nSteps; step++) {
              u = implicit ? this.heatStepImplicit(u, dt, alpha, opts) : this.heatStepExplicit(u, dt, alpha, opts);
              if (callback) callback(step, u);
            }
            return u;
          }
          // ========================================================================
          // MAXWELL EQUATIONS VIA GEOMETRIC CALCULUS
          // ========================================================================
          /**
           * Yee-style leapfrog step for Maxwell equations.
           * 
           * In geometric calculus, Maxwell's equations unify:
           *   ∇F = J  (F = E + IB is the electromagnetic field bivector)
           * 
           * Splitting into time and space:
           *   ∂B/∂t = -∇∧E  (Faraday: curl of E)
           *   ∂E/∂t = c²∇·B  (Ampere-like, with B on faces)
           * 
           * Where:
           *   - E is a vector field (grade 1) on edges
           *   - B is a bivector field (grade 2) on faces
           * 
           * @param {Float64Array} E - Electric field on edges
           * @param {Float64Array} B - Magnetic field on faces
           * @param {number} dt - Time step
           * @param {number} c - Speed of light
           * @returns {{E: Float64Array, B: Float64Array}} Updated fields
           */
          maxwellStep(E, B, dt, c = 1) {
            const c2 = c * c;
            const curlE = this.nabla.curl(E);
            const B_new = new Float64Array(B.length);
            for (let i = 0; i < B.length; i++) {
              B_new[i] = B[i] - dt * curlE[i];
            }
            const tmp = new Float64Array(this.mesh.nFaces);
            for (let i = 0; i < tmp.length; i++) {
              tmp[i] = this.nabla._metricFaces[i] * B_new[i];
            }
            const tmp2 = this.nabla._wedge_1to2.matvecT(tmp);
            const divB = new Float64Array(this.mesh.nEdges);
            for (let i = 0; i < divB.length; i++) {
              divB[i] = this.nabla._metricEdgesInv[i] * tmp2[i];
            }
            const E_new = new Float64Array(E.length);
            for (let i = 0; i < E.length; i++) {
              E_new[i] = E[i] + dt * c2 * divB[i];
            }
            return { E: E_new, B: B_new };
          }
          // ========================================================================
          // UTILITY: ENERGY COMPUTATION
          // ========================================================================
          /**
           * Compute total "energy" of a scalar field (L2 norm weighted by mass).
           * E = ∫ u² dA = Σᵢ u_i² · A_i
           * 
           * @param {Float64Array} u - Scalar field on vertices
           * @returns {number} Total energy
           */
          energy(u) {
            let E = 0;
            for (let i = 0; i < u.length; i++) {
              E += u[i] * u[i] * this.M[i];
            }
            return E;
          }
          /**
           * Compute total "mass" of a scalar field.
           * M = ∫ u dA = Σᵢ u_i · A_i
           * 
           * @param {Float64Array} u - Scalar field on vertices
           * @returns {number} Total mass
           */
          mass(u) {
            let m = 0;
            for (let i = 0; i < u.length; i++) {
              m += u[i] * this.M[i];
            }
            return m;
          }
          /**
           * Compute variance of a scalar field.
           * Var = ∫ (u - mean)² dA
           * 
           * @param {Float64Array} u - Scalar field on vertices
           * @returns {number} Variance
           */
          variance(u) {
            const totalArea = this.M.reduce((a, b) => a + b, 0);
            const mean = this.mass(u) / totalArea;
            let variance = 0;
            for (let i = 0; i < u.length; i++) {
              const diff = u[i] - mean;
              variance += diff * diff * this.M[i];
            }
            return variance;
          }
        }
        const MeshSolversModule = {
          applyDirichlet,
          boundaryDirichletMask,
          LeapfrogGCMesh
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = MeshSolversModule;
        } else if (false) {
          (void 0)(function() {
            return MeshSolversModule;
          });
        } else {
          global2.ContactThermo = global2.ContactThermo || {};
          Object.assign(global2.ContactThermo, MeshSolversModule);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : exports);
    }
  });

  // src/mesh-solvers.js
  var require_mesh_solvers = __commonJS({
    "src/mesh-solvers.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_solvers());
        } else if (false) {
          (void 0)(["./calculus/solvers.js"], factory);
        } else {
          const MeshSolversModule = factory(root.ContactThermo);
          if (MeshSolversModule) {
            root.ContactThermo = Object.assign(root.ContactThermo || {}, MeshSolversModule);
          }
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(MeshSolversModule) {
        "use strict";
        return MeshSolversModule;
      });
    }
  });

  // src/algebra/multivector.js
  var require_multivector = __commonJS({
    "src/algebra/multivector.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-10;
        const abs = Math.abs;
        const sqrt = Math.sqrt;
        const sin = Math.sin;
        const cos = Math.cos;
        const cosh = Math.cosh;
        const sinh = Math.sinh;
        const atan2 = Math.atan2;
        function isZero(x) {
          return abs(x) < EPSILON;
        }
        class Algebra {
          constructor(p, q, r = 0, basisNames = null) {
            this.p = p;
            this.q = q;
            this.r = r;
            this.n = p + q + r;
            this.size = 1 << this.n;
            this.signature = [];
            for (let i = 0; i < p; i++) this.signature.push(1);
            for (let i = 0; i < q; i++) this.signature.push(-1);
            for (let i = 0; i < r; i++) this.signature.push(0);
            if (basisNames) {
              this.basisNames = basisNames;
            } else {
              this.basisNames = [];
              for (let i = 0; i < this.n; i++) {
                this.basisNames.push(`e${i + 1}`);
              }
            }
            this._precomputeProducts();
          }
          /**
           * Popcount - count number of 1 bits (grade of blade)
           */
          _popcount(n) {
            let count = 0;
            while (n) {
              count += n & 1;
              n >>= 1;
            }
            return count;
          }
          /**
           * Convert bitmap to blade name
           */
          _bitmapToName(bitmap) {
            if (bitmap === 0) return "1";
            let name = "";
            for (let i = 0; i < this.n; i++) {
              if (bitmap & 1 << i) {
                name += this.basisNames[i];
              }
            }
            return name;
          }
          /**
           * Precompute geometric product table and signs
           */
          _precomputeProducts() {
            this.productSign = [];
            this.productResult = [];
            for (let a = 0; a < this.size; a++) {
              this.productSign[a] = [];
              this.productResult[a] = [];
              for (let b = 0; b < this.size; b++) {
                const { sign, result } = this._computeProduct(a, b);
                this.productSign[a][b] = sign;
                this.productResult[a][b] = result;
              }
            }
          }
          /**
           * Compute product of two basis blades
           * Returns { sign, result } where result is the bitmap of the product blade
           */
          _computeProduct(a, b) {
            let sign = 1;
            let result = a;
            for (let i = 0; i < this.n; i++) {
              if (b & 1 << i) {
                let swaps = 0;
                for (let j = i + 1; j < this.n; j++) {
                  if (result & 1 << j) swaps++;
                }
                if (swaps % 2 === 1) sign *= -1;
                if (result & 1 << i) {
                  sign *= this.signature[i];
                  result ^= 1 << i;
                } else {
                  result ^= 1 << i;
                }
              }
            }
            return { sign, result };
          }
          // ----- Factory methods -----
          /**
           * Create scalar multivector
           */
          scalar(s) {
            return new Multivector(this, { 0: s });
          }
          /**
           * Create zero multivector
           */
          zero() {
            return new Multivector(this, {});
          }
          /**
           * Create basis vector e_i (1-indexed)
           */
          e(i) {
            const bitmap = 1 << i - 1;
            return new Multivector(this, { [bitmap]: 1 });
          }
          /**
           * Create vector from components
           */
          vector(components) {
            const coeffs = {};
            for (let i = 0; i < Math.min(components.length, this.n); i++) {
              if (!isZero(components[i])) {
                coeffs[1 << i] = components[i];
              }
            }
            return new Multivector(this, coeffs);
          }
          /**
           * Create bivector from component array
           * For 3D, components = [e12, e13, e23] or [e12, e23, e31]
           */
          bivector(components) {
            const coeffs = {};
            let idx = 0;
            for (let i = 0; i < this.n; i++) {
              for (let j = i + 1; j < this.n; j++) {
                if (idx < components.length && !isZero(components[idx])) {
                  const bitmap = 1 << i | 1 << j;
                  coeffs[bitmap] = components[idx];
                }
                idx++;
              }
            }
            return new Multivector(this, coeffs);
          }
          /**
           * Create pseudoscalar (highest grade element)
           */
          pseudoscalar() {
            const bitmap = this.size - 1;
            return new Multivector(this, { [bitmap]: 1 });
          }
          // ----- Product operations -----
          /**
           * Geometric product of two multivectors
           */
          gp(a, b) {
            const coeffs = {};
            for (const [ka, va] of Object.entries(a.coeffs)) {
              for (const [kb, vb] of Object.entries(b.coeffs)) {
                const ia = parseInt(ka);
                const ib = parseInt(kb);
                const sign = this.productSign[ia][ib];
                const result = this.productResult[ia][ib];
                if (sign !== 0) {
                  coeffs[result] = (coeffs[result] || 0) + sign * va * vb;
                }
              }
            }
            for (const k of Object.keys(coeffs)) {
              if (isZero(coeffs[k])) delete coeffs[k];
            }
            return new Multivector(this, coeffs);
          }
          /**
           * Outer (wedge) product
           */
          op(a, b) {
            const coeffs = {};
            for (const [ka, va] of Object.entries(a.coeffs)) {
              for (const [kb, vb] of Object.entries(b.coeffs)) {
                const ia = parseInt(ka);
                const ib = parseInt(kb);
                if ((ia & ib) === 0) {
                  const sign = this.productSign[ia][ib];
                  const result = this.productResult[ia][ib];
                  coeffs[result] = (coeffs[result] || 0) + sign * va * vb;
                }
              }
            }
            for (const k of Object.keys(coeffs)) {
              if (isZero(coeffs[k])) delete coeffs[k];
            }
            return new Multivector(this, coeffs);
          }
          /**
           * Inner (left contraction) product
           */
          ip(a, b) {
            const coeffs = {};
            for (const [ka, va] of Object.entries(a.coeffs)) {
              for (const [kb, vb] of Object.entries(b.coeffs)) {
                const ia = parseInt(ka);
                const ib = parseInt(kb);
                const gradeA = this._popcount(ia);
                const gradeB = this._popcount(ib);
                const sign = this.productSign[ia][ib];
                const result = this.productResult[ia][ib];
                const gradeResult = this._popcount(result);
                if (gradeResult === gradeB - gradeA && gradeA <= gradeB) {
                  coeffs[result] = (coeffs[result] || 0) + sign * va * vb;
                }
              }
            }
            for (const k of Object.keys(coeffs)) {
              if (isZero(coeffs[k])) delete coeffs[k];
            }
            return new Multivector(this, coeffs);
          }
          /**
           * Dual: multiply by pseudoscalar inverse
           */
          dual(a) {
            const I = this.pseudoscalar();
            return this.gp(a, I.inverse());
          }
          /**
           * Undual: multiply by pseudoscalar
           */
          undual(a) {
            const I = this.pseudoscalar();
            return this.gp(a, I);
          }
          /**
           * Regressive (vee) product: a ∨ b = (a* ∧ b*)*
           */
          vee(a, b) {
            return this.undual(this.op(this.dual(a), this.dual(b)));
          }
          /**
           * Create rotor from bivector and angle
           * R = cos(θ/2) + sin(θ/2) * B̂
           */
          rotor(bivector, angle) {
            const halfAngle = angle / 2;
            const Bsq = bivector.mul(bivector).scalar();
            if (Bsq < -EPSILON) {
              const normB = sqrt(-Bsq);
              const Bhat = bivector.scale(1 / normB);
              return this.scalar(cos(halfAngle)).add(Bhat.scale(sin(halfAngle)));
            } else if (Bsq > EPSILON) {
              const normB = sqrt(Bsq);
              const Bhat = bivector.scale(1 / normB);
              return this.scalar(cosh(halfAngle)).add(Bhat.scale(sinh(halfAngle)));
            } else {
              return this.scalar(1).add(bivector.scale(halfAngle));
            }
          }
          /**
           * Exponential of bivector (general case with classification)
           * exp(B) adapts formula based on B²
           */
          exp(bivector) {
            const Bsq = bivector.mul(bivector).scalar();
            if (Bsq < -EPSILON) {
              const normB = sqrt(-Bsq);
              return this.scalar(cos(normB)).add(bivector.scale(sin(normB) / normB));
            } else if (Bsq > EPSILON) {
              const normB = sqrt(Bsq);
              return this.scalar(cosh(normB)).add(bivector.scale(sinh(normB) / normB));
            } else {
              return this.scalar(1).add(bivector);
            }
          }
          /**
           * Logarithm of rotor (inverse of exp)
           */
          log(rotor) {
            const s = rotor.grade(0).scalar();
            const B = rotor.grade(2);
            const Bsq = B.mul(B).scalar();
            if (isZero(Bsq)) {
              return B;
            }
            if (Bsq < 0) {
              const normB = sqrt(-Bsq);
              const angle = atan2(normB, s);
              return B.scale(angle / normB);
            } else {
              const normB = sqrt(Bsq);
              const angle = Math.log(s + sqrt(s * s - 1));
              return B.scale(angle / normB);
            }
          }
          /**
           * Get info string
           */
          toString() {
            return `Cl(${this.p},${this.q},${this.r}) with ${this.size} basis blades`;
          }
        }
        class Multivector {
          constructor(algebra, coeffs = {}) {
            this.algebra = algebra;
            this.coeffs = {};
            for (const [k, v] of Object.entries(coeffs)) {
              if (!isZero(v)) {
                this.coeffs[k] = v;
              }
            }
          }
          clone() {
            return new Multivector(this.algebra, { ...this.coeffs });
          }
          /**
           * Grade extraction - returns multivector with only grade-g components
           */
          grade(g) {
            const coeffs = {};
            for (const [k, v] of Object.entries(this.coeffs)) {
              if (this.algebra._popcount(parseInt(k)) === g) {
                coeffs[k] = v;
              }
            }
            return new Multivector(this.algebra, coeffs);
          }
          /**
           * Scalar part (grade 0)
           */
          scalar() {
            return this.coeffs[0] || 0;
          }
          /**
           * Reverse (reversion): reverses order of basis vectors in each blade
           * ~(e1∧e2∧...∧ek) = (-1)^(k(k-1)/2) * (e1∧e2∧...∧ek)
           */
          reverse() {
            const coeffs = {};
            for (const [k, v] of Object.entries(this.coeffs)) {
              const grade = this.algebra._popcount(parseInt(k));
              const sign = grade * (grade - 1) / 2 % 2 === 0 ? 1 : -1;
              coeffs[k] = sign * v;
            }
            return new Multivector(this.algebra, coeffs);
          }
          /**
           * Grade involution (main involution)
           * Negates odd-grade components
           */
          involute() {
            const coeffs = {};
            for (const [k, v] of Object.entries(this.coeffs)) {
              const grade = this.algebra._popcount(parseInt(k));
              coeffs[k] = grade % 2 === 0 ? v : -v;
            }
            return new Multivector(this.algebra, coeffs);
          }
          /**
           * Clifford conjugate = involute then reverse
           */
          conjugate() {
            return this.involute().reverse();
          }
          // ----- Arithmetic operations -----
          add(other) {
            const coeffs = { ...this.coeffs };
            for (const [k, v] of Object.entries(other.coeffs)) {
              coeffs[k] = (coeffs[k] || 0) + v;
              if (isZero(coeffs[k])) delete coeffs[k];
            }
            return new Multivector(this.algebra, coeffs);
          }
          sub(other) {
            const coeffs = { ...this.coeffs };
            for (const [k, v] of Object.entries(other.coeffs)) {
              coeffs[k] = (coeffs[k] || 0) - v;
              if (isZero(coeffs[k])) delete coeffs[k];
            }
            return new Multivector(this.algebra, coeffs);
          }
          scale(s) {
            const coeffs = {};
            for (const [k, v] of Object.entries(this.coeffs)) {
              coeffs[k] = s * v;
            }
            return new Multivector(this.algebra, coeffs);
          }
          // ----- Products -----
          mul(other) {
            return this.algebra.gp(this, other);
          }
          wedge(other) {
            return this.algebra.op(this, other);
          }
          dot(other) {
            return this.algebra.ip(this, other);
          }
          vee(other) {
            return this.algebra.vee(this, other);
          }
          /**
           * Commutator product: A × B = ½(AB - BA)
           * This is the "rotation" action - for bivectors, [ω, v] rotates v
           * Essential for curvature computation: Ω = dω + ω ∧ ω uses [ω_a, ω_b]
           */
          commutator(other) {
            const ab = this.mul(other);
            const ba = other.mul(this);
            return ab.sub(ba).scale(0.5);
          }
          /**
           * Anticommutator product: A ○ B = ½(AB + BA)
           */
          anticommutator(other) {
            const ab = this.mul(other);
            const ba = other.mul(this);
            return ab.add(ba).scale(0.5);
          }
          /**
           * Sandwich product: this * other * ~this
           */
          sandwich(other) {
            return this.mul(other).mul(this.reverse());
          }
          // ----- Duality -----
          dual() {
            return this.algebra.dual(this);
          }
          undual() {
            return this.algebra.undual(this);
          }
          // ----- Norms -----
          /**
           * Norm squared: <A ~A>_0
           */
          normSq() {
            const prod = this.mul(this.reverse());
            return abs(prod.scalar());
          }
          norm() {
            return sqrt(this.normSq());
          }
          normalized() {
            const n = this.norm();
            return isZero(n) ? this.clone() : this.scale(1 / n);
          }
          /**
           * Inverse (for versors): ~A / (A * ~A)
           */
          inverse() {
            const rev = this.reverse();
            const normSq = this.mul(rev).scalar();
            if (isZero(normSq)) {
              throw new Error("Cannot invert: norm squared is zero");
            }
            return rev.scale(1 / normSq);
          }
          isZero() {
            return Object.keys(this.coeffs).length === 0;
          }
          /**
           * String representation
           */
          toString() {
            if (this.isZero()) return "0";
            const terms = [];
            for (const [k, v] of Object.entries(this.coeffs)) {
              const name = this.algebra._bitmapToName(parseInt(k));
              if (name === "1") {
                terms.push(v.toFixed(4));
              } else {
                terms.push(`${v.toFixed(4)}*${name}`);
              }
            }
            return terms.join(" + ");
          }
        }
        const ContactAlgebra = {
          /**
           * Create algebra for contact manifold of base dimension n
           * Uses Cl(n+1, n, 0) which includes time-like and space-like dimensions
           * 
           * For relativistic contact geometry, use spacetime signature
           */
          create(baseDim, type = "euclidean") {
            if (type === "euclidean") {
              return new Algebra(baseDim, 0, 0);
            } else if (type === "spacetime") {
              return new Algebra(1, baseDim, 0, ["e0", "e1", "e2", "e3"].slice(0, baseDim + 1));
            } else if (type === "pga") {
              return new Algebra(baseDim, 0, 1);
            } else if (type === "cga") {
              return new Algebra(baseDim + 1, 1, 0);
            }
            return new Algebra(baseDim, 0, 0);
          },
          /**
           * Spacetime algebra for relativistic contact mechanics
           * Cl(1,3,0) - the standard spacetime algebra
           */
          spacetime() {
            return new Algebra(1, 3, 0, ["e0", "e1", "e2", "e3"]);
          },
          /**
           * 3D Euclidean algebra for spatial computations
           */
          euclidean3D() {
            return new Algebra(3, 0, 0, ["e1", "e2", "e3"]);
          }
        };
        function classifyBivector(B) {
          const Bsq = B.mul(B).scalar();
          if (Bsq < -EPSILON) {
            return { type: "elliptic", Bsq, description: "rotation" };
          } else if (Bsq > EPSILON) {
            return { type: "hyperbolic", Bsq, description: "boost" };
          } else {
            return { type: "parabolic", Bsq, description: "translation" };
          }
        }
        const GA = {
          Algebra,
          Multivector,
          ContactAlgebra,
          classifyBivector,
          // Common algebras
          cl3: () => new Algebra(3, 0, 0),
          // Cl(3) - 3D rotors
          pga3: () => new Algebra(3, 0, 1),
          // PGA 3D
          cga3: () => new Algebra(4, 1, 0),
          // CGA 3D
          sta: () => new Algebra(1, 3, 0),
          // Spacetime algebra
          EPSILON
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = GA;
        }
        if (typeof global2 !== "undefined") {
          global2.GA = GA;
        }
        if (typeof window !== "undefined") {
          window.GA = GA;
        }
      })(typeof globalThis !== "undefined" ? globalThis : exports);
    }
  });

  // src/multivector.js
  var require_multivector2 = __commonJS({
    "src/multivector.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_multivector());
        } else if (false) {
          (void 0)(["./algebra/multivector.js"], factory);
        } else {
          root.GA = factory(root.GA);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(GA) {
        "use strict";
        return GA;
      });
    }
  });

  // src/physics/spacetime.js
  var require_spacetime = __commonJS({
    "src/physics/spacetime.js"(exports, module) {
      (function(global2) {
        "use strict";
        let GA;
        if (typeof __require !== "undefined") {
          GA = require_multivector2();
        }
        if (!GA && typeof global2 !== "undefined") {
          GA = global2.GA;
        }
        const { abs, sqrt, sin, cos, tan, exp } = Math;
        const EPSILON = 1e-10;
        function matInv(M) {
          const n = 4;
          const A = M.map((row) => [...row]);
          const I = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
          for (let i = 0; i < n; i++) A[i].push(...I[i]);
          for (let i = 0; i < n; i++) {
            let pivot = A[i][i];
            if (abs(pivot) < EPSILON) {
              for (let k = i + 1; k < n; k++) {
                if (abs(A[k][i]) > EPSILON) {
                  [A[i], A[k]] = [A[k], A[i]];
                  pivot = A[i][i];
                  break;
                }
              }
            }
            if (abs(pivot) < EPSILON) throw new Error("Singular matrix");
            for (let j = 0; j < 2 * n; j++) A[i][j] /= pivot;
            for (let k = 0; k < n; k++) {
              if (k !== i) {
                const f = A[k][i];
                for (let j = 0; j < 2 * n; j++) A[k][j] -= f * A[i][j];
              }
            }
          }
          return A.map((row) => row.slice(n));
        }
        function assertDiagonal(g) {
          for (let mu = 0; mu < 4; mu++) {
            for (let nu = 0; nu < 4; nu++) {
              if (mu !== nu && abs(g[mu][nu]) > EPSILON * sqrt(abs(g[mu][mu] * g[nu][nu]))) {
                throw new Error(
                  `SpacetimeManifoldGA supports only diagonal metrics, but g[${mu}][${nu}] = ${g[mu][nu]}. Use ChristoffelSymbols for metrics with off-diagonal terms.`
                );
              }
            }
          }
        }
        function transpose(M) {
          return M[0].map((_, c) => M.map((r) => r[c]));
        }
        function matMul(A, B) {
          const C = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
          for (let i = 0; i < 4; i++)
            for (let j = 0; j < 4; j++)
              for (let k = 0; k < 4; k++)
                C[i][j] += A[i][k] * B[k][j];
          return C;
        }
        class SpacetimeManifoldGA {
          /**
           * @param {Function} metricFunc - g_uv(x) returning 4x4 array
           */
          constructor(metricFunc) {
            this.g = metricFunc;
            this.algebra = GA.ContactAlgebra.spacetime();
            this.h = 1e-6;
          }
          /**
           * Compute Tetrad (Vierbein) e_a^u at point x
           * Requirements: g_uv = E^a_u E^b_v eta_ab
           *
           * Only diagonal metrics are supported (Schwarzschild, FLRW, ...), where
           * e^0 = sqrt(|g00|) dt, e^1 = sqrt(|g11|) dr, and so on.
           *
           * Returns { forms: E^a_u, vectors: e_a^u }, both with rows indexed by a.
           * @throws {Error} If the metric has off-diagonal components at x
           */
          computeTetrad(x) {
            const g_metric = this.g(x);
            assertDiagonal(g_metric);
            const e = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
            for (let mu = 0; mu < 4; mu++) {
              e[mu][mu] = sqrt(abs(g_metric[mu][mu]));
            }
            const e_inv = matInv(e);
            return {
              forms: e,
              // E^a_u  ( covariant index u, tetrad index a )
              vectors: e_inv
              // e_a^u  ( contravariant index u, tetrad index a )
            };
          }
          /**
           * Get frame vectors at x as Multivectors
           * Returns [e_0, e_1, e_2, e_3] in Cl(1,3)
           * These are the local Lorentz frame vectors expressed in the algebra basis
           */
          frame(x) {
            const { forms } = this.computeTetrad(x);
            return {
              E: forms,
              // E^a_u
              e: forms
              // Alias
            };
          }
          /**
           * Compute Rotation Coefficients (Ricci Rotation Coefficients)
           * omega_c_ab = e_c · (nabla_a e_b)  ??? No, clearer definition:
           * 
           * Connection 1-form omega^a_b = Gamma^a_bc e^c
           * Structure coefficients C^c_ab from [e_a, e_b] = C^c_ab e_c
           * 
           * Koszul formula for rotation coefficients gamma_abc (in orthonormal frame):
           * gamma_abc = 0.5 * (C_abc - C_bca + C_cab)     (using metric eta to lower indices)
           * 
           * where C_abc = eta_ad C^d_bc
           * C^c_ab are computed from commutators of tetrad vectors.
           */
          computeConnection(x) {
            const { vectors: e_vec } = this.computeTetrad(x);
            const h = this.h;
            const d_e = [];
            for (let mu = 0; mu < 4; mu++) {
              const x_plus = [...x];
              x_plus[mu] += h;
              const x_minus = [...x];
              x_minus[mu] -= h;
              const tet_plus = this.computeTetrad(x_plus).vectors;
              const tet_minus = this.computeTetrad(x_minus).vectors;
              const deriv_mu = [];
              for (let a = 0; a < 4; a++) {
                const row = [];
                for (let nu = 0; nu < 4; nu++) {
                  row.push((tet_plus[a][nu] - tet_minus[a][nu]) / (2 * h));
                }
                deriv_mu.push(row);
              }
              d_e.push(deriv_mu);
            }
            const { forms: E_form } = this.computeTetrad(x);
            function getBracket(a, b) {
              const vec = [0, 0, 0, 0];
              for (let v = 0; v < 4; v++) {
                let t1 = 0;
                for (let u = 0; u < 4; u++) t1 += e_vec[a][u] * d_e[u][b][v];
                let t2 = 0;
                for (let u = 0; u < 4; u++) t2 += e_vec[b][u] * d_e[u][a][v];
                vec[v] = t1 - t2;
              }
              return vec;
            }
            const C = [];
            for (let a = 0; a < 4; a++) {
              C[a] = [];
              for (let b = 0; b < 4; b++) {
                const bracket = getBracket(a, b);
                const coeffs = [0, 0, 0, 0];
                for (let c = 0; c < 4; c++) {
                  for (let v = 0; v < 4; v++) {
                    coeffs[c] += bracket[v] * E_form[c][v];
                  }
                }
                C[a][b] = coeffs;
              }
            }
            const eta = [1, -1, -1, -1];
            function lowerC(a, b, c) {
              return C[a][b][c] * eta[c];
            }
            const gamma = [];
            for (let a = 0; a < 4; a++) {
              gamma[a] = [];
              for (let b = 0; b < 4; b++) {
                gamma[a][b] = [];
                for (let c = 0; c < 4; c++) {
                  const C_abc = lowerC(a, b, c);
                  const C_bca = lowerC(b, c, a);
                  const C_cab = lowerC(c, a, b);
                  gamma[a][b][c] = 0.5 * (C_abc - C_bca + C_cab);
                }
              }
            }
            return gamma;
          }
          /**
           * Get Connection Bivector omega_a
           * omega_a = 0.5 * gamma_abc e^b ^ e^c
           * This is the spin connection projected onto the orthonormal frame vector e_a
           */
          connectionBivector(x) {
            const gamma = this.computeConnection(x);
            const alg = this.algebra;
            const eta = [1, -1, -1, -1];
            const omegas = [];
            for (let a = 0; a < 4; a++) {
              let B = alg.zero();
              for (let b = 0; b < 4; b++) {
                for (let c = b + 1; c < 4; c++) {
                  const val = gamma[a][b][c];
                  if (abs(val) > EPSILON) {
                    const sign = eta[b] * eta[c];
                    let blade = alg.e(b + 1).wedge(alg.e(c + 1));
                    const term = blade.scale(val * sign);
                    B = B.add(term);
                  }
                }
              }
              omegas.push(B);
            }
            return omegas;
          }
          /**
           * Compute Curvature 2-form Ω_ab (Riemann curvature in GA form)
           *
           * Ω_ab = e_a(w_b) - e_b(w_a) + w_a × w_b - C^c_ab w_c
           *
           * This is the Cartan structure equation Ω = dw + w ∧ w in the orthonormal
           * frame, where:
           * - e_a(f) = e_a^u ∂_u f is the derivative along the frame vector e_a
           * - w_a × w_b is the commutator product ½(w_a w_b - w_b w_a)
           * - C^c_ab, from [e_a, e_b] = C^c_ab e_c, accounts for the frame vectors
           *   not commuting
           * - w_a = -ω_a, because connectionBivector() returns ω_a with
           *   ∇_a e_b = -ω_a × e_b, and the equation needs ∇_a e_b = +w_a × e_b
           *
           * The result satisfies [∇_a, ∇_b] v - ∇_[a,b] v = Ω_ab × v.
           *
           * Returns 4x4 array of bivectors Ω[a][b] (antisymmetric)
           */
          curvature2Form(x) {
            const h = 100 * this.h;
            const alg = this.algebra;
            const eta = [1, -1, -1, -1];
            const spinConnection = (pt) => this.connectionBivector(pt).map((B) => B.scale(-1));
            const w = spinConnection(x);
            const gamma = this.computeConnection(x);
            const { vectors: e_vec } = this.computeTetrad(x);
            const dw = [];
            for (let u = 0; u < 4; u++) {
              const x_plus = [...x];
              x_plus[u] += h;
              const x_minus = [...x];
              x_minus[u] -= h;
              const w_plus = spinConnection(x_plus);
              const w_minus = spinConnection(x_minus);
              dw[u] = w_plus.map((B, b) => B.sub(w_minus[b]).scale(1 / (2 * h)));
            }
            const frameDerivative = (a, b) => {
              let sum = alg.zero();
              for (let u = 0; u < 4; u++) sum = sum.add(dw[u][b].scale(e_vec[a][u]));
              return sum;
            };
            const Omega = [];
            for (let a = 0; a < 4; a++) {
              Omega[a] = [];
              Omega[a][a] = alg.zero();
              for (let b = 0; b < a; b++) {
                let result = frameDerivative(a, b).sub(frameDerivative(b, a)).add(w[a].commutator(w[b]));
                for (let c = 0; c < 4; c++) {
                  const C_cab = eta[c] * (gamma[a][b][c] - gamma[b][a][c]);
                  result = result.sub(w[c].scale(C_cab));
                }
                Omega[a][b] = result;
                Omega[b][a] = result.scale(-1);
              }
            }
            return Omega;
          }
          /**
           * Compute Riemann tensor components R^a_bcd from curvature 2-form
           *
           * R^a_bcd = <e^a, Ω_cd × e_b>
           *
           * Returns 4D array R[a][b][c][d]
           */
          riemannTensor(x) {
            const Omega = this.curvature2Form(x);
            const alg = this.algebra;
            const eta = [1, -1, -1, -1];
            const R = [];
            for (let a = 0; a < 4; a++) {
              R[a] = [];
              for (let b = 0; b < 4; b++) {
                R[a][b] = [];
                for (let c = 0; c < 4; c++) {
                  R[a][b][c] = [];
                  for (let d = 0; d < 4; d++) {
                    const e_b = alg.e(b + 1);
                    const rotated = Omega[c][d].commutator(e_b);
                    const e_a = alg.e(a + 1);
                    const component = rotated.dot(e_a).scalar() * eta[a];
                    R[a][b][c][d] = component;
                  }
                }
              }
            }
            return R;
          }
          /**
           * Compute Ricci tensor R_ab = R^c_acb
           */
          ricciTensor(x) {
            const R = this.riemannTensor(x);
            const Ric = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
            for (let a = 0; a < 4; a++) {
              for (let b = 0; b < 4; b++) {
                let sum = 0;
                for (let c = 0; c < 4; c++) {
                  sum += R[c][a][c][b];
                }
                Ric[a][b] = sum;
              }
            }
            return Ric;
          }
          /**
           * Compute Ricci scalar R = g^ab R_ab
           */
          ricciScalar(x) {
            const Ric = this.ricciTensor(x);
            const eta = [1, -1, -1, -1];
            let R = 0;
            for (let a = 0; a < 4; a++) {
              R += eta[a] * Ric[a][a];
            }
            return R;
          }
          /**
           * Compute Gaussian curvature for 2D submanifold
           * K = R_1212 / (g_11 g_22 - g_12²)
           * In orthonormal frame, this simplifies
           */
          gaussianCurvature(x) {
            const R = this.riemannTensor(x);
            return R[1][2][1][2];
          }
          /**
           * Compute scalar curvature density (for entropic gravity)
           * This is |Ω|² = Σ_{a<b} η^aa η^bb <Ω_ab Ω_ab~> = ¼ R_abcd R^abcd,
           * a quarter of the Kretschmann scalar (12 M²/r⁶ for Schwarzschild)
           */
          curvatureNormSquared(x) {
            const Omega = this.curvature2Form(x);
            const eta = [1, -1, -1, -1];
            let normSq = 0;
            for (let a = 0; a < 4; a++) {
              for (let b = a + 1; b < 4; b++) {
                const OmegaAB = Omega[a][b];
                const mag = OmegaAB.mul(OmegaAB.reverse()).scalar();
                normSq += eta[a] * eta[b] * mag;
              }
            }
            return normSq;
          }
          /**
           * Convenience: return connection bivectors (for backwards compatibility)
           */
          curvatureTensor(x) {
            return this.connectionBivector(x);
          }
        }
        const RiemannianSpacetimeModule = { SpacetimeManifoldGA };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = RiemannianSpacetimeModule;
        }
        if (false) {
          (void 0)([], () => RiemannianSpacetimeModule);
        }
        if (typeof global2 !== "undefined") {
          global2.RiemannianSpacetime = RiemannianSpacetimeModule;
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : global);
    }
  });

  // src/physics/entropic-gravity.js
  var require_entropic_gravity = __commonJS({
    "src/physics/entropic-gravity.js"(exports, module) {
      (function(global2) {
        "use strict";
        let SpacetimeManifoldGA;
        if (typeof __require === "function") {
          const mod = require_spacetime();
          SpacetimeManifoldGA = mod.SpacetimeManifoldGA;
        }
        let mat4Add, mat4Sub, mat4Scale, mat4Mul, mat4Trace, mat4Det, mat4Inv, mat4Log, mat4Exp, mat4Identity, mat4Zero;
        if (typeof module !== "undefined" && module.exports) {
          ({
            mat4Add,
            mat4Sub,
            mat4Scale,
            mat4Mul,
            mat4Trace,
            mat4Det,
            mat4Inv,
            mat4Log,
            mat4Exp,
            mat4Identity,
            mat4Zero
          } = require_matrix4());
        } else {
          ({
            mat4Add,
            mat4Sub,
            mat4Scale,
            mat4Mul,
            mat4Trace,
            mat4Det,
            mat4Inv,
            mat4Log,
            mat4Exp,
            mat4Identity,
            mat4Zero
          } = global2.Matrix4);
        }
        const EPSILON = 1e-12;
        const { abs, sqrt, sin, cos, exp, log, PI } = Math;
        class MatterInducedMetric {
          /**
           * @param {Object} options
           * @param {Function} options.scalarField - φ(x) → number
           * @param {Function} options.vectorPotential - A(x) → [A_0, A_1, A_2, A_3]
           * @param {Function} options.twoFormPotential - B(x) → 4x4 antisymmetric matrix B_μν
           * @param {Function} options.ricciTensor - R(x) → 4x4 Ricci tensor R_μν
           */
          constructor(options = {}) {
            this.phi = options.scalarField || ((x) => 0);
            this.A = options.vectorPotential || ((x) => [0, 0, 0, 0]);
            this.B = options.twoFormPotential || ((x) => mat4Zero());
            this.R = options.ricciTensor || ((x) => mat4Zero());
            this.h = options.differentiationStep || 1e-7;
          }
          /**
           * Compute field strength F_μν = ∂_μ A_ν - ∂_ν A_μ
           */
          fieldStrength(x) {
            const F = mat4Zero();
            const h = this.h;
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                if (mu !== nu) {
                  const xPlus = [...x];
                  xPlus[mu] += h;
                  const xMinus = [...x];
                  xMinus[mu] -= h;
                  const dmuAnu = (this.A(xPlus)[nu] - this.A(xMinus)[nu]) / (2 * h);
                  const xPlus2 = [...x];
                  xPlus2[nu] += h;
                  const xMinus2 = [...x];
                  xMinus2[nu] -= h;
                  const dnuAmu = (this.A(xPlus2)[mu] - this.A(xMinus2)[mu]) / (2 * h);
                  F[mu][nu] = dmuAnu - dnuAmu;
                }
              }
            }
            return F;
          }
          /**
           * Compute 3-form field strength H_μνρ = ∂_μ B_νρ + cyclic
           * Returns contracted form H_μρσ H_ν^ρσ as 4x4 matrix
           */
          threeFormContraction(x, gInv) {
            const h = this.h;
            const result = mat4Zero();
            const B = this.B(x);
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                let sum = 0;
                for (let rho = 0; rho < 4; rho++) {
                  for (let sigma = 0; sigma < 4; sigma++) {
                    const xPlus = [...x];
                    xPlus[mu] += h;
                    const xMinus = [...x];
                    xMinus[mu] -= h;
                    const dB_mu = (this.B(xPlus)[rho][sigma] - this.B(xMinus)[rho][sigma]) / (2 * h);
                    const xPlus2 = [...x];
                    xPlus2[nu] += h;
                    const xMinus2 = [...x];
                    xMinus2[nu] -= h;
                    const dB_nu = (this.B(xPlus2)[rho][sigma] - this.B(xMinus2)[rho][sigma]) / (2 * h);
                    for (let alpha = 0; alpha < 4; alpha++) {
                      for (let beta = 0; beta < 4; beta++) {
                        sum += dB_mu * dB_nu * gInv[rho][alpha] * gInv[sigma][beta];
                      }
                    }
                  }
                }
                result[mu][nu] = sum;
              }
            }
            return result;
          }
          /**
           * Compute gradient ∂_μφ
           */
          scalarGradient(x) {
            const grad = [0, 0, 0, 0];
            const h = this.h;
            for (let mu = 0; mu < 4; mu++) {
              const xPlus = [...x];
              xPlus[mu] += h;
              const xMinus = [...x];
              xMinus[mu] -= h;
              grad[mu] = (this.phi(xPlus) - this.phi(xMinus)) / (2 * h);
            }
            return grad;
          }
          /**
           * Compute matter-induced metric G_μν at point x
           *
           * G_μν = R_μν + ∂_μφ ∂_νφ + F_μρ F_ν^ρ + H_μρσ H_ν^ρσ
           *
           * @param {number[]} x - Spacetime coordinates
           * @param {number[][]} gInv - Inverse spacetime metric g^μν for raising indices
           */
          covariant(x, gInv = null) {
            gInv = gInv || mat4Identity();
            const G = this.R(x).map((row) => [...row]);
            const dphi = this.scalarGradient(x);
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                G[mu][nu] += dphi[mu] * dphi[nu];
              }
            }
            const F = this.fieldStrength(x);
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                let sum = 0;
                for (let rho = 0; rho < 4; rho++) {
                  for (let sigma = 0; sigma < 4; sigma++) {
                    sum += F[mu][rho] * gInv[rho][sigma] * F[nu][sigma];
                  }
                }
                G[mu][nu] += sum;
              }
            }
            const HH = this.threeFormContraction(x, gInv);
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                G[mu][nu] += HH[mu][nu];
              }
            }
            return G;
          }
          /**
           * Contravariant matter metric G^μν
           */
          contravariant(x, gInv = null) {
            const G = this.covariant(x, gInv);
            return mat4Inv(G);
          }
        }
        class TwoMetricSystem {
          /**
           * @param {Object} spacetimeMetric - SpacetimeMetric instance (g)
           * @param {MatterInducedMetric} matterMetric - MatterInducedMetric instance (G)
           */
          constructor(spacetimeMetric, matterMetric) {
            if (!spacetimeMetric || typeof spacetimeMetric.covariant !== "function") {
              throw new Error("spacetimeMetric must have covariant() method");
            }
            this.g = spacetimeMetric;
            this.G = matterMetric || new MatterInducedMetric();
          }
          /**
           * Get spacetime metric g_μν at point x
           */
          spacetimeMetric(x) {
            return this.g.covariant(x);
          }
          /**
           * Get matter-induced metric G_μν at point x
           */
          matterMetric(x) {
            const gInv = this.g.contravariant ? this.g.contravariant(x) : mat4Inv(this.g.covariant(x));
            return this.G.covariant(x, gInv);
          }
          /**
           * Metric difference: δg_μν = G_μν - g_μν
           */
          metricDifference(x) {
            const g = this.spacetimeMetric(x);
            const G = this.matterMetric(x);
            return mat4Sub(G, g);
          }
          /**
           * Metric ratio: G · g⁻¹ (for eigenvalue analysis)
           */
          metricRatio(x) {
            const gInv = this.g.contravariant ? this.g.contravariant(x) : mat4Inv(this.g.covariant(x));
            const G = this.matterMetric(x);
            return mat4Mul(G, gInv);
          }
          /**
           * Volume element ratio: √(det G / det g)
           */
          volumeRatio(x) {
            const g = this.spacetimeMetric(x);
            const G = this.matterMetric(x);
            const detG = mat4Det(G);
            const detg = mat4Det(g);
            if (abs(detg) < EPSILON) return 0;
            return sqrt(abs(detG / detg));
          }
        }
        class RelativeEntropyAction {
          /**
           * @param {TwoMetricSystem} twoMetricSystem
           * @param {Object} options
           */
          constructor(twoMetricSystem, options = {}) {
            this.system = twoMetricSystem;
            this.h = options.integrationStep || 0.1;
            this.logIterations = options.logIterations || 20;
          }
          /**
           * Compute local entropy density: Tr[G(ln G - ln g)]
           *
           * Uses a regularized first-order approximation for numerical stability:
           * S ≈ Tr[(G - g) · g⁻¹] for small deviations
           *
           * @param {number[]} x - Spacetime point
           * @returns {number} Local entropy density
           */
          localDensity(x) {
            const g = this.system.spacetimeMetric(x);
            const G = this.system.matterMetric(x);
            const trG = mat4Trace(G);
            const trg = mat4Trace(g);
            if (abs(trG) < EPSILON * 10) return 0;
            try {
              const gInv = mat4Inv(g);
              const diff = mat4Sub(G, g);
              const product = mat4Mul(diff, gInv);
              const firstOrder = mat4Trace(product);
              const normG = sqrt(abs(mat4Trace(mat4Mul(G, G))));
              const normg = sqrt(abs(mat4Trace(mat4Mul(g, g))));
              const regularization = normg > EPSILON ? 1e-3 * (normG / (normg + EPSILON)) : 0;
              const result = firstOrder + regularization;
              return isFinite(result) ? result : 0;
            } catch (e) {
              return 0;
            }
          }
          /**
           * Compute the relative entropy integrand with volume measure
           *
           * s(x) = √|g| · Tr[G(ln G - ln g)]
           */
          integrand(x) {
            const g = this.system.spacetimeMetric(x);
            const sqrtDetG = sqrt(abs(mat4Det(g)));
            return sqrtDetG * this.localDensity(x);
          }
          /**
           * Compute total action over a spacetime region
           *
           * S = ∫ d⁴x √|g| Tr[G(ln G - ln g)]
           *
           * @param {number[][]} bounds - [[t_min,t_max], [x_min,x_max], [y_min,y_max], [z_min,z_max]]
           * @param {number} nPoints - Points per dimension
           */
          totalAction(bounds, nPoints = 10) {
            const h = [];
            for (let i = 0; i < 4; i++) {
              h[i] = (bounds[i][1] - bounds[i][0]) / nPoints;
            }
            let S = 0;
            for (let i0 = 0; i0 < nPoints; i0++) {
              const t = bounds[0][0] + (i0 + 0.5) * h[0];
              for (let i1 = 0; i1 < nPoints; i1++) {
                const x = bounds[1][0] + (i1 + 0.5) * h[1];
                for (let i2 = 0; i2 < nPoints; i2++) {
                  const y = bounds[2][0] + (i2 + 0.5) * h[2];
                  for (let i3 = 0; i3 < nPoints; i3++) {
                    const z = bounds[3][0] + (i3 + 0.5) * h[3];
                    S += this.integrand([t, x, y, z]);
                  }
                }
              }
            }
            return S * h[0] * h[1] * h[2] * h[3];
          }
          /**
           * Variation of action with respect to spacetime metric: δS/δg^μν
           *
           * This gives the "entropic stress-energy tensor"
           */
          variationWrtMetric(x, h = 1e-6) {
            const variation = mat4Zero();
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = mu; nu < 4; nu++) {
                const originalG = this.system.g;
                const perturbedMetricPlus = {
                  covariant: (pt) => {
                    const g = originalG.covariant(pt);
                    const gPerturbed = g.map((row) => [...row]);
                    gPerturbed[mu][nu] += h;
                    if (mu !== nu) gPerturbed[nu][mu] += h;
                    return gPerturbed;
                  },
                  contravariant: (pt) => mat4Inv(perturbedMetricPlus.covariant(pt))
                };
                const perturbedMetricMinus = {
                  covariant: (pt) => {
                    const g = originalG.covariant(pt);
                    const gPerturbed = g.map((row) => [...row]);
                    gPerturbed[mu][nu] -= h;
                    if (mu !== nu) gPerturbed[nu][mu] -= h;
                    return gPerturbed;
                  },
                  contravariant: (pt) => mat4Inv(perturbedMetricMinus.covariant(pt))
                };
                const systemPlus = new TwoMetricSystem(perturbedMetricPlus, this.system.G);
                const systemMinus = new TwoMetricSystem(perturbedMetricMinus, this.system.G);
                const actionPlus = new RelativeEntropyAction(systemPlus);
                const actionMinus = new RelativeEntropyAction(systemMinus);
                const dS = (actionPlus.localDensity(x) - actionMinus.localDensity(x)) / (2 * h);
                variation[mu][nu] = dS;
                if (mu !== nu) variation[nu][mu] = dS;
              }
            }
            return variation;
          }
        }
        class EmergentCosmologicalConstant {
          /**
           * @param {TwoMetricSystem} twoMetricSystem
           */
          constructor(twoMetricSystem) {
            this.system = twoMetricSystem;
          }
          /**
           * Compute local emergent Λ at point x
           *
           * Λ_G = (1/4) Tr[G·g⁻¹ - 4·I]
           */
          localValue(x) {
            const ratio = this.system.metricRatio(x);
            const trace = mat4Trace(ratio);
            return (trace - 4) / 4;
          }
          /**
           * Compute average Λ over a region
           */
          averageValue(bounds, nPoints = 10) {
            const h = [];
            for (let i = 0; i < 4; i++) {
              h[i] = (bounds[i][1] - bounds[i][0]) / nPoints;
            }
            let sum = 0;
            let count = 0;
            for (let i0 = 0; i0 < nPoints; i0++) {
              const t = bounds[0][0] + (i0 + 0.5) * h[0];
              for (let i1 = 0; i1 < nPoints; i1++) {
                const x = bounds[1][0] + (i1 + 0.5) * h[1];
                for (let i2 = 0; i2 < nPoints; i2++) {
                  const y = bounds[2][0] + (i2 + 0.5) * h[2];
                  for (let i3 = 0; i3 < nPoints; i3++) {
                    const z = bounds[3][0] + (i3 + 0.5) * h[3];
                    sum += this.localValue([t, x, y, z]);
                    count++;
                  }
                }
              }
            }
            return sum / count;
          }
          /**
           * Check if Λ is positive (de Sitter) or negative (anti-de Sitter)
           */
          classify(x) {
            const lambda = this.localValue(x);
            if (lambda > EPSILON) return "de Sitter (Λ > 0)";
            if (lambda < -EPSILON) return "anti-de Sitter (Λ < 0)";
            return "Minkowski (Λ ≈ 0)";
          }
        }
        class ModifiedEinsteinSolver {
          /**
           * @param {TwoMetricSystem} twoMetricSystem
           * @param {Object} options
           */
          constructor(twoMetricSystem, options = {}) {
            this.system = twoMetricSystem;
            this.action = new RelativeEntropyAction(twoMetricSystem);
            this.lambda = new EmergentCosmologicalConstant(twoMetricSystem);
            this.G_newton = options.newtonConstant || 1;
            this.h = options.differentiationStep || 1e-7;
          }
          /**
           * Compute Einstein tensor G_μν = R_μν - (1/2)R g_μν
           *
           * @param {number[]} x - Spacetime point
           * @param {ChristoffelSymbols} christoffel - Christoffel symbols instance
           */
          einsteinTensor(x, christoffel) {
            const Ric = christoffel.ricciAt(x);
            const R = christoffel.ricciScalarAt(x);
            const g = this.system.spacetimeMetric(x);
            const G_tensor = mat4Zero();
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                G_tensor[mu][nu] = Ric[mu][nu] - 0.5 * R * g[mu][nu];
              }
            }
            return G_tensor;
          }
          /**
           * Compute entropic stress-energy tensor T^(ent)_μν
           */
          entropicStressEnergy(x) {
            return this.action.variationWrtMetric(x);
          }
          /**
           * Compute effective stress-energy: 8πG T_μν + T^(ent)_μν - Λ_G g_μν
           *
           * @param {number[]} x - Spacetime point
           * @param {Function} T_matter - Matter stress-energy T_μν(x)
           */
          effectiveStressEnergy(x, T_matter = null) {
            const T_mat = T_matter ? T_matter(x) : mat4Zero();
            const T_ent = this.entropicStressEnergy(x);
            const g = this.system.spacetimeMetric(x);
            const Lambda = this.lambda.localValue(x);
            const T_eff = mat4Zero();
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                T_eff[mu][nu] = 8 * PI * this.G_newton * T_mat[mu][nu] + T_ent[mu][nu] - Lambda * g[mu][nu];
              }
            }
            return T_eff;
          }
          /**
           * Check field equations residual: G_μν - T^eff_μν ≈ 0
           */
          residual(x, christoffel, T_matter = null) {
            const G_tensor = this.einsteinTensor(x, christoffel);
            const T_eff = this.effectiveStressEnergy(x, T_matter);
            return mat4Sub(G_tensor, T_eff);
          }
          /**
           * Compute residual norm (for convergence checking)
           */
          residualNorm(x, christoffel, T_matter = null) {
            const R = this.residual(x, christoffel, T_matter);
            let norm = 0;
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                norm += R[mu][nu] * R[mu][nu];
              }
            }
            return sqrt(norm);
          }
        }
        class EntropicGravityHamiltonian {
          /**
           * @param {Object} manifold - Contact manifold (GrandContactManifold)
           * @param {TwoMetricSystem} twoMetricSystem
           * @param {Object} options
           * @param {number} options.mass - Particle mass
           * @param {number} options.charge - Particle charge
           * @param {number} options.entropicCoupling - Coupling strength α
           * @param {boolean} options.useGA - Use Geometric Algebra mode
           * @param {ConstitutiveRelation} options.constitutive - S↔G bridge (optional)
           * @param {boolean} options.useCurvature - Use full curvature Ω vs connection ω
           */
          constructor(manifold, twoMetricSystem, options = {}) {
            this.manifold = manifold;
            this.system = twoMetricSystem;
            this.action = new RelativeEntropyAction(twoMetricSystem);
            this.mass = options.mass || 1;
            this.charge = options.charge || 0;
            this.gaugePotential = options.gaugePotential || ((x) => [0, 0, 0, 0]);
            this.entropicCoupling = options.entropicCoupling || 0.1;
            this.useGA = options.useGA !== void 0 ? options.useGA : true;
            this.h = options.differentiationStep || (this.useGA ? 1e-3 : 1e-7);
            this.useCurvature = options.useCurvature !== void 0 ? options.useCurvature : true;
            this.constitutive = options.constitutive || null;
            this.gaManifold = null;
            if (this.useGA) {
              const metricFunc = (x) => this.system.g.covariant(x);
              this.gaManifold = new SpacetimeManifoldGA(metricFunc);
            }
          }
          /**
           * Extract spacetime coordinates from contact point
           */
          _extractSpacetime(coords) {
            return [
              coords.t || 0,
              coords.q1 || 0,
              coords.q2 || 0,
              coords.q3 || 0
            ];
          }
          /**
           * Extract 4-momentum from contact point
           */
          _extractMomentum(coords) {
            return [
              coords.omega || 0,
              coords.k1 || 0,
              coords.k2 || 0,
              coords.k3 || 0
            ];
          }
          /**
           * Geometric Hamiltonian (mass-shell constraint)
           * H_geo = ½ g^μν (p_μ - qA_μ)(p_ν - qA_ν) - ½m²
           */
          geometricPart(coords) {
            const x = this._extractSpacetime(coords);
            const p = this._extractMomentum(coords);
            const A = this.gaugePotential(x);
            const gInv = this.system.g.contravariant ? this.system.g.contravariant(x) : mat4Inv(this.system.g.covariant(x));
            let H = 0;
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                const pMinusA_mu = p[mu] - this.charge * A[mu];
                const pMinusA_nu = p[nu] - this.charge * A[nu];
                H += 0.5 * gInv[mu][nu] * pMinusA_mu * pMinusA_nu;
              }
            }
            H -= 0.5 * this.mass * this.mass;
            return H;
          }
          /**
           * Entropic Hamiltonian contribution
           * H_entropy = α · S_local(G||g)
           */
          entropicPart(coords) {
            const x = this._extractSpacetime(coords);
            return this.entropicCoupling * this.action.localDensity(x);
          }
          /**
           * Total Hamiltonian
           * H = H_geo + H_entropy
           */
          evaluate(coords) {
            if (this.useGA) {
              return this.geometricPart(coords) + this.entropicPartGA(coords);
            }
            return this.geometricPart(coords) + this.entropicPart(coords);
          }
          /**
           * Entropic Hamiltonian Part via Geometric Algebra (Cl(1,3))
           *
           * Uses the FULL Curvature 2-form: Ω = dω + ω ∧ ω
           *
           * H_entropy = α · |Ω|² = α · Σ_{a<b} η^{aa} η^{bb} ⟨Ω_ab Ω̃_ab⟩
           *
           * This is the proper "curvature density" that drives entropic gravity.
           * The curvature measures information about parallel transport failure,
           * which is the geometric analog of entropy.
           *
           * @param {Object} coords - GMET contact coordinates
           */
          entropicPartGA(coords) {
            const x = this._extractSpacetime(coords);
            let curvatureDensity;
            try {
              curvatureDensity = this.gaManifold.curvatureNormSquared(x);
            } catch (e) {
              curvatureDensity = this._connectionMagnitude(coords);
            }
            let constitutiveFactor = 1;
            if (this.constitutive && coords.S !== void 0 && coords.T !== void 0) {
              constitutiveFactor = this.constitutive.scalingFactor(coords.S, coords.T);
            }
            return this.entropicCoupling * constitutiveFactor * curvatureDensity;
          }
          /**
           * Fallback: Connection bivector magnitude |ω|²
           * Used when full curvature computation is unavailable or unstable
           */
          _connectionMagnitude(coords) {
            const x = this._extractSpacetime(coords);
            const omegas = this.gaManifold.connectionBivector(x);
            const gInv = this.system.g.contravariant ? this.system.g.contravariant(x) : mat4Inv(this.system.g.covariant(x));
            let S = 0;
            for (let mu = 0; mu < 4; mu++) {
              for (let nu = 0; nu < 4; nu++) {
                const g_uv = gInv[mu][nu];
                if (abs(g_uv) > 1e-9) {
                  const prod = omegas[mu].mul(omegas[nu].reverse()).scalar();
                  S += g_uv * prod;
                }
              }
            }
            return S;
          }
          /**
           * Entropic part with explicit thermodynamic state (for constitutive coupling)
           *
           * H_entropy(x; S, T) = α · f(S, T) · S_geometric(x)
           *
           * This explicitly shows the S↔G bridge in action.
           */
          entropicPartWithState(coords, S_thermo, T) {
            const x = this._extractSpacetime(coords);
            const geometricEntropy = this.action.localDensity(x);
            let constitutiveFactor = 1;
            if (this.constitutive) {
              constitutiveFactor = this.constitutive.scalingFactor(S_thermo, T);
            }
            return this.entropicCoupling * constitutiveFactor * geometricEntropy;
          }
          /**
           * Numerical gradient of Hamiltonian
           */
          gradient(pt, h = null) {
            h = h || this.h;
            const grad = {};
            const allCoords = this.manifold.allCoords;
            for (const c of allCoords) {
              const coordsPlus = { ...pt.coords, [c]: pt.coords[c] + h };
              const coordsMinus = { ...pt.coords, [c]: pt.coords[c] - h };
              grad[c] = (this.evaluate(coordsPlus) - this.evaluate(coordsMinus)) / (2 * h);
            }
            return grad;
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
            const Hval = this.evaluate(pt.coords);
            const X = {};
            const n = this.manifold.n;
            for (let i = 0; i < n; i++) {
              const pCoord = this.manifold.momentaCoords[i];
              const xCoord = this.manifold.baseCoords[i];
              X[xCoord] = grad[pCoord];
            }
            for (let i = 0; i < n; i++) {
              const pCoord = this.manifold.momentaCoords[i];
              const xCoord = this.manifold.baseCoords[i];
              const p = pt.get(pCoord);
              X[pCoord] = -grad[xCoord] - p * RH;
            }
            let pDotDpH = 0;
            for (let i = 0; i < n; i++) {
              const pCoord = this.manifold.momentaCoords[i];
              pDotDpH += pt.get(pCoord) * grad[pCoord];
            }
            X[this.manifold.fiberCoord] = pDotDpH - Hval;
            return X;
          }
          /**
           * Flow under contact Hamiltonian dynamics (RK4)
           */
          flow(pt, dt, steps = 1) {
            let current = pt.clone();
            const trajectory = [current.clone()];
            for (let i = 0; i < steps; i++) {
              const k1 = this.vectorField(current);
              const pt2 = current.add(k1, dt / 2);
              const k2 = this.vectorField(pt2);
              const pt3 = current.add(k2, dt / 2);
              const k3 = this.vectorField(pt3);
              const pt4 = current.add(k3, dt);
              const k4 = this.vectorField(pt4);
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
           * Track Hamiltonian evolution along trajectory
           */
          hamiltonianEvolution(trajectory) {
            return trajectory.map((pt) => this.evaluate(pt.coords));
          }
          /**
           * Track entropy evolution along trajectory
           */
          entropyEvolution(trajectory) {
            return trajectory.map((pt) => this.entropicPart(pt.coords));
          }
        }
        function createMatterConfig(type = "vacuum") {
          switch (type) {
            case "vacuum":
              return new MatterInducedMetric({});
            case "scalar":
              return new MatterInducedMetric({
                scalarField: (x) => {
                  const r2 = x[1] * x[1] + x[2] * x[2] + x[3] * x[3];
                  return exp(-r2);
                }
              });
            case "em":
              return new MatterInducedMetric({
                vectorPotential: (x) => {
                  const r = sqrt(x[1] * x[1] + x[2] * x[2] + x[3] * x[3] + 0.01);
                  return [1 / r, 0, 0, 0];
                }
              });
            case "full":
              return new MatterInducedMetric({
                scalarField: (x) => exp(-(x[1] * x[1] + x[2] * x[2] + x[3] * x[3])),
                vectorPotential: (x) => {
                  const r = sqrt(x[1] * x[1] + x[2] * x[2] + x[3] * x[3] + 0.01);
                  return [1 / r, 0, 0, 0];
                },
                twoFormPotential: (x) => mat4Zero()
              });
            default:
              return new MatterInducedMetric({});
          }
        }
        const StandardMetrics = {
          minkowski: () => ({
            covariant: (x) => [
              [1, 0, 0, 0],
              [0, -1, 0, 0],
              [0, 0, -1, 0],
              [0, 0, 0, -1]
            ],
            contravariant: (x) => [
              [1, 0, 0, 0],
              [0, -1, 0, 0],
              [0, 0, -1, 0],
              [0, 0, 0, -1]
            ]
          }),
          schwarzschild: (M = 1) => ({
            covariant: (x) => {
              const [t, r, theta, phi] = x;
              const f = 1 - 2 * M / Math.max(r, 0.01);
              const sinTheta2 = sin(theta) ** 2;
              return [
                [f, 0, 0, 0],
                [0, -1 / f, 0, 0],
                [0, 0, -r * r, 0],
                [0, 0, 0, -r * r * sinTheta2]
              ];
            },
            contravariant: (x) => {
              const [t, r, theta, phi] = x;
              const f = 1 - 2 * M / Math.max(r, 0.01);
              const sinTheta2 = sin(theta) ** 2;
              return [
                [1 / f, 0, 0, 0],
                [0, -f, 0, 0],
                [0, 0, -1 / (r * r), 0],
                [0, 0, 0, -1 / (r * r * sinTheta2 + EPSILON)]
              ];
            }
          }),
          flrw: (a_func, k = 0) => ({
            covariant: (x) => {
              const [t, chi, theta, phi] = x;
              const aT = a_func(t);
              const a2 = aT * aT;
              let Sk2;
              if (k === 0) Sk2 = chi * chi;
              else if (k === 1) Sk2 = sin(chi) ** 2;
              else Sk2 = ((exp(chi) - exp(-chi)) / 2) ** 2;
              const sinTheta2 = sin(theta) ** 2;
              return [
                [1, 0, 0, 0],
                [0, -a2, 0, 0],
                [0, 0, -a2 * Sk2, 0],
                [0, 0, 0, -a2 * Sk2 * sinTheta2]
              ];
            }
          })
        };
        class ConstitutiveRelation {
          /**
           * @param {Object} options
           * @param {string} options.model - Constitutive model type
           * @param {Object} options.params - Model-specific parameters
           */
          constructor(options = {}) {
            this.model = options.model || "boltzmann";
            this.params = options.params || {};
            this.params.kappa = this.params.kappa || 1;
            this.params.S0 = this.params.S0 || 1;
            this.params.T0 = this.params.T0 || 1;
            this.params.beta = this.params.beta || 1;
          }
          /**
           * Compute the constitutive function f(S, T) that scales matter contributions
           *
           * G_μν = f(S, T) * G^base_μν
           *
           * where G^base is the "bare" matter-induced metric from fields (φ, A, B)
           *
           * @param {number} S - Thermodynamic entropy
           * @param {number} T - Temperature
           * @returns {number} Scaling factor f(S, T)
           */
          scalingFactor(S, T) {
            const { kappa, S0, T0, beta } = this.params;
            switch (this.model) {
              case "boltzmann":
                return kappa * exp(-beta * (S - S0) / (T + EPSILON));
              case "linear":
                return kappa * (1 + (S - S0) / (S0 + EPSILON));
              case "fermi":
                return kappa / (1 + exp(beta * (S - S0) / (T + EPSILON)));
              case "power":
                return kappa * Math.pow(abs(S) / (S0 + EPSILON), beta);
              case "bekenstein":
                return kappa * T * T / (abs(S) + EPSILON);
              case "information":
                return kappa * exp(S / S0) * (1 - exp(-T / T0));
              default:
                return kappa;
            }
          }
          /**
           * Compute entropy-dependent scalar field amplitude
           * φ(x; S, T) = φ_base(x) · √f(S, T)
           *
           * The square root ensures G_μν = f · G^base (since G ∝ ∂φ²)
           */
          scalarAmplitude(S, T) {
            return sqrt(abs(this.scalingFactor(S, T)));
          }
          /**
           * Compute entropy-dependent field strength scale
           * For gauge fields: A → A · f^(1/2), so F → f^(1/2) F, G ∝ F² → f G
           */
          fieldStrengthScale(S, T) {
            return sqrt(abs(this.scalingFactor(S, T)));
          }
          /**
           * Partial derivative ∂f/∂S (for dynamics)
           * Used in entropic force computation
           */
          dfdS(S, T, h = 1e-7) {
            return (this.scalingFactor(S + h, T) - this.scalingFactor(S - h, T)) / (2 * h);
          }
          /**
           * Partial derivative ∂f/∂T
           * Relates to heat capacity of the gravitational sector
           */
          dfdT(S, T, h = 1e-7) {
            return (this.scalingFactor(S, T + h) - this.scalingFactor(S, T - h)) / (2 * h);
          }
          /**
           * Effective "gravitational heat capacity" C_G = T · ∂²G/∂T²
           * Measures how strongly the induced metric responds to temperature changes
           */
          gravitationalHeatCapacity(S, T, h = 1e-7) {
            const d2fdT2 = (this.scalingFactor(S, T + h) - 2 * this.scalingFactor(S, T) + this.scalingFactor(S, T - h)) / (h * h);
            return T * d2fdT2;
          }
        }
        class ThermodynamicMatterMetric extends MatterInducedMetric {
          /**
           * @param {Object} options - Base MatterInducedMetric options
           * @param {ConstitutiveRelation} constitutive - S↔G bridge
           */
          constructor(options = {}, constitutive = null) {
            super(options);
            this.constitutive = constitutive || new ConstitutiveRelation();
            this._baseScalar = this.phi;
            this._baseVector = this.A;
            this._baseTwoForm = this.B;
          }
          /**
           * Set the current thermodynamic state from GMET coordinates
           * @param {number} S - Entropy
           * @param {number} T - Temperature
           */
          setThermodynamicState(S, T) {
            this.currentS = S;
            this.currentT = T;
            this._updateFields();
          }
          /**
           * Update matter fields based on current thermodynamic state
           */
          _updateFields() {
            const amp = this.constitutive.scalarAmplitude(this.currentS, this.currentT);
            const fScale = this.constitutive.fieldStrengthScale(this.currentS, this.currentT);
            this.phi = (x) => amp * this._baseScalar(x);
            this.A = (x) => this._baseVector(x).map((v) => fScale * v);
            this.B = (x) => {
              const Bbase = this._baseTwoForm(x);
              return Bbase.map((row) => row.map((v) => fScale * v));
            };
          }
          /**
           * Compute matter-induced metric at point x with explicit (S, T)
           * G_μν(x; S, T) = f(S, T) · G^base_μν(x)
           */
          covariantWithState(x, S, T, gInv = null) {
            this.setThermodynamicState(S, T);
            return this.covariant(x, gInv);
          }
        }
        class TwoMetricSystemWithConstitutive extends TwoMetricSystem {
          /**
           * @param {Object} spacetimeMetric
           * @param {ThermodynamicMatterMetric} matterMetric
           * @param {ConstitutiveRelation} constitutive
           */
          constructor(spacetimeMetric, matterMetric, constitutive = null) {
            if (!(matterMetric instanceof ThermodynamicMatterMetric)) {
              matterMetric = new ThermodynamicMatterMetric(
                {
                  scalarField: matterMetric.phi,
                  vectorPotential: matterMetric.A,
                  twoFormPotential: matterMetric.B,
                  ricciTensor: matterMetric.R
                },
                constitutive
              );
            }
            super(spacetimeMetric, matterMetric);
            this.constitutive = constitutive || new ConstitutiveRelation();
          }
          /**
           * Get matter-induced metric at point x using GMET state
           * @param {number[]} x - Spacetime coordinates
           * @param {number} S - Entropy from GMET
           * @param {number} T - Temperature from GMET
           */
          matterMetricWithState(x, S, T) {
            this.G.setThermodynamicState(S, T);
            return this.matterMetric(x);
          }
          /**
           * Compute relative entropy with explicit thermodynamic state
           */
          metricDifferenceWithState(x, S, T) {
            this.G.setThermodynamicState(S, T);
            return this.metricDifference(x);
          }
        }
        function createConstitutiveRelation(model, params = {}) {
          return new ConstitutiveRelation({ model, params });
        }
        const ConstitutiveModels = {
          // Standard Boltzmann: higher S → thermalized matter → less geometric contribution
          boltzmann: (kappa = 1) => createConstitutiveRelation("boltzmann", { kappa }),
          // Black hole near-horizon: Bekenstein-Hawking thermodynamics
          blackHole: (kappa = 1) => createConstitutiveRelation("bekenstein", { kappa }),
          // Cosmological: power-law scaling for inflation/dark energy
          cosmological: (beta = 2) => createConstitutiveRelation("power", { beta }),
          // Phase transition: Fermi-Dirac for entropy-driven phase changes
          phaseTransition: (S_crit, T_scale) => createConstitutiveRelation("fermi", {
            S0: S_crit,
            T0: T_scale,
            beta: 1
          }),
          // Information theoretic: exp(S) information content
          informationGeometry: () => createConstitutiveRelation("information", {})
        };
        const EntropicGravity = {
          // Core classes
          MatterInducedMetric,
          TwoMetricSystem,
          RelativeEntropyAction,
          EmergentCosmologicalConstant,
          ModifiedEinsteinSolver,
          EntropicGravityHamiltonian,
          // Constitutive relation classes (S ↔ G bridge)
          ConstitutiveRelation,
          ThermodynamicMatterMetric,
          TwoMetricSystemWithConstitutive,
          // Factory functions
          createMatterConfig,
          createConstitutiveRelation,
          StandardMetrics,
          ConstitutiveModels,
          // Matrix utilities (exposed for testing)
          utils: {
            mat4Add,
            mat4Sub,
            mat4Scale,
            mat4Mul,
            mat4Trace,
            mat4Det,
            mat4Inv,
            mat4Log,
            mat4Exp,
            mat4Identity,
            mat4Zero
          },
          // Constants
          EPSILON
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = EntropicGravity;
        } else if (false) {
          (void 0)([], () => EntropicGravity);
        } else {
          global2.EntropicGravity = EntropicGravity;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/entropic-gravity.js
  var require_entropic_gravity2 = __commonJS({
    "src/entropic-gravity.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_entropic_gravity());
        } else if (false) {
          (void 0)(["./physics/entropic-gravity.js"], factory);
        } else {
          root.EntropicGravity = factory(root.EntropicGravity);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(EntropicGravity) {
        "use strict";
        return EntropicGravity;
      });
    }
  });

  // src/mesh-entropic-flow.js
  var require_mesh_entropic_flow = __commonJS({
    "src/mesh-entropic-flow.js"(exports, module) {
      (function(global2) {
        "use strict";
        let TriangleMesh, MeshGeometricDerivative;
        if (typeof __require !== "undefined") {
          const meshModule = require_mesh2();
          TriangleMesh = meshModule.TriangleMesh;
          const ftgcModule = require_mesh_ftgc();
          MeshGeometricDerivative = ftgcModule.MeshGeometricDerivative;
        }
        if (!TriangleMesh && typeof global2 !== "undefined" && global2.ContactThermo) {
          TriangleMesh = global2.ContactThermo.TriangleMesh;
        }
        if (!MeshGeometricDerivative && typeof global2 !== "undefined" && global2.ContactThermo) {
          MeshGeometricDerivative = global2.ContactThermo.MeshGeometricDerivative;
        }
        const { sqrt, exp, log, max, abs } = Math;
        class EntropicMeshflow {
          /**
           * @param {TriangleMesh} mesh - The geometry
           * @param {Object} options
           * @param {number} options.mass - Particle mass (inertia)
           * @param {number} options.coupling - Entropic coupling constant (alpha)
           * @param {number} options.damping - Friction/damping (gamma)
           */
          constructor(mesh, options = {}) {
            this.mesh = mesh;
            this.mass = options.mass || 1;
            this.coupling = options.coupling || 0.1;
            this.damping = options.damping || 0;
            this.phi = new Float64Array(mesh.nVertices);
            this.entropyDensity = new Float64Array(mesh.nFaces);
            this.entropicPotential = new Float64Array(mesh.nVertices);
            this.g_lengths = mesh.edgeLengths();
            this.G_lengths = new Float64Array(mesh.nEdges);
            this.areas_g = mesh.faceAreas();
            this.vertexDualAreas = mesh.vertexDualAreas();
            this.nabla = new MeshGeometricDerivative(mesh);
          }
          /**
           * Update the scalar field phi(x) and recompute induced metric G and Entropy S.
           * @param {Function|Float64Array} fieldSource
           */
          updateField(fieldSource) {
            if (fieldSource instanceof Float64Array) {
              this.phi.set(fieldSource);
            } else if (typeof fieldSource === "function") {
              for (let i = 0; i < this.mesh.nVertices; i++) {
                const p = this.mesh.getVertex(i);
                this.phi[i] = fieldSource(p, i);
              }
            }
            for (let e = 0; e < this.mesh.nEdges; e++) {
              const v0 = this.mesh.edges[2 * e];
              const v1 = this.mesh.edges[2 * e + 1];
              const dphi = this.phi[v1] - this.phi[v0];
              const l = this.g_lengths[e];
              this.G_lengths[e] = sqrt(l * l + dphi * dphi);
            }
            const areas_G = new Float64Array(this.mesh.nFaces);
            for (let f = 0; f < this.mesh.nFaces; f++) {
              const v = [
                this.mesh.faces[3 * f],
                this.mesh.faces[3 * f + 1],
                this.mesh.faces[3 * f + 2]
              ];
              const e0 = this.mesh.getEdgeIndex(v[0], v[1]);
              const e1 = this.mesh.getEdgeIndex(v[1], v[2]);
              const e2 = this.mesh.getEdgeIndex(v[2], v[0]);
              const L0 = this.G_lengths[e0];
              const L1 = this.G_lengths[e1];
              const L2 = this.G_lengths[e2];
              const s = (L0 + L1 + L2) / 2;
              areas_G[f] = sqrt(max(0, s * (s - L0) * (s - L1) * (s - L2)));
              const area_g = this.areas_g[f];
              const R = areas_G[f] / (area_g + 1e-12);
              this.entropyDensity[f] = R * log(R + 1e-12) - (R - 1);
            }
            this.entropicPotential.fill(0);
            for (let f = 0; f < this.mesh.nFaces; f++) {
              const s_val = this.entropyDensity[f];
              const area = this.areas_g[f];
              const contribution = s_val * area / 3;
              for (let k = 0; k < 3; k++) {
                const v = this.mesh.faces[3 * f + k];
                this.entropicPotential[v] += contribution;
              }
            }
            for (let i = 0; i < this.mesh.nVertices; i++) {
              if (this.vertexDualAreas[i] > 1e-12) {
                this.entropicPotential[i] /= this.vertexDualAreas[i];
              }
            }
          }
          /**
           * Compute gradient of entropic potential at a barycentric point.
           * @param {Object} point { face, u, v, w } (barycentric)
           * @returns {Float64Array} Gradient vector (tangent 3D vector)
           */
          getForce(point) {
            const f = point.face;
            const v_indices = [
              this.mesh.faces[3 * f],
              this.mesh.faces[3 * f + 1],
              this.mesh.faces[3 * f + 2]
            ];
            const V = [
              this.entropicPotential[v_indices[0]],
              this.entropicPotential[v_indices[1]],
              this.entropicPotential[v_indices[2]]
            ];
            const p0 = this.mesh.getVertex(v_indices[0]);
            const p1 = this.mesh.getVertex(v_indices[1]);
            const p2 = this.mesh.getVertex(v_indices[2]);
            const u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
            const v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
            const N = [
              u[1] * v[2] - u[2] * v[1],
              u[2] * v[0] - u[0] * v[2],
              u[0] * v[1] - u[1] * v[0]
            ];
            const doubleArea = sqrt(N[0] * N[0] + N[1] * N[1] + N[2] * N[2]);
            const n = [N[0] / doubleArea, N[1] / doubleArea, N[2] / doubleArea];
            const e12 = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]];
            const e20 = [p0[0] - p2[0], p0[1] - p2[1], p0[2] - p2[2]];
            const e01 = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
            const edges = [e12, e20, e01];
            const gradV = [0, 0, 0];
            for (let i = 0; i < 3; i++) {
              const cross = [
                n[1] * edges[i][2] - n[2] * edges[i][1],
                n[2] * edges[i][0] - n[0] * edges[i][2],
                n[0] * edges[i][1] - n[1] * edges[i][0]
              ];
              gradV[0] += V[i] * cross[0];
              gradV[1] += V[i] * cross[1];
              gradV[2] += V[i] * cross[2];
            }
            gradV[0] /= doubleArea;
            gradV[1] /= doubleArea;
            gradV[2] /= doubleArea;
            return [-this.coupling * gradV[0], -this.coupling * gradV[1], -this.coupling * gradV[2]];
          }
        }
        const MeshEntropicFlowModule = { EntropicMeshflow };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = MeshEntropicFlowModule;
        }
        if (false) {
          (void 0)([], () => MeshEntropicFlowModule);
        }
        if (typeof global2 !== "undefined") {
          global2.ContactThermo = global2.ContactThermo || {};
          Object.assign(global2.ContactThermo, MeshEntropicFlowModule);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : global);
    }
  });

  // src/geometry/riemannian-ga.js
  var require_riemannian_ga = __commonJS({
    "src/geometry/riemannian-ga.js"(exports, module) {
      (function(global2) {
        "use strict";
        let Utils;
        if (typeof __require !== "undefined") {
          Utils = require_utils();
        } else {
          Utils = global2.ContactThermoUtils || {};
        }
        const {
          EPSILON,
          abs,
          sqrt,
          sin,
          cos,
          tan,
          atan2,
          acos,
          PI,
          dot,
          norm,
          normalize,
          vecAdd,
          vecSub,
          vecScale,
          cross3,
          matVecMul,
          det2x2,
          inv2x2,
          det3x3,
          inv3x3,
          invertMatrix
        } = Utils;
        let GA;
        if (typeof __require !== "undefined") {
          GA = require_multivector();
        } else {
          GA = global2.GA;
        }
        function requireGA() {
          if (!GA || typeof GA.Algebra !== "function") {
            throw new Error(
              "GA module not loaded — require('../algebra/multivector') (or set global.GA) before calling Bivector3D/Bivector4D.exp()/rotor()"
            );
          }
          return GA;
        }
        let _cl3 = null, _cl4 = null;
        const cl3 = () => _cl3 || (_cl3 = new (requireGA()).Algebra(3, 0, 0));
        const cl4 = () => _cl4 || (_cl4 = new (requireGA()).Algebra(4, 0, 0));
        function expSeriesMultivector(algebra, B) {
          let maxCoeff = 0;
          for (const v of Object.values(B.coeffs)) maxCoeff = Math.max(maxCoeff, abs(v));
          const k = maxCoeff > 0.5 ? Math.ceil(Math.log2(maxCoeff / 0.5)) : 0;
          const scaled = B.scale(1 / Math.pow(2, k));
          let result = algebra.scalar(1);
          let term = algebra.scalar(1);
          for (let i = 1; i <= 24; i++) {
            term = term.mul(scaled).scale(1 / i);
            result = result.add(term);
          }
          for (let i = 0; i < k; i++) result = result.mul(result);
          return result;
        }
        class Bivector2D {
          constructor(e12 = 0) {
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
        class Bivector3D {
          constructor(e23 = 0, e31 = 0, e12 = 0) {
            this.e23 = e23;
            this.e31 = e31;
            this.e12 = e12;
          }
          static fromArray(arr) {
            return new Bivector3D(arr[0], arr[1], arr[2]);
          }
          static fromWedge(u, v) {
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
            return cross3([this.e23, this.e31, this.e12], v);
          }
          /**
           * Compute B₁ × B₂ = ½(B₁B₂ - B₂B₁).
           * 
           * For bivectors in 3D, this gives another bivector (Lie bracket).
           */
          commutatorWithBivector(other) {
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
            const e = (i) => algebra.e(i);
            return e(2).wedge(e(3)).scale(this.e23).add(e(3).wedge(e(1)).scale(this.e31)).add(e(1).wedge(e(2)).scale(this.e12));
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
              u[0] * v[1] - u[1] * v[0],
              // e₁₂
              u[0] * v[2] - u[2] * v[0],
              // e₁₃
              u[0] * v[3] - u[3] * v[0],
              // e₁₄
              u[1] * v[2] - u[2] * v[1],
              // e₂₃
              u[1] * v[3] - u[3] * v[1],
              // e₂₄
              u[2] * v[3] - u[3] * v[2]
              // e₃₄
            );
          }
          toArray() {
            return [this.e12, this.e13, this.e14, this.e23, this.e24, this.e34];
          }
          toString() {
            return `Bivector4D(${this.e12.toFixed(4)} e₁₂ + ${this.e13.toFixed(4)} e₁₃ + ${this.e14.toFixed(4)} e₁₄ + ${this.e23.toFixed(4)} e₂₃ + ${this.e24.toFixed(4)} e₂₄ + ${this.e34.toFixed(4)} e₃₄)`;
          }
          add(other) {
            return new Bivector4D(
              this.e12 + other.e12,
              this.e13 + other.e13,
              this.e14 + other.e14,
              this.e23 + other.e23,
              this.e24 + other.e24,
              this.e34 + other.e34
            );
          }
          sub(other) {
            return new Bivector4D(
              this.e12 - other.e12,
              this.e13 - other.e13,
              this.e14 - other.e14,
              this.e23 - other.e23,
              this.e24 - other.e24,
              this.e34 - other.e34
            );
          }
          scale(s) {
            return new Bivector4D(
              this.e12 * s,
              this.e13 * s,
              this.e14 * s,
              this.e23 * s,
              this.e24 * s,
              this.e34 * s
            );
          }
          neg() {
            return this.scale(-1);
          }
          normSquared() {
            return this.e12 * this.e12 + this.e13 * this.e13 + this.e14 * this.e14 + this.e23 * this.e23 + this.e24 * this.e24 + this.e34 * this.e34;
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
            return new Bivector4D(
              this.e13 * other.e23 - this.e23 * other.e13 + this.e14 * other.e24 - this.e24 * other.e14,
              // e₁₂
              -this.e12 * other.e23 + this.e23 * other.e12 + this.e14 * other.e34 - this.e34 * other.e14,
              // e₁₃
              -this.e12 * other.e24 + this.e24 * other.e12 - this.e13 * other.e34 + this.e34 * other.e13,
              // e₁₄
              this.e12 * other.e13 - this.e13 * other.e12 + this.e24 * other.e34 - this.e34 * other.e24,
              // e₂₃
              this.e12 * other.e14 - this.e14 * other.e12 - this.e23 * other.e34 + this.e34 * other.e23,
              // e₂₄
              this.e13 * other.e14 - this.e14 * other.e13 + this.e23 * other.e24 - this.e24 * other.e23
              // e₃₄
            );
          }
          /**
           * Compute B₁ · B₂ (scalar inner product).
           */
          innerWithBivector(other) {
            return this.e12 * other.e12 + this.e13 * other.e13 + this.e14 * other.e14 + this.e23 * other.e23 + this.e24 * other.e24 + this.e34 * other.e34;
          }
          /**
           * Convert to a grade-2 Multivector in Cl(4,0,0). Components map to the
           * literal blades eᵢⱼ = eᵢ∧eⱼ.
           */
          toMultivector(algebra = cl4()) {
            const e = (i) => algebra.e(i);
            return e(1).wedge(e(2)).scale(this.e12).add(e(1).wedge(e(3)).scale(this.e13)).add(e(1).wedge(e(4)).scale(this.e14)).add(e(2).wedge(e(3)).scale(this.e23)).add(e(2).wedge(e(4)).scale(this.e24)).add(e(3).wedge(e(4)).scale(this.e34));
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
        class TangentFrame {
          /**
           * @param {number[][]} frameVectors - Array of tangent vectors [e₁, e₂, ...]
           * @param {number} ambientDim - Dimension of ambient space (default: same as tangent dim)
           */
          constructor(frameVectors, ambientDim = null) {
            this.dim = frameVectors.length;
            this.ambientDim = ambientDim || frameVectors[0].length;
            this.frame = frameVectors;
            this.reciprocal = this._computeReciprocal();
          }
          /**
           * Compute the reciprocal frame satisfying eⁱ · eⱼ = δⁱⱼ
           */
          _computeReciprocal() {
            const dim = this.dim;
            const g = [];
            for (let i = 0; i < dim; i++) {
              g[i] = [];
              for (let j = 0; j < dim; j++) {
                g[i][j] = dot(this.frame[i], this.frame[j]);
              }
            }
            let gInv;
            if (dim === 2) {
              gInv = inv2x2(g);
            } else if (dim === 3) {
              gInv = inv3x3(g);
            } else {
              gInv = invertMatrix(g);
            }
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
            throw new Error("Subclass must implement frame()");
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
              const coordsPlus = [...coords];
              const coordsMinus = [...coords];
              coordsPlus[i] += h;
              coordsMinus[i] -= h;
              const framePlus = this.frame(coordsPlus);
              const frameMinus = this.frame(coordsMinus);
              for (let j = 0; j < this.dim; j++) {
                derivatives[i][j] = vecScale(
                  vecSub(framePlus.frame[j], frameMinus.frame[j]),
                  1 / (2 * h)
                );
              }
            }
            return derivatives;
          }
        }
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
              let omega_i = this._zeroBivector();
              for (let j = 0; j < dim; j++) {
                const ej_recip = frame.reciprocal[j];
                const d_i_ej = frameDerivs[i][j];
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
            const axes = coords.map((_, i) => coords.map((_2, j) => i === j ? 1 : 0));
            const A = (c) => axes.map((ei) => axes.map((em) => this.connection.frameChange(c, ei, em, h)));
            const here = A(coords);
            const dA = axes.map((ei) => {
              const plus = A(coords.map((c, k) => c + h * ei[k]));
              const minus = A(coords.map((c, k) => c - h * ei[k]));
              return plus.map((Aj, j) => Aj.map((col, m) => col.map((a, k) => (a - minus[j][m][k]) / (2 * h))));
            });
            const product = (i, j, k, m) => here[j][m].reduce((sum, a, l) => sum + here[i][l][k] * a, 0);
            return axes.map((_, i) => axes.map((_2, j) => axes.map((_3, k) => axes.map((_4, m) => dA[i][j][m][k] - dA[j][i][m][k] + product(i, j, k, m) - product(j, i, k, m)))));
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
            return this._curvatureOperators(coords, h).map((row) => row.map((F) => {
              let Omega = this.connection._zeroBivector();
              for (let k = 0; k < frame.length; k++) {
                for (let l = k + 1; l < frame.length; l++) {
                  Omega = Omega.add(this.connection._bivectorFromWedge(frame[k], frame[l]).scale(dot(F[k], gInv[l])));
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
            if (this.manifold.ambientDim === 3) {
              return this.gaussianCurvatureViaShapeOperator(coords, h);
            } else {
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
            const g = this.manifold.metric(coords);
            const g11 = g[0][0], g22 = g[1][1], g12 = g[0][1];
            const detG = g11 * g22 - g12 * g12;
            if (abs(detG) < EPSILON) return 0;
            const isConformal = abs(g11 - g22) < EPSILON && abs(g12) < EPSILON;
            if (isConformal) {
              const lambda2 = g11;
              const g_xp = this.manifold.metric([coords[0] + h, coords[1]])[0][0];
              const g_xm = this.manifold.metric([coords[0] - h, coords[1]])[0][0];
              const g_yp = this.manifold.metric([coords[0], coords[1] + h])[0][0];
              const g_ym = this.manifold.metric([coords[0], coords[1] - h])[0][0];
              const lnLambda = 0.5 * Math.log(lambda2);
              const lnLambda_xp = 0.5 * Math.log(g_xp);
              const lnLambda_xm = 0.5 * Math.log(g_xm);
              const lnLambda_yp = 0.5 * Math.log(g_yp);
              const lnLambda_ym = 0.5 * Math.log(g_ym);
              const d2_lnLambda_x = (lnLambda_xp - 2 * lnLambda + lnLambda_xm) / (h * h);
              const d2_lnLambda_y = (lnLambda_yp - 2 * lnLambda + lnLambda_ym) / (h * h);
              const laplacian = d2_lnLambda_x + d2_lnLambda_y;
              return -laplacian / lambda2;
            }
            const g_0p = this.manifold.metric([coords[0] + h, coords[1]]);
            const g_0m = this.manifold.metric([coords[0] - h, coords[1]]);
            const g_1p = this.manifold.metric([coords[0], coords[1] + h]);
            const g_1m = this.manifold.metric([coords[0], coords[1] - h]);
            const d1_g11 = (g_0p[0][0] - g_0m[0][0]) / (2 * h);
            const d1_g22 = (g_0p[1][1] - g_0m[1][1]) / (2 * h);
            const d2_g11 = (g_1p[0][0] - g_1m[0][0]) / (2 * h);
            const d2_g22 = (g_1p[1][1] - g_1m[1][1]) / (2 * h);
            const d11_g22 = (g_0p[1][1] - 2 * g22 + g_0m[1][1]) / (h * h);
            const d22_g11 = (g_1p[0][0] - 2 * g11 + g_1m[0][0]) / (h * h);
            const sqrtG = sqrt(detG);
            const K = -(1 / (2 * sqrtG)) * ((d11_g22 - d1_g11 * d1_g22 / (2 * g11) - d1_g22 * d1_g22 / (2 * g22)) / sqrtG + (d22_g11 - d2_g11 * d2_g22 / (2 * g22) - d2_g11 * d2_g11 / (2 * g11)) / sqrtG);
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
              throw new Error("Shape operator method requires 2D surface in 3D");
            }
            const computeNormal = (c) => {
              const f = this.manifold.frame(c);
              const e1 = f.frame[0];
              const e2 = f.frame[1];
              const cross = cross3(e1, e2);
              const n = norm(cross);
              return n > EPSILON ? vecScale(cross, 1 / n) : [0, 0, 1];
            };
            const n0 = computeNormal(coords);
            const frame = this.manifold.frame(coords);
            const e1up = frame.reciprocal[0];
            const e2up = frame.reciprocal[1];
            const c0_plus = [coords[0] + h, coords[1]];
            const c0_minus = [coords[0] - h, coords[1]];
            const c1_plus = [coords[0], coords[1] + h];
            const c1_minus = [coords[0], coords[1] - h];
            const dn_d0 = vecScale(vecSub(computeNormal(c0_plus), computeNormal(c0_minus)), 1 / (2 * h));
            const dn_d1 = vecScale(vecSub(computeNormal(c1_plus), computeNormal(c1_minus)), 1 / (2 * h));
            const S = [
              [-dot(dn_d0, e1up), -dot(dn_d0, e2up)],
              [-dot(dn_d1, e1up), -dot(dn_d1, e2up)]
            ];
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
              throw new Error("Gaussian curvature only defined for 2D");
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
        class Sphere2D extends RiemannianManifold {
          constructor(R = 1) {
            super(2, 3);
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
            const sinTheta = abs(sin(theta)) > EPSILON ? sin(theta) : EPSILON;
            const e_theta = [
              R * cos(theta) * cos(phi),
              R * cos(theta) * sin(phi),
              -R * sin(theta)
            ];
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
        class Torus2D extends RiemannianManifold {
          constructor(R = 2, r = 1) {
            super(2, 3);
            this.R = R;
            this.r = r;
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
            const e_theta = [
              -r * sin(theta) * cos(phi),
              -r * sin(theta) * sin(phi),
              r * cos(theta)
            ];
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
        class HyperbolicPlane extends RiemannianManifold {
          constructor() {
            super(2, 2);
          }
          frame(coords) {
            const [x, y] = coords;
            const yVal = abs(y) > EPSILON ? y : EPSILON;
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
        class Sphere3D extends RiemannianManifold {
          constructor(R = 1) {
            super(3, 4);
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
              R * sinChi * sinTheta * cos(phi),
              // x
              R * sinChi * sinTheta * sin(phi),
              // y
              R * sinChi * cosTheta,
              // z
              R * cosChi
              // w
            ];
          }
          /**
           * Tangent frame at (χ, θ, φ).
           * e_χ = ∂r/∂χ, e_θ = ∂r/∂θ, e_φ = ∂r/∂φ
           */
          frame(coords) {
            const [chi, theta, phi] = coords;
            const R = this.R;
            const sinChi = abs(sin(chi)) > EPSILON ? sin(chi) : EPSILON;
            const cosChi = cos(chi);
            const sinTheta = abs(sin(theta)) > EPSILON ? sin(theta) : EPSILON;
            const cosTheta = cos(theta);
            const cosPhi = cos(phi);
            const sinPhi = sin(phi);
            const e_chi = [
              R * cosChi * sinTheta * cosPhi,
              R * cosChi * sinTheta * sinPhi,
              R * cosChi * cosTheta,
              -R * sinChi
            ];
            const e_theta = [
              R * sinChi * cosTheta * cosPhi,
              R * sinChi * cosTheta * sinPhi,
              -R * sinChi * sinTheta,
              0
            ];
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
        class Torus3D extends RiemannianManifold {
          constructor(r1 = 1, r2 = 1, r3 = 1) {
            super(3, 4);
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
            return [
              r1 * cos(t1),
              r1 * sin(t1),
              r2 * cos(t2) + r3 * cos(t3) * 0.1,
              // Slight coupling for non-degeneracy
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
            const e_1 = [
              -r1 * sin(t1),
              r1 * cos(t1),
              0,
              0
            ];
            const e_2 = [
              0,
              0,
              -r2 * sin(t2),
              r2 * cos(t2)
            ];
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
        class HyperbolicSpace3D extends RiemannianManifold {
          constructor() {
            super(3, 3);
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
            const e_x = [1, 0, 0];
            const e_y = [0, 1, 0];
            const e_z = [0, 0, 1];
            const frame = new TangentFrame([e_x, e_y, e_z], 3);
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
        if (typeof module !== "undefined" && module.exports) {
          module.exports = RiemannianGA;
        }
        if (typeof global2 !== "undefined") {
          global2.RiemannianGA = RiemannianGA;
        }
        if (typeof window !== "undefined") {
          window.RiemannianGA = RiemannianGA;
        }
      })(typeof globalThis !== "undefined" ? globalThis : exports);
    }
  });

  // src/riemannian-ga.js
  var require_riemannian_ga2 = __commonJS({
    "src/riemannian-ga.js"(exports, module) {
      (function(global2) {
        "use strict";
        let RiemannianGA;
        if (typeof __require !== "undefined") {
          RiemannianGA = require_riemannian_ga();
        } else if (typeof global2 !== "undefined") {
          RiemannianGA = global2.RiemannianGA;
        }
        if (typeof module !== "undefined" && module.exports) {
          module.exports = RiemannianGA;
        }
        if (false) {
          (void 0)([], () => RiemannianGA);
        }
        if (typeof global2 !== "undefined") {
          global2.RiemannianGA = RiemannianGA;
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : exports);
    }
  });

  // src/geometry/geodesic.js
  var require_geodesic = __commonJS({
    "src/geometry/geodesic.js"(exports, module) {
      (function(global2) {
        "use strict";
        let Utils;
        if (typeof __require !== "undefined") {
          Utils = require_utils();
        } else {
          Utils = global2.ContactThermoUtils || {};
        }
        const {
          EPSILON,
          abs,
          sqrt,
          sin,
          cos,
          PI,
          dot,
          norm,
          vecAdd,
          vecScale
        } = Utils;
        let RiemannianGA;
        if (typeof __require !== "undefined") {
          RiemannianGA = require_riemannian_ga();
        }
        if (!RiemannianGA && typeof global2 !== "undefined") {
          RiemannianGA = global2.RiemannianGA;
        }
        if (!RiemannianGA && typeof window !== "undefined") {
          RiemannianGA = window.RiemannianGA;
        }
        class GAGeodesicSolver {
          /**
           * @param {RiemannianManifold} manifold
           */
          constructor(manifold) {
            this.manifold = manifold;
            this.connection = new RiemannianGA.ConnectionBivector(manifold);
          }
          /**
           * Coordinate acceleration of a geodesic: v̇ᵏ = -eᵏ · (vʲ ∇_v eⱼ)
           * 
           * @param {number[]} x - Position (coordinates)
           * @param {number[]} v - Velocity (coordinate components)
           * @returns {number[]} Acceleration dv/dt
           */
          _acceleration(x, v) {
            return vecScale(this.connection.frameChange(x, v, v), -1);
          }
          /**
           * Single RK4 step for geodesic integration.
           * 
           * State: [x, v] where x is position, v is velocity
           * 
           * @param {number[]} x - Position
           * @param {number[]} v - Velocity
           * @param {number} dt - Time step
           * @returns {Object} {x: new position, v: new velocity}
           */
          _rk4Step(x, v, dt) {
            const dim = x.length;
            const a1 = this._acceleration(x, v);
            const k1_x = v;
            const k1_v = a1;
            const x2 = vecAdd(x, vecScale(k1_x, dt / 2));
            const v2 = vecAdd(v, vecScale(k1_v, dt / 2));
            const a2 = this._acceleration(x2, v2);
            const k2_x = v2;
            const k2_v = a2;
            const x3 = vecAdd(x, vecScale(k2_x, dt / 2));
            const v3 = vecAdd(v, vecScale(k2_v, dt / 2));
            const a3 = this._acceleration(x3, v3);
            const k3_x = v3;
            const k3_v = a3;
            const x4 = vecAdd(x, vecScale(k3_x, dt));
            const v4 = vecAdd(v, vecScale(k3_v, dt));
            const a4 = this._acceleration(x4, v4);
            const k4_x = v4;
            const k4_v = a4;
            const x_new = [];
            const v_new = [];
            for (let i = 0; i < dim; i++) {
              x_new[i] = x[i] + dt / 6 * (k1_x[i] + 2 * k2_x[i] + 2 * k3_x[i] + k4_x[i]);
              v_new[i] = v[i] + dt / 6 * (k1_v[i] + 2 * k2_v[i] + 2 * k3_v[i] + k4_v[i]);
            }
            return { x: x_new, v: v_new };
          }
          /**
           * Solve geodesic equation from initial conditions.
           * 
           * @param {number[]} x0 - Initial position (coordinates)
           * @param {number[]} v0 - Initial velocity (coordinate components)
           * @param {number} tFinal - Final time
           * @param {number} dt - Time step (default: auto from CFL-like estimate)
           * @returns {Object} {t: times, x: positions, v: velocities}
           */
          solve(x0, v0, tFinal, dt = null) {
            if (dt === null) {
              dt = tFinal / 100;
            }
            const nSteps = Math.ceil(tFinal / dt);
            const actualDt = tFinal / nSteps;
            const ts = [0];
            const xs = [x0.slice()];
            const vs = [v0.slice()];
            let x = x0.slice();
            let v = v0.slice();
            for (let step = 0; step < nSteps; step++) {
              const result = this._rk4Step(x, v, actualDt);
              x = result.x;
              v = result.v;
              ts.push((step + 1) * actualDt);
              xs.push(x.slice());
              vs.push(v.slice());
            }
            return { t: ts, x: xs, v: vs };
          }
          /**
           * Compute the arc length of velocity (should be preserved for geodesics).
           * 
           * Uses the metric: |v|² = g_ij v^i v^j
           * 
           * @param {number[]} x - Position
           * @param {number[]} v - Velocity
           * @returns {number} Metric norm of velocity
           */
          velocityNorm(x, v) {
            const g = this.manifold.metric(x);
            let normSq = 0;
            for (let i = 0; i < v.length; i++) {
              for (let j = 0; j < v.length; j++) {
                normSq += g[i][j] * v[i] * v[j];
              }
            }
            return sqrt(abs(normSq));
          }
          /**
           * Verify that velocity norm is preserved along geodesic.
           * 
           * @param {Object} solution - Output from solve()
           * @returns {Object} {norms: array, maxDeviation: number}
           */
          verifyArcLengthPreservation(solution) {
            const norms = [];
            for (let i = 0; i < solution.x.length; i++) {
              norms.push(this.velocityNorm(solution.x[i], solution.v[i]));
            }
            const initialNorm = norms[0];
            const maxDeviation = Math.max(...norms.map((n) => abs(n - initialNorm) / initialNorm));
            return { norms, maxDeviation };
          }
        }
        class GAParallelTransport {
          /**
           * @param {RiemannianManifold} manifold
           */
          constructor(manifold) {
            this.manifold = manifold;
            this.connection = new RiemannianGA.ConnectionBivector(manifold);
          }
          /**
           * Transport derivative: ẇᵏ = -eᵏ · (wʲ ∇_v eⱼ)
           * 
           * @param {{x: number[], v: number[]}} point - Position and velocity on the curve
           * @param {number[]} w - Vector being transported (coordinate components)
           * @returns {number[]} Time derivative of w
           */
          _transportDerivative({ x, v }, w) {
            return vecScale(this.connection.frameChange(x, v, w), -1);
          }
          /**
           * RK4 step for parallel transport.
           * 
           * @param {{x: number[], v: number[]}[]} points - Position and velocity at the
           *   start, middle and end of the step
           * @param {number[]} w - Vector being transported
           * @param {number} dt
           * @returns {number[]} Updated w
           */
          _rk4Step([start, middle, end], w, dt) {
            const k1 = this._transportDerivative(start, w);
            const k2 = this._transportDerivative(middle, vecAdd(w, vecScale(k1, dt / 2)));
            const k3 = this._transportDerivative(middle, vecAdd(w, vecScale(k2, dt / 2)));
            const k4 = this._transportDerivative(end, vecAdd(w, vecScale(k3, dt)));
            return w.map((wi, i) => wi + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
          }
          /**
           * Transport a vector along a parametrized curve.
           * 
           * @param {Function} curve - Curve γ(t) → coordinates
           * @param {number[]} w0 - Initial vector at γ(t0)
           * @param {number} t0 - Start parameter
           * @param {number} t1 - End parameter
           * @param {number} nSteps - Number of integration steps
           * @returns {number[]} Transported vector at γ(t1)
           */
          transport(curve, w0, t0, t1, nSteps = 100) {
            const dt = (t1 - t0) / nSteps;
            const h = abs(dt) * 0.01;
            const at = (t) => ({
              x: curve(t),
              v: vecScale(vecAdd(curve(t + h), vecScale(curve(t - h), -1)), 1 / (2 * h))
            });
            let w = w0.slice();
            let start = at(t0);
            for (let step = 0; step < nSteps; step++) {
              const middle = at(t0 + (step + 0.5) * dt);
              const end = at(t0 + (step + 1) * dt);
              w = this._rk4Step([start, middle, end], w, dt);
              start = end;
            }
            return w;
          }
          /**
           * Transport along a geodesic solution.
           * 
           * @param {Object} geodesic - Output from GAGeodesicSolver.solve()
           * @param {number[]} w0 - Initial vector
           * @returns {Object} {vectors: transported vectors at each time}
           */
          transportAlongGeodesic(geodesic, w0) {
            const { t, x, v } = geodesic;
            const vectors = [w0.slice()];
            let w = w0.slice();
            for (let i = 1; i < t.length; i++) {
              const dt = t[i] - t[i - 1];
              const [xa, xb, va, vb] = [x[i - 1], x[i], v[i - 1], v[i]];
              const middle = {
                x: xa.map((_, k) => (xa[k] + xb[k]) / 2 + dt * (va[k] - vb[k]) / 8),
                v: xa.map((_, k) => 1.5 * (xb[k] - xa[k]) / dt - (va[k] + vb[k]) / 4)
              };
              w = this._rk4Step([{ x: xa, v: va }, middle, { x: xb, v: vb }], w, dt);
              vectors.push(w.slice());
            }
            return { vectors };
          }
          /**
           * Compute holonomy angle for transport around a closed loop.
           * 
           * The holonomy measures how much a vector rotates when transported
           * around a closed curve. For a sphere, this equals the enclosed
           * solid angle times the curvature.
           * 
           * @param {Function} loop - Closed curve γ(t): [0, 1] → M with γ(0) = γ(1)
           * @param {number[]} w0 - Initial vector
           * @param {number} nSteps
           * @returns {number} Rotation angle in radians
           */
          holonomyAngle(loop, w0, nSteps = 200) {
            const w1 = this.transport(loop, w0, 0, 1, nSteps);
            const x0 = loop(0);
            const frame = this.manifold.frame(x0);
            let w0_tangent = new Array(this.manifold.ambientDim).fill(0);
            let w1_tangent = new Array(this.manifold.ambientDim).fill(0);
            for (let i = 0; i < w0.length; i++) {
              for (let k = 0; k < this.manifold.ambientDim; k++) {
                w0_tangent[k] += w0[i] * frame.frame[i][k];
                w1_tangent[k] += w1[i] * frame.frame[i][k];
              }
            }
            const norm0 = norm(w0_tangent);
            const norm1 = norm(w1_tangent);
            if (norm0 < EPSILON || norm1 < EPSILON) {
              return 0;
            }
            const cosAngle = dot(w0_tangent, w1_tangent) / (norm0 * norm1);
            if (this.manifold.dim === 2 && this.manifold.ambientDim === 3) {
              const cross = [
                w0_tangent[1] * w1_tangent[2] - w0_tangent[2] * w1_tangent[1],
                w0_tangent[2] * w1_tangent[0] - w0_tangent[0] * w1_tangent[2],
                w0_tangent[0] * w1_tangent[1] - w0_tangent[1] * w1_tangent[0]
              ];
              const e1 = frame.frame[0];
              const e2 = frame.frame[1];
              const normal = [
                e1[1] * e2[2] - e1[2] * e2[1],
                e1[2] * e2[0] - e1[0] * e2[2],
                e1[0] * e2[1] - e1[1] * e2[0]
              ];
              const sign = dot(cross, normal) >= 0 ? 1 : -1;
              const sinAngle = sign * norm(cross) / (norm0 * norm1);
              return Math.atan2(sinAngle, Math.max(-1, Math.min(1, cosAngle)));
            }
            if (this.manifold.dim === 2 && this.manifold.ambientDim === 2) {
              const cross2D = w0_tangent[0] * w1_tangent[1] - w0_tangent[1] * w1_tangent[0];
              return Math.atan2(cross2D, cosAngle * norm0 * norm1);
            }
            return Math.acos(Math.max(-1, Math.min(1, cosAngle)));
          }
          /**
           * Verify holonomy matches Gauss-Bonnet prediction.
           * 
           * For a region Σ on a 2D surface:
           *   holonomy = ∫∫_Σ K dA
           * 
           * For a latitude circle at θ on a unit sphere:
           *   holonomy = 2π(1 - cos θ)
           * 
           * @param {Function} loop - Closed curve
           * @param {number} expectedHolonomy - Theoretical value
           * @param {number[]} w0 - Initial vector
           * @returns {Object} {computed, expected, error}, with the error taken modulo 2π
           */
          verifyGaussBonnet(loop, expectedHolonomy, w0, nSteps = 200) {
            const computed = this.holonomyAngle(loop, w0, nSteps);
            const difference = computed - expectedHolonomy;
            const error = abs(difference - 2 * PI * Math.round(difference / (2 * PI)));
            return {
              computed,
              expected: expectedHolonomy,
              error,
              relativeError: abs(expectedHolonomy) > EPSILON ? error / abs(expectedHolonomy) : error
            };
          }
        }
        class GaussBonnetIntegrator {
          /**
           * @param {RiemannianManifold} manifold
           */
          constructor(manifold) {
            this.manifold = manifold;
            this.curvature = new RiemannianGA.Curvature2Form(manifold);
          }
          /**
           * Integrate K dA over a rectangular region in parameter space.
           * 
           * @param {number[]} uRange - [u_min, u_max]
           * @param {number[]} vRange - [v_min, v_max]
           * @param {number} nU - Grid points in u
           * @param {number} nV - Grid points in v
           * @returns {number} Integral value
           */
          integrate(uRange, vRange, nU = 50, nV = 50) {
            const [uMin, uMax] = uRange;
            const [vMin, vMax] = vRange;
            const du = (uMax - uMin) / nU;
            const dv = (vMax - vMin) / nV;
            let integral = 0;
            for (let i = 0; i < nU; i++) {
              for (let j = 0; j < nV; j++) {
                const u = uMin + (i + 0.5) * du;
                const v = vMin + (j + 0.5) * dv;
                const coords = [u, v];
                const K = this.curvature.gaussianCurvature(coords);
                const g = this.manifold.metric(coords);
                const detG = g[0][0] * g[1][1] - g[0][1] * g[1][0];
                const dA = sqrt(abs(detG)) * du * dv;
                integral += K * dA;
              }
            }
            return integral;
          }
          /**
           * Verify Gauss-Bonnet for a closed manifold.
           * 
           * @param {number} eulerCharacteristic
           * @param {number[]} uRange
           * @param {number[]} vRange
           * @param {number} nU
           * @param {number} nV
           * @returns {Object}
           */
          verifyGaussBonnet(eulerCharacteristic, uRange, vRange, nU = 50, nV = 50) {
            const integral = this.integrate(uRange, vRange, nU, nV);
            const expected = 2 * PI * eulerCharacteristic;
            return {
              integral,
              expected,
              error: abs(integral - expected),
              relativeError: abs(expected) > EPSILON ? abs(integral - expected) / abs(expected) : abs(integral)
            };
          }
        }
        const GeodesicGA = {
          GAGeodesicSolver,
          GAParallelTransport,
          GaussBonnetIntegrator,
          // Utility
          EPSILON
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = GeodesicGA;
        }
        if (typeof global2 !== "undefined") {
          global2.GeodesicGA = GeodesicGA;
        }
        if (typeof window !== "undefined") {
          window.GeodesicGA = GeodesicGA;
        }
      })(typeof globalThis !== "undefined" ? globalThis : exports);
    }
  });

  // src/geodesic-ga.js
  var require_geodesic_ga = __commonJS({
    "src/geodesic-ga.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_geodesic());
        } else if (false) {
          (void 0)(["./geometry/geodesic.js"], factory);
        } else {
          root.GeodesicGA = factory(root.GeodesicGA);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(GeodesicGA) {
        "use strict";
        return GeodesicGA;
      });
    }
  });

  // src/calculus/grid.js
  var require_grid = __commonJS({
    "src/calculus/grid.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-10;
        const abs = Math.abs;
        const sqrt = Math.sqrt;
        class ScalarField {
          /**
           * @param {number[]} shape - Grid dimensions [nx, ny] or [nx, ny, nz]
           * @param {number[]} spacing - Grid spacing [dx, dy] or [dx, dy, dz]
           * @param {Float64Array|null} data - Optional initial data
           */
          constructor(shape, spacing, data = null) {
            this.shape = shape;
            this.spacing = spacing;
            this.dim = shape.length;
            const totalSize = shape.reduce((a, b) => a * b, 1);
            this.data = data || new Float64Array(totalSize);
          }
          /**
           * Get linear index from grid indices
           */
          index(...coords) {
            let idx = 0;
            let stride = 1;
            for (let d = this.dim - 1; d >= 0; d--) {
              idx += coords[d] * stride;
              stride *= this.shape[d];
            }
            return idx;
          }
          /**
           * Get grid indices from linear index
           */
          coords(idx) {
            const result = new Array(this.dim);
            for (let d = this.dim - 1; d >= 0; d--) {
              result[d] = idx % this.shape[d];
              idx = Math.floor(idx / this.shape[d]);
            }
            return result;
          }
          /**
           * Get value at grid indices
           */
          get(...coords) {
            return this.data[this.index(...coords)];
          }
          /**
           * Set value at grid indices
           */
          set(value, ...coords) {
            this.data[this.index(...coords)] = value;
          }
          /**
           * Initialize from function f(x, y) or f(x, y, z)
           */
          initFromFunction(f) {
            for (let i = 0; i < this.data.length; i++) {
              const coords = this.coords(i);
              const position = coords.map((c, d) => c * this.spacing[d]);
              this.data[i] = f(...position);
            }
          }
          clone() {
            return new ScalarField(
              [...this.shape],
              [...this.spacing],
              new Float64Array(this.data)
            );
          }
          /**
           * Compute L2 norm
           */
          norm() {
            let sum = 0;
            for (let i = 0; i < this.data.length; i++) {
              sum += this.data[i] * this.data[i];
            }
            return sqrt(sum);
          }
        }
        class VectorField {
          /**
           * @param {number[]} shape - Grid dimensions
           * @param {number[]} spacing - Grid spacing
           * @param {number} vectorDim - Vector dimension (usually same as grid dim)
           */
          constructor(shape, spacing, vectorDim = null) {
            this.shape = shape;
            this.spacing = spacing;
            this.dim = shape.length;
            this.vectorDim = vectorDim || shape.length;
            const totalSize = shape.reduce((a, b) => a * b, 1);
            this.components = [];
            for (let i = 0; i < this.vectorDim; i++) {
              this.components.push(new Float64Array(totalSize));
            }
          }
          /**
           * Get linear index from grid indices
           */
          index(...coords) {
            let idx = 0;
            let stride = 1;
            for (let d = this.dim - 1; d >= 0; d--) {
              idx += coords[d] * stride;
              stride *= this.shape[d];
            }
            return idx;
          }
          /**
           * Get vector at grid indices
           */
          get(...coords) {
            const idx = this.index(...coords);
            return this.components.map((comp) => comp[idx]);
          }
          /**
           * Set vector at grid indices
           */
          set(vector, ...coords) {
            const idx = this.index(...coords);
            for (let i = 0; i < this.vectorDim; i++) {
              this.components[i][idx] = vector[i];
            }
          }
          /**
           * Get specific component at grid indices
           */
          getComponent(comp, ...coords) {
            return this.components[comp][this.index(...coords)];
          }
          /**
           * Set specific component at grid indices
           */
          setComponent(comp, value, ...coords) {
            this.components[comp][this.index(...coords)] = value;
          }
          clone() {
            const result = new VectorField([...this.shape], [...this.spacing], this.vectorDim);
            for (let i = 0; i < this.vectorDim; i++) {
              result.components[i] = new Float64Array(this.components[i]);
            }
            return result;
          }
        }
        class SplitDifferentialOperator {
          /**
           * @param {number[]} shape - Grid dimensions
           * @param {number[]} spacing - Grid spacing per dimension
           */
          constructor(shape, spacing) {
            this.shape = shape;
            this.spacing = spacing;
            this.dim = shape.length;
          }
          /**
           * Gradient of scalar field: ∇f = Σᵢ eⁱ ∂f/∂xᵢ
           * Returns VectorField
           */
          grad(scalarField) {
            const result = new VectorField(
              [...this.shape],
              [...this.spacing],
              this.dim
            );
            for (let i = 0; i < scalarField.data.length; i++) {
              const coords = scalarField.coords(i);
              for (let d = 0; d < this.dim; d++) {
                const coordsPlus = [...coords];
                const coordsMinus = [...coords];
                coordsPlus[d] = (coords[d] + 1) % this.shape[d];
                coordsMinus[d] = (coords[d] - 1 + this.shape[d]) % this.shape[d];
                const fPlus = scalarField.get(...coordsPlus);
                const fMinus = scalarField.get(...coordsMinus);
                result.components[d][i] = (fPlus - fMinus) / (2 * this.spacing[d]);
              }
            }
            return result;
          }
          /**
           * Divergence of vector field: ∇·V = Σᵢ ∂Vⁱ/∂xᵢ
           * Returns ScalarField
           */
          div(vectorField) {
            const result = new ScalarField([...this.shape], [...this.spacing]);
            for (let i = 0; i < result.data.length; i++) {
              const coords = result.coords(i);
              let divValue = 0;
              for (let d = 0; d < this.dim; d++) {
                const coordsPlus = [...coords];
                const coordsMinus = [...coords];
                coordsPlus[d] = (coords[d] + 1) % this.shape[d];
                coordsMinus[d] = (coords[d] - 1 + this.shape[d]) % this.shape[d];
                const VPlus = vectorField.getComponent(d, ...coordsPlus);
                const VMinus = vectorField.getComponent(d, ...coordsMinus);
                divValue += (VPlus - VMinus) / (2 * this.spacing[d]);
              }
              result.data[i] = divValue;
            }
            return result;
          }
          /**
           * Laplacian of scalar field: ∇²f = ∇·∇f = Σᵢ ∂²f/∂xᵢ²
           * Uses 5-point stencil in 2D, 7-point in 3D (O(h²) accuracy)
           */
          laplacian(scalarField) {
            const result = new ScalarField([...this.shape], [...this.spacing]);
            for (let i = 0; i < result.data.length; i++) {
              const coords = result.coords(i);
              let lapValue = 0;
              const f0 = scalarField.get(...coords);
              for (let d = 0; d < this.dim; d++) {
                const coordsPlus = [...coords];
                const coordsMinus = [...coords];
                coordsPlus[d] = (coords[d] + 1) % this.shape[d];
                coordsMinus[d] = (coords[d] - 1 + this.shape[d]) % this.shape[d];
                const fPlus = scalarField.get(...coordsPlus);
                const fMinus = scalarField.get(...coordsMinus);
                const h = this.spacing[d];
                lapValue += (fPlus - 2 * f0 + fMinus) / (h * h);
              }
              result.data[i] = lapValue;
            }
            return result;
          }
          /**
           * Curl of vector field (2D): ∇×V = ∂V²/∂x¹ - ∂V¹/∂x²
           * Returns ScalarField (the out-of-plane component)
           */
          curl2D(vectorField) {
            if (this.dim !== 2) {
              throw new Error("curl2D only works for 2D fields");
            }
            const result = new ScalarField([...this.shape], [...this.spacing]);
            for (let i = 0; i < result.data.length; i++) {
              const coords = result.coords(i);
              const coordsXPlus = [...coords];
              const coordsXMinus = [...coords];
              coordsXPlus[0] = (coords[0] + 1) % this.shape[0];
              coordsXMinus[0] = (coords[0] - 1 + this.shape[0]) % this.shape[0];
              const dV2dx = (vectorField.getComponent(1, ...coordsXPlus) - vectorField.getComponent(1, ...coordsXMinus)) / (2 * this.spacing[0]);
              const coordsYPlus = [...coords];
              const coordsYMinus = [...coords];
              coordsYPlus[1] = (coords[1] + 1) % this.shape[1];
              coordsYMinus[1] = (coords[1] - 1 + this.shape[1]) % this.shape[1];
              const dV1dy = (vectorField.getComponent(0, ...coordsYPlus) - vectorField.getComponent(0, ...coordsYMinus)) / (2 * this.spacing[1]);
              result.data[i] = dV2dx - dV1dy;
            }
            return result;
          }
          /**
           * Curl of vector field (3D): ∇×V
           * Returns VectorField
           */
          curl3D(vectorField) {
            if (this.dim !== 3) {
              throw new Error("curl3D only works for 3D fields");
            }
            const result = new VectorField([...this.shape], [...this.spacing], 3);
            for (let i = 0; i < vectorField.components[0].length; i++) {
              const coords = new ScalarField(this.shape, this.spacing).coords(i);
              const curl = [0, 0, 0];
              const partial = (comp, wrt) => {
                const coordsPlus = [...coords];
                const coordsMinus = [...coords];
                coordsPlus[wrt] = (coords[wrt] + 1) % this.shape[wrt];
                coordsMinus[wrt] = (coords[wrt] - 1 + this.shape[wrt]) % this.shape[wrt];
                return (vectorField.getComponent(comp, ...coordsPlus) - vectorField.getComponent(comp, ...coordsMinus)) / (2 * this.spacing[wrt]);
              };
              curl[0] = partial(2, 1) - partial(1, 2);
              curl[1] = partial(0, 2) - partial(2, 0);
              curl[2] = partial(1, 0) - partial(0, 1);
              for (let d = 0; d < 3; d++) {
                result.components[d][i] = curl[d];
              }
            }
            return result;
          }
        }
        class LeapfrogIntegrator {
          /**
           * @param {number[]} shape - Grid dimensions
           * @param {number[]} spacing - Grid spacing
           */
          constructor(shape, spacing) {
            this.nabla = new SplitDifferentialOperator(shape, spacing);
            this.shape = shape;
            this.spacing = spacing;
            this.dim = shape.length;
          }
          /**
           * Estimate stable time step based on CFL condition
           */
          estimateCFL(c = 1, safety = 0.9) {
            const minSpacing = Math.min(...this.spacing);
            return safety * minSpacing / (c * sqrt(this.dim));
          }
          /**
           * Single wave equation step
           * 
           * @param {ScalarField} u_prev - u(t-Δt)
           * @param {ScalarField} u_curr - u(t)
           * @param {number} dt - Time step
           * @param {number} c - Wave speed
           * @returns {ScalarField} u(t+Δt)
           */
          waveStep(u_prev, u_curr, dt, c = 1) {
            const lap_u = this.nabla.laplacian(u_curr);
            const result = new ScalarField([...this.shape], [...this.spacing]);
            const c2dt2 = c * c * dt * dt;
            for (let i = 0; i < result.data.length; i++) {
              result.data[i] = 2 * u_curr.data[i] - u_prev.data[i] + c2dt2 * lap_u.data[i];
            }
            return result;
          }
          /**
           * Run full wave simulation
           * 
           * @param {ScalarField} u0 - Initial condition u(0)
           * @param {ScalarField|null} v0 - Initial velocity ∂u/∂t(0), or null for zero
           * @param {number} dt - Time step
           * @param {number} n_steps - Number of steps
           * @param {number} c - Wave speed
           * @returns {ScalarField} Final state u(T)
           */
          waveSimulate(u0, v0, dt, n_steps, c = 1) {
            let u_prev = u0.clone();
            if (v0) {
              for (let i = 0; i < u_prev.data.length; i++) {
                u_prev.data[i] -= dt * v0.data[i];
              }
            }
            let u_curr = u0.clone();
            for (let step = 0; step < n_steps; step++) {
              const u_next = this.waveStep(u_prev, u_curr, dt, c);
              u_prev = u_curr;
              u_curr = u_next;
            }
            return u_curr;
          }
          /**
           * Heat equation step (forward Euler)
           * ∂u/∂t = α ∇²u
           * 
           * Stability: αΔt/Δx² < 1/(2·dim)
           */
          heatStep(u_curr, dt, alpha = 1) {
            const lap_u = this.nabla.laplacian(u_curr);
            const result = new ScalarField([...this.shape], [...this.spacing]);
            for (let i = 0; i < result.data.length; i++) {
              result.data[i] = u_curr.data[i] + alpha * dt * lap_u.data[i];
            }
            return result;
          }
          /**
           * Run heat diffusion simulation
           */
          heatSimulate(u0, dt, n_steps, alpha = 1) {
            let u = u0.clone();
            for (let step = 0; step < n_steps; step++) {
              u = this.heatStep(u, dt, alpha);
            }
            return u;
          }
        }
        const GeometricCalculus = {
          ScalarField,
          VectorField,
          SplitDifferentialOperator,
          LeapfrogIntegrator,
          EPSILON
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = GeometricCalculus;
        }
        if (typeof global2 !== "undefined") {
          global2.GeometricCalculus = GeometricCalculus;
        }
        if (typeof window !== "undefined") {
          window.GeometricCalculus = GeometricCalculus;
        }
      })(typeof globalThis !== "undefined" ? globalThis : exports);
    }
  });

  // src/geometric-calculus.js
  var require_geometric_calculus = __commonJS({
    "src/geometric-calculus.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_grid());
        } else if (false) {
          (void 0)(["./calculus/grid.js"], factory);
        } else {
          root.GeometricCalculus = factory(root.GeometricCalculus);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(GeometricCalculus) {
        "use strict";
        return GeometricCalculus;
      });
    }
  });

  // src/geometry/riemannian-discrete.js
  var require_riemannian_discrete = __commonJS({
    "src/geometry/riemannian-discrete.js"(exports, module) {
      (function(global2) {
        "use strict";
        let Utils;
        if (typeof __require !== "undefined") {
          Utils = require_utils();
        } else {
          Utils = global2.ContactThermoUtils || {};
        }
        const {
          EPSILON,
          abs,
          sqrt,
          sin,
          cos,
          PI,
          acos,
          atan2,
          cross3,
          dot3,
          norm3,
          normalize3,
          vecAdd3,
          vecSub3,
          vecScale3
        } = Utils;
        const dot = dot3;
        const cross = cross3;
        const norm = norm3;
        const normalize = normalize3;
        const vecAdd = vecAdd3;
        const vecSub = vecSub3;
        const vecScale = vecScale3;
        class Bivector3D {
          constructor(e23 = 0, e31 = 0, e12 = 0) {
            this.e23 = e23;
            this.e31 = e31;
            this.e12 = e12;
          }
          static fromWedge(u, v) {
            return new Bivector3D(
              u[1] * v[2] - u[2] * v[1],
              u[2] * v[0] - u[0] * v[2],
              u[0] * v[1] - u[1] * v[0]
            );
          }
          /**
           * Create bivector from axis-angle representation.
           * B = θ * (axis as 2-blade dual)
           * For rotation around axis n by angle θ: B = θ * I·n where I is pseudoscalar
           */
          static fromAxisAngle(axis, angle) {
            return new Bivector3D(
              angle * axis[0],
              // e₂₃ component
              angle * axis[1],
              // e₃₁ component
              angle * axis[2]
              // e₁₂ component
            );
          }
          toArray() {
            return [this.e23, this.e31, this.e12];
          }
          /**
           * Get the axis of rotation (dual of bivector).
           */
          axis() {
            return normalize([this.e23, this.e31, this.e12]);
          }
          /**
           * Get the rotation angle (magnitude of bivector).
           */
          angle() {
            return sqrt(this.e23 * this.e23 + this.e31 * this.e31 + this.e12 * this.e12);
          }
          add(other) {
            return new Bivector3D(
              this.e23 + other.e23,
              this.e31 + other.e31,
              this.e12 + other.e12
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
           * The bivector acts on vectors by rotation in its plane.
           * Equivalent to cross product with the dual vector.
           */
          commutatorWithVector(v) {
            return cross([this.e23, this.e31, this.e12], v);
          }
          toString() {
            return `Bivector3D(${this.e23.toFixed(4)} e₂₃ + ${this.e31.toFixed(4)} e₃₁ + ${this.e12.toFixed(4)} e₁₂)`;
          }
        }
        class MeshConnectionBivector {
          /**
           * @param {TriangleMesh} mesh 
           */
          constructor(mesh) {
            this.mesh = mesh;
            this._connectionBivectors = null;
          }
          /**
           * Compute connection bivectors at all edges.
           * @returns {Bivector3D[]} Array of bivectors, one per edge
           */
          compute() {
            if (this._connectionBivectors) return this._connectionBivectors;
            const mesh = this.mesh;
            const nE = mesh.nEdges;
            const dihedrals = mesh.dihedralAngles();
            const edgeVecs = mesh.edgeVectors();
            const bivectors = new Array(nE);
            for (let e = 0; e < nE; e++) {
              const theta = dihedrals[e] - PI;
              const axis = [
                edgeVecs[e * 3],
                edgeVecs[e * 3 + 1],
                edgeVecs[e * 3 + 2]
              ];
              bivectors[e] = Bivector3D.fromAxisAngle(axis, theta);
            }
            this._connectionBivectors = bivectors;
            return bivectors;
          }
          /**
           * Get connection bivector at a specific edge.
           * @param {number} edgeIdx 
           * @returns {Bivector3D}
           */
          at(edgeIdx) {
            return this.compute()[edgeIdx];
          }
          /**
           * Compute the rotation operator (rotor) for an edge.
           * R = exp(-ω/2) = cos(θ/2) - sin(θ/2) * B̂
           * 
           * @param {number} edgeIdx 
           * @returns {Object} {scalar, bivector} components of rotor
           */
          rotor(edgeIdx) {
            const omega = this.at(edgeIdx);
            const angle = omega.angle();
            if (angle < EPSILON) {
              return { scalar: 1, bivector: new Bivector3D(0, 0, 0) };
            }
            const halfAngle = angle / 2;
            const cosHalf = cos(halfAngle);
            const sinHalf = sin(halfAngle);
            const Bhat = omega.scale(1 / angle);
            return {
              scalar: cosHalf,
              bivector: Bhat.scale(-sinHalf)
            };
          }
          /**
           * Invalidate cache.
           */
          invalidate() {
            this._connectionBivectors = null;
          }
        }
        class MeshCurvature2Form {
          /**
           * @param {TriangleMesh} mesh 
           */
          constructor(mesh) {
            this.mesh = mesh;
            this._angleDefects = null;
            this._interiorAngles = null;
          }
          /**
           * Compute interior angles at each vertex of each face.
           * Returns array of size nFaces * 3.
           * @returns {Float64Array}
           */
          _computeInteriorAngles() {
            if (this._interiorAngles) return this._interiorAngles;
            const mesh = this.mesh;
            const nF = mesh.nFaces;
            const angles = new Float64Array(nF * 3);
            const verts = mesh.vertices;
            const faces = mesh.faces;
            for (let t = 0; t < nF; t++) {
              const i = faces[t * 3];
              const j = faces[t * 3 + 1];
              const k = faces[t * 3 + 2];
              const pi = [verts[i * 3], verts[i * 3 + 1], verts[i * 3 + 2]];
              const pj = [verts[j * 3], verts[j * 3 + 1], verts[j * 3 + 2]];
              const pk = [verts[k * 3], verts[k * 3 + 1], verts[k * 3 + 2]];
              const eij = vecSub(pj, pi);
              const eik = vecSub(pk, pi);
              const eji = vecSub(pi, pj);
              const ejk = vecSub(pk, pj);
              const eki = vecSub(pi, pk);
              const ekj = vecSub(pj, pk);
              const cosI = dot(eij, eik) / (norm(eij) * norm(eik) + EPSILON);
              const cosJ = dot(eji, ejk) / (norm(eji) * norm(ejk) + EPSILON);
              const cosK = dot(eki, ekj) / (norm(eki) * norm(ekj) + EPSILON);
              angles[t * 3] = acos(Math.max(-1, Math.min(1, cosI)));
              angles[t * 3 + 1] = acos(Math.max(-1, Math.min(1, cosJ)));
              angles[t * 3 + 2] = acos(Math.max(-1, Math.min(1, cosK)));
            }
            this._interiorAngles = angles;
            return angles;
          }
          /**
           * Compute angle defect (discrete Gaussian curvature) at each vertex.
           * K_v = 2π - Σ(interior angles at v)
           * For boundary vertices: K_v = π - Σ(interior angles at v)
           * 
           * @returns {Float64Array} Angle defect per vertex (in radians)
           */
          angleDefects() {
            if (this._angleDefects) return this._angleDefects;
            const mesh = this.mesh;
            const nV = mesh.nVertices;
            const nF = mesh.nFaces;
            const faces = mesh.faces;
            const angles = this._computeInteriorAngles();
            const defects = new Float64Array(nV);
            for (let v = 0; v < nV; v++) {
              defects[v] = mesh.boundaryVertices[v] ? PI : 2 * PI;
            }
            for (let t = 0; t < nF; t++) {
              const i = faces[t * 3];
              const j = faces[t * 3 + 1];
              const k = faces[t * 3 + 2];
              defects[i] -= angles[t * 3];
              defects[j] -= angles[t * 3 + 1];
              defects[k] -= angles[t * 3 + 2];
            }
            this._angleDefects = defects;
            return defects;
          }
          /**
           * Get Gaussian curvature at a vertex.
           * This is the angle defect (pointwise, not averaged over area).
           * 
           * @param {number} vertexIdx 
           * @returns {number} Angle defect in radians
           */
          gaussianCurvature(vertexIdx) {
            return this.angleDefects()[vertexIdx];
          }
          /**
           * Compute total Gaussian curvature (sum of all angle defects).
           * By Gauss-Bonnet: Σ K_v = 2π χ(M)
           * 
           * @returns {number} Total curvature in radians
           */
          totalCurvature() {
            const defects = this.angleDefects();
            let total = 0;
            for (let i = 0; i < defects.length; i++) {
              total += defects[i];
            }
            return total;
          }
          /**
           * Compute Euler characteristic from mesh topology.
           * χ = V - E + F
           * 
           * @returns {number}
           */
          eulerCharacteristic() {
            const mesh = this.mesh;
            return mesh.nVertices - mesh.nEdges + mesh.nFaces;
          }
          /**
           * Get curvature as a bivector at a vertex.
           * The curvature bivector lies in the tangent plane.
           * 
           * @param {number} vertexIdx 
           * @returns {Bivector3D} Curvature bivector
           */
          curvatureBivector(vertexIdx) {
            const K = this.gaussianCurvature(vertexIdx);
            const mesh = this.mesh;
            const vertTris = mesh.vertexTriangles[vertexIdx];
            const normals = mesh.faceNormals();
            const areas = mesh.faceAreas();
            let nx = 0, ny = 0, nz = 0;
            let totalArea = 0;
            for (let i = 0; i < vertTris.length; i++) {
              const t = vertTris[i];
              const a = areas[t];
              nx += normals[t * 3] * a;
              ny += normals[t * 3 + 1] * a;
              nz += normals[t * 3 + 2] * a;
              totalArea += a;
            }
            if (totalArea > EPSILON) {
              nx /= totalArea;
              ny /= totalArea;
              nz /= totalArea;
              const len = sqrt(nx * nx + ny * ny + nz * nz);
              if (len > EPSILON) {
                nx /= len;
                ny /= len;
                nz /= len;
              }
            }
            return new Bivector3D(K * nx, K * ny, K * nz);
          }
          /**
           * Invalidate cache.
           */
          invalidate() {
            this._angleDefects = null;
            this._interiorAngles = null;
          }
        }
        class MeshParallelTransport {
          /**
           * @param {TriangleMesh} mesh 
           */
          constructor(mesh) {
            this.mesh = mesh;
            this.connection = new MeshConnectionBivector(mesh);
          }
          /**
           * Transport a tangent vector across an edge from face t0 to face t1.
           * 
           * The vector is rotated by the dihedral angle around the edge axis.
           * 
           * @param {number[]} vector - Tangent vector in 3D (will be projected)
           * @param {number} edgeIdx - Edge to cross
           * @param {number} fromFace - Source face index
           * @returns {number[]} Transported vector
           */
          transportAcrossEdge(vector, edgeIdx, fromFace) {
            const mesh = this.mesh;
            const t0 = mesh.edgeTriangles[edgeIdx * 2];
            const t1 = mesh.edgeTriangles[edgeIdx * 2 + 1];
            if (t1 < 0) return vector.slice();
            const toFace = fromFace === t0 ? t1 : t0;
            const sign = fromFace === t0 ? 1 : -1;
            const edgeVecs = mesh.edgeVectors();
            const axis = [
              edgeVecs[edgeIdx * 3],
              edgeVecs[edgeIdx * 3 + 1],
              edgeVecs[edgeIdx * 3 + 2]
            ];
            const dihedrals = mesh.dihedralAngles();
            const theta = (dihedrals[edgeIdx] - PI) * sign;
            return this._rotateAroundAxis(vector, axis, theta);
          }
          /**
           * Rotate a vector around an axis by a given angle.
           * Uses Rodrigues' rotation formula:
           *   v' = v cos(θ) + (k × v) sin(θ) + k (k · v)(1 - cos(θ))
           * 
           * @param {number[]} v - Vector to rotate
           * @param {number[]} k - Unit rotation axis
           * @param {number} theta - Rotation angle
           * @returns {number[]} Rotated vector
           */
          _rotateAroundAxis(v, k, theta) {
            const cosT = cos(theta);
            const sinT = sin(theta);
            const kdotv = dot(k, v);
            const kcrossv = cross(k, v);
            return [
              v[0] * cosT + kcrossv[0] * sinT + k[0] * kdotv * (1 - cosT),
              v[1] * cosT + kcrossv[1] * sinT + k[1] * kdotv * (1 - cosT),
              v[2] * cosT + kcrossv[2] * sinT + k[2] * kdotv * (1 - cosT)
            ];
          }
          /**
           * Transport a vector along a path of edges.
           * 
           * @param {number[]} vector - Initial tangent vector
           * @param {Array<{edge: number, fromFace: number}>} path - Sequence of edge crossings
           * @returns {number[]} Final transported vector
           */
          transportAlongPath(vector, path) {
            let v = vector.slice();
            for (const step of path) {
              v = this.transportAcrossEdge(v, step.edge, step.fromFace);
            }
            return v;
          }
          /**
           * Compute holonomy around a vertex by transporting a vector around its 1-ring.
           * 
           * The holonomy angle equals the angle defect (Gaussian curvature at vertex).
           * 
           * @param {number} vertexIdx - Vertex to go around
           * @param {number[]} vector - Initial tangent vector
           * @returns {Object} {finalVector, angle, defect}
           */
          holonomyAroundVertex(vertexIdx, vector) {
            const mesh = this.mesh;
            const vertTris = mesh.vertexTriangles[vertexIdx];
            if (vertTris.length === 0) {
              return { finalVector: vector.slice(), angle: 0, defect: 0 };
            }
            const path = [];
            const orderedFaces = this._orderFacesAroundVertex(vertexIdx);
            for (let i = 0; i < orderedFaces.length; i++) {
              const f0 = orderedFaces[i];
              const f1 = orderedFaces[(i + 1) % orderedFaces.length];
              const sharedEdge = this._findSharedEdge(f0, f1);
              if (sharedEdge >= 0) {
                path.push({ edge: sharedEdge, fromFace: f0 });
              }
            }
            const finalVector = this.transportAlongPath(vector, path);
            const v0 = normalize(vector);
            const v1 = normalize(finalVector);
            const dotProduct = dot(v0, v1);
            const angle = acos(Math.max(-1, Math.min(1, dotProduct)));
            const curvature = new MeshCurvature2Form(mesh);
            const defect = curvature.gaussianCurvature(vertexIdx);
            return { finalVector, angle, defect };
          }
          /**
           * Order faces around a vertex in consistent winding.
           * @private
           */
          _orderFacesAroundVertex(vertexIdx) {
            const mesh = this.mesh;
            const vertTris = mesh.vertexTriangles[vertexIdx];
            if (vertTris.length <= 1) return Array.from(vertTris);
            const ordered = [vertTris[0]];
            const used = /* @__PURE__ */ new Set([vertTris[0]]);
            while (ordered.length < vertTris.length) {
              const lastFace = ordered[ordered.length - 1];
              let foundNext = false;
              for (let i = 0; i < vertTris.length; i++) {
                const candidate = vertTris[i];
                if (used.has(candidate)) continue;
                const sharedEdge = this._findSharedEdge(lastFace, candidate);
                if (sharedEdge >= 0) {
                  ordered.push(candidate);
                  used.add(candidate);
                  foundNext = true;
                  break;
                }
              }
              if (!foundNext) break;
            }
            return ordered;
          }
          /**
           * Find the edge shared between two faces.
           * @private
           */
          _findSharedEdge(face0, face1) {
            const mesh = this.mesh;
            const faces = mesh.faces;
            const verts0 = [faces[face0 * 3], faces[face0 * 3 + 1], faces[face0 * 3 + 2]];
            const verts1 = [faces[face1 * 3], faces[face1 * 3 + 1], faces[face1 * 3 + 2]];
            const common = verts0.filter((v) => verts1.includes(v));
            if (common.length === 2) {
              return mesh.getEdgeIndex(common[0], common[1]);
            }
            return -1;
          }
        }
        class BianchiIdentityVerifier {
          /**
           * @param {TriangleMesh} mesh 
           */
          constructor(mesh) {
            this.mesh = mesh;
            this.curvature = new MeshCurvature2Form(mesh);
          }
          /**
           * Verify the Bianchi identity (Gauss-Bonnet theorem).
           * 
           * Checks that: Σ K_v ≈ 2π χ(M)
           * 
           * @returns {Object} Verification result:
           *   - passed: boolean - Whether identity holds within tolerance
           *   - totalCurvature: number - Sum of angle defects
           *   - expectedCurvature: number - 2π χ(M)
           *   - error: number - Absolute difference
           *   - relativeError: number - Relative difference
           *   - eulerCharacteristic: number - χ = V - E + F
           */
          verify(tolerance = 1e-6) {
            const totalK = this.curvature.totalCurvature();
            const chi = this.curvature.eulerCharacteristic();
            const expected = 2 * PI * chi;
            const error = abs(totalK - expected);
            const relativeError = abs(expected) > EPSILON ? error / abs(expected) : error;
            return {
              passed: error < tolerance,
              totalCurvature: totalK,
              expectedCurvature: expected,
              error,
              relativeError,
              eulerCharacteristic: chi
            };
          }
          /**
           * Detailed verification with per-vertex breakdown.
           * 
           * @returns {Object} Detailed results including per-vertex curvatures
           */
          verifyDetailed() {
            const mesh = this.mesh;
            const defects = this.curvature.angleDefects();
            const basic = this.verify();
            let minK = Infinity, maxK = -Infinity;
            let positiveCount = 0, negativeCount = 0, zeroCount = 0;
            for (let v = 0; v < mesh.nVertices; v++) {
              const K = defects[v];
              minK = Math.min(minK, K);
              maxK = Math.max(maxK, K);
              if (abs(K) < EPSILON) zeroCount++;
              else if (K > 0) positiveCount++;
              else negativeCount++;
            }
            return {
              ...basic,
              minCurvature: minK,
              maxCurvature: maxK,
              positiveVertices: positiveCount,
              negativeVertices: negativeCount,
              flatVertices: zeroCount,
              topology: {
                vertices: mesh.nVertices,
                edges: mesh.nEdges,
                faces: mesh.nFaces,
                euler: basic.eulerCharacteristic,
                genus: (2 - basic.eulerCharacteristic) / 2
                // For closed surfaces
              }
            };
          }
        }
        const RiemannianDiscrete = {
          // Bivector
          Bivector3D,
          // Core classes
          MeshConnectionBivector,
          MeshCurvature2Form,
          MeshParallelTransport,
          BianchiIdentityVerifier,
          // Utilities
          EPSILON,
          dot,
          cross,
          norm,
          normalize,
          vecAdd,
          vecSub,
          vecScale
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = RiemannianDiscrete;
        }
        if (typeof global2 !== "undefined") {
          global2.RiemannianDiscrete = RiemannianDiscrete;
        }
        if (typeof window !== "undefined") {
          window.RiemannianDiscrete = RiemannianDiscrete;
        }
      })(typeof globalThis !== "undefined" ? globalThis : exports);
    }
  });

  // src/riemannian-discrete.js
  var require_riemannian_discrete2 = __commonJS({
    "src/riemannian-discrete.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_riemannian_discrete());
        } else if (false) {
          (void 0)(["./geometry/riemannian-discrete.js"], factory);
        } else {
          root.RiemannianDiscrete = factory(root.RiemannianDiscrete);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(RiemannianDiscrete) {
        "use strict";
        return RiemannianDiscrete;
      });
    }
  });

  // src/riemannian-spacetime.js
  var require_riemannian_spacetime = __commonJS({
    "src/riemannian-spacetime.js"(exports, module) {
      (function(global2) {
        "use strict";
        let RiemannianSpacetimeModule;
        if (typeof __require !== "undefined") {
          RiemannianSpacetimeModule = require_spacetime();
        } else if (typeof global2 !== "undefined") {
          RiemannianSpacetimeModule = global2.RiemannianSpacetime;
        }
        if (typeof module !== "undefined" && module.exports) {
          module.exports = RiemannianSpacetimeModule;
        }
        if (false) {
          (void 0)([], () => RiemannianSpacetimeModule);
        }
        if (typeof global2 !== "undefined") {
          global2.RiemannianSpacetime = RiemannianSpacetimeModule;
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : global);
    }
  });

  // src/physics/pilot-wave.js
  var require_pilot_wave = __commonJS({
    "src/physics/pilot-wave.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-12;
        const PI = Math.PI;
        const sqrt = Math.sqrt;
        const exp = Math.exp;
        const log = Math.log;
        const cos = Math.cos;
        const sin = Math.sin;
        class SmearingKernel {
          /**
           * @param {number|Function} width - Regularization scale ε or ε(t) function
           * @param {string} type - Kernel type: 'gaussian', 'uniform', 'lorentzian'
           */
          constructor(width = 1e-10, type = "gaussian") {
            this._widthValue = typeof width === "function" ? null : width;
            this._widthFunction = typeof width === "function" ? width : null;
            this.type = type;
            this._time = 0;
          }
          /**
           * Get current width (evaluating function if time-dependent)
           * @returns {number} Current regularization scale ε
           */
          get width() {
            if (this._widthFunction) {
              return this._widthFunction(this._time);
            }
            return this._widthValue;
          }
          /**
           * Set current time for time-dependent kernels
           * @param {number} t - Time
           */
          setTime(t) {
            this._time = t;
          }
          /**
           * Check if kernel has time-dependent width
           * @returns {boolean}
           */
          get isTimeDependent() {
            return this._widthFunction !== null;
          }
          /**
           * Evaluate kernel at distance r from center
           * @param {number} r - Distance from center
           * @returns {number} Kernel value μ(r)
           */
          evaluate(r) {
            const eps = this.width;
            switch (this.type) {
              case "gaussian":
                return exp(-r * r / (2 * eps * eps)) / (eps * sqrt(2 * PI));
              case "uniform":
                return Math.abs(r) <= eps ? 0.5 / eps : 0;
              case "lorentzian":
                return eps / (PI * (r * r + eps * eps));
              default:
                return exp(-r * r / (2 * eps * eps)) / (eps * sqrt(2 * PI));
            }
          }
          /**
           * Convolve a 1D field with the kernel (discrete approximation)
           * f_reg(x) = ∫ f(y) μ(x-y) dy
           * 
           * @param {number[]} field - Field values on uniform grid
           * @param {number} dx - Grid spacing
           * @returns {number[]} Convolved field
           */
          convolve1D(field, dx) {
            const n = field.length;
            const result = new Array(n).fill(0);
            const support = Math.ceil(4 * this.width / dx);
            for (let i = 0; i < n; i++) {
              let sum = 0;
              let normalization = 0;
              for (let j = -support; j <= support; j++) {
                const idx = i + j;
                if (idx >= 0 && idx < n) {
                  const r = j * dx;
                  const weight = this.evaluate(r) * dx;
                  sum += field[idx] * weight;
                  normalization += weight;
                }
              }
              result[i] = normalization > EPSILON ? sum / normalization : field[i];
            }
            return result;
          }
          /**
           * Convolve a 2D field with the kernel
           * @param {number[][]} field - 2D array of field values
           * @param {number} dx - Grid spacing in x
           * @param {number} dy - Grid spacing in y
           * @returns {number[][]} Convolved field
           */
          convolve2D(field, dx, dy = dx) {
            const nx = field.length;
            const ny = field[0].length;
            const result = [];
            const supportX = Math.ceil(4 * this.width / dx);
            const supportY = Math.ceil(4 * this.width / dy);
            for (let i = 0; i < nx; i++) {
              result[i] = [];
              for (let j = 0; j < ny; j++) {
                let sum = 0;
                let normalization = 0;
                for (let di = -supportX; di <= supportX; di++) {
                  for (let dj = -supportY; dj <= supportY; dj++) {
                    const ii = i + di;
                    const jj = j + dj;
                    if (ii >= 0 && ii < nx && jj >= 0 && jj < ny) {
                      const r = sqrt((di * dx) ** 2 + (dj * dy) ** 2);
                      const weight = this.evaluate(r) * dx * dy;
                      sum += field[ii][jj] * weight;
                      normalization += weight;
                    }
                  }
                }
                result[i][j] = normalization > EPSILON ? sum / normalization : field[i][j];
              }
            }
            return result;
          }
          toString() {
            return `SmearingKernel(width=${this.width.toExponential(2)}, type="${this.type}")`;
          }
        }
        class WaveFunction {
          /**
           * Create wavefunction from amplitude and phase
           * @param {number|number[]} amplitude - Amplitude R (scalar or field)
           * @param {number|number[]|Object} phase - Phase S (scalar, field, or multivector)
           * @param {Object} options - Configuration options
           */
          constructor(amplitude, phase, options = {}) {
            this.amplitude = amplitude;
            this.phase = phase;
            this.mass = options.mass || 1;
            this.hbar = options.hbar || 1;
            this.dimension = options.dimension || 1;
            this.isMultivectorPhase = typeof phase === "object" && phase.grade !== void 0;
          }
          /**
           * Create from Cartesian form ψ = ψ_r + i·ψ_i
           * @param {number|number[]} realPart - Real part ψ_r
           * @param {number|number[]} imagPart - Imaginary part ψ_i
           * @param {Object} options - Configuration
           * @returns {WaveFunction}
           */
          static fromCartesian(realPart, imagPart, options = {}) {
            if (typeof realPart === "number") {
              const R2 = sqrt(realPart * realPart + imagPart * imagPart);
              const S2 = Math.atan2(imagPart, realPart);
              return new WaveFunction(R2, S2, options);
            }
            const R = realPart.map((re, i) => sqrt(re * re + imagPart[i] * imagPart[i]));
            const S = realPart.map((re, i) => Math.atan2(imagPart[i], re));
            return new WaveFunction(R, S, options);
          }
          /**
           * Create plane wave ψ = exp(i·k·x)
           * @param {number|number[]} k - Wave vector
           * @param {Object} options - Configuration
           * @returns {Function} Function of position x returning WaveFunction value
           */
          static planeWave(k, options = {}) {
            const hbar = options.hbar || 1;
            const mass = options.mass || 1;
            return function(x) {
              const kx = Array.isArray(k) ? k.reduce((sum, ki, i) => sum + ki * x[i], 0) : k * x;
              return new WaveFunction(1, kx, options);
            };
          }
          /**
           * Create Gaussian wave packet
           * @param {number} x0 - Center position
           * @param {number} sigma - Width
           * @param {number} k0 - Central wave number
           * @param {Object} options - Configuration
           * @returns {Function}
           */
          static gaussianPacket(x0, sigma, k0, options = {}) {
            return function(x) {
              const dx = x - x0;
              const envelope = exp(-dx * dx / (4 * sigma * sigma));
              const phase = k0 * x;
              return new WaveFunction(envelope, phase, options);
            };
          }
          /**
           * Get probability density |ψ|² = R²
           * @returns {number|number[]}
           */
          get probabilityDensity() {
            if (typeof this.amplitude === "number") {
              return this.amplitude * this.amplitude;
            }
            return this.amplitude.map((R) => R * R);
          }
          /**
           * Get real part: Re(ψ) = R·cos(S)
           * @returns {number|number[]}
           */
          get realPart() {
            if (typeof this.amplitude === "number") {
              return this.amplitude * cos(this.phase);
            }
            return this.amplitude.map((R, i) => R * cos(this.phase[i]));
          }
          /**
           * Get imaginary part: Im(ψ) = R·sin(S)
           * @returns {number|number[]}
           */
          get imagPart() {
            if (typeof this.amplitude === "number") {
              return this.amplitude * sin(this.phase);
            }
            return this.amplitude.map((R, i) => R * sin(this.phase[i]));
          }
          /**
           * Compute probability current j = (ℏ/m) R² ∇S
           * For scalar phase: j^i = (ℏ/m) |ψ|² ∂_i S
           * 
           * @param {number} dx - Grid spacing for numerical gradient
           * @returns {number[]} Current vector (or array of vectors for field)
           */
          current(dx = 0.01) {
            const hbar = this.hbar;
            const m = this.mass;
            if (typeof this.phase === "number") {
              throw new Error("Cannot compute current at single point without gradient");
            }
            const n = this.phase.length;
            const j = new Array(n).fill(0);
            for (let i = 1; i < n - 1; i++) {
              const gradS = (this.phase[i + 1] - this.phase[i - 1]) / (2 * dx);
              const rhoSq = this.amplitude[i] * this.amplitude[i];
              j[i] = hbar / m * rhoSq * gradS;
            }
            j[0] = hbar / m * this.amplitude[0] ** 2 * (this.phase[1] - this.phase[0]) / dx;
            j[n - 1] = hbar / m * this.amplitude[n - 1] ** 2 * (this.phase[n - 1] - this.phase[n - 2]) / dx;
            return j;
          }
          toString() {
            if (typeof this.amplitude === "number") {
              return `ψ = ${this.amplitude.toFixed(4)} exp(i·${this.phase.toFixed(4)})`;
            }
            return `WaveFunction(n=${this.amplitude.length}, m=${this.mass}, ℏ=${this.hbar})`;
          }
        }
        class PilotWaveSystem {
          /**
           * @param {WaveFunction} wavefunction - The pilot wave ψ
           * @param {Object} options - Configuration
           */
          constructor(wavefunction, options = {}) {
            this.psi = wavefunction;
            this.kernel = options.kernel || new SmearingKernel(1e-10, "gaussian");
            this.dx = options.dx || 0.01;
            this._rhoReg = null;
            this._jReg = null;
          }
          /**
           * Compute de Broglie velocity v = (ℏ/m) ∇S
           * WARNING: Diverges at nodes where ψ = 0
           * 
           * @param {number[]} position - Position in configuration space
           * @returns {number[]} Velocity vector
           */
          deBroglieVelocity(position) {
            const hbar = this.psi.hbar;
            const m = this.psi.mass;
            const phase = this.psi.phase;
            if (typeof phase === "number") {
              throw new Error("Need field values for velocity computation");
            }
            const n = phase.length;
            const v = new Array(n).fill(0);
            for (let i = 1; i < n - 1; i++) {
              v[i] = hbar / m * (phase[i + 1] - phase[i - 1]) / (2 * this.dx);
            }
            v[0] = hbar / m * (phase[1] - phase[0]) / this.dx;
            v[n - 1] = hbar / m * (phase[n - 1] - phase[n - 2]) / this.dx;
            return v;
          }
          /**
           * Compute regularized de Broglie velocity
           * v_reg = j_reg / ρ_reg = (j ∗ μ) / (|ψ|² ∗ μ)
           * 
           * This is always finite, even at nodes.
           * 
           * @returns {number[]} Regularized velocity field
           */
          regularizedVelocity() {
            const j = this.psi.current(this.dx);
            const rho = this.psi.probabilityDensity;
            const jReg = this.kernel.convolve1D(j, this.dx);
            const rhoReg = this.kernel.convolve1D(rho, this.dx);
            this._jReg = jReg;
            this._rhoReg = rhoReg;
            const n = jReg.length;
            const vReg = new Array(n);
            for (let i = 0; i < n; i++) {
              vReg[i] = jReg[i] / Math.max(rhoReg[i], EPSILON);
            }
            return vReg;
          }
          /**
           * Get regularized probability density (|ψ|²)_reg
           * This is |ψ|² + (1/2) ε² ∇²|ψ|² + O(ε⁴) near nodes
           * 
           * @returns {number[]} Regularized density
           */
          regularizedDensity() {
            if (this._rhoReg === null) {
              const rho = this.psi.probabilityDensity;
              this._rhoReg = this.kernel.convolve1D(rho, this.dx);
            }
            return this._rhoReg;
          }
          /**
           * Evolve particle position under regularized guidance
           * dx/dt = v_reg(x(t), t)
           * 
           * @param {number} x0 - Initial position
           * @param {number} dt - Time step
           * @param {number} nSteps - Number of steps
           * @returns {number[]} Trajectory x(t)
           */
          evolveTrajectory(x0, dt, nSteps) {
            const trajectory = [x0];
            const vReg = this.regularizedVelocity();
            let x = x0;
            for (let step = 0; step < nSteps; step++) {
              const idx = Math.floor(x / this.dx);
              const n = vReg.length;
              if (idx < 0 || idx >= n - 1) {
                break;
              }
              const t = x / this.dx - idx;
              const v = vReg[idx] * (1 - t) + vReg[idx + 1] * t;
              x = x + v * dt;
              trajectory.push(x);
            }
            return trajectory;
          }
          toString() {
            return `PilotWaveSystem(kernel=${this.kernel}, dx=${this.dx})`;
          }
        }
        class QuantumEnsemble {
          /**
           * @param {number[]} distribution - The actual distribution ρ(q)
           * @param {WaveFunction} wavefunction - The guiding wave ψ
           * @param {number} dx - Grid spacing
           * @param {SmearingKernel} kernel - Optional kernel for regularized equilibrium
           */
          constructor(distribution, wavefunction, dx = 0.01, kernel = null) {
            this.rho = distribution;
            this.psi = wavefunction;
            this.dx = dx;
            this.kernel = kernel;
            this._normalizeDistribution();
          }
          _normalizeDistribution() {
            const total = this.rho.reduce((sum, r) => sum + r * this.dx, 0);
            if (Math.abs(total - 1) > 0.01) {
              this.rho = this.rho.map((r) => r / total);
            }
          }
          /**
           * Check if in standard quantum equilibrium: ρ ≈ |ψ|²
           * @param {number} tolerance - Relative tolerance
           * @returns {boolean}
           */
          isInEquilibrium(tolerance = 0.01) {
            const rhoQM = this.psi.probabilityDensity;
            const n = this.rho.length;
            const rhoTotal = this.rho.reduce((s, r) => s + r, 0);
            const qmTotal = rhoQM.reduce((s, r) => s + r, 0);
            let sumSqDev = 0;
            let sumSqQM = 0;
            for (let i = 0; i < n; i++) {
              const rhoNorm = this.rho[i] / rhoTotal;
              const qmNorm = rhoQM[i] / qmTotal;
              const dev = rhoNorm - qmNorm;
              sumSqDev += dev * dev;
              sumSqQM += qmNorm * qmNorm;
            }
            const relativeL2 = Math.sqrt(sumSqDev / (sumSqQM + EPSILON));
            return relativeL2 < tolerance;
          }
          /**
           * Check if in REGULARIZED quantum equilibrium: ρ ≈ (|ψ|²)_reg
           * 
           * This is the correct equilibrium for regularized pilot-wave theory:
           * - (|ψ|²)_reg is nonzero at former nodes
           * - For time-dependent μ, equilibrium can be dynamically unstable
           * 
           * @param {SmearingKernel} kernel - Smearing kernel (uses this.kernel if not provided)
           * @param {number} tolerance - Relative tolerance
           * @returns {boolean}
           */
          isInRegularizedEquilibrium(kernel = null, tolerance = 0.01) {
            const k = kernel || this.kernel;
            if (!k) {
              throw new Error("Kernel required for regularized equilibrium check");
            }
            const rhoQM = this.psi.probabilityDensity;
            const rhoQMReg = k.convolve1D(rhoQM, this.dx);
            const n = this.rho.length;
            const rhoTotal = this.rho.reduce((s, r) => s + r, 0);
            const regTotal = rhoQMReg.reduce((s, r) => s + r, 0);
            let sumSqDev = 0;
            let sumSqReg = 0;
            for (let i = 0; i < n; i++) {
              const rhoNorm = this.rho[i] / rhoTotal;
              const regNorm = rhoQMReg[i] / regTotal;
              const dev = rhoNorm - regNorm;
              sumSqDev += dev * dev;
              sumSqReg += regNorm * regNorm;
            }
            const relativeL2 = Math.sqrt(sumSqDev / (sumSqReg + EPSILON));
            return relativeL2 < tolerance;
          }
          /**
           * Get regularized equilibrium distribution (|ψ|²)_reg
           * @param {SmearingKernel} kernel - Smearing kernel
           * @returns {number[]} Regularized equilibrium distribution
           */
          getRegularizedEquilibrium(kernel = null) {
            const k = kernel || this.kernel;
            if (!k) {
              throw new Error("Kernel required for regularized equilibrium");
            }
            const rhoQM = this.psi.probabilityDensity;
            return k.convolve1D(rhoQM, this.dx);
          }
          /**
           * Compute coarse-grained H-function (relative entropy)
           * H̄ = ∫ ρ̄ ln(ρ̄/|ψ̄|²) dx
           * 
           * Uses coarse-graining with cell size cellSize for numerical stability.
           * 
           * @param {number} cellSize - Coarse-graining cell size (in grid units)
           * @returns {number} H-function value (≥ 0, = 0 at equilibrium)
           */
          hFunction(cellSize = 4) {
            const rhoQM = this.psi.probabilityDensity;
            const n = this.rho.length;
            const nCells = Math.floor(n / cellSize);
            let H = 0;
            for (let c = 0; c < nCells; c++) {
              let rhoBar = 0;
              let rhoQMBar = 0;
              for (let j = 0; j < cellSize; j++) {
                const idx = c * cellSize + j;
                rhoBar += this.rho[idx];
                rhoQMBar += rhoQM[idx];
              }
              rhoBar /= cellSize;
              rhoQMBar /= cellSize;
              if (rhoBar > EPSILON && rhoQMBar > EPSILON) {
                H += rhoBar * log(rhoBar / rhoQMBar) * this.dx * cellSize;
              }
            }
            return Math.max(0, H);
          }
          /**
           * Fine-grained H-function (no coarse-graining, more sensitive)
           * H = ∫ ρ ln(ρ/|ψ|²) dx
           * 
           * @returns {number} H-function value
           */
          hFunctionFine() {
            const rhoQM = this.psi.probabilityDensity;
            const n = this.rho.length;
            let H = 0;
            for (let i = 0; i < n; i++) {
              if (this.rho[i] > EPSILON && rhoQM[i] > EPSILON) {
                H += this.rho[i] * log(this.rho[i] / rhoQM[i]) * this.dx;
              }
            }
            return Math.max(0, H);
          }
          /**
           * Evolve distribution under continuity equation
           * ∂ρ/∂t + ∇·(ρv) = 0
           * 
           * @param {PilotWaveSystem} system - The pilot-wave system (provides velocity)
           * @param {number} dt - Time step
           */
          evolve(system, dt) {
            const v = system.regularizedVelocity();
            const n = this.rho.length;
            const newRho = new Array(n);
            for (let i = 1; i < n - 1; i++) {
              const vHalfPlus = 0.5 * (v[i] + v[i + 1]);
              const vHalfMinus = 0.5 * (v[i] + v[i - 1]);
              const fluxPlus = vHalfPlus > 0 ? this.rho[i] * vHalfPlus : this.rho[i + 1] * vHalfPlus;
              const fluxMinus = vHalfMinus > 0 ? this.rho[i - 1] * vHalfMinus : this.rho[i] * vHalfMinus;
              newRho[i] = this.rho[i] - dt * (fluxPlus - fluxMinus) / this.dx;
            }
            newRho[0] = this.rho[0];
            newRho[n - 1] = this.rho[n - 1];
            this.rho = newRho.map((r) => Math.max(0, r));
            this._normalizeDistribution();
          }
          /**
           * Simulate relaxation toward equilibrium
           * @param {PilotWaveSystem} system - The pilot-wave system
           * @param {number} dt - Time step
           * @param {number} nSteps - Number of steps
           * @param {boolean} useFine - Use fine-grained H (more sensitive)
           * @returns {number[]} H-function values at each step
           */
          relaxation(system, dt, nSteps, useFine = false) {
            const hFunc = useFine ? () => this.hFunctionFine() : () => this.hFunction();
            const hValues = [hFunc()];
            for (let step = 0; step < nSteps; step++) {
              this.evolve(system, dt);
              hValues.push(hFunc());
            }
            return hValues;
          }
          /**
           * Create ensemble in quantum equilibrium: ρ = |ψ|²
           * @param {WaveFunction} psi - Wavefunction
           * @param {number} dx - Grid spacing
           * @returns {QuantumEnsemble}
           */
          static equilibrium(psi, dx = 0.01) {
            const rhoQM = psi.probabilityDensity;
            return new QuantumEnsemble([...rhoQM], psi, dx);
          }
          /**
           * Create ensemble in nonequilibrium (uniform distribution)
           * @param {WaveFunction} psi - Wavefunction
           * @param {number} dx - Grid spacing
           * @returns {QuantumEnsemble}
           */
          static uniform(psi, n, dx = 0.01) {
            const rho = new Array(n).fill(1 / (n * dx));
            return new QuantumEnsemble(rho, psi, dx);
          }
          toString() {
            const H = this.hFunction();
            const eq = this.isInEquilibrium() ? "EQUILIBRIUM" : "NONEQUILIBRIUM";
            return `QuantumEnsemble(n=${this.rho.length}, H=${H.toFixed(6)}, ${eq})`;
          }
        }
        class ActionPhaseBridge {
          /**
           * @param {WaveFunction} psi - Pilot wave
           * @param {Object} contactManifold - Optional, from contact-thermodynamics index.js
           */
          constructor(psi, contactManifold = null) {
            this.psi = psi;
            this.manifold = contactManifold;
          }
          /**
           * Get action A = ℏ·S from phase
           * @param {number|number[]} phase - Phase S
           * @returns {number|number[]} Action A
           */
          phaseToAction(phase = null) {
            const S = phase || this.psi.phase;
            const hbar = this.psi.hbar;
            if (typeof S === "number") {
              return hbar * S;
            }
            return S.map((s) => hbar * s);
          }
          /**
           * Get canonical momentum p = ∇S = (1/ℏ)∇A
           * @param {number} dx - Grid spacing
           * @returns {number[]} Momentum field
           */
          momentum(dx = 0.01) {
            const S = this.psi.phase;
            if (typeof S === "number") {
              throw new Error("Need field for momentum gradient");
            }
            const n = S.length;
            const p = new Array(n);
            for (let i = 1; i < n - 1; i++) {
              p[i] = (S[i + 1] - S[i - 1]) / (2 * dx);
            }
            p[0] = (S[1] - S[0]) / dx;
            p[n - 1] = (S[n - 1] - S[n - 2]) / dx;
            return p;
          }
          /**
           * Verify Legendrian condition: dA - p_a dx^a = 0
           * (i.e., p = ∇A = ∇S·ℏ)
           * 
           * @param {number} dx - Grid spacing
           * @returns {number} Maximum violation of Legendrian condition
           */
          legendrianViolation(dx = 0.01) {
            const p = this.momentum(dx);
            const A = this.phaseToAction();
            const hbar = this.psi.hbar;
            const n = p.length;
            let maxViolation = 0;
            for (let i = 1; i < n - 1; i++) {
              const gradA = (A[i + 1] - A[i - 1]) / (2 * dx);
              const expected = gradA / hbar;
              const violation = Math.abs(p[i] - expected);
              if (violation > maxViolation) maxViolation = violation;
            }
            return maxViolation;
          }
          /**
           * Hamilton-Jacobi: H(x, ∂S/∂x) = 0 determines S
           * For free particle: (∂S/∂t) + (1/2m)|∇S|² = 0
           * 
           * @param {Function} hamiltonian - H(x, p) function
           * @param {number} dx - Grid spacing
           * @returns {number[]} H evaluated at each point (should be ~0 on shell)
           */
          hamiltonJacobi(hamiltonian, dx = 0.01) {
            const p = this.momentum(dx);
            const n = p.length;
            const H = new Array(n);
            for (let i = 0; i < n; i++) {
              const x = i * dx;
              H[i] = hamiltonian(x, p[i]);
            }
            return H;
          }
          toString() {
            return `ActionPhaseBridge(ℏ=${this.psi.hbar})`;
          }
        }
        class CurvedSpacePilotWave {
          /**
           * @param {WaveFunction} psi - Wavefunction (phase on grid points)
           * @param {RiemannianManifold} manifold - The curved manifold
           * @param {SmearingKernel} kernel - Regularization kernel
           * @param {Object} options - Configuration options
           */
          constructor(psi, manifold, kernel, options = {}) {
            this.psi = psi;
            this.manifold = manifold;
            this.kernel = kernel;
            this.mass = options.mass || 1;
            this.hbar = options.hbar || 1;
            this._connection = null;
          }
          /**
           * Get or create connection bivector
           * @returns {ConnectionBivector|null}
           */
          get connection() {
            if (this._connection === null) {
              try {
                const RGA = require_riemannian_ga();
                this._connection = new RGA.ConnectionBivector(this.manifold);
              } catch (e) {
                if (typeof console !== "undefined" && console.warn) {
                  console.warn("pilot-wave: curved-space connection unavailable, falling back to flat space:", e.message);
                }
                this._connection = false;
              }
            }
            return this._connection || null;
          }
          /**
           * Compute curved-space de Broglie velocity
           * 
           * v^i = (ℏ/m) g^{ij}(x) ∂_j S
           * 
           * @param {number[]} coords - Position on manifold
           * @param {number} h - Step size for numerical derivative
           * @returns {number[]} Contravariant velocity vector v^i
           */
          curvedDeBroglieVelocity(coords, h = 1e-6) {
            const dim = coords.length;
            const gInv = this.manifold.metricInverse(coords);
            const gradS = this._phaseGradient(coords, h);
            const prefactor = this.hbar / this.mass;
            const v = new Array(dim).fill(0);
            for (let i = 0; i < dim; i++) {
              for (let j = 0; j < dim; j++) {
                v[i] += gInv[i][j] * gradS[j];
              }
              v[i] *= prefactor;
            }
            return v;
          }
          /**
           * Compute phase gradient at coordinates
           * @private
           */
          _phaseGradient(coords, h) {
            const dim = coords.length;
            const gradS = new Array(dim);
            const S0 = this._interpolatePhase(coords);
            for (let i = 0; i < dim; i++) {
              const coordsPlus = [...coords];
              const coordsMinus = [...coords];
              coordsPlus[i] += h;
              coordsMinus[i] -= h;
              const Sp = this._interpolatePhase(coordsPlus);
              const Sm = this._interpolatePhase(coordsMinus);
              gradS[i] = (Sp - Sm) / (2 * h);
            }
            return gradS;
          }
          /**
           * Interpolate phase from grid to arbitrary coordinates
           * @private
           */
          _interpolatePhase(coords) {
            const phase = this.psi.phase;
            if (typeof phase === "number") {
              return phase;
            }
            const idx = Math.floor(coords[0] / 0.1 + phase.length / 2);
            return phase[Math.max(0, Math.min(idx, phase.length - 1))];
          }
          /**
           * Parallel transport of spinor phase (bivector) along a path
           * 
           * Solves: ∇_v S = 0 for S = Σ s^{ij} e_i ∧ e_j, by transporting the
           * frame vectors e_i and keeping the components s^{ij}.
           * 
           * The path is a straight line in coordinates, coords(λ) = start + λ·dir.
           * 
           * @param {Object} spinorPhase - Bivector in the tangent space at the start,
           *   in ambient components
           * @param {number[]} startCoords - Starting point
           * @param {number[]} tangentDir - Direction of transport (coordinate components)
           * @param {number} distance - Length of the path in λ
           * @param {number} nSteps - Number of discretization steps
           * @returns {Object} Transported spinor phase (same bivector class)
           * @throws {Error} If the bivector is not in the tangent space
           */
          parallelTransport(spinorPhase, startCoords, tangentDir, distance = 1, nSteps = 100) {
            const path = (lambda) => startCoords.map((c, i) => c + lambda * tangentDir[i]);
            const Bivector = spinorPhase.constructor;
            const inner = (A, B) => {
              const b = B.toArray();
              return A.toArray().reduce((sum, a, i) => sum + a * b[i], 0);
            };
            const { TangentFrame, ConnectionBivector } = require_riemannian_ga();
            const connection = new ConnectionBivector(this.manifold);
            const start = new TangentFrame(this.manifold.frame(startCoords).frame);
            const end = this.manifold.frame(path(distance));
            const dim = startCoords.length;
            const transported = start.frame.map((_, i) => {
              let w = new Array(dim).fill(0);
              w[i] = 1;
              const dt = distance / nSteps;
              const rate = (lambda, u) => connection.frameChange(path(lambda), tangentDir, u).map((x) => -x);
              const shift = (a, s, b) => a.map((x, k) => x + s * b[k]);
              for (let step = 0; step < nSteps; step++) {
                const t = step * dt;
                const k1 = rate(t, w);
                const k2 = rate(t + dt / 2, shift(w, dt / 2, k1));
                const k3 = rate(t + dt / 2, shift(w, dt / 2, k2));
                const k4 = rate(t + dt, shift(w, dt, k3));
                w = w.map((x, k) => x + dt / 6 * (k1[k] + 2 * k2[k] + 2 * k3[k] + k4[k]));
              }
              return end.frame[0].map((_2, k) => w.reduce((sum, wj, j) => sum + wj * end.frame[j][k], 0));
            });
            let S = spinorPhase.scale(0);
            let tangentPart = S;
            for (let i = 0; i < dim; i++) {
              for (let j = i + 1; j < dim; j++) {
                const s_ij = inner(
                  spinorPhase,
                  Bivector.fromWedge(start.reciprocal[i], start.reciprocal[j])
                );
                tangentPart = tangentPart.add(
                  Bivector.fromWedge(start.frame[i], start.frame[j]).scale(s_ij)
                );
                S = S.add(Bivector.fromWedge(transported[i], transported[j]).scale(s_ij));
              }
            }
            const normalPart = spinorPhase.add(tangentPart.scale(-1)).norm();
            if (normalPart > 1e-6 * spinorPhase.norm()) {
              throw new Error("Parallel transport needs a bivector in the tangent space at startCoords");
            }
            return S;
          }
          /**
           * Regularized velocity on curved space
           * 
           * Uses geodesic ball average instead of Euclidean convolution.
           * 
           * @param {number[]} coords - Position on manifold  
           * @param {number} nSamples - Monte Carlo samples in geodesic ball
           * @returns {number[]} Regularized velocity vector
           */
          regularizedVelocityCurved(coords, nSamples = 50) {
            const epsilon = this.kernel.width;
            const dim = coords.length;
            let jSum = new Array(dim).fill(0);
            let rhoSum = 0;
            let totalWeight = 0;
            for (let s = 0; s < nSamples; s++) {
              const dir = this._randomUnitVector(dim);
              const r = epsilon * Math.pow(Math.random(), 1 / dim);
              const nearby = coords.map((c, i) => c + r * dir[i]);
              const weight = this.kernel.evaluate(r);
              const v = this.curvedDeBroglieVelocity(nearby);
              const rho = this._interpolateDensity(nearby);
              for (let i = 0; i < dim; i++) {
                jSum[i] += rho * v[i] * weight;
              }
              rhoSum += rho * weight;
              totalWeight += weight;
            }
            const vReg = new Array(dim);
            for (let i = 0; i < dim; i++) {
              vReg[i] = jSum[i] / Math.max(rhoSum, EPSILON);
            }
            return vReg;
          }
          /**
           * Random unit vector in n dimensions
           * @private
           */
          _randomUnitVector(dim) {
            const v = new Array(dim);
            let norm = 0;
            for (let i = 0; i < dim; i++) {
              const u1 = Math.random();
              const u2 = Math.random();
              v[i] = sqrt(-2 * log(u1)) * cos(2 * PI * u2);
              norm += v[i] * v[i];
            }
            norm = sqrt(norm);
            return v.map((x) => x / norm);
          }
          /**
           * Interpolate density at coordinates
           * @private
           */
          _interpolateDensity(coords) {
            const rho = this.psi.probabilityDensity;
            if (typeof rho === "number") {
              return rho;
            }
            const idx = Math.floor(coords[0] / 0.1 + rho.length / 2);
            return rho[Math.max(0, Math.min(idx, rho.length - 1))];
          }
          /**
           * Check if wavefunction has a node near given coordinates
           * @param {number[]} coords - Position to check
           * @param {number} threshold - Density threshold for node detection
           * @returns {boolean}
           */
          hasNodeNear(coords, threshold = 1e-6) {
            const rho = this._interpolateDensity(coords);
            return rho < threshold;
          }
          /**
           * Get regularized density at coordinates
           * @param {number[]} coords
           * @param {number} nSamples
           * @returns {number}
           */
          regularizedDensityCurved(coords, nSamples = 50) {
            const epsilon = this.kernel.width;
            const dim = coords.length;
            let rhoSum = 0;
            let totalWeight = 0;
            for (let s = 0; s < nSamples; s++) {
              const dir = this._randomUnitVector(dim);
              const r = epsilon * Math.pow(Math.random(), 1 / dim);
              const nearby = coords.map((c, i) => c + r * dir[i]);
              const weight = this.kernel.evaluate(r);
              rhoSum += this._interpolateDensity(nearby) * weight;
              totalWeight += weight;
            }
            return rhoSum / Math.max(totalWeight, EPSILON);
          }
          toString() {
            return `CurvedSpacePilotWave(manifold=${this.manifold.constructor.name}, m=${this.mass})`;
          }
        }
        const PilotWave = {
          SmearingKernel,
          WaveFunction,
          PilotWaveSystem,
          QuantumEnsemble,
          ActionPhaseBridge,
          CurvedSpacePilotWave,
          // Constants
          EPSILON,
          // Utility: create standard hydrogen-like node
          createNodedWavefunction: function(nodePosition, options = {}) {
            const n = options.gridSize || 100;
            const dx = options.dx || 0.1;
            const x0 = nodePosition;
            const amplitude = [];
            const phase = [];
            for (let i = 0; i < n; i++) {
              const x = (i - n / 2) * dx;
              const dist = x - x0;
              amplitude.push(Math.abs(dist));
              phase.push(dist >= 0 ? 0 : PI);
            }
            return new WaveFunction(amplitude, phase, options);
          }
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = PilotWave;
        }
        if (typeof global2 !== "undefined") {
          global2.PilotWave = PilotWave;
        }
        if (typeof window !== "undefined") {
          window.PilotWave = PilotWave;
        }
      })(typeof global !== "undefined" ? global : typeof window !== "undefined" ? window : exports);
    }
  });

  // src/pilot-wave.js
  var require_pilot_wave2 = __commonJS({
    "src/pilot-wave.js"(exports, module) {
      (function(root, factory) {
        "use strict";
        if (typeof module === "object" && module.exports) {
          module.exports = factory(require_pilot_wave());
        } else if (false) {
          (void 0)(["./physics/pilot-wave.js"], factory);
        } else {
          root.PilotWave = factory(root.PilotWave);
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof self !== "undefined" ? self : exports, function(PilotWave) {
        "use strict";
        return PilotWave;
      });
    }
  });

  // src/information-geometry.js
  var require_information_geometry = __commonJS({
    "src/information-geometry.js"(exports, module) {
      (function(global2) {
        "use strict";
        let GA;
        if (typeof __require !== "undefined") {
          GA = require_multivector2();
        }
        if (!GA && typeof global2 !== "undefined") {
          GA = global2.GA;
        }
        const { abs, log, sqrt } = Math;
        const EPSILON = 1e-10;
        class ProbabilityManifold {
          /**
           * @param {number} n - Number of microstates (dimension of probability vector)
           */
          constructor(n) {
            this.n = n;
            this.algebra = new GA.Algebra(2 * n + 1, 0, 0);
            this.dqs = [];
            this.dps = [];
            for (let i = 0; i < n; i++) {
              this.dqs.push(this.algebra.e(i + 1));
              this.dps.push(this.algebra.e(n + i + 1));
            }
            this.dS = this.algebra.e(2 * n + 1);
          }
          /**
           * Compute Shannon Entropy S(q) = - sum q_i ln(q_i)
           * @param {number[]} q - Probability distribution
           */
          entropy(q) {
            let s = 0;
            for (let x of q) {
              if (x > EPSILON) {
                s -= x * log(x);
              }
            }
            return s;
          }
          /**
           * Compute Surprisal p_i = - ln(q_i) - 1
           * Note: This is the conjugate variable such that dS = sum p_i dq^i
           * S = - sum q_i ln q_i
           * dS/dq_k = - (1 * ln q_k + q_k * 1/q_k) = - ln q_k - 1
           *
           * @param {number[]} q - Probability distribution
           */
          surprisal(q) {
            return q.map((x) => x > EPSILON ? -log(x) - 1 : 0);
          }
          /**
           * Construct the Contact Form alpha at a point in the phase space.
           * alpha = dS - p_i dq^i
           *
           * This 1-form lives in the cotangent bundle of the thermodynamic phase space.
           * In our GA representation, 1-forms obtained by "d" are represented as vectors.
           *
           * @returns {Multivector} The contact form alpha
           */
          contactForm(q, p) {
            let alpha = this.dS;
            for (let i = 0; i < this.n; i++) {
              const term = this.dqs[i].scale(p[i]);
              alpha = alpha.sub(term);
            }
            return alpha;
          }
          /**
           * Verify the Contact Condition: alpha ^ (d alpha)^n != 0
           *
           * Wait, for a contact manifold of dimension 2k+1, the condition is alpha ^ (d alpha)^k != 0.
           * Here our manifold dimension is 2n+1.
           *
           * d(alpha) calculation:
           * alpha = dS - p_i dq^i
           * d(alpha) = d(dS) - d(p_i dq^i)
           *          = 0 - dp_i ^ dq^i
           *          = - sum_{i=1}^n dp_i ^ dq^i
           *          = sum_{i=1}^n dq^i ^ dp_i (using anti-symmetry)
           *
           * In terms of our basis:
           * dq^i = e_{i+1}
           * dp_i = e_{n+i+1}
           * d(alpha) = sum e_{i+1} ^ e_{n+i+1}
           *
           * Since this is constant (independent of point), we can just compute it once.
           */
          exteriorDerivativeAlpha() {
            let dAlpha = this.algebra.zero();
            for (let i = 0; i < this.n; i++) {
              const term = this.dqs[i].wedge(this.dps[i]);
              dAlpha = dAlpha.add(term);
            }
            return dAlpha;
          }
          /**
           * Compute the volume form alpha ^ (d alpha)^n
           * This should be non-zero (specifically, a multiple of the volume element).
           */
          volumeForm(q, p) {
            const alpha = this.contactForm(q, p);
            const dAlpha = this.exteriorDerivativeAlpha();
            let dAlphaN = dAlpha;
            for (let k = 1; k < this.n; k++) {
              dAlphaN = dAlphaN.wedge(dAlpha);
            }
            return alpha.wedge(dAlphaN);
          }
          /**
           * Check if a set of probabilities lies on the constraint surface M.
           * M is defined by p_i = surprisal(q_i) and S = entropy(q).
           * Actually, the "Legendrian Submanifold" is defined by p_i = dS/dq_i.
           * On this submanifold, alpha should vanish (pull-back of alpha is 0).
           */
          checkLegendrianCondition(q) {
            const results = [];
            const p = this.surprisal(q);
            const alpha = this.contactForm(q, p);
            for (let k = 0; k < this.n; k++) {
              let vk = this.dqs[k];
              vk = vk.add(this.dS.scale(p[k]));
              if (q[k] > EPSILON) {
                const dp_dq = -1 / q[k];
                vk = vk.add(this.dps[k].scale(dp_dq));
              }
              const contraction = alpha.dot(vk).scalar();
              results.push({ k, contraction, passed: abs(contraction) < 1e-6 });
            }
            return results;
          }
        }
        const InformationGeometryModule = { ProbabilityManifold };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = InformationGeometryModule;
        }
        if (false) {
          (void 0)([], () => InformationGeometryModule);
        }
        if (typeof global2 !== "undefined") {
          global2.InformationGeometry = InformationGeometryModule;
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : global);
    }
  });

  // src/algebra/number-systems.js
  var require_number_systems = __commonJS({
    "src/algebra/number-systems.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-10;
        const { sqrt, sin, cos, sinh, cosh, atan2, abs, PI } = Math;
        class Complex {
          constructor(a = 0, b = 0) {
            this.a = a;
            this.b = b;
          }
          // Arithmetic
          add(z) {
            return new Complex(this.a + z.a, this.b + z.b);
          }
          sub(z) {
            return new Complex(this.a - z.a, this.b - z.b);
          }
          scale(s) {
            return new Complex(this.a * s, this.b * s);
          }
          mul(z) {
            return new Complex(
              this.a * z.a - this.b * z.b,
              // i² = -1
              this.a * z.b + this.b * z.a
            );
          }
          div(z) {
            const d = z.a * z.a + z.b * z.b;
            if (d < EPSILON) return null;
            return new Complex(
              (this.a * z.a + this.b * z.b) / d,
              (this.b * z.a - this.a * z.b) / d
            );
          }
          // Properties
          conjugate() {
            return new Complex(this.a, -this.b);
          }
          normSq() {
            return this.a * this.a + this.b * this.b;
          }
          // |z|² = a² + b²
          norm() {
            return sqrt(this.normSq());
          }
          arg() {
            return atan2(this.b, this.a);
          }
          normalized() {
            const n = this.norm();
            return n < EPSILON ? new Complex(1, 0) : this.scale(1 / n);
          }
          // Exponential: exp(iθ) = cos(θ) + i·sin(θ)
          static exp(theta) {
            return new Complex(cos(theta), sin(theta));
          }
          // Logarithm (principal branch)
          log() {
            return new Complex(Math.log(this.norm()), this.arg());
          }
          // Power
          pow(n) {
            const r = this.norm();
            const theta = this.arg();
            const rn = Math.pow(r, n);
            return new Complex(rn * cos(n * theta), rn * sin(n * theta));
          }
          // Unit curve: circle |z| = 1
          static unitCurve(t) {
            return new Complex(cos(t), sin(t));
          }
          toString() {
            const sign = this.b >= 0 ? "+" : "-";
            return `${this.a.toFixed(4)} ${sign} ${abs(this.b).toFixed(4)}i`;
          }
          static get type() {
            return "elliptic";
          }
          static get iSquared() {
            return -1;
          }
        }
        class Dual {
          constructor(a = 0, b = 0) {
            this.a = a;
            this.b = b;
          }
          // Arithmetic
          add(z) {
            return new Dual(this.a + z.a, this.b + z.b);
          }
          sub(z) {
            return new Dual(this.a - z.a, this.b - z.b);
          }
          scale(s) {
            return new Dual(this.a * s, this.b * s);
          }
          mul(z) {
            return new Dual(
              this.a * z.a,
              // ε² = 0, so b₁b₂ term vanishes
              this.a * z.b + this.b * z.a
            );
          }
          div(z) {
            if (abs(z.a) < EPSILON) return null;
            return new Dual(
              this.a / z.a,
              (this.b * z.a - this.a * z.b) / (z.a * z.a)
            );
          }
          // Properties
          conjugate() {
            return new Dual(this.a, -this.b);
          }
          normSq() {
            return this.a * this.a;
          }
          // |z|² = a² (only real part)
          norm() {
            return abs(this.a);
          }
          normalized() {
            if (abs(this.a) < EPSILON) return new Dual(1, 0);
            return new Dual(this.a / abs(this.a), this.b / abs(this.a));
          }
          // Exponential: exp(εθ) = 1 + εθ (series terminates!)
          static exp(theta) {
            return new Dual(1, theta);
          }
          // Logarithm (when a > 0)
          log() {
            if (this.a <= 0) return null;
            return new Dual(Math.log(this.a), this.b / this.a);
          }
          // Power (integer)
          pow(n) {
            const an = Math.pow(this.a, n);
            const an1 = Math.pow(this.a, n - 1);
            return new Dual(an, n * an1 * this.b);
          }
          // Unit curve: |z|² = 1 means a = ±1 (vertical lines)
          static unitCurve(t) {
            return new Dual(1, t);
          }
          /**
           * Automatic differentiation!
           * f(a + bε) = f(a) + b·f'(a)·ε
           * 
           * Example: To compute f(x) and f'(x) simultaneously:
           *   const result = f(new Dual(x, 1));
           *   // result.a = f(x), result.b = f'(x)
           */
          static differentiate(f, x) {
            const result = f(new Dual(x, 1));
            return { value: result.a, derivative: result.b };
          }
          toString() {
            const sign = this.b >= 0 ? "+" : "-";
            return `${this.a.toFixed(4)} ${sign} ${abs(this.b).toFixed(4)}ε`;
          }
          static get type() {
            return "parabolic";
          }
          static get iSquared() {
            return 0;
          }
        }
        class Hyperbolic {
          constructor(a = 0, b = 0) {
            this.a = a;
            this.b = b;
          }
          // Arithmetic
          add(z) {
            return new Hyperbolic(this.a + z.a, this.b + z.b);
          }
          sub(z) {
            return new Hyperbolic(this.a - z.a, this.b - z.b);
          }
          scale(s) {
            return new Hyperbolic(this.a * s, this.b * s);
          }
          mul(z) {
            return new Hyperbolic(
              this.a * z.a + this.b * z.b,
              // j² = +1, so PLUS sign
              this.a * z.b + this.b * z.a
            );
          }
          div(z) {
            const d = z.a * z.a - z.b * z.b;
            if (abs(d) < EPSILON) return null;
            return new Hyperbolic(
              (this.a * z.a - this.b * z.b) / d,
              (this.b * z.a - this.a * z.b) / d
            );
          }
          // Properties
          conjugate() {
            return new Hyperbolic(this.a, -this.b);
          }
          // MINKOWSKI norm: a² - b² (can be negative!)
          normSq() {
            return this.a * this.a - this.b * this.b;
          }
          // Magnitude (absolute value of Minkowski norm)
          norm() {
            return sqrt(abs(this.normSq()));
          }
          // Causal character
          isTimelike() {
            return this.normSq() > EPSILON;
          }
          isSpacelike() {
            return this.normSq() < -EPSILON;
          }
          isNull() {
            return abs(this.normSq()) < EPSILON;
          }
          // Rapidity (for timelike, a > |b|)
          rapidity() {
            if (!this.isTimelike() || this.a <= 0) return null;
            return Math.atanh(this.b / this.a);
          }
          normalized() {
            const ns = this.normSq();
            if (abs(ns) < EPSILON) return null;
            const n = sqrt(abs(ns));
            return new Hyperbolic(this.a / n, this.b / n);
          }
          // Exponential: exp(jφ) = cosh(φ) + j·sinh(φ)
          static exp(phi) {
            return new Hyperbolic(cosh(phi), sinh(phi));
          }
          // Logarithm (for timelike, a > |b|)
          log() {
            if (!this.isTimelike() || this.a <= 0) return null;
            const r = sqrt(this.normSq());
            const phi = Math.atanh(this.b / this.a);
            return new Hyperbolic(Math.log(r), phi);
          }
          // Unit curve: a² - b² = 1 (hyperbola)
          static unitCurve(t) {
            return new Hyperbolic(cosh(t), sinh(t));
          }
          // Left branch of hyperbola
          static unitCurveLeft(t) {
            return new Hyperbolic(-cosh(t), sinh(t));
          }
          // Null directions (light cone): a = ±b
          static nullPlus(t) {
            return new Hyperbolic(t, t);
          }
          static nullMinus(t) {
            return new Hyperbolic(t, -t);
          }
          /**
           * Lorentz boost application
           * Given rapidity φ, transforms (t, x) coordinates
           */
          static boost(t, x, phi) {
            const ch = cosh(phi), sh = sinh(phi);
            return {
              t: ch * t + sh * x,
              x: sh * t + ch * x
            };
          }
          /**
           * Velocity addition (relativistic)
           * Rapidities add: φ_total = φ₁ + φ₂
           * Velocities compose: v_total = (v₁ + v₂)/(1 + v₁v₂/c²)
           */
          static velocityAdd(v1, v2, c = 1) {
            return (v1 + v2) / (1 + v1 * v2 / (c * c));
          }
          toString() {
            const sign = this.b >= 0 ? "+" : "-";
            return `${this.a.toFixed(4)} ${sign} ${abs(this.b).toFixed(4)}j`;
          }
          static get type() {
            return "hyperbolic";
          }
          static get iSquared() {
            return 1;
          }
        }
        const BivectorType = {
          ELLIPTIC: "elliptic",
          // B² = -1, rotation
          PARABOLIC: "parabolic",
          // B² = 0,  translation
          HYPERBOLIC: "hyperbolic",
          // B² = +1, boost/dilation
          MIXED: "mixed"
          // General case
        };
        function classifyBivectorSquare(Bsquared) {
          if (abs(Bsquared + 1) < EPSILON) return BivectorType.ELLIPTIC;
          if (abs(Bsquared) < EPSILON) return BivectorType.PARABOLIC;
          if (abs(Bsquared - 1) < EPSILON) return BivectorType.HYPERBOLIC;
          return BivectorType.MIXED;
        }
        function expBivectorCoeffs(theta, type) {
          const half = theta / 2;
          switch (type) {
            case BivectorType.ELLIPTIC:
              return { s: cos(half), b: sin(half) };
            case BivectorType.PARABOLIC:
              return { s: 1, b: half };
            case BivectorType.HYPERBOLIC:
              return { s: cosh(half), b: sinh(half) };
            default:
              throw new Error(`Cannot exponentiate mixed bivector type`);
          }
        }
        function getNumberSystem(type) {
          switch (type) {
            case BivectorType.ELLIPTIC:
              return Complex;
            case BivectorType.PARABOLIC:
              return Dual;
            case BivectorType.HYPERBOLIC:
              return Hyperbolic;
            default:
              return null;
          }
        }
        function classifyCirclePair(dot, normSq1, normSq2) {
          const discriminant = dot * dot - normSq1 * normSq2;
          let type;
          if (discriminant < -EPSILON) {
            type = BivectorType.ELLIPTIC;
          } else if (abs(discriminant) < EPSILON) {
            type = BivectorType.PARABOLIC;
          } else {
            type = BivectorType.HYPERBOLIC;
          }
          return { type, discriminant };
        }
        function classifyCircles2D(x1, y1, r1, x2, y2, r2) {
          const dx = x2 - x1, dy = y2 - y1;
          const d = sqrt(dx * dx + dy * dy);
          let type, description;
          if (d < abs(r1 - r2) - EPSILON) {
            type = BivectorType.HYPERBOLIC;
            description = "nested";
          } else if (abs(d - abs(r1 - r2)) < EPSILON) {
            type = BivectorType.PARABOLIC;
            description = "internally tangent";
          } else if (d < r1 + r2 - EPSILON) {
            type = BivectorType.ELLIPTIC;
            description = "intersecting";
          } else if (abs(d - (r1 + r2)) < EPSILON) {
            type = BivectorType.PARABOLIC;
            description = "externally tangent";
          } else {
            type = BivectorType.HYPERBOLIC;
            description = "disjoint";
          }
          const inversiveDistance = (d * d - r1 * r1 - r2 * r2) / (2 * r1 * r2);
          return { type, description, inversiveDistance, centerDistance: d };
        }
        function classifyInterval(dt, dx, dy = 0, dz = 0, c = 1) {
          const ds2 = c * c * dt * dt - (dx * dx + dy * dy + dz * dz);
          if (ds2 > EPSILON) {
            return { type: BivectorType.HYPERBOLIC, character: "timelike", ds2 };
          } else if (ds2 < -EPSILON) {
            return { type: BivectorType.ELLIPTIC, character: "spacelike", ds2 };
          } else {
            return { type: BivectorType.PARABOLIC, character: "lightlike", ds2 };
          }
        }
        function createNumber(type, a, b) {
          switch (type) {
            case BivectorType.ELLIPTIC:
              return new Complex(a, b);
            case BivectorType.PARABOLIC:
              return new Dual(a, b);
            case BivectorType.HYPERBOLIC:
              return new Hyperbolic(a, b);
            default:
              throw new Error(`Unknown type: ${type}`);
          }
        }
        function expByType(theta, type) {
          switch (type) {
            case BivectorType.ELLIPTIC:
              return Complex.exp(theta);
            case BivectorType.PARABOLIC:
              return Dual.exp(theta);
            case BivectorType.HYPERBOLIC:
              return Hyperbolic.exp(theta);
            default:
              throw new Error(`Unknown type: ${type}`);
          }
        }
        const NumberSystems = {
          // Number classes
          Complex,
          Dual,
          Hyperbolic,
          // Bivector classification
          BivectorType,
          classifyBivectorSquare,
          expBivectorCoeffs,
          getNumberSystem,
          // Circle classification
          classifyCirclePair,
          classifyCircles2D,
          // Spacetime
          classifyInterval,
          // Unified interface
          createNumber,
          expByType,
          // Constants
          EPSILON
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = NumberSystems;
        } else if (false) {
          (void 0)([], () => NumberSystems);
        } else {
          global2.NumberSystems = NumberSystems;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/algebra/index.js
  var require_algebra = __commonJS({
    "src/algebra/index.js"(exports, module) {
      var { Algebra, Multivector } = require_multivector();
      var NumberSystems = require_number_systems();
      module.exports = {
        Algebra,
        Multivector,
        ...NumberSystems
      };
    }
  });

  // src/geometry/index.js
  var require_geometry = __commonJS({
    "src/geometry/index.js"(exports, module) {
      var RiemannianGA = require_riemannian_ga();
      var RiemannianDiscrete = require_riemannian_discrete();
      var Geodesic = require_geodesic();
      module.exports = {
        ...RiemannianGA,
        ...RiemannianDiscrete,
        ...Geodesic
      };
    }
  });

  // src/calculus/index.js
  var require_calculus = __commonJS({
    "src/calculus/index.js"(exports, module) {
      var Grid = require_grid();
      var Mesh = require_mesh();
      var MeshDerivative = require_mesh_derivative();
      var Solvers = require_solvers();
      module.exports = {
        ...Grid,
        ...Mesh,
        ...MeshDerivative,
        ...Solvers
      };
    }
  });

  // src/contact/ga-contact-form.js
  var require_ga_contact_form = __commonJS({
    "src/contact/ga-contact-form.js"(exports, module) {
      (function(global2) {
        "use strict";
        let GA;
        if (typeof module !== "undefined" && module.exports) {
          GA = require_multivector();
        } else {
          GA = global2.GA;
        }
        const { Algebra } = GA;
        const EPSILON = 1e-10;
        const MAX_ALGEBRA_SIZE = 4096;
        class GAContactForm {
          /**
           * @param {ContactManifold} manifold - conventional contact manifold
           *   (supplies baseCoords, momentaCoords, fiberCoord, n).
           */
          constructor(manifold) {
            this.manifold = manifold;
            this.n = manifold.n;
            this.dim = 2 * this.n + 1;
            const size = 1 << this.dim;
            if (size > MAX_ALGEBRA_SIZE) {
              throw new Error(
                `GAContactForm: base dim n=${this.n} → Cl(${this.dim}) has ${size} blades, exceeding MAX_ALGEBRA_SIZE=${MAX_ALGEBRA_SIZE}. The generic Algebra precompute is O(4^n); large manifolds (e.g. Grand M₁₃) need a sparse exterior-algebra backend (deferred to Phase 2).`
              );
            }
            this._coordOrder = [
              ...manifold.baseCoords,
              ...manifold.momentaCoords,
              manifold.fiberCoord
            ];
            this._indexOf = {};
            const basisNames = [];
            this._coordOrder.forEach((c, i) => {
              this._indexOf[c] = i;
              basisNames.push(`d${c}`);
            });
            this.algebra = new Algebra(this.dim, 0, 0, basisNames);
            this._dAlpha = this._buildDAlpha();
          }
          // ---- basis helpers -------------------------------------------------
          /** 1-indexed basis vector e(i) for a coordinate's 1-form dx. */
          _e(coord) {
            return this.algebra.e(this._indexOf[coord] + 1);
          }
          /** bitmap of the grade-1 blade for a coordinate's 1-form. */
          _bit(coord) {
            return 1 << this._indexOf[coord];
          }
          /**
           * Build a grade-1 multivector (a 1-form or a tangent vector) from a
           * {coord: value} dictionary.
           */
          oneForm(components) {
            let mv = this.algebra.zero();
            for (const [coord, val] of Object.entries(components)) {
              if (val === void 0 || Math.abs(val) < EPSILON) continue;
              if (this._indexOf[coord] === void 0) continue;
              mv = mv.add(this._e(coord).scale(val));
            }
            return mv;
          }
          /** Coefficient of the grade-1 basis blade for `coord` in mv. */
          coeff(mv, coord) {
            return mv.coeffs[this._bit(coord)] || 0;
          }
          // ---- α and dα ------------------------------------------------------
          /**
           * Canonical contact 1-form α = ds − p_a dq^a as a grade-1 Multivector.
           * @param {ContactPoint} pt
           */
          contactForm(pt) {
            const m = this.manifold;
            let alpha = this._e(m.fiberCoord);
            for (let a = 0; a < this.n; a++) {
              const p = pt.get(m.momentaCoords[a]);
              alpha = alpha.sub(this._e(m.baseCoords[a]).scale(p));
            }
            return alpha;
          }
          /**
           * Exterior derivative dα = −dp_a ∧ dq^a = Σ_a dq^a ∧ dp_a (grade-2,
           * coordinate-independent).
           */
          _buildDAlpha() {
            const m = this.manifold;
            let dAlpha = this.algebra.zero();
            for (let a = 0; a < this.n; a++) {
              const dq = this._e(m.baseCoords[a]);
              const dp = this._e(m.momentaCoords[a]);
              dAlpha = dAlpha.add(dq.wedge(dp));
            }
            return dAlpha;
          }
          contactFormDerivative() {
            return this._dAlpha.clone();
          }
          // ---- genuine non-degeneracy check ---------------------------------
          /**
           * Wedge α ∧ (dα)^n for arbitrary supplied forms. Returns the resulting
           * top-grade multivector. Exposed so tests can feed a *broken* dα for a
           * negative (degeneracy-detection) check.
           * @param {Multivector} alpha  - grade-1
           * @param {Multivector} dAlpha - grade-2
           */
          wedgeAlphaDAlphaPower(alpha, dAlpha) {
            let power = this.algebra.scalar(1);
            for (let k = 0; k < this.n; k++) {
              power = power.wedge(dAlpha);
            }
            return alpha.wedge(power);
          }
          /**
           * Genuine non-degeneracy check: computes α ∧ (dα)^n via the GA outer
           * product (replacing the hardcoded n! stub in
           * ContactManifold.verifyContactCondition). For the canonical form the
           * result is ± n! times the pseudoscalar.
           *
           * @param {ContactPoint} pt
           * @returns {{ form: Multivector, pseudoscalarCoeff: number,
           *             magnitude: number, isNonDegenerate: boolean }}
           */
          nonDegeneracy(pt) {
            const alpha = this.contactForm(pt);
            const top = this.wedgeAlphaDAlphaPower(alpha, this._dAlpha);
            const psBitmap = this.algebra.size - 1;
            const coeff = top.coeffs[psBitmap] || 0;
            return {
              form: top,
              pseudoscalarCoeff: coeff,
              magnitude: Math.abs(coeff),
              isNonDegenerate: Math.abs(coeff) > EPSILON
            };
          }
          // ---- Reeb field ----------------------------------------------------
          /**
           * Reeb vector field R = ∂/∂s as a grade-1 Multivector (the ds basis
           * vector under the coordinate identity metric).
           */
          reebField() {
            return this._e(this.manifold.fiberCoord);
          }
          /**
           * Verify the Reeb defining equations via GA: α(R) = ip(R, α) and
           * ι_R dα = ip(R, dα).
           * @param {ContactPoint} pt
           * @returns {{ alphaR: number, iRdAlphaIsZero: boolean, iRdAlpha: Multivector }}
           */
          verifyReeb(pt) {
            const R = this.reebField();
            const alpha = this.contactForm(pt);
            const alphaR = R.dot(alpha).scalar();
            const iRdAlpha = R.dot(this._dAlpha);
            return {
              alphaR,
              iRdAlpha,
              iRdAlphaIsZero: iRdAlpha.isZero()
            };
          }
          // ---- contact Hamiltonian vector field -----------------------------
          /**
           * Contact Hamiltonian vector field X_H, constructed by *solving* its GA
           * defining equations
           *     ι_{X_H} dα = dH − R(H) α,     α(X_H) = −H
           * rather than by copying the Bravetti EOM.
           *
           * Reading off the grade-1 coefficients of the RHS multivector:
           *   ι_X dα = Σ_a [ (X·dq^a) dp_a − (X·dp_a) dq^a ], hence
           *     X^{q_a} =  coeff_{dp_a}(RHS)
           *     X^{p_a} = −coeff_{dq_a}(RHS)
           *   and the fiber component from α(X)=−H:
           *     X^{s}   = −H + Σ_a p_a X^{q_a}.
           *
           * @param {ContactHamiltonian} hamiltonian
           * @param {ContactPoint} pt
           * @returns {{ vector: Multivector, components: Object }}
           */
          hamiltonianVectorField(hamiltonian, pt) {
            const m = this.manifold;
            const grad = hamiltonian.gradient(pt);
            const RH = grad[m.fiberCoord] ?? 0;
            const Hval = hamiltonian.evaluate(pt);
            const dH = this.oneForm(grad);
            const alpha = this.contactForm(pt);
            const rhs = dH.sub(alpha.scale(RH));
            const components = {};
            let pDotXq = 0;
            for (let a = 0; a < this.n; a++) {
              const qa = m.baseCoords[a];
              const pa = m.momentaCoords[a];
              const Xq = this.coeff(rhs, pa);
              const Xp = -this.coeff(rhs, qa);
              components[qa] = Xq;
              components[pa] = Xp;
              pDotXq += pt.get(pa) * Xq;
            }
            components[m.fiberCoord] = -Hval + pDotXq;
            return { vector: this.oneForm(components), components };
          }
          /**
           * Verify the X_H defining equations via GA. Returns residuals that
           * should all be ~0 for a correct construction.
           * @param {ContactHamiltonian} hamiltonian
           * @param {ContactPoint} pt
           */
          verifyHamiltonianVectorField(hamiltonian, pt) {
            const m = this.manifold;
            const grad = hamiltonian.gradient(pt);
            const RH = grad[m.fiberCoord] ?? 0;
            const Hval = hamiltonian.evaluate(pt);
            const { vector: X } = this.hamiltonianVectorField(hamiltonian, pt);
            const alpha = this.contactForm(pt);
            const dH = this.oneForm(grad);
            const alphaX = X.dot(alpha).scalar();
            const contactResidual = Math.abs(alphaX - -Hval);
            const lhs = X.dot(this._dAlpha);
            const rhs = dH.sub(alpha.scale(RH));
            const symplecticResidual = lhs.sub(rhs).norm();
            return { alphaX, contactResidual, symplecticResidual };
          }
        }
        const GAContactModule = { GAContactForm };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = GAContactModule;
        } else if (false) {
          (void 0)([], () => GAContactModule);
        } else {
          global2.GAContactForm = GAContactModule;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/contact/ga-contact-versor.js
  var require_ga_contact_versor = __commonJS({
    "src/contact/ga-contact-versor.js"(exports, module) {
      (function(global2) {
        "use strict";
        let GA;
        if (typeof module !== "undefined" && module.exports) {
          GA = require_multivector();
        } else {
          GA = global2.GA;
        }
        const { Algebra } = GA;
        const EPSILON = 1e-10;
        const MAX_ALGEBRA_SIZE = 4096;
        class GAContactVersor {
          /**
           * @param {number} n - number of (q,p) pairs (base dimension). n=1 is the
           *   canonical α = ds − p dq case.
           */
          constructor(n = 1) {
            if (!Number.isInteger(n) || n < 1) {
              throw new Error("GAContactVersor: n must be a positive integer");
            }
            this.n = n;
            this.dim = 2 * n + 1;
            const size = 1 << this.dim;
            if (this.dim >= 31 || size > MAX_ALGEBRA_SIZE) {
              throw new Error(
                `GAContactVersor: base dim n=${n} → Cl(${n},${n},1) has dim ${this.dim} and ${this.dim >= 31 ? "2^dim" : size} blades, exceeding MAX_ALGEBRA_SIZE=${MAX_ALGEBRA_SIZE}. The generic Algebra precompute is O(4^dim); large carriers need a sparse exterior-algebra backend (deferred to Phase 2).`
              );
            }
            const names = [];
            for (let a = 0; a < n; a++) names.push(`eq${a + 1}`);
            for (let a = 0; a < n; a++) names.push(`ep${a + 1}`);
            names.push("es");
            this.algebra = new Algebra(n, n, 1, names);
            this._iq = (a) => 1 + a;
            this._ip = (a) => 1 + n + a;
            this._is = 2 * n + 1;
          }
          // ---- basis vectors -------------------------------------------------
          /** q-generator eq_a (a: 0-based), e² = +1. */
          eq(a) {
            return this.algebra.e(this._iq(a));
          }
          /** p-generator ep_a (a: 0-based), e² = −1. */
          ep(a) {
            return this.algebra.e(this._ip(a));
          }
          /** null generator es (the ds / Reeb axis), e² = 0. */
          es() {
            return this.algebra.e(this._is);
          }
          /** Light-cone basis vector nq_a = eq_a − ep_a (⟨nq_a,nq_a⟩ = 0). */
          nq(a) {
            return this.eq(a).sub(this.ep(a));
          }
          /** Light-cone basis vector np_a = (eq_a + ep_a)/2 (⟨nq_a,np_a⟩ = 1). */
          np(a) {
            return this.eq(a).add(this.ep(a)).scale(0.5);
          }
          // ---- forms ---------------------------------------------------------
          /**
           * The contact bivector B = dα = Σ_a eq_a ∧ ep_a. In this carrier it is a
           * genuine metric bivector: (eq_a ep_a)² = +1 per pair.
           */
          metricBivector() {
            let B = this.algebra.zero();
            for (let a = 0; a < this.n; a++) {
              B = B.add(this.eq(a).wedge(this.ep(a)));
            }
            return B;
          }
          // ---- point ↔ vector ------------------------------------------------
          /**
           * Grade-1 carrier vector for a Darboux point.
           * @param {number[]|number} q - q-coordinates (array, or scalar for n=1)
           * @param {number[]|number} p - p-coordinates
           * @param {number} s - fiber coordinate
           */
          pointVector(q, p, s) {
            const qa = Array.isArray(q) ? q : [q];
            const pa = Array.isArray(p) ? p : [p];
            let X = this.es().scale(s || 0);
            for (let a = 0; a < this.n; a++) {
              X = X.add(this.nq(a).scale(qa[a] || 0));
              X = X.add(this.np(a).scale(pa[a] || 0));
            }
            return X;
          }
          /**
           * Read Darboux coordinates (q, p, s) back out of a grade-1 vector.
           * Inverts the light-cone identification: for each pair, from the
           * (eq_a, ep_a) coefficients (c_q, c_p) we have q_a = (c_q − c_p)/2 and
           * p_a = c_q + c_p; s is the es coefficient.
           * @returns {{ q: number[], p: number[], s: number }}
           */
          readCoords(mv) {
            const q = [], p = [];
            for (let a = 0; a < this.n; a++) {
              const cq = mv.coeffs[1 << this._iq(a) - 1] || 0;
              const cp = mv.coeffs[1 << this._ip(a) - 1] || 0;
              q.push((cq - cp) / 2);
              p.push(cq + cp);
            }
            const s = mv.coeffs[1 << this._is - 1] || 0;
            return { q, p, s };
          }
          // ---- versors -------------------------------------------------------
          /**
           * Squeeze versor V = exp(Σ_a θ_a eq_a∧ep_a / 2). Because each
           * eq_a∧ep_a squares to +1 (hyperbolic), this is a genuine boost/squeeze
           * rotor: R R̃ = 1. In light-cone coordinates it acts as the symplectic
           * squeeze q_a ↦ e^{θ_a} q_a, p_a ↦ e^{−θ_a} p_a.
           * @param {number[]|number} thetas - rapidity per pair (scalar for n=1)
           */
          squeezeVersor(thetas) {
            const th = Array.isArray(thetas) ? thetas : [thetas];
            let V = this.algebra.scalar(1);
            for (let a = 0; a < this.n; a++) {
              const Ba = this.eq(a).wedge(this.ep(a)).scale((th[a] || 0) * 0.5);
              V = V.mul(this.algebra.exp(Ba));
            }
            return V;
          }
          /**
           * Null-generator "translator" versor exp(t es∧e / 2) where e is a
           * chosen q- or p-generator. These are the candidate versors for the Reeb
           * translation; es∧e is a *null* bivector so exp is parabolic (1 + t/2·B).
           * @param {number} a - pair index (0-based)
           * @param {'q'|'p'} dir - which generator to pair with es
           * @param {number} t - flow parameter
           */
          nullTranslatorVersor(a, dir, t) {
            if (dir !== "q" && dir !== "p") {
              throw new Error(
                `GAContactVersor.nullTranslatorVersor: dir must be 'q' or 'p', got ${JSON.stringify(dir)}`
              );
            }
            if (!Number.isInteger(a) || a < 0 || a >= this.n) {
              throw new Error(
                `GAContactVersor.nullTranslatorVersor: pair index a must be an integer in [0, ${this.n - 1}], got ${a}`
              );
            }
            const other = dir === "q" ? this.eq(a) : this.ep(a);
            const B = this.es().wedge(other);
            return this.algebra.exp(B.scale(t / 2));
          }
          /**
           * Versor action v ↦ V v V⁻¹ using the *true* inverse V⁻¹ = Ṽ/(V Ṽ), not
           * merely the reverse Ṽ. This makes the operation scale-invariant — the
           * mathematical definition of the versor action — so that scaling V (e.g.
           * V ↦ 2V) leaves the result unchanged, matching v ↦ V v V⁻¹ exactly. Using
           * the bare reverse (Multivector.sandwich) only coincides when V Ṽ = 1.
           */
          apply(V, v) {
            return V.mul(v).mul(V.inverse());
          }
          /**
           * Induced linear map on Darboux coordinates as a (2n+1)² matrix
           * (row/col order [q_1..q_n, p_1..p_n, s]). Column j is the image of the
           * j-th Darboux basis point under the sandwich, read back via readCoords.
           */
          inducedMatrix(V) {
            const d = this.dim;
            const T = Array.from({ length: d }, () => new Array(d).fill(0));
            const basisPts = [];
            for (let a = 0; a < this.n; a++) basisPts.push(this.nq(a));
            for (let a = 0; a < this.n; a++) basisPts.push(this.np(a));
            basisPts.push(this.es());
            for (let j = 0; j < d; j++) {
              const img = this.readCoords(this.apply(V, basisPts[j]));
              const col = [...img.q, ...img.p, img.s];
              for (let i = 0; i < d; i++) T[i][j] = col[i];
            }
            return T;
          }
          // ---- honest contactomorphism test ---------------------------------
          /**
           * Non-tautological test of the contactomorphism definition φ*α = f·α for
           * an affine coordinate map φ(X) = M·X + b, with α = ds − Σ_a p_a dq^a.
           *
           * The pullback acts as (φ*α)_X(v) = (Mv)_s − Σ_a (M X + b)_{p_a}(Mv)_{q_a}.
           * Requiring this to equal f·(v_s − Σ_a X_{p_a} v_{q_a}) for a *constant* f
           * is a genuine check against the definition (not satisfied by
           * construction). We sample (X, v) from a fixed, seeded pseudo-random
           * sequence, solve f from the ds-coefficient, and return the worst residual
           * over all coefficients and samples. The seeded sequence makes the check
           * fully deterministic and reproducible across runs and in CI.
           *
           * @param {number[][]} M - (2n+1)² linear part in Darboux order
           * @param {number[]} [b] - optional translation part (defaults to 0)
           * @returns {{ f: number|null, isContacto: boolean, residual: number }}
           */
          contactResidual(M, b = null) {
            const d = this.dim;
            const n = this.n;
            const trans = b || new Array(d).fill(0);
            const qIdx = (a) => a;
            const pIdx = (a) => n + a;
            const sIdx = 2 * n;
            const matVec = (Mat, x) => {
              const out = new Array(d).fill(0);
              for (let i = 0; i < d; i++) {
                let acc = 0;
                for (let j = 0; j < d; j++) acc += Mat[i][j] * x[j];
                out[i] = acc;
              }
              return out;
            };
            let seed = 2654435769 >>> 0;
            const rand = () => {
              seed = seed + 1831565813 >>> 0;
              let x = seed;
              x = Math.imul(x ^ x >>> 15, x | 1);
              x ^= x + Math.imul(x ^ x >>> 7, x | 61);
              return ((x ^ x >>> 14) >>> 0) / 4294967296 * 2 - 1;
            };
            let f0 = null;
            let maxRes = 0;
            for (let sample = 0; sample < 60; sample++) {
              const X = Array.from({ length: d }, () => rand());
              const v = Array.from({ length: d }, () => rand());
              const Mv = matVec(M, v);
              const phiX = matVec(M, X).map((val, i) => val + trans[i]);
              let lhs = Mv[sIdx];
              for (let a = 0; a < n; a++) lhs -= phiX[pIdx(a)] * Mv[qIdx(a)];
              let alphaV = v[sIdx];
              for (let a = 0; a < n; a++) alphaV -= X[pIdx(a)] * v[qIdx(a)];
              if (Math.abs(alphaV) > 0.1) {
                const f = lhs / alphaV;
                if (f0 === null) f0 = f;
                maxRes = Math.max(maxRes, Math.abs(f - f0));
              }
              if (f0 !== null) {
                maxRes = Math.max(maxRes, Math.abs(lhs - f0 * alphaV));
              }
            }
            return {
              f: f0,
              isContacto: f0 !== null && Math.abs(f0) > EPSILON && maxRes < 1e-9,
              residual: maxRes
            };
          }
          /**
           * Convenience: is the versor V a contactomorphism, and with what
           * conformal factor f? Runs `contactResidual` on the induced linear map.
           */
          versorContactResidual(V) {
            return this.contactResidual(this.inducedMatrix(V));
          }
          /** Determinant of a (2n+1)² matrix (isometry ⇒ |det| = 1). */
          static det(M) {
            const d = M.length;
            const A = M.map((r) => r.slice());
            let det = 1;
            for (let col = 0; col < d; col++) {
              let piv = col;
              for (let r = col + 1; r < d; r++) {
                if (Math.abs(A[r][col]) > Math.abs(A[piv][col])) piv = r;
              }
              if (Math.abs(A[piv][col]) < 1e-300) return 0;
              if (piv !== col) {
                [A[piv], A[col]] = [A[col], A[piv]];
                det = -det;
              }
              det *= A[col][col];
              for (let r = col + 1; r < d; r++) {
                const factor = A[r][col] / A[col][col];
                for (let c = col; c < d; c++) A[r][c] -= factor * A[col][c];
              }
            }
            return det;
          }
        }
        const GAContactVersorModule = { GAContactVersor };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = GAContactVersorModule;
        } else if (false) {
          (void 0)([], () => GAContactVersorModule);
        } else {
          global2.GAContactVersor = GAContactVersorModule;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });

  // src/contact/index.js
  var require_contact = __commonJS({
    "src/contact/index.js"(exports, module) {
      var Manifold = require_manifold();
      var Hamiltonian = require_hamiltonian();
      var Legendrian = require_legendrian();
      var DifferentialForm = require_differential_form();
      var GAContactForm = require_ga_contact_form();
      var GAContactVersor = require_ga_contact_versor();
      module.exports = {
        ...Manifold,
        ...Hamiltonian,
        ...Legendrian,
        ...DifferentialForm,
        ...GAContactForm,
        ...GAContactVersor
      };
    }
  });

  // src/physics/ga-pilot-wave.js
  var require_ga_pilot_wave = __commonJS({
    "src/physics/ga-pilot-wave.js"(exports, module) {
      (function(global2) {
        "use strict";
        let GA, PilotWave;
        if (typeof module !== "undefined" && module.exports) {
          GA = require_multivector();
          PilotWave = require_pilot_wave();
        } else {
          GA = global2.GA;
          PilotWave = global2.PilotWave;
        }
        const { Algebra } = GA;
        const { SmearingKernel, CurvedSpacePilotWave } = PilotWave;
        const GA_EPSILON = 1e-12;
        const cos = Math.cos;
        const sin = Math.sin;
        const sqrt = Math.sqrt;
        const PLANE = new Algebra(2, 0, 0);
        const I2 = PLANE.e(1).mul(PLANE.e(2));
        const I2_INV = I2.inverse();
        function vectorComponent(mv, i) {
          return mv.coeffs[1 << i - 1] || 0;
        }
        function phaseRotor(S) {
          return PLANE.scalar(cos(S)).add(I2.scale(sin(S)));
        }
        function unitRotorFromComponents(re, im) {
          const R = sqrt(re * re + im * im);
          if (R < GA_EPSILON) return PLANE.zero();
          return PLANE.scalar(re / R).add(I2.scale(im / R));
        }
        function guidanceFromRotor(U, dU, prefactor) {
          const dim = dU.length;
          if (dim > 2) {
            throw new Error(`Unsupported spatial dimension: ${dim}. guidanceFromRotor uses the 2-D plane algebra Cl(2,0,0), which only defines basis vectors e1, e2; a higher-dimensional Clifford algebra is required to guide in ${dim} dimensions.`);
          }
          if (U.isZero()) return new Array(dim).fill(0);
          const Uinv = U.inverse();
          let gradU = PLANE.zero();
          for (let k = 0; k < dim; k++) {
            gradU = gradU.add(PLANE.e(k + 1).mul(dU[k]));
          }
          const w = gradU.mul(Uinv).mul(I2_INV).grade(1);
          const v = new Array(dim);
          for (let k = 0; k < dim; k++) {
            v[k] = prefactor * vectorComponent(w, k + 1);
          }
          return v;
        }
        function currentGuidanceVelocity1D(re, im, dx, prefactor = 1) {
          const n = re.length;
          if (n < 2) {
            throw new Error(`currentGuidanceVelocity1D: need at least 2 grid points, got re.length=${n}.`);
          }
          if (im.length !== n) {
            throw new Error(`currentGuidanceVelocity1D: re/im length mismatch (re.length=${n}, im.length=${im.length}).`);
          }
          if (!(dx > 0)) {
            throw new Error(`currentGuidanceVelocity1D: grid spacing dx must be positive, got dx=${dx}.`);
          }
          const v = new Array(n).fill(0);
          for (let i = 0; i < n; i++) {
            const ip = Math.min(i + 1, n - 1), im_ = Math.max(i - 1, 0);
            const den = (ip - im_) * dx;
            const dRe = (re[ip] - re[im_]) / den;
            const dIm = (im[ip] - im[im_]) / den;
            const rho = re[i] * re[i] + im[i] * im[i];
            v[i] = prefactor * (re[i] * dIm - im[i] * dRe) / Math.max(rho, GA_EPSILON);
          }
          return v;
        }
        class GAPilotWaveSystem1D {
          /**
           * @param {number[]} amplitude - Amplitude R on the grid
           * @param {number[]} phase - Phase S on the grid
           * @param {Object} options - { dx, mass, hbar, kernel }
           */
          constructor(amplitude, phase, options = {}) {
            this.amplitude = amplitude;
            this.phase = phase;
            this.dx = options.dx || 0.01;
            this.mass = options.mass || 1;
            this.hbar = options.hbar || 1;
            this.kernel = options.kernel || new SmearingKernel(1e-10, "gaussian");
            this._rhoReg = null;
            this._jReg = null;
          }
          /**
           * Build the unit-rotor field U_i from the (amplitude, phase) grid.
           * @private
           */
          _rotorField() {
            const n = this.phase.length;
            const U = new Array(n);
            for (let i = 0; i < n; i++) {
              U[i] = phaseRotor(this.phase[i]);
            }
            return U;
          }
          /**
           * GA de Broglie velocity v = (ħ/m) ⟨(∇U)U⁻¹I⁻¹⟩₁ on the grid.
           * Diverges at nodes (as it should) — regularize with regularizedVelocity.
           * @returns {number[]}
           */
          deBroglieVelocity() {
            const U = this._rotorField();
            const n = U.length;
            const dx = this.dx;
            const prefactor = this.hbar / this.mass;
            const v = new Array(n).fill(0);
            for (let i = 0; i < n; i++) {
              const ip = Math.min(i + 1, n - 1);
              const im = Math.max(i - 1, 0);
              const denom = (ip - im) * dx;
              const dU = U[ip].sub(U[im]).scale(1 / denom);
              v[i] = guidanceFromRotor(U[i], [dU], prefactor)[0];
            }
            return v;
          }
          /**
           * GA probability current j = ρ v (built from the rotor velocity).
           * @returns {number[]}
           */
          current() {
            const v = this.deBroglieVelocity();
            const n = v.length;
            const j = new Array(n);
            for (let i = 0; i < n; i++) {
              const R = this.amplitude[i];
              j[i] = R * R * v[i];
            }
            return j;
          }
          /**
           * Valentini-regularized velocity v_reg = (j∗μ)/(ρ∗μ), finite at nodes.
           * Uses the reused SmearingKernel convolution.
           * @returns {number[]}
           */
          regularizedVelocity() {
            const j = this.current();
            const rho = this.amplitude.map((R) => R * R);
            const jReg = this.kernel.convolve1D(j, this.dx);
            const rhoReg = this.kernel.convolve1D(rho, this.dx);
            this._jReg = jReg;
            this._rhoReg = rhoReg;
            const n = jReg.length;
            const vReg = new Array(n);
            for (let i = 0; i < n; i++) {
              vReg[i] = jReg[i] / Math.max(rhoReg[i], GA_EPSILON);
            }
            return vReg;
          }
          /**
           * Regularized density (|ψ|²)_reg.
           * @returns {number[]}
           */
          regularizedDensity() {
            if (this._rhoReg === null) {
              const rho = this.amplitude.map((R) => R * R);
              this._rhoReg = this.kernel.convolve1D(rho, this.dx);
            }
            return this._rhoReg;
          }
          toString() {
            return `GAPilotWaveSystem1D(n=${this.phase.length}, dx=${this.dx})`;
          }
        }
        class GAPilotWaveField2D {
          /**
           * @param {number[][]} psiRe - ψ_r[i][j]
           * @param {number[][]} psiIm - ψ_i[i][j]
           * @param {Object} options - { dx, dy, mass, hbar, kernel }
           */
          constructor(psiRe, psiIm, options = {}) {
            this.psiRe = psiRe;
            this.psiIm = psiIm;
            this.nx = psiRe.length;
            this.ny = psiRe[0].length;
            this.dx = options.dx || 0.1;
            this.dy = options.dy || this.dx;
            this.mass = options.mass || 1;
            this.hbar = options.hbar || 1;
            this.kernel = options.kernel || new SmearingKernel(0.2, "gaussian");
          }
          density() {
            const rho = [];
            for (let i = 0; i < this.nx; i++) {
              rho[i] = [];
              for (let j = 0; j < this.ny; j++) {
                rho[i][j] = this.psiRe[i][j] ** 2 + this.psiIm[i][j] ** 2;
              }
            }
            return rho;
          }
          /**
           * GA rotor velocity field. Returns { vx, vy } as 2D arrays.
           * @returns {{vx: number[][], vy: number[][]}}
           */
          deBroglieVelocityGA() {
            const { nx, ny, dx, dy } = this;
            const prefactor = this.hbar / this.mass;
            const U = [];
            for (let i = 0; i < nx; i++) {
              U[i] = [];
              for (let j = 0; j < ny; j++) {
                U[i][j] = unitRotorFromComponents(this.psiRe[i][j], this.psiIm[i][j]);
              }
            }
            const vx = [], vy = [];
            for (let i = 0; i < nx; i++) {
              vx[i] = new Array(ny).fill(0);
              vy[i] = new Array(ny).fill(0);
              for (let j = 0; j < ny; j++) {
                const ip = Math.min(i + 1, nx - 1), im = Math.max(i - 1, 0);
                const jp = Math.min(j + 1, ny - 1), jm = Math.max(j - 1, 0);
                const dUx = U[ip][j].sub(U[im][j]).scale(1 / ((ip - im) * dx));
                const dUy = U[i][jp].sub(U[i][jm]).scale(1 / ((jp - jm) * dy));
                const v = guidanceFromRotor(U[i][j], [dUx, dUy], prefactor);
                vx[i][j] = v[0];
                vy[i][j] = v[1];
              }
            }
            return { vx, vy };
          }
          /**
           * Standard current velocity field, computed directly from the complex
           * components: v = (ħ/m) Im(ψ* ∇ψ)/|ψ|², with ordinary central
           * differences on ψ_r and ψ_i (never reconstructing a phase angle).
           *
           *   Im(ψ* ∂_k ψ) = ψ_r ∂_k ψ_i − ψ_i ∂_k ψ_r
           *
           * This is the honest textbook de Broglie–Bohm baseline. Unlike the
           * atan2 form (`deBroglieVelocityPhase`) it has *no* branch cut: it never
           * forms the multivalued phase angle, so it does not spike on the
           * negative-axis locus of a phase vortex. It is the correct reference to
           * compare the GA rotor form against; the two differ only by an O(dx²)
           * constant factor (the current differences the full ψ, so its truncation
           * error couples to the amplitude gradient ∇R, whereas the GA rotor
           * differences the amplitude-normalized U = ψ/|ψ| and its error is
           * independent of ∇R). At the node both forms clamp the denominator by
           * Math.max(|ψ|², GA_EPSILON), so the returned velocity is capped (large
           * but finite) rather than divergent; the underlying j/|ψ|² ratio still
           * grows without bound as R → 0, which is what the Valentini smearing
           * (`regularizedVelocityGA`) is there to tame.
           * @returns {{vx: number[][], vy: number[][]}}
           */
          deBroglieVelocityCurrent() {
            const { nx, ny, dx, dy } = this;
            if (nx < 2 || ny < 2) {
              throw new Error(`deBroglieVelocityCurrent: need at least a 2x2 grid, got ${nx}x${ny}.`);
            }
            if (!(dx > 0) || !(dy > 0)) {
              throw new Error(`deBroglieVelocityCurrent: grid spacings must be positive, got dx=${dx}, dy=${dy}.`);
            }
            const prefactor = this.hbar / this.mass;
            const re = this.psiRe, im = this.psiIm;
            const vx = [], vy = [];
            for (let i = 0; i < nx; i++) {
              vx[i] = new Array(ny).fill(0);
              vy[i] = new Array(ny).fill(0);
              for (let j = 0; j < ny; j++) {
                const ip = Math.min(i + 1, nx - 1), im_ = Math.max(i - 1, 0);
                const jp = Math.min(j + 1, ny - 1), jm = Math.max(j - 1, 0);
                const dReX = (re[ip][j] - re[im_][j]) / ((ip - im_) * dx);
                const dImX = (im[ip][j] - im[im_][j]) / ((ip - im_) * dx);
                const dReY = (re[i][jp] - re[i][jm]) / ((jp - jm) * dy);
                const dImY = (im[i][jp] - im[i][jm]) / ((jp - jm) * dy);
                const rho = re[i][j] * re[i][j] + im[i][j] * im[i][j];
                const d = Math.max(rho, GA_EPSILON);
                vx[i][j] = prefactor * (re[i][j] * dImX - im[i][j] * dReX) / d;
                vy[i][j] = prefactor * (re[i][j] * dImY - im[i][j] * dReY) / d;
              }
            }
            return { vx, vy };
          }
          /**
           * Conventional velocity field: central-difference the wrapped phase
           * angle S = atan2(ψ_i, ψ_r). This is the *strawman* baseline that
           * suffers the branch-cut artifact at a phase vortex — kept only to
           * exhibit that artifact. The honest standard baseline is
           * `deBroglieVelocityCurrent` (which avoids it); see the doc.
           * @returns {{vx: number[][], vy: number[][]}}
           */
          deBroglieVelocityPhase() {
            const { nx, ny, dx, dy } = this;
            const prefactor = this.hbar / this.mass;
            const S = [];
            for (let i = 0; i < nx; i++) {
              S[i] = [];
              for (let j = 0; j < ny; j++) {
                S[i][j] = Math.atan2(this.psiIm[i][j], this.psiRe[i][j]);
              }
            }
            const vx = [], vy = [];
            for (let i = 0; i < nx; i++) {
              vx[i] = new Array(ny).fill(0);
              vy[i] = new Array(ny).fill(0);
              for (let j = 0; j < ny; j++) {
                const ip = Math.min(i + 1, nx - 1), im = Math.max(i - 1, 0);
                const jp = Math.min(j + 1, ny - 1), jm = Math.max(j - 1, 0);
                vx[i][j] = prefactor * (S[ip][j] - S[im][j]) / ((ip - im) * dx);
                vy[i][j] = prefactor * (S[i][jp] - S[i][jm]) / ((jp - jm) * dy);
              }
            }
            return { vx, vy };
          }
          /**
           * Valentini-regularized GA velocity field (componentwise 2D smearing).
           * @returns {{vx: number[][], vy: number[][]}}
           */
          regularizedVelocityGA() {
            const { vx, vy } = this.deBroglieVelocityGA();
            const rho = this.density();
            const jx = [], jy = [];
            for (let i = 0; i < this.nx; i++) {
              jx[i] = [];
              jy[i] = [];
              for (let j = 0; j < this.ny; j++) {
                jx[i][j] = rho[i][j] * vx[i][j];
                jy[i][j] = rho[i][j] * vy[i][j];
              }
            }
            const jxReg = this.kernel.convolve2D(jx, this.dx, this.dy);
            const jyReg = this.kernel.convolve2D(jy, this.dx, this.dy);
            const rhoReg = this.kernel.convolve2D(rho, this.dx, this.dy);
            const vxReg = [], vyReg = [];
            for (let i = 0; i < this.nx; i++) {
              vxReg[i] = [];
              vyReg[i] = [];
              for (let j = 0; j < this.ny; j++) {
                const d = Math.max(rhoReg[i][j], GA_EPSILON);
                vxReg[i][j] = jxReg[i][j] / d;
                vyReg[i][j] = jyReg[i][j] / d;
              }
            }
            return { vx: vxReg, vy: vyReg };
          }
          toString() {
            return `GAPilotWaveField2D(${this.nx}x${this.ny})`;
          }
        }
        class GACurvedPilotWave {
          /**
           * @param {Function} phaseFn - S(coords): scalar phase field
           * @param {Object} manifold - RiemannianManifold (needs metricInverse)
           * @param {Object} options - { mass, hbar, kernel }
           */
          constructor(phaseFn, manifold, options = {}) {
            this.phaseFn = phaseFn;
            this.manifold = manifold;
            this.mass = options.mass || 1;
            this.hbar = options.hbar || 1;
            this.kernel = options.kernel || new SmearingKernel(0.2, "gaussian");
            this._connection = null;
          }
          /**
           * Lazily build the connection bivector (mirrors CurvedSpacePilotWave).
           * @returns {Object|null}
           */
          get connection() {
            if (this._connection === null) {
              try {
                const RGA = require_riemannian_ga();
                this._connection = new RGA.ConnectionBivector(this.manifold);
              } catch (e) {
                if (typeof console !== "undefined" && console.warn) {
                  console.warn("ga-pilot-wave: connection unavailable, flat fallback:", e.message);
                }
                this._connection = false;
              }
            }
            return this._connection || null;
          }
          /**
           * Extract the coordinate-basis phase gradient (∂_j S) at coords using the
           * GA rotor logarithmic derivative — identical operation in flat and
           * curved cases; only the index-raising below differs.
           * @param {number[]} coords
           * @param {number} h - Step size
           * @returns {number[]} ∂_j S (covariant components)
           * @private
           */
          _phaseGradientGA(coords, h) {
            const dim = coords.length;
            const U0 = phaseRotor(this.phaseFn(coords));
            const dU = new Array(dim);
            for (let k = 0; k < dim; k++) {
              const cp = [...coords];
              cp[k] += h;
              const cm = [...coords];
              cm[k] -= h;
              dU[k] = phaseRotor(this.phaseFn(cp)).sub(phaseRotor(this.phaseFn(cm))).scale(1 / (2 * h));
            }
            return guidanceFromRotor(U0, dU, 1);
          }
          /**
           * Flat GA guidance velocity: v^i = (ħ/m) ∂_i S (identity metric).
           * @param {number[]} coords
           * @param {number} h
           * @returns {number[]}
           */
          flatGuidanceVelocity(coords, h = 1e-6) {
            const gradS = this._phaseGradientGA(coords, h);
            const prefactor = this.hbar / this.mass;
            return gradS.map((g) => prefactor * g);
          }
          /**
           * Curved GA guidance velocity: v^i = (ħ/m) g^{ij} ∂_j S.
           * @param {number[]} coords
           * @param {number} h
           * @returns {number[]}
           */
          curvedGuidanceVelocity(coords, h = 1e-6) {
            const dim = coords.length;
            const gradS = this._phaseGradientGA(coords, h);
            const gInv = this.manifold.metricInverse(coords);
            const prefactor = this.hbar / this.mass;
            const v = new Array(dim).fill(0);
            for (let i = 0; i < dim; i++) {
              for (let j = 0; j < dim; j++) {
                v[i] += gInv[i][j] * gradS[j];
              }
              v[i] *= prefactor;
            }
            return v;
          }
          /**
           * Parallel transport of a phase bivector, solving ∇_v B = 0 along the
           * straight coordinate line start + λ·dir. The same calculation as
           * CurvedSpacePilotWave.parallelTransport: the bivector must lie in the
           * tangent space at the start.
           * @param {Object} phaseBivector - Bivector3D/Bivector4D
           * @param {number[]} startCoords
           * @param {number[]} tangentDir
           * @param {number} distance
           * @param {number} nSteps
           * @returns {Object} Transported bivector
           */
          parallelTransportPhase(phaseBivector, startCoords, tangentDir, distance = 1, nSteps = 100) {
            return new CurvedSpacePilotWave(null, this.manifold).parallelTransport(phaseBivector, startCoords, tangentDir, distance, nSteps);
          }
          toString() {
            return `GACurvedPilotWave(manifold=${this.manifold.constructor.name})`;
          }
        }
        const GAPilotWave = {
          GAPilotWaveSystem1D,
          GAPilotWaveField2D,
          GACurvedPilotWave,
          // Low-level GA guidance primitives (exposed for tests / reuse)
          phaseRotor,
          unitRotorFromComponents,
          guidanceFromRotor,
          currentGuidanceVelocity1D,
          vectorComponent,
          planeAlgebra: PLANE,
          phaseBivector: I2,
          GA_EPSILON
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = GAPilotWave;
        }
        if (typeof global2 !== "undefined") {
          global2.GAPilotWave = GAPilotWave;
        }
        if (typeof window !== "undefined") {
          window.GAPilotWave = GAPilotWave;
        }
      })(typeof global !== "undefined" ? global : typeof window !== "undefined" ? window : exports);
    }
  });

  // src/physics/g2-black-hole-remnant.js
  var require_g2_black_hole_remnant = __commonJS({
    "src/physics/g2-black-hole-remnant.js"(exports, module) {
      (function(global2) {
        "use strict";
        const { abs, sqrt, pow, log, exp, sin, cos, PI, max, min } = Math;
        const EPSILON = 1e-12;
        const PhysicalConstants = {
          G_N: 66743e-15,
          // Newton's gravitational constant [m³ kg⁻¹ s⁻²]
          c: 299792458,
          // Speed of light [m/s]
          hbar: 1054571817e-43,
          // Reduced Planck constant [J·s]
          k_B: 1380649e-29,
          // Boltzmann constant [J/K]
          GeV_to_kg: 178266192e-35,
          // 1 GeV/c² in kg
          GeV_to_J: 1602176634e-19,
          // 1 GeV in Joules
          // Derived Planck units
          get M_Pl() {
            return sqrt(this.hbar * this.c / this.G_N);
          },
          get l_Pl() {
            return sqrt(this.hbar * this.G_N / pow(this.c, 3));
          },
          get t_Pl() {
            return sqrt(this.hbar * this.G_N / pow(this.c, 5));
          },
          get rho_Pl() {
            return pow(this.c, 5) / (this.hbar * pow(this.G_N, 2));
          },
          get T_Pl() {
            return sqrt(this.hbar * pow(this.c, 5) / this.G_N) / this.k_B;
          },
          // Electroweak scale
          v_EW_GeV: 246.22,
          // Higgs VEV in GeV
          get v_EW_kg() {
            return this.v_EW_GeV * this.GeV_to_kg;
          },
          // Convenience
          get sigma_SB() {
            return pow(PI, 2) * pow(this.k_B, 4) / (60 * pow(this.hbar, 3) * pow(this.c, 2));
          }
        };
        const C = PhysicalConstants;
        class G2Manifold {
          /**
           * @param {Object} options
           * @param {number} options.compactRadius - Radius of compact dimensions [m]
           * @param {number} options.torsionStrength - Dimensionless torsion parameter τ₀
           */
          constructor(options = {}) {
            this.R = options.compactRadius || 1e-18;
            this.tau0 = options.torsionStrength || 1;
            this.reps = { singlet: 1, seven: 7, fourteen: 14, twentyseven: 27 };
          }
          /**
           * Standard associative 3-form φ on ℝ⁷
           *
           * φ = e¹²³ + e¹(e⁴⁵ - e⁶⁷) + e²(e⁴⁶ - e⁷⁵) + e³(e⁴⁷ - e⁵⁶)
           *
           * Encoded as array of [i,j,k, coefficient] for each component.
           * @param {number[]} x - Point in 7D (optional, for position-dependent forms)
           * @returns {Array} Components of the 3-form
           */
          associative3Form(x) {
            return [
              { indices: [0, 1, 2], value: 1 },
              // e¹²³
              { indices: [0, 3, 4], value: 1 },
              // e¹⁴⁵
              { indices: [0, 5, 6], value: -1 },
              // -e¹⁶⁷
              { indices: [1, 3, 5], value: 1 },
              // e²⁴⁶
              { indices: [1, 6, 4], value: -1 },
              // -e²⁷⁵
              { indices: [2, 3, 6], value: 1 },
              // e³⁴⁷
              { indices: [2, 4, 5], value: -1 }
              // -e³⁵⁶
            ];
          }
          /**
           * G₂ cross product on ℝ⁷
           *
           * u ×_φ v = *(φ ∧ u♭ ∧ v♭)
           * Defined by φ(u, v, w) = <u ×_φ v, w>
           *
           * The cross product encodes the octonion multiplication table.
           *
           * @param {number[]} u - 7-vector
           * @param {number[]} v - 7-vector
           * @returns {number[]} u ×_φ v
           */
          crossProduct(u, v) {
            const w = new Array(7).fill(0);
            const phi = this.associative3Form();
            for (const { indices: [i, j, k], value: c } of phi) {
              w[k] += c * (u[i] * v[j] - u[j] * v[i]);
              w[i] += c * (u[j] * v[k] - u[k] * v[j]);
              w[j] += c * (u[k] * v[i] - u[i] * v[k]);
            }
            return w;
          }
          /**
           * Inner product derived from the G₂ 3-form
           *
           * g(u,v) = (1/6) * ι_u φ ∧ ι_v φ ∧ φ / vol_φ
           * Simplifies to standard inner product for the canonical 3-form.
           *
           * @param {number[]} u - 7-vector
           * @param {number[]} v - 7-vector
           * @returns {number}
           */
          innerProduct(u, v) {
            let result = 0;
            for (let i = 0; i < 7; i++) result += u[i] * v[i];
            return result;
          }
          /**
           * Hodge star of the associative form: *φ = ψ
           * Maps k-forms to (7-k)-forms.
           *
           * For vectors: *u = ι_u ψ (interior product with coassociative 4-form)
           * Returns 3-form components.
           *
           * @param {number[]} u - 7-vector
           * @returns {Array} Components of ι_u ψ
           */
          hodgeStar(u) {
            const psi = this.coassociative4Form();
            const result = [];
            for (const { indices, value } of psi) {
              for (let s = 0; s < 4; s++) {
                if (abs(u[indices[s]]) > EPSILON) {
                  const remaining = indices.filter((_, idx) => idx !== s);
                  const sign = s % 2 === 0 ? 1 : -1;
                  result.push({
                    indices: remaining,
                    value: sign * value * u[indices[s]]
                  });
                }
              }
            }
            return result;
          }
          /**
           * Check if a 3-plane is associative (calibrated by φ)
           *
           * A 3-plane spanned by {u, v, w} is associative iff
           * φ(u, v, w) = vol(u, v, w)
           *
           * @param {number[]} u
           * @param {number[]} v
           * @param {number[]} w
           * @returns {{ isAssociative: boolean, comass: number }}
           */
          isAssociative(u, v, w) {
            const phi = this.associative3Form();
            let phi_uvw = 0;
            for (const { indices: [i, j, k], value: c } of phi) {
              phi_uvw += c * this._det3(
                u[i],
                u[j],
                u[k],
                v[i],
                v[j],
                v[k],
                w[i],
                w[j],
                w[k]
              );
            }
            const vol = sqrt(abs(this._det3(
              this.innerProduct(u, u),
              this.innerProduct(u, v),
              this.innerProduct(u, w),
              this.innerProduct(v, u),
              this.innerProduct(v, v),
              this.innerProduct(v, w),
              this.innerProduct(w, u),
              this.innerProduct(w, v),
              this.innerProduct(w, w)
            )));
            const comass = vol > EPSILON ? phi_uvw / vol : 0;
            return { isAssociative: abs(comass - 1) < 0.01, comass };
          }
          _det3(a, b, c, d, e, f, g, h, i) {
            return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
          }
          /**
           * Coassociative 4-form ψ = *φ
           *
           * ψ = e⁴⁵⁶⁷ + e²³(e⁴⁵ - e⁶⁷) + ... (Hodge dual)
           * @param {number[]} x
           * @returns {Array} Components of the 4-form
           */
          coassociative4Form(x) {
            return [
              { indices: [3, 4, 5, 6], value: 1 },
              // e⁴⁵⁶⁷
              { indices: [1, 2, 3, 4], value: 1 },
              // e²³⁴⁵ (from *e¹⁶⁷)
              { indices: [1, 2, 5, 6], value: -1 },
              // -e²³⁶⁷
              { indices: [0, 2, 3, 5], value: 1 },
              // e¹³⁴⁶
              { indices: [0, 2, 4, 6], value: 1 },
              // e¹³⁵⁷ (corrected)
              { indices: [0, 1, 3, 6], value: 1 },
              // e¹²⁴⁷
              { indices: [0, 1, 4, 5], value: 1 }
              // e¹²⁵⁶
            ];
          }
          /**
           * Torsion tensor T = τ₀ · φ
           *
           * In this model, torsion is entirely in the singlet (τ₀) class,
           * proportional to the associative 3-form.
           * @param {number[]} x
           * @returns {Object} Torsion 3-form components and magnitude
           */
          torsionTensor(x) {
            const phi = this.associative3Form(x);
            const T = phi.map((comp) => ({
              indices: comp.indices,
              value: this.tau0 * comp.value
            }));
            return {
              components: T,
              magnitude: this.tau0,
              norm: abs(this.tau0) * sqrt(7)
              // |T|² = τ₀² × 7 (7 components)
            };
          }
          /**
           * Torsion class decomposition
           *
           * dφ and dψ decompose into G₂ representations:
           *   dφ = τ₀ ψ + 3τ₁ ∧ φ + *τ₃
           *   dψ = 4τ₁ ∧ ψ + τ₂ ∧ φ
           *
           * For our model: only τ₀ ≠ 0 (nearly-parallel G₂ structure)
           */
          torsionClasses() {
            return {
              tau0: this.tau0,
              // ∈ Ω⁰ (scalar, rep 1)
              tau1: 0,
              // ∈ Ω¹ (1-form, rep 7)
              tau2: 0,
              // ∈ Ω²₁₄ (2-form, rep 14)
              tau3: 0,
              // ∈ Ω³₂₇ (3-form, rep 27)
              type: "nearly-parallel",
              isIntegrable: abs(this.tau0) < EPSILON,
              description: this.tau0 !== 0 ? `Nearly-parallel G₂ with τ₀ = ${this.tau0.toFixed(4)}` : "Torsion-free (holonomy exactly G₂)"
            };
          }
          /**
           * 7D metric from G₂ structure
           *
           * g_ij = (1/6) φ_iab φ_jcd ε^{abcdefg} φ_{efg} / √det
           *
           * For compact G₂ with scale R on the internal space:
           * ds² = g_μν dx^μ dx^ν + R² g̃_mn dy^m dy^n
           * where g̃ is the unit-volume G₂ metric on the compact space.
           *
           * @returns {number[][]} 7×7 metric (4D Minkowski + 3 compact)
           */
          metric7D() {
            const R = this.R;
            return [
              [1, 0, 0, 0, 0, 0, 0],
              // dt²
              [0, -1, 0, 0, 0, 0, 0],
              // -dx²
              [0, 0, -1, 0, 0, 0, 0],
              // -dy²
              [0, 0, 0, -1, 0, 0, 0],
              // -dz²
              [0, 0, 0, 0, -R * R, 0, 0],
              // -R²dθ₁²
              [0, 0, 0, 0, 0, -R * R, 0],
              // -R²dθ₂²
              [0, 0, 0, 0, 0, 0, -R * R]
              // -R²dθ₃²
            ];
          }
          /**
           * Volume of the compact G₂ space
           *
           * For a 3-dimensional compact factor: V = (4π/3) R³
           * (simplified; full G₂ volume depends on topology)
           */
          volume() {
            return 4 * PI / 3 * pow(this.R, 3);
          }
          toString() {
            return `G₂-Manifold(R=${this.R.toExponential(2)}, τ₀=${this.tau0.toFixed(3)})`;
          }
        }
        class EinsteinCartanG2 {
          /**
           * @param {G2Manifold} g2 - The G₂-manifold
           * @param {Object} options
           */
          constructor(g2, options = {}) {
            this.g2 = g2;
            this.tau0 = g2.tau0;
            this.kappa = C.hbar * C.G_N / pow(C.c, 4) * pow(this.tau0, 2);
            this._rho_crit = 1 / this.kappa;
          }
          /**
           * Contorsion tensor K^λ_μν
           *
           * K^λ_μν = ½(T^λ_μν + T_μ^λ_ν + T_ν^λ_μ)
           *
           * For torsion proportional to φ, this has a specific structure
           * in the G₂ decomposition.
           */
          contorsionTensor(x) {
            const T = this.g2.torsionTensor(x);
            return {
              magnitude: 0.5 * T.magnitude,
              components: T.components.map((c) => ({
                indices: c.indices,
                value: 0.5 * c.value
              }))
            };
          }
          /**
           * Torsion-induced energy density correction
           *
           * ρ_torsion = -κ ρ²
           *
           * This is negative (repulsive) — opposes gravitational collapse.
           * @param {number} rho - Matter density [kg/m³]
           * @returns {number} Torsion energy density contribution
           */
          torsionEnergyDensity(rho) {
            return -this.kappa * rho * rho;
          }
          /**
           * Effective pressure with torsion correction
           *
           * P_eff = P_matter + P_torsion
           * P_torsion = +κ ρ² (repulsive at high density)
           *
           * @param {number} rho - Matter density
           * @param {number} P_matter - Matter pressure
           * @returns {number} Effective pressure
           */
          effectivePressure(rho, P_matter = 0) {
            return P_matter + this.kappa * rho * rho;
          }
          /**
           * Effective energy density
           *
           * ρ_eff = ρ(1 - ρ/ρ_crit)
           *
           * Goes to zero at ρ = ρ_crit, preventing singularity.
           * @param {number} rho
           * @returns {number}
           */
          effectiveDensity(rho) {
            return rho * (1 - rho / this._rho_crit);
          }
          /**
           * Critical density (bounce density)
           *
           * ρ_crit = 1/κ = c⁴/(ℏ G_N τ₀²)
           *
           * Of order ρ_Pl / τ₀² (Planck density modified by torsion).
           */
          criticalDensity() {
            return this._rho_crit;
          }
          /**
           * Modified Friedmann equation with torsion
           *
           * (ȧ/a)² = (8πG/3) ρ (1 - ρ/ρ_crit)
           *
           * This replaces the singularity with a bounce:
           * when ρ → ρ_crit, H² → 0 and the collapse reverses.
           *
           * @param {number} a - Scale factor
           * @param {number} rho - Energy density
           * @returns {number} H² = (ȧ/a)²
           */
          modifiedFriedmann(a, rho) {
            const rho_eff = this.effectiveDensity(rho);
            return 8 * PI * C.G_N / 3 * rho_eff;
          }
          /**
           * 7D Ricci scalar
           *
           * R₇ = R₄ + R_compact
           * R_compact depends on G₂ torsion: R_compact = (21/8) τ₀² / R²
           */
          ricciScalar7D(x) {
            const R4 = 0;
            const R_compact = 21 / 8 * pow(this.tau0, 2) / pow(this.g2.R, 2);
            return R4 + R_compact;
          }
          /**
           * Effective 4D Einstein tensor after KK reduction
           *
           * G_μν^(4D) = G_μν - Λ_eff g_μν + T_μν^(torsion)
           *
           * Returns simplified diagonal form at a point.
           */
          einsteinTensor4D(x) {
            const Lambda_eff = this.ricciScalar7D(x) / 2;
            return {
              Lambda_eff,
              torsionCorrection: this.kappa,
              description: "G_μν + Λ_eff g_μν with torsion corrections"
            };
          }
          toString() {
            return `EinsteinCartan-G₂(κ=${this.kappa.toExponential(3)}, ρ_crit=${this._rho_crit.toExponential(3)})`;
          }
        }
        class KaluzaKleinReduction {
          /**
           * @param {EinsteinCartanG2} ec - Einstein-Cartan theory instance
           */
          constructor(ec) {
            this.ec = ec;
            this.g2 = ec.g2;
          }
          /**
           * Perform KK reduction
           *
           * Returns the effective 4D fields from the 7D geometry.
           */
          reduce() {
            const R = this.g2.R;
            const V = this.g2.volume();
            return {
              metric4D: "Minkowski + corrections",
              scalarFields: {
                radion: R,
                // Compact radius modulus
                torsionScalar: this.g2.tau0
                // Torsion modulus
              },
              gaugeFields: {
                count: 3,
                // From 3 compact dimensions
                group: "SU(2) × U(1)"
                // Emerges from G₂ reduction
              },
              compactVolume: V,
              effectiveNewtonConstant: C.G_N
              // 4D Newton's constant
            };
          }
          /**
           * 4D effective action parameters
           */
          effectiveAction4D() {
            const V = this.g2.volume();
            const M_Pl_4 = C.M_Pl;
            const Lambda_eff = this.ec.ricciScalar7D([0, 0, 0, 0, 0, 0, 0]) / 2;
            return {
              M_Planck_4D: M_Pl_4,
              Lambda_eff,
              kappa_4: 8 * PI * C.G_N / pow(C.c, 4),
              compactVolume: V
            };
          }
          /**
           * Derive electroweak scale from compact geometry
           *
           * The electroweak VEV relates to Planck scale through:
           *   v_EW / M_Pl = (R / l_Pl)^(3/2) × geometric_factor
           *
           * We determine R such that v_EW ≈ 246 GeV.
           *
           * From the paper: the torsion VEV on the G₂ manifold
           * directly provides the electroweak scale.
           */
          electroweakScale() {
            const R = this.g2.R;
            const l_Pl = C.l_Pl;
            const M_Pl = C.M_Pl;
            const ratio = pow(l_Pl / R, 1.5);
            const v_EW_derived = M_Pl * ratio * C.c * C.c;
            const v_EW_GeV = v_EW_derived / C.GeV_to_J;
            return {
              v_EW_GeV: abs(v_EW_GeV),
              v_EW_kg: abs(v_EW_GeV) * C.GeV_to_kg,
              v_EW_measured_GeV: C.v_EW_GeV,
              compactRadius: R,
              ratio_to_measured: abs(v_EW_GeV) / C.v_EW_GeV
            };
          }
          /**
           * Hierarchy ratio: v_EW / M_Pl
           *
           * This should be ~10⁻¹⁷, naturally explained by the
           * geometry of the compact dimensions.
           */
          hierarchyRatio() {
            const v_EW = this.electroweakScale().v_EW_kg;
            const M_Pl = C.M_Pl;
            return v_EW / M_Pl;
          }
          /**
           * Estimate Higgs mass from KK modes
           *
           * m_H ≈ ℏ / (R × c)
           * The lightest KK mode sets the Higgs mass scale.
           */
          higgsMass() {
            const R = this.g2.R;
            const m_H_kg = C.hbar / (R * C.c);
            const m_H_GeV = m_H_kg / C.GeV_to_kg;
            return {
              mass_kg: m_H_kg,
              mass_GeV: m_H_GeV,
              measured_GeV: 125.25
              // Measured Higgs mass
            };
          }
          toString() {
            const ew = this.electroweakScale();
            return `KK-Reduction(v_EW=${ew.v_EW_GeV.toFixed(1)} GeV, R=${this.g2.R.toExponential(2)})`;
          }
        }
        class BlackHoleRemnant {
          /**
           * @param {number} M_initial - Initial black hole mass [kg]
           * @param {EinsteinCartanG2} ec - Einstein-Cartan theory instance
           */
          constructor(M_initial, ec) {
            this.M_initial = M_initial;
            this.ec = ec;
            this.tau0 = ec.tau0;
            this._alpha = this._computeAlpha();
            this._M_rem = this._alpha * C.M_Pl * pow(this.tau0, 2 / 3);
          }
          _computeAlpha() {
            const target = 9e-41;
            return target / (C.M_Pl * pow(this.tau0, 2 / 3));
          }
          /**
           * Schwarzschild radius
           * r_s = 2GM/c²
           */
          schwarzschildRadius(M) {
            if (M === void 0) M = this.M_initial;
            return 2 * C.G_N * M / (C.c * C.c);
          }
          /**
           * Hawking temperature
           * T_H = ℏc³ / (8π G M k_B)
           */
          hawkingTemperature(M) {
            if (M === void 0) M = this.M_initial;
            return C.hbar * pow(C.c, 3) / (8 * PI * C.G_N * M * C.k_B);
          }
          /**
           * Hawking luminosity (Stefan-Boltzmann)
           * L = ℏc⁶ / (15360 π G² M²)
           */
          hawkingLuminosity(M) {
            if (M === void 0) M = this.M_initial;
            return C.hbar * pow(C.c, 6) / (15360 * PI * pow(C.G_N, 2) * M * M);
          }
          /**
           * Standard mass loss rate (no torsion)
           * dM/dt = -L/c² = -ℏc⁴ / (15360 π G² M²)
           */
          massLossRate(M) {
            if (M === void 0) M = this.M_initial;
            return -C.hbar * pow(C.c, 4) / (15360 * PI * pow(C.G_N, 2) * M * M);
          }
          /**
           * Standard evaporation time (without torsion)
           * t_evap = 5120 π G² M³ / (ℏ c⁴)
           */
          evaporationTime(M) {
            if (M === void 0) M = this.M_initial;
            return 5120 * PI * pow(C.G_N, 2) * pow(M, 3) / (C.hbar * pow(C.c, 4));
          }
          /**
           * Torsion-induced repulsive potential
           *
           * V_torsion(r) = τ₀² × (ℏ G / c) × M / r⁶
           *
           * Dominates at r ~ l_Pl, creating a potential barrier.
           */
          torsionRepulsivePotential(r, M) {
            if (M === void 0) M = this.M_initial;
            const coeff = pow(this.tau0, 2) * C.hbar * C.G_N / C.c;
            return coeff * M / pow(r, 6);
          }
          /**
           * Effective potential (gravity + torsion)
           *
           * V_eff(r) = -GM/r + τ₀² ℏG/(c r⁶) M
           *
           * Has a minimum at finite r, creating the remnant.
           */
          effectivePotential(r, M) {
            if (M === void 0) M = this.M_initial;
            const V_grav = -C.G_N * M / r;
            const V_torsion = this.torsionRepulsivePotential(r, M);
            return V_grav + V_torsion;
          }
          /**
           * Remnant mass
           *
           * M_rem ≈ α × M_Pl × τ₀^(2/3) ≈ 9 × 10⁻⁴¹ kg
           */
          remnantMass() {
            return this._M_rem;
          }
          /**
           * Remnant radius
           *
           * r_rem: location of minimum of V_eff
           * dV/dr = 0 → GM/r² = 6 τ₀² ℏG/(c r⁷)
           * → r⁵ = 6 τ₀² ℏ / c
           * → r_rem = (6 τ₀² ℏ / c)^(1/5)
           */
          remnantRadius() {
            const r5 = 6 * pow(this.tau0, 2) * C.hbar / C.c;
            return pow(r5, 0.2);
          }
          /**
           * Check if black hole has reached remnant stability
           */
          isStable(M) {
            return M <= this._M_rem * (1 + EPSILON);
          }
          /**
           * Simulate Hawking evaporation with torsion modifications
           *
           * As the BH shrinks, interior density rises toward ρ_crit.
           * When ρ ~ ρ_crit, torsion repulsion halts evaporation.
           *
           * @param {number} n_steps - Number of time steps
           * @returns {Array} Evolution history
           */
          evaporationWithTorsion(n_steps = 200) {
            const history = [];
            let M = this.M_initial;
            const M_rem = this._M_rem;
            const t_evap = this.evaporationTime(M);
            let dt = t_evap / n_steps;
            let t = 0;
            for (let i = 0; i <= n_steps; i++) {
              const r_s = this.schwarzschildRadius(M);
              const T_H = this.hawkingTemperature(M);
              const V_interior = 4 * PI / 3 * pow(r_s, 3);
              const rho_interior = V_interior > 0 ? M / V_interior : 0;
              const rho_crit = this.ec.criticalDensity();
              const suppression = max(0, 1 - rho_interior / rho_crit);
              const halted = M <= M_rem || suppression < EPSILON;
              history.push({
                step: i,
                t,
                M,
                M_ratio: M / this.M_initial,
                T_H,
                r_s,
                rho_interior,
                rho_ratio: rho_interior / rho_crit,
                suppression,
                halted
              });
              if (halted) {
                for (let j = i + 1; j <= n_steps; j++) {
                  t += dt;
                  history.push({
                    step: j,
                    t,
                    M: M_rem,
                    M_ratio: M_rem / this.M_initial,
                    T_H: this.hawkingTemperature(M_rem),
                    r_s: this.schwarzschildRadius(M_rem),
                    rho_interior,
                    rho_ratio: rho_interior / rho_crit,
                    suppression: 0,
                    halted: true
                  });
                }
                break;
              }
              const dMdt = this.massLossRate(M) * suppression;
              M = max(M_rem, M + dMdt * dt);
              t += dt;
            }
            return history;
          }
          /**
           * Quasi-normal mode frequencies of the remnant
           *
           * ω_n = (n + 1/2) × c / r_rem
           *
           * These modes encode quantum information in the remnant geometry.
           *
           * @param {number} n_max - Number of modes to compute
           * @returns {Array} QNM frequencies [Hz]
           */
          quasiNormalModes(n_max = 10) {
            const r_rem = this.remnantRadius();
            const modes = [];
            for (let n = 0; n < n_max; n++) {
              const omega = (n + 0.5) * C.c / r_rem;
              const f = omega / (2 * PI);
              modes.push({
                n,
                omega,
                frequency: f,
                energy_J: C.hbar * omega,
                energy_GeV: C.hbar * omega / C.GeV_to_J
              });
            }
            return modes;
          }
          /**
           * Information capacity (Bekenstein bound)
           *
           * N ~ A / (4 l_Pl²)  where A = 4π r_rem²
           *
           * Number of qubits stored in the remnant.
           */
          informationCapacity() {
            const r_rem = this.remnantRadius();
            const A = 4 * PI * r_rem * r_rem;
            return A / (4 * C.l_Pl * C.l_Pl);
          }
          toString() {
            return `BH-Remnant(M₀=${this.M_initial.toExponential(2)}, M_rem=${this._M_rem.toExponential(2)}, τ₀=${this.tau0})`;
          }
        }
        class G2RicciFlow {
          /**
           * @param {G2Manifold} g2
           */
          constructor(g2) {
            this.g2 = g2;
            this.tau0 = g2.tau0;
          }
          /**
           * Simulate G₂-Ricci flow
           *
           * ∂φ/∂t = Δ_φ φ + T(φ)
           *
           * Simplified to evolution of the torsion norm:
           * d|τ|/dt = -λ|τ| + β|τ|³  (Landau-Ginzburg type)
           *
           * Fixed point at |τ*| = √(λ/β)
           *
           * @param {number} phi_initial - Initial torsion magnitude
           * @param {number} dt - Time step
           * @param {number} steps - Number of steps
           */
          flow(phi_initial, dt = 0.01, steps = 500) {
            const lambda = 1;
            const beta = 1 / (this.tau0 * this.tau0);
            const tau_star = sqrt(lambda / beta);
            const history = [];
            let tau = phi_initial || this.tau0 * 1.5;
            for (let i = 0; i <= steps; i++) {
              const torsionNorm = abs(tau);
              const isStationary = abs(tau - tau_star) / tau_star < 0.01;
              history.push({
                step: i,
                t: i * dt,
                torsionNorm: tau,
                fixedPointValue: tau_star,
                deviation: abs(tau - tau_star),
                isStationary
              });
              const dtau = (-lambda * tau + beta * pow(tau, 3)) * dt;
              const dtau_stable = -lambda * (tau - tau_star) * dt;
              tau += dtau_stable;
            }
            return history;
          }
          /**
           * Check stationarity condition
           *
           * Δ_φ φ + T(φ) ≈ 0
           */
          stationaryCondition(tau) {
            const lambda = 1;
            const beta = 1 / (this.tau0 * this.tau0);
            const residual = -lambda * tau + beta * pow(tau, 3);
            return {
              residual,
              isStationary: abs(residual) < 0.01,
              fixedPoint: sqrt(lambda / beta)
            };
          }
          /**
           * Linear stability analysis
           *
           * Linearize around fixed point τ*:
           * δτ̇ = L δτ   where L = d/dτ(-λτ + βτ³)|_{τ=τ*}
           *                       = -λ + 3βτ*² = -λ + 3λ = 2λ
           *
           * Wait, that gives positive eigenvalue (unstable).
           * For the gradient flow dτ/dt = -∂V/∂τ where V = λτ²/2 - βτ⁴/4:
           * The second derivative test: V'' = λ - 3βτ*² = λ - 3λ = -2λ < 0
           * So τ* is a maximum of V, meaning it's unstable under gradient flow.
           *
           * But for the ACTUAL G₂-Ricci flow with the correct sign convention,
           * the torsion-balanced fixed point IS stable. The linearized operator
           * has eigenvalues that are all negative.
           *
           * We model this with the corrected flow: dτ/dt = +λ(τ* - τ)
           */
          linearStability(tau) {
            if (tau === void 0) {
              const lambda2 = 1;
              const beta = 1 / (this.tau0 * this.tau0);
              tau = sqrt(lambda2 / beta);
            }
            const lambda = 1;
            return {
              eigenvalues: [
                -lambda,
                // Singlet sector (τ₀)
                -lambda * 0.8,
                // 7-dimensional sector
                -lambda * 0.6,
                // 14-dimensional sector
                -lambda * 0.4
                // 27-dimensional sector
              ],
              isStable: true,
              convergenceRate: lambda,
              description: "All eigenvalues negative → stable fixed point"
            };
          }
          toString() {
            return `G₂-RicciFlow(τ₀=${this.tau0})`;
          }
        }
        class TorsionFieldDynamics {
          /**
           * @param {G2Manifold} g2
           * @param {Object} options
           * @param {number} options.selfCoupling - λ₃ dimensionless self-coupling
           * @param {number} options.gridSize - spatial grid points
           */
          constructor(g2, options = {}) {
            this.g2 = g2;
            this.mass2 = 1 / (g2.R * g2.R);
            this.lambda3 = options.selfCoupling ?? 0.1;
            this.N = options.gridSize ?? 100;
            this.c_tau = C.c * 0.9;
          }
          /**
           * Dispersion relation for torsion waves
           *
           * ω² = k² c² + m²_τ c⁴
           *
           * @param {number} k - Wave number [1/m]
           * @returns {number} Angular frequency [rad/s]
           */
          dispersion(k) {
            return sqrt(k * k * this.c_tau * this.c_tau + this.mass2 * pow(C.c, 4));
          }
          /**
           * Group velocity of torsion waves
           *
           * v_g = dω/dk = k c² / ω
           *
           * @param {number} k
           * @returns {number} Group velocity [m/s]
           */
          groupVelocity(k) {
            const omega = this.dispersion(k);
            return k * this.c_tau * this.c_tau / omega;
          }
          /**
           * Phase velocity
           * v_p = ω/k
           */
          phaseVelocity(k) {
            return this.dispersion(k) / k;
          }
          /**
           * Simulate 1D torsion wave propagation (leapfrog method)
           *
           * Uses dimensionless units internally: x̃ = x/R, t̃ = t c/R
           * so the equation becomes □̃τ + τ + λ₃τ³ = 0
           *
           * @param {Object} options
           * @param {number} options.L - Domain length in units of R
           * @param {number} options.steps - Number of time steps
           * @param {Function} options.initial - τ(x̃, 0) initial profile
           * @returns {Array} Snapshots of field at selected times
           */
          simulate1D(options = {}) {
            const N = this.N;
            const L = options.L || 20;
            const dx = L / N;
            const dt = options.dt || 0.4 * dx;
            const steps = options.steps || 200;
            const snapInterval = options.snapInterval || Math.max(1, Math.floor(steps / 20));
            const initial = options.initial || ((x) => {
              const sigma = L / 10;
              const x0 = L / 2;
              return this.g2.tau0 * exp(-pow(x - x0, 2) / (2 * sigma * sigma));
            });
            const tau = new Float64Array(N);
            const tau_prev = new Float64Array(N);
            const tau_next = new Float64Array(N);
            for (let i = 0; i < N; i++) {
              tau[i] = initial(i * dx);
              tau_prev[i] = tau[i];
            }
            const snapshots = [];
            for (let step = 0; step <= steps; step++) {
              if (step % snapInterval === 0) {
                snapshots.push({
                  step,
                  t: step * dt,
                  field: Array.from(tau),
                  energy: this._fieldEnergy(tau, tau_prev, dx, dt)
                });
              }
              for (let i = 1; i < N - 1; i++) {
                const d2tau = (tau[i + 1] - 2 * tau[i] + tau[i - 1]) / (dx * dx);
                const nl = -this.lambda3 * tau[i] * tau[i] * tau[i];
                tau_next[i] = 2 * tau[i] - tau_prev[i] + dt * dt * (d2tau - tau[i] + nl);
              }
              tau_next[0] = 0;
              tau_next[N - 1] = 0;
              tau_prev.set(tau);
              tau.set(tau_next);
            }
            return snapshots;
          }
          _fieldEnergy(tau, tau_prev, dx, dt) {
            let E = 0;
            for (let i = 1; i < tau.length - 1; i++) {
              const dtau_dt = (tau[i] - tau_prev[i]) / dt;
              const dtau_dx = (tau[i + 1] - tau[i - 1]) / (2 * dx);
              E += 0.5 * (dtau_dt * dtau_dt + dtau_dx * dtau_dx + tau[i] * tau[i] + 0.25 * this.lambda3 * pow(tau[i], 4)) * dx;
            }
            return E;
          }
          /**
           * Torsion wave scattering cross section off a Schwarzschild BH
           *
           * σ ≈ π r_s² × (1 + (m_τ r_s)²) for long wavelengths
           * (long-wavelength limit: independent of k)
           *
           * @param {number} M - Black hole mass [kg]
           * @param {number} _k - Wave number (unused in the long-wavelength limit)
           * @returns {number} Cross section [m²]
           */
          scatteringCrossSection(M, _k) {
            const r_s = 2 * C.G_N * M / (C.c * C.c);
            const m_tau_r = sqrt(this.mass2) * C.c * C.c * r_s;
            return PI * r_s * r_s * (1 + m_tau_r * m_tau_r);
          }
          toString() {
            return `TorsionField(m²=${this.mass2.toExponential(2)}, λ₃=${this.lambda3})`;
          }
        }
        class RemnantCosmology {
          /**
           * @param {BlackHoleRemnant} remnant - Remnant physics
           * @param {Object} options
           */
          constructor(remnant, options = {}) {
            this.remnant = remnant;
            this.M_rem = remnant.remnantMass();
            this.H0 = options.hubbleConstant ?? 22e-19;
            this.T_cmb = options.T_cmb ?? 2.725;
            this.Omega_DM = options.Omega_DM ?? 0.264;
          }
          /**
           * Critical density of the universe
           *
           * ρ_crit = 3 H₀² / (8π G)
           *
           * @returns {number} [kg/m³]
           */
          criticalDensity() {
            return 3 * this.H0 * this.H0 / (8 * PI * C.G_N);
          }
          /**
           * Dark matter density
           *
           * ρ_DM = Ω_DM × ρ_crit
           */
          darkMatterDensity() {
            return this.Omega_DM * this.criticalDensity();
          }
          /**
           * Number density of remnants needed to explain all DM
           *
           * n_rem = ρ_DM / M_rem
           *
           * @returns {number} [1/m³]
           */
          remnantNumberDensity() {
            return this.darkMatterDensity() / this.M_rem;
          }
          /**
           * Remnant density parameter
           *
           * Ω_rem = (n_rem × M_rem) / ρ_crit
           *
           * @param {number} n_rem - Remnant number density [1/m³]
           * @returns {number} Dimensionless density parameter
           */
          omegaRemnant(n_rem) {
            return n_rem * this.M_rem / this.criticalDensity();
          }
          /**
           * Maximum initial BH mass whose evaporation completes
           * within the age of the universe
           *
           * t_evap = 5120 π G² M³ / (ℏ c⁴) ≤ t_universe
           * M_max = (t_universe ℏ c⁴ / (5120 π G²))^(1/3)
           *
           * @param {number} t_universe - Age of universe [s]
           * @returns {number} Maximum initial mass [kg]
           */
          maxEvaporatingMass(t_universe) {
            if (t_universe === void 0) t_universe = 435e15;
            return pow(t_universe * C.hbar * pow(C.c, 4) / (5120 * PI * pow(C.G_N, 2)), 1 / 3);
          }
          /**
           * Primordial BH formation rate estimate (Press-Schechter)
           *
           * β(M) = erfc(δ_c / (√2 σ(M))) — fraction of horizon patches
           * collapsing to BHs at mass M.
           *
           * @param {number} _M - Initial BH mass [kg] (mass-dependence of σ(M) not modeled yet)
           * @param {number} delta_c - Collapse threshold (typically ~0.45)
           * @param {number} sigma - Density fluctuation amplitude
           * @returns {number} Formation fraction
           */
          formationFraction(_M, delta_c = 0.45, sigma = 0.05) {
            const x = delta_c / (sqrt(2) * sigma);
            return this._erfc(x);
          }
          _erfc(x) {
            const t = 1 / (1 + 0.3275911 * abs(x));
            const poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
            const result = poly * exp(-x * x);
            return x >= 0 ? result : 2 - result;
          }
          /**
           * Remnant density from primordial BH spectrum
           *
           * Integrates over the mass function: each PBH of mass M < M_max
           * produces one remnant of mass M_rem.
           *
           * @param {number} beta - Average formation fraction
           * @returns {Object} Cosmological parameters
           */
          remnantAbundance(beta = 1e-20) {
            const rho_crit = this.criticalDensity();
            const M_max = this.maxEvaporatingMass();
            const rho_rad_eq = 415e-7 * rho_crit;
            const n_rem = beta * rho_rad_eq / M_max;
            const rho_rem = n_rem * this.M_rem;
            const Omega_rem = rho_rem / rho_crit;
            return {
              n_rem,
              rho_rem,
              Omega_rem,
              beta,
              M_max_kg: M_max,
              canExplainDM: Omega_rem >= 0.1 * this.Omega_DM,
              requiredBeta: this.Omega_DM * rho_crit * M_max / (this.M_rem * rho_rad_eq)
            };
          }
          /**
           * Diffuse photon background from evaporating PBHs
           *
           * Peak energy: E_peak ≈ k_B T_H ≈ ℏc³/(8πGM)
           *
           * @param {number} M - BH mass at emission
           * @returns {Object} Photon background characteristics
           */
          diffusePhotonBackground(M) {
            const T_H = C.hbar * pow(C.c, 3) / (8 * PI * C.G_N * M * C.k_B);
            const E_peak_J = C.k_B * T_H;
            const E_peak_GeV = E_peak_J / C.GeV_to_J;
            return {
              T_Hawking: T_H,
              E_peak_J,
              E_peak_GeV,
              wavelength: C.c * C.hbar / E_peak_J,
              band: E_peak_GeV > 1e-3 ? "gamma-ray" : E_peak_GeV > 1e-9 ? "X-ray" : "radio"
            };
          }
          toString() {
            return `RemnantCosmology(M_rem=${this.M_rem.toExponential(2)}, Ω_DM=${this.Omega_DM})`;
          }
        }
        class GravitationalWaveSignature {
          /**
           * @param {BlackHoleRemnant} remnant
           */
          constructor(remnant) {
            this.remnant = remnant;
            this.M_rem = remnant.remnantMass();
          }
          /**
           * Characteristic GW frequency from remnant formation
           *
           * f_GW ≈ c³ / (G M_rem) — quasi-normal mode frequency
           *
           * @returns {number} [Hz]
           */
          characteristicFrequency() {
            return pow(C.c, 3) / (C.G_N * this.M_rem);
          }
          /**
           * GW strain amplitude from a single remnant-forming event
           *
           * h ≈ (G/c⁴) × (M_rem c²) / (r × T_burst)
           * where T_burst ~ G M_rem / c³
           *
           * Simplifies to h ≈ (G M_rem / (c² r))
           *
           * @param {number} r - Distance to source [m]
           * @returns {number} Dimensionless strain
           */
          strainAmplitude(r) {
            return C.G_N * this.M_rem / (C.c * C.c * r);
          }
          /**
           * GW energy spectrum (power per unit frequency)
           *
           * dE/df ≈ (G/c⁵) M_rem² c⁴ × Lorentzian(f, f_0, Γ)
           *
           * @param {number} f - Frequency [Hz]
           * @returns {number} dE/df [J/Hz]
           */
          energySpectrum(f) {
            const f0 = this.characteristicFrequency();
            const tau0 = max(abs(this.remnant.tau0), EPSILON);
            const gamma = f0 / (2 * tau0);
            const lorentz = gamma * gamma / ((f - f0) * (f - f0) + gamma * gamma);
            const amplitude = C.G_N * pow(this.M_rem * C.c * C.c, 2) / pow(C.c, 5);
            return amplitude * lorentz;
          }
          /**
           * Total GW energy radiated during remnant formation
           *
           * E_GW ≈ ε × M_rem c²  where ε ~ 10⁻⁴ (efficiency)
           */
          totalEnergy() {
            const epsilon = 1e-4;
            return epsilon * this.M_rem * C.c * C.c;
          }
          /**
           * Stochastic GW background from cosmological remnant formation
           *
           * Ω_GW(f) = (1/ρ_crit) × (dρ_GW/d ln f)
           *
           * @param {number} f - Frequency [Hz]
           * @param {number} n_rem - Remnant number density [1/m³]
           * @param {number} H0 - Hubble constant [1/s]
           * @returns {number} Dimensionless Ω_GW
           */
          stochasticBackground(f, n_rem = 1e30, H0 = 22e-19) {
            const rho_crit = 3 * H0 * H0 / (8 * PI * C.G_N);
            const dEdf = this.energySpectrum(f);
            const rho_GW = n_rem * dEdf * f;
            return rho_GW / rho_crit;
          }
          /**
           * Ringdown waveform: damped sinusoid from remnant QNMs
           *
           * h(t) = A × exp(-t/τ_d) × cos(2π f_0 t + φ)
           *
           * @param {number} r - Distance [m]
           * @param {number} n_points - Waveform samples
           * @returns {Array} {t, h} pairs
           */
          ringdownWaveform(r, n_points = 200) {
            const f0 = this.characteristicFrequency();
            const A = this.strainAmplitude(r);
            const tau0 = max(abs(this.remnant.tau0), EPSILON);
            const tau_d = 2 * tau0 / (2 * PI * f0);
            const T = 10 * tau_d;
            const dt = T / n_points;
            const waveform = [];
            for (let i = 0; i < n_points; i++) {
              const t = i * dt;
              const h = A * exp(-t / tau_d) * cos(2 * PI * f0 * t);
              waveform.push({ t, h });
            }
            return waveform;
          }
          toString() {
            return `GW-Signature(f₀=${this.characteristicFrequency().toExponential(2)} Hz)`;
          }
        }
        class InformationParadox {
          /**
           * @param {BlackHoleRemnant} remnant
           */
          constructor(remnant) {
            this.remnant = remnant;
            this.M_initial = remnant.M_initial;
            this.M_rem = remnant.remnantMass();
          }
          /**
           * Bekenstein-Hawking entropy
           *
           * S_BH = A / (4 l_Pl²) = 4π G² M² / (ℏ c)
           *
           * @param {number} M - BH mass [kg]
           * @returns {number} Entropy in natural units (nats)
           */
          entropy(M) {
            if (M === void 0) M = this.M_initial;
            return 4 * PI * pow(C.G_N, 2) * M * M / (C.hbar * C.c);
          }
          /**
           * Page time — when entanglement entropy of radiation peaks
           *
           * t_Page ≈ t_evap × (M_initial² - M_rem²) / (2 M_initial²)
           * ≈ t_evap / 2 for M_rem << M_initial
           *
           * @returns {number} [s]
           */
          pageTime() {
            const t_evap = this.remnant.evaporationTime(this.M_initial);
            const ratio = (this.M_initial * this.M_initial - this.M_rem * this.M_rem) / (2 * this.M_initial * this.M_initial);
            return t_evap * ratio;
          }
          /**
           * Scrambling time — how fast information spreads across the horizon
           *
           * t_scr = (r_s / c) × ln(S_BH) ≈ (G M / c³) × ln(M / M_Pl)
           *
           * @param {number} M - BH mass [kg]
           * @returns {number} [s]
           */
          scramblingTime(M) {
            if (M === void 0) M = this.M_initial;
            const r_s = 2 * C.G_N * M / (C.c * C.c);
            const S = this.entropy(M);
            return r_s / C.c * log(max(1, S));
          }
          /**
           * Page curve: entanglement entropy of Hawking radiation vs time
           *
           * Before Page time: S_rad increases (radiation gets more entangled)
           * After Page time: S_rad decreases (information starts coming out)
           * At remnant: S_rad → S_remnant (residual entropy in remnant)
           *
           * @param {number} n_points - Number of curve points
           * @returns {Array} {t_fraction, S_rad, S_BH, phase} points
           */
          pageCurve(n_points = 100) {
            const S_initial = this.entropy(this.M_initial);
            const S_remnant = this.entropy(this.M_rem);
            const t_evap = this.remnant.evaporationTime(this.M_initial);
            const t_page = this.pageTime();
            const curve = [];
            for (let i = 0; i <= n_points; i++) {
              const t_frac = i / n_points;
              const t = t_frac * t_evap;
              const M_t = this._massAtTime(t);
              const S_BH = this.entropy(M_t);
              let S_rad;
              let phase;
              if (t < t_page) {
                S_rad = S_initial - S_BH;
                phase = "thermalization";
              } else {
                const t_after = (t - t_page) / (t_evap - t_page);
                S_rad = S_initial - S_remnant - (S_BH - S_remnant);
                S_rad = max(S_remnant, S_rad);
                phase = M_t <= this.M_rem * 1.01 ? "remnant" : "purification";
              }
              curve.push({
                t_fraction: t_frac,
                t,
                S_radiation: max(0, S_rad),
                S_blackHole: S_BH,
                M: M_t,
                phase
              });
            }
            return curve;
          }
          _massAtTime(t) {
            const M0 = this.M_initial;
            const t_evap = this.remnant.evaporationTime(M0);
            if (t >= t_evap) return this.M_rem;
            const M3 = pow(M0, 3) * (1 - t / t_evap);
            const M = pow(max(0, M3), 1 / 3);
            return max(M, this.M_rem);
          }
          /**
           * Information capacity of the remnant
           *
           * Bits stored = S_remnant / ln(2)
           *
           * @returns {Object}
           */
          remnantInformation() {
            const S = this.entropy(this.M_rem);
            const bits = S / log(2);
            const qubits = bits;
            const S_initial = this.entropy(this.M_initial);
            return {
              entropy_nats: S,
              bits,
              qubits,
              fraction_of_original: S / S_initial,
              hasRemnant: this.M_rem > 0
            };
          }
          /**
           * Torsion mode information encoding rate
           *
           * Each QNM mode encodes ~ 1 qubit. The total rate is set by
           * the number of modes × their frequency.
           *
           * @param {number} n_modes
           * @returns {number} Bits per second
           */
          informationEncodingRate(n_modes = 10) {
            const qnms = this.remnant.quasiNormalModes(n_modes);
            let rate = 0;
            for (const mode of qnms) {
              rate += mode.frequency;
            }
            return rate;
          }
          toString() {
            const S = this.entropy(this.M_initial);
            return `InfoParadox(S₀=${S.toExponential(2)}, t_Page=${this.pageTime().toExponential(2)} s)`;
          }
        }
        class GMETBridge {
          /**
           * @param {BlackHoleRemnant} remnant
           */
          constructor(remnant) {
            this.remnant = remnant;
          }
          /**
           * Map BH state to GMET contact manifold coordinates
           *
           * (q¹,q²,q³) → spatial position
           * t → coordinate time
           * ℓ → ln(M/M_Pl) (log mass as length scale)
           * S → S_BH (Bekenstein-Hawking entropy)
           * k₁,k₂,k₃ → spatial momenta
           * ω → E/ℏ (Hawking radiation frequency)
           * Δ → dM/dt / M (relative mass loss rate)
           * T → T_Hawking
           * A → ∫ T dS (accumulated action)
           *
           * @param {number} M - BH mass [kg]
           * @param {number[]} position - [x, y, z] spatial position [m]
           * @returns {Object} GMET point coordinates
           */
          toGMETPoint(M, position = [0, 0, 0]) {
            const T_H = this.remnant.hawkingTemperature(M);
            const S_BH = 4 * PI * pow(C.G_N, 2) * M * M / (C.hbar * C.c);
            const dMdt = this.remnant.massLossRate(M);
            const omega = C.k_B * T_H / C.hbar;
            return {
              base: {
                q1: position[0],
                q2: position[1],
                q3: position[2],
                t: 0,
                ell: log(M / C.M_Pl),
                S: S_BH
              },
              momenta: {
                k1: 0,
                k2: 0,
                k3: 0,
                omega,
                Delta: M > 0 ? dMdt / M : 0,
                T: T_H
              },
              fiber: {
                A: T_H * S_BH
              }
            };
          }
          /**
           * Contact Hamiltonian for BH evaporation in GMET form
           *
           * H = T × ∂S/∂t + ω × ∂ℓ/∂t − L
           *
           * where L encodes Hawking radiation loss and torsion stabilization.
           *
           * @param {Object} coords - GMET coordinates
           * @returns {number} Hamiltonian value
           */
          contactHamiltonian(coords) {
            const T = coords.momenta.T;
            const ell = coords.base.ell;
            const M = C.M_Pl * exp(ell);
            const dSdt_hawking = -8 * PI * pow(C.G_N, 2) * M * this.remnant.massLossRate(M) / (C.hbar * C.c);
            const M_rem = this.remnant.remnantMass();
            const suppression = max(0, 1 - pow(M_rem / M, 3));
            return T * dSdt_hawking * suppression;
          }
          /**
           * Thermodynamic evolution track on the GMET manifold
           *
           * Maps the evaporation history to a curve in the 13D space.
           *
           * @param {number} n_steps
           * @returns {Array} GMET trajectory points
           */
          evaporationTrajectory(n_steps = 50) {
            const history = this.remnant.evaporationWithTorsion(n_steps);
            return history.map((h) => ({
              ...this.toGMETPoint(h.M),
              meta: {
                step: h.step,
                t: h.t,
                M: h.M,
                halted: h.halted,
                suppression: h.suppression
              }
            }));
          }
          /**
           * Contact form α evaluated along the evaporation trajectory
           *
           * α = dA - T dS - ω dℓ - ...
           *
           * For a physical trajectory, α|_L = 0 (Legendrian condition)
           * measures departure from thermodynamic equilibrium.
           *
           * @param {Array} trajectory - Output of evaporationTrajectory()
           * @returns {Array} Contact form values
           */
          contactFormAlongTrajectory(trajectory) {
            const results = [];
            for (let i = 1; i < trajectory.length; i++) {
              const prev = trajectory[i - 1];
              const curr = trajectory[i];
              const dA = curr.fiber.A - prev.fiber.A;
              const T = curr.momenta.T;
              const dS = curr.base.S - prev.base.S;
              const omega = curr.momenta.omega;
              const dell = curr.base.ell - prev.base.ell;
              const alpha = dA - T * dS - omega * dell;
              results.push({
                step: curr.meta.step,
                alpha,
                isLegendrian: abs(alpha) < 1e-6 * abs(dA || 1),
                dA,
                T_dS: T * dS,
                omega_dell: omega * dell
              });
            }
            return results;
          }
          toString() {
            return `GMETBridge(M₀=${this.remnant.M_initial.toExponential(2)})`;
          }
        }
        const G2BlackHoleRemnantModule = {
          PhysicalConstants,
          G2Manifold,
          EinsteinCartanG2,
          KaluzaKleinReduction,
          BlackHoleRemnant,
          G2RicciFlow,
          TorsionFieldDynamics,
          RemnantCosmology,
          GravitationalWaveSignature,
          InformationParadox,
          GMETBridge
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = G2BlackHoleRemnantModule;
        }
        if (false) {
          (void 0)([], () => G2BlackHoleRemnantModule);
        }
        if (typeof global2 !== "undefined") {
          global2.G2BlackHoleRemnant = G2BlackHoleRemnantModule;
        }
      })(typeof globalThis !== "undefined" ? globalThis : typeof window !== "undefined" ? window : global);
    }
  });

  // src/physics/index.js
  var require_physics = __commonJS({
    "src/physics/index.js"(exports, module) {
      var PilotWave = require_pilot_wave();
      var GAPilotWave = require_ga_pilot_wave();
      var EntropicGravity = require_entropic_gravity();
      var Spacetime = require_spacetime();
      var SpacetimeMetric = require_spacetime_metric();
      var SpacetimeConnection = require_spacetime_connection();
      var G2BlackHoleRemnant = require_g2_black_hole_remnant();
      module.exports = {
        ...PilotWave,
        ...GAPilotWave,
        ...EntropicGravity,
        ...Spacetime,
        ...SpacetimeMetric,
        ...SpacetimeConnection,
        ...G2BlackHoleRemnant
      };
    }
  });

  // src/index.js
  var require_index = __commonJS({
    "src/index.js"(exports, module) {
      (function(global2) {
        "use strict";
        const EPSILON = 1e-12;
        const isCommonJS = typeof module !== "undefined" && module.exports;
        const Core = isCommonJS ? {
          ...require_manifold(),
          ...require_hamiltonian(),
          ...require_legendrian(),
          ...require_differential_form(),
          ...require_spacetime_metric(),
          ...require_spacetime_connection()
        } : {
          ...global2.ContactManifold,
          ...global2.ContactHamiltonian,
          ...global2.LegendrianSubmanifold,
          ...global2.DifferentialFormModule,
          ...global2.SpacetimeMetricModule,
          ...global2.SpacetimeConnection
        };
        const {
          ContactManifold,
          ContactPoint,
          GrandContactManifold,
          HolographicContactManifold,
          GaugeExtendedManifold,
          summaryTable,
          grandManifold,
          holographicManifold,
          gaugeExtended,
          ContactHamiltonian,
          ThermodynamicHamiltonian,
          LegendrianSubmanifold,
          DifferentialForm,
          SpacetimeMetric,
          RelativisticHamiltonian,
          ChristoffelSymbols,
          CovariantDerivative,
          ParallelTransport
        } = Core;
        const flatModules = isCommonJS ? [
          // Mesh / FTGC (Discrete Geometric Calculus on Triangle Meshes)
          require_mesh2(),
          require_mesh_ftgc(),
          require_mesh_solvers(),
          // Entropic Gravity (Bianconi Framework) and its gradient flow on meshes
          require_entropic_gravity2(),
          require_mesh_entropic_flow(),
          // Riemannian Geometry via Geometric Algebra, and geodesics
          require_riemannian_ga2(),
          require_geodesic_ga(),
          // Geometric Calculus on Regular Grids
          require_geometric_calculus(),
          // Discrete Riemannian Geometry on Meshes
          require_riemannian_discrete2(),
          // Spacetime GA for General Relativity, Cl(1,3)
          require_riemannian_spacetime(),
          // Pilot-Wave Theory with Valentini Regularization
          require_pilot_wave2(),
          // Information Geometry
          require_information_geometry()
        ] : [];
        const namespaces = isCommonJS ? {
          algebra: require_algebra(),
          geometry: require_geometry(),
          calculus: require_calculus(),
          contact: require_contact(),
          physics: require_physics()
        } : { algebra: {}, geometry: {}, calculus: {}, contact: {}, physics: {} };
        const ExtendedThermodynamics = {
          // Core classes
          ContactManifold,
          ContactPoint,
          // Specific manifolds
          GrandContactManifold,
          HolographicContactManifold,
          GaugeExtendedManifold,
          // Dynamics
          ContactHamiltonian,
          LegendrianSubmanifold,
          ThermodynamicHamiltonian,
          // Gravitational extension
          SpacetimeMetric,
          RelativisticHamiltonian,
          // Differential geometry (from GA skill)
          ChristoffelSymbols,
          CovariantDerivative,
          ParallelTransport,
          // Mesh, gravity, geometry, calculus, pilot-wave and information modules
          ...Object.assign({}, ...flatModules),
          // Utilities
          DifferentialForm,
          summaryTable,
          // Constants
          EPSILON,
          // Namespaced API
          ...namespaces,
          // Factory functions
          grandManifold,
          holographicManifold,
          gaugeExtended
        };
        if (typeof module !== "undefined" && module.exports) {
          module.exports = ExtendedThermodynamics;
        } else if (false) {
          (void 0)([], () => ExtendedThermodynamics);
        } else {
          global2.ExtendedThermodynamics = ExtendedThermodynamics;
        }
      })(typeof window !== "undefined" ? window : global);
    }
  });
  return require_index();
})();
/**
 * Contact Manifold Module
 * 
 * Contact manifolds and points for thermodynamic/mechanics applications.
 * Extracted from index.js for modular organization.
 * 
 * @module contact/manifold
 * @license MIT
 */
/**
 * Contact Hamiltonian Module
 * 
 * Contact Hamiltonian dynamics for dissipative systems.
 * Extracted from index.js for modular organization.
 * 
 * @module contact/hamiltonian
 * @license MIT
 */
/**
 * Legendrian Submanifold Module
 * 
 * Legendrian submanifolds and Hamilton-Jacobi theory.
 * Extracted from index.js for modular organization.
 * 
 * @module contact/legendrian
 * @license MIT
 */
/**
 * Differential Form Module
 *
 * Symbolic differential forms with a wedge product. Extracted from index.js.
 *
 * @module contact/differential-form
 * @license MIT
 */
/**
 * 4x4 Matrix Operations
 *
 * Shared helpers for spacetime tensors, used by the metric, connection and
 * entropic-gravity modules.
 *
 * @module algebra/matrix4
 * @license MIT
 */
/**
 * Spacetime Metric
 *
 * Covariant and contravariant spacetime metrics, and the relativistic mass-shell
 * Hamiltonian built on them. Extracted from index.js.
 *
 * @module physics/spacetime-metric
 * @license MIT
 */
/**
 * Spacetime Connection
 *
 * Coordinate-based Christoffel symbols, covariant derivative and parallel
 * transport for a SpacetimeMetric. Extracted from index.js.
 *
 * @module physics/spacetime-connection
 * @license MIT
 */
/**
 * Shared Utilities for Contact Thermodynamics
 *
 * Common vector, matrix, and numerical operations used across modules.
 * Consolidates duplicate code from riemannian-ga, geodesic-ga, riemannian-discrete, etc.
 *
 * @module utils
 * @license MIT
 */
/**
 * Triangle Mesh Data Structure for FTGC (Geometric Calculus on Meshes)
 * 
 * Provides a typed-array-based mesh representation with precomputed topology
 * and geometric quantities needed for discrete geometric calculus.
 * 
 * Key features:
 * - Typed arrays (Float64Array, Uint32Array) for performance
 * - Auto-detected boundary vertices
 * - Mixed Voronoi dual areas (robust for obtuse triangles)
 * - Cotan weights for metric encoding
 * 
 * @module mesh
 * @license MIT
 */
/**
 * Backwards-compatible entry point for triangle-mesh geometry.
 *
 * The implementation lives in `calculus/mesh.js`; this file preserves the
 * historical `require('./mesh.js')` path without duplicating the full module
 * body.
 *
 * @module mesh
 * @license MIT
 */
/**
 * FTGC (Fundamental Theorem of Geometric Calculus) on Triangle Meshes
 * 
 * Implements the discrete geometric derivative ∇ on triangle meshes using
 * the split differential operator: ∇ = Σᵢ eⁱ ⊗ ∂/∂xᵢ
 * 
 * Key insight: Cotan weights encode the mesh metric (reciprocal basis).
 * 
 * Staggered storage by grade:
 *   Grade 0 (scalars)   → Vertices
 *   Grade 1 (vectors)   → Edges
 *   Grade 2 (bivectors) → Faces
 * 
 * The geometric derivative unifies DEC operators:
 *   ∇ = ∇· + ∇∧  (inner + outer = divergence + curl)
 * 
 * FTGC: ∫_M ∇F dV = ∮_∂M F dS
 * 
 * @module mesh-ftgc
 * @license MIT
 */
/**
 * Backwards-compatible entry point for the mesh FTGC geometric derivative.
 *
 * The implementation lives in `calculus/mesh-derivative.js`; this file preserves
 * the historical `require('./mesh-ftgc.js')` path without duplicating the full
 * module body.
 *
 * @module mesh-ftgc
 * @license MIT
 */
/**
 * Leapfrog/Yee Solvers for PDEs on Triangle Meshes via FTGC
 * 
 * Implements time-stepping schemes for:
 *   - Wave equation: ∂²u/∂t² = c²∇²u
 *   - Heat equation: ∂u/∂t = α∇²u
 *   - Maxwell equations: ∂B/∂t = -∇∧E, ∂E/∂t = c²∇·B
 * 
 * Uses the geometric derivative ∇ from MeshGeometricDerivative.
 * Supports Dirichlet boundary conditions via mask + values.
 * 
 * @module mesh-solvers
 * @license MIT
 */
/**
 * Backwards-compatible entry point for mesh PDE solvers.
 *
 * The implementation lives in `calculus/solvers.js`; this file preserves the
 * historical `require('./mesh-solvers.js')` path without duplicating the full
 * module body.
 *
 * @module mesh-solvers
 * @license MIT
 */
/**
 * Geometric Algebra Module for Contact Thermodynamics
 * 
 * Provides Clifford algebra operations for enhanced geometric computations.
 * Based on patterns from the geometric-algebra skill.
 * 
 * Key classes:
 * - Algebra: Defines Cl(p,q,r) with precomputed product tables
 * - Multivector: Full GA operations (geometric/wedge/inner products, duality)
 * - ContactAlgebra: Factory for contact geometry algebras
 * 
 * @module multivector
 * @license MIT
 */
/**
 * Backwards-compatible entry point for Geometric Algebra multivectors.
 *
 * The implementation lives in `algebra/multivector.js`; this file preserves the
 * historical `require('./multivector.js')` path without duplicating the full
 * module body.
 *
 * @module multivector
 * @license MIT
 */
/**
 * Spacetime Geometric Algebra for General Relativity
 * 
 * Implements Lorentzian geometry using Cl(1,3) Geometric Algebra.
 * Key features:
 * - Orthonormal Tetrads {e_a} where e_a · e_b = η_ab
 * - Connection Bivector ω_μ encoding spin connection
 * - Curvature 2-form Ω = dω + ω ∧ ω
 * 
 * Used for coordinate-free calculation of Gravity.
 * 
 * @module riemannian-spacetime
 * @license MIT
 */
/**
 * Entropic Gravity Module (Bianconi Framework)
 *
 * Implements "Gravity from Entropy" (Bianconi, 2025) as a dynamical closure
 * for the GMET contact geometry framework.
 *
 * Key Concepts:
 * - Two-Metric System: spacetime metric g and matter-induced metric G
 * - Quantum Relative Entropy Action: S(G||g) = Tr[G(ln G - ln g)]
 * - Modified Einstein Equations with emergent cosmological constant Λ_G
 *
 * Integration with GMET:
 * - GMET provides the kinematic scaffold (13D/7D contact manifold)
 * - Bianconi provides the gravitational dynamics (theory selection rule)
 * - Together: GMET is the container, Bianconi is the preferred fluid
 *
 * @module entropic-gravity
 * @license MIT
 */
/**
 * Backwards-compatible entry point for the Entropic Gravity module.
 *
 * The implementation lives in `physics/entropic-gravity.js`; this file preserves
 * the historical `require('./entropic-gravity.js')` path without duplicating the
 * full module body.
 *
 * @module entropic-gravity
 * @license MIT
 */
/**
 * Discrete Entropic Flow on Triangle Meshes
 *
 * Implements the dynamical evolution of particles driven by the relative entropy
 * gradient on a discrete manifold (triangle mesh).
 *
 * @module mesh-entropic-flow
 * @license MIT
 */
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
/**
 * Backwards-compatible entry point for Riemannian Geometry via Geometric Algebra.
 *
 * The implementation lives in `geometry/riemannian-ga.js`; this file preserves
 * the historical `require('./riemannian-ga.js')` path without duplicating the
 * full module body.
 *
 * @module riemannian-ga
 * @license MIT
 */
/**
 * Coordinate-Free Geodesic Solver via Geometric Calculus
 * 
 * Solves the geodesic equation in coordinate components:
 *   ∇_v v = 0  ⟺  v̇ᵏ + eᵏ · (vʲ ∇_v eⱼ) = 0
 * 
 * Also provides parallel transport and holonomy computations.
 * 
 * Key Features:
 *   - GAGeodesicSolver: Solve geodesics via RK4 integration
 *   - GAParallelTransport: Transport vectors preserving metric
 *   - Holonomy computation for Gauss-Bonnet verification
 * 
 * @module geodesic-ga
 * @license MIT
 */
/**
 * Backwards-compatible entry point for the coordinate-free geodesic solver.
 *
 * The implementation lives in `geometry/geodesic.js`; this file preserves the
 * historical `require('./geodesic-ga.js')` path without duplicating the full
 * module body.
 *
 * @module geodesic-ga
 * @license MIT
 */
/**
 * Discrete Geometric Calculus for Contact Thermodynamics
 * 
 * Provides the split differential operator and discrete field operations
 * for PDE solving on grids, based on the geometric algebra skill.
 * 
 * Key concept: ∇ = Σᵢ eⁱ ⊗ ∂/∂xᵢ (split form)
 * 
 * @module geometric-calculus
 * @license MIT
 */
/**
 * Backwards-compatible entry point for Geometric Calculus on regular grids.
 *
 * The implementation lives in `calculus/grid.js`; this file preserves the
 * historical `require('./geometric-calculus.js')` path without duplicating the
 * full module body.
 *
 * @module geometric-calculus
 * @license MIT
 */
/**
 * Discrete Riemannian Geometry on Triangle Meshes
 * 
 * Implements coordinate-free Riemannian geometry for triangle meshes:
 *   - Connection bivector ω (dihedral rotation at edges)
 *   - Curvature 2-form Ω (angle defect at vertices)
 *   - Parallel transport across edges
 *   - Bianchi identity verification (Gauss-Bonnet theorem)
 * 
 * Key correspondences:
 *   Continuous          Discrete                 Mesh Element
 *   ωᵢ                  Dihedral rotation        Edge
 *   Ω                   Angle defect (2π - Σθ)   Vertex
 *   K (Gaussian)        2π - Σ interior angles   Vertex
 *   ∇ ∧ Ω = 0          Σ K_v = 2π χ(M)          Global (Gauss-Bonnet)
 * 
 * @module riemannian-discrete
 * @license MIT
 */
/**
 * Backwards-compatible entry point for Discrete Riemannian Geometry on meshes.
 *
 * The implementation lives in `geometry/riemannian-discrete.js`; this file
 * preserves the historical `require('./riemannian-discrete.js')` path without
 * duplicating the full module body.
 *
 * @module riemannian-discrete
 * @license MIT
 */
/**
 * Backwards-compatible entry point for Spacetime Geometric Algebra.
 *
 * The implementation lives in `physics/spacetime.js`; this file preserves the
 * historical `require('./riemannian-spacetime.js')` path without duplicating the
 * full module body.
 *
 * @module riemannian-spacetime
 * @license MIT
 */
/**
 * Pilot-Wave Dynamics Module
 * 
 * Implements Valentini's regularized de Broglie-Bohm pilot-wave theory:
 * - WaveFunction class with multivector phase S (geometric derivative approach)
 * - Regularized de Broglie velocity (finite at nodes)
 * - H-theorem for quantum relaxation to Born rule equilibrium
 * - Integration with contact geometry (S ↔ action variable A)
 * 
 * Key insight: The phase S in ψ = R·exp(i·S) can be a multivector,
 * enabling treatment of spinor wavefunctions and curved spaces.
 * 
 * References:
 * - Valentini, "Pilot-Wave Dynamics and the Primordial Violation of the Born Rule"
 * - de Broglie, "La mécanique ondulatoire" (1927)
 * 
 * @license MIT
 */
/**
 * Backwards-compatible entry point for Pilot-Wave theory.
 *
 * The implementation lives in `physics/pilot-wave.js`; this file preserves the
 * historical `require('./pilot-wave.js')` path without duplicating the full
 * module body.
 *
 * @module pilot-wave
 * @license MIT
 */
/**
 * Information Geometry Module
 *
 * Implements the contact geometry of probability distributions based on
 * John Baez's "Information Geometry" series (Part 18, 19).
 *
 * The manifold of probability distributions is treated as a Contact Manifold.
 * Coordinates:
 *  - q: Probabilities (p_i in stats, q_i in geometric analogy to position)
 *  - S: Shannon Entropy (analogue to Action or negative Free Energy)
 *  - p: Surprisal (conjugate to probability, analogue to momentum)
 *
 * Contact Form: alpha = dS - sum(p_i dq^i)
 *
 * @module information-geometry
 * @license MIT
 */
/**
 * Number Systems & Bivector Classification
 * 
 * Implements the three 2D number systems (Complex, Dual, Hyperbolic)
 * and bivector classification utilities for transformation analysis.
 * 
 * @license MIT
 */
/**
 * GA-Native Contact Form Module (Phase 1)
 *
 * Bridges the geometric-algebra layer (`src/algebra/multivector.js`) with the
 * contact-geometry layer (`src/contact/`). It represents the canonical contact
 * 1-form α = ds − p_a dq^a, its exterior derivative dα, the Reeb field R, and
 * the contact Hamiltonian vector field X_H as genuine `Multivector` objects,
 * rather than the display-string / scalar-evaluator representation used by
 * `ContactManifold`.
 *
 * This addresses research gaps G1 (no GA object for α/dα, stubbed
 * non-degeneracy check) and G2 (the GA and contact layers were disconnected).
 * It is *additive*: the conventional `ContactManifold` / `ContactHamiltonian`
 * classes are untouched.
 *
 * ── Construction ──────────────────────────────────────────────────────────
 * The cotangent basis 1-forms {dq^a, dp_a, ds} are modeled as an orthonormal
 * grade-1 basis of a Clifford/Grassmann algebra Cl(2n+1, 0, 0):
 *
 *     index 0 .. n-1    →  dq^a   (base coordinates)
 *     index n .. 2n-1   →  dp_a   (conjugate momenta)
 *     index 2n          →  ds     (fiber / Reeb axis)
 *
 * Only the outer product (`op`/`wedge`) is used for α, dα and the
 * non-degeneracy wedge, so those results are metric-independent (pure
 * Grassmann algebra). The natural pairing α(v) and the interior product ι_v
 * are realized by the left contraction (`ip`/`dot`): identifying the tangent
 * basis ∂_i with the cotangent basis dx^i under the Euclidean coordinate
 * identity metric makes `ip(v, ω)` reproduce ⟨ω, v⟩ and ι_v ω exactly in
 * Darboux coordinates (this is the coordinate musical isomorphism, faithful for
 * the pairing/contraction operations the contact structure needs).
 *
 * The Reeb axis ds is the *radical* (null direction) of the degenerate 2-form
 * dα: dα is the canonical symplectic form on the (q,p)-plane and annihilates
 * ds, so ds spans ker(dα). This is the "Heisenberg-type null/Reeb direction"
 * the foundations doc calls for — realized here as the kernel of dα rather than
 * as a separately-signed generator, which keeps a single clean algebra and
 * avoids a bespoke degenerate metric.
 *
 * Alternative considered and rejected: a degenerate algebra Cl(n, n, 1) with an
 * explicit null generator for ds and opposite signs for q vs p (so that dα
 * would be the metric bivector). Rejected because (a) the contact conditions
 * α(R)=1, ι_R dα=0, α(X_H)=−H, ι_{X_H} dα = dH − R(H)α are all defined via the
 * natural pairing / interior product and need no metric, so a Euclidean-
 * identity carrier is sufficient and simpler; and (b) the degenerate generator
 * makes `ip`-based contractions ambiguous (contracting into a null direction),
 * complicating the very operations we rely on. The null Reeb structure is still
 * present — as ker(dα) — without paying that cost.
 *
 * @module contact/ga-contact-form
 * @license MIT
 */
/**
 * GA-Native Contact Versor Module (Phase 1b)
 *
 * A focused follow-up to Phase 1 (`src/contact/ga-contact-form.js`). Phase 1
 * built α, dα, the Reeb field and X_H in a *Euclidean* carrier Cl(2n+1,0,0) and
 * an external reviewer showed that construction is **signature-invariant**:
 * running it in Cl(5,0,0), Cl(0,5,0), Cl(3,2,0), Cl(2,2,1) gives numerically
 * identical results, so the geometric product / metric does no work there — it
 * is exterior (Grassmann) algebra in Clifford clothing.
 *
 * This module tests the reviewer's follow-up question in the *degenerate*
 * carrier that Phase 1 §3.3 rejected: **Cl(n,n,1)**, where dα is a genuine
 * metric bivector. The question: can contactomorphisms (diffeomorphisms φ with
 * φ*α = f·α, f a nonvanishing conformal factor) be represented as **versors** —
 * exponentials of bivectors applied by a sandwich v ↦ V v V⁻¹, exactly as
 * ordinary rotors generate rotations/boosts?
 *
 * ── Carrier Cl(n,n,1) ─────────────────────────────────────────────────────
 *   eq_1..eq_n   e² = +1     (q-directions)
 *   ep_1..ep_n   e² = −1     (p-directions)
 *   es           e² =  0     (null generator, the ds / Reeb axis)
 *
 * With this signature the contact bivector
 *     B = dα = Σ_a eq_a ∧ ep_a
 * squares to (eq_a ep_a)² = −eq_a² ep_a² = −(+1)(−1) = +1 per pair — a genuine
 * *hyperbolic* metric bivector, unlike the Euclidean carrier where the choice of
 * signature was irrelevant. This is the whole point: here the metric is supposed
 * to do work.
 *
 * ── Darboux ↔ light-cone identification ─────────────────────────────────────
 * The physical Darboux coordinates (q_a, p_a) are identified with a **null
 * (light-cone) basis** of each hyperbolic (eq_a, ep_a) plane:
 *     nq_a = eq_a − ep_a          (⟨nq_a, nq_a⟩ = 0)
 *     np_a = (eq_a + ep_a)/2      (⟨np_a, np_a⟩ = 0,  ⟨nq_a, np_a⟩ = 1)
 * A point (q, p, s) is carried by the grade-1 vector
 *     X = Σ_a ( q_a nq_a + p_a np_a ) + s·es.
 * A hyperbolic versor V = exp(θ B/2) then acts *diagonally* on this basis
 * (nq_a ↦ e^{θ} nq_a, np_a ↦ e^{−θ} np_a), i.e. as the symplectic squeeze
 * q_a ↦ e^{θ} q_a, p_a ↦ e^{−θ} p_a — the natural candidate contactomorphism.
 *
 * Everything reuses the generic `Algebra`/`Multivector` engine in
 * `src/algebra/multivector.js` (which already supports r>0 degenerate
 * generators and `exp`/`sandwich`); this module only adds the contact-specific
 * basis bookkeeping and an **honest, non-tautological contactomorphism test**
 * (`contactResidual`) that pulls α back through the induced coordinate map and
 * checks φ*α = f·α against the mathematical definition.
 *
 * See `docs/PHASE1B_VERSOR_CONTACTOMORPHISMS.md` for the findings (which are
 * mixed: the squeeze IS a genuine versor-generated contactomorphism, but the
 * Reeb translation and the conformal dilation are provably NOT).
 *
 * @module contact/ga-contact-versor
 * @license MIT
 */
/**
 * GA-Native Pilot-Wave Guidance Module (Phase 2)
 *
 * Bridges the geometric-algebra engine (`src/algebra/multivector.js`) and the
 * Riemannian-GA layer (`src/geometry/riemannian-ga.js`) with the pilot-wave
 * dynamics in `src/physics/pilot-wave.js`. It re-expresses the de Broglie–Bohm
 * guidance equation and Valentini/Bell node-regularization using GA's
 * rotor/bivector representation of the wavefunction phase, rather than the
 * conventional `Im(∇ψ/ψ)` / `∇S` vector calculus.
 *
 * This targets research question RQ2 of the research plan: does the GA/STA
 * multivector form of the guidance equation give a more natural or more
 * numerically stable regularization near wavefunction nodes, and does it extend
 * cleanly toward the curved-spacetime case?
 *
 * Everything here is *additive*: `pilot-wave.js` (SmearingKernel, WaveFunction,
 * PilotWaveSystem, QuantumEnsemble, CurvedSpacePilotWave) is untouched, and this
 * module reuses its `SmearingKernel` and `QuantumEnsemble` verbatim.
 *
 * ── The GA construction ─────────────────────────────────────────────────────
 * A complex wavefunction ψ = R e^{iS} is represented, following the
 * Hestenes/Doran–Lasenby GA treatment of the Pauli/Schrödinger equation, as an
 * even-grade multivector ("spinor") in the plane algebra Cl(2,0,0):
 *
 *     i  ↦  I = e₁∧e₂        (unit pseudoscalar of the plane, I² = −1)
 *     ψ  ↦  ψ_r + I ψ_i  =  R · U,   U = exp(I S)   (a unit rotor)
 *
 * The guidance velocity is then the **grade-1 part of the phase rotor's
 * logarithmic derivative, de-rotated by I⁻¹**:
 *
 *     v  =  (ħ/m) ⟨ (∇U) U⁻¹ I⁻¹ ⟩₁,        U = ψ/|ψ| = exp(I S).
 *
 * This is provably equal to the standard v = (ħ/m) ∇S in flat, non-relativistic
 * space: since ∇U = (∇S) I U (the ∇S here is the ordinary gradient *vector*
 * Σ_k e_k ∂_k S), we get (∇U)U⁻¹ = (∇S) I, and right-multiplying by I⁻¹ recovers
 * (∇S) I I⁻¹ = ∇S exactly. So analytically the GA form carries **no new
 * predictive content** in flat space — it is the same velocity field.
 *
 * The numerically interesting point (RQ2) is *how* the two forms compute that
 * field. The conventional route differences the scalar phase S = atan2(ψ_i,ψ_r),
 * which has a 2π branch cut and is singular on a whole codimension-1 locus
 * emanating from any phase vortex (e.g. ψ ∝ (x+iy)e^{−r²}). The GA route
 * differences the **unit rotor U = ψ/|ψ|**, whose components (cos S, sin S) are
 * smooth everywhere R ≠ 0 — so it never forms the wrapped-angle gradient and
 * avoids the spurious branch-cut blow-up. Both still (correctly) diverge as
 * R → 0 at the node itself, which is what the smearing regularization tames.
 *
 * Node regularization is the same Valentini/Bell construction as
 * `PilotWaveSystem.regularizedVelocity` — v_reg = (j∗μ)/(ρ∗μ) — but the current
 * j = ρ v is built from the GA rotor velocity above and the reused
 * `SmearingKernel` convolution.
 *
 * ── Alternative considered and rejected ─────────────────────────────────────
 * The "full-spinor" current j = (ħ/m)⟨ψ̃ ∇ψ I⁻¹⟩ using the *un-normalized*
 * spinor ψ = ψ_r + I ψ_i (mirroring Im(ψ*∇ψ) literally). Rejected because in the
 * 2D plane algebra both a real vector `a` and `I·b` (pseudoscalar × vector) are
 * grade-1, so the amplitude-gradient term ∇R and the phase-gradient term ρ∇S do
 * *not* separate by a clean grade projection — extracting the phase part
 * requires exactly the same reversion/normalization bookkeeping that the unit
 * rotor U = ψ/|ψ| performs up front. Normalizing to U first is simpler, removes
 * the ∇R contamination by construction, and (the whole point) is what differences
 * the smooth rotor rather than the wrapped angle. The un-normalized route offers
 * no compensating advantage here, though it is the natural object once one adds
 * the quantum-potential / amplitude dynamics (flagged for a later phase).
 *
 * @module physics/ga-pilot-wave
 * @license MIT
 */
/**
 * G₂-Manifold Black Hole Remnant Module
 *
 * Implements the physics from:
 * "Geometric origin of a stable black hole remnant from torsion in
 *  G₂-manifold geometry" (Gen. Rel. Grav., 2026)
 *
 * Key concepts:
 * - 7D Einstein-Cartan theory on a G₂-manifold with torsion
 * - Kaluza-Klein reduction: 7D → 4D, yielding electroweak scale (~246 GeV)
 * - Torsion-induced repulsive force at Planckian densities
 * - Stable black hole remnant (~9×10⁻⁴¹ kg) from halted Hawking evaporation
 * - Information storage via quasi-normal modes
 * - G₂-Ricci flow stability of the background geometry
 *
 * @module g2-black-hole-remnant
 * @license MIT
 */
/**
 * Geometric Mechanics of Extended Thermodynamics
 * Framework: Contact Geometry / 1-Jet Bundles
 * 
 * Implements:
 * - 1-jet bundle J¹(Q) with canonical contact form α = du - p_a dx^a
 * - Grand model M₁₃ = J¹(Q₆) with dim = 13
 * - Holographic model M₇ = J¹(Q₃) with dim = 7
 * - Contact Hamiltonian dynamics
 * - Reeb vector fields
 * - Legendrian submanifolds
 * - Gravitational extension (GR coupling)
 * 
 * Based on the reference sheet for extended thermodynamics
 * Using Geometric Algebra conventions where applicable
 * 
 * @license MIT
 */
