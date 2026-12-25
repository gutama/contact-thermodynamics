/**
 * Contact module: contact manifolds, Hamiltonians and Legendrian submanifolds.
 */

import { Algebra, Multivector } from '../algebra';

/** Values by coordinate name */
export type Coords = Record<string, number>;

/**
 * A point on a contact manifold
 */
export class ContactPoint {
    /** The parent manifold */
    readonly manifold: ContactManifold;
    /** Coordinate values */
    readonly coords: Coords;

    constructor(manifold: ContactManifold, coords?: Coords);

    /** Get coordinate value */
    get(coord: string): number;

    /** Set coordinate value (returns self for chaining) */
    set(coord: string, value: number): this;

    /** Create a copy of this point */
    clone(): ContactPoint;

    /** Add scaled tangent vector */
    add(tangent: Coords, dt?: number): ContactPoint;

    /** String representation */
    toString(): string;
}

/**
 * Base class for contact manifolds J¹(Q)
 */
export class ContactManifold {
    /** Base configuration coordinate names */
    readonly baseCoords: string[];
    /** Conjugate momenta coordinate names */
    readonly momentaCoords: string[];
    /** Fiber coordinate name */
    readonly fiberCoord: string;
    /** Dimension of base manifold Q */
    readonly n: number;
    /** Total dimension (2n+1) */
    readonly dim: number;
    /** Same as `dim` */
    readonly dimension: number;

    constructor(baseCoords: string[], momentaCoords: string[], fiberCoord?: string);

    /** All coordinate names in canonical order */
    readonly allCoords: string[];

    /** Check whether a coordinate belongs to this manifold */
    hasCoord(coord: string): boolean;

    /** Origin point (all coordinates zero) */
    readonly origin: ContactPoint;

    /** Create a point on the manifold */
    point(coords: Coords): ContactPoint;

    /** Symbolic representation of contact form */
    contactFormSymbolic(): string;

    /** Evaluate contact form at point with tangent vector */
    evaluateContactForm(pt: ContactPoint, tangent: Coords): number;

    /** Verify non-degeneracy α ∧ (dα)^n ≠ 0 */
    verifyContactCondition(pt: ContactPoint): number;

    factorial(n: number): number;

    /** Get Reeb vector field at a point */
    reebField(pt: ContactPoint): Coords;

    toString(): string;
}

/**
 * Grand Contact Manifold M₁₃ = J¹(Q₆)
 * 
 * Base: (q¹, q², q³, t, ℓ, S)
 * Momenta: (k₁, k₂, k₃, ω, Δ, T)
 */
export class GrandContactManifold extends ContactManifold {
    /** Physical interpretations of coordinates */
    readonly physicalInterpretations: Record<string, string>;

    constructor();

    /** Create point with physical coordinate names */
    physicalPoint(
        q1: number, q2: number, q3: number,
        t: number, ell: number, S: number,
        k1: number, k2: number, k3: number,
        omega: number, Delta: number, T: number,
        A?: number
    ): ContactPoint;

    /** Extract spatial position (q¹, q², q³) */
    spatialPosition(pt: ContactPoint): [number, number, number];

    /** Extract wave vector (k₁, k₂, k₃) */
    waveVector(pt: ContactPoint): [number, number, number];
}

/**
 * Holographic Contact Manifold M₇ = J¹(Q₃)
 * 
 * Base: (t, ℓ, S)
 * Momenta: (ω, Δ, T)
 * Emergent: q^i(t, ℓ, S)
 */
export class HolographicContactManifold extends ContactManifold {
    /** Names of emergent spatial fields */
    readonly emergentFields: string[];
    /** Physical interpretations */
    readonly physicalInterpretations: Record<string, string>;

    constructor();

    /** Create holographic point */
    holographicPoint(
        t: number, ell: number, S: number,
        omega: number, Delta: number, T: number,
        A?: number
    ): ContactPoint;

    /** Define emergent spatial configuration */
    createEmergentSpace(
        pt: ContactPoint,
        fieldFunc: (t: number, ell: number, S: number) => [number, number, number]
    ): { q1: number; q2: number; q3: number };

    /** Extend point with emergent fields */
    extendedPoint(
        pt: ContactPoint,
        emergent: { q1: number; q2: number; q3: number }
    ): Coords;
}

/**
 * Gauge-Extended Manifold M₁₅
 * 
 * Adds (φ, I) gauge pair to Grand model
 */
export class GaugeExtendedManifold extends GrandContactManifold {
    constructor();
}

/**
 * Hamiltonian dynamics on contact manifolds
 */
export class ContactHamiltonian {
    /** The contact manifold */
    readonly manifold: ContactManifold;
    /** Hamiltonian function */
    readonly H: (coords: Coords) => number;

    constructor(
        manifold: ContactManifold,
        H: (coords: Coords) => number,
        dH?: (coords: Coords) => Coords
    );

    /** Evaluate Hamiltonian at a point */
    evaluate(pt: ContactPoint): number;

    /** Compute numerical gradient */
    gradient(pt: ContactPoint, h?: number): Coords;

    /** Get Reeb component RH = ∂H/∂u */
    reebComponent(pt: ContactPoint): number;

    /** Compute contact Hamiltonian vector field X_H */
    vectorField(pt: ContactPoint): Coords;

    /** Integrate dynamics using RK4 */
    flow(pt: ContactPoint, dt: number, steps?: number): ContactPoint[];

    /** Get Hamiltonian values along trajectory */
    hamiltonianEvolution(trajectory: ContactPoint[]): number[];
}

/**
 * Legendrian submanifold defined by generating function
 */
export class LegendrianSubmanifold {
    /** The ambient contact manifold */
    readonly manifold: ContactManifold;
    /** Generating function A(x) */
    readonly A: (x: Coords) => number;

    constructor(
        manifold: ContactManifold,
        generatingFunc: (x: Coords) => number,
        dA?: (x: Coords) => Coords
    );

    /** Compute gradient of generating function */
    gradient(x: Coords, h?: number): Coords;

    /** Lift base coordinates to contact manifold */
    lift(x: Coords): ContactPoint;

    /** Verify Legendrian condition α|_L = 0 */
    verifyLegendrianCondition(x: Coords): boolean;

    /** Compute Hamilton-Jacobi residual H(x, A(x), ∂A(x)) */
    hamiltonJacobiResidual(
        x: Coords,
        hamiltonian: ContactHamiltonian
    ): number;

    /** Sample points on the Legendrian */
    sample(
        sampler: () => Coords,
        n: number
    ): ContactPoint[];
}

export interface ThermodynamicParams {
    mass?: number;
    potential?: (coords: Coords) => number;
    thermalCoupling?: number;
    scalingDimension?: number;
}

/**
 * Specialized Hamiltonians for thermodynamic systems
 */
export class ThermodynamicHamiltonian extends ContactHamiltonian {
    /** Physical parameters */
    readonly params: ThermodynamicParams;

    constructor(
        manifold: ContactManifold,
        params?: ThermodynamicParams
    );

    /** Create dispersion relation Hamiltonian H = ω - c|k| or H = ω - √(c²|k|² + m²) */
    static dispersionRelation(
        manifold: ContactManifold,
        c?: number,
        mass?: number
    ): ContactHamiltonian;

    /** Create equation of state Hamiltonian */
    static equationOfState(
        manifold: ContactManifold,
        type?: 'ideal' | 'van_der_waals'
    ): ContactHamiltonian;
}

/**
 * Symbolic differential form
 */
export class DifferentialForm {
    readonly degree: number;
    readonly terms: Array<{
        coeff: number;
        basis: string[];
    }>;

    constructor(degree: number, terms?: Array<{ coeff: number; basis: string[] }>);

    /** Create 1-form dx^a */
    static oneForm(coord: string): DifferentialForm;

    /** Wedge product */
    wedge(other: DifferentialForm): DifferentialForm;

    toString(): string;
}

/**
 * Get theory summary table
 */
export function summaryTable(): {
    columns: string[];
    rows: string[][];
};

// Factory functions
export function grandManifold(): GrandContactManifold;
export function holographicManifold(): HolographicContactManifold;
export function gaugeExtended(): GaugeExtendedManifold;

/** Contact form and its derivative as multivectors of the manifold's own algebra */
export class GAContactForm {
    readonly manifold: ContactManifold;
    readonly n: number;
    readonly dim: number;
    readonly algebra: Algebra;

    constructor(manifold: ContactManifold);

    /** Grade-1 multivector with the given components */
    oneForm(components: Coords): Multivector;
    /** Coefficient of the basis vector of `coord` */
    coeff(mv: Multivector, coord: string): number;
    /** α = du - p_a dx^a at a point */
    contactForm(pt: ContactPoint): Multivector;
    /** dα */
    contactFormDerivative(): Multivector;
    /** α ∧ (dα)^n for any given forms */
    wedgeAlphaDAlphaPower(alpha: Multivector, dAlpha: Multivector): Multivector;
    /** Compute α ∧ (dα)^n and test that it is not zero */
    nonDegeneracy(pt: ContactPoint): {
        form: Multivector;
        pseudoscalarCoeff: number;
        magnitude: number;
        isNonDegenerate: boolean;
    };
    reebField(): Multivector;
    /** Evaluate α(R), expected 1, and ι_R dα, expected 0 */
    verifyReeb(pt: ContactPoint): {
        alphaR: number;
        iRdAlpha: Multivector;
        iRdAlphaIsZero: boolean;
    };
    hamiltonianVectorField(hamiltonian: ContactHamiltonian, pt: ContactPoint): {
        vector: Multivector;
        components: Coords;
    };
    /** Residuals of the equations that define X_H; all near 0 when they hold */
    verifyHamiltonianVectorField(hamiltonian: ContactHamiltonian, pt: ContactPoint): {
        alphaX: number;
        contactResidual: number;
        symplecticResidual: number;
    };
}

export interface ContactResidual {
    /** Conformal factor in φ*α = f·α; null if it could not be determined */
    f: number | null;
    isContacto: boolean;
    residual: number;
}

/** Versors in Cl(n,n,1) acting on Darboux coordinates (q, p, s) */
export class GAContactVersor {
    readonly n: number;
    readonly dim: number;
    readonly algebra: Algebra;

    constructor(n?: number);

    /** Generator eq_a (a from 0), square +1 */
    eq(a: number): Multivector;
    /** Generator ep_a (a from 0), square -1 */
    ep(a: number): Multivector;
    /** Generator of the s direction, square 0 */
    es(): Multivector;
    /** Null vector eq_a - ep_a */
    nq(a: number): Multivector;
    /** Null vector (eq_a + ep_a)/2 */
    np(a: number): Multivector;
    /** dα = Σ eq_a ∧ ep_a */
    metricBivector(): Multivector;
    pointVector(q: number[] | number, p: number[] | number, s: number): Multivector;
    /** Inverse of `pointVector` */
    readCoords(mv: Multivector): { q: number[]; p: number[]; s: number };
    /** Squeeze by θ_a in each (q_a, p_a) plane */
    squeezeVersor(thetas: number[] | number): Multivector;
    nullTranslatorVersor(a: number, dir: 'q' | 'p', t: number): Multivector;
    /** V v V⁻¹ */
    apply(V: Multivector, v: Multivector): Multivector;
    /** Matrix of the versor's action, coordinates ordered [q..., p..., s] */
    inducedMatrix(V: Multivector): number[][];
    /** Test whether X ↦ M·X + b is a contactomorphism */
    contactResidual(M: number[][], b?: number[] | null): ContactResidual;
    versorContactResidual(V: Multivector): ContactResidual;
    static det(M: number[][]): number;
}
