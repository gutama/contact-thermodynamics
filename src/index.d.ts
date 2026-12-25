/**
 * Contact Thermodynamics - TypeScript definitions
 *
 * The types of each module are next to its index.js. This file lists what the
 * root entry point exports. tests/test_types.js checks both against the code.
 */

import { Algebra, Multivector } from './algebra';
import { MeshGeometricDerivative, TriangleMesh } from './calculus';

export * as algebra from './algebra';
export * as geometry from './geometry';
export * as calculus from './calculus';
export * as contact from './contact';
export * as physics from './physics';

/** The global defined by dist/contact-thermodynamics.js */
export as namespace ExtendedThermodynamics;

/** Numerical tolerance constant */
export const EPSILON: number;

export {
    ContactManifold, ContactPoint, GrandContactManifold, HolographicContactManifold,
    GaugeExtendedManifold, ContactHamiltonian, LegendrianSubmanifold, ThermodynamicHamiltonian,
    ThermodynamicParams, DifferentialForm, Coords,
    summaryTable, grandManifold, holographicManifold, gaugeExtended
} from './contact';

export {
    ScalarField, VectorField, SplitDifferentialOperator, LeapfrogIntegrator,
    TriangleMesh, SparseMatrix, diagMatrix, MeshMultivectorField, MeshGeometricDerivative,
    applyDirichlet, boundaryDirichletMask, DirichletOptions, LeapfrogGCMesh
} from './calculus';

export {
    dot, cross, cross3, norm, normalize, vecAdd, vecSub, vecScale, invertMatrix,
    Bivector2D, Bivector3D, Bivector4D, ConnectionBivector3D,
    TangentFrame, RiemannianManifold, Sphere2D, Torus2D, HyperbolicPlane,
    Sphere3D, Torus3D, HyperbolicSpace3D,
    ConnectionBivector, Curvature2Form, GACovariantDerivative,
    GAGeodesicSolver, GeodesicSolution, GAParallelTransport, Curve, GaussBonnetIntegrator,
    MeshConnectionBivector, MeshCurvature2Form, MeshParallelTransport,
    BianchiIdentityVerifier, BianchiResult
} from './geometry';

export {
    SpacetimeFunction, SpacetimeMetric, RelativisticHamiltonian,
    ChristoffelSymbols, CovariantDerivative, ParallelTransport, SpacetimeManifoldGA,
    MetricSource, MatterFields, MatterInducedMetric, TwoMetricSystem, SpacetimeBounds,
    RelativeEntropyAction, EmergentCosmologicalConstant, ModifiedEinsteinSolver,
    EntropicGravityHamiltonian, EntropicGravityOptions,
    ConstitutiveModel, ConstitutiveParams, ConstitutiveRelation,
    ThermodynamicMatterMetric, TwoMetricSystemWithConstitutive,
    createMatterConfig, createConstitutiveRelation, StandardMetrics, ConstitutiveModels, utils,
    SmearingKernel, WaveFunction, WaveFunctionOptions, GuidanceSystem, PilotWaveSystem,
    QuantumEnsemble, ActionPhaseBridge, CurvedSpacePilotWave, createNodedWavefunction
} from './physics';

/** Entropic flow of particles on a triangle mesh */
export class EntropicMeshflow {
    readonly mesh: TriangleMesh;
    mass: number;
    /** Entropic coupling α */
    coupling: number;
    damping: number;
    /** Scalar field at each vertex */
    readonly phi: Float64Array;
    /** Entropy density of each face */
    readonly entropyDensity: Float64Array;
    /** Entropic potential V at each vertex */
    readonly entropicPotential: Float64Array;
    /** Edge lengths in the mesh metric */
    readonly g_lengths: Float64Array;
    /** Edge lengths in the metric induced by the field */
    readonly G_lengths: Float64Array;
    /** Face areas in the mesh metric */
    readonly areas_g: Float64Array;
    readonly vertexDualAreas: Float64Array;
    readonly nabla: MeshGeometricDerivative;

    constructor(mesh: TriangleMesh, options?: { mass?: number; coupling?: number; damping?: number });

    /** Set the scalar field, then recompute the entropy and its potential */
    updateField(fieldSource: Float64Array | ((p: [number, number, number], i: number) => number)): void;
    /** Force -α∇V in a face, constant over that face */
    getForce(point: { face: number; u?: number; v?: number; w?: number }): number[];
}

/** Contact geometry of the probability simplex */
export class ProbabilityManifold {
    readonly n: number;
    readonly algebra: Algebra;
    /** Basis 1-forms dq^i */
    readonly dqs: Multivector[];
    /** Basis 1-forms dp_i */
    readonly dps: Multivector[];
    readonly dS: Multivector;

    constructor(n: number);
    /** Shannon entropy S(q) */
    entropy(q: number[]): number;
    /** Surprisal p_i = -ln(q_i) - 1 */
    surprisal(q: number[]): number[];
    /** α = dS - p_i dq^i */
    contactForm(q: number[], p: number[]): Multivector;
    exteriorDerivativeAlpha(): Multivector;
    /** α ∧ (dα)^n */
    volumeForm(q: number[], p: number[]): Multivector;
    checkLegendrianCondition(q: number[]): Array<{ k: number; contraction: number; passed: boolean }>;
}
