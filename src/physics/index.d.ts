/**
 * Physics module: spacetime, entropic gravity, pilot-wave theory and black hole
 * remnants.
 */

import { Algebra, Multivector } from '../algebra';
import { ContactManifold, ContactPoint, Coords } from '../contact';
import { Bivector3D, Bivector4D, ConnectionBivector, ConnectionBivector3D, RiemannianManifold } from '../geometry';

export const EPSILON: number;

/** Function of a spacetime point (x⁰, x¹, x², x³) */
export type SpacetimeFunction<T> = (x: number[]) => T;

// ============================================================================
// SPACETIME
// ============================================================================

/** Spacetime metric g_μν(x), signature (+,-,-,-) */
export class SpacetimeMetric {
    readonly g: SpacetimeFunction<number[][]>;

    constructor(metricFunc: SpacetimeFunction<number[][]>, inverseFunc?: SpacetimeFunction<number[][]> | null);

    /** g_μν */
    covariant(x: number[]): number[][];
    /** g^μν, computed by inversion if no inverse was given */
    contravariant(x: number[]): number[][];
    invertMatrix(m: number[][]): number[][];

    static minkowski(): SpacetimeMetric;
    /** Schwarzschild metric, coordinates (t, r, θ, φ) */
    static schwarzschild(M?: number): SpacetimeMetric;
    /** FLRW metric with scale factor a(t) and curvature k = -1, 0 or 1 */
    static flrw(a: (t: number) => number, k?: number): SpacetimeMetric;
}

/** Mass-shell Hamiltonian for geodesic motion */
export class RelativisticHamiltonian {
    readonly metric: SpacetimeMetric;
    /** Particle mass */
    readonly m: number;
    /** Gauge potential A_μ */
    readonly A: SpacetimeFunction<number[]>;
    /** Electric charge */
    readonly q: number;

    constructor(
        metric: SpacetimeMetric,
        mass?: number,
        gaugePotential?: SpacetimeFunction<number[]> | null,
        charge?: number
    );

    evaluate(x: number[], p: number[]): number;
    hjResidual(
        x: number[],
        actionFunc: SpacetimeFunction<number>,
        gradA: SpacetimeFunction<number[]>
    ): number;
    geodesicEquations(x: number[], p: number[]): { xDot: number[]; pDot: number[] };
    /** Integrate a geodesic with RK4 */
    integrateGeodesic(x0: number[], p0: number[], dtau: number, steps: number): Array<{
        x: number[];
        p: number[];
        tau: number;
    }>;
}

/** Christoffel symbols and curvature tensors of a metric, by finite differences */
export class ChristoffelSymbols {
    readonly metric: SpacetimeMetric;
    readonly h: number;
    readonly dim: number;

    constructor(metric: SpacetimeMetric, h?: number);
    /** Γ^k_ij, indexed [k][i][j] */
    computeAt(x: number[]): number[][][];
    /** R^ρ_σμν, indexed [ρ][σ][μ][ν] */
    riemannAt(x: number[]): number[][][][];
    ricciAt(x: number[]): number[][];
    ricciScalarAt(x: number[]): number;
}

export class CovariantDerivative {
    readonly metric: SpacetimeMetric;
    readonly christoffel: ChristoffelSymbols;
    readonly h: number;
    readonly dim: number;

    constructor(metric: SpacetimeMetric, h?: number);
    /** ∇_i V^j, indexed [i][j] */
    ofVector(V_func: SpacetimeFunction<number[]>, x: number[]): number[][];
    divergence(V_func: SpacetimeFunction<number[]>, x: number[]): number;
    /** Laplace-Beltrami operator */
    laplacian(f_func: SpacetimeFunction<number>, x: number[]): number;
}

export class ParallelTransport {
    readonly metric: SpacetimeMetric;
    readonly christoffel: ChristoffelSymbols;
    readonly dim: number;

    constructor(metric: SpacetimeMetric, h?: number);
    transport(
        curve: (t: number) => number[],
        V_initial: number[],
        t_start: number,
        t_end: number,
        n_steps?: number
    ): Array<{ t: number; x: number[]; V: number[] }>;
    /** Holonomy matrix of a loop parametrized over [0, 1] */
    holonomy(loop: (t: number) => number[], n_steps?: number): number[][];
}

/**
 * Curvature of spacetime from an orthonormal frame in Cl(1,3). The metric must
 * be diagonal; methods throw if it is not.
 */
export class SpacetimeManifoldGA {
    readonly g: SpacetimeFunction<number[][]>;
    readonly algebra: Algebra;
    /** Finite difference step */
    h: number;

    constructor(metricFunc: SpacetimeFunction<number[][]>);

    /** Orthonormal frame: forms E^a_μ and vectors e_a^μ */
    computeTetrad(x: number[]): { forms: number[][]; vectors: number[][] };
    /** Frame forms E^a_μ, under two names */
    frame(x: number[]): { E: number[][]; e: number[][] };
    /** Connection coefficients in the frame */
    computeConnection(x: number[]): number[][][];
    /** ω_a for each frame direction */
    connectionBivector(x: number[]): Multivector[];
    /** Same as `connectionBivector` */
    curvatureTensor(x: number[]): Multivector[];
    /** Ω_ab, indexed [a][b] */
    curvature2Form(x: number[]): Multivector[][];
    /** R^a_bcd in the frame, indexed [a][b][c][d] */
    riemannTensor(x: number[]): number[][][][];
    ricciTensor(x: number[]): number[][];
    ricciScalar(x: number[]): number;
    /** Component R^1_212 */
    gaussianCurvature(x: number[]): number;
    /** ¼ R_abcd R^abcd, a quarter of the Kretschmann scalar */
    curvatureNormSquared(x: number[]): number;
}

// ============================================================================
// ENTROPIC GRAVITY
// ============================================================================

/** Any object that gives a metric; `SpacetimeMetric` is one */
export interface MetricSource {
    covariant(x: number[]): number[][];
    contravariant?(x: number[]): number[][];
}

export interface MatterFields {
    /** φ(x) */
    scalarField?: SpacetimeFunction<number>;
    /** A_μ(x) */
    vectorPotential?: SpacetimeFunction<number[]>;
    /** B_μν(x), antisymmetric */
    twoFormPotential?: SpacetimeFunction<number[][]>;
    /** R_μν(x) */
    ricciTensor?: SpacetimeFunction<number[][]>;
    differentiationStep?: number;
}

/** Metric G_μν induced by matter fields */
export class MatterInducedMetric {
    readonly phi: SpacetimeFunction<number>;
    readonly A: SpacetimeFunction<number[]>;
    readonly B: SpacetimeFunction<number[][]>;
    readonly R: SpacetimeFunction<number[][]>;
    readonly h: number;

    constructor(options?: MatterFields);

    /** F_μν = ∂_μ A_ν - ∂_ν A_μ */
    fieldStrength(x: number[]): number[][];
    /** H_μρσ H_ν^ρσ, with H = dB */
    threeFormContraction(x: number[], gInv: number[][]): number[][];
    scalarGradient(x: number[]): number[];
    /** G_μν; indices are raised with `gInv`, the identity if omitted */
    covariant(x: number[], gInv?: number[][] | null): number[][];
    contravariant(x: number[], gInv?: number[][] | null): number[][];
}

/** The pair of spacetime metric g and matter-induced metric G */
export class TwoMetricSystem {
    readonly g: MetricSource;
    readonly G: MatterInducedMetric;

    constructor(spacetimeMetric: MetricSource, matterMetric: MatterInducedMetric);

    spacetimeMetric(x: number[]): number[][];
    matterMetric(x: number[]): number[][];
    /** G - g */
    metricDifference(x: number[]): number[][];
    /** G g⁻¹ */
    metricRatio(x: number[]): number[][];
    /** √|det G / det g| */
    volumeRatio(x: number[]): number;
}

/** [min, max] of each of the four coordinates */
export type SpacetimeBounds = number[][];

/** Relative entropy of G and g */
export class RelativeEntropyAction {
    readonly system: TwoMetricSystem;
    readonly h: number;
    readonly logIterations: number;

    constructor(twoMetricSystem: TwoMetricSystem, options?: {
        integrationStep?: number;
        logIterations?: number;
    });

    /** Tr[G (ln G - ln g)] */
    localDensity(x: number[]): number;
    /** Local density with the volume measure */
    integrand(x: number[]): number;
    totalAction(bounds: SpacetimeBounds, nPoints?: number): number;
    variationWrtMetric(x: number[], h?: number): number[][];
}

export class EmergentCosmologicalConstant {
    readonly system: TwoMetricSystem;

    constructor(twoMetricSystem: TwoMetricSystem);
    localValue(x: number[]): number;
    averageValue(bounds: SpacetimeBounds, nPoints?: number): number;
    /** Description of the sign of Λ */
    classify(x: number[]): string;
}

/** Einstein equations with the entropic stress-energy added */
export class ModifiedEinsteinSolver {
    readonly system: TwoMetricSystem;
    readonly action: RelativeEntropyAction;
    readonly lambda: EmergentCosmologicalConstant;
    readonly G_newton: number;
    readonly h: number;

    constructor(twoMetricSystem: TwoMetricSystem, options?: {
        newtonConstant?: number;
        differentiationStep?: number;
    });

    einsteinTensor(x: number[], christoffel: ChristoffelSymbols): number[][];
    entropicStressEnergy(x: number[]): number[][];
    effectiveStressEnergy(x: number[], T_matter?: SpacetimeFunction<number[][]> | null): number[][];
    residual(
        x: number[],
        christoffel: ChristoffelSymbols,
        T_matter?: SpacetimeFunction<number[][]> | null
    ): number[][];
    residualNorm(
        x: number[],
        christoffel: ChristoffelSymbols,
        T_matter?: SpacetimeFunction<number[][]> | null
    ): number;
}

export interface EntropicGravityOptions {
    /** Default 1 */
    mass?: number;
    /** Default 0 */
    charge?: number;
    gaugePotential?: SpacetimeFunction<number[]>;
    /** Default 0.1 */
    entropicCoupling?: number;
    /** Use geometric algebra (default true); the metric must then be diagonal */
    useGA?: boolean;
    /** Use the curvature rather than the connection in GA mode (default true) */
    useCurvature?: boolean;
    /** Default 1e-3 in GA mode, 1e-7 otherwise */
    differentiationStep?: number;
    constitutive?: ConstitutiveRelation | null;
}

/** Contact Hamiltonian with an entropic term */
export class EntropicGravityHamiltonian {
    readonly manifold: ContactManifold;
    readonly system: TwoMetricSystem;
    readonly action: RelativeEntropyAction;
    readonly mass: number;
    readonly charge: number;
    readonly gaugePotential: SpacetimeFunction<number[]>;
    readonly entropicCoupling: number;
    readonly useGA: boolean;
    readonly useCurvature: boolean;
    readonly h: number;
    readonly constitutive: ConstitutiveRelation | null;
    /** null unless `useGA` */
    readonly gaManifold: SpacetimeManifoldGA | null;

    constructor(manifold: ContactManifold, twoMetricSystem: TwoMetricSystem, options?: EntropicGravityOptions);

    /** Unlike `ContactHamiltonian.evaluate`, takes coordinates, not a point */
    evaluate(coords: Coords): number;
    geometricPart(coords: Coords): number;
    entropicPart(coords: Coords): number;
    entropicPartGA(coords: Coords): number;
    entropicPartWithState(coords: Coords, S_thermo: number, T: number): number;
    gradient(pt: ContactPoint, h?: number | null): Coords;
    vectorField(pt: ContactPoint): Coords;
    /** Integrate with RK4 */
    flow(pt: ContactPoint, dt: number, steps?: number): ContactPoint[];
    hamiltonianEvolution(trajectory: ContactPoint[]): number[];
    entropyEvolution(trajectory: ContactPoint[]): number[];
}

export type ConstitutiveModel =
    'boltzmann' | 'linear' | 'fermi' | 'power' | 'bekenstein' | 'information';

/** Parameters of a constitutive model; each defaults to 1 */
export interface ConstitutiveParams {
    kappa?: number;
    /** Reference entropy */
    S0?: number;
    /** Reference temperature */
    T0?: number;
    beta?: number;
}

/** Scaling f(S, T) of the matter-induced metric with thermodynamic state */
export class ConstitutiveRelation {
    readonly model: ConstitutiveModel;
    readonly params: Required<ConstitutiveParams>;

    constructor(options?: { model?: ConstitutiveModel; params?: ConstitutiveParams });

    /** f(S, T) */
    scalingFactor(S: number, T: number): number;
    scalarAmplitude(S: number, T: number): number;
    fieldStrengthScale(S: number, T: number): number;
    dfdS(S: number, T: number, h?: number): number;
    dfdT(S: number, T: number, h?: number): number;
    /** T ∂²f/∂T² */
    gravitationalHeatCapacity(S: number, T: number, h?: number): number;
}

/** Matter-induced metric scaled by a constitutive relation */
export class ThermodynamicMatterMetric extends MatterInducedMetric {
    readonly constitutive: ConstitutiveRelation;
    readonly currentS: number;
    readonly currentT: number;

    constructor(options?: MatterFields, constitutive?: ConstitutiveRelation | null);
    setThermodynamicState(S: number, T: number): void;
    covariantWithState(x: number[], S: number, T: number, gInv?: number[][] | null): number[][];
}

export class TwoMetricSystemWithConstitutive extends TwoMetricSystem {
    readonly G: ThermodynamicMatterMetric;
    readonly constitutive: ConstitutiveRelation;

    /** A plain `MatterInducedMetric` is converted */
    constructor(
        spacetimeMetric: MetricSource,
        matterMetric: MatterInducedMetric,
        constitutive?: ConstitutiveRelation | null
    );
    matterMetricWithState(x: number[], S: number, T: number): number[][];
    metricDifferenceWithState(x: number[], S: number, T: number): number[][];
}

/** Example matter fields */
export function createMatterConfig(type?: 'vacuum' | 'scalar' | 'em' | 'full'): MatterInducedMetric;

export function createConstitutiveRelation(
    model: ConstitutiveModel,
    params?: ConstitutiveParams
): ConstitutiveRelation;

export const StandardMetrics: {
    minkowski(): Required<MetricSource>;
    schwarzschild(M?: number): Required<MetricSource>;
    flrw(a_func: (t: number) => number, k?: number): MetricSource;
};

export const ConstitutiveModels: {
    boltzmann(kappa?: number): ConstitutiveRelation;
    blackHole(kappa?: number): ConstitutiveRelation;
    cosmological(beta?: number): ConstitutiveRelation;
    phaseTransition(S_crit: number, T_scale: number): ConstitutiveRelation;
    informationGeometry(): ConstitutiveRelation;
};

/** 4×4 matrix functions */
export const utils: {
    mat4Add(A: number[][], B: number[][]): number[][];
    mat4Sub(A: number[][], B: number[][]): number[][];
    mat4Scale(A: number[][], s: number): number[][];
    mat4Mul(A: number[][], B: number[][]): number[][];
    mat4Trace(A: number[][]): number;
    mat4Det(m: number[][]): number;
    /** Throws `singularMessage` if the matrix is singular */
    mat4Inv(m: number[][], singularMessage?: string): number[][];
    mat4Log(A: number[][], maxIter?: number): number[][];
    mat4Exp(A: number[][], order?: number): number[][];
    mat4Identity(): number[][];
    mat4Zero(): number[][];
};

// ============================================================================
// PILOT-WAVE THEORY
// ============================================================================

/** Kernel that regularizes the guidance velocity near nodes */
export class SmearingKernel {
    readonly type: string;
    /** Current width */
    readonly width: number;
    readonly isTimeDependent: boolean;

    /** `width` can be a function of time */
    constructor(width?: number | ((t: number) => number), type?: string);
    /** Set the time at which a time-dependent width is evaluated */
    setTime(t: number): void;
    evaluate(r: number): number;
    convolve1D(field: number[], dx: number): number[];
    convolve2D(field: number[][], dx: number, dy?: number): number[][];
    toString(): string;
}

export interface WaveFunctionOptions {
    /** Default 1 */
    mass?: number;
    /** Default 1 */
    hbar?: number;
    /** Default 1 */
    dimension?: number;
}

/** Wave function R·exp(iS), at one point or sampled on a grid */
export class WaveFunction {
    readonly amplitude: number | number[];
    readonly phase: number | number[] | Multivector;
    readonly mass: number;
    readonly hbar: number;
    readonly dimension: number;
    readonly isMultivectorPhase: boolean;
    /** R², a number or an array like `amplitude` */
    readonly probabilityDensity: number | number[];
    readonly realPart: number | number[];
    readonly imagPart: number | number[];

    constructor(
        amplitude: number | number[],
        phase: number | number[] | Multivector,
        options?: WaveFunctionOptions
    );
    /** Probability current; throws unless sampled on a grid */
    current(dx?: number): number[];
    toString(): string;

    static fromCartesian(realPart: number, imagPart: number, options?: WaveFunctionOptions): WaveFunction;
    static fromCartesian(realPart: number[], imagPart: number[], options?: WaveFunctionOptions): WaveFunction;
    /** exp(ik·x) as a function of position */
    static planeWave(k: number, options?: WaveFunctionOptions): (x: number) => WaveFunction;
    static planeWave(k: number[], options?: WaveFunctionOptions): (x: number[]) => WaveFunction;
    /** Gaussian packet as a function of position */
    static gaussianPacket(
        x0: number,
        sigma: number,
        k0: number,
        options?: WaveFunctionOptions
    ): (x: number) => WaveFunction;
}

/** Anything with a guidance velocity on a grid */
export interface GuidanceSystem {
    regularizedVelocity(): number[];
}

/** Guidance velocity of a wave function sampled on a 1D grid */
export class PilotWaveSystem implements GuidanceSystem {
    readonly psi: WaveFunction;
    readonly kernel: SmearingKernel;
    /** Grid spacing */
    readonly dx: number;

    constructor(wavefunction: WaveFunction, options?: { kernel?: SmearingKernel; dx?: number });
    /** Velocity at every grid point, not finite at nodes; `position` is not used */
    deBroglieVelocity(position?: number[]): number[];
    regularizedVelocity(): number[];
    regularizedDensity(): number[];
    /** Positions of a particle; ends early if it leaves the grid */
    evolveTrajectory(x0: number, dt: number, nSteps: number): number[];
    toString(): string;
}

/** Distribution ρ on a 1D grid, compared with |ψ|² */
export class QuantumEnsemble {
    /** Normalized distribution */
    readonly rho: number[];
    readonly psi: WaveFunction;
    readonly dx: number;
    readonly kernel: SmearingKernel | null;

    constructor(distribution: number[], wavefunction: WaveFunction, dx?: number, kernel?: SmearingKernel | null);
    isInEquilibrium(tolerance?: number): boolean;
    isInRegularizedEquilibrium(kernel?: SmearingKernel | null, tolerance?: number): boolean;
    getRegularizedEquilibrium(kernel?: SmearingKernel | null): number[];
    /** Coarse-grained relative entropy; `cellSize` is in grid points */
    hFunction(cellSize?: number): number;
    hFunctionFine(): number;
    /** Advance ρ by one step of the continuity equation */
    evolve(system: GuidanceSystem, dt: number): void;
    /** Evolve, and return the H-function at the start and after each step */
    relaxation(system: GuidanceSystem, dt: number, nSteps: number, useFine?: boolean): number[];
    toString(): string;

    /** Ensemble with ρ = |ψ|² */
    static equilibrium(psi: WaveFunction, dx?: number): QuantumEnsemble;
    /** Uniform ensemble on n grid points */
    static uniform(psi: WaveFunction, n: number, dx?: number): QuantumEnsemble;
}

/** Relates the phase S to the contact action A = ħS */
export class ActionPhaseBridge {
    readonly psi: WaveFunction;
    readonly manifold: ContactManifold | null;

    constructor(psi: WaveFunction, contactManifold?: ContactManifold | null);
    phaseToAction(phase?: number | number[] | null): number | number[];
    /** ∇S on the grid */
    momentum(dx?: number): number[];
    legendrianViolation(dx?: number): number;
    /** H(x, ∂S/∂x) on the grid */
    hamiltonJacobi(hamiltonian: (x: number, p: number) => number, dx?: number): number[];
    toString(): string;
}

/** Guidance velocity on a Riemannian manifold */
export class CurvedSpacePilotWave {
    readonly psi: WaveFunction;
    readonly manifold: RiemannianManifold;
    readonly kernel: SmearingKernel;
    readonly mass: number;
    readonly hbar: number;
    /** null if it could not be built */
    readonly connection: ConnectionBivector | null;

    constructor(
        psi: WaveFunction,
        manifold: RiemannianManifold,
        kernel: SmearingKernel,
        options?: { mass?: number; hbar?: number }
    );
    curvedDeBroglieVelocity(coords: number[], h?: number): number[];
    /**
     * Transport a bivector along start + λ·tangentDir, in coordinates. It must lie
     * in the tangent space at the start; throws if it does not.
     */
    parallelTransport<B extends Bivector3D | ConnectionBivector3D | Bivector4D>(
        spinorPhase: B,
        startCoords: number[],
        tangentDir: number[],
        distance?: number,
        nSteps?: number
    ): B;
    /** Monte Carlo average over the kernel */
    regularizedVelocityCurved(coords: number[], nSamples?: number): number[];
    hasNodeNear(coords: number[], threshold?: number): boolean;
    /** Monte Carlo average over the kernel */
    regularizedDensityCurved(coords: number[], nSamples?: number): number;
    toString(): string;
}

/** Wave function on a grid, with a node at the given position */
export function createNodedWavefunction(
    nodePosition: number,
    options?: WaveFunctionOptions & { gridSize?: number; dx?: number }
): WaveFunction;

// ----- Geometric algebra form -----

export const GA_EPSILON: number;
/** Cl(2), in which the phase rotors live */
export const planeAlgebra: Algebra;
/** Unit bivector e1e2 */
export const phaseBivector: Multivector;

/** Coefficient of basis vector e_i, counted from 1 */
export function vectorComponent(mv: Multivector, i: number): number;
/** cos S + I sin S */
export function phaseRotor(S: number): Multivector;
/** (re + I im)/R, or zero at a node */
export function unitRotorFromComponents(re: number, im: number): Multivector;
/** Velocity from a rotor and its derivative along each of at most two axes */
export function guidanceFromRotor(U: Multivector, dU: Multivector[], prefactor: number): number[];
export function currentGuidanceVelocity1D(re: number[], im: number[], dx: number, prefactor?: number): number[];

export interface GAPilotWaveOptions {
    mass?: number;
    hbar?: number;
    kernel?: SmearingKernel;
}

/** Guidance on a 1D grid through phase rotors */
export class GAPilotWaveSystem1D implements GuidanceSystem {
    readonly amplitude: number[];
    readonly phase: number[];
    readonly dx: number;
    readonly mass: number;
    readonly hbar: number;
    readonly kernel: SmearingKernel;

    constructor(amplitude: number[], phase: number[], options?: GAPilotWaveOptions & { dx?: number });
    deBroglieVelocity(): number[];
    current(): number[];
    regularizedVelocity(): number[];
    regularizedDensity(): number[];
    toString(): string;
}

/** Components of a velocity field, indexed [i][j] */
export interface VelocityField2D {
    vx: number[][];
    vy: number[][];
}

/** Guidance on a 2D grid, from the real and imaginary parts of ψ */
export class GAPilotWaveField2D {
    readonly psiRe: number[][];
    readonly psiIm: number[][];
    readonly nx: number;
    readonly ny: number;
    readonly dx: number;
    readonly dy: number;
    readonly mass: number;
    readonly hbar: number;
    readonly kernel: SmearingKernel;

    constructor(
        psiRe: number[][],
        psiIm: number[][],
        options?: GAPilotWaveOptions & { dx?: number; dy?: number }
    );
    density(): number[][];
    /** From the phase rotor */
    deBroglieVelocityGA(): VelocityField2D;
    /** From the probability current */
    deBroglieVelocityCurrent(): VelocityField2D;
    /** From the wrapped phase; wrong across its branch cut */
    deBroglieVelocityPhase(): VelocityField2D;
    regularizedVelocityGA(): VelocityField2D;
    toString(): string;
}

/** Guidance on a manifold, from the phase as a function of coordinates */
export class GACurvedPilotWave {
    readonly phaseFn: (coords: number[]) => number;
    readonly manifold: Pick<RiemannianManifold, 'metricInverse'>;
    readonly mass: number;
    readonly hbar: number;
    readonly kernel: SmearingKernel;
    /** null if it could not be built */
    readonly connection: ConnectionBivector | null;

    /** `parallelTransportPhase` needs a full `RiemannianManifold` */
    constructor(
        phaseFn: (coords: number[]) => number,
        manifold: Pick<RiemannianManifold, 'metricInverse'>,
        options?: GAPilotWaveOptions
    );
    /** Velocity with the identity metric */
    flatGuidanceVelocity(coords: number[], h?: number): number[];
    curvedGuidanceVelocity(coords: number[], h?: number): number[];
    /** `phaseBivector` must lie in the tangent space at `startCoords` */
    parallelTransportPhase<B extends Bivector3D | ConnectionBivector3D | Bivector4D>(
        phaseBivector: B,
        startCoords: number[],
        tangentDir: number[],
        distance?: number,
        nSteps?: number
    ): B;
    toString(): string;
}

// ============================================================================
// G₂ BLACK HOLE REMNANTS (SI units unless noted)
// ============================================================================

export const PhysicalConstants: {
    G_N: number;
    c: number;
    hbar: number;
    k_B: number;
    GeV_to_kg: number;
    GeV_to_J: number;
    /** Planck mass */
    readonly M_Pl: number;
    readonly l_Pl: number;
    readonly t_Pl: number;
    readonly rho_Pl: number;
    readonly T_Pl: number;
    v_EW_GeV: number;
    readonly v_EW_kg: number;
    /** Stefan-Boltzmann constant */
    readonly sigma_SB: number;
};

/** Component of an antisymmetric form */
export interface FormComponent {
    indices: number[];
    value: number;
}

/** Compact 7-dimensional G₂ manifold with torsion */
export class G2Manifold {
    /** Compactification radius */
    readonly R: number;
    /** Dimensionless torsion strength */
    readonly tau0: number;
    /** Dimensions of the G₂ representations */
    readonly reps: { singlet: number; seven: number; fourteen: number; twentyseven: number };

    constructor(options?: { compactRadius?: number; torsionStrength?: number });

    /** The forms are constant; `x` is not used */
    associative3Form(x?: number[]): FormComponent[];
    coassociative4Form(x?: number[]): FormComponent[];
    crossProduct(u: number[], v: number[]): number[];
    innerProduct(u: number[], v: number[]): number;
    /** Contraction of the coassociative 4-form with u */
    hodgeStar(u: number[]): FormComponent[];
    isAssociative(u: number[], v: number[], w: number[]): { isAssociative: boolean; comass: number };
    torsionTensor(x?: number[]): { components: FormComponent[]; magnitude: number; norm: number };
    torsionClasses(): {
        tau0: number;
        tau1: number;
        tau2: number;
        tau3: number;
        type: string;
        isIntegrable: boolean;
        description: string;
    };
    metric7D(): number[][];
    volume(): number;
    toString(): string;
}

/** Einstein-Cartan theory on the G₂ manifold */
export class EinsteinCartanG2 {
    readonly g2: G2Manifold;
    readonly tau0: number;
    readonly kappa: number;

    constructor(g2: G2Manifold, options?: object);
    contorsionTensor(x?: number[]): { magnitude: number; components: FormComponent[] };
    torsionEnergyDensity(rho: number): number;
    effectivePressure(rho: number, P_matter?: number): number;
    effectiveDensity(rho: number): number;
    /** Density at which torsion stops the collapse */
    criticalDensity(): number;
    modifiedFriedmann(a: number, rho: number): number;
    ricciScalar7D(x?: number[]): number;
    einsteinTensor4D(x?: number[]): { Lambda_eff: number; torsionCorrection: number; description: string };
    toString(): string;
}

/** Reduction from 7 to 4 dimensions */
export class KaluzaKleinReduction {
    readonly ec: EinsteinCartanG2;
    readonly g2: G2Manifold;

    constructor(ec: EinsteinCartanG2);
    reduce(): {
        metric4D: string;
        scalarFields: { radion: number; torsionScalar: number };
        gaugeFields: { count: number; group: string };
        compactVolume: number;
        effectiveNewtonConstant: number;
    };
    effectiveAction4D(): {
        M_Planck_4D: number;
        Lambda_eff: number;
        kappa_4: number;
        compactVolume: number;
    };
    electroweakScale(): {
        v_EW_GeV: number;
        v_EW_kg: number;
        v_EW_measured_GeV: number;
        compactRadius: number;
        ratio_to_measured: number;
    };
    hierarchyRatio(): number;
    higgsMass(): { mass_kg: number; mass_GeV: number; measured_GeV: number };
    toString(): string;
}

export interface EvaporationStep {
    step: number;
    t: number;
    M: number;
    M_ratio: number;
    T_H: number;
    r_s: number;
    rho_interior: number;
    rho_ratio: number;
    suppression: number;
    halted: boolean;
}

/** Black hole whose evaporation stops at a remnant mass */
export class BlackHoleRemnant {
    readonly M_initial: number;
    readonly ec: EinsteinCartanG2;
    readonly tau0: number;

    constructor(M_initial: number, ec: EinsteinCartanG2);
    // `M` defaults to the initial mass
    schwarzschildRadius(M?: number): number;
    hawkingTemperature(M?: number): number;
    hawkingLuminosity(M?: number): number;
    /** dM/dt without torsion, negative */
    massLossRate(M?: number): number;
    /** Time without torsion */
    evaporationTime(M?: number): number;
    torsionRepulsivePotential(r: number, M?: number): number;
    effectivePotential(r: number, M?: number): number;
    remnantMass(): number;
    remnantRadius(): number;
    isStable(M?: number): boolean;
    evaporationWithTorsion(n_steps?: number): EvaporationStep[];
    quasiNormalModes(n_max?: number): Array<{
        n: number;
        omega: number;
        frequency: number;
        energy_J: number;
        energy_GeV: number;
    }>;
    /** Bekenstein bound of the remnant, in nats */
    informationCapacity(): number;
    toString(): string;
}

export class G2RicciFlow {
    readonly g2: G2Manifold;
    readonly tau0: number;

    constructor(g2: G2Manifold);
    flow(phi_initial: number, dt?: number, steps?: number): Array<{
        step: number;
        t: number;
        torsionNorm: number;
        fixedPointValue: number;
        deviation: number;
        isStationary: boolean;
    }>;
    stationaryCondition(tau: number): { residual: number; isStationary: boolean; fixedPoint: number };
    linearStability(tau?: number): {
        eigenvalues: number[];
        isStable: boolean;
        convergenceRate: number;
        description: string;
    };
    toString(): string;
}

/** Torsion waves on the G₂ background */
export class TorsionFieldDynamics {
    readonly g2: G2Manifold;
    readonly mass2: number;
    readonly lambda3: number;
    /** Number of grid points */
    readonly N: number;
    readonly c_tau: number;

    constructor(g2: G2Manifold, options?: { selfCoupling?: number; gridSize?: number });
    /** ω(k) */
    dispersion(k: number): number;
    groupVelocity(k: number): number;
    phaseVelocity(k: number): number;
    simulate1D(options?: {
        /** Domain length in units of R */
        L?: number;
        dt?: number;
        steps?: number;
        /** Steps between snapshots */
        snapInterval?: number;
        /** Initial profile */
        initial?: (x: number) => number;
    }): Array<{ step: number; t: number; field: number[]; energy: number }>;
    /** `_k` is not used */
    scatteringCrossSection(M: number, _k?: number): number;
    toString(): string;
}

/** Remnants as dark matter */
export class RemnantCosmology {
    readonly remnant: BlackHoleRemnant;
    readonly M_rem: number;
    readonly H0: number;
    readonly T_cmb: number;
    readonly Omega_DM: number;

    constructor(remnant: BlackHoleRemnant, options?: {
        hubbleConstant?: number;
        T_cmb?: number;
        Omega_DM?: number;
    });
    criticalDensity(): number;
    darkMatterDensity(): number;
    /** Number density needed to account for all dark matter */
    remnantNumberDensity(): number;
    omegaRemnant(n_rem: number): number;
    /** Largest mass that evaporates within the given time */
    maxEvaporatingMass(t_universe?: number): number;
    /** `_M` is not used */
    formationFraction(_M: number, delta_c?: number, sigma?: number): number;
    remnantAbundance(beta?: number): {
        n_rem: number;
        rho_rem: number;
        Omega_rem: number;
        beta: number;
        M_max_kg: number;
        canExplainDM: boolean;
        requiredBeta: number;
    };
    diffusePhotonBackground(M: number): {
        T_Hawking: number;
        E_peak_J: number;
        E_peak_GeV: number;
        wavelength: number;
        band: string;
    };
    toString(): string;
}

/** Gravitational waves from remnant formation */
export class GravitationalWaveSignature {
    readonly remnant: BlackHoleRemnant;
    readonly M_rem: number;

    constructor(remnant: BlackHoleRemnant);
    characteristicFrequency(): number;
    /** Strain at distance r */
    strainAmplitude(r: number): number;
    energySpectrum(f: number): number;
    totalEnergy(): number;
    stochasticBackground(f: number, n_rem?: number, H0?: number): number;
    ringdownWaveform(r: number, n_points?: number): Array<{ t: number; h: number }>;
    toString(): string;
}

export class InformationParadox {
    readonly remnant: BlackHoleRemnant;
    readonly M_initial: number;
    readonly M_rem: number;

    constructor(remnant: BlackHoleRemnant);
    /** Bekenstein-Hawking entropy */
    entropy(M: number): number;
    pageTime(): number;
    /** `M` defaults to the initial mass */
    scramblingTime(M?: number): number;
    pageCurve(n_points?: number): Array<{
        t_fraction: number;
        t: number;
        S_radiation: number;
        S_blackHole: number;
        M: number;
        phase: string;
    }>;
    remnantInformation(): {
        entropy_nats: number;
        bits: number;
        qubits: number;
        fraction_of_original: number;
        hasRemnant: boolean;
    };
    informationEncodingRate(n_modes?: number): number;
    toString(): string;
}

/** Black hole state in the coordinates of the grand contact manifold */
export interface GMETPoint {
    base: { q1: number; q2: number; q3: number; t: number; ell: number; S: number };
    momenta: { k1: number; k2: number; k3: number; omega: number; Delta: number; T: number };
    fiber: { A: number };
}

export interface GMETTrajectoryPoint extends GMETPoint {
    meta: { step: number; t: number; M: number; halted: boolean; suppression: number };
}

export class GMETBridge {
    readonly remnant: BlackHoleRemnant;

    constructor(remnant: BlackHoleRemnant);
    toGMETPoint(M: number, position?: number[]): GMETPoint;
    contactHamiltonian(coords: GMETPoint): number;
    evaporationTrajectory(n_steps?: number): GMETTrajectoryPoint[];
    /** α on each step of the trajectory */
    contactFormAlongTrajectory(trajectory: GMETTrajectoryPoint[]): Array<{
        step: number;
        alpha: number;
        isLegendrian: boolean;
        dA: number;
        T_dS: number;
        omega_dell: number;
    }>;
    toString(): string;
}
