/**
 * Geometry module: Riemannian geometry through geometric algebra, on smooth
 * manifolds and on triangle meshes.
 */

import { Algebra, Multivector } from '../algebra';
import { TriangleMesh } from '../calculus';

export const EPSILON: number;

// ============================================================================
// VECTORS AND MATRICES
// ============================================================================

export function dot(u: number[], v: number[]): number;
/** Cross product in 3D */
export function cross(u: number[], v: number[]): [number, number, number];
/** Same as `cross` */
export function cross3(u: number[], v: number[]): [number, number, number];
export function norm(v: number[]): number;
export function normalize(v: number[]): number[];
export function vecAdd(u: number[], v: number[]): number[];
export function vecSub(u: number[], v: number[]): number[];
export function vecScale(v: number[], s: number): number[];
export function invertMatrix(A: number[][]): number[][];

// ============================================================================
// BIVECTORS
// ============================================================================

/** Bivector in 2D */
export class Bivector2D {
    e12: number;

    constructor(e12?: number);
    add(other: Bivector2D): Bivector2D;
    sub(other: Bivector2D): Bivector2D;
    scale(s: number): Bivector2D;
    neg(): Bivector2D;
    norm(): number;
    /** ½(Bv - vB) */
    commutatorWithVector(v: number[]): number[];
    toString(): string;
}

/** Bivector in 3D: an oriented plane, or a rotation generator */
export class Bivector3D {
    e23: number;
    e31: number;
    e12: number;

    constructor(e23?: number, e31?: number, e12?: number);
    static fromWedge(u: number[], v: number[]): Bivector3D;
    /** Rotation by `angle` around `axis` */
    static fromAxisAngle(axis: number[], angle: number): Bivector3D;
    toArray(): number[];
    /** Unit rotation axis */
    axis(): number[];
    /** Rotation angle, equal to the norm */
    angle(): number;
    add(other: Bivector3D): Bivector3D;
    scale(s: number): Bivector3D;
    neg(): Bivector3D;
    normSquared(): number;
    norm(): number;
    /** ½(Bv - vB) */
    commutatorWithVector(v: number[]): number[];
    toString(): string;
}

/**
 * 3D bivector as returned by `ConnectionBivector` and `Curvature2Form`. It is
 * not an instance of the exported `Bivector3D`, and has other methods.
 */
export interface ConnectionBivector3D {
    e23: number;
    e31: number;
    e12: number;

    toArray(): number[];
    add(other: ConnectionBivector3D): ConnectionBivector3D;
    sub(other: ConnectionBivector3D): ConnectionBivector3D;
    scale(s: number): ConnectionBivector3D;
    neg(): ConnectionBivector3D;
    normSquared(): number;
    norm(): number;
    commutatorWithVector(v: number[]): number[];
    /** ½(AB - BA) */
    commutatorWithBivector(other: ConnectionBivector3D): ConnectionBivector3D;
    innerWithBivector(other: ConnectionBivector3D): number;
    toMultivector(algebra?: Algebra): Multivector;
    exp(algebra?: Algebra): Multivector;
    /** Rotor for a rotation by `angle` in this plane */
    rotor(angle: number, algebra?: Algebra): Multivector;
    toString(): string;
}

/** Bivector in 4D */
export class Bivector4D {
    e12: number;
    e13: number;
    e14: number;
    e23: number;
    e24: number;
    e34: number;

    constructor(e12?: number, e13?: number, e14?: number, e23?: number, e24?: number, e34?: number);
    static fromArray(arr: ArrayLike<number>): Bivector4D;
    static fromWedge(u: number[], v: number[]): Bivector4D;
    toArray(): number[];
    add(other: Bivector4D): Bivector4D;
    sub(other: Bivector4D): Bivector4D;
    scale(s: number): Bivector4D;
    neg(): Bivector4D;
    normSquared(): number;
    norm(): number;
    /** ½(Bv - vB) */
    commutatorWithVector(v: number[]): number[];
    /** ½(AB - BA) */
    commutatorWithBivector(other: Bivector4D): Bivector4D;
    innerWithBivector(other: Bivector4D): number;
    toMultivector(algebra?: Algebra): Multivector;
    /** Whether B ∧ B = 0 */
    isSimple(): boolean;
    exp(algebra?: Algebra): Multivector;
    toString(): string;
}

// ============================================================================
// SMOOTH MANIFOLDS
// ============================================================================

/** Tangent frame at a point, with its reciprocal frame */
export class TangentFrame {
    readonly dim: number;
    readonly ambientDim: number;
    /** Frame vectors e_i */
    readonly frame: number[][];
    /** Reciprocal vectors e^i */
    readonly reciprocal: number[][];

    constructor(frameVectors: number[][], ambientDim?: number | null);
    metric(): number[][];
    metricInverse(): number[][];
    /** Ambient vector to covariant components, v_i = e_i · v */
    lower(v: number[]): number[];
    /** Ambient vector to contravariant components, v^i = e^i · v */
    raise(v: number[]): number[];
}

/** Base class for manifolds; a subclass must provide `frame` */
export class RiemannianManifold {
    readonly dim: number;
    readonly ambientDim: number;

    constructor(dim: number, ambientDim?: number | null);
    /** Throws unless overridden */
    frame(coords: number[]): TangentFrame;
    metric(coords: number[]): number[][];
    metricInverse(coords: number[]): number[][];
    /** ∂_i e_j, indexed [i][j] */
    frameDerivatives(coords: number[], h?: number): number[][][];
}

/** 2-sphere of radius R, coordinates (θ, φ) */
export class Sphere2D extends RiemannianManifold {
    readonly R: number;
    constructor(R?: number);
    /** Position in R³ */
    embedding(coords: number[]): number[];
    theoreticalCurvature(): number;
}

/** Torus with major radius R and minor radius r, coordinates (θ, φ) */
export class Torus2D extends RiemannianManifold {
    readonly R: number;
    readonly r: number;
    constructor(R?: number, r?: number);
    /** Position in R³ */
    embedding(coords: number[]): number[];
    theoreticalCurvature(coords: number[]): number;
}

/** Hyperbolic plane, Poincaré half-plane model, coordinates (x, y) with y > 0 */
export class HyperbolicPlane extends RiemannianManifold {
    constructor();
    theoreticalCurvature(): number;
}

/** 3-sphere of radius R, coordinates (χ, θ, φ) */
export class Sphere3D extends RiemannianManifold {
    readonly R: number;
    constructor(R?: number);
    /** Position in R⁴ */
    embedding(coords: number[]): number[];
    /** Sectional curvature */
    theoreticalCurvature(): number;
    theoreticalScalarCurvature(): number;
}

/** 3-torus, coordinates (θ₁, θ₂, θ₃) */
export class Torus3D extends RiemannianManifold {
    readonly r1: number;
    readonly r2: number;
    readonly r3: number;
    constructor(r1?: number, r2?: number, r3?: number);
    /** Position in R⁴ */
    embedding(coords: number[]): number[];
    theoreticalCurvature(): number;
}

/** Hyperbolic 3-space, upper half-space model, coordinates (x, y, z) with z > 0 */
export class HyperbolicSpace3D extends RiemannianManifold {
    constructor();
    embedding(coords: number[]): number[];
    /** Sectional curvature */
    theoreticalCurvature(): number;
    theoreticalScalarCurvature(): number;
}

/** Connection bivectors ω_i of a manifold */
export class ConnectionBivector {
    readonly manifold: RiemannianManifold;

    constructor(manifold: RiemannianManifold);
    /** ω_i for each coordinate; the bivector type depends on `ambientDim` */
    computeAt(coords: number[], h?: number): ConnectionBivector3D[] | Bivector4D[];
    /** ω(u) = u^i ω_i */
    along(coords: number[], u: number[], h?: number): ConnectionBivector3D | Bivector4D;
    /** Connection term of the covariant derivative ∇_u w, in coordinate components */
    frameChange(coords: number[], u: number[], w: number[], h?: number): number[];
}

/** Curvature 2-form Ω = dω + ω ∧ ω */
export class Curvature2Form {
    readonly manifold: RiemannianManifold;
    readonly connection: ConnectionBivector;

    constructor(manifold: RiemannianManifold);
    /** Ω_ij, indexed [i][j]. On a surface, Ω_01 = K e_0 ∧ e_1 */
    compute(coords: number[], h?: number): ConnectionBivector3D[][] | Bivector4D[][];
    gaussianCurvature(coords: number[], h?: number): number;
    gaussianCurvatureViaMetric(coords: number[], h?: number): number;
    gaussianCurvatureViaShapeOperator(coords: number[], h?: number): number;
    /** From the metric alone, without an embedding */
    gaussianCurvatureViaCartan(coords: number[], h?: number): number;
    scalarCurvature(coords: number[], h?: number): number;
}

/** Covariant derivative of scalar and vector fields */
export class GACovariantDerivative {
    readonly manifold: RiemannianManifold;
    readonly connection: ConnectionBivector;

    constructor(manifold: RiemannianManifold);
    /** Derivative of a scalar field along u */
    scalarDerivative(f: (coords: number[]) => number, coords: number[], u: number[], h?: number): number;
    /** Covariant derivative of a vector field along u */
    vectorDerivative(V: (coords: number[]) => number[], coords: number[], u: number[], h?: number): number[];
    /** Connection term of ∇_v v. Along a geodesic it equals -v̇ */
    selfDerivative(coords: number[], v: number[], h?: number): number[];
}

// ============================================================================
// GEODESICS AND PARALLEL TRANSPORT
// ============================================================================

/** Times, positions and velocities along a geodesic, in coordinates */
export interface GeodesicSolution {
    t: number[];
    x: number[][];
    v: number[][];
}

export class GAGeodesicSolver {
    readonly manifold: RiemannianManifold;
    readonly connection: ConnectionBivector;

    constructor(manifold: RiemannianManifold);
    /** `dt` defaults to tFinal / 100 */
    solve(x0: number[], v0: number[], tFinal: number, dt?: number | null): GeodesicSolution;
    velocityNorm(x: number[], v: number[]): number;
    verifyArcLengthPreservation(solution: GeodesicSolution): { norms: number[]; maxDeviation: number };
}

/** A closed curve is parametrized over [0, 1] */
export type Curve = (t: number) => number[];

export class GAParallelTransport {
    readonly manifold: RiemannianManifold;
    readonly connection: ConnectionBivector;

    constructor(manifold: RiemannianManifold);
    /** Transport w0 along the curve from t0 to t1 */
    transport(curve: Curve, w0: number[], t0: number, t1: number, nSteps?: number): number[];
    transportAlongGeodesic(geodesic: GeodesicSolution, w0: number[]): { vectors: number[][] };
    holonomyAngle(loop: Curve, w0: number[], nSteps?: number): number;
    verifyGaussBonnet(loop: Curve, expectedHolonomy: number, w0: number[], nSteps?: number): {
        computed: number;
        expected: number;
        error: number;
        relativeError: number;
    };
}

/** Integrates Gaussian curvature over a rectangle in coordinates */
export class GaussBonnetIntegrator {
    readonly manifold: RiemannianManifold;
    readonly curvature: Curvature2Form;

    constructor(manifold: RiemannianManifold);
    integrate(uRange: [number, number], vRange: [number, number], nU?: number, nV?: number): number;
    verifyGaussBonnet(
        eulerCharacteristic: number,
        uRange: [number, number],
        vRange: [number, number],
        nU?: number,
        nV?: number
    ): { integral: number; expected: number; error: number; relativeError: number };
}

// ============================================================================
// TRIANGLE MESHES
// ============================================================================

/** Connection bivector at each edge of a mesh */
export class MeshConnectionBivector {
    readonly mesh: TriangleMesh;

    constructor(mesh: TriangleMesh);
    compute(): Bivector3D[];
    at(edgeIdx: number): Bivector3D;
    /** exp(-ω/2) at an edge */
    rotor(edgeIdx: number): { scalar: number; bivector: Bivector3D };
    /** Clear the cache after modifying the mesh */
    invalidate(): void;
}

/** Curvature at each vertex of a mesh, as angle defect */
export class MeshCurvature2Form {
    readonly mesh: TriangleMesh;

    constructor(mesh: TriangleMesh);
    angleDefects(): Float64Array;
    gaussianCurvature(vertexIdx: number): number;
    /** Sum of all angle defects, 2πχ */
    totalCurvature(): number;
    /** V - E + F */
    eulerCharacteristic(): number;
    curvatureBivector(vertexIdx: number): Bivector3D;
    /** Clear the cache after modifying the mesh */
    invalidate(): void;
}

export class MeshParallelTransport {
    readonly mesh: TriangleMesh;
    readonly connection: MeshConnectionBivector;

    constructor(mesh: TriangleMesh);
    transportAcrossEdge(vector: number[], edgeIdx: number, fromFace: number): number[];
    transportAlongPath(vector: number[], path: Array<{ edge: number; fromFace: number }>): number[];
    holonomyAroundVertex(vertexIdx: number, vector: number[]): {
        finalVector: number[];
        angle: number;
        defect: number;
    };
}

export interface BianchiResult {
    passed: boolean;
    totalCurvature: number;
    expectedCurvature: number;
    error: number;
    relativeError: number;
    eulerCharacteristic: number;
}

/** Checks the Bianchi identity on a mesh through the Gauss-Bonnet theorem */
export class BianchiIdentityVerifier {
    readonly mesh: TriangleMesh;
    readonly curvature: MeshCurvature2Form;

    constructor(mesh: TriangleMesh);
    verify(tolerance?: number): BianchiResult;
    verifyDetailed(): BianchiResult & {
        minCurvature: number;
        maxCurvature: number;
        positiveVertices: number;
        negativeVertices: number;
        flatVertices: number;
        topology: { vertices: number; edges: number; faces: number; euler: number; genus: number };
    };
}
