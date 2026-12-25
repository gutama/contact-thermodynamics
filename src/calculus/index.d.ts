/**
 * Calculus module: discrete geometric calculus on grids and triangle meshes.
 */

export const EPSILON: number;

// ============================================================================
// REGULAR GRIDS
// ============================================================================

/** Scalar field on a regular grid */
export class ScalarField {
    /** Number of grid points along each axis */
    readonly shape: number[];
    /** Grid spacing along each axis */
    readonly spacing: number[];
    readonly dim: number;
    /** Values, last axis varying fastest */
    readonly data: Float64Array;

    constructor(shape: number[], spacing: number[], data?: Float64Array | null);

    /** Position in `data` of a grid point */
    index(...coords: number[]): number;
    /** Grid indices of a position in `data` */
    coords(idx: number): number[];
    get(...coords: number[]): number;
    set(value: number, ...coords: number[]): void;
    /** Fill from a function of position */
    initFromFunction(f: (...position: number[]) => number): void;
    clone(): ScalarField;
    /** L2 norm */
    norm(): number;
}

/** Vector field on a regular grid */
export class VectorField {
    readonly shape: number[];
    readonly spacing: number[];
    readonly dim: number;
    /** Number of components of each vector */
    readonly vectorDim: number;
    /** One array of values per component */
    readonly components: Float64Array[];

    constructor(shape: number[], spacing: number[], vectorDim?: number | null);

    index(...coords: number[]): number;
    get(...coords: number[]): number[];
    set(vector: ArrayLike<number>, ...coords: number[]): void;
    getComponent(comp: number, ...coords: number[]): number;
    setComponent(comp: number, value: number, ...coords: number[]): void;
    clone(): VectorField;
}

/** Discrete geometric derivative on a regular grid */
export class SplitDifferentialOperator {
    readonly shape: number[];
    readonly spacing: number[];
    readonly dim: number;

    constructor(shape: number[], spacing: number[]);

    grad(scalarField: ScalarField): VectorField;
    div(vectorField: VectorField): ScalarField;
    laplacian(scalarField: ScalarField): ScalarField;
    /** Out-of-plane component of the curl of a 2D field */
    curl2D(vectorField: VectorField): ScalarField;
    curl3D(vectorField: VectorField): VectorField;
}

/** Time stepping for the wave and heat equations on a regular grid */
export class LeapfrogIntegrator {
    readonly nabla: SplitDifferentialOperator;
    readonly shape: number[];
    readonly spacing: number[];
    readonly dim: number;

    constructor(shape: number[], spacing: number[]);

    /** Stable time step for the wave equation */
    estimateCFL(c?: number, safety?: number): number;
    waveStep(u_prev: ScalarField, u_curr: ScalarField, dt: number, c?: number): ScalarField;
    waveSimulate(
        u0: ScalarField,
        v0: ScalarField | null,
        dt: number,
        n_steps: number,
        c?: number
    ): ScalarField;
    heatStep(u_curr: ScalarField, dt: number, alpha?: number): ScalarField;
    heatSimulate(u0: ScalarField, dt: number, n_steps: number, alpha?: number): ScalarField;
}

// ============================================================================
// TRIANGLE MESHES
// ============================================================================

/** Boundary conditions that fix the value at some vertices */
export interface DirichletOptions {
    /** 1 = fixed vertex */
    dirichletMask?: Uint8Array;
    /** Values at fixed vertices; 0 if omitted */
    dirichletValues?: Float64Array;
}

/**
 * Triangle mesh with typed array storage and precomputed topology.
 */
export class TriangleMesh {
    /** Vertex positions (nVertices * 3) */
    readonly vertices: Float64Array;
    /** Triangle indices (nFaces * 3) */
    readonly faces: Uint32Array;
    /** Number of vertices */
    readonly nVertices: number;
    /** Number of faces */
    readonly nFaces: number;
    /** Number of edges */
    readonly nEdges: number;
    /** Edge vertex pairs (nEdges * 2) */
    readonly edges: Uint32Array;
    /** Boundary vertex mask (1 = boundary) */
    readonly boundaryVertices: Uint8Array;
    /** Boundary edge mask (1 = boundary) */
    readonly boundaryEdges: Uint8Array;
    /** Edge index by vertex pair */
    readonly edgeToIdx: Map<string, number>;
    /** Faces around each vertex */
    readonly vertexTriangles: Uint32Array[];
    /** Edges around each vertex */
    readonly vertexEdges: Uint32Array[];
    /** The two faces at each edge (nEdges * 2), -1 where there is none */
    readonly edgeTriangles: Int32Array;

    constructor(
        vertices: Float64Array,
        faces: Uint32Array,
        opts?: { buildTopology?: boolean }
    );

    /** Build edge list and adjacency structures */
    buildTopology(): void;

    /** Get edge index for vertex pair */
    getEdgeIndex(v0: number, v1: number): number;

    /** Get vertex position as [x, y, z] */
    getVertex(idx: number): [number, number, number];

    /** Compute triangle areas (cached) */
    faceAreas(): Float64Array;

    /** Compute edge lengths (cached) */
    edgeLengths(): Float64Array;

    /** Compute cotan weights per edge (cached) */
    cotanWeights(): Float64Array;

    /** Compute mixed Voronoi dual areas per vertex (cached) */
    vertexDualAreas(): Float64Array;

    /** Compute unit face normals (cached, nFaces * 3) */
    faceNormals(): Float64Array;

    /** Get face normal as [nx, ny, nz] */
    getFaceNormal(faceIdx: number): [number, number, number];

    /** Compute unit edge vectors, from the lower to the higher vertex index (cached, nEdges * 3) */
    edgeVectors(): Float64Array;

    /** Get edge vector as [ex, ey, ez] */
    getEdgeVector(edgeIdx: number): [number, number, number];

    /** Compute dihedral angles at each edge (cached) */
    dihedralAngles(): Float64Array;

    /** Invalidate geometry cache after modifying vertices */
    invalidateGeometryCache(): void;

    /** Create a regular grid mesh */
    static createGrid(nx: number, ny: number, Lx?: number, Ly?: number): TriangleMesh;

    /** Create a triangulated disk mesh */
    static createDisk(nRadial: number, nAngular: number, radius?: number): TriangleMesh;

    /** Create an icosahedron (closed mesh) */
    static createIcosahedron(radius?: number): TriangleMesh;
}

/**
 * Simple sparse matrix in CSR format.
 */
export class SparseMatrix {
    readonly rows: number;
    readonly cols: number;

    constructor(rows: number, cols: number);

    /** Set entry (accumulates) */
    set(row: number, col: number, value: number): void;

    /** Get entry */
    get(row: number, col: number): number;

    /** Build CSR format for efficient matvec */
    buildCSR(): void;

    /** Matrix-vector product: y = A * x */
    matvec(x: Float64Array): Float64Array;

    /** Transpose matrix-vector product: y = Aᵀ * x */
    matvecT(x: Float64Array): Float64Array;

    /** Get diagonal entries */
    diagonal(): Float64Array;
}

/** Create a diagonal matrix from an array */
export function diagMatrix(diag: Float64Array): SparseMatrix;

/**
 * Multivector field on a mesh with staggered storage.
 * Grade 0 → Vertices, Grade 1 → Edges, Grade 2 → Faces
 */
export class MeshMultivectorField {
    readonly mesh: TriangleMesh;
    readonly grade0: Float64Array;
    readonly grade1: Float64Array;
    readonly grade2: Float64Array;

    constructor(
        mesh: TriangleMesh,
        grade0?: Float64Array | null,
        grade1?: Float64Array | null,
        grade2?: Float64Array | null
    );

    add(other: MeshMultivectorField): MeshMultivectorField;
    sub(other: MeshMultivectorField): MeshMultivectorField;
    scale(s: number): MeshMultivectorField;
    gradeSelect(k: number): MeshMultivectorField;
    clone(): MeshMultivectorField;

    static scalarField(mesh: TriangleMesh, values: Float64Array): MeshMultivectorField;
    static vectorField(mesh: TriangleMesh, values: Float64Array): MeshMultivectorField;
    static bivectorField(mesh: TriangleMesh, values: Float64Array): MeshMultivectorField;
}

/**
 * Discrete geometric derivative ∇ on triangle meshes (FTGC).
 * 
 * Implements the split differential operator: ∇ = Σᵢ eⁱ ⊗ ∂/∂xᵢ
 */
export class MeshGeometricDerivative {
    readonly mesh: TriangleMesh;

    constructor(mesh: TriangleMesh);

    /** Apply outer derivative ∇∧ (grade-raising) */
    wedge(F: MeshMultivectorField): MeshMultivectorField;

    /** Apply inner derivative ∇· (grade-lowering) */
    inner(F: MeshMultivectorField): MeshMultivectorField;

    /** Apply full geometric derivative ∇ = ∇· + ∇∧ */
    apply(F: MeshMultivectorField): MeshMultivectorField;

    /** Gradient of scalar field */
    grad(f: Float64Array): Float64Array;

    /** Divergence of vector field */
    div(V: Float64Array): Float64Array;

    /** Curl of vector field */
    curl(V: Float64Array): Float64Array;

    /** Laplacian of scalar field (cotan Laplacian) */
    laplacian(f: Float64Array, opts?: DirichletOptions): Float64Array;

    /** Build Laplacian as sparse matrix */
    laplacianMatrix(): SparseMatrix;

    /** Build weak Laplacian (without mass matrix inverse) */
    laplacianWeak(): SparseMatrix;

    /** Verify ∇∧(∇∧f) = 0 */
    verifyCurlGradZero(f: Float64Array): number;

    /** Verify ∇²(constant) ≈ 0 */
    verifyLaplacianConstantZero(c?: number): number;
}

/** Apply Dirichlet boundary conditions to a field */
export function applyDirichlet(
    f: Float64Array,
    mask: Uint8Array | null | undefined,
    values?: Float64Array
): void;

/** Create Dirichlet mask from mesh boundary vertices */
export function boundaryDirichletMask(mesh: TriangleMesh): Uint8Array;

/**
 * Leapfrog time-stepping solver using FTGC.
 */
export class LeapfrogGCMesh {
    readonly mesh: TriangleMesh;
    readonly nabla: MeshGeometricDerivative;
    /** Laplacian matrix */
    readonly L: SparseMatrix;
    /** Laplacian without the inverse mass matrix */
    readonly L_weak: SparseMatrix;
    /** Dual area of each vertex */
    readonly M: Float64Array;

    constructor(mesh: TriangleMesh);

    /** Estimate CFL time step for wave equation */
    estimateCFL(c?: number): number;

    /** Estimate CFL time step for heat equation */
    estimateCFLHeat(alpha?: number): number;

    /** One leapfrog step for wave equation */
    waveStep(
        uPrev: Float64Array,
        uCurr: Float64Array,
        dt: number,
        c?: number,
        opts?: DirichletOptions
    ): Float64Array;

    /** Simulate wave equation */
    waveSimulate(
        u0: Float64Array,
        v0: Float64Array,
        dt: number,
        nSteps: number,
        c?: number,
        opts?: DirichletOptions & {
            callback?: (step: number, u: Float64Array) => void;
        }
    ): Float64Array;

    /** Explicit Euler step for heat equation */
    heatStepExplicit(
        u: Float64Array,
        dt: number,
        alpha?: number,
        opts?: DirichletOptions
    ): Float64Array;

    /** Implicit Euler step for heat equation */
    heatStepImplicit(
        u: Float64Array,
        dt: number,
        alpha?: number,
        opts?: DirichletOptions & {
            maxIter?: number;
            tol?: number;
        }
    ): Float64Array;

    /** Simulate heat equation */
    heatSimulate(
        u0: Float64Array,
        dt: number,
        nSteps: number,
        alpha?: number,
        opts?: DirichletOptions & {
            implicit?: boolean;
            callback?: (step: number, u: Float64Array) => void;
        }
    ): Float64Array;

    /** Yee-style Maxwell step */
    maxwellStep(
        E: Float64Array,
        B: Float64Array,
        dt: number,
        c?: number
    ): { E: Float64Array; B: Float64Array };

    /** Compute L2 energy of scalar field */
    energy(u: Float64Array): number;

    /** Compute total mass of scalar field */
    mass(u: Float64Array): number;

    /** Compute variance of scalar field */
    variance(u: Float64Array): number;
}
