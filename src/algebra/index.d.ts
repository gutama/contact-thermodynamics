/**
 * Algebra module: Clifford algebras and the number systems they contain.
 */

export const EPSILON: number;

/** Coefficients by basis blade, as a bitmap: 1 = e1, 2 = e2, 3 = e1∧e2, ... */
export type BladeCoefficients = Record<number, number>;

/** Clifford algebra Cl(p,q,r) */
export class Algebra {
    /** Number of basis vectors squaring to +1 */
    readonly p: number;
    /** Number of basis vectors squaring to -1 */
    readonly q: number;
    /** Number of basis vectors squaring to 0 */
    readonly r: number;
    /** Number of basis vectors, p + q + r */
    readonly n: number;
    /** Number of basis blades, 2^n */
    readonly size: number;
    /** Square of each basis vector */
    readonly signature: number[];
    readonly basisNames: string[];
    /** Sign of the product of two basis blades, by bitmap */
    readonly productSign: number[][];
    /** Bitmap of the product of two basis blades, by bitmap */
    readonly productResult: number[][];

    constructor(p: number, q: number, r?: number, basisNames?: string[] | null);

    scalar(s: number): Multivector;
    zero(): Multivector;
    /** Basis vector e_i, counted from 1 */
    e(i: number): Multivector;
    vector(components: ArrayLike<number>): Multivector;
    /** Bivector from its components, ordered e12, e13, ..., e23, ... */
    bivector(components: ArrayLike<number>): Multivector;
    pseudoscalar(): Multivector;

    /** Geometric product */
    gp(a: Multivector, b: Multivector): Multivector;
    /** Outer (wedge) product */
    op(a: Multivector, b: Multivector): Multivector;
    /** Inner product (left contraction) */
    ip(a: Multivector, b: Multivector): Multivector;
    /** Multiply by the inverse pseudoscalar; throws if the metric is degenerate */
    dual(a: Multivector): Multivector;
    undual(a: Multivector): Multivector;
    /** Regressive product */
    vee(a: Multivector, b: Multivector): Multivector;

    /** Rotor for a rotation by `angle` in the plane of `bivector` */
    rotor(bivector: Multivector, angle: number): Multivector;
    /** Exponential of a bivector */
    exp(bivector: Multivector): Multivector;
    /** Logarithm of a rotor */
    log(rotor: Multivector): Multivector;
    toString(): string;
}

/** Element of a Clifford algebra */
export class Multivector {
    readonly algebra: Algebra;
    /** Nonzero coefficients */
    readonly coeffs: BladeCoefficients;

    constructor(algebra: Algebra, coeffs?: BladeCoefficients);

    clone(): Multivector;
    /** The grade-g part */
    grade(g: number): Multivector;
    /** The grade-0 coefficient */
    scalar(): number;
    reverse(): Multivector;
    /** Grade involution */
    involute(): Multivector;
    /** Clifford conjugate */
    conjugate(): Multivector;

    add(other: Multivector): Multivector;
    sub(other: Multivector): Multivector;
    scale(s: number): Multivector;
    /** Geometric product */
    mul(other: Multivector): Multivector;
    wedge(other: Multivector): Multivector;
    /** Inner product (left contraction) */
    dot(other: Multivector): Multivector;
    /** Regressive product */
    vee(other: Multivector): Multivector;
    /** ½(AB - BA) */
    commutator(other: Multivector): Multivector;
    /** ½(AB + BA) */
    anticommutator(other: Multivector): Multivector;
    /** this · other · reverse(this) */
    sandwich(other: Multivector): Multivector;
    dual(): Multivector;
    undual(): Multivector;

    /** Scalar part of A · reverse(A); can be negative */
    normSq(): number;
    norm(): number;
    normalized(): Multivector;
    /** Inverse of a versor; throws if its norm is zero */
    inverse(): Multivector;
    isZero(): boolean;
    toString(): string;
}

/** Sign of B² and the transformation it generates */
export type BivectorKind = 'elliptic' | 'parabolic' | 'hyperbolic';

export const BivectorType: {
    /** B² = -1, rotation */
    ELLIPTIC: 'elliptic';
    /** B² = 0, translation */
    PARABOLIC: 'parabolic';
    /** B² = +1, boost */
    HYPERBOLIC: 'hyperbolic';
    /** Anything else */
    MIXED: 'mixed';
};

/** Complex number a + bi, i² = -1 */
export class Complex {
    a: number;
    b: number;

    constructor(a?: number, b?: number);
    add(z: Complex): Complex;
    sub(z: Complex): Complex;
    scale(s: number): Complex;
    mul(z: Complex): Complex;
    /** null when dividing by zero */
    div(z: Complex): Complex | null;
    conjugate(): Complex;
    normSq(): number;
    norm(): number;
    arg(): number;
    normalized(): Complex;
    log(): Complex;
    pow(n: number): Complex;
    toString(): string;

    /** exp(iθ) */
    static exp(theta: number): Complex;
    static unitCurve(t: number): Complex;
    static readonly type: 'elliptic';
    static readonly iSquared: -1;
}

/** Dual number a + bε, ε² = 0 */
export class Dual {
    a: number;
    b: number;

    constructor(a?: number, b?: number);
    add(z: Dual): Dual;
    sub(z: Dual): Dual;
    scale(s: number): Dual;
    mul(z: Dual): Dual;
    /** null when the divisor has no real part */
    div(z: Dual): Dual | null;
    conjugate(): Dual;
    normSq(): number;
    norm(): number;
    normalized(): Dual;
    /** null unless the real part is positive */
    log(): Dual | null;
    pow(n: number): Dual;
    toString(): string;

    /** exp(εθ) */
    static exp(theta: number): Dual;
    static unitCurve(t: number): Dual;
    /** Value and derivative of f at x by automatic differentiation */
    static differentiate(f: (z: Dual) => Dual, x: number): { value: number; derivative: number };
    static readonly type: 'parabolic';
    static readonly iSquared: 0;
}

/** Hyperbolic (split-complex) number a + bj, j² = +1 */
export class Hyperbolic {
    a: number;
    b: number;

    constructor(a?: number, b?: number);
    add(z: Hyperbolic): Hyperbolic;
    sub(z: Hyperbolic): Hyperbolic;
    scale(s: number): Hyperbolic;
    mul(z: Hyperbolic): Hyperbolic;
    /** null when the divisor is null (lightlike) */
    div(z: Hyperbolic): Hyperbolic | null;
    conjugate(): Hyperbolic;
    /** a² - b² */
    normSq(): number;
    norm(): number;
    isTimelike(): boolean;
    isSpacelike(): boolean;
    isNull(): boolean;
    /** null unless timelike with a > 0 */
    rapidity(): number | null;
    /** null for a null (lightlike) number */
    normalized(): Hyperbolic | null;
    /** null unless timelike with a > 0 */
    log(): Hyperbolic | null;
    toString(): string;

    /** exp(jφ) */
    static exp(phi: number): Hyperbolic;
    static unitCurve(t: number): Hyperbolic;
    static unitCurveLeft(t: number): Hyperbolic;
    static nullPlus(t: number): Hyperbolic;
    static nullMinus(t: number): Hyperbolic;
    /** Lorentz boost of (t, x) by rapidity φ */
    static boost(t: number, x: number, phi: number): { t: number; x: number };
    /** Relativistic velocity addition */
    static velocityAdd(v1: number, v2: number, c?: number): number;
    static readonly type: 'hyperbolic';
    static readonly iSquared: 1;
}

/** Classify a bivector by its square, expected to be normalized to -1, 0 or +1 */
export function classifyBivectorSquare(Bsquared: number): BivectorKind | 'mixed';

/** Coefficients in exp(θB/2) = s + b·B */
export function expBivectorCoeffs(theta: number, type: BivectorKind): { s: number; b: number };

/** Number system of a bivector type; null for 'mixed' */
export function getNumberSystem(type: 'elliptic'): typeof Complex;
export function getNumberSystem(type: 'parabolic'): typeof Dual;
export function getNumberSystem(type: 'hyperbolic'): typeof Hyperbolic;
export function getNumberSystem(type: string): typeof Complex | typeof Dual | typeof Hyperbolic | null;

/** Classify the pencil of two circles from their inner products */
export function classifyCirclePair(dot: number, normSq1: number, normSq2: number): {
    type: BivectorKind;
    discriminant: number;
};

/** Classify two circles from their centers and radii */
export function classifyCircles2D(
    x1: number, y1: number, r1: number,
    x2: number, y2: number, r2: number
): {
    type: BivectorKind;
    description: 'nested' | 'internally tangent' | 'intersecting' | 'externally tangent' | 'disjoint';
    inversiveDistance: number;
    centerDistance: number;
};

/** Classify a spacetime interval, signature (+,-,-,-) */
export function classifyInterval(dt: number, dx: number, dy?: number, dz?: number, c?: number): {
    type: BivectorKind;
    character: 'timelike' | 'spacelike' | 'lightlike';
    ds2: number;
};

export function createNumber(type: 'elliptic', a: number, b: number): Complex;
export function createNumber(type: 'parabolic', a: number, b: number): Dual;
export function createNumber(type: 'hyperbolic', a: number, b: number): Hyperbolic;
export function createNumber(type: BivectorKind, a: number, b: number): Complex | Dual | Hyperbolic;

export function expByType(theta: number, type: 'elliptic'): Complex;
export function expByType(theta: number, type: 'parabolic'): Dual;
export function expByType(theta: number, type: 'hyperbolic'): Hyperbolic;
export function expByType(theta: number, type: BivectorKind): Complex | Dual | Hyperbolic;
