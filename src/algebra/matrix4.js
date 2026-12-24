/**
 * 4x4 Matrix Operations
 *
 * Shared helpers for spacetime tensors, used by the metric, connection and
 * entropic-gravity modules.
 *
 * @module algebra/matrix4
 * @license MIT
 */

(function (global) {
    'use strict';

    const EPSILON = 1e-12;
    const { abs } = Math;

    function isZero(x) { return abs(x) < EPSILON; }

    /**
     * 4x4 matrix operations for spacetime tensors
     */
    function mat4Add(A, B) {
        return A.map((row, i) => row.map((val, j) => val + B[i][j]));
    }

    function mat4Sub(A, B) {
        return A.map((row, i) => row.map((val, j) => val - B[i][j]));
    }

    function mat4Scale(A, s) {
        return A.map(row => row.map(val => val * s));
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
        return (
            m[0][0] * (m[1][1] * (m[2][2] * m[3][3] - m[2][3] * m[3][2]) - m[1][2] * (m[2][1] * m[3][3] - m[2][3] * m[3][1]) + m[1][3] * (m[2][1] * m[3][2] - m[2][2] * m[3][1])) -
            m[0][1] * (m[1][0] * (m[2][2] * m[3][3] - m[2][3] * m[3][2]) - m[1][2] * (m[2][0] * m[3][3] - m[2][3] * m[3][0]) + m[1][3] * (m[2][0] * m[3][2] - m[2][2] * m[3][0])) +
            m[0][2] * (m[1][0] * (m[2][1] * m[3][3] - m[2][3] * m[3][1]) - m[1][1] * (m[2][0] * m[3][3] - m[2][3] * m[3][0]) + m[1][3] * (m[2][0] * m[3][1] - m[2][1] * m[3][0])) -
            m[0][3] * (m[1][0] * (m[2][1] * m[3][2] - m[2][2] * m[3][1]) - m[1][1] * (m[2][0] * m[3][2] - m[2][2] * m[3][0]) + m[1][2] * (m[2][0] * m[3][1] - m[2][1] * m[3][0]))
        );
    }

    function mat4Inv(m, singularMessage = 'Singular metric in mat4Inv') {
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

        return aug.map(row => row.slice(n));
    }

    /**
     * Matrix logarithm approximation for positive-definite symmetric matrices
     * Uses series expansion: ln(I + A) ≈ A - A²/2 + A³/3 - ...
     * For metrics, we compute ln(g) via eigendecomposition approximation
     */
    function mat4Log(A, maxIter = 20) {
        // For symmetric positive-definite matrices near identity
        // ln(A) = ln(I + (A-I)) ≈ (A-I) - (A-I)²/2 + ...
        const I = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
        const AmI = mat4Sub(A, I);

        let result = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
        let power = AmI;

        for (let k = 1; k <= maxIter; k++) {
            const sign = (k % 2 === 1) ? 1 : -1;
            const term = mat4Scale(power, sign / k);
            result = mat4Add(result, term);
            power = mat4Mul(power, AmI);

            // Check convergence
            if (mat4Trace(mat4Mul(term, term)) < EPSILON * EPSILON) break;
        }

        return result;
    }

    /**
     * Matrix exponential via Padé approximation
     */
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

    /**
     * Identity matrix 4x4
     */
    function mat4Identity() {
        return [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
    }

    /**
     * Zero matrix 4x4
     */
    function mat4Zero() {
        return [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
    }

    // ============================================================================
    // EXPORTS
    // ============================================================================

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

    // Export for different module systems
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = Matrix4;
    } else if (typeof define === 'function' && define.amd) {
        define([], () => Matrix4);
    } else {
        global.Matrix4 = Matrix4;
    }

})(typeof window !== 'undefined' ? window : global);
