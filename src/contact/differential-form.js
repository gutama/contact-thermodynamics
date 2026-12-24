/**
 * Differential Form Module
 *
 * Symbolic differential forms with a wedge product. Extracted from index.js.
 *
 * @module contact/differential-form
 * @license MIT
 */

(function (global) {
    'use strict';

    /**
     * DifferentialForm: Symbolic differential form representation
     */
    class DifferentialForm {
        constructor(degree, terms = []) {
            this.degree = degree;
            this.terms = terms; // [{coeff, basis: ['dx1', 'dx2', ...]}]
        }

        static oneForm(coord) {
            return new DifferentialForm(1, [{ coeff: 1, basis: [`d${coord}`] }]);
        }

        wedge(other) {
            const newDegree = this.degree + other.degree;
            const newTerms = [];

            for (const t1 of this.terms) {
                for (const t2 of other.terms) {
                    // Check for repeated basis elements
                    const combined = [...t1.basis, ...t2.basis];
                    const unique = new Set(combined);
                    if (unique.size === combined.length) {
                        // Compute sign from permutation
                        let sign = 1;
                        // Bubble sort to count inversions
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
            if (this.terms.length === 0) return '0';
            return this.terms.map(t => {
                const coeffStr = t.coeff === 1 ? '' : (t.coeff === -1 ? '-' : `${t.coeff}`);
                return coeffStr + t.basis.join('∧');
            }).join(' + ');
        }
    }

    // ============================================================================
    // EXPORTS
    // ============================================================================

    const DifferentialFormModule = {
        DifferentialForm
    };

    // Export for different module systems
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = DifferentialFormModule;
    } else if (typeof define === 'function' && define.amd) {
        define([], () => DifferentialFormModule);
    } else {
        global.DifferentialFormModule = DifferentialFormModule;
    }

})(typeof window !== 'undefined' ? window : global);
