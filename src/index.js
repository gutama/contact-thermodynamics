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

(function (global) {
    'use strict';

    const EPSILON = 1e-12;

    // ============================================================================
    // CORE MODULES
    // ============================================================================
    //
    // This file only assembles the public API; every class lives in its own
    // module. In CommonJS the modules are required directly, so a broken path
    // fails loudly. Outside CommonJS the core modules must already be loaded as
    // globals, in this order: algebra/matrix4, contact/manifold,
    // contact/hamiltonian, contact/legendrian, contact/differential-form,
    // physics/spacetime-metric, physics/spacetime-connection.
    //
    // The check is on `module.exports` rather than `typeof require` because AMD
    // loaders also define `require`, but not as a synchronous CommonJS loader.

    const isCommonJS = typeof module !== 'undefined' && module.exports;

    const Core = isCommonJS ? {
        ...require('./contact/manifold.js'),
        ...require('./contact/hamiltonian.js'),
        ...require('./contact/legendrian.js'),
        ...require('./contact/differential-form.js'),
        ...require('./physics/spacetime-metric.js'),
        ...require('./physics/spacetime-connection.js')
    } : {
        ...global.ContactManifold,
        ...global.ContactHamiltonian,
        ...global.LegendrianSubmanifold,
        ...global.DifferentialFormModule,
        ...global.SpacetimeMetricModule,
        ...global.SpacetimeConnection
    };

    const {
        ContactManifold, ContactPoint, GrandContactManifold, HolographicContactManifold,
        GaugeExtendedManifold, summaryTable, grandManifold, holographicManifold, gaugeExtended,
        ContactHamiltonian, ThermodynamicHamiltonian, LegendrianSubmanifold, DifferentialForm,
        SpacetimeMetric, RelativisticHamiltonian,
        ChristoffelSymbols, CovariantDerivative, ParallelTransport
    } = Core;

    // ============================================================================
    // FEATURE MODULES (CommonJS only)
    // ============================================================================

    // Spread into the flat API. Order matters: a later module wins when two
    // export the same name (e.g. Bivector3D, dot, EPSILON).
    const flatModules = isCommonJS ? [
        // Mesh / FTGC (Discrete Geometric Calculus on Triangle Meshes)
        require('./mesh.js'),
        require('./mesh-ftgc.js'),
        require('./mesh-solvers.js'),
        // Entropic Gravity (Bianconi Framework) and its gradient flow on meshes
        require('./entropic-gravity.js'),
        require('./mesh-entropic-flow.js'),
        // Riemannian Geometry via Geometric Algebra, and geodesics
        require('./riemannian-ga.js'),
        require('./geodesic-ga.js'),
        // Geometric Calculus on Regular Grids
        require('./geometric-calculus.js'),
        // Discrete Riemannian Geometry on Meshes
        require('./riemannian-discrete.js'),
        // Spacetime GA for General Relativity, Cl(1,3)
        require('./riemannian-spacetime.js'),
        // Pilot-Wave Theory with Valentini Regularization
        require('./pilot-wave.js'),
        // Information Geometry
        require('./information-geometry.js')
    ] : [];

    // Namespaced subpackages: CT.algebra, CT.geometry, CT.calculus, ...
    const namespaces = isCommonJS ? {
        algebra: require('./algebra'),
        geometry: require('./geometry'),
        calculus: require('./calculus'),
        contact: require('./contact'),
        physics: require('./physics')
    } : { algebra: {}, geometry: {}, calculus: {}, contact: {}, physics: {} };

    // ============================================================================
    // EXPORTS
    // ============================================================================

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

    // Export for different module systems
    if (typeof module !== 'undefined' && module.exports) {
        module.exports = ExtendedThermodynamics;
    } else if (typeof define === 'function' && define.amd) {
        define([], () => ExtendedThermodynamics);
    } else {
        global.ExtendedThermodynamics = ExtendedThermodynamics;
    }

})(typeof window !== 'undefined' ? window : global);
