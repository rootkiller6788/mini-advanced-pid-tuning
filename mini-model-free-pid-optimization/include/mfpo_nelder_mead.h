/**
 * @file mfpo_nelder_mead.h
 * @brief Nelder-Mead Simplex Method for PID Optimization
 *
 * The Nelder-Mead simplex algorithm is a gradient-free direct search method
 * for multidimensional unconstrained optimization. It operates on an (n+1)-point
 * simplex in n-dimensional space, using reflection, expansion, contraction,
 * and shrink operations to converge to a local minimum.
 *
 * @section theory Theory
 * - Simplex: geometric object with n+1 vertices in R^n
 * - Operations: Reflection (α>0), Expansion (β>1), Contraction (0<γ<1), Shrink (0<δ<1)
 * - Standard coefficients: α=1, β=2, γ=0.5, δ=0.5
 * - Convergence: when simplex diameter < tolerance
 *
 * @section refs References
 * - Nelder & Mead, "A Simplex Method for Function Minimization", Computer Journal, 1965
 * - Lagarias et al., "Convergence Properties of the Nelder-Mead Simplex Method", 1998
 * - Astrom & Hagglund, "PID Controllers", 1995, Ch. 7 (optimization-based tuning)
 *
 * @section course Course Alignment
 * - MIT 6.302: Direct search optimization methods
 * - Stanford ENGR205: Gradient-free optimization
 * - CMU 24-677: Numerical optimization for control
 *
 * @section knowledge_levels Covered Knowledge Levels
 * - L1: Simplex, vertex, centroid definitions
 * - L2: Gradient-free optimization concept
 * - L3: Simplex data structure, operations
 * - L4: Convergence theory (volume reduction, diameter bound)
 * - L5: Nelder-Mead algorithm implementation
 */

#ifndef MFPO_NELDER_MEAD_H
#define MFPO_NELDER_MEAD_H

#include "mfpo_types.h"

/* ==========================================================================
 * L3: Simplex Data Structure
 * ========================================================================== */

/**
 * A single vertex in the simplex, storing its coordinates (PID params)
 * and associated function value.
 */
typedef struct {
    double x[3];  /**< Coordinates [Kp, Ki, Kd] */
    double f;     /**< Function value at this point */
} mfpo_nm_vertex_t;

/**
 * Nelder-Mead simplex with n+1 vertices for n=3 (PID parameters).
 */
typedef struct {
    mfpo_nm_vertex_t vertices[4]; /**< 4 vertices for 3-D optimization */
    double centroid[3];           /**< Centroid of best n vertices */
    int    sorted;                /**< 1 if vertices are sorted by f-value */
} mfpo_nm_simplex_t;

/* ==========================================================================
 * L3: Nelder-Mead Configuration
 * ========================================================================== */

typedef struct {
    double alpha;        /**< Reflection coefficient (default 1.0) */
    double beta;         /**< Expansion coefficient (default 2.0) */
    double gamma;        /**< Contraction coefficient (default 0.5) */
    double delta;        /**< Shrink coefficient (default 0.5) */
    double simplex_size; /**< Initial simplex edge length */
    double tol_x;        /**< Convergence tolerance on parameters */
    double tol_f;        /**< Convergence tolerance on function value */
    int    max_iter;     /**< Maximum iterations */
    int    max_eval;     /**< Maximum function evaluations */
    int    adaptive;     /**< Use adaptive parameters (Gao & Han 2012 variant) */
    int    restart;      /**< Number of restarts when converged */
    double restart_scale;/**< Scale factor for restart simplex */
} mfpo_nm_config_t;

/**
 * Initialize Nelder-Mead configuration with standard coefficients.
 * α=1.0, β=2.0, γ=0.5, δ=0.5, simplex_size=0.1, tol_x=1e-6,
 * tol_f=1e-6, max_iter=500, max_eval=2000, adaptive=0, restart=0.
 */
void mfpo_nm_config_init(mfpo_nm_config_t *cfg);

/* ==========================================================================
 * L5: Nelder-Mead Algorithm API
 * ========================================================================== */

/**
 * Run Nelder-Mead optimization for PID parameters.
 *
 * @param obj     Objective function to minimize
 * @param userdata Opaque pointer passed to objective function
 * @param bounds  Parameter bounds
 * @param x0      Initial guess [Kp, Ki, Kd]
 * @param cfg     Algorithm configuration
 * @param result  Output: optimization results
 * @param history Optional: optimization trace (can be NULL)
 * @return 0 on success, -1 on failure
 */
int mfpo_nelder_mead_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_nm_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history
);

/* ==========================================================================
 * L2: Simplex Operations (exposed for testing/analysis)
 * ========================================================================== */

/** Initialize simplex around x0 with given edge length */
void mfpo_nm_init_simplex(mfpo_nm_simplex_t *s, const double x0[3],
                          double edge_len);

/** Sort simplex vertices by function value (ascending) */
void mfpo_nm_sort_vertices(mfpo_nm_simplex_t *s);

/** Compute centroid of best n vertices (excludes worst vertex) */
void mfpo_nm_compute_centroid(const mfpo_nm_simplex_t *s, double centroid[3]);

/** Reflection: xr = x̄ + α(x̄ - x_{n+1}) */
void mfpo_nm_reflect(const double centroid[3], const double worst[3],
                     double alpha, double xr[3]);

/** Expansion: xe = x̄ + β(xr - x̄) */
void mfpo_nm_expand(const double centroid[3], const double xr[3],
                    double beta, double xe[3]);

/** Outside contraction: xoc = x̄ + γ(xr - x̄) */
void mfpo_nm_contract_outside(const double centroid[3], const double xr[3],
                               double gamma, double xoc[3]);

/** Inside contraction: xic = x̄ - γ(x̄ - x_{n+1}) */
void mfpo_nm_contract_inside(const double centroid[3], const double worst[3],
                              double gamma, double xic[3]);

/** Shrink all vertices toward the best vertex */
void mfpo_nm_shrink(mfpo_nm_simplex_t *s, double delta);

/** Check simplex convergence — diameter < tol_x and f-range < tol_f */
int mfpo_nm_check_convergence(const mfpo_nm_simplex_t *s,
                               double tol_x, double tol_f);

/** Clamp a point x[3] to bounds */
void mfpo_nm_clamp_to_bounds(double x[3], const mfpo_param_bounds_t *bounds);

/** Compute simplex diameter (max Euclidean distance between any two vertices) */
double mfpo_nm_diameter(const mfpo_nm_simplex_t *s);

/** Compute simplex volume (determinant of edge vectors) */
double mfpo_nm_volume(const mfpo_nm_simplex_t *s);

#endif /* MFPO_NELDER_MEAD_H */
