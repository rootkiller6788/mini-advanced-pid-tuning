/**
 * @file mfpo_pso.h
 * @brief Particle Swarm Optimization for PID Parameter Tuning
 *
 * Particle Swarm Optimization (PSO) is a population-based stochastic
 * optimization method inspired by social behavior of bird flocks and
 * fish schools. Each particle adjusts its position (PID parameters) based
 * on its own best experience and the swarm's global best.
 *
 * @section theory Theory
 * - Velocity update:
 *     v_i ← w·v_i + c₁·r₁·(pbest_i - x_i) + c₂·r₂·(gbest - x_i)
 * - Position update: x_i ← x_i + v_i
 * - Inertia weight w controls exploration/exploitation balance
 * - Constriction factor variant for guaranteed convergence (Clerc & Kennedy 2002)
 *
 * @section refs References
 * - Kennedy & Eberhart, "Particle Swarm Optimization", IEEE ICNN, 1995
 * - Clerc & Kennedy, "The Particle Swarm — Explosion, Stability, and
 *   Convergence in a Multidimensional Complex Space", IEEE TEC, 2002
 * - Shi & Eberhart, "A Modified Particle Swarm Optimizer", IEEE CEC, 1998
 *
 * @section course Course Alignment
 * - Stanford EE392: Swarm intelligence for industrial AI
 * - Berkeley ME233: Population-based optimization
 * - Tsinghua: 工业智能优化算法
 */

#ifndef MFPO_PSO_H
#define MFPO_PSO_H

#include "mfpo_types.h"

/* ==========================================================================
 * L3: Particle Structure and PSO Topology
 * ========================================================================== */

typedef enum {
    MFPO_PSO_TOPOLOGY_STAR = 0, /**< Global best (all connected) */
    MFPO_PSO_TOPOLOGY_RING,     /**< Ring topology (neighbors share local best) */
    MFPO_PSO_TOPOLOGY_VON_NEUMANN /**< Von Neumann (grid) topology */
} mfpo_pso_topology_t;

typedef enum {
    MFPO_PSO_INERTIA_LINEAR = 0,   /**< w linearly decreases from w_max to w_min */
    MFPO_PSO_INERTIA_ADAPTIVE,     /**< w adapts based on swarm diversity */
    MFPO_PSO_CONSTRICTION          /**< Clerc's constriction factor χ */
} mfpo_pso_inertia_t;

typedef struct {
    double position[3];  /**< Current position (PID parameters) */
    double velocity[3];  /**< Current velocity */
    double pbest[3];     /**< Personal best position */
    double pbest_f;      /**< Personal best cost */
    double current_f;    /**< Current cost */
} mfpo_pso_particle_t;

typedef struct {
    mfpo_pso_particle_t *particles; /**< Array of n particles */
    int    swarm_size;              /**< Number of particles */
    double gbest[3];                /**< Global best position */
    double gbest_f;                 /**< Global best cost */
    int    gbest_idx;               /**< Index of particle with global best */
} mfpo_pso_swarm_t;

/* ==========================================================================
 * L3: PSO Configuration
 * ========================================================================== */

typedef struct {
    int    swarm_size;        /**< Number of particles (typical: 20-50) */
    int    max_iter;          /**< Maximum iterations */
    int    max_eval;          /**< Maximum function evaluations */
    double w;                 /**< Inertia weight (constant mode) */
    double w_min, w_max;      /**< Inertia weight range (linear decreasing mode) */
    double c1;                /**< Cognitive acceleration coefficient */
    double c2;                /**< Social acceleration coefficient */
    double v_max[3];          /**< Maximum velocity per dimension */
    mfpo_pso_topology_t topology;
    mfpo_pso_inertia_t inertia_type;
    int    neighborhood_size; /**< Neighborhood size for ring/VN topology */
    double constriction_chi;  /**< Constriction factor (for constriction mode) */
    double tol_f;             /**< Convergence tolerance */
    int    stagnation_limit;  /**< Stop if no improvement for N iterations */
} mfpo_pso_config_t;

void mfpo_pso_config_init(mfpo_pso_config_t *cfg);

/* ==========================================================================
 * L5: PSO API
 * ========================================================================== */

int mfpo_pso_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_pso_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history
);

/* ==========================================================================
 * L2: PSO Sub-operations (exposed for testing)
 * ========================================================================== */

/** Initialize swarm around x0 with random perturbations */
void mfpo_pso_init_swarm(mfpo_pso_swarm_t *swarm, const double x0[3],
                          const mfpo_pso_config_t *cfg,
                          const mfpo_param_bounds_t *bounds);

/** Free swarm memory */
void mfpo_pso_free_swarm(mfpo_pso_swarm_t *swarm);

/** Evaluate all particles, update personal and global bests */
void mfpo_pso_evaluate_swarm(mfpo_pso_swarm_t *swarm,
                              mfpo_objective_t obj, void *userdata);

/** Update one particle's velocity */
void mfpo_pso_update_velocity(mfpo_pso_particle_t *p,
                               const double gbest[3],
                               const mfpo_pso_config_t *cfg,
                               int iter, int max_iter);

/** Update one particle's position, clamp to bounds */
void mfpo_pso_update_position(mfpo_pso_particle_t *p,
                               const mfpo_param_bounds_t *bounds,
                               const mfpo_pso_config_t *cfg);

/** Compute current inertia weight based on iteration */
double mfpo_pso_inertia_weight(const mfpo_pso_config_t *cfg,
                                int iter, int max_iter);

/** Get best neighbor in ring topology */
void mfpo_pso_ring_best(const mfpo_pso_swarm_t *swarm, int idx,
                         int nsize, double best[3], double *best_f);

/** Compute swarm diversity (average distance between particles) */
double mfpo_pso_swarm_diversity(const mfpo_pso_swarm_t *swarm);

#endif /* MFPO_PSO_H */
