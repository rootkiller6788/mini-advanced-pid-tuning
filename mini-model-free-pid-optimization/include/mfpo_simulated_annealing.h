/**
 * @file mfpo_simulated_annealing.h
 * @brief Simulated Annealing for PID Parameter Optimization
 *
 * Simulated Annealing (SA) is a stochastic global optimization method inspired
 * by the annealing process in metallurgy. It probabilistically accepts worse
 * solutions to escape local minima, with the acceptance probability decreasing
 * as the "temperature" cools.
 *
 * @section theory Theory
 * - Metropolis criterion: P(accept) = exp(-ΔE/T) for ΔE > 0
 * - Cooling schedules: exponential T_k = T_0 * α^k, logarithmic T_k = T_0 / log(k+1)
 * - Convergence: SA converges to global minimum under logarithmic cooling
 *   with probability 1 as k→∞ (Hajek 1988)
 *
 * @section refs References
 * - Kirkpatrick, Gelatt & Vecchi, "Optimization by Simulated Annealing", Science, 1983
 * - Hajek, "Cooling Schedules for Optimal Annealing", Math. of OR, 1988
 * - Ingber, "Simulated Annealing: Practice versus Theory", 1993
 *
 * @section course Course Alignment
 * - CMU 24-677: Stochastic optimization for control
 * - Stanford ENGR205: Global optimization methods
 * - Purdue ME 575: Industrial optimization techniques
 */

#ifndef MFPO_SIMULATED_ANNEALING_H
#define MFPO_SIMULATED_ANNEALING_H

#include "mfpo_types.h"

/* ==========================================================================
 * L3: Cooling Schedule Types
 * ========================================================================== */

typedef enum {
    MFPO_SA_EXPONENTIAL = 0, /**< T_k = T_0 * α^k */
    MFPO_SA_LOGARITHMIC,     /**< T_k = T_0 / log(k+2) (theoretically guaranteed) */
    MFPO_SA_LINEAR,          /**< T_k = T_0 - k * ΔT */
    MFPO_SA_FAST,            /**< T_k = T_0 / (1 + k) (fast annealing) */
    MFPO_SA_BOLTZMANN        /**< T_k = T_0 / log(k+1) (Boltzmann annealing) */
} mfpo_sa_cooling_t;

/* ==========================================================================
 * L3: Neighbor Generation Strategies
 * ========================================================================== */

typedef enum {
    MFPO_SA_NEIGHBOR_GAUSSIAN = 0, /**< x' = x + N(0, σ² I) */
    MFPO_SA_NEIGHBOR_UNIFORM,      /**< x' = x + U(-r, r) */
    MFPO_SA_NEIGHBOR_CAUCHY,       /**< x' = x + Cauchy(0, γ) (fatter tails) */
    MFPO_SA_NEIGHBOR_ADAPTIVE      /**< Step-size decreases with temperature */
} mfpo_sa_neighbor_t;

/* ==========================================================================
 * L3: SA Configuration
 * ========================================================================== */

typedef struct {
    double T0;              /**< Initial temperature */
    double T_min;           /**< Minimum temperature (stopping criterion) */
    mfpo_sa_cooling_t cooling_type; /**< Cooling schedule */
    double alpha;           /**< Cooling rate (for exponential: 0.8-0.99) */
    double beta;            /**< Linear cooling decrement */
    mfpo_sa_neighbor_t neighbor_type; /**< Neighbor generation strategy */
    double neighbor_scale;  /**< Scale parameter for neighbor generation */
    int    iter_per_temp;   /**< Iterations per temperature level (equilibration) */
    int    max_iter;        /**< Maximum total iterations */
    int    max_eval;        /**< Maximum function evaluations */
    int    reanneal;        /**< Re-anneal every N temperature steps (0 = off) */
    double reanneal_scale;  /**< Scale factor for re-annealing */
    int    seed;            /**< Random seed (0 = use time) */
} mfpo_sa_config_t;

void mfpo_sa_config_init(mfpo_sa_config_t *cfg);

/* ==========================================================================
 * L5: Simulated Annealing API
 * ========================================================================== */

int mfpo_simulated_annealing_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_sa_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history
);

/* ==========================================================================
 * L2: SA Sub-operations (exposed for testing)
 * ========================================================================== */

/** Compute current temperature given iteration number */
double mfpo_sa_temperature(const mfpo_sa_config_t *cfg, double T0, int k, int temp_level);

/** Generate a neighbor point */
void mfpo_sa_generate_neighbor(const double x[3], double x_new[3],
                                const mfpo_sa_config_t *cfg, double T);

/** Metropolis acceptance criterion: returns 1 if x_new should be accepted */
int mfpo_sa_metropolis_accept(double f_old, double f_new, double T);

/** Clamp point to parameter bounds */
void mfpo_sa_clamp_to_bounds(double x[3], const mfpo_param_bounds_t *bounds);

#endif /* MFPO_SIMULATED_ANNEALING_H */
