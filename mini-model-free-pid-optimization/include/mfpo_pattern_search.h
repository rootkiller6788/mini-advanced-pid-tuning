/**
 * @file mfpo_pattern_search.h
 * @brief Pattern Search (Hooke-Jeeves) for PID Optimization
 *
 * Pattern search is a deterministic direct-search method that alternates
 * between exploratory moves (coordinate-wise search) and pattern moves
 * (acceleration along promising directions). It requires no gradient
 * information and is robust against noisy objective functions.
 *
 * @section theory Theory
 * - Exploratory move: test each coordinate ±step, keep improvement
 * - Pattern move: x_pattern = x_base + (x_new - x_base) (acceleration)
 * - Step size adaptation: halve step when no improvement, double on success
 * - Convergence: guaranteed for continuously differentiable functions
 *   (Torczon 1997)
 *
 * @section refs References
 * - Hooke & Jeeves, "Direct Search Solution of Numerical and Statistical
 *   Problems", JACM, 1961
 * - Torczon, "On the Convergence of Pattern Search Algorithms", 1997
 * - Lewis, Torczon & Trosset, "Direct Search Methods: Then and Now", 2000
 *
 * @section course Course Alignment
 * - MIT 6.302: Direct search optimization
 * - Purdue ECE 602: Numerical optimization for control
 * - Georgia Tech AE 6530: Derivative-free optimization
 */

#ifndef MFPO_PATTERN_SEARCH_H
#define MFPO_PATTERN_SEARCH_H

#include "mfpo_types.h"

/* ==========================================================================
 * L3: Pattern Search Configuration
 * ========================================================================== */

typedef enum {
    MFPO_PS_STEP_HALVE = 0,   /**< Halve step on failure (standard) */
    MFPO_PS_STEP_GOLDEN,      /**< Golden section step reduction */
    MFPO_PS_STEP_ADAPTIVE     /**< Adaptive step based on history */
} mfpo_ps_step_strategy_t;

typedef struct {
    double step_init[3];   /**< Initial step sizes for [Kp, Ki, Kd] */
    double step_min[3];    /**< Minimum step sizes (convergence criterion) */
    double step_max[3];    /**< Maximum step sizes */
    double step_fac_expand; /**< Step expansion factor on success (>1, e.g., 2.0) */
    double step_fac_shrink; /**< Step contraction factor on failure (<1, e.g., 0.5) */
    mfpo_ps_step_strategy_t step_strategy;
    int    max_iter;       /**< Maximum iterations */
    int    max_eval;       /**< Maximum function evaluations */
    double tol_f;          /**< Function value convergence tolerance */
    int    use_rotation;   /**< Use rotated coordinate directions */
    double rotation_angle; /**< Rotation angle for coordinate system */
} mfpo_ps_config_t;

void mfpo_ps_config_init(mfpo_ps_config_t *cfg);

/* ==========================================================================
 * L5: Pattern Search API
 * ========================================================================== */

int mfpo_pattern_search_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_ps_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history
);

/* ==========================================================================
 * L2: Pattern Search Sub-operations
 * ========================================================================== */

/**
 * Exploratory move: test each coordinate +step and -step.
 * Returns 1 if any improvement was found.
 */
int mfpo_ps_exploratory_move(mfpo_objective_t obj, void *userdata,
                              const double x_base[3], double f_base,
                              const double step[3],
                              const mfpo_param_bounds_t *bounds,
                              double x_new[3], double *f_new);

/**
 * Pattern move: accelerate from base point through improved point.
 * x_pattern = x_new + (x_new - x_base) = 2*x_new - x_base
 */
void mfpo_ps_pattern_move(const double x_base[3], const double x_new[3],
                           double x_pattern[3]);

/** Compute coordinate directions (identity or rotated) */
void mfpo_ps_directions(const mfpo_ps_config_t *cfg,
                         int dir_idx, double dir[3]);

/** Update step sizes based on success/failure */
void mfpo_ps_update_step(double step[3], int success,
                          const mfpo_ps_config_t *cfg);

/** Check convergence: all step sizes below minimum */
int mfpo_ps_check_convergence(const double step[3],
                               const mfpo_ps_config_t *cfg);

#endif /* MFPO_PATTERN_SEARCH_H */
