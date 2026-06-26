/**
 * @file mfpo_pattern_search.c
 * @brief Pattern Search (Hooke-Jeeves) Implementation
 *
 * Implements the Hooke-Jeeves pattern search method — a deterministic
 * direct-search optimization algorithm that alternates exploratory moves
 * (coordinate-wise perturbations) with pattern moves (acceleration along
 * directions of improvement).
 *
 * @section knowledge Knowledge Coverage
 * - L1: Exploratory move, pattern move, step size definitions
 * - L2: Deterministic direct search concept
 * - L3: Step adaptation strategies, coordinate directions
 * - L4: Convergence for continuously differentiable functions (Torczon 1997)
 * - L5: Hooke-Jeeves pattern search algorithm
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_pattern_search.h"

/* ==========================================================================
 * L5: Pattern Search Configuration Initialization
 * ========================================================================== */

void mfpo_ps_config_init(mfpo_ps_config_t *cfg)
{
    if (!cfg) return;
    cfg->step_init[0]     = 0.1;
    cfg->step_init[1]     = 0.1;
    cfg->step_init[2]     = 0.1;
    cfg->step_min[0]      = 1e-6;
    cfg->step_min[1]      = 1e-6;
    cfg->step_min[2]      = 1e-6;
    cfg->step_max[0]      = 1.0;
    cfg->step_max[1]      = 1.0;
    cfg->step_max[2]      = 1.0;
    cfg->step_fac_expand  = 2.0;
    cfg->step_fac_shrink  = 0.5;
    cfg->step_strategy    = MFPO_PS_STEP_HALVE;
    cfg->max_iter         = 1000;
    cfg->max_eval         = 5000;
    cfg->tol_f            = 1e-6;
    cfg->use_rotation     = 0;
    cfg->rotation_angle   = 0.0;
}

/* ==========================================================================
 * L5: Coordinate Directions
 *
 * Standard coordinate search uses the canonical basis vectors e₁, e₂, e₃.
 * With rotation enabled, directions are rotated by angle θ in each plane,
 * which can help when the objective function's principal axes are not
 * aligned with the parameter axes (Rosenbrock's method motivation).
 * ========================================================================== */

void mfpo_ps_directions(const mfpo_ps_config_t *cfg, int dir_idx, double dir[3])
{
    dir[0] = 0.0;
    dir[1] = 0.0;
    dir[2] = 0.0;

    if (dir_idx < 3) {
        dir[dir_idx] = 1.0;
    }

    if (cfg->use_rotation && fabs(cfg->rotation_angle) > 1e-12) {
        /* Apply 2D rotation in each coordinate plane */
        double c = cos(cfg->rotation_angle);
        double s = sin(cfg->rotation_angle);
        double d0 = dir[0], d1 = dir[1];

        /* Rotate in xy-plane (indices 0,1) */
        dir[0] = c * d0 - s * d1;
        dir[1] = s * d0 + c * d1;
        /* Keep z unchanged for xy rotation */
    }
}

/* ==========================================================================
 * L2: Exploratory Move
 *
 * Tests each coordinate direction with step +step and -step.
 * If both fail, keeps original coordinate value.
 *
 * For each dimension i = 0, 1, 2:
 *   1. Try x_i + step_i → if improvement, keep and move to next dimension
 *   2. Else try x_i - step_i → if improvement, keep
 *   3. Else keep x_i unchanged
 *
 * Returns 1 if any coordinate was improved, 0 otherwise.
 * ========================================================================== */

int mfpo_ps_exploratory_move(mfpo_objective_t obj, void *userdata,
                              const double x_base[3], double f_base,
                              const double step[3],
                              const mfpo_param_bounds_t *bounds,
                              double x_new[3], double *f_new)
{
    /* Start from base point */
    x_new[0] = x_base[0];
    x_new[1] = x_base[1];
    x_new[2] = x_base[2];
    *f_new = f_base;
    int improved = 0;

    /* Test each dimension */
    for (int i = 0; i < 3; i++) {
        double xtry[3] = {x_new[0], x_new[1], x_new[2]};

        /* Try +step */
        xtry[i] = x_new[i] + step[i];
        /* Clamp to bounds */
        if (xtry[i] < bounds->Kp_min && i == 0) xtry[0] = bounds->Kp_min;
        if (xtry[i] > bounds->Kp_max && i == 0) xtry[0] = bounds->Kp_max;
        if (xtry[i] < bounds->Ki_min && i == 1) xtry[1] = bounds->Ki_min;
        if (xtry[i] > bounds->Ki_max && i == 1) xtry[1] = bounds->Ki_max;
        if (xtry[i] < bounds->Kd_min && i == 2) xtry[2] = bounds->Kd_min;
        if (xtry[i] > bounds->Kd_max && i == 2) xtry[2] = bounds->Kd_max;

        mfpo_pid_params_t pt = {xtry[0], xtry[1], xtry[2]};
        double f_try = obj(&pt, userdata);

        if (f_try < *f_new) {
            /* Improvement found with +step */
            x_new[0] = xtry[0];
            x_new[1] = xtry[1];
            x_new[2] = xtry[2];
            *f_new = f_try;
            improved = 1;
            continue; /* Move to next dimension */
        }

        /* Try -step */
        xtry[i] = x_new[i] - step[i];
        if (xtry[i] < bounds->Kp_min && i == 0) xtry[0] = bounds->Kp_min;
        if (xtry[i] > bounds->Kp_max && i == 0) xtry[0] = bounds->Kp_max;
        if (xtry[i] < bounds->Ki_min && i == 1) xtry[1] = bounds->Ki_min;
        if (xtry[i] > bounds->Ki_max && i == 1) xtry[1] = bounds->Ki_max;
        if (xtry[i] < bounds->Kd_min && i == 2) xtry[2] = bounds->Kd_min;
        if (xtry[i] > bounds->Kd_max && i == 2) xtry[2] = bounds->Kd_max;

        mfpo_pid_params_t pt2 = {xtry[0], xtry[1], xtry[2]};
        f_try = obj(&pt2, userdata);

        if (f_try < *f_new) {
            x_new[0] = xtry[0];
            x_new[1] = xtry[1];
            x_new[2] = xtry[2];
            *f_new = f_try;
            improved = 1;
        }
    }

    return improved;
}

/* ==========================================================================
 * L2: Pattern Move
 *
 * x_pattern = x_new + (x_new - x_base) = 2·x_new - x_base
 *
 * This step accelerates the search in the direction that produced
 * improvement. The pattern move extrapolates beyond the improved point.
 * ========================================================================== */

void mfpo_ps_pattern_move(const double x_base[3], const double x_new[3],
                           double x_pattern[3])
{
    x_pattern[0] = 2.0 * x_new[0] - x_base[0];
    x_pattern[1] = 2.0 * x_new[1] - x_base[1];
    x_pattern[2] = 2.0 * x_new[2] - x_base[2];
}

/* ==========================================================================
 * L3: Step Size Update
 *
 * On success: expand step → accelerate toward optimum
 * On failure: shrink step → refine search locally
 *
 * Strategies:
 * - Halve: step *= 0.5 on failure (standard Hooke-Jeeves)
 * - Golden: step *= 0.618 on failure (golden section)
 * - Adaptive: adjust step based on improvement magnitude
 * ========================================================================== */

void mfpo_ps_update_step(double step[3], int success,
                          const mfpo_ps_config_t *cfg)
{
    for (int i = 0; i < 3; i++) {
        if (success) {
            /* Expand step */
            step[i] *= cfg->step_fac_expand;
            if (step[i] > cfg->step_max[i]) {
                step[i] = cfg->step_max[i];
            }
        } else {
            /* Shrink step — allow going below min for convergence detection */
            double shrink = cfg->step_fac_shrink;
            if (cfg->step_strategy == MFPO_PS_STEP_GOLDEN) {
                shrink = 0.618; /* Golden section ratio */
            }
            step[i] *= shrink;
            /* Floor at 0 to prevent underflow, but don't clamp to step_min */
            if (step[i] < 0.0) step[i] = 0.0;
        }
    }
}

/* ==========================================================================
 * L4: Convergence Check
 *
 * Convergence when ALL step sizes have shrunk below their minimum thresholds.
 * This implies that no further improvement can be found at the current
 * resolution.
 * ========================================================================== */

int mfpo_ps_check_convergence(const double step[3],
                               const mfpo_ps_config_t *cfg)
{
    for (int i = 0; i < 3; i++) {
        if (step[i] > cfg->step_min[i]) {
            return 0; /* Not converged */
        }
    }
    return 1;
}

/* ==========================================================================
 * L5: Main Pattern Search Loop
 *
 * Algorithm (Hooke & Jeeves, 1961):
 * 1. Choose base point x_base and step sizes s
 * 2. Exploratory move from x_base → x_new
 * 3. If x_new improves over x_base:
 *    a. Pattern move: x_pattern = 2*x_new - x_base
 *    b. Exploratory move from x_pattern → x_new2
 *    c. If x_new2 better than x_new: set x_base = x_new2, expand step
 *    d. Else: set x_base = x_new
 * 4. If x_new does NOT improve: shrink step
 * 5. Repeat until convergence
 * ========================================================================== */

int mfpo_pattern_search_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_ps_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history)
{
    if (!obj || !cfg || !result) return -1;

    double x_base[3] = {x0[0], x0[1], x0[2]};
    double step[3] = {cfg->step_init[0], cfg->step_init[1], cfg->step_init[2]};

    mfpo_pid_params_t p0 = {x_base[0], x_base[1], x_base[2]};
    double f_base = obj(&p0, userdata);
    int evals = 1;
    int iter = 0;

    double best_f = f_base;
    double best_x[3] = {x_base[0], x_base[1], x_base[2]};

    if (history) {
        mfpo_history_append(history, 0, best_f, best_x[0], best_x[1], best_x[2]);
    }

    while (iter < cfg->max_iter && evals < cfg->max_eval) {

        /* Exploratory move from base point */
        double x_new[3];
        double f_new;
        int improved = mfpo_ps_exploratory_move(obj, userdata, x_base, f_base,
                                                  step, bounds, x_new, &f_new);
        evals += 6; /* Up to 6 evaluations per exploratory move (3 dims × ±) */

        if (improved && f_new < f_base - cfg->tol_f) {
            /* Pattern move */
            double x_pattern[3];
            mfpo_ps_pattern_move(x_base, x_new, x_pattern);

            /* Clamp pattern point to bounds */
            if (x_pattern[0] < bounds->Kp_min) x_pattern[0] = bounds->Kp_min;
            if (x_pattern[0] > bounds->Kp_max) x_pattern[0] = bounds->Kp_max;
            if (x_pattern[1] < bounds->Ki_min) x_pattern[1] = bounds->Ki_min;
            if (x_pattern[1] > bounds->Ki_max) x_pattern[1] = bounds->Ki_max;
            if (x_pattern[2] < bounds->Kd_min) x_pattern[2] = bounds->Kd_min;
            if (x_pattern[2] > bounds->Kd_max) x_pattern[2] = bounds->Kd_max;

            mfpo_pid_params_t pp = {x_pattern[0], x_pattern[1], x_pattern[2]};
            double f_pattern = obj(&pp, userdata);
            evals++;

            /* Exploratory move from pattern point */
            double x_new2[3];
            double f_new2;
            int improved2 = mfpo_ps_exploratory_move(obj, userdata, x_pattern,
                                                       f_pattern, step, bounds,
                                                       x_new2, &f_new2);
            evals += 6;

            if (improved2 && f_new2 < f_new - cfg->tol_f) {
                /* Pattern move successful — shift base */
                x_base[0] = x_new2[0];
                x_base[1] = x_new2[1];
                x_base[2] = x_new2[2];
                f_base = f_new2;

                /* Expand step */
                mfpo_ps_update_step(step, 1, cfg);
            } else {
                /* Pattern move failed — keep exploratory result */
                x_base[0] = x_new[0];
                x_base[1] = x_new[1];
                x_base[2] = x_new[2];
                f_base = f_new;
            }

            /* Track best */
            if (f_base < best_f) {
                best_f = f_base;
                best_x[0] = x_base[0];
                best_x[1] = x_base[1];
                best_x[2] = x_base[2];
            }

        } else {
            /* No improvement — shrink step */
            mfpo_ps_update_step(step, 0, cfg);
        }

        iter++;

        if (history) {
            mfpo_history_append(history, iter, best_f,
                                best_x[0], best_x[1], best_x[2]);
        }

        /* Check convergence */
        if (mfpo_ps_check_convergence(step, cfg)) {
            break;
        }
    }

    result->best_params.Kp = best_x[0];
    result->best_params.Ki = best_x[1];
    result->best_params.Kd = best_x[2];
    result->best_cost     = best_f;
    result->iterations    = iter;
    result->func_evals    = evals;
    result->converged     = mfpo_ps_check_convergence(step, cfg);
    result->final_tolerance = (step[0] + step[1] + step[2]) / 3.0;
    result->elapsed_time_ms = 0.0;

    return 0;
}
