/**
 * @file mfpo_simulated_annealing.c
 * @brief Simulated Annealing for PID Optimization
 *
 * Implements the simulated annealing algorithm based on the Metropolis-Hastings
 * acceptance criterion and configurable cooling schedules for global
 * optimization of PID parameters.
 *
 * @section knowledge Knowledge Coverage
 * - L1: Temperature, cooling schedule, Metropolis criterion definitions
 * - L2: Stochastic global optimization concept
 * - L3: Cooling schedule variants, neighbor generation strategies
 * - L4: Convergence guarantees for logarithmic cooling (Hajek 1988)
 * - L5: Simulated annealing algorithm implementation
 */

#define _USE_MATH_DEFINES
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_simulated_annealing.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

extern double mfpo_rand_uniform(void);
extern double mfpo_rand_gaussian(void);
extern void   mfpo_rand_seed(unsigned int seed);

/* ==========================================================================
 * L5: SA Configuration Initialization
 *
 * Default parameters based on best practices:
 * - T0 large enough to accept ~80% of initial moves
 * - α = 0.95 for exponential cooling (typical range 0.8-0.99)
 * - iter_per_temp = 10·dimension for equilibration
 * ========================================================================== */

void mfpo_sa_config_init(mfpo_sa_config_t *cfg)
{
    if (!cfg) return;
    cfg->T0             = 100.0;
    cfg->T_min          = 1e-6;
    cfg->cooling_type   = MFPO_SA_EXPONENTIAL;
    cfg->alpha          = 0.95;
    cfg->beta           = 0.01;
    cfg->neighbor_type  = MFPO_SA_NEIGHBOR_GAUSSIAN;
    cfg->neighbor_scale = 0.1;
    cfg->iter_per_temp  = 30;  /* ~10 × dimension=3 */
    cfg->max_iter       = 5000;
    cfg->max_eval       = 10000;
    cfg->reanneal       = 0;
    cfg->reanneal_scale = 0.5;
    cfg->seed           = 42;
}

/* ==========================================================================
 * L2: Temperature Computation (Cooling Schedule)
 *
 * Different cooling schedules trade off convergence speed vs. guarantee:
 *
 * Exponential (fast, no guarantee):
 *   T_k = T₀ · α^k
 *
 * Logarithmic (slow, guaranteed convergence):
 *   T_k = T₀ / log(k + 2)   (Hajek, 1988)
 *
 * Linear (simple, predictable):
 *   T_k = max(T_min, T₀ - k · β)
 *
 * Fast (Szu & Hartley, 1987):
 *   T_k = T₀ / (1 + k)
 *
 * Boltzmann (Geman & Geman, 1984):
 *   T_k = T₀ / log(k + 1)  (compared to logarithmic: starts with log(2))
 * ========================================================================== */

double mfpo_sa_temperature(const mfpo_sa_config_t *cfg, double T0,
                            int k, int temp_level)
{
    (void)cfg;
    (void)k;
    switch (cfg->cooling_type) {
        case MFPO_SA_EXPONENTIAL:
            return T0 * pow(cfg->alpha, (double)temp_level);

        case MFPO_SA_LOGARITHMIC:
            return T0 / log((double)(temp_level + 2));

        case MFPO_SA_LINEAR:
            {
                double T = T0 - (double)temp_level * cfg->beta;
                return (T > cfg->T_min) ? T : cfg->T_min;
            }

        case MFPO_SA_FAST:
            return T0 / (1.0 + (double)temp_level);

        case MFPO_SA_BOLTZMANN:
            return T0 / log((double)(temp_level + 1));

        default:
            return T0;
    }
}

/* ==========================================================================
 * L3: Neighbor Generation
 *
 * Generates a candidate point x' given current point x and temperature T.
 * The step size should be temperature-dependent to allow:
 * - Large jumps at high T (exploration)
 * - Small adjustments at low T (exploitation)
 *
 * Neighbor strategies:
 * - Gaussian: x' = x + T·N(0, σ²·I)  — smooth, isotropic
 * - Uniform: x' = x + T·U(-r, r)     — bounded support
 * - Cauchy: x' = x + T·Cauchy(0, γ)  — heavy tails, better escape from local minima
 * - Adaptive: step σ ∝ √T            — step size scales with temperature
 * ========================================================================== */

void mfpo_sa_generate_neighbor(const double x[3], double x_new[3],
                                const mfpo_sa_config_t *cfg, double T)
{
    double scale = cfg->neighbor_scale;

    for (int i = 0; i < 3; i++) {
        double step;
        switch (cfg->neighbor_type) {
            case MFPO_SA_NEIGHBOR_GAUSSIAN:
                step = T * scale * mfpo_rand_gaussian();
                break;

            case MFPO_SA_NEIGHBOR_UNIFORM:
                step = T * scale * (2.0 * mfpo_rand_uniform() - 1.0);
                break;

            case MFPO_SA_NEIGHBOR_CAUCHY:
                /* Cauchy(0, γ) via inverse CDF: γ · tan(π(U-0.5)) */
                {
                    double u = mfpo_rand_uniform();
                    double cauchy = tan(M_PI * (u - 0.5));
                    step = T * scale * cauchy;
                    /* Clip extreme values */
                    if (step > 10.0 * T * scale) step = 10.0 * T * scale;
                    if (step < -10.0 * T * scale) step = -10.0 * T * scale;
                }
                break;

            case MFPO_SA_NEIGHBOR_ADAPTIVE:
                /* Step size ∝ √T */
                step = sqrt(T) * scale * mfpo_rand_gaussian();
                break;

            default:
                step = 0.0;
                break;
        }
        x_new[i] = x[i] + step;
    }
}

/* ==========================================================================
 * L4: Metropolis Acceptance Criterion
 *
 * Accept x_new with probability:
 *   P = 1                           if f_new ≤ f_old
 *   P = exp(-(f_new - f_old) / T)   if f_new > f_old
 *
 * This satisfies detailed balance, ensuring the algorithm's stationary
 * distribution is the Boltzmann distribution ∝ exp(-f(x)/T).
 *
 * At T→0, only downhill moves are accepted → converges to local minimum.
 * At T→∞, all moves are accepted → random walk over search space.
 * ========================================================================== */

int mfpo_sa_metropolis_accept(double f_old, double f_new, double T)
{
    if (f_new <= f_old) return 1;  /* Always accept improvement */

    /* Probabilistic acceptance of worse solution */
    double delta = f_new - f_old;
    double prob = exp(-delta / T);
    double r = mfpo_rand_uniform();

    return (r < prob) ? 1 : 0;
}

/* ==========================================================================
 * L3: Bounds Clamping
 * ========================================================================== */

void mfpo_sa_clamp_to_bounds(double x[3], const mfpo_param_bounds_t *bounds)
{
    if (!x || !bounds) return;
    if (x[0] < bounds->Kp_min) x[0] = bounds->Kp_min;
    if (x[0] > bounds->Kp_max) x[0] = bounds->Kp_max;
    if (x[1] < bounds->Ki_min) x[1] = bounds->Ki_min;
    if (x[1] > bounds->Ki_max) x[1] = bounds->Ki_max;
    if (x[2] < bounds->Kd_min) x[2] = bounds->Kd_min;
    if (x[2] > bounds->Kd_max) x[2] = bounds->Kd_max;
}

/* ==========================================================================
 * L5: Main Simulated Annealing Loop
 *
 * Time complexity: O(max_iter · iter_per_temp)
 * Space complexity: O(1)
 * ========================================================================== */

int mfpo_simulated_annealing_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_sa_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history)
{
    if (!obj || !cfg || !result) return -1;

    /* Initialize random seed if specified */
    if (cfg->seed != 0) {
        mfpo_rand_seed(cfg->seed);
    }

    double x[3] = {x0[0], x0[1], x0[2]};
    mfpo_sa_clamp_to_bounds(x, bounds);

    mfpo_pid_params_t params = {x[0], x[1], x[2]};
    double f_x = obj(&params, userdata);
    int evals = 1;

    double best_f = f_x;
    double best_x[3] = {x[0], x[1], x[2]};

    int temp_level = 0;
    double T = cfg->T0;
    int total_iters = 0;

    if (history) {
        mfpo_history_append(history, 0, best_f, best_x[0], best_x[1], best_x[2]);
    }

    while (T > cfg->T_min && total_iters < cfg->max_iter && evals < cfg->max_eval) {

        for (int inner = 0; inner < cfg->iter_per_temp && evals < cfg->max_eval; inner++, total_iters++) {

            /* Generate neighbor */
            double x_new[3];
            mfpo_sa_generate_neighbor(x, x_new, cfg, T);
            mfpo_sa_clamp_to_bounds(x_new, bounds);

            /* Evaluate */
            mfpo_pid_params_t pnew = {x_new[0], x_new[1], x_new[2]};
            double f_new = obj(&pnew, userdata);
            evals++;

            /* Accept/reject using Metropolis criterion */
            if (mfpo_sa_metropolis_accept(f_x, f_new, T)) {
                x[0] = x_new[0];
                x[1] = x_new[1];
                x[2] = x_new[2];
                f_x = f_new;

                /* Track global best */
                if (f_x < best_f) {
                    best_f = f_x;
                    best_x[0] = x[0];
                    best_x[1] = x[1];
                    best_x[2] = x[2];
                }
            }
        }

        /* Cool down */
        temp_level++;
        T = mfpo_sa_temperature(cfg, cfg->T0, total_iters, temp_level);

        /* Re-annealing: periodically reset temperature */
        if (cfg->reanneal > 0 && temp_level % cfg->reanneal == 0) {
            T = cfg->T0 * cfg->reanneal_scale;
            /* Reset to best point found */
            x[0] = best_x[0];
            x[1] = best_x[1];
            x[2] = best_x[2];
            mfpo_pid_params_t pb = {best_x[0], best_x[1], best_x[2]};
            f_x = obj(&pb, userdata);
            evals++;
        }

        if (history && (total_iters % cfg->iter_per_temp == 0)) {
            mfpo_history_append(history, total_iters, best_f,
                                best_x[0], best_x[1], best_x[2]);
        }
    }

    result->best_params.Kp = best_x[0];
    result->best_params.Ki = best_x[1];
    result->best_params.Kd = best_x[2];
    result->best_cost     = best_f;
    result->iterations    = total_iters;
    result->func_evals    = evals;
    result->converged     = (T <= cfg->T_min) ? 1 : 0;
    result->final_tolerance = T;
    result->elapsed_time_ms = 0.0;

    return 0;
}
