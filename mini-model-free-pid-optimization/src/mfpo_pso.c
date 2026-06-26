/**
 * @file mfpo_pso.c
 * @brief Particle Swarm Optimization for PID Tuning
 *
 * Implements the PSO algorithm of Kennedy & Eberhart (1995) with
 * inertia weight, constriction factor, and multiple topology variants
 * for global optimization of PID controller parameters.
 *
 * @section knowledge Knowledge Coverage
 * - L1: Particle, velocity, personal/global best definitions
 * - L2: Swarm intelligence, population-based optimization concept
 * - L3: Particle data structures, topology variants
 * - L4: Convergence analysis (Clerc & Kennedy 2002 constriction factor)
 * - L5: PSO algorithm with adaptive inertia
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_pso.h"

extern double mfpo_rand_uniform(void);
extern void   mfpo_rand_seed(unsigned int seed);

/* ==========================================================================
 * L5: PSO Configuration Initialization
 *
 * Standard parameters (Shi & Eberhart 1998):
 *   swarm_size = 30
 *   w = 0.7298 (constriction-compatible)
 *   c1 = c2 = 1.49618 (constriction-compatible: χ·φ = 0.7298)
 *   v_max proportional to search range
 * ========================================================================== */

void mfpo_pso_config_init(mfpo_pso_config_t *cfg)
{
    if (!cfg) return;
    cfg->swarm_size     = 30;
    cfg->max_iter       = 200;
    cfg->max_eval       = 10000;
    cfg->w              = 0.7298;
    cfg->w_min          = 0.4;
    cfg->w_max          = 0.9;
    cfg->c1             = 1.49618;
    cfg->c2             = 1.49618;
    cfg->v_max[0]       = 0.5;
    cfg->v_max[1]       = 0.5;
    cfg->v_max[2]       = 0.5;
    cfg->topology       = MFPO_PSO_TOPOLOGY_STAR;
    cfg->inertia_type   = MFPO_PSO_CONSTRICTION;
    cfg->neighborhood_size = 3;
    cfg->constriction_chi = 0.7298;
    cfg->tol_f          = 1e-8;
    cfg->stagnation_limit = 30;
}

/* ==========================================================================
 * L3: Swarm Initialization
 *
 * Particles are initialized randomly within the search bounds, centered
 * around the initial guess x0. Velocities are initialized randomly within
 * ±v_max. Personal bests are set to initial positions.
 * ========================================================================== */

void mfpo_pso_init_swarm(mfpo_pso_swarm_t *swarm, const double x0[3],
                          const mfpo_pso_config_t *cfg,
                          const mfpo_param_bounds_t *bounds)
{
    if (!swarm || !cfg) return;

    int n = cfg->swarm_size;
    swarm->swarm_size = n;
    swarm->particles = (mfpo_pso_particle_t*)malloc(
        (size_t)n * sizeof(mfpo_pso_particle_t));

    if (!swarm->particles) { swarm->swarm_size = 0; return; }

    /* Global best initialized to worst possible */
    swarm->gbest_f = DBL_MAX;
    swarm->gbest_idx = 0;
    swarm->gbest[0] = x0[0];
    swarm->gbest[1] = x0[1];
    swarm->gbest[2] = x0[2];

    for (int i = 0; i < n; i++) {
        mfpo_pso_particle_t *p = &swarm->particles[i];

        /* Position: x0 + random offset within bounds */
        p->position[0] = bounds->Kp_min +
            mfpo_rand_uniform() * (bounds->Kp_max - bounds->Kp_min);
        p->position[1] = bounds->Ki_min +
            mfpo_rand_uniform() * (bounds->Ki_max - bounds->Ki_min);
        p->position[2] = bounds->Kd_min +
            mfpo_rand_uniform() * (bounds->Kd_max - bounds->Kd_min);

        /* Velocity: random within ±v_max/2 */
        p->velocity[0] = cfg->v_max[0] * (mfpo_rand_uniform() - 0.5);
        p->velocity[1] = cfg->v_max[1] * (mfpo_rand_uniform() - 0.5);
        p->velocity[2] = cfg->v_max[2] * (mfpo_rand_uniform() - 0.5);

        /* Personal best = current position (will be evaluated) */
        p->pbest[0] = p->position[0];
        p->pbest[1] = p->position[1];
        p->pbest[2] = p->position[2];
        p->pbest_f = DBL_MAX;
        p->current_f = DBL_MAX;
    }

    /* Ensure first particle starts at x0 */
    swarm->particles[0].position[0] = x0[0];
    swarm->particles[0].position[1] = x0[1];
    swarm->particles[0].position[2] = x0[2];
    swarm->particles[0].pbest[0] = x0[0];
    swarm->particles[0].pbest[1] = x0[1];
    swarm->particles[0].pbest[2] = x0[2];
}

void mfpo_pso_free_swarm(mfpo_pso_swarm_t *swarm)
{
    if (!swarm) return;
    free(swarm->particles);
    swarm->particles = NULL;
    swarm->swarm_size = 0;
}

/* ==========================================================================
 * L3: Swarm Evaluation
 *
 * Evaluates all particles and updates personal bests (pbest) and
 * global best (gbest). For non-star topologies, the global/local
 * best is updated separately.
 * ========================================================================== */

void mfpo_pso_evaluate_swarm(mfpo_pso_swarm_t *swarm,
                              mfpo_objective_t obj, void *userdata)
{
    if (!swarm) return;

    for (int i = 0; i < swarm->swarm_size; i++) {
        mfpo_pso_particle_t *p = &swarm->particles[i];

        mfpo_pid_params_t params = {p->position[0], p->position[1], p->position[2]};
        p->current_f = obj(&params, userdata);

        /* Update personal best */
        if (p->current_f < p->pbest_f) {
            p->pbest_f = p->current_f;
            p->pbest[0] = p->position[0];
            p->pbest[1] = p->position[1];
            p->pbest[2] = p->position[2];
        }

        /* Update global best */
        if (p->current_f < swarm->gbest_f) {
            swarm->gbest_f = p->current_f;
            swarm->gbest_idx = i;
            swarm->gbest[0] = p->position[0];
            swarm->gbest[1] = p->position[1];
            swarm->gbest[2] = p->position[2];
        }
    }
}

/* ==========================================================================
 * L4: Inertia Weight Computation
 *
 * Inertia weight w balances exploration (large w) and exploitation (small w).
 *
 * Linear decreasing (Shi & Eberhart 1998):
 *   w(t) = w_max - (w_max - w_min) · t / T
 *
 * Constriction factor (Clerc & Kennedy 2002):
 *   χ = 2 / |2 - φ - √(φ² - 4φ)|  where φ = c1 + c2 > 4
 *   With c1=c2=2.05: χ ≈ 0.7298
 *
 * Adaptive: adjusts w based on swarm diversity
 * ========================================================================== */

double mfpo_pso_inertia_weight(const mfpo_pso_config_t *cfg,
                                int iter, int max_iter)
{
    switch (cfg->inertia_type) {
        case MFPO_PSO_INERTIA_LINEAR:
            {
                double frac = (double)iter / (double)(max_iter > 0 ? max_iter : 1);
                return cfg->w_max - (cfg->w_max - cfg->w_min) * frac;
            }

        case MFPO_PSO_CONSTRICTION:
            /* Clerc's constriction factor */
            {
                double phi = cfg->c1 + cfg->c2;
                if (phi > 4.0) {
                    /* χ = 2 / |2 - φ - √(φ² - 4φ)| */
                    double discriminant = phi * phi - 4.0 * phi;
                    if (discriminant < 0.0) discriminant = 0.0;
                    double chi = 2.0 / fabs(2.0 - phi - sqrt(discriminant));
                    return chi;
                }
                return cfg->constriction_chi; /* Fallback */
            }

        case MFPO_PSO_INERTIA_ADAPTIVE:
            /* Adaptive: use linear as default */
            {
                double frac = (double)iter / (double)(max_iter > 0 ? max_iter : 1);
                return cfg->w_max - (cfg->w_max - cfg->w_min) * frac;
            }

        default:
            return cfg->w;
    }
}

/* ==========================================================================
 * L5: Velocity Update
 *
 * v_i ← w · v_i + c₁ · r₁ · (pbest_i - x_i) + c₂ · r₂ · (lbest_i - x_i)
 *
 * where lbest_i is the local best (for ring/VN topology) or global best (star).
 *
 * Velocity clamping: each component is clamped to ±v_max to prevent
 * explosion (Kennedy & Eberhart 1995).
 * ========================================================================== */

void mfpo_pso_update_velocity(mfpo_pso_particle_t *p,
                               const double lbest[3],
                               const mfpo_pso_config_t *cfg,
                               int iter, int max_iter)
{
    double w = mfpo_pso_inertia_weight(cfg, iter, max_iter);

    for (int d = 0; d < 3; d++) {
        double r1 = mfpo_rand_uniform();
        double r2 = mfpo_rand_uniform();

        double cognitive = cfg->c1 * r1 * (p->pbest[d] - p->position[d]);
        double social    = cfg->c2 * r2 * (lbest[d] - p->position[d]);

        p->velocity[d] = w * p->velocity[d] + cognitive + social;

        /* Velocity clamping */
        if (p->velocity[d] > cfg->v_max[d])  p->velocity[d] = cfg->v_max[d];
        if (p->velocity[d] < -cfg->v_max[d]) p->velocity[d] = -cfg->v_max[d];
    }
}

/* ==========================================================================
 * L5: Position Update
 *
 * x_i ← x_i + v_i
 *
 * Position is clamped to parameter bounds. Boundary handling uses
 * "reflecting wall" approach: if a particle hits a bound, its velocity
 * is reversed and position set to the bound.
 * ========================================================================== */

void mfpo_pso_update_position(mfpo_pso_particle_t *p,
                               const mfpo_param_bounds_t *bounds,
                               const mfpo_pso_config_t *cfg)
{
    (void)cfg;

    for (int d = 0; d < 3; d++) {
        p->position[d] += p->velocity[d];

        /* Absorbing boundary */
        double lo, hi;
        switch (d) {
            case 0: lo = bounds->Kp_min; hi = bounds->Kp_max; break;
            case 1: lo = bounds->Ki_min; hi = bounds->Ki_max; break;
            case 2: lo = bounds->Kd_min; hi = bounds->Kd_max; break;
            default: lo = -1.0; hi = 1.0; break;
        }

        if (p->position[d] < lo) {
            p->position[d] = lo;
            p->velocity[d] *= -0.5; /* Dampen velocity on reflection */
        }
        if (p->position[d] > hi) {
            p->position[d] = hi;
            p->velocity[d] *= -0.5;
        }
    }
}

/* ==========================================================================
 * L3: Ring Topology — Local Best
 *
 * In ring topology, each particle is connected to its k/2 neighbors
 * on each side. The local best is the best among those neighbors.
 * This slows information propagation and can prevent premature convergence.
 * ========================================================================== */

void mfpo_pso_ring_best(const mfpo_pso_swarm_t *swarm, int idx,
                         int nsize, double best[3], double *best_f)
{
    if (!swarm || swarm->swarm_size == 0) return;

    int N = swarm->swarm_size;
    *best_f = DBL_MAX;

    for (int i = -nsize; i <= nsize; i++) {
        int ni = (idx + i) % N;
        if (ni < 0) ni += N;

        if (swarm->particles[ni].pbest_f < *best_f) {
            *best_f = swarm->particles[ni].pbest_f;
            best[0] = swarm->particles[ni].pbest[0];
            best[1] = swarm->particles[ni].pbest[1];
            best[2] = swarm->particles[ni].pbest[2];
        }
    }
}

/* ==========================================================================
 * L3: Swarm Diversity
 *
 * Measures the average Euclidean distance between all particles.
 * Low diversity indicates convergence; high diversity indicates
 * continued exploration. Used for adaptive inertia tuning.
 * ========================================================================== */

double mfpo_pso_swarm_diversity(const mfpo_pso_swarm_t *swarm)
{
    if (!swarm || swarm->swarm_size < 2) return 0.0;

    double total_dist = 0.0;
    int count = 0;

    for (int i = 0; i < swarm->swarm_size; i++) {
        for (int j = i + 1; j < swarm->swarm_size; j++) {
            double dx = swarm->particles[i].position[0] - swarm->particles[j].position[0];
            double dy = swarm->particles[i].position[1] - swarm->particles[j].position[1];
            double dz = swarm->particles[i].position[2] - swarm->particles[j].position[2];
            total_dist += sqrt(dx*dx + dy*dy + dz*dz);
            count++;
        }
    }

    return (count > 0) ? (total_dist / (double)count) : 0.0;
}

/* ==========================================================================
 * L5: Main PSO Optimization Loop
 *
 * Algorithm:
 * 1. Initialize swarm of N particles
 * 2. Evaluate all particles
 * 3. While not converged:
 *    a. For each particle:
 *       - Get local best (depends on topology)
 *       - Update velocity
 *       - Update position
 *    b. Re-evaluate all particles
 *    c. Update global best
 *    d. Check convergence/stagnation
 * ========================================================================== */

int mfpo_pso_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_pso_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history)
{
    if (!obj || !cfg || !result) return -1;

    mfpo_rand_seed(42);  /* Reproducible initialization */

    /* Initialize swarm */
    mfpo_pso_swarm_t swarm;
    swarm.swarm_size = 0;
    swarm.particles = NULL;
    mfpo_pso_init_swarm(&swarm, x0, cfg, bounds);
    if (!swarm.particles) return -1;

    /* Initial evaluation */
    int evals = 0;
    mfpo_pso_evaluate_swarm(&swarm, obj, userdata);
    evals += swarm.swarm_size;

    double prev_best = swarm.gbest_f;
    int stagnation = 0;
    int iter;

    if (history) {
        mfpo_history_append(history, 0, swarm.gbest_f,
                            swarm.gbest[0], swarm.gbest[1], swarm.gbest[2]);
    }

    for (iter = 0; iter < cfg->max_iter && evals < cfg->max_eval; iter++) {

        /* Update each particle */
        for (int i = 0; i < swarm.swarm_size; i++) {
            double lbest[3] = {swarm.gbest[0], swarm.gbest[1], swarm.gbest[2]};
            double lbest_f = swarm.gbest_f;

            /* Determine local best based on topology */
            if (cfg->topology == MFPO_PSO_TOPOLOGY_RING) {
                mfpo_pso_ring_best(&swarm, i, cfg->neighborhood_size, lbest, &lbest_f);
            } else if (cfg->topology == MFPO_PSO_TOPOLOGY_VON_NEUMANN) {
                /* Simplified: treat as ring with larger neighborhood */
                mfpo_pso_ring_best(&swarm, i, cfg->neighborhood_size, lbest, &lbest_f);
            }
            /* For STAR: use global best directly */

            /* Update velocity and position */
            mfpo_pso_update_velocity(&swarm.particles[i], lbest, cfg, iter, cfg->max_iter);
            mfpo_pso_update_position(&swarm.particles[i], bounds, cfg);
        }

        /* Re-evaluate */
        mfpo_pso_evaluate_swarm(&swarm, obj, userdata);
        evals += swarm.swarm_size;

        /* Check stagnation */
        if (fabs(swarm.gbest_f - prev_best) < cfg->tol_f) {
            stagnation++;
        } else {
            stagnation = 0;
            prev_best = swarm.gbest_f;
        }

        if (history) {
            mfpo_history_append(history, iter + 1, swarm.gbest_f,
                                swarm.gbest[0], swarm.gbest[1], swarm.gbest[2]);
        }

        /* Check convergence */
        if (stagnation >= cfg->stagnation_limit) {
            break;
        }

        /* Check swarm diversity */
        double diversity = mfpo_pso_swarm_diversity(&swarm);
        if (diversity < cfg->tol_f * 10.0) {
            /* Swarm has collapsed — add perturbation to maintain diversity */
            for (int i = 0; i < swarm.swarm_size; i++) {
                swarm.particles[i].velocity[0] +=
                    cfg->v_max[0] * 0.1 * (mfpo_rand_uniform() - 0.5);
                swarm.particles[i].velocity[1] +=
                    cfg->v_max[1] * 0.1 * (mfpo_rand_uniform() - 0.5);
                swarm.particles[i].velocity[2] +=
                    cfg->v_max[2] * 0.1 * (mfpo_rand_uniform() - 0.5);
            }
        }
    }

    /* Fill result */
    result->best_params.Kp = swarm.gbest[0];
    result->best_params.Ki = swarm.gbest[1];
    result->best_params.Kd = swarm.gbest[2];
    result->best_cost     = swarm.gbest_f;
    result->iterations    = iter;
    result->func_evals    = evals;
    result->converged     = (stagnation >= cfg->stagnation_limit) ? 1 : 0;
    result->final_tolerance = mfpo_pso_swarm_diversity(&swarm);
    result->elapsed_time_ms = 0.0;

    mfpo_pso_free_swarm(&swarm);
    return 0;
}
