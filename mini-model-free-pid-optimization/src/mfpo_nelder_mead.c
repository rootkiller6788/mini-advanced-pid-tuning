/**
 * @file mfpo_nelder_mead.c
 * @brief Nelder-Mead Simplex Optimization Implementation
 *
 * Full implementation of the Nelder-Mead simplex algorithm for optimizing
 * PID controller parameters without requiring gradient information.
 *
 * @section knowledge Knowledge Coverage
 * - L1: Simplex geometry (n+1 points in R^n)
 * - L2: Gradient-free direct search concept
 * - L3: Data structures: simplex, centroid, operations
 * - L4: Convergence theory (diameter/volume monitoring)
 * - L5: Nelder-Mead algorithm with standard operations
 *
 * @section algorithm Algorithm (Nelder & Mead, 1965)
 * 1. Initialize simplex S = {x₁, ..., x_{n+1}} around x₀
 * 2. Sort vertices: f(x₁) ≤ f(x₂) ≤ ... ≤ f(x_{n+1})
 * 3. Repeat until convergence:
 *    a. x̄ = centroid of {x₁, ..., x_n}
 *    b. x_r = x̄ + α(x̄ - x_{n+1})                    // Reflection
 *    c. If f(x_r) < f(x₁):
 *         x_e = x̄ + β(x_r - x̄)                      // Expansion
 *         Replace worst with best of {x_e, x_r}
 *    d. Else if f(x_r) < f(x_n):
 *         Replace worst with x_r
 *    e. Else:
 *         If f(x_r) < f(x_{n+1}):
 *           x_c = x̄ + γ(x_r - x̄)                    // Outside contraction
 *         Else:
 *           x_c = x̄ - γ(x̄ - x_{n+1})                // Inside contraction
 *         If f(x_c) < f(x_{n+1}):
 *           Replace worst with x_c
 *         Else:
 *           Shrink: x_i = x₁ + δ(x_i - x₁), i=2..n+1
 *
 * @section convergence Convergence Criteria
 * - Simplex diameter < tol_x (parameter tolerance)
 * - f_max - f_min < tol_f (function value tolerance)
 * - Maximum iterations / function evaluations reached
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_nelder_mead.h"

/* Forward declaration of objective function wrapper from core */
extern double mfpo_vec3_copy_wrapper(const double src[3], double dst[3]);

/* ==========================================================================
 * L5: Nelder-Mead Configuration Initialization
 * ========================================================================== */

void mfpo_nm_config_init(mfpo_nm_config_t *cfg)
{
    if (!cfg) return;
    cfg->alpha        = 1.0;
    cfg->beta         = 2.0;
    cfg->gamma        = 0.5;
    cfg->delta        = 0.5;
    cfg->simplex_size = 0.1;
    cfg->tol_x        = 1e-6;
    cfg->tol_f        = 1e-6;
    cfg->max_iter     = 500;
    cfg->max_eval     = 2000;
    cfg->adaptive     = 0;
    cfg->restart      = 0;
    cfg->restart_scale = 0.5;
}

/* ==========================================================================
 * L3: Simplex Initialization
 *
 * Create n+1 points: x₀ and x₀ + s·eᵢ for each unit vector eᵢ.
 * This ensures the simplex is non-degenerate.
 * ========================================================================== */

void mfpo_nm_init_simplex(mfpo_nm_simplex_t *s, const double x0[3],
                          double edge_len)
{
    if (!s || !x0) return;

    /* First vertex = initial point */
    s->vertices[0].x[0] = x0[0];
    s->vertices[0].x[1] = x0[1];
    s->vertices[0].x[2] = x0[2];
    s->vertices[0].f = 0.0; /* Will be evaluated by caller */

    /* Subsequent vertices = x0 + edge_len * e_i (perturb each coordinate) */
    for (int i = 1; i <= 3; i++) {
        int coord = i - 1; /* Perturb coordinate i-1 */
        s->vertices[i].x[0] = x0[0];
        s->vertices[i].x[1] = x0[1];
        s->vertices[i].x[2] = x0[2];
        s->vertices[i].x[coord] += edge_len;
        s->vertices[i].f = 0.0;
    }

    /* Add a small offset to ensure non-degenerate simplex when x0 at boundary */
    /* If any coordinate is zero, use different offset direction */
    for (int i = 1; i <= 3; i++) {
        int coord = i - 1;
        if (s->vertices[i].x[coord] == s->vertices[0].x[coord]) {
            /* Coordinate unchanged — use alternative: x0 + edge_len/2 in all dirs */
            for (int j = 0; j < 3; j++) {
                if (j != coord) {
                    s->vertices[i].x[j] += edge_len * 0.25;
                }
            }
        }
    }

    s->sorted = 0;
}

/* ==========================================================================
 * L3: Vertex Sorting (ascending by function value)
 *
 * Insertion sort for n+1=4 vertices. For the small fixed n=4,
 * insertion sort is optimal (O(n²) with tiny constant).
 * ========================================================================== */

void mfpo_nm_sort_vertices(mfpo_nm_simplex_t *s)
{
    if (!s) return;

    for (int i = 1; i <= 3; i++) {
        mfpo_nm_vertex_t key = s->vertices[i];
        int j = i - 1;
        while (j >= 0 && s->vertices[j].f > key.f) {
            s->vertices[j + 1] = s->vertices[j];
            j--;
        }
        s->vertices[j + 1] = key;
    }
    s->sorted = 1;
}

/* ==========================================================================
 * L3: Centroid Computation
 *
 * x̄ = (1/n) Σ_{i=1}^{n} x_i    (excludes worst vertex x_{n+1})
 * ========================================================================== */

void mfpo_nm_compute_centroid(const mfpo_nm_simplex_t *s, double centroid[3])
{
    if (!s || !centroid) return;

    centroid[0] = 0.0;
    centroid[1] = 0.0;
    centroid[2] = 0.0;

    /* Average the n=3 best vertices (indices 0, 1, 2) */
    for (int i = 0; i < 3; i++) {
        centroid[0] += s->vertices[i].x[0];
        centroid[1] += s->vertices[i].x[1];
        centroid[2] += s->vertices[i].x[2];
    }

    double inv_n = 1.0 / 3.0;
    centroid[0] *= inv_n;
    centroid[1] *= inv_n;
    centroid[2] *= inv_n;
}

/* ==========================================================================
 * L5: Simplex Operations — Reflection, Expansion, Contraction, Shrink
 *
 * Each operation is a separate knowledge point:
 * - Reflection maps the worst point across the centroid
 * - Expansion accelerates when reflection is very good
 * - Contraction retreats when reflection is poor
 * - Shrink collapses the simplex toward the best point
 * ========================================================================== */

void mfpo_nm_reflect(const double centroid[3], const double worst[3],
                     double alpha, double xr[3])
{
    /* xr = x̄ + α(x̄ - x_worst) */
    xr[0] = centroid[0] + alpha * (centroid[0] - worst[0]);
    xr[1] = centroid[1] + alpha * (centroid[1] - worst[1]);
    xr[2] = centroid[2] + alpha * (centroid[2] - worst[2]);
}

void mfpo_nm_expand(const double centroid[3], const double xr[3],
                    double beta, double xe[3])
{
    /* xe = x̄ + β(xr - x̄) */
    xe[0] = centroid[0] + beta * (xr[0] - centroid[0]);
    xe[1] = centroid[1] + beta * (xr[1] - centroid[1]);
    xe[2] = centroid[2] + beta * (xr[2] - centroid[2]);
}

void mfpo_nm_contract_outside(const double centroid[3], const double xr[3],
                               double gamma, double xoc[3])
{
    /* xoc = x̄ + γ(xr - x̄) */
    xoc[0] = centroid[0] + gamma * (xr[0] - centroid[0]);
    xoc[1] = centroid[1] + gamma * (xr[1] - centroid[1]);
    xoc[2] = centroid[2] + gamma * (xr[2] - centroid[2]);
}

void mfpo_nm_contract_inside(const double centroid[3], const double worst[3],
                              double gamma, double xic[3])
{
    /* xic = x̄ - γ(x̄ - x_worst) */
    xic[0] = centroid[0] - gamma * (centroid[0] - worst[0]);
    xic[1] = centroid[1] - gamma * (centroid[1] - worst[1]);
    xic[2] = centroid[2] - gamma * (centroid[2] - worst[2]);
}

void mfpo_nm_shrink(mfpo_nm_simplex_t *s, double delta)
{
    if (!s) return;

    /* x_i = x₁ + δ(x_i - x₁) for i = 2, ..., n+1 */
    for (int i = 1; i <= 3; i++) {
        s->vertices[i].x[0] = s->vertices[0].x[0] + delta * (s->vertices[i].x[0] - s->vertices[0].x[0]);
        s->vertices[i].x[1] = s->vertices[0].x[1] + delta * (s->vertices[i].x[1] - s->vertices[0].x[1]);
        s->vertices[i].x[2] = s->vertices[0].x[2] + delta * (s->vertices[i].x[2] - s->vertices[0].x[2]);
    }
    s->sorted = 0; /* Need re-evaluation */
}

/* ==========================================================================
 * L4: Convergence Detection
 *
 * Two-criterion convergence:
 * 1. Simplex diameter < tol_x (all vertices close in parameter space)
 * 2. Function value range < tol_f (all vertices have similar cost)
 *
 * The simplex diameter is the maximum Euclidean distance between any two
 * vertices. Alternatively, the standard deviation of vertex positions
 * can be used (more robust to simplex shape).
 * ========================================================================== */

double mfpo_nm_diameter(const mfpo_nm_simplex_t *s)
{
    if (!s) return 0.0;

    double max_dist = 0.0;
    for (int i = 0; i < 4; i++) {
        for (int j = i + 1; j < 4; j++) {
            double dx = s->vertices[i].x[0] - s->vertices[j].x[0];
            double dy = s->vertices[i].x[1] - s->vertices[j].x[1];
            double dz = s->vertices[i].x[2] - s->vertices[j].x[2];
            double dist = sqrt(dx*dx + dy*dy + dz*dz);
            if (dist > max_dist) max_dist = dist;
        }
    }
    return max_dist;
}

double mfpo_nm_volume(const mfpo_nm_simplex_t *s)
{
    if (!s) return 0.0;

    /* Volume of tetrahedron = |det(v1-v0, v2-v0, v3-v0)| / 6 */
    double a[3], b[3], c[3];
    a[0] = s->vertices[1].x[0] - s->vertices[0].x[0];
    a[1] = s->vertices[1].x[1] - s->vertices[0].x[1];
    a[2] = s->vertices[1].x[2] - s->vertices[0].x[2];
    b[0] = s->vertices[2].x[0] - s->vertices[0].x[0];
    b[1] = s->vertices[2].x[1] - s->vertices[0].x[1];
    b[2] = s->vertices[2].x[2] - s->vertices[0].x[2];
    c[0] = s->vertices[3].x[0] - s->vertices[0].x[0];
    c[1] = s->vertices[3].x[1] - s->vertices[0].x[1];
    c[2] = s->vertices[3].x[2] - s->vertices[0].x[2];

    /* det = a·(b×c) */
    double cross_x = b[1]*c[2] - b[2]*c[1];
    double cross_y = b[2]*c[0] - b[0]*c[2];
    double cross_z = b[0]*c[1] - b[1]*c[0];
    double det = a[0]*cross_x + a[1]*cross_y + a[2]*cross_z;

    return fabs(det) / 6.0;
}

int mfpo_nm_check_convergence(const mfpo_nm_simplex_t *s,
                               double tol_x, double tol_f)
{
    if (!s) return 1;

    double diam = mfpo_nm_diameter(s);
    double f_range = s->vertices[3].f - s->vertices[0].f; /* f_max - f_min */

    if (diam < tol_x) return 1;
    if (f_range < tol_f) return 1;

    return 0;
}

/* ==========================================================================
 * L2: Bounds Clamping
 *
 * Project a point onto the feasible hyper-rectangle defined by bounds.
 * Used after each simplex operation to keep the search within allowed range.
 * ========================================================================== */

void mfpo_nm_clamp_to_bounds(double x[3], const mfpo_param_bounds_t *bounds)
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
 * L5: Main Nelder-Mead Optimization Loop
 *
 * Implements the complete algorithm as described in Nelder & Mead (1965)
 * with standard coefficients. Handles bound constraints via projection.
 *
 * Time complexity: O(max_iter) per call, O(1) per iteration
 * Space complexity: O(1) — fixed-size simplex
 * ========================================================================== */

int mfpo_nelder_mead_optimize(
    mfpo_objective_t obj,
    void *userdata,
    const mfpo_param_bounds_t *bounds,
    const double x0[3],
    const mfpo_nm_config_t *cfg,
    mfpo_optim_result_t *result,
    mfpo_history_t *history)
{
    if (!obj || !cfg || !result) return -1;

    mfpo_nm_simplex_t simplex;
    int iter = 0, evals = 0;
    double best_f_overall = 1e308;
    double best_x[3] = {x0[0], x0[1], x0[2]};

    /* Initialize simplex */
    mfpo_nm_init_simplex(&simplex, x0, cfg->simplex_size);

    /* Evaluate all vertices */
    for (int i = 0; i < 4; i++) {
        mfpo_nm_clamp_to_bounds(simplex.vertices[i].x, bounds);
        simplex.vertices[i].f = obj(
            (const mfpo_pid_params_t*)simplex.vertices[i].x, userdata);
        evals++;
    }

    /* Sort vertices */
    mfpo_nm_sort_vertices(&simplex);

    /* Track best */
    best_f_overall = simplex.vertices[0].f;
    best_x[0] = simplex.vertices[0].x[0];
    best_x[1] = simplex.vertices[0].x[1];
    best_x[2] = simplex.vertices[0].x[2];

    if (history) {
        mfpo_history_append(history, 0, best_f_overall,
                            best_x[0], best_x[1], best_x[2]);
    }

    /* Main loop */
    for (iter = 0; iter < cfg->max_iter && evals < cfg->max_eval; iter++) {

        /* Check convergence */
        if (mfpo_nm_check_convergence(&simplex, cfg->tol_x, cfg->tol_f)) {
            break;
        }

        /* Adaptive parameters (Gao & Han 2012 variant) */
        double alpha = cfg->alpha;
        double beta  = cfg->beta;
        double gamma = cfg->gamma;
        double delta = cfg->delta;

        if (cfg->adaptive) {
            /* Increase expansion when making good progress */
            double progress = (simplex.vertices[3].f - simplex.vertices[0].f);
            if (progress > 0.1 * fabs(simplex.vertices[0].f)) {
                beta = 3.0;  /* More aggressive expansion */
            }
            /* More gentle contraction when near optimum */
            if (mfpo_nm_diameter(&simplex) < 10.0 * cfg->tol_x) {
                gamma = 0.7; /* Softer contraction */
            }
        }

        double centroid[3];
        mfpo_nm_compute_centroid(&simplex, centroid);

        double *worst  = simplex.vertices[3].x;
        double f_best  = simplex.vertices[0].f;
        double f_sworst = simplex.vertices[2].f;  /* second-worst */
        double f_worst = simplex.vertices[3].f;

        /* ================================================================
         * Step 1: Reflection
         * ================================================================ */
        double xr[3];
        mfpo_nm_reflect(centroid, worst, alpha, xr);
        mfpo_nm_clamp_to_bounds(xr, bounds);
        double fr = obj((const mfpo_pid_params_t*)xr, userdata);
        evals++;

        if (fr < f_best) {
            /* ============================================================
             * Step 2: Expansion — reflection is better than best
             * ============================================================ */
            double xe[3];
            mfpo_nm_expand(centroid, xr, beta, xe);
            mfpo_nm_clamp_to_bounds(xe, bounds);
            double fe = obj((const mfpo_pid_params_t*)xe, userdata);
            evals++;

            if (fe < fr) {
                /* Expansion successful */
                simplex.vertices[3].x[0] = xe[0];
                simplex.vertices[3].x[1] = xe[1];
                simplex.vertices[3].x[2] = xe[2];
                simplex.vertices[3].f = fe;
            } else {
                /* Keep reflection */
                simplex.vertices[3].x[0] = xr[0];
                simplex.vertices[3].x[1] = xr[1];
                simplex.vertices[3].x[2] = xr[2];
                simplex.vertices[3].f = fr;
            }

        } else if (fr < f_sworst) {
            /* ============================================================
             * Step 3: Reflection acceptable (between best and second-worst)
             * ============================================================ */
            simplex.vertices[3].x[0] = xr[0];
            simplex.vertices[3].x[1] = xr[1];
            simplex.vertices[3].x[2] = xr[2];
            simplex.vertices[3].f = fr;

        } else {
            /* ============================================================
             * Step 4: Contraction
             * ============================================================ */
            if (fr < f_worst) {
                /* Outside contraction */
                double xoc[3];
                mfpo_nm_contract_outside(centroid, xr, gamma, xoc);
                mfpo_nm_clamp_to_bounds(xoc, bounds);
                double foc = obj((const mfpo_pid_params_t*)xoc, userdata);
                evals++;

                if (foc <= fr) {
                    simplex.vertices[3].x[0] = xoc[0];
                    simplex.vertices[3].x[1] = xoc[1];
                    simplex.vertices[3].x[2] = xoc[2];
                    simplex.vertices[3].f = foc;
                } else {
                    /* Shrink */
                    mfpo_nm_shrink(&simplex, delta);
                    for (int i = 1; i <= 3; i++) {
                        mfpo_nm_clamp_to_bounds(simplex.vertices[i].x, bounds);
                        simplex.vertices[i].f = obj(
                            (const mfpo_pid_params_t*)simplex.vertices[i].x, userdata);
                        evals++;
                    }
                }
            } else {
                /* Inside contraction */
                double xic[3];
                mfpo_nm_contract_inside(centroid, worst, gamma, xic);
                mfpo_nm_clamp_to_bounds(xic, bounds);
                double fic = obj((const mfpo_pid_params_t*)xic, userdata);
                evals++;

                if (fic < f_worst) {
                    simplex.vertices[3].x[0] = xic[0];
                    simplex.vertices[3].x[1] = xic[1];
                    simplex.vertices[3].x[2] = xic[2];
                    simplex.vertices[3].f = fic;
                } else {
                    /* Shrink */
                    mfpo_nm_shrink(&simplex, delta);
                    for (int i = 1; i <= 3; i++) {
                        mfpo_nm_clamp_to_bounds(simplex.vertices[i].x, bounds);
                        simplex.vertices[i].f = obj(
                            (const mfpo_pid_params_t*)simplex.vertices[i].x, userdata);
                        evals++;
                    }
                }
            }
        }

        /* Re-sort and track best */
        mfpo_nm_sort_vertices(&simplex);

        if (simplex.vertices[0].f < best_f_overall) {
            best_f_overall = simplex.vertices[0].f;
            best_x[0] = simplex.vertices[0].x[0];
            best_x[1] = simplex.vertices[0].x[1];
            best_x[2] = simplex.vertices[0].x[2];
        }

        if (history) {
            mfpo_history_append(history, iter + 1, best_f_overall,
                                best_x[0], best_x[1], best_x[2]);
        }
    }

    /* Restart strategy */
    for (int r = 0; r < cfg->restart && evals < cfg->max_eval; r++) {
        /* Re-initialize simplex around best found */
        double rscale = cfg->restart_scale * cfg->simplex_size;
        if (rscale < cfg->tol_x * 10.0) rscale = cfg->tol_x * 10.0;

        mfpo_nm_init_simplex(&simplex, best_x, rscale);
        for (int i = 0; i < 4; i++) {
            mfpo_nm_clamp_to_bounds(simplex.vertices[i].x, bounds);
            simplex.vertices[i].f = obj(
                (const mfpo_pid_params_t*)simplex.vertices[i].x, userdata);
            evals++;
        }
        mfpo_nm_sort_vertices(&simplex);

        /* Short secondary search */
        for (int ri = 0; ri < 50 && evals < cfg->max_eval; ri++) {
            if (mfpo_nm_check_convergence(&simplex, cfg->tol_x, cfg->tol_f)) break;

            double centroid[3], xr[3];
            mfpo_nm_compute_centroid(&simplex, centroid);
            mfpo_nm_reflect(centroid, simplex.vertices[3].x, cfg->alpha, xr);
            mfpo_nm_clamp_to_bounds(xr, bounds);
            double fr = obj((const mfpo_pid_params_t*)xr, userdata);
            evals++;

            if (fr < simplex.vertices[2].f) {
                simplex.vertices[3].x[0] = xr[0];
                simplex.vertices[3].x[1] = xr[1];
                simplex.vertices[3].x[2] = xr[2];
                simplex.vertices[3].f = fr;
            } else {
                mfpo_nm_shrink(&simplex, cfg->delta);
                for (int i = 1; i <= 3; i++) {
                    mfpo_nm_clamp_to_bounds(simplex.vertices[i].x, bounds);
                    simplex.vertices[i].f = obj(
                        (const mfpo_pid_params_t*)simplex.vertices[i].x, userdata);
                    evals++;
                }
            }
            mfpo_nm_sort_vertices(&simplex);
        }

        if (simplex.vertices[0].f < best_f_overall) {
            best_f_overall = simplex.vertices[0].f;
            best_x[0] = simplex.vertices[0].x[0];
            best_x[1] = simplex.vertices[0].x[1];
            best_x[2] = simplex.vertices[0].x[2];
        }
    }

    /* Fill result */
    result->best_params.Kp = best_x[0];
    result->best_params.Ki = best_x[1];
    result->best_params.Kd = best_x[2];
    result->best_cost     = best_f_overall;
    result->iterations    = iter;
    result->func_evals    = evals;
    result->converged     = mfpo_nm_check_convergence(&simplex, cfg->tol_x, cfg->tol_f);
    result->final_tolerance = mfpo_nm_diameter(&simplex);
    result->elapsed_time_ms = 0.0; /* No timer in this implementation */

    return 0;
}
