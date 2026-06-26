/**
 * @file test_nelder_mead.c
 * @brief Test Nelder-Mead simplex operations and optimization
 *
 * Tests L3-L5: simplex geometry, NM operations, and complete optimization.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "../include/mfpo_types.h"
#include "../include/mfpo_nelder_mead.h"

/* External */
extern double mfpo_pid_step_response(const mfpo_pid_params_t *params,
                                      const mfpo_fopdt_model_t *plant,
                                      const mfpo_sim_config_t *sim_cfg,
                                      mfpo_step_metrics_t *metrics_out);
extern void   mfpo_fopdt_default(mfpo_fopdt_model_t *plant);
extern void   mfpo_sim_config_default(mfpo_sim_config_t *cfg);

static int tests_run = 0;
static int tests_passed = 0;

#define TEST_ASSERT(cond, msg) do { \
    tests_run++; \
    if (!(cond)) { printf("  FAIL [%d]: %s\n", tests_run, msg); } \
    else { tests_passed++; printf("  PASS [%d]: %s\n", tests_run, msg); } \
} while(0)

/* Simple convex quadratic for testing: f(x) = (Kp-2)² + (Ki-1)² + (Kd-0.5)² */
static double quad_obj(const mfpo_pid_params_t *p, void *userdata)
{
    (void)userdata;
    double d0 = p->Kp - 2.0;
    double d1 = p->Ki - 1.0;
    double d2 = p->Kd - 0.5;
    return d0*d0 + d1*d1 + d2*d2;
}

/* ==========================================================================
 * Test 1: Simplex Initialization
 * ========================================================================== */
static void test_simplex_init(void)
{
    printf("\n--- Test: Simplex Initialization ---\n");

    double x0[3] = {0.0, 0.0, 0.0};
    mfpo_nm_simplex_t s;
    mfpo_nm_init_simplex(&s, x0, 0.5);

    /* Vertex 0 should be at x0 */
    TEST_ASSERT(fabs(s.vertices[0].x[0]) < 1e-10, "Vertex 0 Kp == x0");
    TEST_ASSERT(fabs(s.vertices[0].x[1]) < 1e-10, "Vertex 0 Ki == x0");

    /* Vertex 1 should have Kp perturbed */
    TEST_ASSERT(fabs(s.vertices[1].x[0] - 0.5) < 1e-10,
                "Vertex 1 Kp == x0[0] + edge_len");

    /* Volume should be non-zero (non-degenerate) */
    double vol = mfpo_nm_volume(&s);
    TEST_ASSERT(vol > 1e-10, "Simplex volume is positive (non-degenerate)");
}

/* ==========================================================================
 * Test 2: Simplex Operations
 * ========================================================================== */
static void test_simplex_operations(void)
{
    printf("\n--- Test: Simplex Operations ---\n");

    double centroid[3] = {0.0, 0.0, 0.0};
    double worst[3] = {1.0, 0.0, 0.0};
    double xr[3], xe[3], xoc[3], xic[3];

    /* Reflection: α=1, x̄ - worst = (-1,0,0), xr = (0,0,0) + 1*(-1,0,0) = (-1,0,0) */
    mfpo_nm_reflect(centroid, worst, 1.0, xr);
    TEST_ASSERT(fabs(xr[0] + 1.0) < 1e-10, "Reflection x = -1");
    TEST_ASSERT(fabs(xr[1]) < 1e-10, "Reflection y unchanged");

    /* Expansion: β=2, xr - x̄ = (-1,0,0), xe = (0,0,0) + 2*(-1,0,0) = (-2,0,0) */
    mfpo_nm_expand(centroid, xr, 2.0, xe);
    TEST_ASSERT(fabs(xe[0] + 2.0) < 1e-10, "Expansion x = -2");

    /* Outside contraction: γ=0.5, xoc = x̄ + 0.5*(xr - x̄) = (-0.5, 0, 0) */
    mfpo_nm_contract_outside(centroid, xr, 0.5, xoc);
    TEST_ASSERT(fabs(xoc[0] + 0.5) < 1e-10, "Outside contraction x = -0.5");

    /* Inside contraction: xic = x̄ - γ(x̄ - worst)
       centroid = (0,0,0), worst = (1,0,0), γ = 0.5
       xic = (0,0,0) - 0.5*((0,0,0)-(1,0,0)) = (0,0,0) - 0.5*(-1,0,0) = (0.5, 0, 0) */
    mfpo_nm_contract_inside(centroid, worst, 0.5, xic);
    TEST_ASSERT(fabs(xic[0] - 0.5) < 1e-10, "Inside contraction x = 0.5");

    /* Shrink: test with a simplex */
    mfpo_nm_simplex_t s;
    double x0[3] = {0.0, 0.0, 0.0};
    mfpo_nm_init_simplex(&s, x0, 1.0);
    double vol_before = mfpo_nm_volume(&s);
    mfpo_nm_shrink(&s, 0.5);
    double vol_after = mfpo_nm_volume(&s);

    TEST_ASSERT(vol_after < vol_before, "Shrink reduces simplex volume");
}

/* ==========================================================================
 * Test 3: Vertex Sorting
 * ========================================================================== */
static void test_vertex_sorting(void)
{
    printf("\n--- Test: Vertex Sorting ---\n");

    mfpo_nm_simplex_t s;
    s.vertices[0].x[0] = 0.0; s.vertices[0].f = 4.0;
    s.vertices[1].x[0] = 1.0; s.vertices[1].f = 1.0;
    s.vertices[2].x[0] = 2.0; s.vertices[2].f = 3.0;
    s.vertices[3].x[0] = 3.0; s.vertices[3].f = 2.0;
    s.sorted = 0;

    mfpo_nm_sort_vertices(&s);

    TEST_ASSERT(s.sorted == 1, "Simplex marked as sorted");
    TEST_ASSERT(fabs(s.vertices[0].f - 1.0) < 1e-10, "Best vertex has min f");
    TEST_ASSERT(fabs(s.vertices[3].f - 4.0) < 1e-10, "Worst vertex has max f");
}

/* ==========================================================================
 * Test 4: Centroid Computation
 * ========================================================================== */
static void test_centroid(void)
{
    printf("\n--- Test: Centroid Computation ---\n");

    mfpo_nm_simplex_t s;
    double x0[3] = {3.0, 6.0, 9.0};
    mfpo_nm_init_simplex(&s, x0, 0.0); /* All vertices at same point */

    /* Force specific positions for test */
    s.vertices[0].x[0] = 0.0; s.vertices[0].x[1] = 0.0; s.vertices[0].x[2] = 0.0;
    s.vertices[1].x[0] = 3.0; s.vertices[1].x[1] = 0.0; s.vertices[1].x[2] = 0.0;
    s.vertices[2].x[0] = 0.0; s.vertices[2].x[1] = 3.0; s.vertices[2].x[2] = 0.0;
    s.vertices[3].x[0] = 0.0; s.vertices[3].x[1] = 0.0; s.vertices[3].x[2] = 1.0;

    double c[3];
    mfpo_nm_compute_centroid(&s, c);

    /* Centroid of first 3: (1, 1, 0) */
    TEST_ASSERT(fabs(c[0] - 1.0) < 1e-10, "Centroid Kp = 1");
    TEST_ASSERT(fabs(c[1] - 1.0) < 1e-10, "Centroid Ki = 1");
    TEST_ASSERT(fabs(c[2] - 0.0) < 1e-10, "Centroid Kd = 0");

    /* Diameter */
    double diam = mfpo_nm_diameter(&s);
    TEST_ASSERT(diam > 0.0, "Simplex diameter is positive");
}

/* ==========================================================================
 * Test 5: Convergence Check
 * ========================================================================== */
static void test_convergence_check(void)
{
    printf("\n--- Test: Convergence Check ---\n");

    mfpo_nm_simplex_t s;
    double x0[3] = {1.0, 1.0, 1.0};
    mfpo_nm_init_simplex(&s, x0, 1e-8); /* Tiny simplex */
    s.vertices[0].f = 0.0;
    s.vertices[1].f = 1e-15;
    s.vertices[2].f = 2e-15;
    s.vertices[3].f = 3e-15;

    int conv = mfpo_nm_check_convergence(&s, 1e-4, 1e-4);
    TEST_ASSERT(conv == 1, "Tiny simplex detected as converged");

    /* Large simplex should not be converged */
    mfpo_nm_init_simplex(&s, x0, 10.0);
    s.vertices[0].f = 0.0;
    s.vertices[1].f = 100.0;
    s.vertices[2].f = 200.0;
    s.vertices[3].f = 300.0;

    conv = mfpo_nm_check_convergence(&s, 1e-4, 1e-4);
    TEST_ASSERT(conv == 0, "Large simplex not converged");
}

/* ==========================================================================
 * Test 6: Nelder-Mead Optimization — Quadratic
 * ========================================================================== */
static void test_nm_quadratic(void)
{
    printf("\n--- Test: Nelder-Mead on Quadratic ---\n");

    mfpo_nm_config_t cfg;
    mfpo_nm_config_init(&cfg);
    cfg.max_iter = 200;
    cfg.tol_x = 1e-6;
    cfg.tol_f = 1e-6;

    mfpo_param_bounds_t bounds = {-10, 10, -10, 10, -10, 10};
    double x0[3] = {0.0, 0.0, 0.0};
    mfpo_optim_result_t result;

    int ret = mfpo_nelder_mead_optimize(quad_obj, NULL, &bounds, x0, &cfg,
                                         &result, NULL);

    TEST_ASSERT(ret == 0, "NM optimization succeeded");
    TEST_ASSERT(result.func_evals > 0, "Function evaluations performed");
    TEST_ASSERT(result.best_cost < 1e-6, "Converged to near-zero cost");
    TEST_ASSERT(fabs(result.best_params.Kp - 2.0) < 0.01,
                "Kp converged to 2.0 (true minimum)");
    TEST_ASSERT(fabs(result.best_params.Ki - 1.0) < 0.01,
                "Ki converged to 1.0");
    TEST_ASSERT(fabs(result.best_params.Kd - 0.5) < 0.01,
                "Kd converged to 0.5");
}

/* ==========================================================================
 * Test 7: Bounds Clamping
 * ========================================================================== */
static void test_bounds_clamping(void)
{
    printf("\n--- Test: Bounds Clamping ---\n");

    mfpo_param_bounds_t bounds = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};

    double x[3] = {2.0, -1.0, 0.5};
    mfpo_nm_clamp_to_bounds(x, &bounds);

    TEST_ASSERT(fabs(x[0] - 1.0) < 1e-10, "Kp clamped to max");
    TEST_ASSERT(fabs(x[1] - 0.0) < 1e-10, "Ki clamped to min");
    TEST_ASSERT(fabs(x[2] - 0.5) < 1e-10, "Kd unchanged (in bounds)");
}

/* ==========================================================================
 * Test 8: Configuration Defaults
 * ========================================================================== */
static void test_config_defaults(void)
{
    printf("\n--- Test: Configuration Defaults ---\n");

    mfpo_nm_config_t cfg;
    mfpo_nm_config_init(&cfg);

    TEST_ASSERT(fabs(cfg.alpha - 1.0) < 1e-10, "Default alpha = 1.0");
    TEST_ASSERT(fabs(cfg.beta - 2.0) < 1e-10, "Default beta = 2.0");
    TEST_ASSERT(fabs(cfg.gamma - 0.5) < 1e-10, "Default gamma = 0.5");
    TEST_ASSERT(fabs(cfg.delta - 0.5) < 1e-10, "Default delta = 0.5");
    TEST_ASSERT(cfg.max_iter == 500, "Default max_iter = 500");
}

int main(void)
{
    printf("=== Test: mfpo_nelder_mead ===\n");

    test_simplex_init();
    test_simplex_operations();
    test_vertex_sorting();
    test_centroid();
    test_convergence_check();
    test_nm_quadratic();
    test_bounds_clamping();
    test_config_defaults();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
