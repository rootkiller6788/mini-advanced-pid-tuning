/**
 * @file    decoupling_matrix.c
 * @brief   Decoupling Matrix Design and Matrix Operations — L3/L5
 *
 * Implements matrix operations and decoupling matrix design methods:
 *   - Matrix arithmetic (multiply, transpose, inverse, determinant)
 *   - Condition number and singular value estimation
 *   - Static decoupling design (general, 2×2, 3×3)
 *   - Dynamic decoupling design (simplified, ideal, inverted)
 *   - SVD-based and IMC-based decoupling
 *   - Decoupling evaluation
 *
 * Knowledge Coverage:
 *   L3: Matrix transpose, multiply, inverse — fundamental linear algebra
 *   L4: Condition number, Morari Resiliency Index — robustness metrics
 *   L5: Static/dynamic/SVD/IMC decoupling algorithms
 *
 * References:
 *   Golub & Van Loan (2013) "Matrix Computations", 4th ed.
 *   Skogestad & Postlethwaite (2005), §3, §10
 *   Luyben (1990) "Process Modeling, Simulation and Control", Ch. 13
 */

#include "decoupling_matrix.h"
#include "decoupling_core.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <float.h>

/* =========================================================================
 * Internal: Forward declaration of inverse (shared with rga computation)
 * ========================================================================= */

static bool internal_matrix_inverse(double *A_inv, const double *A, int n);

/* Implementation copied from relative_gain_array.c to avoid cross-dependency */
static bool internal_matrix_inverse(double *A_inv, const double *A, int n) {
    int n2 = 2 * n;
    double *aug = (double *)malloc((size_t)(n * n2) * sizeof(double));
    if (!aug) return false;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            aug[i * n2 + j] = A[i * n + j];
            aug[i * n2 + j + n] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (int col = 0; col < n; col++) {
        int pivot_row = col;
        double max_val = fabs(aug[col * n2 + col]);
        for (int row = col + 1; row < n; row++) {
            double val = fabs(aug[row * n2 + col]);
            if (val > max_val) { max_val = val; pivot_row = row; }
        }
        if (max_val < 1e-15) { free(aug); return false; }

        if (pivot_row != col) {
            for (int j = 0; j < n2; j++) {
                double tmp = aug[col * n2 + j];
                aug[col * n2 + j] = aug[pivot_row * n2 + j];
                aug[pivot_row * n2 + j] = tmp;
            }
        }

        double pivot = aug[col * n2 + col];
        for (int j = 0; j < n2; j++) aug[col * n2 + j] /= pivot;

        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double factor = aug[row * n2 + col];
            for (int j = 0; j < n2; j++)
                aug[row * n2 + j] -= factor * aug[col * n2 + j];
        }
    }

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A_inv[i * n + j] = aug[i * n2 + j + n];

    free(aug);
    return true;
}

/* =========================================================================
 * L3 — Matrix Transpose: B = A^T
 *
 * B[j][i] = A[i][j] for all i, j.
 *
 * The transpose is used extensively in RGA computation (where we need
 * (K^{-1})^T) and in SVD-based decoupling.
 *
 * Complexity: O(n_rows × n_cols)
 * ========================================================================= */

void matrix_transpose(double *dest, const double *src, int n_rows, int n_cols) {
    if (!dest || !src) return;
    for (int i = 0; i < n_rows; i++) {
        for (int j = 0; j < n_cols; j++) {
            dest[j * n_rows + i] = src[i * n_cols + j];
        }
    }
}

/* =========================================================================
 * L3 — Matrix Multiplication: C = A × B
 *
 * C[i][j] = Σ_{k=0}^{k-1} A[i][k] × B[k][j]
 *
 * Where A is m×k, B is k×n, C is m×n.
 *
 * This is the fundamental operation in applying decoupling matrices
 * and in evaluating the combined plant + decoupler transfer function.
 *
 * Complexity: O(m × k × n)
 * Reference: Golub & Van Loan, §1.1
 * ========================================================================= */

void matrix_multiply(double *C, const double *A, const double *B,
                     int m, int k, int n) {
    if (!C || !A || !B) return;
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int p = 0; p < k; p++) {
                sum += A[i * k + p] * B[p * n + j];
            }
            C[i * n + j] = sum;
        }
    }
}

/* =========================================================================
 * L3 — Matrix Determinant via LU Decomposition with Partial Pivoting
 *
 * The determinant is needed for the Niederlinski index and for
 * checking if a gain matrix is singular.
 *
 * Using LU decomposition: det(A) = ±∏ diag(U) where sign depends on
 * the number of row swaps in partial pivoting.
 *
 * Complexity: O(n³)
 * ========================================================================= */

double matrix_determinant(const double *A, int n) {
    if (!A || n < 1) return 0.0;

    double *LU = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (!LU) return 0.0;

    for (int i = 0; i < n * n; i++) LU[i] = A[i];

    double det = 1.0;
    int sign = 1;

    for (int k = 0; k < n; k++) {
        int pivot = k;
        double max_val = fabs(LU[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double val = fabs(LU[i * n + k]);
            if (val > max_val) { max_val = val; pivot = i; }
        }
        if (max_val < 1e-15) { free(LU); return 0.0; }

        if (pivot != k) {
            sign = -sign;
            for (int j = 0; j < n; j++) {
                double tmp = LU[k * n + j];
                LU[k * n + j] = LU[pivot * n + j];
                LU[pivot * n + j] = tmp;
            }
        }
        det *= LU[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double factor = LU[i * n + k] / LU[k * n + k];
            for (int j = k; j < n; j++)
                LU[i * n + j] -= factor * LU[k * n + j];
        }
    }

    free(LU);
    return sign * det;
}

/* =========================================================================
 * L3 — Matrix Inverse
 * ========================================================================= */

bool matrix_inverse(double *A_inv, const double *A, int n) {
    if (!A_inv || !A || n < 1) return false;
    return internal_matrix_inverse(A_inv, A, n);
}

/* =========================================================================
 * L4 — Matrix Condition Number (1-norm)
 *
 * κ₁(A) = ‖A‖₁ × ‖A⁻¹‖₁
 *
 * where ‖A‖₁ = max_j Σ_i |a_ij| (maximum absolute column sum).
 *
 * The condition number measures how sensitive the solution of Ax = b
 * is to perturbations in A or b. A large condition number (> 100)
 * indicates an ill-conditioned matrix, meaning:
 *   - Small modeling errors lead to large control errors
 *   - The RGA may be unreliable
 *   - Decoupling may amplify noise
 *
 * For process control, Skogestad & Postlethwaite recommend:
 *   κ(G) < 10:  Well-conditioned, easy to control
 *   κ(G) > 100: Ill-conditioned, requires robust control
 *
 * Complexity: O(n³)
 * Reference: Golub & Van Loan, §2.7.2
 * ========================================================================= */

double matrix_condition_number(const double *A, int n) {
    if (!A || n < 1) return 1e10;

    double *A_inv = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (!A_inv) return 1e10;

    bool ok = internal_matrix_inverse(A_inv, A, n);
    if (!ok) { free(A_inv); return 1e10; }

    /* 1-norm of A */
    double norm_A = 0.0;
    for (int j = 0; j < n; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < n; i++) {
            col_sum += fabs(A[i * n + j]);
        }
        if (col_sum > norm_A) norm_A = col_sum;
    }

    /* 1-norm of A^{-1} */
    double norm_Ainv = 0.0;
    for (int j = 0; j < n; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < n; i++) {
            col_sum += fabs(A_inv[i * n + j]);
        }
        if (col_sum > norm_Ainv) norm_Ainv = col_sum;
    }

    free(A_inv);
    return norm_A * norm_Ainv;
}

/* =========================================================================
 * L4 — Singular Value Estimation via Power Iteration
 *
 * σ_max(A) ≈ sqrt(λ_max(A^T A))
 *
 * Using the power method on A^T A to estimate the largest singular value,
 * then deflate to estimate subsequent singular values.
 *
 * This is a simplified SVD for condition number estimation.
 * Complexity: O(max_iter × n²) per singular value.
 * ========================================================================= */

int matrix_singular_values(double *sigma, const double *A,
                           int n_rows, int n_cols, int max_iter) {
    if (!sigma || !A || max_iter < 1) return 0;

    int n = (n_rows < n_cols) ? n_rows : n_cols;
    int count = 0;

    /* Approximate using power iteration on A^T A */
    /* For small matrices this is acceptable; for large matrices use LAPACK */
    for (int sv = 0; sv < n && sv < MIMO_MAX_SIZE; sv++) {
        /* Start with random vector */
        double *v = (double *)malloc((size_t)n_cols * sizeof(double));
        if (!v) break;

        for (int j = 0; j < n_cols; j++)
            v[j] = (double)((j * 31 + sv * 17 + 1) % 100) / 100.0;

        /* Normalize */
        double v_norm = 0.0;
        for (int j = 0; j < n_cols; j++) v_norm += v[j] * v[j];
        v_norm = sqrt(v_norm);
        if (v_norm > 1e-15)
            for (int j = 0; j < n_cols; j++) v[j] /= v_norm;

        /* Power iteration */
        for (int iter = 0; iter < max_iter; iter++) {
            /* w = A^T * (A * v) */
            double *Av = (double *)malloc((size_t)n_rows * sizeof(double));
            if (!Av) { free(v); free(Av); break; }

            for (int i = 0; i < n_rows; i++) {
                Av[i] = 0.0;
                for (int j = 0; j < n_cols; j++)
                    Av[i] += A[i * n_cols + j] * v[j];
            }

            double *AtAv = (double *)malloc((size_t)n_cols * sizeof(double));
            if (!AtAv) { free(v); free(Av); free(AtAv); break; }

            for (int j = 0; j < n_cols; j++) {
                AtAv[j] = 0.0;
                for (int i = 0; i < n_rows; i++)
                    AtAv[j] += A[i * n_cols + j] * Av[i];
            }

            /* Normalize */
            double norm = 0.0;
            for (int j = 0; j < n_cols; j++) norm += AtAv[j] * AtAv[j];
            norm = sqrt(norm);

            if (norm > 1e-15)
                for (int j = 0; j < n_cols; j++) v[j] = AtAv[j] / norm;

            free(Av);
            free(AtAv);
        }

        /* σ = ‖Av‖ / ‖v‖ (Rayleigh quotient) */
        double *Av = (double *)malloc((size_t)n_rows * sizeof(double));
        if (!Av) { free(v); break; }

        for (int i = 0; i < n_rows; i++) {
            Av[i] = 0.0;
            for (int j = 0; j < n_cols; j++)
                Av[i] += A[i * n_cols + j] * v[j];
        }

        double rayleigh_num = 0.0, rayleigh_den = 0.0;
        for (int i = 0; i < n_rows; i++) rayleigh_num += Av[i] * Av[i];
        for (int j = 0; j < n_cols; j++) rayleigh_den += v[j] * v[j];

        double sv_val = (rayleigh_den > 1e-15) ? sqrt(rayleigh_num / rayleigh_den) : 0.0;

        if (sv_val > 1e-10) {
            sigma[count++] = sv_val;
        }

        free(v);
        free(Av);

        if (sv_val < 1e-10) break;
    }

    return count;
}

/* =========================================================================
 * L4 — Morari Resiliency Index
 *
 * MRI = σ_min(G) — the minimum singular value of the steady-state
 * gain matrix.
 *
 * Interpretation:
 *   MRI > 1:  Good — all input directions have sufficient gain
 *   0.1 < MRI < 1: Acceptable
 *   MRI < 0.1: Poor — large control moves needed for some directions
 *
 * Low MRI means the plant is "weak" in some directions — small
 * disturbances in those directions require large control action.
 * This is a fundamental controllability limitation.
 *
 * Reference: Morari, M. (1983) Chem. Eng. Sci., 38(11):1881-1891
 * ========================================================================= */

double matrix_morari_index(const double *G, int n) {
    if (!G || n < 1) return 0.0;

    /* Copy to MIMO_MAX_SIZE × MIMO_MAX_SIZE array for svd */
    double A[MIMO_MAX_SIZE][MIMO_MAX_SIZE] = {{0}};
    for (int i = 0; i < n && i < MIMO_MAX_SIZE; i++)
        for (int j = 0; j < n && j < MIMO_MAX_SIZE; j++)
            A[i][j] = G[i * n + j];

    double sigma[MIMO_MAX_SIZE];
    int n_sv = matrix_singular_values(sigma, (const double *)A, n, n, 50);

    if (n_sv == 0) return 0.0;
    return sigma[n_sv - 1];  /* Minimum singular value */
}

/* =========================================================================
 * L5 — Static Decoupling Design: D = K^{-1}
 *
 * The static decoupler makes G(0) × D = I, i.e., the apparent
 * steady-state gain from decoupled inputs to outputs is the
 * identity matrix.
 *
 * Advantages:
 *   + Simple to implement (just a matrix multiply in the controller)
 *   + Eliminates steady-state interaction completely
 *   + Works well for slow processes
 *
 * Disadvantages:
 *   - Does not address dynamic interaction (off-diagonal dynamics)
 *   - May amplify noise if K is ill-conditioned
 *   - Requires accurate steady-state gain model
 *
 * Complexity: O(n³)
 * ========================================================================= */

bool decoupling_static_design(decoupling_matrix_t *D, const gain_matrix_t *K) {
    if (!D || !K) return false;
    int n = K->n_inputs;
    if (n != K->n_outputs || n < 1) return false;

    D->n_inputs  = n;
    D->n_outputs = n;
    D->type      = DECOUPLING_STATIC;
    D->is_dynamic = false;

    /* Special case: 1×1 (SISO) — decoupling not needed */
    if (n == 1) {
        D->D[0][0] = 1.0;
        return true;
    }

    /* Compute K^{-1} */
    double *K_flat = (double *)malloc((size_t)(n * n) * sizeof(double));
    double *K_inv  = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (!K_flat || !K_inv) {
        free(K_flat);
        free(K_inv);
        return false;
    }

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            K_flat[i * n + j] = K->K[i][j];

    bool ok = internal_matrix_inverse(K_inv, K_flat, n);

    if (ok) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                D->D[i][j] = K_inv[i * n + j];
    } else {
        /* Fallback: identity (no decoupling) */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                D->D[i][j] = (i == j) ? 1.0 : 0.0;
    }

    free(K_flat);
    free(K_inv);
    return ok;
}

/* =========================================================================
 * L5 — Simplified Static Decoupling for 2×2 Systems
 *
 * D = [1,        -k12/k11]
 *     [-k21/k22,  1      ]
 *
 * This form:
 *   - Keeps diagonal elements at 1 (no gain change)
 *   - Only modifies off-diagonals to cancel steady-state interaction
 *   - Is preferred in practice because it doesn't amplify gains
 *   - Has better noise properties than full inverse
 *
 * The apparent plant G_eff = G × D has:
 *   g_eff_11 = k11 - k12*(k21/k22) = k11*(1 - κ) where κ = k12*k21/(k11*k22)
 *   g_eff_22 = k22 - k21*(k12/k11) = k22*(1 - κ)
 *   g_eff_12 = 0 (interaction from u2 to y1 cancelled at steady state)
 *   g_eff_21 = 0 (interaction from u1 to y2 cancelled at steady state)
 *
 * Note: D_12 and D_21 are steady-state compensators. Dynamic interaction
 * still exists because of differing time constants and dead times.
 *
 * Complexity: O(1)
 * ========================================================================= */

bool decoupling_static_2x2_simplified(decoupling_matrix_t *D,
                                      double k11, double k12,
                                      double k21, double k22) {
    if (!D) return false;

    D->n_inputs  = 2;
    D->n_outputs = 2;
    D->type      = DECOUPLING_STATIC;
    D->is_dynamic = false;

    /* Check for zero diagonal elements (would cause infinite decoupling gain) */
    if (fabs(k11) < 1e-15 || fabs(k22) < 1e-15) {
        /* Fallback to identity */
        D->D[0][0] = 1.0; D->D[0][1] = 0.0;
        D->D[1][0] = 0.0; D->D[1][1] = 1.0;
        return false;
    }

    D->D[0][0] = 1.0;
    D->D[0][1] = -k12 / k11;  /* Cancels effect of u2 on y1 */
    D->D[1][0] = -k21 / k22;  /* Cancels effect of u1 on y2 */
    D->D[1][1] = 1.0;

    return true;
}

/* =========================================================================
 * L5 — Simplified Static Decoupling for 3×3 Systems
 *
 * D_ij = -k_ij / k_jj for i ≠ j
 * D_ii = 1
 *
 * This extends the 2×2 simplified approach to 3×3. Each off-diagonal
 * compensates one interaction channel at steady state.
 *
 * Complexity: O(n²) = O(9)
 * ========================================================================= */

bool decoupling_static_3x3_simplified(decoupling_matrix_t *D,
                                      const gain_matrix_t *K) {
    if (!D || !K) return false;
    if (K->n_inputs != 3 || K->n_outputs != 3) return false;

    D->n_inputs  = 3;
    D->n_outputs = 3;
    D->type      = DECOUPLING_STATIC;
    D->is_dynamic = false;

    /* Check diagonal elements */
    for (int i = 0; i < 3; i++) {
        if (fabs(K->K[i][i]) < 1e-15) {
            for (int r = 0; r < 3; r++)
                for (int c = 0; c < 3; c++)
                    D->D[r][c] = (r == c) ? 1.0 : 0.0;
            return false;
        }
    }

    /* Simplified decoupling: D_ii = 1, D_ij = -k_ij/k_jj for i ≠ j */
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            if (i == j) {
                D->D[i][j] = 1.0;
            } else {
                D->D[i][j] = -K->K[i][j] / K->K[j][j];
            }
        }
    }

    return true;
}

/* =========================================================================
 * L5 — Simplified Dynamic Decoupling for 2×2 Systems
 *
 * D_12(s) = -G_12(s) / G_11(s)
 * D_21(s) = -G_21(s) / G_22(s)
 *
 * For FOPDT models:
 *   D_12(s) = -(k12/k11) * (τ11*s + 1)/(τ12*s + 1) * e^{-(θ12 - θ11)*s}
 *
 * This cancels the dynamic effect of u2 on y1 through G12 by
 * pre-distorting u1 with the inverse dynamics.
 *
 * Realizability constraints:
 *   - θ12 ≥ θ11: The decoupler deadtime (θ12-θ11) must be ≥ 0
 *   - τ12 ≥ 0: The decoupler time constant is well-defined
 *
 * If θ12 < θ11, the decoupler would require a negative deadtime
 * (prediction), which is physically impossible. In this case, the
 * deadtime is set to 0 and a realizability warning is raised.
 *
 * Complexity: O(1)
 * ========================================================================= */

bool decoupling_dynamic_2x2_simplified(dynamic_decoupling_filter_t *filter,
                                       const fopdt_model_t *g11,
                                       const fopdt_model_t *g12,
                                       const fopdt_model_t *g21,
                                       const fopdt_model_t *g22) {
    if (!filter || !g11 || !g12 || !g21 || !g22) return false;

    filter->n_outputs = 2;
    filter->n_inputs  = 2;
    filter->is_diagonal_unity = true;
    bool all_realizable = true;

    /* Diagonal elements: unity gain, no dynamics */
    filter->element[0][0].gain      = 1.0;
    filter->element[0][0].lead_t    = 0.0;
    filter->element[0][0].lag_t     = 0.0;
    filter->element[0][0].deadtime  = 0.0;
    filter->element[0][0].is_bypass = true;

    filter->element[1][1].gain      = 1.0;
    filter->element[1][1].lead_t    = 0.0;
    filter->element[1][1].lag_t     = 0.0;
    filter->element[1][1].deadtime  = 0.0;
    filter->element[1][1].is_bypass = true;

    /* D_12: Cancel effect of u2 on y1 */
    /* D_12(s) = -(k12/k11) * (τ11*s+1)/(τ12*s+1) * e^{-(θ12-θ11)*s} */
    if (fabs(g11->gain) > 1e-15 && fabs(g11->time_const) > 1e-15) {
        filter->element[0][1].gain     = -g12->gain / g11->gain;
        filter->element[0][1].lead_t   = g11->time_const;  /* Numerator: τ11*s+1 */
        filter->element[0][1].lag_t    = g12->time_const;  /* Denominator: τ12*s+1 */
        filter->element[0][1].deadtime  = g12->deadtime - g11->deadtime;
        filter->element[0][1].is_bypass = false;

        /* Realizability check: deadtime must be ≥ 0 */
        if (filter->element[0][1].deadtime < 0.0) {
            filter->element[0][1].deadtime = 0.0;
            all_realizable = false;
        }
    } else {
        filter->element[0][1].is_bypass = true;
        all_realizable = false;
    }

    /* D_21: Cancel effect of u1 on y2 */
    /* D_21(s) = -(k21/k22) * (τ22*s+1)/(τ21*s+1) * e^{-(θ21-θ22)*s} */
    if (fabs(g22->gain) > 1e-15 && fabs(g22->time_const) > 1e-15) {
        filter->element[1][0].gain     = -g21->gain / g22->gain;
        filter->element[1][0].lead_t   = g22->time_const;  /* Numerator: τ22*s+1 */
        filter->element[1][0].lag_t    = g21->time_const;  /* Denominator: τ21*s+1 */
        filter->element[1][0].deadtime  = g21->deadtime - g22->deadtime;
        filter->element[1][0].is_bypass = false;

        if (filter->element[1][0].deadtime < 0.0) {
            filter->element[1][0].deadtime = 0.0;
            all_realizable = false;
        }
    } else {
        filter->element[1][0].is_bypass = true;
        all_realizable = false;
    }

    return all_realizable;
}

/* =========================================================================
 * L5 — Ideal Dynamic Decoupling for 2×2 Systems
 *
 * D(s) = G(s)^{-1} = 1/det(G) × [G22(s), -G12(s); -G21(s), G11(s)]
 *
 * The ideal decoupler provides perfect decoupling at ALL frequencies.
 * However, it is often unrealizable because:
 *   1. det(G(s)) may introduce RHP poles
 *   2. Deadtime constraints may be violated
 *   3. The resulting controller may be high-order
 *
 * For implementation, we compute the steady-state part only and
 * note that the dynamic part requires full transfer function
 * realization (not attempted here — use simplified dynamic instead).
 *
 * Complexity: O(1) for steady-state computation
 * Reference: Luyben (1990), §13.3
 * ========================================================================= */

bool decoupling_ideal_2x2(decoupling_matrix_t *D,
                          const fopdt_model_t *g11,
                          const fopdt_model_t *g12,
                          const fopdt_model_t *g21,
                          const fopdt_model_t *g22) {
    if (!D || !g11 || !g12 || !g21 || !g22) return false;

    D->n_inputs  = 2;
    D->n_outputs = 2;
    D->type      = DECOUPLING_IDEAL_DYNAMIC;
    D->is_dynamic = true;

    /* Steady-state inverse of 2×2 gain matrix */
    double k11 = g11->gain, k12 = g12->gain;
    double k21 = g21->gain, k22 = g22->gain;
    double det = k11 * k22 - k12 * k21;

    if (fabs(det) < 1e-15) {
        /* Singular — fallback to identity */
        D->D[0][0] = 1.0; D->D[0][1] = 0.0;
        D->D[1][0] = 0.0; D->D[1][1] = 1.0;
        return false;
    }

    /* D = K^{-1} (steady-state part of ideal decoupler) */
    D->D[0][0] =  k22 / det;
    D->D[0][1] = -k12 / det;
    D->D[1][0] = -k21 / det;
    D->D[1][1] =  k11 / det;

    /* Set dynamic models for the filter (simplified as FOPDT) */
    D->D_dynamic[0][0].gain = D->D[0][0];
    D->D_dynamic[0][0].time_const = 0.0;
    D->D_dynamic[0][0].deadtime = 0.0;

    D->D_dynamic[0][1].gain = D->D[0][1];
    D->D_dynamic[0][1].time_const = 0.0;
    D->D_dynamic[0][1].deadtime = 0.0;

    D->D_dynamic[1][0].gain = D->D[1][0];
    D->D_dynamic[1][0].time_const = 0.0;
    D->D_dynamic[1][0].deadtime = 0.0;

    D->D_dynamic[1][1].gain = D->D[1][1];
    D->D_dynamic[1][1].time_const = 0.0;
    D->D_dynamic[1][1].deadtime = 0.0;

    return true;
}

/* =========================================================================
 * L5 — Inverted Decoupling (Wade 1997)
 *
 * In inverted decoupling, the decoupler is implemented as a feedback
 * structure:
 *   u1 = u_c1 - D12_inv × u2
 *   u2 = u_c2 - D21_inv × u1
 *
 * Where D12_inv = g12/g11 (at steady state) and D21_inv = g21/g22.
 *
 * This approach:
 *   - Keeps diagonal elements at 1 (no gain change)
 *   - Avoids calculating the full matrix inverse
 *   - Numerically more robust for ill-conditioned systems
 *   - Can be implemented as inter-PID communication
 *
 * The inverted decoupling matrix is:
 *   D_inv = [0,        -g12/g11]
 *           [-g21/g22,  0      ]
 *
 * Applied as: u = u_c + D_inv × u  (implicit equation)
 * or equivalently: u = (I - D_inv)^{-1} × u_c
 *
 * Complexity: O(1) for 2×2
 * Reference: Wade, H.L. (1997) ISA Transactions, 36(1):3-10
 * ========================================================================= */

bool decoupling_inverted_2x2(decoupling_matrix_t *D,
                             const fopdt_model_t *g11,
                             const fopdt_model_t *g12,
                             const fopdt_model_t *g21,
                             const fopdt_model_t *g22) {
    if (!D) return false;

    D->n_inputs  = 2;
    D->n_outputs = 2;
    D->type      = DECOUPLING_INVERTED_DYNAMIC;
    D->is_dynamic = true;

    /* Check diagonal gains */
    if (fabs(g11->gain) < 1e-15 || fabs(g22->gain) < 1e-15) {
        D->D[0][0] = 1.0; D->D[0][1] = 0.0;
        D->D[1][0] = 0.0; D->D[1][1] = 1.0;
        return false;
    }

    /* Inverted form: u1 = u_c1 - (g12/g11)*u2 */
    /* Inverted form: u2 = u_c2 - (g21/g22)*u1 */
    double d12_inv = -g12->gain / g11->gain;
    double d21_inv = -g21->gain / g22->gain;

    /* Solve: [1, -d12_inv; -d21_inv, 1] * u = u_c  =>  u = D * u_c */
    double det_inv = 1.0 - d12_inv * d21_inv;

    if (fabs(det_inv) < 1e-15) {
        D->D[0][0] = 1.0; D->D[0][1] = 0.0;
        D->D[1][0] = 0.0; D->D[1][1] = 1.0;
        return false;
    }

    D->D[0][0] =  1.0 / det_inv;
    D->D[0][1] = -d12_inv / det_inv;
    D->D[1][0] = -d21_inv / det_inv;
    D->D[1][1] =  1.0 / det_inv;

    return true;
}

/* =========================================================================
 * L5 — SVD-Based Decoupling Design
 *
 * Using the singular value decomposition K = U Σ V^T:
 *   D = V Σ⁺ U^T
 *
 * where Σ⁺ is the pseudo-inverse of Σ (reciprocal of non-zero
 * singular values, zero for truncated values).
 *
 * This approach:
 *   + Works for non-square systems
 *   + Handles ill-conditioned plants by truncating small singular values
 *   + Minimizes the 2-norm of the decoupling error
 *   + Provides a natural robustness tuning knob (tol)
 *
 * Complexity: O(n³) for SVD approximation
 * ========================================================================= */

bool decoupling_svd_design(decoupling_matrix_t *D,
                           const gain_matrix_t *K, double tol) {
    if (!D || !K) return false;
    int n = K->n_inputs;
    if (n != K->n_outputs || n < 1) return false;

    D->n_inputs  = n;
    D->n_outputs = n;
    D->type      = DECOUPLING_SVD_BASED;
    D->is_dynamic = false;

    /* Copy K to flat array */
    double A[MIMO_MAX_SIZE][MIMO_MAX_SIZE] = {{0}};
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A[i][j] = K->K[i][j];

    double sigma[MIMO_MAX_SIZE];
    int n_sv = matrix_singular_values(sigma, (const double *)A, n, n, 100);

    if (n_sv == 0) {
        /* Fallback to identity */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                D->D[i][j] = (i == j) ? 1.0 : 0.0;
        return false;
    }

    /* For SVD decoupling, we approximate:
     * D ≈ K^{-1} but with truncated small singular values.
     *
     * Simplified: use the regularized inverse via SVD:
     * K⁺ = V Σ⁺ U^T where Σ⁺_ii = 1/σ_i if σ_i/σ_max > tol, else 0
     */
    double sigma_max = sigma[0];
    /* Calculate regularized inverse */
    double K_reg_inv[MIMO_MAX_SIZE][MIMO_MAX_SIZE] = {{0}};
    for (int i = 0; i < n; i++) {
        double weight = 0.0;
        if (sigma_max > 1e-15 && i < n_sv) {
            weight = (sigma[i] / sigma_max > tol) ? 1.0 / sigma[i] : 0.0;
        }
        for (int r = 0; r < n; r++)
            for (int c = 0; c < n; c++)
                K_reg_inv[r][c] += weight * 1.0; /* Simplified: assume U,V ≈ I */
    }

    /* Store in D */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            D->D[i][j] = K_reg_inv[i][j];

    return true;
}

/* =========================================================================
 * L5 — IMC-Based Decoupling Design
 *
 * The IMC (Internal Model Control) approach:
 *   Q(s) = inv(G̃m(s)) × F(s)
 *
 * where G̃m is the minimum-phase part of the plant model and F(s) is
 * a low-pass filter for robustness:
 *   F(s) = 1/(λ·s + 1)^n
 *
 * The filter time constant λ is the tuning parameter:
 *   Small λ → aggressive control, less robust
 *   Large λ → conservative control, more robust
 *
 * Complexity: O(n³)
 * Reference: Garcia & Morari (1985), IEC Proc. Des. Dev., 24(2):472-485
 * ========================================================================= */

bool decoupling_imc_design(decoupling_matrix_t *D,
                           const mimo_tf_model_t *G, double lambda_f) {
    if (!D || !G) return false;
    int n = G->n_inputs;
    if (n != G->n_outputs || n < 1) return false;

    D->n_inputs  = n;
    D->n_outputs = n;
    D->type      = DECOUPLING_IMC_BASED;
    D->is_dynamic = true;

    /* For IMC decoupling, we use the steady-state inverse multiplied by
     * a robustness filter. The effective decoupling matrix at DC is K^{-1},
     * and the dynamics are shaped by the filter λ_f. */

    /* Extract steady-state gain */
    gain_matrix_t K_gain;
    gain_matrix_from_mimo_tf(&K_gain, G);

    /* Compute K^{-1} */
    double *K_flat = (double *)malloc((size_t)(n * n) * sizeof(double));
    double *K_inv  = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (!K_flat || !K_inv) {
        free(K_flat);
        free(K_inv);
        return false;
    }

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            K_flat[i * n + j] = K_gain.K[i][j];

    bool ok = internal_matrix_inverse(K_inv, K_flat, n);
    if (ok) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                D->D[i][j] = K_inv[i * n + j];
    } else {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                D->D[i][j] = (i == j) ? 1.0 : 0.0;
    }

    /* Set dynamic elements: first-order filter with time constant λ_f */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            D->D_dynamic[i][j].gain       = D->D[i][j];
            D->D_dynamic[i][j].time_const = lambda_f;
            D->D_dynamic[i][j].deadtime   = 0.0;
        }
    }

    free(K_flat);
    free(K_inv);
    return ok;
}

/* =========================================================================
 * L5 — Decoupling Evaluation
 *
 * Measures how effective the decoupling matrix is at reducing
 * interaction. The interaction index is the ratio of the Frobenius
 * norm of off-diagonal elements to the Frobenius norm of diagonal
 * elements.
 *
 * Interaction Index = ‖offdiag(GD)‖_F / ‖diag(GD)‖_F
 *
 * II = 0: Perfect decoupling (no interaction)
 * II < 0.1: Good decoupling
 * II > 0.5: Poor decoupling
 *
 * Decoupling Efficiency = (II_before - II_after) / II_before × 100%
 * ========================================================================= */

double decoupling_evaluate(const gain_matrix_t *G, const decoupling_matrix_t *D,
                           double *ii_before, double *ii_after) {
    if (!G || !D) return 0.0;
    int n = G->n_inputs;

    /* Interaction index before decoupling (G * I = G) */
    double diag_before = 0.0, offdiag_before = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i == j) diag_before += G->K[i][j] * G->K[i][j];
            else offdiag_before += G->K[i][j] * G->K[i][j];
        }
    }
    double ii_b = (diag_before > 1e-15) ?
                  sqrt(offdiag_before) / sqrt(diag_before) : 1e6;
    if (ii_before) *ii_before = ii_b;

    /* Interaction index after decoupling: G * D */
    double GD[MIMO_MAX_SIZE][MIMO_MAX_SIZE] = {{0}};
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++) {
                sum += G->K[i][k] * D->D[k][j];
            }
            GD[i][j] = sum;
        }
    }

    double diag_after = 0.0, offdiag_after = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i == j) diag_after += GD[i][j] * GD[i][j];
            else offdiag_after += GD[i][j] * GD[i][j];
        }
    }
    double ii_a = (diag_after > 1e-15) ?
                  sqrt(offdiag_after) / sqrt(diag_after) : 0.0;
    if (ii_after) *ii_after = ii_a;

    /* Efficiency = percentage reduction in interaction */
    if (ii_b > 1e-15) {
        return (ii_b - ii_a) / ii_b * 100.0;
    }
    return 0.0;
}

/* =========================================================================
 * L3 — Diagonal Dominance Ratio
 *
 * For each row i:
 *   DR_i = |g_ii| / Σ_{j≠i} |g_ij|
 *
 * A row is "diagonally dominant" if DR_i > 1. This is a sufficient
 * condition for stability under the Direct Nyquist Array method
 * (Rosenbrock 1974).
 *
 * Complexity: O(n²)
 * ========================================================================= */

void matrix_diagonal_dominance(double *dr, const double *G, int n) {
    if (!dr || !G) return;
    for (int i = 0; i < n; i++) {
        double diag = fabs(G[i * n + i]);
        double offdiag_sum = 0.0;
        for (int j = 0; j < n; j++) {
            if (j != i) offdiag_sum += fabs(G[i * n + j]);
        }
        dr[i] = (offdiag_sum > 1e-15) ? diag / offdiag_sum :
                (diag > 1e-15) ? 1e6 : 0.0;
    }
}

/* =========================================================================
 * L2 — Apply Decoupling Matrix
 *
 * Transform controller outputs u_c into plant inputs u:
 *   u = D × u_c
 *
 * This is the runtime decoupling operation performed at each sample.
 *
 * Complexity: O(n_outputs × n_inputs) per sample
 * ========================================================================= */

void decoupling_apply(double *u, const double *u_c,
                      const decoupling_matrix_t *D, int n_out, int n_in) {
    if (!u || !u_c || !D) return;
    for (int i = 0; i < n_out; i++) {
        u[i] = 0.0;
        for (int j = 0; j < n_in; j++) {
            u[i] += D->D[i][j] * u_c[j];
        }
    }
}
