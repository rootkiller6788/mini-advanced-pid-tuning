#ifndef DECOUPLING_MATRIX_H
#define DECOUPLING_MATRIX_H

/**
 * @file    decoupling_matrix.h
 * @brief   Decoupling Matrix Design and Operations — L2/L3/L5
 *
 * The decoupling matrix D transforms the controller outputs u_c into
 * actual plant inputs u = D * u_c, such that the apparent plant seen
 * by the controller G_app(s) = G(s) * D(s) becomes diagonal (or
 * approximately diagonal). This enables independent SISO PID design
 * for each loop.
 *
 * Knowledge Mapping:
 *   L2 (Concepts):  Pre-compensator, post-compensator, static/dynamic
 *                    decoupling, simplified/ideal decoupling, inverted
 *                    decoupling
 *   L3 (Structures): Decoupling network matrix representation
 *   L5 (Algorithms): Static inverse design, simplified dynamic, ideal
 *                    dynamic, SVD-based, inverted decoupling
 *
 * Decoupling Types:
 *   1. Static: D = K^{-1} (plant inverse at DC)
 *   2. Simplified Dynamic: D(s) with 1s on diagonal,
 *      D_ij(s) = -G_ij(s)/G_ii(s) for off-diagonals
 *   3. Ideal Dynamic: D(s) = G(s)^{-1} (full inverse, realizable)
 *   4. Inverted: Feedback-style decoupling (Wade 1997)
 *   5. SVD-Based: Using singular value decomposition
 *
 * For a 2×2 system, simplified dynamic decoupling uses:
 *   D(s) = [ 1,              -G12(s)/G11(s) ]
 *          [ -G21(s)/G22(s),  1              ]
 *
 * This cancels off-diagonal effects assuming perfect plant knowledge.
 *
 * References:
 *   Wade, H.L. (1997) "Inverted decoupling: a neglected technique",
 *     ISA Transactions, 36(1):3-10
 *   Skogestad & Postlethwaite (2005), §10.8
 *   Luyben, W.L. (1990) "Process Modeling, Simulation and Control",
 *     McGraw-Hill, Ch. 13
 */

#include "decoupling_core.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Matrix Utility Types
 * ========================================================================= */

/** Dynamic compensator element: a lead-lag + deadtime structure.
 *   C(s) = K * (T1*s + 1)/(T2*s + 1) * e^{-θ*s}
 * This captures the most common dynamic cancellation filters. */
typedef struct {
    double gain;       /** Filter gain K */
    double lead_t;     /** Lead time constant T1 (numerator) */
    double lag_t;      /** Lag time constant T2 (denominator) */
    double deadtime;   /** Dead time θ */
    bool   is_bypass;  /** True if this element is bypassed (gain=1, no dynamics) */
} lead_lag_t;

/** Dynamic decoupling filter bank for a MIMO system.
 *  Each D_ij(s) is a lead-lag filter that cancels the interaction
 *  from input j to output i. */
typedef struct {
    int        n_outputs;
    int        n_inputs;
    lead_lag_t element[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS];
    bool       is_diagonal_unity; /** True if diagonal elements are 1 */
} dynamic_decoupling_filter_t;

/* =========================================================================
 * Matrix Operations API — L3
 * ========================================================================= */

/**
 * Compute the transpose of a matrix: A^T[i][j] = A[j][i].
 * Complexity: O(n_rows × n_cols)
 */
void matrix_transpose(double *dest, const double *src, int n_rows, int n_cols);

/**
 * Compute matrix multiplication C = A × B.
 * C[i][j] = Σ_k A[i][k] * B[k][j]
 * Complexity: O(m×k×n) where dim(A)=m×k, dim(B)=k×n
 * @param C      Output matrix (caller-allocated)
 * @param A      Left matrix
 * @param B      Right matrix
 * @param m      Rows of A
 * @param k      Cols of A (= rows of B)
 * @param n      Cols of B
 */
void matrix_multiply(double *C, const double *A, const double *B,
                     int m, int k, int n);

/**
 * Compute the determinant of a square matrix using Gaussian elimination
 * with partial pivoting.
 *
 * Complexity: O(n³)
 * @param A    Input matrix (caller-allocated, not modified)
 * @param n    Dimension
 * @return     Determinant value
 */
double matrix_determinant(const double *A, int n);

/**
 * Compute the matrix inverse A^{-1} using Gaussian elimination with
 * partial pivoting.
 *
 * Complexity: O(n³)
 * @param A_inv   Output inverse matrix
 * @param A       Input matrix
 * @param n       Dimension
 * @return        true if invertible, false if singular
 */
bool matrix_inverse(double *A_inv, const double *A, int n);

/**
 * Compute the condition number of a matrix using the 1-norm:
 * κ_1(A) = ||A||₁ × ||A^{-1}||₁
 *
 * Complexity: O(n³) (needs inverse)
 * Reference: Golub & Van Loan, "Matrix Computations", §2.7
 */
double matrix_condition_number(const double *A, int n);

/**
 * Compute singular values of a real matrix using the power iteration
 * method (simplified SVD for condition number estimation).
 *
 * Complexity: O(n_max_iter × n²)
 * @param sigma       Output: singular values in descending order
 * @param A           Input matrix (n_rows × n_cols)
 * @param n_rows      Number of rows
 * @param n_cols      Number of columns
 * @param max_iter    Maximum iterations for power method (e.g., 100)
 * @return            Number of converged singular values (> 0)
 */
int matrix_singular_values(double *sigma, const double *A,
                           int n_rows, int n_cols, int max_iter);

/**
 * Compute the Morari Resiliency Index: MRI = σ_min(G)
 * where σ_min is the smallest singular value of the steady-state gain.
 * MRI measures the minimum gain direction — small MRI means large
 * input moves are needed in some directions, indicating poor
 * controllability.
 *
 * Complexity: O(n² × max_iter)
 * Reference: Morari, M. (1983) "Design of Resilient Processing Plants",
 *   Chemical Engineering Science, 38(11):1881-1891
 */
double matrix_morari_index(const double *G, int n);

/* =========================================================================
 * Static Decoupling Design — L5
 * ========================================================================= */

/**
 * Design a static decoupling matrix D = K^{-1}.
 *
 * The static decoupler makes the apparent process at steady state
 * to be the identity matrix: G(0) × D = I.
 *
 * For a 2×2 system:
 *   D = [k11 k12; k21 k22]^{-1} = 1/det(K) * [k22, -k12; -k21, k11]
 *
 * Complexity: O(n³) (general case), O(1) (2×2 special case)
 * @param D          Output decoupling matrix
 * @param K          Plant steady-state gain matrix
 * @return           true if K is invertible
 */
bool decoupling_static_design(decoupling_matrix_t *D, const gain_matrix_t *K);

/**
 * Design a simplified static decoupler for a 2×2 system:
 *   D = [1,        -k12/k11]
 *       [-k21/k22,  1      ]
 *
 * This form has unity diagonal (no gain correction) and only modifies
 * the off-diagonal terms to cancel interaction at steady state.
 * It is preferred in practice because it does not amplify gains.
 *
 * Complexity: O(1)
 * @return true if k11 and k22 are non-zero
 */
bool decoupling_static_2x2_simplified(decoupling_matrix_t *D,
                                      double k11, double k12,
                                      double k21, double k22);

/**
 * Design a simplified static decoupler for a 3×3 system:
 *   D_ij = -k_ij / k_jj for i ≠ j, D_ii = 1.
 *
 * Complexity: O(n²) where n = 3
 * @return true if all diagonal elements are non-zero
 */
bool decoupling_static_3x3_simplified(decoupling_matrix_t *D,
                                      const gain_matrix_t *K);

/* =========================================================================
 * Dynamic Decoupling Design — L5
 * ========================================================================= */

/**
 * Design a simplified dynamic decoupling filter for a 2×2 system.
 *
 * Using the FOPDT models for each channel:
 *   D_12(s) = -G_12(s)/G_11(s) = -(k12/k11) * (τ11*s+1)/(τ12*s+1) * e^{-(θ12-θ11)*s}
 *   D_21(s) = -G_21(s)/G_22(s) = -(k21/k22) * (τ22*s+1)/(τ21*s+1) * e^{-(θ21-θ22)*s}
 *
 * Each D_ij(s) is approximated as a lead-lag filter.
 * If (θ12 - θ11) < 0, the deadtime is negative (prediction), which is
 * physically unrealizable — in that case the deadtime is set to 0 and
 * a warning is flagged.
 *
 * Complexity: O(1)
 * @param filter    Output dynamic filter structure
 * @param g11,g12,g21,g22  FOPDT models for each channel
 * @return          true if all dynamic filters are realizable
 */
bool decoupling_dynamic_2x2_simplified(dynamic_decoupling_filter_t *filter,
                                       const fopdt_model_t *g11,
                                       const fopdt_model_t *g12,
                                       const fopdt_model_t *g21,
                                       const fopdt_model_t *g22);

/**
 * Design an ideal dynamic decoupler for a 2×2 system:
 * D(s) = G(s)^{-1}
 *
 * D(s) = 1/det(G(s)) * [ G22(s), -G12(s); -G21(s), G11(s) ]
 *
 * The ideal decoupler provides perfect decoupling at all frequencies
 * but is often unrealizable due to deadtime constraints and may
 * produce high-order controllers.
 *
 * Complexity: O(1) for 2×2
 * Reference: Luyben (1990), §13.3
 */
bool decoupling_ideal_2x2(decoupling_matrix_t *D,
                          const fopdt_model_t *g11,
                          const fopdt_model_t *g12,
                          const fopdt_model_t *g21,
                          const fopdt_model_t *g22);

/**
 * Design an inverted decoupler for a 2×2 system (Wade 1997).
 *
 * In inverted decoupling, the decoupler output feeds back into itself:
 *   u1 = u_c1 - (g12/g11) * u2
 *   u2 = u_c2 - (g21/g22) * u1
 *
 * This form has the advantage that the diagonal elements remain 1,
 * avoiding gain amplification. It is implemented as a feedback
 * structure rather than a feedforward pre-compensator.
 *
 * Complexity: O(1)
 * Reference: Wade, H.L. (1997), ISA Transactions
 */
bool decoupling_inverted_2x2(decoupling_matrix_t *D,
                             const fopdt_model_t *g11,
                             const fopdt_model_t *g12,
                             const fopdt_model_t *g21,
                             const fopdt_model_t *g22);

/**
 * Design an SVD-based decoupling matrix for a MIMO system.
 *
 * Using SVD: K = U Σ V^T, the decoupler is:
 *   D = V Σ^{-1} U^T
 *
 * This approach handles non-square systems and ill-conditioned
 * plants by truncating small singular values. It provides a
 * pseudo-inverse that minimizes the 2-norm of the error.
 *
 * Complexity: O(n³)
 * @param tol   Singular value truncation tolerance (σ_i/σ_max < tol → truncate)
 * @return      true if at least one singular value is above tolerance
 */
bool decoupling_svd_design(decoupling_matrix_t *D,
                           const gain_matrix_t *K, double tol);

/**
 * Design an IMC-based decoupling matrix.
 *
 * The IMC (Internal Model Control) approach separates the plant model
 * G̃ into a minimum-phase part G̃_- and a non-minimum-phase part G̃_+.
 * The decoupler is then designed using the inverse of G̃_- plus a
 * low-pass filter for robustness.
 *
 *   Q(s) = G̃_-^{-1}(s) * F(s)       (IMC controller)
 *   D(s) implemented via: u = Q * y_sp
 *
 * Complexity: O(n³)
 * @param lambda_f   IMC filter time constant (larger = more robust)
 */
bool decoupling_imc_design(decoupling_matrix_t *D,
                           const mimo_tf_model_t *G, double lambda_f);

/* =========================================================================
 * Decoupling Evaluation — L5
 * ========================================================================= */

/**
 * Evaluate the effectiveness of a decoupling matrix by computing the
 * relative interaction index before and after decoupling.
 *
 * Interaction Index = ||offdiag(G*D)||_F / ||diag(G*D)||_F
 * where ||·||_F is the Frobenius norm.
 *
 * A perfect decoupler gives II = 0.
 *
 * Complexity: O(n³)
 * @param G          Plant steady-state gain
 * @param D          Decoupling matrix
 * @param ii_before  Output: interaction index without D
 * @param ii_after   Output: interaction index with D applied
 * @return           Decoupling efficiency = (ii_before - ii_after)/ii_before
 */
double decoupling_evaluate(const gain_matrix_t *G, const decoupling_matrix_t *D,
                           double *ii_before, double *ii_after);

/**
 * Compute the diagonal dominance ratio for each row i:
 *   DR_i = |g_ii| / Σ_{j≠i} |g_ij|
 *
 * A row is diagonally dominant if DR_i > 1.
 *
 * Complexity: O(n²)
 * @param dr    Output array of dominance ratios (length n)
 * @param G     Gain matrix
 * @param n     Dimension
 */
void matrix_diagonal_dominance(double *dr, const double *G, int n);

/**
 * Apply the decoupling matrix to transform controller outputs u_c
 * into actual plant inputs u = D × u_c.
 *
 * Complexity: O(n_outputs × n_inputs)
 * @param u         Output plant inputs
 * @param u_c       Controller outputs
 * @param D         Decoupling matrix
 * @param n_out     Number of outputs
 * @param n_in      Number of inputs
 */
void decoupling_apply(double *u, const double *u_c,
                      const decoupling_matrix_t *D, int n_out, int n_in);

#ifdef __cplusplus
}
#endif

#endif /* DECOUPLING_MATRIX_H */
