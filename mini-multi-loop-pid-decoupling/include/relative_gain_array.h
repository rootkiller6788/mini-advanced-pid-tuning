#ifndef RELATIVE_GAIN_ARRAY_H
#define RELATIVE_GAIN_ARRAY_H

/**
 * @file    relative_gain_array.h
 * @brief   Relative Gain Array (RGA) — L1/L4/L5
 *
 * The Relative Gain Array (RGA), introduced by Bristol (1966), is the
 * fundamental tool for analyzing interactions in MIMO systems and
 * selecting input-output pairings. The RGA is defined as:
 *
 *   Λ = K .* (K^{-1})^T
 *
 * where K is the steady-state gain matrix and ".*" is the element-wise
 * (Hadamard) product. Each element λ_ij quantifies the interaction
 * between input u_j and output y_i:
 *
 *   λ_ij = k_ij * k̂_ji
 *
 * where k̂_ji is element (j,i) of the inverse gain matrix.
 *
 * Knowledge Mapping:
 *   L1 (Definitions):  RGA matrix, RGA element, pairing, Niederlinski index
 *   L4 (Laws):         RGA properties (row/col sum = 1), Niederlinski Theorem
 *   L5 (Algorithms):   RGA computation, pairing selection, NI validation
 *
 * RGA Properties (proven in Lean 4):
 *   1. Sum of any row = 1
 *   2. Sum of any column = 1
 *   3. RGA is independent of scaling: Λ(αK) = Λ(K) for α ≠ 0
 *   4. If K is diagonal, Λ = I
 *   5. If K is triangular, Λ = I
 *
 * RGA Pairing Rules (Bristol):
 *   1. Pair on RGA elements closest to 1.0
 *   2. Avoid negative RGA elements (indicate conditional stability)
 *   3. Avoid very large RGA elements (|λ| > 5, indicate ill-conditioning)
 *   4. Avoid pairing on λ ≈ 0 (no effective control)
 *
 * References:
 *   Bristol (1966), IEEE Trans. AC-11(1):133-134
 *   Skogestad & Postlethwaite (2005), §3.4
 *   Seborg et al. (2016), §18.5
 */

#include "decoupling_core.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * RGA Pairing Search Metrics
 * ========================================================================= */

/** Result of a pairing search: for each output, which input to pair with. */
typedef struct {
    int     output_index;       /** Which output (row) */
    int     chosen_input;       /** Selected input (column) */
    double  rga_value;          /** λ for this pair */
    double  distance_from_one;  /** |λ - 1| */
    bool    is_negative;        /** True if λ < 0 */
    bool    is_large;           /** True if |λ| > 5 */
    pairing_quality_t quality;  /** Quality assessment */
} rga_pairing_candidate_t;

/** Complete RGA analysis result including all pairing recommendations. */
typedef struct {
    rga_matrix_t          lambda;           /** The RGA matrix itself */
    rga_pairing_candidate_t candidates[MIMO_MAX_SIZE][MIMO_MAX_SIZE];
                                            /** Pairing evaluation for every (i,j) */
    pairing_config_t      best_pairing;     /** Best overall I/O pairing */
    double                row_sum_error[MIMO_MAX_SIZE];   /** Σλ - 1 per row */
    double                col_sum_error[MIMO_MAX_SIZE];   /** Σλ - 1 per col */
    bool                  is_consistent;    /** True if row/col sums ≈ 1 */
} rga_analysis_t;

/* =========================================================================
 * RGA Computation API
 * ========================================================================= */

/**
 * Compute the RGA from a steady-state gain matrix.
 * Λ = K .* (K^{-1})^T
 *
 * Algorithm:
 *   1. Compute K^{-1} using Gaussian elimination with partial pivoting
 *   2. For each (i,j): λ_ij = K[i][j] * K_inv[j][i]
 *
 * Complexity: O(n³) — dominated by matrix inversion.
 * Stability: Uses partial pivoting; warns if matrix is near-singular.
 *
 * @param rga      Output RGA matrix
 * @param K        Input steady-state gain matrix (must be square)
 * @return         true if inversion succeeded, false if singular
 */
bool rga_compute(rga_matrix_t *rga, const gain_matrix_t *K);

/**
 * Compute the RGA from a MIMO transfer function model by first
 * extracting the steady-state gain matrix.
 *
 * Complexity: O(n²) extraction + O(n³) inversion.
 * See: rga_compute()
 */
bool rga_compute_from_mimo(rga_matrix_t *rga, const mimo_tf_model_t *mimo);

/**
 * Perform full RGA analysis: compute RGA, evaluate all pairings,
 * recommend best pairing, check consistency.
 *
 * Complexity: O(n³) + O(n²) for evaluation.
 * @param analysis  Output analysis structure
 * @param K         Steady-state gain matrix
 * @return          true if RGA computation succeeded
 */
bool rga_analyze(rga_analysis_t *analysis, const gain_matrix_t *K);

/**
 * Evaluate the quality of a specific input-output pair based on
 * its RGA value.
 *
 * Classification:
 *   λ = 1.0 ± 0.15 → OPTIMAL
 *   0.5 ≤ λ ≤ 5, λ > 0 → ACCEPTABLE
 *   λ > 5 or λ < 0.1 (positive) → MARGINAL
 *   λ < 0 → INFEASIBLE
 *
 * Complexity: O(1)
 * Reference: Skogestad & Postlethwaite, Table 3.4
 */
pairing_quality_t rga_evaluate_pair(double lambda_ij);

/**
 * Find the best RGA-based pairing using the greedy algorithm:
 * For each output i, select the input j with largest RGA value
 * (closest to 1.0, positive, in [0.3, 3] range if possible).
 *
 * Complexity: O(n²)
 * @param pairing  Output pairing configuration
 * @param rga      Computed RGA matrix
 * @param K        Steady-state gain (for NI calculation)
 * @return         true if a consistent pairing was found
 */
bool rga_find_best_pairing(pairing_config_t *pairing,
                           const rga_matrix_t *rga,
                           const gain_matrix_t *K);

/**
 * Verify the pairing by computing the Niederlinski Index:
 *   NI = det(K) / ∏ k_ii
 *
 * where k_ii are the diagonal elements of K after reordering to match
 * the selected pairing.
 *
 * Niederlinski Theorem (1971):
 *   If NI < 0, the closed-loop system will be unstable under
 *   integral-only control for ANY tuning parameters.
 *
 * Complexity: O(n³) (determinant computation)
 * @return NI value; if < 0, pairing is potentially unstable
 */
double rga_niederlinski_index(const gain_matrix_t *K, const pairing_config_t *pairing);

/**
 * Compute the RGA condition number: κ_Λ = |λ_max| / |λ_min|
 * where λ_max/min are the elements of Λ with largest/smallest absolute value
 * (excluding zeros). Large κ_Λ (> 100) indicates severe interaction and
 * suggests the need for decoupling.
 *
 * Complexity: O(n²)
 */
double rga_condition_number(const rga_matrix_t *rga);

/**
 * Compute the relative interaction array (RIA), an extension of RGA
 * that accounts for dynamic effects through frequency-dependent gains.
 *
 * For each frequency ω_k:
 *   RIA_ij(ω_k) = |G_ij(jω_k)| / Σ_j |G_ij(jω_k)|  (row normalization)
 *
 * This is a simplified frequency-domain RGA useful for identifying
 * which frequencies have the strongest interactions.
 *
 * Complexity: O(n_freq × n²)
 * @param rga        Output RGA (DC/steady-state)
 * @param G          Steady-state gain
 * @param freq       Array of frequencies to evaluate
 * @param n_freq     Number of frequency points
 * @param ria        Output RIA for each frequency [freq_idx][i][j]
 * @return           true if computation succeeded
 */
bool rga_frequency_dependent(rga_matrix_t *rga, const gain_matrix_t *G,
                             const double *freq, int n_freq,
                             double ria[MIMO_MAX_SIZE][MIMO_MAX_SIZE][16]);

/**
 * Apply the RGA-based pairing: reorder the gain matrix so that
 * the selected input-output pairs appear on the diagonal.
 * The returned matrix K_paired has entries reordered such that
 * K_paired[i][i] = k_{pair[i], i} from the original K.
 *
 * Complexity: O(n²)
 */
void rga_reorder_gain_matrix(gain_matrix_t *K_paired,
                             const gain_matrix_t *K_original,
                             const pairing_config_t *pairing);

/**
 * Check RGA consistency: verify that the sum of each row and column
 * equals 1.0 within tolerance. Inconsistent RGA indicates numerical
 * problems or non-square matrices.
 *
 * Complexity: O(n²)
 * @param tol    Tolerance (typically 1e-9)
 * @return       true if all row/col sums are within tol of 1.0
 */
bool rga_check_consistency(const rga_matrix_t *rga, double tol);

/**
 * Compute the RGA for a 2×2 system analytically (fast path).
 *
 * For 2×2 gain matrix K = [k11 k12; k21 k22]:
 *   λ_11 = 1 / (1 - k12*k21/(k11*k22))
 *   λ_12 = 1 - λ_11
 *   λ_21 = 1 - λ_11
 *   λ_22 = λ_11
 *
 * Complexity: O(1)
 */
bool rga_compute_2x2(rga_matrix_t *rga, double k11, double k12, double k21, double k22);

/**
 * Compute the RGA for a 3×3 system using the 3×3 inverse formula.
 * Complexity: O(1) — uses closed-form determinant.
 */
bool rga_compute_3x3(rga_matrix_t *rga,
                     double k11, double k12, double k13,
                     double k21, double k22, double k23,
                     double k31, double k32, double k33);

/**
 * Print the RGA matrix to stdout in a formatted table.
 * Complexity: O(n²)
 */
void rga_print(const rga_matrix_t *rga);

/**
 * Print the pairing configuration with quality assessment.
 * Complexity: O(n)
 */
void rga_print_pairing(const pairing_config_t *pairing);

#ifdef __cplusplus
}
#endif

#endif /* RELATIVE_GAIN_ARRAY_H */
