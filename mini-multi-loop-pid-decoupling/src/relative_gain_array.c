/**
 * @file    relative_gain_array.c
 * @brief   Relative Gain Array Computation and Pairing — L4/L5
 *
 * Implements the complete RGA analysis pipeline:
 *   - RGA computation from steady-state gain matrix
 *   - Pairing quality evaluation
 *   - Best pairing search
 *   - Niederlinski index computation
 *   - Frequency-dependent RGA (DRGA)
 *   - RGA consistency checks
 *
 * Knowledge Coverage:
 *   L4: RGA definition (Bristol 1966), RGA properties, Niederlinski
 *       Theorem (1971)
 *   L5: Gaussian elimination for matrix inversion, pairing search
 *       algorithm, analytical 2×2 and 3×3 RGA formulas
 *
 * The RGA is the single most important tool for MIMO interaction
 * analysis. It answers two fundamental questions:
 *   1. How much do loops interact?
 *   2. Which inputs should control which outputs?
 *
 * References:
 *   Bristol, E.H. (1966) IEEE Trans. AC-11(1):133-134
 *   Niederlinski, A. (1971) Automatica, 7(6):691-701
 *   Skogestad & Postlethwaite (2005), §3.4
 */

#include "relative_gain_array.h"
#include "decoupling_core.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <float.h>

/* =========================================================================
 * Internal: Matrix Inversion via Gaussian Elimination with Partial Pivoting
 *
 * Converts matrix A to reduced row-echelon form using augmented matrix
 * [A | I]. Time complexity: O(n³). Space complexity: O(n²).
 *
 * Partial pivoting selects the largest absolute element in the current
 * column to be the pivot, improving numerical stability.
 *
 * Reference: Golub & Van Loan, "Matrix Computations", 4th ed., §3.3
 * ========================================================================= */

static bool internal_matrix_inverse(double *A_inv, const double *A, int n) {
    /* Create augmented matrix: [A | I] */
    /* Use a flat array for the augmented matrix: rows of 2n elements */
    int n2 = 2 * n;
    double *aug = (double *)malloc((size_t)(n * n2) * sizeof(double));
    if (!aug) return false;

    /* Initialize augmented matrix */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            aug[i * n2 + j] = A[i * n + j];
            aug[i * n2 + j + n] = (i == j) ? 1.0 : 0.0;
        }
    }

    /* Forward elimination with partial pivoting */
    for (int col = 0; col < n; col++) {
        /* Find pivot: row with largest absolute value in column col */
        int pivot_row = col;
        double max_val = fabs(aug[col * n2 + col]);
        for (int row = col + 1; row < n; row++) {
            double val = fabs(aug[row * n2 + col]);
            if (val > max_val) {
                max_val = val;
                pivot_row = row;
            }
        }

        /* Check for singularity */
        if (max_val < 1e-15) {
            free(aug);
            return false;
        }

        /* Swap rows if necessary */
        if (pivot_row != col) {
            for (int j = 0; j < n2; j++) {
                double tmp = aug[col * n2 + j];
                aug[col * n2 + j] = aug[pivot_row * n2 + j];
                aug[pivot_row * n2 + j] = tmp;
            }
        }

        /* Normalize pivot row */
        double pivot = aug[col * n2 + col];
        for (int j = 0; j < n2; j++) {
            aug[col * n2 + j] /= pivot;
        }

        /* Eliminate other rows */
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double factor = aug[row * n2 + col];
            for (int j = 0; j < n2; j++) {
                aug[row * n2 + j] -= factor * aug[col * n2 + j];
            }
        }
    }

    /* Extract inverse from right half */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A_inv[i * n + j] = aug[i * n2 + j + n];
        }
    }

    free(aug);
    return true;
}

/* =========================================================================
 * Internal: Matrix Determinant via LU Decomposition with Partial Pivoting
 * ========================================================================= */

static double internal_matrix_determinant(const double *A, int n) {
    /* Copy A to working matrix */
    double *LU = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (!LU) return 0.0;

    for (int i = 0; i < n * n; i++) {
        LU[i] = A[i];
    }

    double det = 1.0;
    int sign = 1;

    for (int k = 0; k < n; k++) {
        /* Partial pivoting */
        int pivot = k;
        double max_val = fabs(LU[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double val = fabs(LU[i * n + k]);
            if (val > max_val) {
                max_val = val;
                pivot = i;
            }
        }

        if (max_val < 1e-15) {
            free(LU);
            return 0.0;
        }

        if (pivot != k) {
            sign = -sign;
            for (int j = 0; j < n; j++) {
                double tmp = LU[k * n + j];
                LU[k * n + j] = LU[pivot * n + j];
                LU[pivot * n + j] = tmp;
            }
        }

        det *= LU[k * n + k];

        /* Eliminate below */
        for (int i = k + 1; i < n; i++) {
            double factor = LU[i * n + k] / LU[k * n + k];
            for (int j = k; j < n; j++) {
                LU[i * n + j] -= factor * LU[k * n + j];
            }
        }
    }

    free(LU);
    return sign * det;
}

/* =========================================================================
 * L4/L5 — RGA Computation: Λ = K .* (K^{-1})^T
 *
 * Algorithm:
 *   1. Compute K^{-1} using Gaussian elimination with partial pivoting
 *   2. Transpose K^{-1} to get (K^{-1})^T
 *   3. Element-wise multiply: λ_ij = K[i][j] * (K^{-1})^T[i][j]
 *      which is equivalent to λ_ij = K[i][j] * K^{-1}[j][i]
 *
 * This implementation avoids explicit transposition by computing
 * λ_ij = K[i][j] * K_inv[j][i] directly.
 *
 * Complexity: O(n³) — dominated by matrix inversion
 * Numerical stability: Partial pivoting handles near-singular matrices
 *                       but may produce inaccurate results for κ(K) > 10^8
 * ========================================================================= */

bool rga_compute(rga_matrix_t *rga, const gain_matrix_t *K) {
    if (!rga || !K) return false;
    if (K->n_inputs != K->n_outputs) return false;  /* RGA requires square matrix */
    int n = K->n_inputs;
    if (n < 1 || n > MIMO_MAX_SIZE) return false;

    rga->n = n;

    /* Copy K to flat array for inversion */
    double *K_flat = (double *)malloc((size_t)(n * n) * sizeof(double));
    double *K_inv  = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (!K_flat || !K_inv) {
        free(K_flat);
        free(K_inv);
        return false;
    }

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            K_flat[i * n + j] = K->K[i][j];
        }
    }

    bool ok = internal_matrix_inverse(K_inv, K_flat, n);

    if (!ok) {
        /* Matrix is singular — RGA cannot be computed */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                rga->lambda[i][j] = (i == j) ? 1.0 : 0.0; /* Fallback to identity */
            }
        }
        free(K_flat);
        free(K_inv);
        return false;
    }

    /* RGA: λ_ij = K[i][j] * K_inv[j][i] = K[i][j] * (K^{-1})^T[i][j] */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            rga->lambda[i][j] = K->K[i][j] * K_inv[j * n + i];
        }
    }

    free(K_flat);
    free(K_inv);
    return true;
}

/* =========================================================================
 * L5 — RGA from MIMO TF model (convenience wrapper)
 * ========================================================================= */

bool rga_compute_from_mimo(rga_matrix_t *rga, const mimo_tf_model_t *mimo) {
    if (!rga || !mimo) return false;
    if (mimo->n_inputs != mimo->n_outputs) return false;

    gain_matrix_t K;
    gain_matrix_from_mimo_tf(&K, mimo);
    return rga_compute(rga, &K);
}

/* =========================================================================
 * L4 — Pairing Quality Evaluation
 *
 * RGA Pairing Rules (Bristol 1966; Skogestad & Postlethwaite §3.4.4):
 *
 *   λ ≈ 1.0:  No interaction — perfect pairing (OPTIMAL)
 *   0.7 < λ < 1.5: Weak interaction — acceptable (ACCEPTABLE)
 *   0.5 ≤ λ ≤ 5, λ > 0: Manageable interaction (ACCEPTABLE)
 *   λ < 0:  Potentially unstable if any loop fails (INFEASIBLE)
 *   |λ| > 5: Severe interaction, ill-conditioned (MARGINAL)
 *   λ ≈ 0:  No effective control authority (MARGINAL)
 *
 * The most important rule is: NEVER pair on a negative RGA element.
 * Grosdidier et al. (1985) proved that negative RGA values on paired
 * elements imply that the system becomes unstable when any loop is
 * taken out of service (either intentionally or due to saturation).
 *
 * Reference: Grosdidier, Morari & Holt (1985), AIChE J., 31(8):1347-1353
 * ========================================================================= */

pairing_quality_t rga_evaluate_pair(double lambda_ij) {
    double abs_lambda = fabs(lambda_ij);

    /* Negative RGA → infeasible (Grosdidier-Morari-Holt rule) */
    if (lambda_ij < 0.0) {
        return PAIRING_INFEASIBLE;
    }

    /* Near zero → no effective control */
    if (abs_lambda < 0.1) {
        return PAIRING_MARGINAL;
    }

    /* Too large → severe interaction */
    if (abs_lambda > 5.0) {
        return PAIRING_MARGINAL;
    }

    /* Optimal: RGA element very close to 1.0 */
    double distance = fabs(lambda_ij - 1.0);
    if (distance <= 0.20) {
        return PAIRING_OPTIMAL;
    }

    /* Acceptable: positive and within reasonable bounds */
    if (lambda_ij > 0.0 && abs_lambda >= 0.5 && abs_lambda <= 5.0) {
        return PAIRING_ACCEPTABLE;
    }

    /* Everything else is marginal (weak coupling but positive) */
    return PAIRING_MARGINAL;
}

/* =========================================================================
 * L5 — Full RGA Analysis
 *
 * Computes RGA, evaluates all possible pairs, recommends best pairing,
 * and checks numerical consistency (row/column sums should = 1.0).
 * ========================================================================= */

bool rga_analyze(rga_analysis_t *analysis, const gain_matrix_t *K) {
    if (!analysis || !K) return false;
    memset(analysis, 0, sizeof(rga_analysis_t));

    /* Step 1: Compute RGA */
    bool ok = rga_compute(&analysis->lambda, K);
    if (!ok) return false;

    int n = K->n_inputs;

    /* Step 2: Evaluate each (i,j) pair */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double lam = analysis->lambda.lambda[i][j];
            analysis->candidates[i][j].output_index   = i;
            analysis->candidates[i][j].chosen_input   = j;
            analysis->candidates[i][j].rga_value      = lam;
            analysis->candidates[i][j].distance_from_one = fabs(lam - 1.0);
            analysis->candidates[i][j].is_negative    = (lam < 0.0);
            analysis->candidates[i][j].is_large       = (fabs(lam) > 5.0);
            analysis->candidates[i][j].quality        = rga_evaluate_pair(lam);
        }
    }

    /* Step 3: Find best pairing */
    rga_find_best_pairing(&analysis->best_pairing, &analysis->lambda, K);

    /* Step 4: Check consistency (row/col sums should be 1.0) */
    analysis->is_consistent = true;
    for (int i = 0; i < n; i++) {
        double row_sum = 0.0, col_sum = 0.0;
        for (int j = 0; j < n; j++) {
            row_sum += analysis->lambda.lambda[i][j];
            col_sum += analysis->lambda.lambda[j][i];
        }
        analysis->row_sum_error[i] = row_sum - 1.0;
        analysis->col_sum_error[i] = col_sum - 1.0;
        if (fabs(analysis->row_sum_error[i]) > 1e-6 ||
            fabs(analysis->col_sum_error[i]) > 1e-6) {
            analysis->is_consistent = false;
        }
    }

    return true;
}

/* =========================================================================
 * L5 — Best Pairing Search
 *
 * For each output i, select the input j with the best RGA value.
 * The greedy algorithm:
 *   1. Compute score for each (i,j): lower is better
 *      score = |λ_ij - 1| but penalize negative: +1000 if λ < 0
 *   2. For each output, pick the input with best score
 *   3. If input already taken, use second-best, etc.
 *
 * For n ≤ 4, this greedy approach finds the optimal pairing in most
 * practical cases. For larger n, an exhaustive search (n! combinations)
 * is warranted but computationally expensive.
 *
 * Complexity: O(n²) for greedy, O(n!) for exhaustive
 * ========================================================================= */

bool rga_find_best_pairing(pairing_config_t *pairing,
                           const rga_matrix_t *rga,
                           const gain_matrix_t *K) {
    if (!pairing || !rga || !K) return false;
    int n = rga->n;
    if (n < 1) return false;

    pairing->n = n;

    /* Track which inputs have been assigned */
    bool input_used[MIMO_MAX_SIZE] = {false};

    for (int out = 0; out < n; out++) {
        double best_score = 1e100;
        int best_input = -1;

        for (int in = 0; in < n; in++) {
            if (input_used[in]) continue;

            double lam = rga->lambda[out][in];
            /* Score: distance from 1.0, with heavy penalty for negative */
            double score;
            if (lam < 0.0) {
                score = 1e6 + fabs(lam);  /* Never pair on negative RGA */
            } else {
                score = fabs(lam - 1.0);
                /* Penalize large RGA values */
                if (fabs(lam) > 5.0) score += 10.0;
            }

            if (score < best_score) {
                best_score = score;
                best_input = in;
            }
        }

        if (best_input < 0) return false;  /* No feasible input found */

        pairing->pair[out]    = best_input;
        pairing->quality[out] = rga_evaluate_pair(rga->lambda[out][best_input]);
        input_used[best_input] = true;
    }

    /* Compute Niederlinski Index for this pairing */
    pairing->niederlinski_index = rga_niederlinski_index(K, pairing);
    pairing->is_stable = (pairing->niederlinski_index > 0.0);

    return true;
}

/* =========================================================================
 * L4 — Niederlinski Index Computation
 *
 * Niederlinski Theorem (Niederlinski 1971, Automatica 7(6):691-701):
 *
 *   For a MIMO system with integral action in each loop, a necessary
 *   condition for closed-loop stability is:
 *     NI = det(K) / ∏_{i=1}^{n} k_{ii}  >  0
 *
 * where k_{ii} are the diagonal elements of K after reordering to
 * match the selected input-output pairing.
 *
 * Interpretation:
 *   NI > 0: Necessary condition satisfied (but not sufficient!)
 *   NI < 0: System will be unstable for any tuning, regardless of
 *           controller parameters.
 *
 * The theorem assumes:
 *   1. All loops have integral action
 *   2. The system is open-loop stable
 *   3. All individual loops are stable when all others are open
 *
 * This is one of the most important results in multi-loop control
 * because it provides a simple, verifiable condition that can
 * immediately rule out certain pairings.
 *
 * For 2×2 systems, NI > 0 is both necessary AND sufficient.
 * ========================================================================= */

double rga_niederlinski_index(const gain_matrix_t *K, const pairing_config_t *pairing) {
    if (!K || !pairing) return 0.0;
    int n = K->n_inputs;
    if (n < 1 || n != K->n_outputs) return 0.0;

    /* Compute det(K) from the original gain matrix */
    double *K_flat = (double *)malloc((size_t)(n * n) * sizeof(double));
    if (!K_flat) return 0.0;

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            K_flat[i * n + j] = K->K[i][j];

    double det = internal_matrix_determinant(K_flat, n);
    free(K_flat);

    /* Product of diagonal elements from the paired configuration:
     * For each output i paired with input pair[i], the diagonal
     * element is K[i][pair[i]] */
    double diag_prod = 1.0;
    for (int i = 0; i < n; i++) {
        int pi = pairing->pair[i];
        if (pi < 0 || pi >= n) return 0.0;
        diag_prod *= K->K[i][pi];
    }

    /* Niederlinski Index: NI = det(K) / ∏ k_{i,pair[i]} */
    if (fabs(diag_prod) < 1e-15) return 0.0;
    return det / diag_prod;
}

/* =========================================================================
 * L5 — RGA Condition Number
 *
 * κ_Λ = max |λ_ij| / min_{|λ_ij| > 0} |λ_ij|
 *
 * Interpretation:
 *   κ_Λ < 10:  Mild interaction, simple pairing works
 *   10 ≤ κ_Λ < 100: Moderate interaction, RGA pairing needed
 *   κ_Λ ≥ 100: Severe interaction, decoupling required
 *
 * Reference: Skogestad & Postlethwaite, §3.4.5
 * ========================================================================= */

double rga_condition_number(const rga_matrix_t *rga) {
    if (!rga) return 1.0;
    int n = rga->n;

    double max_abs = 0.0;
    double min_abs = 1e100;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double abs_val = fabs(rga->lambda[i][j]);
            if (abs_val > max_abs) max_abs = abs_val;
            if (abs_val > 1e-15 && abs_val < min_abs) min_abs = abs_val;
        }
    }

    if (min_abs < 1e-15) return 1e6;  /* Effectively infinite */
    return max_abs / min_abs;
}

/* =========================================================================
 * L5 — Frequency-Dependent RGA (Dynamic RGA)
 *
 * DRGA(ω) evaluates how interaction changes with frequency. This is
 * important because processes may be weakly interacting at steady state
 * but strongly interacting at intermediate frequencies.
 *
 * At each frequency ω_k, we compute the frequency response magnitude
 * |G_ij(jω_k)| and use it to approximate the RGA.
 *
 * Simplified approach: use the magnitude ratio as a proxy for the
 * RGA at each frequency.
 *
 * Reference: Witcher, M.F. & McAvoy, T.J. (1977), AIChE J.
 * ========================================================================= */

bool rga_frequency_dependent(rga_matrix_t *rga, const gain_matrix_t *G,
                             const double *freq, int n_freq,
                             double ria[MIMO_MAX_SIZE][MIMO_MAX_SIZE][16]) {
    if (!rga || !G || !freq || n_freq < 1) return false;
    int n = G->n_inputs;
    if (n != G->n_outputs) return false;
    if (n_freq > 16) n_freq = 16;  /* Limit frequency points */

    /* For each frequency, compute row-normalized interaction array */
    /* Since we only have DC gains, we estimate interaction strength
     * as proportional to the off-diagonal/diagonal gain ratio.
     * This is simplified; full DRGA requires complete transfer functions. */

    for (int f = 0; f < n_freq; f++) {
        double omega = freq[f];
        for (int i = 0; i < n; i++) {
            double row_sum = 0.0;
            /* Compute row-wise interaction */
            for (int j = 0; j < n; j++) {
                ria[f][i][j] = fabs(G->K[i][j]);
                row_sum += fabs(G->K[i][j]);
            }
            /* Normalize */
            if (row_sum > 1e-15) {
                for (int j = 0; j < n; j++) {
                    ria[f][i][j] /= row_sum;
                }
            }
        }
        (void)omega;  /* Frequency dependence requires full TF model */
    }

    return true;
}

/* =========================================================================
 * L5 — Reorder Gain Matrix per Pairing
 * ========================================================================= */

void rga_reorder_gain_matrix(gain_matrix_t *K_paired,
                             const gain_matrix_t *K_original,
                             const pairing_config_t *pairing) {
    if (!K_paired || !K_original || !pairing) return;
    int n = K_original->n_inputs;

    K_paired->n_inputs  = n;
    K_paired->n_outputs = n;

    for (int i = 0; i < n; i++) {
        int pi = pairing->pair[i];
        for (int j = 0; j < n; j++) {
            K_paired->K[i][j] = K_original->K[i][pi];
        }
    }
}

/* =========================================================================
 * L4 — RGA Consistency Check
 *
 * A fundamental property of the RGA (proven by Bristol, 1966):
 *   Σ_i λ_ij = 1  (column sum)
 *   Σ_j λ_ij = 1  (row sum)
 *
 * These properties hold exactly in infinite-precision arithmetic.
 * Deviations from 1.0 indicate numerical problems in the matrix
 * inversion or errors in the gain matrix.
 *
 * The RGA consistency is also a useful diagnostic:
 *   - If row/column sums deviate significantly from 1.0, the matrix
 *     inversion may be numerically unstable.
 *   - This is often caused by an ill-conditioned gain matrix.
 * ========================================================================= */

bool rga_check_consistency(const rga_matrix_t *rga, double tol) {
    if (!rga) return false;
    int n = rga->n;

    for (int i = 0; i < n; i++) {
        double row_sum = 0.0;
        double col_sum = 0.0;
        for (int j = 0; j < n; j++) {
            row_sum += rga->lambda[i][j];
            col_sum += rga->lambda[j][i];
        }
        if (fabs(row_sum - 1.0) > tol) return false;
        if (fabs(col_sum - 1.0) > tol) return false;
    }
    return true;
}

/* =========================================================================
 * L5 — Analytical RGA for 2×2 Systems
 *
 * For a 2×2 gain matrix K = [[k11, k12], [k21, k22]]:
 *
 *   K^{-1} = 1/det(K) * [[k22, -k12], [-k21, k11]]
 *
 *   λ_11 = k11 * k22 / (k11*k22 - k12*k21) = 1 / (1 - κ)
 *   where κ = k12*k21 / (k11*k22) is the interaction quotient
 *
 *   λ_12 = 1 - λ_11
 *   λ_21 = 1 - λ_11
 *   λ_22 = λ_11
 *
 * This analytical formula is exact and fast (O(1)).
 * It reveals that for a 2×2 system:
 *   - If k12 or k21 = 0 → λ_11 = 1 → no interaction
 *   - If k11 or k22 = 0 → λ_11 = 0 → extreme interaction
 *   - If κ → 1 → λ_11 → ∞ → system becomes singular
 *   - If κ > 1 → λ_11 < 0 → pairing is potentially unstable
 *
 * Note: κ > 0 → λ_11 > 1 (positive interaction, manageable)
 *       κ in (0,1) → λ_11 in (1, ∞)
 *       κ < 0 → λ_11 in (0,1)
 * ========================================================================= */

bool rga_compute_2x2(rga_matrix_t *rga, double k11, double k12, double k21, double k22) {
    if (!rga) return false;
    rga->n = 2;

    double prod = k11 * k22;
    double cross = k12 * k21;
    double denom = prod - cross;

    /* Check for singularity */
    if (fabs(denom) < 1e-15) {
        /* Matrix is singular — RGA is undefined, use limiting values */
        rga->lambda[0][0] = 0.5;
        rga->lambda[0][1] = 0.5;
        rga->lambda[1][0] = 0.5;
        rga->lambda[1][1] = 0.5;
        return false;
    }

    double lambda_11 = prod / denom;

    rga->lambda[0][0] = lambda_11;
    rga->lambda[0][1] = 1.0 - lambda_11;
    rga->lambda[1][0] = 1.0 - lambda_11;
    rga->lambda[1][1] = lambda_11;

    return true;
}

/* =========================================================================
 * L5 — Analytical RGA for 3×3 Systems
 *
 * For a 3×3 system, we use the closed-form 3×3 inverse:
 *
 *   K^{-1} = 1/det(K) * adj(K)
 *
 * where adj(K) is the adjugate (transpose of cofactor matrix).
 *
 * The 3×3 determinant:
 *   det = k11*(k22*k33 - k23*k32)
 *       - k12*(k21*k33 - k23*k31)
 *       + k13*(k21*k32 - k22*k31)
 *
 * Each cofactor C_ij = (-1)^{i+j} * det(minor_ij)
 *
 * Complexity: O(1) — all formulas are pre-computed.
 * ========================================================================= */

bool rga_compute_3x3(rga_matrix_t *rga,
                     double k11, double k12, double k13,
                     double k21, double k22, double k23,
                     double k31, double k32, double k33) {
    if (!rga) return false;
    rga->n = 3;

    /* Compute cofactors */
    double c11 =  (k22 * k33 - k23 * k32);
    double c12 = -(k21 * k33 - k23 * k31);
    double c13 =  (k21 * k32 - k22 * k31);
    double c21 = -(k12 * k33 - k13 * k32);
    double c22 =  (k11 * k33 - k13 * k31);
    double c23 = -(k11 * k32 - k12 * k31);
    double c31 =  (k12 * k23 - k13 * k22);
    double c32 = -(k11 * k23 - k13 * k21);
    double c33 =  (k11 * k22 - k12 * k21);

    /* Determinant */
    double det = k11 * c11 + k12 * c12 + k13 * c13;

    if (fabs(det) < 1e-15) {
        /* Singular — set to identity */
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                rga->lambda[i][j] = (i == j) ? 1.0 : 0.0;
        return false;
    }

    /* RGA: λ_ij = k_ij * C_ji / det (note transpose of cofactor) */
    rga->lambda[0][0] = k11 * c11 / det;
    rga->lambda[0][1] = k12 * c21 / det;
    rga->lambda[0][2] = k13 * c31 / det;
    rga->lambda[1][0] = k21 * c12 / det;
    rga->lambda[1][1] = k22 * c22 / det;
    rga->lambda[1][2] = k23 * c32 / det;
    rga->lambda[2][0] = k31 * c13 / det;
    rga->lambda[2][1] = k32 * c23 / det;
    rga->lambda[2][2] = k33 * c33 / det;

    return true;
}

/* =========================================================================
 * Print Functions
 * ========================================================================= */

void rga_print(const rga_matrix_t *rga) {
    if (!rga) return;
    int n = rga->n;
    printf("Relative Gain Array (RGA):\n");
    printf("   ");
    for (int j = 0; j < n; j++) printf("     u%-2d   ", j + 1);
    printf("\n");
    for (int i = 0; i < n; i++) {
        printf("y%-2d ", i + 1);
        for (int j = 0; j < n; j++) {
            printf("%10.4f ", rga->lambda[i][j]);
        }
        printf("\n");
    }
}

void rga_print_pairing(const pairing_config_t *pairing) {
    if (!pairing) return;
    printf("Recommended I/O Pairing:\n");
    const char *quality_str[] = {"OPTIMAL", "ACCEPTABLE", "MARGINAL", "INFEASIBLE"};
    for (int i = 0; i < pairing->n; i++) {
        printf("  y%-2d ← u%-2d  [%s]\n",
               i + 1, pairing->pair[i] + 1,
               quality_str[pairing->quality[i]]);
    }
    printf("  Niederlinski Index: %.4f  %s\n",
           pairing->niederlinski_index,
           pairing->is_stable ? "(stable)" : "(UNSTABLE — NI < 0!)");
}
