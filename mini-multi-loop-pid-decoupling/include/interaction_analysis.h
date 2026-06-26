#ifndef INTERACTION_ANALYSIS_H
#define INTERACTION_ANALYSIS_H

/**
 * @file    interaction_analysis.h
 * @brief   MIMO Interaction Analysis and Stability — L4/L5/L6
 *
 * Provides comprehensive tools for analyzing loop interactions in
 * MIMO systems and assessing closed-loop stability of multi-loop
 * controllers.
 *
 * Knowledge Mapping:
 *   L4 (Laws):      Niederlinski Stability Theorem, RGA pairing rules,
 *                    Generalized Nyquist Criterion, Small Gain Theorem
 *   L5 (Algorithms): Interaction quantification, condition number
 *                    analysis, stability margin computation
 *   L6 (Problems):   Stability assessment for Wood-Berry, reactor,
 *                    and HVAC canonical problems
 *
 * Key Theorems:
 *
 *   Niederlinski Theorem (1971):
 *     For a MIMO system with integral action in each loop, if the
 *     Niederlinski Index NI = det(K)/∏ k_ii < 0, then the closed-loop
 *     system is unstable regardless of controller tuning.
 *     (Necessary condition — not sufficient: NI > 0 does NOT guarantee stability.)
 *
 *   RGA Stability Rule (Grosdidier et al., 1985):
 *     If any RGA element λ_ij < 0 for a paired configuration,
 *     the multi-loop system is either (a) unstable, or (b) will
 *     become unstable if any loop fails.
 *
 *   Small Gain Theorem:
 *     If all individual loops are stable and the interaction
 *     measure μ < 1, then the MIMO system is stable.
 *
 * References:
 *   Niederlinski, A. (1971) Automatica, 7(6):691-701
 *   Grosdidier, P. et al. (1985) AIChE J., 31(8):1347-1353
 *   Skogestad, S. & Morari, M. (1987) IEC Research, 26(9):2029-2035
 */

#include "decoupling_core.h"
#include "relative_gain_array.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Interaction Quantification — L5
 * ========================================================================= */

/**
 * Compute the Relative Interaction Array (RIA) — a frequency-domain
 * extension of RGA that quantifies dynamic interaction.
 *
 * For a given frequency ω, the RIA element (i,j) is:
 *   RIA_ij(ω) = |G_ij(jω)| / Σ_{k≠i} |G_kj(jω)|
 *
 * This measures how much output i is affected by input j relative
 * to all other inputs' effect on output j at frequency ω.
 *
 * Complexity: O(n_freq × n²)
 * @param ria  Output: RIA[freq][i][j], caller allocates
 */
void interaction_ria_compute(const gain_matrix_t *K,
                             const double *frequencies, int n_freq,
                             double *ria_flat);

/**
 * Compute the Generalized Diagonal Dominance measure (Rosenbrock, 1974).
 *
 * For each row i:
 *   GDD_i(ω) = |G_ii(jω)| / Σ_{j≠i} |G_ij(jω)|
 *
 * The system is diagonally dominant if GDD_i(ω) > 1 for all i, ω.
 * Diagonal dominance guarantees stability under certain conditions
 * (Rosenbrock's Direct Nyquist Array method).
 *
 * Complexity: O(n_freq × n²)
 * @param gdd  Output: GDD[freq][i], caller allocates
 */
void interaction_diagonal_dominance(const double *G_freq_flat,
                                    int n, int n_freq, double *gdd);

/**
 * Compute the dynamic RGA (DRGA) at a given frequency.
 * DRGA(ω) = G(jω) .* (G(jω)^{-1})^T
 *
 * Unlike static RGA, DRGA shows how interaction changes with frequency.
 * This is important because interactions often peak at certain
 * frequencies (e.g., near resonances).
 *
 * Complexity: O(n³) per frequency
 * Reference: Witcher & McAvoy (1977), AIChE J.
 */
bool interaction_dynamic_rga(const gain_matrix_t *K_dc,
                             const mimo_tf_model_t *mimo,
                             double frequency_rad_per_s,
                             rga_matrix_t *drga);

/* =========================================================================
 * Stability Analysis — L4
 * ========================================================================= */

/**
 * Comprehensive multiple-loop stability check using:
 *   1. Niederlinski Index (NI > 0 check)
 *   2. RGA pairing analysis (no negative RGA pairs)
 *   3. Condition number analysis (not too ill-conditioned)
 *
 * Complexity: O(n³)
 * @param metrics    Output interaction metrics
 * @param K          Steady-state gain matrix
 * @param pairing    Input-output pairing configuration
 * @return           true if all stability checks pass
 */
bool interaction_check_stability(interaction_metrics_t *metrics,
                                 const gain_matrix_t *K,
                                 const pairing_config_t *pairing);

/**
 * Compute the block relative gain (BRG) for analyzing interactions
 * between groups of loops. BRG partitions the system into two blocks:
 *   Λ_block = [Λ_11, Λ_12; Λ_21, Λ_22]
 *
 * The BRG measures interaction between block 1 and block 2:
 *   BRG = Λ_11 (the block of the RGA)
 *
 * This is useful for designing cascade/decentralized control where
 * some loops are tightly coupled and others are not.
 *
 * Complexity: O(n³)
 * Reference: Manousiouthakis, V. et al. (1986) AIChE J., 32(5):825-841
 */
bool interaction_block_relative_gain(const gain_matrix_t *K,
                                     int block1_size,
                                     rga_matrix_t *block_rga);

/**
 * Compute the stability margin for each loop under decentralized PI
 * control using the μ-interaction measure (Skogestad & Morari, 1987).
 *
 * If μ < 1 for all frequencies, decentralized control is stable if
 * each loop is stable individually.
 *
 * Complexity: O(n_freq × n³)
 * @param mu         Output: μ measure at each frequency
 * @param single_gain Diagonal gains (individual loop gains)
 */
void interaction_mu_measure(const gain_matrix_t *K,
                            const double *single_gain,
                            const double *frequencies, int n_freq,
                            double *mu);

/**
 * Compute the robustness margin: the minimum singular value of the
 * return difference I + GK at each frequency. Small margins indicate
 * poor robustness.
 *
 * Complexity: O(n_freq × n³)
 */
void interaction_robustness_margin(const gain_matrix_t *K,
                                   const double *single_gain,
                                   const double *frequencies, int n_freq,
                                   double *margin);

/* =========================================================================
 * Pairing Validation — L4
 * ========================================================================= */

/**
 * Validate an input-output pairing using multiple criteria:
 *   1. RGA values for paired elements are positive and near 1
 *   2. Niederlinski Index > 0
 *   3. Condition number of paired system is acceptable
 *   4. No zero or near-zero diagonal elements
 *
 * Complexity: O(n³)
 * @param pairing     Pairing to validate
 * @param K           Original gain matrix
 * @param rga         Computed RGA
 * @return            Score: 0 (invalid) to 100 (perfect pairing)
 */
double interaction_validate_pairing(const pairing_config_t *pairing,
                                    const gain_matrix_t *K,
                                    const rga_matrix_t *rga);

/**
 * Evaluate all possible pairings for an n×n system and return the
 * one with the highest validation score.
 *
 * For n ≤ 4, exhaustive search is performed (n! combinations).
 * For n > 4, a heuristic search is used.
 *
 * Complexity: O(n! × n³) exhaustive; O(n²) heuristic
 * @return  Number of pairings evaluated
 */
int interaction_optimal_pairing(const gain_matrix_t *K,
                                pairing_config_t *best_pairing);

/**
 * Compute the partial relative gain (PRG) — the RGA when some loops
 * are closed and others are open. This helps understand the effect
 * of sequential loop closing.
 *
 * If loop k is closed perfectly (perfect control), the effective gain
 * between input j and output i (i ≠ k) becomes:
 *   g_ij_eff = g_ij - g_ik * g_kj / g_kk
 *
 * Complexity: O(n³)
 */
void interaction_partial_rga(const gain_matrix_t *K,
                             const bool *loop_closed, int n_closed,
                             rga_matrix_t *prga);

/**
 * Compute the energy cost of decoupling — the increase in control
 * effort required by the decoupling network.
 *
 * Energy cost = ||D||_F / n  where ||·||_F is Frobenius norm.
 * A value >> 1 indicates the decoupler requires large control moves.
 *
 * Complexity: O(n²)
 */
double interaction_decoupling_energy_cost(const decoupling_matrix_t *D);

/**
 * Compute the sensitivity of the RGA to uncertainties in the gain
 * matrix. This is measured by the gradient of each λ_ij with respect
 * to each k_pq:
 *
 *   ∂λ_ij/∂k_pq = λ_ij * (δ_ip * δ_jq - λ_iq * δ_jp) / k_pq
 *
 * Large sensitivities indicate that small modeling errors can
 * significantly change the RGA and thus the pairing recommendation.
 *
 * Complexity: O(n⁴)
 * @param sensitivity Output: max sensitivity (scalar)
 */
double interaction_rga_sensitivity(const gain_matrix_t *K,
                                   const rga_matrix_t *rga);

/**
 * Print a comprehensive interaction analysis report.
 * Complexity: O(n²)
 */
void interaction_print_report(const interaction_metrics_t *metrics,
                              const gain_matrix_t *K,
                              const rga_matrix_t *rga);

#ifdef __cplusplus
}
#endif

#endif /* INTERACTION_ANALYSIS_H */
