#ifndef DECOUPLING_CORE_H
#define DECOUPLING_CORE_H

/**
 * @file    decoupling_core.h
 * @brief   Multi-Loop PID Decoupling Core Definitions — L1/L2/L3
 *
 * Defines the fundamental data structures and types for MIMO (Multiple-Input
 * Multiple-Output) PID control systems and their decoupling strategies.
 * Multi-loop decoupling is the engineering discipline of reducing or
 * eliminating cross-coupling interactions between PID control loops that
 * share the same multi-variable process.
 *
 * Knowledge Mapping:
 *   L1 (Definitions):    MIMO system, loop interaction, coupling, decoupling,
 *                         relative gain, pairing, diagonal dominance,
 *                         decoupling matrix, singular values
 *   L2 (Core Concepts):  Decoupling principle, static/dynamic decoupling,
 *                         feedback/feedforward decoupling architecture,
 *                         simplified/ideal decoupling, one-way/two-way
 *   L3 (Structures):     MIMO PID structure, decoupling network topology,
 *                         pre-compensator / post-compensator forms
 *   L4 (Standards):      RGA (Bristol 1966), Niederlinski Theorem,
 *                         Condition Number, Morari Resiliency
 *
 * References:
 *   Bristol, E.H. (1966) "On a New Measure of Interaction for
 *     Multivariable Process Control", IEEE Trans. Auto. Control, AC-11(1):133-4
 *   Niederlinski, A. (1971) "A Heuristic Approach to the Design of
 *     Linear Multivariable Interacting Control Systems", Automatica, 7(6):691-701
 *   Skogestad, S. & Postlethwaite, I. (2005) "Multivariable Feedback Control",
 *     2nd ed., Wiley
 *   Seborg, D.E. et al. (2016) "Process Dynamics and Control", 4th ed., Wiley
 */

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 — MIMO System Size Limits
 * ========================================================================= */

#define MIMO_MAX_INPUTS   8   /** Maximum number of manipulated variables */
#define MIMO_MAX_OUTPUTS  8   /** Maximum number of controlled variables */
#define MIMO_MAX_SIZE     (MIMO_MAX_INPUTS > MIMO_MAX_OUTPUTS ? \
                           MIMO_MAX_INPUTS : MIMO_MAX_OUTPUTS)

/* =========================================================================
 * L1 — Decoupling Configuration Types
 * ========================================================================= */

/** Decoupling architecture type.
 *  The topology of the decoupling network relative to the controller. */
typedef enum {
    DECOUPLING_NONE               = 0,  /** No decoupling — direct MIMO PID */
    DECOUPLING_STATIC             = 1,  /** Steady-state gain inverse (DC) */
    DECOUPLING_SIMPLIFIED_DYNAMIC = 2,  /** Simplified dynamic: diag elements only */
    DECOUPLING_IDEAL_DYNAMIC      = 3,  /** Full ideal dynamic decoupling */
    DECOUPLING_INVERTED_DYNAMIC   = 4,  /** Inverted decoupling (Wade 1997) */
    DECOUPLING_SVD_BASED          = 5,  /** SVD-based decoupling */
    DECOUPLING_PARTIAL_ONE_WAY    = 6,  /** One-way / triangular decoupling */
    DECOUPLING_IMC_BASED          = 7   /** Internal Model Control framework */
} decoupling_type_t;

/** Decoupling network placement in the control architecture. */
typedef enum {
    DECOUPLER_PRE_CONTROLLER    = 0,  /** Pre-compensator: before process */
    DECOUPLER_POST_CONTROLLER   = 1,  /** Post-compensator: after controller */
    DECOUPLER_FEEDFORWARD       = 2,  /** Feedforward decoupling */
    DECOUPLER_FEEDBACK          = 3   /** Feedback decoupling */
} decoupler_placement_t;

/** Input-Output pairing status for a specific loop. */
typedef enum {
    PAIRING_OPTIMAL     = 0, /** RGA element closest to 1.0, recommended */
    PAIRING_ACCEPTABLE  = 1, /** RGA element positive, within bounds */
    PAIRING_MARGINAL    = 2, /** RGA element negative or far from 1.0 */
    PAIRING_INFEASIBLE  = 3  /** Pairing would cause instability */
} pairing_quality_t;

/* =========================================================================
 * L1 — Transfer Function Representation
 * ========================================================================= */

/** First-Order Plus Dead Time (FOPDT) model per SISO channel.
 *  G(s) = K * exp(-θ*s) / (τ*s + 1)
 *  where K = gain, θ = dead time, τ = time constant.
 *  This is the workhorse model in process control (Seborg §6). */
typedef struct {
    double gain;        /** Steady-state gain K */
    double time_const;  /** Time constant τ (seconds), must be > 0 */
    double deadtime;    /** Dead time θ (seconds), must be >= 0 */
} fopdt_model_t;

/** Second-Order Plus Dead Time (SOPDT) model.
 *  G(s) = K * exp(-θ*s) / (τ1*s + 1)(τ2*s + 1)
 *  Or with damping: K * exp(-θ*s) / (τ^2*s^2 + 2ζτ*s + 1) */
typedef struct {
    double gain;        /** Steady-state gain K */
    double tau1;        /** First time constant (seconds) */
    double tau2;        /** Second time constant (seconds) */
    double damping;     /** Damping ratio ζ (0 = critically damped if tau1=tau2) */
    double deadtime;    /** Dead time θ (seconds) */
} sopdt_model_t;

/** Full MIMO transfer function model.
 *  G(s) is an n_out × n_in matrix where each element G[i][j] is a
 *  FOPDT or SOPDT model representing the transfer from input j to output i. */
typedef struct {
    int    n_inputs;    /** Number of manipulated variables (columns) */
    int    n_outputs;   /** Number of controlled variables (rows) */
    fopdt_model_t g_fopdt[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS];
                        /** First-order models for each channel */
    bool   is_sopdt[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS];
                        /** True if this channel uses SOPDT model */
    sopdt_model_t g_sopdt[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS];
                        /** Second-order models (only valid if is_sopdt[i][j]) */
} mimo_tf_model_t;

/* =========================================================================
 * L1 — Steady-State Gain Matrix
 *
 * The steady-state gain matrix K is the foundation of interaction analysis.
 * K[i][j] = Δy_i / Δu_j at steady state.
 * ========================================================================= */

typedef struct {
    int    n_inputs;    /** Number of inputs (columns) */
    int    n_outputs;   /** Number of outputs (rows) */
    double K[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS];
                        /** Steady-state gain matrix */
} gain_matrix_t;

/* =========================================================================
 * L1 — Relative Gain Array (RGA)
 *
 * RGA matrix Λ = K .* (K^{-1})^T  (Hadamard product)
 * where K is the steady-state gain matrix.
 * λ_ij measures the interaction between input j and output i.
 * ========================================================================= */

typedef struct {
    int    n;           /** Square dimension (n_inputs = n_outputs for RGA) */
    double lambda[MIMO_MAX_SIZE][MIMO_MAX_SIZE];
                        /** RGA elements λ_ij */
} rga_matrix_t;

/* =========================================================================
 * L1 — Input-Output Pairing
 *
 * A pairing is a bijection from outputs to inputs: for each output i,
 * pair[i] gives the input j that it should control.
 * ========================================================================= */

typedef struct {
    int    n;                              /** Number of loops */
    int    pair[MIMO_MAX_SIZE];             /** pair[i] = input index for output i */
    pairing_quality_t quality[MIMO_MAX_SIZE]; /** Quality of each pairing */
    double niederlinski_index;             /** NI = det(K)/∏ k_ii for this pairing */
    bool   is_stable;                      /** True if NI > 0 */
} pairing_config_t;

/* =========================================================================
 * L1 — Decoupling Matrix
 *
 * The decoupling matrix D is applied as a pre- or post-compensator:
 *   Static:  D = K^{-1} (steady-state inverse)
 *   Dynamic: D(s) provides frequency-dependent cancellation of off-diagonals
 *
 * For a 2×2 system:
 *   D_static = [ 1        -k12/k11  ]
 *              [ -k21/k22  1         ]
 *   (simplified) or full matrix inverse.
 * ========================================================================= */

typedef struct {
    int    n_inputs;
    int    n_outputs;
    decoupling_type_t type;
    decoupler_placement_t placement;
    double D[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS]; /** Static decoupling matrix */
    /** Dynamic decoupling: each D[i][j] can have its own FOPDT model */
    fopdt_model_t D_dynamic[MIMO_MAX_OUTPUTS][MIMO_MAX_INPUTS];
    bool   is_dynamic; /** True if dynamic decoupling is active */
} decoupling_matrix_t;

/* =========================================================================
 * L1 — MIMO Loop Configuration
 * ========================================================================= */

/** Individual PID loop within the MIMO structure. */
typedef struct {
    int    output_index;     /** Which output this loop controls */
    int    input_index;      /** Which input this loop manipulates */
    double kp;               /** Proportional gain */
    double ti;               /** Integral time (seconds), 0 = no integral */
    double td;               /** Derivative time (seconds), 0 = no derivative */
    double setpoint;         /** Current setpoint */
    double beta;             /** Setpoint weighting factor (0-1), Astrom §3.4 */
    double gamma;            /** Derivative setpoint weight (0-1) */
    double n_filter;         /** Derivative filter coefficient N (typically 5-10) */
    bool   anti_windup;      /** Enable anti-windup (back-calculation) */
    double tracking_time;    /** Back-calculation tracking time Tt */
    double output_min;       /** Output lower limit */
    double output_max;       /** Output upper limit */
    double rate_limit;       /** Output rate-of-change limit (>0 = enabled) */

    /* Internal state (discrete-time PID) */
    double integral;         /** Accumulated integral term */
    double prev_error;       /** Error at previous sample */
    double prev_filtered_d;  /** Filtered derivative at previous sample */
    double prev_output;      /** Previous control output */
} mimo_pid_loop_t;

/** Full MIMO PID Controller with Decoupling. */
typedef struct {
    int    n_loops;          /** Number of active control loops */
    mimo_pid_loop_t loops[MIMO_MAX_SIZE]; /** Individual PID loops */
    decoupling_matrix_t decoupler;        /** Decoupling network */
    gain_matrix_t       plant_gain;       /** Plant steady-state gain */
    rga_matrix_t        rga;              /** Computed RGA */
    pairing_config_t    pairing;          /** Current I/O pairing */
    double sample_time;  /** Controller sample time (seconds) */
    double condition_number;              /** Condition number γ(G) */
    double morari_index;                  /** Morari Resiliency Index */
    bool   is_decoupled;                  /** True if decoupling is active */
    bool   is_paired;                     /** True if I/O pairing is configured */
} mimo_pid_controller_t;

/* =========================================================================
 * L1 — Interaction Metrics
 * ========================================================================= */

/** Comprehensive interaction analysis results. */
typedef struct {
    double rga_condition_number;       /** cond(Λ) = max|λ|/min|λ| */
    double niederlinski_index;         /** NI for current pairing */
    double morari_resiliency_index;    /** MRI = min σ(G) */
    double condition_number;           /** γ = σ_max / σ_min */
    double diagonal_dominance_ratio;   /** Row-wise diagonal dominance */
    double input_sensitivity_max;      /** Max sensitivity to input uncertainty */
    int    negative_rga_count;         /** Count of RGA elements < 0 */
    bool   is_structurally_stable;     /** Passes NI > 0 test */
    bool   is_numerically_stable;      /** Passes condition number test */
    bool   is_pairing_valid;           /** All pairs have quality ACCEPTABLE+ */
} interaction_metrics_t;

/* =========================================================================
 * L1 — Decoupling Performance Record
 *
 * For evaluating how well decoupling is working on a running system.
 * ========================================================================= */

typedef struct {
    double interaction_index_before;  /** Before decoupling: σ_offdiag/σ_diag */
    double interaction_index_after;   /** After decoupling */
    double decoupling_efficiency;     /** Percentage reduction in interaction */
    double loop1_performance;         /** IAE or ISE for loop 1 */
    double loop2_performance;         /** IAE or ISE for loop 2 */
    double loop3_performance;         /** IAE or ISE for loop 3 (if 3+ loops) */
    double loop4_performance;         /** IAE or ISE for loop 4 (if 4+ loops) */
} decoupling_performance_t;

/* =========================================================================
 * L1 — Wood-Berry Distillation Column (Canonical Benchmark)
 *
 * The Wood-Berry column (Wood & Berry, 1973) is the classic 2×2 MIMO
 * benchmark. It models a methanol-water distillation column:
 *
 *   y1 = overhead methanol composition
 *   y2 = bottoms methanol composition
 *   u1 = reflux flow rate
 *   u2 = reboiler steam flow
 *
 *   G(s) = [ 12.8 e^{-s}/(16.7s+1),   -18.9 e^{-3s}/(21.0s+1)  ]
 *          [  6.6 e^{-7s}/(10.9s+1),  -19.4 e^{-3s}/(14.4s+1)  ]
 *
 * RGA = [2.01, -1.01; -1.01, 2.01] → pair y1-u1, y2-u2 (λ_11 = 2.01)
 * NI = 0.50 → stable with recommended pairing.
 * ========================================================================= */

/** Pre-built Wood-Berry column model constants.
 *  These are defined per original Wood & Berry (1973) paper. */
typedef struct {
    fopdt_model_t g11;   /** Reflux → Overhead composition */
    fopdt_model_t g12;   /** Steam  → Overhead composition */
    fopdt_model_t g21;   /** Reflux → Bottoms composition */
    fopdt_model_t g22;   /** Steam  → Bottoms composition */
} wood_berry_model_t;

/* =========================================================================
 * L1 — Chemical Reactor with Jacket Temperature Control
 *
 * A 2×2 system where:
 *   y1 = reactor temperature
 *   y2 = jacket temperature
 *   u1 = feed flow rate
 *   u2 = coolant flow rate
 * ========================================================================= */

typedef struct {
    fopdt_model_t g11;   /** Feed → Reactor temperature */
    fopdt_model_t g12;   /** Coolant → Reactor temperature */
    fopdt_model_t g21;   /** Feed → Jacket temperature */
    fopdt_model_t g22;   /** Coolant → Jacket temperature */
} reactor_2x2_model_t;

/* =========================================================================
 * L1 — HVAC Multi-Zone Temperature Control Model (3×3)
 *
 * A 3×3 system with three zones sharing a common AHU:
 *   y1 = Zone 1 temperature, y2 = Zone 2 temperature, y3 = Zone 3 temperature
 *   u1 = AHU supply air temperature setpoint
 *   u2 = Zone 1 VAV damper position
 *   u3 = Zone 2 VAV damper position
 * ========================================================================= */

typedef struct {
    double gain[3][3];         /** 3×3 steady-state gain matrix */
    double time_const[3][3];   /** 3×3 time constants */
    double deadtime[3][3];     /** 3×3 dead times */
} hvac_3x3_model_t;

/* =========================================================================
 * L4 — Singular Value Decomposition (SVD) for Decoupling
 *
 * SVD: K = U Σ V^T
 * where Σ = diag(σ₁, ..., σ_n), σ₁ ≥ σ₂ ≥ ... ≥ σ_n ≥ 0
 * U, V are orthogonal matrices.
 *
 * For decoupling, we use the condition number γ = σ_max/σ_min and
 * the SVD to construct robust decoupling transformations.
 * ========================================================================= */

typedef struct {
    int    n;                             /** Matrix dimension */
    double sigma[MIMO_MAX_SIZE];          /** Singular values σ_i */
    double U[MIMO_MAX_SIZE][MIMO_MAX_SIZE];    /** Left singular vectors */
    double V[MIMO_MAX_SIZE][MIMO_MAX_SIZE];    /** Right singular vectors */
    double condition_number;              /** γ = σ_max / σ_min */
    double effective_rank;                /** Rank based on σ_i/σ_max > tol */
} svd_result_t;

/* =========================================================================
 * L5 — BLT (Biggest Log-Modulus Tuning) Method
 *
 * The BLT method (Luyben 1986) provides a unified tuning approach for
 * multi-loop PI controllers. It uses a single detuning factor F to
 * adjust all loops simultaneously.
 *
 * For each loop i:
 *   Kc_i = Kc_i_zn / F    (Ziegler-Nichols ultimate gain ÷ F)
 *   Ti_i  = F * Ti_i_zn   (Ziegler-Nichols ultimate period × F)
 *
 * F is chosen such that the multi-variable closed-loop log modulus
 * L_cm = 20*log₁₀|W/(1+W)| achieves a specified value (typically 2N dB
 * for N loops).
 * ========================================================================= */

typedef struct {
    int    n_loops;                /** Number of loops */
    double detuning_factor;        /** BLT detuning factor F */
    double ultimate_gain[MIMO_MAX_SIZE];    /** K_u for each loop (ZN) */
    double ultimate_period[MIMO_MAX_SIZE];  /** P_u for each loop (ZN) */
    double final_kc[MIMO_MAX_SIZE];         /** Detuned controller gains */
    double final_ti[MIMO_MAX_SIZE];         /** Detuned integral times */
    double closed_loop_log_modulus;         /** L_cm = 20*log10|W/(1+W)| */
    bool   is_converged;                    /** True if L_cm meets spec */
} blt_tuning_result_t;

/* =========================================================================
 * L5 — Sequential Loop Closing
 *
 * Design loops one at a time. When loop 1 is closed, its effect on
 * the remaining open loops is incorporated via the effective transfer
 * function. This is an alternative to full MIMO design.
 * ========================================================================= */

typedef struct {
    int      n_loops;              /** Total number of loops to close */
    int      current_loop;         /** Which loop is being designed (0-based) */
    double   effective_gain;       /** Effective gain for current loop */
    bool     loop_closed[MIMO_MAX_SIZE]; /** Which loops are already closed */
    double   kc[MIMO_MAX_SIZE];    /** Controller gains designed so far */
    double   ti[MIMO_MAX_SIZE];    /** Integral times designed so far */
} sequential_loop_state_t;

/* =========================================================================
 * API Function Declarations — L1 Initialization
 * ========================================================================= */

/**
 * Initialize a FOPDT model with given parameters.
 * @param m       Pointer to model to initialize
 * @param gain    Steady-state gain K
 * @param tau     Time constant τ (must be > 0)
 * @param theta   Dead time θ (must be ≥ 0)
 * Complexity: O(1)
 */
void fopdt_init(fopdt_model_t *m, double gain, double tau, double theta);

/**
 * Initialize a SOPDT model.
 * Complexity: O(1)
 */
void sopdt_init(sopdt_model_t *m, double gain, double tau1, double tau2,
                double damping, double deadtime);

/**
 * Initialize a MIMO transfer function model.
 * Complexity: O(n_inputs × n_outputs)
 */
void mimo_tf_init(mimo_tf_model_t *m, int n_inputs, int n_outputs);

/**
 * Set a specific FOPDT element in the MIMO model.
 * Complexity: O(1)
 */
void mimo_tf_set_fopdt(mimo_tf_model_t *m, int row, int col,
                       double gain, double tau, double theta);

/**
 * Set a specific SOPDT element in the MIMO model.
 * Complexity: O(1)
 */
void mimo_tf_set_sopdt(mimo_tf_model_t *m, int row, int col,
                       double gain, double tau1, double tau2,
                       double damping, double deadtime);

/**
 * Initialize a steady-state gain matrix to zero.
 * Complexity: O(n_inputs × n_outputs)
 */
void gain_matrix_init(gain_matrix_t *gm, int n_outputs, int n_inputs);

/**
 * Set an element of the gain matrix.
 * Complexity: O(1)
 */
void gain_matrix_set(gain_matrix_t *gm, int row, int col, double val);

/**
 * Extract steady-state gain matrix from a MIMO TF model.
 * Complexity: O(n_outputs × n_inputs)
 */
void gain_matrix_from_mimo_tf(gain_matrix_t *gm, const mimo_tf_model_t *mimo);

/**
 * Initialize a decoupling matrix.
 * Complexity: O(n_outputs × n_inputs)
 */
void decoupling_matrix_init(decoupling_matrix_t *dm, int n_outputs, int n_inputs,
                            decoupling_type_t type, decoupler_placement_t placement);

/**
 * Initialize a MIMO PID controller.
 * Complexity: O(n_loops)
 */
void mimo_pid_init(mimo_pid_controller_t *mpc, int n_loops, double sample_time);

/**
 * Configure an individual PID loop within the MIMO controller.
 * Complexity: O(1)
 */
void mimo_pid_config_loop(mimo_pid_controller_t *mpc, int loop_index,
                          int output_index, int input_index,
                          double kp, double ti, double td,
                          double output_min, double output_max);

/**
 * Initialize the Wood-Berry column model with standard parameters.
 * Complexity: O(1)
 * Reference: Wood & Berry, Chemical Engineering Science, 1973
 */
void wood_berry_init(wood_berry_model_t *wb);

/**
 * Initialize the chemical reactor 2×2 model.
 * Complexity: O(1)
 */
void reactor_2x2_init(reactor_2x2_model_t *r);

/**
 * Initialize an interaction metrics structure to zero.
 * Complexity: O(1)
 */
void interaction_metrics_init(interaction_metrics_t *im);

#ifdef __cplusplus
}
#endif

#endif /* DECOUPLING_CORE_H */
