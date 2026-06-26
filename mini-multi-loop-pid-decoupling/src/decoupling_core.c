/**
 * @file    decoupling_core.c
 * @brief   Multi-Loop PID Decoupling Core Implementation — L1/L2/L3
 *
 * Implements foundational operations for MIMO PID decoupling:
 * initialization of data structures, model setup, and core
 * transformations.
 *
 * Knowledge Coverage:
 *   L1: fopdt_init, sopdt_init, mimo_tf_init, gain_matrix_init,
 *       decoupling_matrix_init, mimo_pid_init, wood_berry_init,
 *       reactor_2x2_init — foundational data structures
 *   L2: mim_tf_set_fopdt, gain_matrix_from_mimo_tf — model
 *       construction from first principles
 *   L3: decoupling_matrix_init with placement — engineering
 *       structural choices
 *   L4: wood_berry_init contains the canonical Wood-Berry parameters
 *
 * References:
 *   Wood, R.K. & Berry, M.W. (1973) "Terminal Composition Control of
 *     a Binary Distillation Column", Chem. Eng. Sci., 28:1707-1717
 *   Seborg, D.E. et al. (2016) "Process Dynamics and Control", 4th ed.
 *   Åström & Hägglund (1995) "PID Controllers"
 */

#include "decoupling_core.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* =========================================================================
 * L1 — FOPDT Model Initialization
 *
 * FOPDT (First-Order Plus Dead Time) is the most common process model:
 *   G(s) = K * e^{-θ*s} / (τ*s + 1)
 *
 * This model captures the three essential process characteristics:
 *   - K (gain): steady-state effect magnitude
 *   - τ (time constant): system speed / inertia
 *   - θ (dead time): transport delay
 *
 * The time-domain step response (for t ≥ θ):
 *   y(t) = K * (1 - exp(-(t-θ)/τ))
 *
 * Bounded-input bounded-output stability requires τ > 0.
 * Physical realizability requires θ ≥ 0.
 * ========================================================================= */

void fopdt_init(fopdt_model_t *m, double gain, double tau, double theta) {
    if (!m) return;
    /* Enforce physical constraints */
    m->gain       = gain;
    m->time_const = (tau > 0.0) ? tau : 1.0;    /* τ must be positive */
    m->deadtime   = (theta >= 0.0) ? theta : 0.0; /* θ must be non-negative */
}

/* =========================================================================
 * L1 — SOPDT Model Initialization
 *
 * SOPDT (Second-Order Plus Dead Time):
 *   G(s) = K * e^{-θ*s} / ((τ1*s + 1)*(τ2*s + 1))
 *
 * Equivalent damping form:
 *   G(s) = K * e^{-θ*s} / (τ²*s² + 2ζτ*s + 1)
 *   where τ = sqrt(τ1*τ2), ζ = (τ1+τ2)/(2*sqrt(τ1*τ2))
 *
 * The damping ratio ζ characterizes the step response:
 *   ζ < 1: underdamped (oscillatory)
 *   ζ = 1: critically damped
 *   ζ > 1: overdamped (sluggish)
 * ========================================================================= */

void sopdt_init(sopdt_model_t *m, double gain, double tau1, double tau2,
                double damping, double deadtime) {
    if (!m) return;
    m->gain     = gain;
    m->tau1     = (tau1 > 0.0) ? tau1 : 1.0;
    m->tau2     = (tau2 > 0.0) ? tau2 : 1.0;
    m->damping  = (damping > 0.0) ? damping : 1.0;
    m->deadtime = (deadtime >= 0.0) ? deadtime : 0.0;
}

/* =========================================================================
 * L1 — MIMO TF Model Initialization
 *
 * A MIMO transfer function model G(s) is an n_out × n_in matrix where
 * each element G[i][j](s) is a SISO transfer function.
 *
 * The most common industrial representation uses FOPDT models for
 * each channel, as identified from step tests.
 *
 * Constraints:
 *   n_inputs  ∈ [1, MIMO_MAX_INPUTS]
 *   n_outputs ∈ [1, MIMO_MAX_OUTPUTS]
 *
 * Square systems (n_inputs = n_outputs) are the standard case for
 * RGA-based interaction analysis.
 * ========================================================================= */

void mimo_tf_init(mimo_tf_model_t *m, int n_inputs, int n_outputs) {
    if (!m) return;
    if (n_inputs < 1)   n_inputs = 1;
    if (n_outputs < 1)  n_outputs = 1;
    if (n_inputs > MIMO_MAX_INPUTS)   n_inputs = MIMO_MAX_INPUTS;
    if (n_outputs > MIMO_MAX_OUTPUTS) n_outputs = MIMO_MAX_OUTPUTS;

    m->n_inputs  = n_inputs;
    m->n_outputs = n_outputs;

    /* Initialize all channels to unity gain, no delay, 1s time constant */
    for (int i = 0; i < n_outputs; i++) {
        for (int j = 0; j < n_inputs; j++) {
            m->g_fopdt[i][j].gain       = (i == j) ? 1.0 : 0.0;
            m->g_fopdt[i][j].time_const = 1.0;
            m->g_fopdt[i][j].deadtime   = 0.0;
            m->is_sopdt[i][j]           = false;
        }
    }
}

/* =========================================================================
 * L2 — Set FOPDT element in MIMO model
 * ========================================================================= */

void mimo_tf_set_fopdt(mimo_tf_model_t *m, int row, int col,
                       double gain, double tau, double theta) {
    if (!m) return;
    if (row < 0 || row >= m->n_outputs) return;
    if (col < 0 || col >= m->n_inputs)  return;

    m->g_fopdt[row][col].gain       = gain;
    m->g_fopdt[row][col].time_const = (tau > 0.0) ? tau : 1.0;
    m->g_fopdt[row][col].deadtime   = (theta >= 0.0) ? theta : 0.0;
    m->is_sopdt[row][col]           = false;
}

/* =========================================================================
 * L2 — Set SOPDT element in MIMO model
 * ========================================================================= */

void mimo_tf_set_sopdt(mimo_tf_model_t *m, int row, int col,
                       double gain, double tau1, double tau2,
                       double damping, double deadtime) {
    if (!m) return;
    if (row < 0 || row >= m->n_outputs) return;
    if (col < 0 || col >= m->n_inputs)  return;

    m->g_sopdt[row][col].gain     = gain;
    m->g_sopdt[row][col].tau1     = (tau1 > 0.0) ? tau1 : 1.0;
    m->g_sopdt[row][col].tau2     = (tau2 > 0.0) ? tau2 : 1.0;
    m->g_sopdt[row][col].damping  = (damping > 0.0) ? damping : 1.0;
    m->g_sopdt[row][col].deadtime = (deadtime >= 0.0) ? deadtime : 0.0;
    m->is_sopdt[row][col]         = true;
}

/* =========================================================================
 * L1 — Gain Matrix Initialization
 *
 * The steady-state gain matrix K maps steady-state input changes to
 * steady-state output changes:
 *   Δy = K × Δu   (at steady state)
 *
 * K[i][j] is obtained from step tests: apply a step in u_j, wait for
 * steady state, measure Δy_i/Δu_j.
 * ========================================================================= */

void gain_matrix_init(gain_matrix_t *gm, int n_outputs, int n_inputs) {
    if (!gm) return;
    if (n_inputs < 1)   n_inputs = 1;
    if (n_outputs < 1)  n_outputs = 1;
    if (n_inputs > MIMO_MAX_INPUTS)   n_inputs = MIMO_MAX_INPUTS;
    if (n_outputs > MIMO_MAX_OUTPUTS) n_outputs = MIMO_MAX_OUTPUTS;

    gm->n_inputs  = n_inputs;
    gm->n_outputs = n_outputs;

    /* Initialize all gains to zero (identity on diagonal if square) */
    for (int i = 0; i < n_outputs; i++) {
        for (int j = 0; j < n_inputs; j++) {
            gm->K[i][j] = (i == j && i < n_inputs) ? 1.0 : 0.0;
        }
    }
}

/* =========================================================================
 * L2 — Set individual gain matrix element
 * ========================================================================= */

void gain_matrix_set(gain_matrix_t *gm, int row, int col, double val) {
    if (!gm) return;
    if (row < 0 || row >= gm->n_outputs) return;
    if (col < 0 || col >= gm->n_inputs)  return;
    gm->K[row][col] = val;
}

/* =========================================================================
 * L2 — Extract steady-state gain from MIMO TF model
 *
 * For FOPDT elements: K_ij = DC gain of G_ij(s)
 * For SOPDT elements: K_ij = DC gain of G_ij(s)
 * ========================================================================= */

void gain_matrix_from_mimo_tf(gain_matrix_t *gm, const mimo_tf_model_t *mimo) {
    if (!gm || !mimo) return;
    gain_matrix_init(gm, mimo->n_outputs, mimo->n_inputs);

    for (int i = 0; i < mimo->n_outputs; i++) {
        for (int j = 0; j < mimo->n_inputs; j++) {
            if (mimo->is_sopdt[i][j]) {
                gm->K[i][j] = mimo->g_sopdt[i][j].gain;
            } else {
                gm->K[i][j] = mimo->g_fopdt[i][j].gain;
            }
        }
    }
}

/* =========================================================================
 * L1 — Decoupling Matrix Initialization
 *
 * The decoupling matrix D transforms controller outputs into plant inputs.
 *
 * Architecture:
 *   Pre-compensator:  u = D * u_c  →  G_app = G * D
 *   Post-compensator: y_c = D * y  →  G_app = D * G
 *
 * The decoupling matrix is initialized as the identity matrix
 * (no decoupling). It is then designed by specific methods.
 *
 * Placement choice (L3 engineering decision):
 *   - Pre-compensator: Most common. Decouples before the plant.
 *   - Post-compensator: Decouples after measurement.
 *   - Feedforward: Adds decoupling signal to controller output.
 *   - Feedback: Uses feedback structure for decoupling.
 * ========================================================================= */

void decoupling_matrix_init(decoupling_matrix_t *dm, int n_outputs, int n_inputs,
                            decoupling_type_t type, decoupler_placement_t placement) {
    if (!dm) return;
    if (n_inputs < 1)   n_inputs = 1;
    if (n_outputs < 1)  n_outputs = 1;
    if (n_inputs > MIMO_MAX_INPUTS)   n_inputs = MIMO_MAX_INPUTS;
    if (n_outputs > MIMO_MAX_OUTPUTS) n_outputs = MIMO_MAX_OUTPUTS;

    dm->n_inputs  = n_inputs;
    dm->n_outputs = n_outputs;
    dm->type      = type;
    dm->placement = placement;
    dm->is_dynamic = (type >= DECOUPLING_SIMPLIFIED_DYNAMIC &&
                      type <= DECOUPLING_IMC_BASED);

    /* Initialize as identity matrix */
    for (int i = 0; i < n_outputs; i++) {
        for (int j = 0; j < n_inputs; j++) {
            dm->D[i][j] = (i == j) ? 1.0 : 0.0;
            /* Dynamic elements default to bypass */
            dm->D_dynamic[i][j].gain       = (i == j) ? 1.0 : 0.0;
            dm->D_dynamic[i][j].time_const = 0.0;
            dm->D_dynamic[i][j].deadtime   = 0.0;
        }
    }
}

/* =========================================================================
 * L1 — MIMO PID Controller Initialization
 *
 * A MIMO PID controller contains:
 *   - n_loops independent PID controllers
 *   - An I/O pairing map
 *   - A decoupling matrix
 *   - Plant model information
 *
 * Sample time selection (L3 engineering):
 *   - Process control: Ts = 0.1 to 1.0 seconds
 *   - Motion control:  Ts = 0.001 to 0.01 seconds
 *   - Rule of thumb:   Ts ≤ min(τ_i) / 10
 * ========================================================================= */

void mimo_pid_init(mimo_pid_controller_t *mpc, int n_loops, double sample_time) {
    if (!mpc) return;
    if (n_loops < 1) n_loops = 1;
    if (n_loops > MIMO_MAX_SIZE) n_loops = MIMO_MAX_SIZE;

    memset(mpc, 0, sizeof(mimo_pid_controller_t));

    mpc->n_loops    = n_loops;
    mpc->sample_time = (sample_time > 0.0) ? sample_time : 0.1;
    mpc->is_decoupled = false;
    mpc->is_paired    = false;

    /* Initialize each PID loop with safe defaults */
    for (int i = 0; i < n_loops; i++) {
        mpc->loops[i].output_index  = i;
        mpc->loops[i].input_index   = i;
        mpc->loops[i].kp            = 0.0;
        mpc->loops[i].ti            = 0.0;
        mpc->loops[i].td            = 0.0;
        mpc->loops[i].setpoint      = 0.0;
        mpc->loops[i].beta          = 1.0;
        mpc->loops[i].gamma         = 0.0;   /* D on PV only (Åström §3.4) */
        mpc->loops[i].n_filter      = 8.0;
        mpc->loops[i].anti_windup   = true;
        mpc->loops[i].tracking_time = 1.0;
        mpc->loops[i].output_min    = -100.0;
        mpc->loops[i].output_max    = 100.0;
        mpc->loops[i].rate_limit    = 0.0;   /* No rate limit by default */
        mpc->loops[i].integral      = 0.0;
        mpc->loops[i].prev_error    = 0.0;
        mpc->loops[i].prev_filtered_d = 0.0;
        mpc->loops[i].prev_output   = 0.0;
    }

    /* Initialize plant gain and RGA as identity */
    gain_matrix_init(&mpc->plant_gain, n_loops, n_loops);
    mpc->rga.n = n_loops;
    for (int i = 0; i < n_loops; i++) {
        for (int j = 0; j < n_loops; j++) {
            mpc->rga.lambda[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }

    /* Initialize pairing as diagonal */
    mpc->pairing.n = n_loops;
    for (int i = 0; i < n_loops; i++) {
        mpc->pairing.pair[i] = i;
        mpc->pairing.quality[i] = PAIRING_OPTIMAL;
    }
    mpc->pairing.niederlinski_index = 1.0;
    mpc->pairing.is_stable = true;

    /* Initialize decoupler as identity (no decoupling) */
    decoupling_matrix_init(&mpc->decoupler, n_loops, n_loops,
                           DECOUPLING_NONE, DECOUPLER_PRE_CONTROLLER);

    mpc->condition_number = 1.0;
    mpc->morari_index     = 1.0;
}

/* =========================================================================
 * L2 — Configure an individual PID loop in the MIMO controller
 *
 * Sets the PID parameters, I/O mapping, limits, and setpoint for
 * one loop. The I/O mapping must be consistent with the RGA pairing
 * analysis (otherwise performance will degrade).
 *
 * Anti-windup tracking time Tt:
 *   Åström & Hägglund recommend Tt = sqrt(Ti * Td) or Tt = Ti
 *   for PI controllers, Tt = Ti is a common choice.
 * ========================================================================= */

void mimo_pid_config_loop(mimo_pid_controller_t *mpc, int loop_index,
                          int output_index, int input_index,
                          double kp, double ti, double td,
                          double output_min, double output_max) {
    if (!mpc) return;
    if (loop_index < 0 || loop_index >= mpc->n_loops) return;

    mimo_pid_loop_t *loop = &mpc->loops[loop_index];
    loop->output_index = output_index;
    loop->input_index  = input_index;
    loop->kp           = kp;
    loop->ti           = ti;
    loop->td           = td;
    loop->output_min   = output_min;
    loop->output_max   = output_max;

    /* Set tracking time based on Åström-Hägglund recommendation */
    if (td > 0.0) {
        loop->tracking_time = sqrt(ti * td);
    } else {
        loop->tracking_time = ti;
    }
    if (loop->tracking_time < 0.01) loop->tracking_time = 0.01;
}

/* =========================================================================
 * L1 — Wood-Berry Distillation Column Model Initialization
 *
 * The Wood-Berry column is a methanol-water binary distillation column.
 * It is THE canonical 2×2 MIMO benchmark in process control literature.
 *
 * Model (Wood & Berry, 1973, Chemical Engineering Science, 28:1707-1717):
 *
 *   G(s) = [ 12.8 e^{-s}/(16.7s+1),   -18.9 e^{-3s}/(21.0s+1)  ]
 *          [  6.6 e^{-7s}/(10.9s+1),  -19.4 e^{-3s}/(14.4s+1)  ]
 *
 * Physical interpretation:
 *   u1 = reflux flow rate (lb/min)
 *   u2 = reboiler steam flow (lb/min)
 *   y1 = overhead methanol composition (wt%)
 *   y2 = bottoms methanol composition (wt%)
 *
 * Key observations:
 *   - All time constants are large (10-21 min) — slow column dynamics
 *   - Significant dead times (1-7 min) — transport delays
 *   - G12 and G22 have opposite sign — inverse response possible
 *   - The steady-state gain matrix K = [12.8, -18.9; 6.6, -19.4]
 *
 * RGA: Λ = [2.01, -1.01; -1.01, 2.01]
 *   → λ_11 = λ_22 = 2.01 — moderate interaction
 *   → Recommended pairing: y1-u1, y2-u2
 *   → NI = det(K)/(k11*k22) = 0.50 > 0 → stable with integral action
 *
 * The negative RGA elements (λ_12 = λ_21 = -1.01) indicate that pairing
 * y1-u2 or y2-u1 would lead to instability.
 * ========================================================================= */

void wood_berry_init(wood_berry_model_t *wb) {
    if (!wb) return;

    /* G11: Reflux → Overhead composition */
    wb->g11.gain       = 12.8;
    wb->g11.time_const = 16.7;
    wb->g11.deadtime   = 1.0;

    /* G12: Steam → Overhead composition (negative gain!) */
    wb->g12.gain       = -18.9;
    wb->g12.time_const = 21.0;
    wb->g12.deadtime   = 3.0;

    /* G21: Reflux → Bottoms composition */
    wb->g21.gain       = 6.6;
    wb->g21.time_const = 10.9;
    wb->g21.deadtime   = 7.0;

    /* G22: Steam → Bottoms composition (negative gain!) */
    wb->g22.gain       = -19.4;
    wb->g22.time_const = 14.4;
    wb->g22.deadtime   = 3.0;
}

/* =========================================================================
 * L1 — Chemical Reactor 2×2 Model Initialization
 *
 * A jacketed continuous stirred-tank reactor (CSTR):
 *   y1 = reactor temperature (°C)
 *   y2 = jacket temperature (°C)
 *   u1 = feed flow rate (L/min)
 *   u2 = coolant flow rate (L/min)
 *
 * The reactor typically has strong coupling because coolant flow
 * affects both jacket and reactor temperatures. The gain matrix
 * reflects the thermal dynamics.
 *
 * Model parameters (representative industrial CSTR):
 *   G₁₁ =  2.5 / (5s + 1)           Feed → Reactor temp
 *   G₁₂ = -3.2 e^{-0.5s} / (4s+1)   Coolant → Reactor temp  (neg. gain)
 *   G₂₁ =  0.8 e^{-0.3s} / (3s+1)   Feed → Jacket temp
 *   G₂₂ = -5.0 / (2s + 1)           Coolant → Jacket temp (neg. gain)
 *
 * RGA: Λ = [1.08, -0.08; -0.08, 1.08] — weak interaction
 *   → Diagonal pairing is clear
 *   → NI = 1.08 > 0 → stable
 *
 * Despite the weak static interaction, dynamic decoupling may still
 * be needed because the jacket responds faster (τ=2s vs τ=5s).
 * ========================================================================= */

void reactor_2x2_init(reactor_2x2_model_t *r) {
    if (!r) return;

    /* G11: Feed → Reactor temperature */
    r->g11.gain       = 2.5;
    r->g11.time_const = 5.0;
    r->g11.deadtime   = 0.0;

    /* G12: Coolant → Reactor temperature (negative) */
    r->g12.gain       = -3.2;
    r->g12.time_const = 4.0;
    r->g12.deadtime   = 0.5;

    /* G21: Feed → Jacket temperature */
    r->g21.gain       = 0.8;
    r->g21.time_const = 3.0;
    r->g21.deadtime   = 0.3;

    /* G22: Coolant → Jacket temperature (negative) */
    r->g22.gain       = -5.0;
    r->g22.time_const = 2.0;
    r->g22.deadtime   = 0.0;
}

/* =========================================================================
 * L1 — Interaction Metrics Initialization
 * ========================================================================= */

void interaction_metrics_init(interaction_metrics_t *im) {
    if (!im) return;
    memset(im, 0, sizeof(interaction_metrics_t));
    im->is_structurally_stable = true;
    im->is_numerically_stable  = true;
    im->is_pairing_valid       = true;
}
