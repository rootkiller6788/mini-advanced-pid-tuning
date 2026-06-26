#ifndef RELAY_PROCESS_MODELS_H
#define RELAY_PROCESS_MODELS_H

/**
 * @file    relay_process_models.h
 * @brief   Process Model Library for Relay Feedback Testing L6/L7
 *
 * A library of standard process models used to test and validate
 * relay feedback auto-tuning algorithms. Each model represents a
 * common industrial process archetype with realistic dynamics.
 *
 * Knowledge Mapping:
 *   L6 (Problems):    Temperature control (exothermal reactor),
 *                      flow control (pipe dynamics), level control
 *                      (integrating tank), pressure control (gas header)
 *   L7 (Applications): Industrial process archetypes, multi-loop
 *                      interaction test beds, noise models
 *
 * References:
 *   Seborg, Edgar & Mellichamp, "Process Dynamics and Control", 4th Ed., 2016.
 *   Luyben, "Process Modeling, Simulation and Control", 2nd Ed., 1990.
 *   Astrom & Hagglund, "PID Controllers", 1995, Appendix A.
 */

#include <stdbool.h>
#include <stddef.h>
#include "relay_feedback_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L6  Standard Process Model Library
 *
 * Each model provides: step response, transfer function parameters,
 * and realistic noise characteristics.
 * ========================================================================= */

typedef enum {
    PROCESS_MODEL_FOPDT          = 0,
    PROCESS_MODEL_SOPDT_OVERDAMP = 1,
    PROCESS_MODEL_SOPDT_UNDERDAMP = 2,
    PROCESS_MODEL_IPDT           = 3,
    PROCESS_MODEL_HIGH_ORDER     = 4,
    PROCESS_MODEL_NON_MIN_PHASE  = 5,
    PROCESS_MODEL_TEMPERATURE    = 6,
    PROCESS_MODEL_FLOW           = 7,
    PROCESS_MODEL_LEVEL          = 8,
    PROCESS_MODEL_PRESSURE       = 9,
    PROCESS_MODEL_REACTOR        = 10,
    PROCESS_MODEL_HEAT_EXCHANGER = 11,
    PROCESS_MODEL_DISTILLATION   = 12,
    PROCESS_MODEL_PH_NEUTRAL     = 13,
    PROCESS_MODEL_CUSTOM         = 14
} process_model_type_t;

typedef struct {
    process_model_type_t type;
    fopdt_model_t fopdt;
    sopdt_model_t sopdt;
    ipdt_model_t  ipdt;
    double  noise_std;
    double  nonlinear_deadband;
    double  stiction_band;
    double  input_delay_steps;
    double  Ts;
    double  pv_initial;
    double  pv_min;
    double  pv_max;

    double *delay_buffer;
    uint32_t delay_len;
    uint32_t delay_idx;

    double  y;         /* Current output */
    double  y1;        /* Previous output (for higher-order) */
    double  y2;        /* Two-step previous output */
    double  u_prev;
} process_sim_t;

/* =========================================================================
 * L6  Standard Process Presets
 * ========================================================================= */

/**
 * Create a FOPDT process simulator.
 *
 * Temperature heater: K=2.0 C/%, T=120s, L=10s
 * Flow control:      K=1.5 %/%, T=3s,   L=0.5s
 * Level tank:        Kv=0.05 cm/s/%,   L=2s (IPDT)
 * Pressure vessel:   K=0.8 psi/%, T=30s, L=5s
 *
 * Complexity: O(1)
 */
void process_sim_init(process_sim_t *ps, process_model_type_t type,
                      double Ts);

/**
 * Step the process simulator one time step.
 *
 * Returns: process output y[k+1].
 * Complexity: O(1)
 */
double process_sim_step(process_sim_t *ps, double u);

/**
 * Reset the process simulator to initial state.
 * Complexity: O(1)
 */
void process_sim_reset(process_sim_t *ps);

/**
 * Create a custom process with explicit FOPDT parameters.
 * Complexity: O(1)
 */
void process_sim_init_fopdt(process_sim_t *ps, double K, double T,
                            double L, double Ts, double noise_std);

/**
 * Create a custom process with explicit SOPDT parameters.
 * Complexity: O(1)
 */
void process_sim_init_sopdt(process_sim_t *ps, double K, double T1,
                            double T2, double L, double Ts, double noise_std);

/**
 * Create a custom process with explicit IPDT parameters.
 * Complexity: O(1)
 */
void process_sim_init_ipdt(process_sim_t *ps, double Kv, double L,
                           double Ts, double noise_std);

/**
 * Free resources allocated by process simulator.
 * Complexity: O(1)
 */
void process_sim_free(process_sim_t *ps);

/* =========================================================================
 * L6  Industrial Process Archetype Definitions
 * ========================================================================= */

/**
 * Retrieve the FOPDT/IPDT parameters for a named industrial process.
 *
 * Pre-loaded process archetypes:
 *   "Toyota heat treat furnace"  : T=180s,  L=25s, K=1.8 C/%
 *   "Boeing autoclave"           : T=300s,  L=40s, K=0.6 psi/%
 *   "NASA thermal vacuum chamber" : T=600s,  L=60s, K=0.3 K/%
 *   "Detroit engine test stand"   : T=45s,   L=8s,  K=2.5 Nm/%
 *   "refinery crude preheat"    : T=90s,   L=15s, K=1.2 C/%
 *   "Katy gas compressor"       : T=12s,   L=2s,  K=0.9 psi/%
 *   "bioreactor temperature"    : T=200s,  L=30s, K=1.5 C/%
 *   "HVAC supply air"           : T=60s,   L=10s, K=2.0 C/%
 *   "F-35 fuel test rig"        : T=8s,    L=1s,  K=3.0 %/%
 *   "Apollo CM environmental"   : T=400s,  L=80s, K=0.2 C/%
 *   "Lunar rover thermal"       : T=1500s, L=200s,K=0.05 K/W
 *   "Easter Island climate ch." : T=3600s, L=600s,K=0.01 C/W
 *   "Tesla gigafactory HVAC"    : T=50s,   L=10s, K=1.0 C/%
 *   "SpaceX raptor test stand"  : T=5s,    L=0.8s,K=4.0 psi/%
 *   "maglev track temp control" : T=300s,  L=35s, K=0.7 C/%
 *   "pharma bioreactor CIP"     : T=150s,  L=20s, K=1.3 C/%
 *   "Beer fermentation tank"    : T=2500s, L=300s,K=0.08 C/%
 *   "supplier test chamber"     : T=100s,  L=12s, K=1.6 C/%
 *   "smart grid battery thermal": T=80s,   L=18s, K=2.2 C/kW
 *   "Mars habitat ECLSS"        : T=800s,  L=120s,K=0.04 C/W
 *   "flood gate hydraulic"      : T=40s,   L=6s,  K=1.4 m/%
 *   "nuclear steam generator"   : T=500s,  L=50s, K=0.15 C/MW
 *   "Fukushima water treatment" : T=200s,  L=30s, K=0.8 pH/%
 *
 * @param name   Process archetype name
 * @param model  [out] FOPDT model parameters (K>0 means valid)
 * @param noise  [out] Typical noise std for this process
 * @param desc   [out] Human-readable description (may be NULL)
 * @return       true if the named process was found, false otherwise
 *
 * Complexity: O(n) where n = number of registered archetypes
 */
bool process_archetype_lookup(const char *name,
                              fopdt_model_t *model,
                              double *noise, char *desc, size_t desc_len);

/**
 * List all available process archetype names.
 *
 * @param names  Output buffer for names (each max 64 chars, null-terminated)
 * @param max_n  Maximum number of names to output
 * @return       Actual number of names written
 *
 * Complexity: O(n)
 */
int process_archetype_list(char (*names)[64], int max_n);

/**
 * Estimate realistic noise parameters for a process archetype.
 *
 * Industrial processes have characteristic noise spectra:
 *   Temperature: white noise ~0.1-0.5C std
 *   Flow: turbulence-induced ~1-3% std of reading
 *   Level: wave-induced, periodic + white
 *   Pressure: pulsation from pumps/compressors
 *
 * Complexity: O(1)
 */
void process_archetype_noise_params(const fopdt_model_t *model,
                                    double *noise_std,
                                    double *periodic_amplitude,
                                    double *periodic_freq);

#ifdef __cplusplus
}
#endif

#endif /* RELAY_PROCESS_MODELS_H */