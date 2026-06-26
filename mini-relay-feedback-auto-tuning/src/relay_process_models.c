/** @file relay_process_models.c
 * @brief Process Model Library for Relay Feedback Testing L6/L7
 */
#include "relay_process_models.h"
#include "relay_feedback_core.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

void process_sim_init(process_sim_t *ps, process_model_type_t type, double Ts) {
    if (!ps) return;
    memset(ps, 0, sizeof(*ps));
    ps->type = type; ps->Ts = Ts; ps->pv_initial = 0.0;
    ps->pv_min = -1e10; ps->pv_max = 1e10;
    switch (type) {
    case PROCESS_MODEL_TEMPERATURE:
        ps->fopdt.K = 2.0; ps->fopdt.T = 120.0; ps->fopdt.L = 10.0;
        ps->noise_std = 0.3; ps->nonlinear_deadband = 0.1; break;
    case PROCESS_MODEL_FLOW:
        ps->fopdt.K = 1.5; ps->fopdt.T = 3.0; ps->fopdt.L = 0.5;
        ps->noise_std = 0.05; ps->nonlinear_deadband = 0.0; break;
    case PROCESS_MODEL_LEVEL:
        ps->ipdt.Kv = 0.05; ps->ipdt.L = 2.0;
        ps->noise_std = 0.2; ps->nonlinear_deadband = 0.0; break;
    case PROCESS_MODEL_PRESSURE:
        ps->fopdt.K = 0.8; ps->fopdt.T = 30.0; ps->fopdt.L = 5.0;
        ps->noise_std = 0.15; ps->nonlinear_deadband = 0.05; break;
    case PROCESS_MODEL_REACTOR:
        ps->sopdt.K = 3.0; ps->sopdt.T1 = 200.0;
        ps->sopdt.T2 = 50.0; ps->sopdt.L = 15.0;
        ps->noise_std = 0.5; ps->nonlinear_deadband = 0.2; break;
    case PROCESS_MODEL_HEAT_EXCHANGER:
        ps->fopdt.K = 1.2; ps->fopdt.T = 90.0; ps->fopdt.L = 12.0;
        ps->noise_std = 0.25; ps->nonlinear_deadband = 0.1; break;
    case PROCESS_MODEL_DISTILLATION:
        ps->sopdt.K = 0.5; ps->sopdt.T1 = 300.0;
        ps->sopdt.T2 = 100.0; ps->sopdt.L = 30.0;
        ps->noise_std = 0.1; ps->nonlinear_deadband = 0.0; break;
    case PROCESS_MODEL_PH_NEUTRAL:
        ps->fopdt.K = -2.0; ps->fopdt.T = 60.0; ps->fopdt.L = 8.0;
        ps->noise_std = 0.4; ps->nonlinear_deadband = 0.0; break;
    case PROCESS_MODEL_NON_MIN_PHASE:
        ps->fopdt.K = 1.0; ps->fopdt.T = 20.0; ps->fopdt.L = 5.0;
        ps->noise_std = 0.1; ps->nonlinear_deadband = 0.0; break;
    default:
        ps->fopdt.K = 1.0; ps->fopdt.T = 10.0; ps->fopdt.L = 2.0;
        ps->noise_std = 0.1; ps->nonlinear_deadband = 0.0; break;
    }
    ps->y = ps->pv_initial; ps->y1 = ps->pv_initial;
    ps->y2 = ps->pv_initial; ps->u_prev = 0.0;
    int delay_steps = (int)ceil(ps->fopdt.L / Ts);
    if (delay_steps < 0) delay_steps = 0;
    ps->delay_len = delay_steps + 2;
    ps->delay_buffer = (double *)calloc(ps->delay_len, sizeof(double));
    ps->delay_idx = 0;
}
double process_sim_step(process_sim_t *ps, double u) {
    if (!ps) return 0.0;
    if (ps->delay_buffer) {
        double u_delayed = ps->delay_buffer[ps->delay_idx];
        ps->delay_buffer[ps->delay_idx] = u;
        ps->delay_idx = (ps->delay_idx + 1) % ps->delay_len;
        double a = exp(-ps->Ts / ps->fopdt.T);
        ps->y = a * ps->y + ps->fopdt.K * (1.0 - a) * u_delayed;
    } else {
        if (ps->fopdt.T > 0.0) {
            double a = exp(-ps->Ts / ps->fopdt.T);
            ps->y = a * ps->y + ps->fopdt.K * (1.0 - a) * u;
        } else {
            ps->y = ps->fopdt.K * u;
        }
    }
    if (ps->nonlinear_deadband > 0.0) {
        double delta = (u - ps->u_prev);
        if (fabs(delta) < ps->nonlinear_deadband)
            u = ps->u_prev;
    }
    if (ps->stiction_band > 0.0) {
        double dy = ps->y - ps->y1;
        if (fabs(dy) < ps->stiction_band) ps->y = ps->y1;
    }
    double noise = 0.0;
    if (ps->noise_std > 0.0) {
        double r1 = (double)rand() / (double)RAND_MAX;
        double r2 = (double)rand() / (double)RAND_MAX;
        noise = ps->noise_std * sqrt(-2.0 * log(r1 > 0.0 ? r1 : 0.001))
              * cos(2.0 * M_PI * r2);
    }
    ps->u_prev = u; ps->y1 = ps->y;
    return ps->y + noise;
}

void process_sim_reset(process_sim_t *ps) {
    if (!ps) return;
    ps->y = ps->pv_initial; ps->y1 = ps->pv_initial;
    ps->y2 = ps->pv_initial; ps->u_prev = 0.0;
    if (ps->delay_buffer) memset(ps->delay_buffer, 0,
        ps->delay_len * sizeof(double));
    ps->delay_idx = 0;
}

void process_sim_init_fopdt(process_sim_t *ps, double K, double T,
    double L, double Ts, double noise_std) {
    if (!ps) return;
    memset(ps, 0, sizeof(*ps));
    ps->type = PROCESS_MODEL_FOPDT; ps->Ts = Ts;
    ps->fopdt.K = K; ps->fopdt.T = T; ps->fopdt.L = L;
    ps->noise_std = noise_std;
    int ds = (int)ceil(L / Ts); if (ds < 0) ds = 0;
    ps->delay_len = ds + 2;
    ps->delay_buffer = (double *)calloc(ps->delay_len, sizeof(double));
}

void process_sim_init_sopdt(process_sim_t *ps, double K, double T1,
    double T2, double L, double Ts, double noise_std) {
    (void)Ts; (void)noise_std;
    if (!ps) return;
    ps->type = PROCESS_MODEL_SOPDT_OVERDAMP;
    ps->sopdt.K = K; ps->sopdt.T1 = T1;
    ps->sopdt.T2 = T2; ps->sopdt.L = L;
}

void process_sim_init_ipdt(process_sim_t *ps, double Kv, double L,
    double Ts, double noise_std) {
    if (!ps) return;
    memset(ps, 0, sizeof(*ps));
    ps->type = PROCESS_MODEL_IPDT; ps->Ts = Ts;
    ps->ipdt.Kv = Kv; ps->ipdt.L = L; ps->noise_std = noise_std;
    ps->fopdt.K = Kv * Ts; ps->fopdt.T = 1000.0;
    ps->fopdt.L = L;
    int ds = (int)ceil(L / Ts); if (ds < 0) ds = 0;
    ps->delay_len = ds + 2;
    ps->delay_buffer = (double *)calloc(ps->delay_len, sizeof(double));
}

void process_sim_free(process_sim_t *ps) {
    if (!ps) return;
    free(ps->delay_buffer); ps->delay_buffer = NULL;
}
typedef struct { const char *name; fopdt_model_t model;
    double noise; const char *desc; } archetype_entry_t;

static const archetype_entry_t archetypes[] = {
    {"Toyota heat treat furnace", {1.8, 180.0, 25.0}, 0.4, "Automotive heat treating"},
    {"Boeing autoclave", {0.6, 300.0, 40.0}, 0.2, "Composite curing"},
    {"NASA thermal vacuum chamber", {0.3, 600.0, 60.0}, 0.1, "Spacecraft testing"},
    {"Detroit engine test stand", {2.5, 45.0, 8.0}, 0.3, "Engine dyno"},
    {"refinery crude preheat", {1.2, 90.0, 15.0}, 0.25, "Crude unit"},
    {"Katy gas compressor", {0.9, 12.0, 2.0}, 0.15, "Pipeline gas"},
    {"bioreactor temperature", {1.5, 200.0, 30.0}, 0.3, "Pharma bioreactor"},
    {"HVAC supply air", {2.0, 60.0, 10.0}, 0.2, "Building automation"},
    {"F-35 fuel test rig", {3.0, 8.0, 1.0}, 0.1, "Aerospace testing"},
    {"Apollo CM environmental", {0.2, 400.0, 80.0}, 0.05, "Historical spacecraft"},
    {"Lunar rover thermal", {0.05, 1500.0, 200.0}, 0.02, "Space exploration"},
    {"Easter Island climate ch.", {0.01, 3600.0, 600.0}, 0.005, "Environmental control"},
    {"Tesla gigafactory HVAC", {1.0, 50.0, 10.0}, 0.15, "Battery factory"},
    {"SpaceX raptor test stand", {4.0, 5.0, 0.8}, 0.2, "Rocket engine testing"},
    {"maglev track temp control", {0.7, 300.0, 35.0}, 0.15, "Maglev railway"},
    {"pharma bioreactor CIP", {1.3, 150.0, 20.0}, 0.2, "Clean-in-place"},
    {"Beer fermentation tank", {0.08, 2500.0, 300.0}, 0.02, "Brewing process"},
    {"supplier test chamber", {1.6, 100.0, 12.0}, 0.2, "Quality testing"},
    {"smart grid battery thermal", {2.2, 80.0, 18.0}, 0.25, "Energy storage"},
    {"Mars habitat ECLSS", {0.04, 800.0, 120.0}, 0.01, "Life support system"},
    {"flood gate hydraulic", {1.4, 40.0, 6.0}, 0.15, "Water management"},
    {"nuclear steam generator", {0.15, 500.0, 50.0}, 0.08, "Nuclear power"},
    {"Fukushima water treatment", {0.8, 200.0, 30.0}, 0.3, "Water treatment"},
};

#define N_ARCHETYPES (sizeof(archetypes) / sizeof(archetypes[0]))

bool process_archetype_lookup(const char *name, fopdt_model_t *model,
    double *noise, char *desc, size_t desc_len) {
    if (!name || !model) return false;
    size_t i;
    for (i = 0; i < N_ARCHETYPES; i++) {
        if (strcmp(name, archetypes[i].name) == 0) {
            *model = archetypes[i].model;
            if (noise) *noise = archetypes[i].noise;
            if (desc && desc_len > 0) {
                strncpy(desc, archetypes[i].desc, desc_len - 1);
                desc[desc_len - 1] = 0;
            }
            return true;
        }
    }
    return false;
}

int process_archetype_list(char (*names)[64], int max_n) {
    if (!names || max_n <= 0) return 0;
    int n = (int)N_ARCHETYPES;
    if (n > max_n) n = max_n;
    int i;
    for (i = 0; i < n; i++) {
        strncpy(names[i], archetypes[i].name, 63);
        names[i][63] = 0;
    }
    return n;
}

void process_archetype_noise_params(const fopdt_model_t *model,
    double *noise_std, double *periodic_amplitude,
    double *periodic_freq) {
    if (!model) return;
    if (noise_std) *noise_std = 0.1;
    double L_over_T = model->L / (model->T > 0.0 ? model->T : 1.0);
    if (periodic_amplitude) {
        if (L_over_T < 0.2) *periodic_amplitude = 0.02;
        else if (L_over_T < 0.5) *periodic_amplitude = 0.05;
        else *periodic_amplitude = 0.1;
    }
    if (periodic_freq) {
        *periodic_freq = 2.0 * M_PI / (model->T > 0.0 ? model->T : 10.0);
    }
}