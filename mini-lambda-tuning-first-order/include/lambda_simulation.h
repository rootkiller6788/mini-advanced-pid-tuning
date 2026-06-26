/**
 * @file lambda_simulation.h
 * @brief Simulation and comparison utilities for lambda tuning
 */
#ifndef LAMBDA_SIMULATION_H
#define LAMBDA_SIMULATION_H

#include "lambda_tuning.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Tuning method comparison entry */
typedef struct {
    const char *method_name;
    double Kc;
    double Ti;
    double Td;
    double IAE;
    double ISE;
    double ITAE;
    double TV;
    double overshoot_pct;
    double settling_time;
} tuning_comparison_t;

/** Compare multiple tuning methods on the same process */
int lambda_compare_tuning_methods(const fopdt_model_t *model,
                                   double lambda,
                                   tuning_comparison_t *comparisons,
                                   int max_methods);

/** Print comparison table */
void lambda_print_comparison(const tuning_comparison_t *comparisons, int n);

/** Create typical process models for canonical problems */
fopdt_model_t lambda_create_temperature_loop(void);
fopdt_model_t lambda_create_flow_loop(void);
fopdt_model_t lambda_create_level_loop(void);
fopdt_model_t lambda_create_pressure_loop(void);

/** Simulate valve stiction */
double lambda_stiction_model(double u_demanded, double *u_valve_prev,
                              double S, double J);

/** Print simulation summary */
void lambda_print_simulation_summary(const sim_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* LAMBDA_SIMULATION_H */
