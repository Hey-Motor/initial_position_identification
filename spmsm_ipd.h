#ifndef SPMSM_IPD_H
#define SPMSM_IPD_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===========================
 * Q15 fixed-point conventions
 * ===========================
 * - q15_t range: [-32768, 32767] => [-1.0, 0.99997]
 * - Angles use signed q15 where:
 *      -32768 -> -pi rad
 *           0 -> 0 rad
 *       32767 -> +pi*(1-1/32768) rad
 */
typedef int16_t q15_t;

typedef struct
{
    q15_t alpha;
    q15_t beta;
} ipd_vec2_q15_t;

typedef enum
{
    IPD_STATE_IDLE = 0,
    IPD_STATE_COARSE_SCAN,   /* stage-1: coarse d-axis estimate */
    IPD_STATE_POLARITY_SCAN, /* stage-2: N/S polarity confirmation */
    IPD_STATE_DONE
} ipd_state_t;

typedef struct
{
    /* user configuration */
    q15_t inj_amp_q15;                 /* injection amplitude in pu voltage */
    uint16_t settle_ticks;             /* hold ticks after each pulse command */
    uint8_t coarse_pulse_count;        /* recommend 12 or 24 */
    uint16_t coarse_angle_step_q15;    /* 2pi/N in q15-angle domain */
    uint8_t polarity_repeat;           /* number of +/-d repetitions for robustness */
    q15_t min_valid_response_q15;      /* threshold to reject too-weak response */

    /* outputs */
    ipd_vec2_q15_t cmd_v_ab_q15;       /* voltage vector command to inverter */
    q15_t theta_elec_q15;              /* estimated electrical angle in q15-angle */
    uint8_t polarity_is_north;         /* 1: +d points N, 0: +d points S */
    uint8_t result_valid;              /* 1: angle estimation considered valid */

    /* debug / diagnostics */
    q15_t coarse_best_metric_q15;
    q15_t polarity_metric_q15;
    uint8_t active_vector_idx;
    ipd_state_t state;

    /* internal state */
    uint16_t tick_in_state;
    uint8_t pulse_idx;
    uint8_t polarity_phase; /* 0:+d pulse, 1:-d pulse */
    q15_t last_i_abs_q15;
    q15_t coarse_max_metric_q15;
    uint8_t coarse_max_idx;
    int32_t polarity_acc_plus;
    int32_t polarity_acc_minus;
} spmsm_ipd_t;

/* Initialize with recommended defaults for STM32F4 + SPMSM. */
void spmsm_ipd_init(spmsm_ipd_t *ctx);

/* Reset run-time state (keep configuration). */
void spmsm_ipd_reset(spmsm_ipd_t *ctx);

/*
 * Call this at control ISR rate.
 * Inputs are measured phase currents projected to alpha-beta (q15 pu).
 *
 * Return value:
 *   0 -> still running
 *   1 -> identification finished (check ctx->result_valid / theta_elec_q15)
 */
uint8_t spmsm_ipd_step(spmsm_ipd_t *ctx, q15_t i_alpha_q15, q15_t i_beta_q15);

#ifdef __cplusplus
}
#endif

#endif /* SPMSM_IPD_H */
