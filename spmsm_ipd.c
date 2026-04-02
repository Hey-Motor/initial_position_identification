#include "spmsm_ipd.h"

/*
 * 改良型脉冲注入初始位置辨识（SPMSM, Q15）
 *
 * 设计要点：
 * 1) 第一阶段（粗定位）：
 *    - 采用 N 个空间电压矢量脉冲（典型 12，也支持 24）
 *    - 每个脉冲后观测电流增量幅值 |Δi|，选取最大响应方向作为 d 轴候选
 *
 * 2) 第二阶段（极性确认）：
 *    - 沿候选 d 轴注入 +Vd / -Vd 成对脉冲
 *    - 比较响应累积量，利用饱和差异确认 N/S 极性
 *
 * 3) 定点策略：
 *    - 主运算均使用 Q15 + 饱和
 *    - 少量中间量使用 int32 避免溢出
 *    - 无需三角函数实时计算，使用 12 点/24 点查表
 */

#define Q15_ONE ((q15_t)32767)
#define Q15_MIN ((q15_t)-32768)

static inline q15_t q15_sat_i32(int32_t x)
{
    if (x > 32767)
    {
        return 32767;
    }
    if (x < -32768)
    {
        return -32768;
    }
    return (q15_t)x;
}

static inline q15_t q15_abs(q15_t x)
{
    return (x == Q15_MIN) ? 32767 : (x < 0 ? (q15_t)(-x) : x);
}

static inline q15_t q15_mul(q15_t a, q15_t b)
{
    /* Q15 * Q15 -> Q15 with rounding and saturation */
    int32_t p = (int32_t)a * (int32_t)b;
    p += (p >= 0) ? 16384 : -16384;
    p >>= 15;
    return q15_sat_i32(p);
}

static inline q15_t q15_add_sat(q15_t a, q15_t b)
{
    return q15_sat_i32((int32_t)a + (int32_t)b);
}

/* L1 范数近似幅值：|x|+|y|，省去开方 */
static inline q15_t vec_mag_l1(q15_t x, q15_t y)
{
    q15_t ax = q15_abs(x);
    q15_t ay = q15_abs(y);
    return q15_add_sat(ax, ay);
}

/* 12 脉冲（每 30°）单位圆查表，Q15 */
static const ipd_vec2_q15_t k_unit_vec_12[12] = {
    {32767, 0},      {28378, 16384},  {16384, 28378},  {0, 32767},
    {-16384, 28378}, {-28378, 16384}, {-32768, 0},     {-28378, -16384},
    {-16384, -28378}, {0, -32768},    {16384, -28378}, {28378, -16384}};

/* 24 脉冲（每 15°）单位圆查表，Q15 */
static const ipd_vec2_q15_t k_unit_vec_24[24] = {
    {32767, 0},      {31651, 8481},   {28378, 16384},  {23170, 23170},
    {16384, 28378},  {8481, 31651},   {0, 32767},      {-8481, 31651},
    {-16384, 28378}, {-23170, 23170}, {-28378, 16384}, {-31651, 8481},
    {-32768, 0},     {-31651, -8481}, {-28378, -16384}, {-23170, -23170},
    {-16384, -28378}, {-8481, -31651}, {0, -32768},    {8481, -31651},
    {16384, -28378}, {23170, -23170}, {28378, -16384}, {31651, -8481}};

static ipd_vec2_q15_t unit_vec_by_idx(uint8_t idx, uint8_t total)
{
    ipd_vec2_q15_t v = {0, 0};
    if (total == 24)
    {
        v = k_unit_vec_24[idx % 24u];
    }
    else
    {
        v = k_unit_vec_12[idx % 12u];
    }
    return v;
}

static void set_cmd_from_unit(spmsm_ipd_t *ctx, ipd_vec2_q15_t unit)
{
    ctx->cmd_v_ab_q15.alpha = q15_mul(ctx->inj_amp_q15, unit.alpha);
    ctx->cmd_v_ab_q15.beta = q15_mul(ctx->inj_amp_q15, unit.beta);
}

static q15_t idx_to_theta_q15(uint8_t idx, uint8_t total)
{
    /* 映射到 [-pi, pi) 的 q15-angle */
    int32_t val = ((int32_t)idx * 65536) / (int32_t)total - 32768;
    return q15_sat_i32(val);
}

void spmsm_ipd_init(spmsm_ipd_t *ctx)
{
    if (!ctx)
    {
        return;
    }

    /* 默认参数可按电机和母线电压微调 */
    ctx->inj_amp_q15 = 6554;            /* ~0.20 pu */
    ctx->settle_ticks = 6;              /* 每脉冲维持 6 个 ISR tick */
    ctx->coarse_pulse_count = 12;       /* 支持 12 或 24 */
    ctx->coarse_angle_step_q15 = 5461;  /* 12 脉冲对应 30° */
    ctx->polarity_repeat = 3;           /* +d/-d 各 3 次 */
    ctx->min_valid_response_q15 = 500;  /* 经验阈值，按采样量纲调 */

    spmsm_ipd_reset(ctx);
}

void spmsm_ipd_reset(spmsm_ipd_t *ctx)
{
    if (!ctx)
    {
        return;
    }

    ctx->cmd_v_ab_q15.alpha = 0;
    ctx->cmd_v_ab_q15.beta = 0;
    ctx->theta_elec_q15 = 0;
    ctx->polarity_is_north = 0;
    ctx->result_valid = 0;

    ctx->coarse_best_metric_q15 = 0;
    ctx->polarity_metric_q15 = 0;
    ctx->active_vector_idx = 0;
    ctx->state = IPD_STATE_COARSE_SCAN;

    ctx->tick_in_state = 0;
    ctx->pulse_idx = 0;
    ctx->polarity_phase = 0;
    ctx->last_i_abs_q15 = 0;
    ctx->coarse_max_metric_q15 = 0;
    ctx->coarse_max_idx = 0;
    ctx->polarity_acc_plus = 0;
    ctx->polarity_acc_minus = 0;
}

uint8_t spmsm_ipd_step(spmsm_ipd_t *ctx, q15_t i_alpha_q15, q15_t i_beta_q15)
{
    q15_t i_now_abs;
    q15_t delta_i;

    if (!ctx)
    {
        return 1;
    }

    i_now_abs = vec_mag_l1(i_alpha_q15, i_beta_q15);

    switch (ctx->state)
    {
    case IPD_STATE_IDLE:
        ctx->cmd_v_ab_q15.alpha = 0;
        ctx->cmd_v_ab_q15.beta = 0;
        return 0;

    case IPD_STATE_COARSE_SCAN:
    {
        uint8_t n = (ctx->coarse_pulse_count == 24) ? 24u : 12u;

        if (ctx->tick_in_state == 0)
        {
            ipd_vec2_q15_t u = unit_vec_by_idx(ctx->pulse_idx, n);
            set_cmd_from_unit(ctx, u);
            ctx->active_vector_idx = ctx->pulse_idx;
            ctx->last_i_abs_q15 = i_now_abs;
        }

        ctx->tick_in_state++;

        if (ctx->tick_in_state >= ctx->settle_ticks)
        {
            /* metric = |Δi| */
            delta_i = q15_abs((q15_t)(i_now_abs - ctx->last_i_abs_q15));
            if (delta_i > ctx->coarse_max_metric_q15)
            {
                ctx->coarse_max_metric_q15 = delta_i;
                ctx->coarse_max_idx = ctx->pulse_idx;
            }

            ctx->pulse_idx++;
            ctx->tick_in_state = 0;

            if (ctx->pulse_idx >= n)
            {
                ctx->coarse_best_metric_q15 = ctx->coarse_max_metric_q15;
                ctx->theta_elec_q15 = idx_to_theta_q15(ctx->coarse_max_idx, n);

                /* 转入极性确认 */
                ctx->state = IPD_STATE_POLARITY_SCAN;
                ctx->pulse_idx = 0;
                ctx->polarity_phase = 0;
                ctx->polarity_acc_plus = 0;
                ctx->polarity_acc_minus = 0;
                ctx->tick_in_state = 0;
            }
        }
        return 0;
    }

    case IPD_STATE_POLARITY_SCAN:
    {
        uint8_t n = (ctx->coarse_pulse_count == 24) ? 24u : 12u;
        ipd_vec2_q15_t d = unit_vec_by_idx(ctx->coarse_max_idx, n);
        ipd_vec2_q15_t inj;

        if (ctx->polarity_phase == 0)
        {
            inj = d; /* +d */
        }
        else
        {
            inj.alpha = (q15_t)(-d.alpha);
            inj.beta = (q15_t)(-d.beta);
        }

        if (ctx->tick_in_state == 0)
        {
            set_cmd_from_unit(ctx, inj);
            ctx->last_i_abs_q15 = i_now_abs;
        }

        ctx->tick_in_state++;

        if (ctx->tick_in_state >= ctx->settle_ticks)
        {
            delta_i = q15_abs((q15_t)(i_now_abs - ctx->last_i_abs_q15));

            if (ctx->polarity_phase == 0)
            {
                ctx->polarity_acc_plus += delta_i;
                ctx->polarity_phase = 1;
            }
            else
            {
                ctx->polarity_acc_minus += delta_i;
                ctx->polarity_phase = 0;
                ctx->pulse_idx++;
            }

            ctx->tick_in_state = 0;

            if (ctx->pulse_idx >= ctx->polarity_repeat)
            {
                int32_t diff = ctx->polarity_acc_plus - ctx->polarity_acc_minus;
                ctx->polarity_metric_q15 = q15_sat_i32(diff);
                ctx->polarity_is_north = (diff >= 0) ? 1u : 0u;

                if (ctx->polarity_is_north == 0u)
                {
                    /* +d 实际指向 S，则电角加 pi 对齐 N */
                    ctx->theta_elec_q15 = q15_add_sat(ctx->theta_elec_q15, -32768);
                }

                /* 有效性判据：粗扫响应需超过阈值 */
                ctx->result_valid = (ctx->coarse_best_metric_q15 >= ctx->min_valid_response_q15) ? 1u : 0u;

                ctx->cmd_v_ab_q15.alpha = 0;
                ctx->cmd_v_ab_q15.beta = 0;
                ctx->state = IPD_STATE_DONE;
            }
        }
        return 0;
    }

    case IPD_STATE_DONE:
        ctx->cmd_v_ab_q15.alpha = 0;
        ctx->cmd_v_ab_q15.beta = 0;
        return 1;

    default:
        ctx->state = IPD_STATE_IDLE;
        ctx->cmd_v_ab_q15.alpha = 0;
        ctx->cmd_v_ab_q15.beta = 0;
        return 0;
    }
}
