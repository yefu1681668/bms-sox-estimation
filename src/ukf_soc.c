/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    ukf_soc.c
 * @brief   无迹卡尔曼滤波 SOC 估算（对称 sigma 点，2n+1 个）
 *
 * 相比 EKF 用雅可比线性化，UKF 用 sigma 点经非线性函数传播，
 * 在 OCV-SOC 曲线强非线性区段（低 SOC）精度更好。
 */
#include "ukf_soc.h"

#include <math.h>
#include <string.h>

static float clampf(float x, float lo, float hi)
{
    return x < lo ? lo : (x > hi ? hi : x);
}

void ukf_init(ukf_soc_t *ukf, const bms_model_t *model, float dt_s,
              float soc0, float q_soc, float q_polar, float r_volt)
{
    ukf->model = *model;
    ukf->dt = dt_s;
    ukf->x.soc = clampf(soc0, 0.0f, 1.0f);
    ukf->x.v_polar = 0.0f;
    ukf->x.v_terminal = bms_ocv(model, ukf->x.soc);
    memset(ukf->P, 0, sizeof(ukf->P));
    ukf->P[0][0] = 1e-4f;
    ukf->P[1][1] = 1e-4f;
    ukf->Q[0] = q_soc;
    ukf->Q[1] = q_polar;
    ukf->R = r_volt;
    ukf->alpha = 1e-3f;
    ukf->beta = 2.0f;
    ukf->kappa = 0.0f;
    ukf->initialized = true;
}

/* 状态预测（与 EKF 相同的非线性模型）。 */
static void propagate(const ukf_soc_t *ukf, float soc, float vp,
                      float current_a, float *out_soc, float *out_vp)
{
    float tau = ukf->model.r1 * ukf->model.c1;
    float a = (tau > 1e-6f) ? expf(-ukf->dt / tau) : 0.0f;
    *out_soc = clampf(soc - current_a * ukf->dt / (3600.0f * ukf->model.capacity_ah), 0.0f, 1.0f);
    *out_vp = a * vp + ukf->model.r1 * (1.0f - a) * current_a;
}

/* 观测方程：Vt = OCV(SOC) - R0*I - Vp。 */
static float observe(const ukf_soc_t *ukf, float soc, float vp, float current_a)
{
    return bms_ocv(&ukf->model, soc) - ukf->model.r0 * current_a - vp;
}

float ukf_step(ukf_soc_t *ukf, float current_a, float v_meas)
{
    if (!ukf->initialized) return 0.0f;

    const int n = 2;
    float lambda = ukf->alpha * ukf->alpha * (n + ukf->kappa) - n;
    float c = ukf->alpha * ukf->alpha * (n + ukf->kappa);
    float wm0 = lambda / c;
    float wc0 = wm0 + (1.0f - ukf->alpha * ukf->alpha + ukf->beta);
    float wi = 1.0f / (2.0f * c);

    /* 由 P 的 Cholesky 分解得到 sigma 点偏差。 */
    float p00 = ukf->P[0][0] + ukf->Q[0];
    float p11 = ukf->P[1][1] + ukf->Q[1];
    float s00 = sqrtf(p00 > 1e-12f ? p00 : 1e-12f);
    float s11 = sqrtf(p11 > 1e-12f ? p11 : 1e-12f);
    float d0 = sqrtf(c * p00);
    float d1 = sqrtf(c * p11);

    float sig_soc[UKF_SIGMA_COUNT];
    float sig_vp[UKF_SIGMA_COUNT];
    sig_soc[0] = ukf->x.soc;  sig_vp[0] = ukf->x.v_polar;
    sig_soc[1] = clampf(ukf->x.soc + d0, 0.0f, 1.0f); sig_vp[1] = ukf->x.v_polar;
    sig_soc[2] = clampf(ukf->x.soc - d0, 0.0f, 1.0f); sig_vp[2] = ukf->x.v_polar;
    sig_soc[3] = clampf(ukf->x.soc, 0.0f, 1.0f); sig_vp[3] = ukf->x.v_polar + d1;
    sig_soc[4] = clampf(ukf->x.soc, 0.0f, 1.0f); sig_vp[4] = ukf->x.v_polar - d1;

    /* 传播 sigma 点并计算观测 sigma 点。 */
    float prop_soc[UKF_SIGMA_COUNT], prop_vp[UKF_SIGMA_COUNT], obs[UKF_SIGMA_COUNT];
    for (int i = 0; i < UKF_SIGMA_COUNT; ++i) {
        propagate(ukf, sig_soc[i], sig_vp[i], current_a, &prop_soc[i], &prop_vp[i]);
        obs[i] = observe(ukf, prop_soc[i], prop_vp[i], current_a);
    }

    /* 加权均值。 */
    float mean_soc = wm0 * prop_soc[0];
    float mean_vp = wm0 * prop_vp[0];
    float mean_obs = wm0 * obs[0];
    float mean_obs_sq = wc0 * (obs[0] - mean_obs) * (obs[0] - mean_obs);
    for (int i = 1; i < UKF_SIGMA_COUNT; ++i) {
        mean_soc += wi * prop_soc[i];
        mean_vp += wi * prop_vp[i];
        mean_obs += wi * obs[i];
    }
    for (int i = 1; i < UKF_SIGMA_COUNT; ++i) {
        float d = obs[i] - mean_obs;
        mean_obs_sq += wi * d * d;
    }
    float S = mean_obs_sq + ukf->R;

    /* 状态-观测互协方差。 */
    float pxz0 = 0.0f, pxz1 = 0.0f;
    {
        float ds = prop_soc[0] - mean_soc;
        float dv = prop_vp[0] - mean_vp;
        float dobs = obs[0] - mean_obs;
        pxz0 = wc0 * ds * dobs;
        pxz1 = wc0 * dv * dobs;
    }
    for (int i = 1; i < UKF_SIGMA_COUNT; ++i) {
        float ds = prop_soc[i] - mean_soc;
        float dv = prop_vp[i] - mean_vp;
        float dobs = obs[i] - mean_obs;
        pxz0 += wi * ds * dobs;
        pxz1 += wi * dv * dobs;
    }

    /* 量测更新。 */
    float k0 = (fabsf(S) > 1e-9f) ? pxz0 / S : 0.0f;
    float k1 = (fabsf(S) > 1e-9f) ? pxz1 / S : 0.0f;
    ukf->x.soc = clampf(mean_soc + k0 * (v_meas - mean_obs), 0.0f, 1.0f);
    ukf->x.v_polar = mean_vp + k1 * (v_meas - mean_obs);
    float v_pred = observe(ukf, mean_soc, mean_vp, current_a);
    ukf->x.v_terminal = v_pred;

    /* 更新协方差（简化 Joseph 形式）。 */
    float new00 = p00 - k0 * pxz0;
    float new11 = p11 - k1 * pxz1;
    ukf->P[0][0] = new00 > 1e-12f ? new00 : 1e-12f;
    ukf->P[1][1] = new11 > 1e-12f ? new11 : 1e-12f;
    ukf->P[0][1] = ukf->P[1][0] = 0.0f;
    (void)s00; (void)s11;
    return ukf->x.soc;
}
