/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    ekf_soc.c
 * @brief   扩展卡尔曼滤波 SOC 估算实现
 *
 * 状态 x = [SOC, Vp]^T
 * 预测：SOC_k = SOC_{k-1} - I*dt/(3600*Cap)
 *       Vp_k  = a*Vp_{k-1} + R1*(1-a)*I,  a = exp(-dt/(R1*C1))
 * 观测：Vt = OCV(SOC) - R0*I - Vp
 * 雅可比 H = [dOCV/dSOC, -1]
 */
#include "ekf_soc.h"

#include <math.h>
#include <string.h>

static float clampf(float x, float lo, float hi)
{
    return x < lo ? lo : (x > hi ? hi : x);
}

static float ocv_derivative(const bms_model_t *m, float soc)
{
    float s = clampf(soc, 0.0f, 1.0f) * 20.0f;
    int i = (int)s;
    if (i >= 20) return 0.0f;
    return (m->ocv_table[i + 1] - m->ocv_table[i]) * 20.0f;
}

void ekf_init(ekf_soc_t *ekf, const bms_model_t *model, float dt_s,
              float soc0, float q_soc, float q_polar, float r_volt)
{
    ekf->model = *model;
    ekf->dt = dt_s;
    ekf->x.soc = clampf(soc0, 0.0f, 1.0f);
    ekf->x.v_polar = 0.0f;
    ekf->x.v_terminal = bms_ocv(model, ekf->x.soc);
    memset(ekf->P, 0, sizeof(ekf->P));
    ekf->P[0][0] = 1e-4f;        /* 初始 SOC 方差 */
    ekf->P[1][1] = 1e-4f;
    ekf->Q[0] = q_soc;
    ekf->Q[1] = q_polar;
    ekf->R = r_volt;
    ekf->initialized = true;
}

float ekf_step(ekf_soc_t *ekf, float current_a, float v_meas)
{
    if (!ekf->initialized) {
        return 0.0f;
    }
    const bms_model_t *m = &ekf->model;
    float dt = ekf->dt;

    /* ---- 1. 状态预测 ---- */
    float tau = m->r1 * m->c1;
    float a = (tau > 1e-6f) ? expf(-dt / tau) : 0.0f;
    float soc_pred = clampf(ekf->x.soc - current_a * dt / (3600.0f * m->capacity_ah), 0.0f, 1.0f);
    float vp_pred = a * ekf->x.v_polar + m->r1 * (1.0f - a) * current_a;

    /* ---- 2. 协方差预测：F = [[1, 0], [0, a]] ---- */
    float p00 = ekf->P[0][0] + ekf->Q[0];
    float p01 = ekf->P[0][1];
    float p11 = a * a * ekf->P[1][1] + ekf->Q[1];
    float p10 = a * ekf->P[1][0];
    ekf->P[0][0] = p00; ekf->P[0][1] = p01;
    ekf->P[1][0] = p10; ekf->P[1][1] = p11;

    /* ---- 3. 量测更新：H = [dOCV/dSOC, -1] ---- */
    float h0 = ocv_derivative(m, soc_pred);
    float h1 = -1.0f;
    /* S = H P H^T + R */
    float S = h0 * h0 * p00 + 2.0f * h0 * h1 * p01 + h1 * h1 * p11 + ekf->R;
    if (fabsf(S) < 1e-9f) {
        ekf->x.soc = soc_pred;
        ekf->x.v_polar = vp_pred;
        return soc_pred;
    }

    /* 预测端电压与量测残差 */
    float v_pred = bms_ocv(m, soc_pred) - m->r0 * current_a - vp_pred;
    float y = v_meas - v_pred;

    /* K = P H^T / S */
    float k0 = (h0 * p00 + h1 * p01) / S;
    float k1 = (h0 * p10 + h1 * p11) / S;

    /* x = x + K*y */
    ekf->x.soc = clampf(soc_pred + k0 * y, 0.0f, 1.0f);
    ekf->x.v_polar = vp_pred + k1 * y;
    ekf->x.v_terminal = v_pred;

    /* P = (I - K H) P，用 Joseph 形式保证对称正定 */
    float i00 = 1.0f - k0 * h0;
    float i01 = -k0 * h1;
    float i10 = -k1 * h0;
    float i11 = 1.0f - k1 * h1;
    float n00 = i00 * i00 * p00 + i00 * i01 * p10 + i01 * i10 * p00 + i01 * i11 * p10;
    float n01 = i00 * i00 * p01 + i00 * i01 * p11 + i01 * i10 * p01 + i01 * i11 * p11;
    float n10 = i10 * i00 * p00 + i10 * i01 * p10 + i11 * i10 * p00 + i11 * i11 * p10;
    float n11 = i10 * i00 * p01 + i10 * i01 * p11 + i11 * i10 * p01 + i11 * i11 * p11;
    ekf->P[0][0] = n00; ekf->P[0][1] = n01;
    ekf->P[1][0] = n10; ekf->P[1][1] = n11;

    return ekf->x.soc;
}

void ekf_snapshot(const ekf_soc_t *ekf, ekf_snapshot_t *out)
{
    out->soc = ekf->x.soc;
    out->soc_percent = ekf->x.soc * 100.0f;
    out->v_polar = ekf->x.v_polar;
    out->v_terminal = ekf->x.v_terminal;
    out->r0_mohm = ekf->model.r0 * 1000.0f;
}
