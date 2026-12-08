/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    bms_model.c
 * @brief   一阶 Thevenin 模型实现
 */
#include "bms_model.h"

#include <string.h>

/* 默认 OCV-SOC 曲线（磷酸铁锂，20 点，演示用，实际需标定）。 */
static const float kDefaultOcv[21] = {
    2.80f, 3.05f, 3.18f, 3.24f, 3.28f,
    3.31f, 3.33f, 3.35f, 3.37f, 3.39f,
    3.41f, 3.43f, 3.45f, 3.48f, 3.52f,
    3.57f, 3.63f, 3.70f, 3.80f, 3.90f,
    4.10f
};

static float clampf(float x, float lo, float hi)
{
    return x < lo ? lo : (x > hi ? hi : x);
}

void bms_model_default(bms_model_t *model)
{
    memset(model, 0, sizeof(*model));
    model->r0 = 0.012f;          /* 12 mΩ */
    model->r1 = 0.008f;          /* 8 mΩ */
    model->c1 = 2400.0f;         /* F */
    model->capacity_ah = 50.0f;
    memcpy(model->ocv_table, kDefaultOcv, sizeof(kDefaultOcv));
}

float bms_ocv(const bms_model_t *model, float soc)
{
    float s = clampf(soc, 0.0f, 1.0f) * 20.0f;
    int i = (int)s;
    if (i >= 20) {
        return model->ocv_table[20];
    }
    float frac = s - (float)i;
    return model->ocv_table[i] + frac * (model->ocv_table[i + 1] - model->ocv_table[i]);
}

float bms_predict_terminal(const bms_model_t *model, bms_state_t *state,
                           float current_a, float dt_s)
{
    /* 极化电压一阶惯性：dVp/dt = -Vp/(R1*C1) + I/C1。 */
    float tau = model->r1 * model->c1;
    float decay = (tau > 1e-6f) ? (1.0f - dt_s / tau) : 0.0f;
    if (decay < 0.0f) decay = 0.0f;
    if (decay > 1.0f) decay = 1.0f;
    state->v_polar = decay * state->v_polar + (model->r1 * (1.0f - decay)) * current_a;

    /* 库仑计数更新 SOC：放电为正，SOC 下降。 */
    float dq = current_a * dt_s / 3600.0f;
    state->soc = clampf(state->soc - dq / model->capacity_ah, 0.0f, 1.0f);

    /* 端电压 = OCV - 欧姆压降 - 极化压降（放电时为正压降）。 */
    float ocv = bms_ocv(model, state->soc);
    state->v_terminal = ocv - model->r0 * current_a - state->v_polar;
    return state->v_terminal;
}
