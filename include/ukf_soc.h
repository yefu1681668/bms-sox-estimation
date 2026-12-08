/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    ukf_soc.h
 * @brief   无迹卡尔曼滤波（UKF）SOC 估算，用于与 EKF 做精度对比
 */
#ifndef UKF_SOC_H_
#define UKF_SOC_H_

#include <stdbool.h>
#include <stdint.h>

#include "bms_model.h"

#define UKF_STATE_DIM   2u
#define UKF_SIGMA_COUNT 5u     /* 2n+1，n=2 */

typedef struct {
    bms_model_t model;
    bms_state_t x;
    float P[UKF_STATE_DIM][UKF_STATE_DIM];
    float Q[UKF_STATE_DIM];
    float R;
    float dt;
    float alpha;               /* sigma 点分布尺度，通常 1e-3 */
    float beta;                /* 高斯分布取 2 */
    float kappa;               /* 通常 0 */
    bool  initialized;
} ukf_soc_t;

void ukf_init(ukf_soc_t *ukf, const bms_model_t *model, float dt_s,
              float soc0, float q_soc, float q_polar, float r_volt);

/* 单步 UKF 更新，返回 SOC。 */
float ukf_step(ukf_soc_t *ukf, float current_a, float v_meas);

#endif /* UKF_SOC_H_ */
