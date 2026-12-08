/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    ekf_soc.h
 * @brief   扩展卡尔曼滤波（EKF）SOC 估算器，状态量 [SOC, 极化电压]
 */
#ifndef EKF_SOC_H_
#define EKF_SOC_H_

#include <stdbool.h>
#include <stdint.h>

#include "bms_model.h"

#define EKF_STATE_DIM   2u
#define EKF_MEAS_DIM    1u

typedef struct {
    bms_model_t model;
    bms_state_t x;              /* 状态估计值 */
    float P[EKF_STATE_DIM][EKF_STATE_DIM];   /* 状态协方差 */
    float Q[EKF_STATE_DIM];     /* 过程噪声（对角） */
    float R;                    /* 量测噪声（电压） */
    float dt;                   /* 采样周期，秒 */
    bool  initialized;
} ekf_soc_t;

void ekf_init(ekf_soc_t *ekf, const bms_model_t *model, float dt_s,
              float soc0, float q_soc, float q_polar, float r_volt);

/* 单步 EKF：输入电流（放电为正）与实测端电压，返回更新后的 SOC。 */
float ekf_step(ekf_soc_t *ekf, float current_a, float v_meas);

/* 供云边协同上报的状态快照。 */
typedef struct {
    float soc;
    float soc_percent;
    float v_polar;
    float v_terminal;
    float r0_mohm;
} ekf_snapshot_t;

void ekf_snapshot(const ekf_soc_t *ekf, ekf_snapshot_t *out);

#endif /* EKF_SOC_H_ */
