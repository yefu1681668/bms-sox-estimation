/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    bms_model.h
 * @brief   一阶 Thevenin 等效电路模型：端电压预测与参数标定接口
 */
#ifndef BMS_MODEL_H_
#define BMS_MODEL_H_

#include <stdbool.h>
#include <stdint.h>

/* 电池模型参数：一阶 RC，R0 为欧姆内阻，R1/C1 为极化支路。 */
typedef struct {
    float r0;               /* 欧姆内阻 Ω */
    float r1;               /* 极化电阻 Ω */
    float c1;               /* 极化电容 F */
    float capacity_ah;      /* 额定容量 Ah */
    float ocv_table[21];    /* OCV-SOC 查表，SOC 从 0 到 1，步长 0.05 */
} bms_model_t;

/* 运行状态：SOC、极化电压、端电压。 */
typedef struct {
    float soc;
    float v_polar;
    float v_terminal;
} bms_state_t;

/* 线性插值查 OCV。soc 自动裁剪到 [0,1]。 */
float bms_ocv(const bms_model_t *model, float soc);

/* 一阶 RC 离散化预测端电压，dt 单位为秒，电流放电为正。 */
float bms_predict_terminal(const bms_model_t *model, bms_state_t *state,
                           float current_a, float dt_s);

/* 用典型参数初始化模型（演示用，实际需标定）。 */
void bms_model_default(bms_model_t *model);

#endif /* BMS_MODEL_H_ */
