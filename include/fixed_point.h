/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    fixed_point.h
 * @brief   浮点模型定点化工具：Q 格式转换、饱和运算，用于 MCU 部署
 */
#ifndef FIXED_POINT_H_
#define FIXED_POINT_H_

#include <stdint.h>

/* Q15 定点：1 位符号 + 15 位小数，表示范围 [-1, 1)。 */
typedef int16_t q15_t;
/* Q31 定点：用于更高精度的中间累加。 */
typedef int32_t q31_t;

#define Q15_ONE  32767
#define Q15_HALF 16384

/* float <-> Q15，带饱和保护。 */
q15_t  float_to_q15(float x);
float  q15_to_float(q15_t x);

/* Q15 乘法，结果仍为 Q15（内部用 Q31 中间量防溢出）。 */
q15_t q15_mul(q15_t a, q15_t b);

/* Q15 饱和加法，防止累加溢出。 */
q15_t q15_add_sat(q15_t a, q15_t b);

/* 把 [0,1] 的 SOC 量化为 Q15。 */
q15_t soc_to_q15(float soc);

#endif /* FIXED_POINT_H_ */
