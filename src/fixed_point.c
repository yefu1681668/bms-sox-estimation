/*
 * 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
 * @file    fixed_point.c
 * @brief   Q 格式定点化工具实现
 */
#include "fixed_point.h"

#include <math.h>

q15_t float_to_q15(float x)
{
    if (x >= 1.0f) return Q15_ONE;
    if (x <= -1.0f) return (q15_t)(-Q15_ONE);
    return (q15_t)lroundf(x * (float)Q15_ONE);
}

float q15_to_float(q15_t x)
{
    return (float)x / (float)Q15_ONE;
}

q15_t q15_mul(q15_t a, q15_t b)
{
    /* 两 Q15 相乘得 Q30，右移 15 位回 Q15，舍入到最近。 */
    q31_t prod = (q31_t)a * (q31_t)b;
    q31_t rounded = (prod >= 0) ? (prod + 16384) : (prod - 16384);
    q31_t result = rounded >> 15;
    if (result > Q15_ONE) result = Q15_ONE;
    if (result < -Q15_ONE) result = -Q15_ONE;
    return (q15_t)result;
}

q15_t q15_add_sat(q15_t a, q15_t b)
{
    q31_t sum = (q31_t)a + (q31_t)b;
    if (sum > Q15_ONE) return Q15_ONE;
    if (sum < -Q15_ONE) return (q15_t)(-Q15_ONE);
    return (q15_t)sum;
}

q15_t soc_to_q15(float soc)
{
    if (soc <= 0.0f) return 0;
    if (soc >= 1.0f) return Q15_ONE;
    return (q15_t)lroundf(soc * (float)Q15_ONE);
}
