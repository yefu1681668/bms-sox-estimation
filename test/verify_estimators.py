#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统
边缘侧算法验证脚本：纯 Python 复刻 C 版 EKF/UKF，与真值对比并输出误差指标。

运行：python test/verify_estimators.py   （无第三方依赖）
"""
import math
import random

# ---- 一阶 Thevenin 模型参数（与 C 版 bms_model_default 一致）----
R0, R1, C1 = 0.012, 0.008, 2400.0
CAP_AH = 50.0
OCV = [2.80, 3.05, 3.18, 3.24, 3.28, 3.31, 3.33, 3.35, 3.37, 3.39,
       3.41, 3.43, 3.45, 3.48, 3.52, 3.57, 3.63, 3.70, 3.80, 3.90, 4.10]


def clamp(x, lo, hi):
    return lo if x < lo else (hi if x > hi else x)


def ocv(soc):
    s = clamp(soc, 0.0, 1.0) * 20.0
    i = min(int(s), 19)
    return OCV[i] + (s - i) * (OCV[i + 1] - OCV[i])


def ocv_grad(soc):
    s = clamp(soc, 0.0, 1.0) * 20.0
    i = min(int(s), 19)
    return (OCV[i + 1] - OCV[i]) * 20.0


def simulate(dt=1.0, steps=1200, soc0=0.8):
    """生成真值轨迹和带噪声的电压量测。"""
    rnd = random.Random(42)
    soc, vp = soc0, 0.0
    a = math.exp(-dt / (R1 * C1))
    truth, meas, currents = [], [], []
    for k in range(steps):
        current = 20.0 if k < 400 else (10.0 if k < 800 else 0.0)
        vp = a * vp + R1 * (1 - a) * current
        soc = clamp(soc - current * dt / (3600 * CAP_AH), 0.0, 1.0)
        vt = ocv(soc) - R0 * current - vp + rnd.gauss(0, 0.003)  # 3mV 量测噪声
        truth.append(soc)
        meas.append(vt)
        currents.append(current)
    return truth, meas, currents


class EKF:
    """扩展卡尔曼滤波，状态 [SOC, Vp]。"""
    def __init__(self, dt, soc0):
        self.dt = dt
        self.soc, self.vp = soc0, 0.0
        self.p00, self.p01, self.p11 = 1e-4, 0.0, 1e-4
        self.q0, self.q1 = 1e-6, 1e-5
        self.r = 0.003 ** 2
        self.a = math.exp(-dt / (R1 * C1))

    def step(self, current, vmeas):
        soc_pred = clamp(self.soc - current * self.dt / (3600 * CAP_AH), 0.0, 1.0)
        vp_pred = self.a * self.vp + R1 * (1 - self.a) * current
        p00 = self.p00 + self.q0
        p01 = self.p01
        p10 = self.a * self.p01
        p11 = self.a * self.a * self.p11 + self.q1
        h0, h1 = ocv_grad(soc_pred), -1.0
        v_pred = ocv(soc_pred) - R0 * current - vp_pred
        S = h0 * h0 * p00 + 2 * h0 * h1 * p01 + h1 * h1 * p11 + self.r
        if abs(S) > 1e-12:
            k0 = (h0 * p00 + h1 * p01) / S
            k1 = (h0 * p10 + h1 * p11) / S
            y = vmeas - v_pred
            self.soc = clamp(soc_pred + k0 * y, 0.0, 1.0)
            self.vp = vp_pred + k1 * y
            i00, i01 = 1 - k0 * h0, -k0 * h1
            i10, i11 = -k1 * h0, 1 - k1 * h1
            n00 = i00*i00*p00 + i00*i01*p10 + i01*i10*p00 + i01*i11*p10
            n01 = i00*i00*p01 + i00*i01*p11 + i01*i10*p01 + i01*i11*p11
            n10 = i10*i00*p00 + i10*i01*p10 + i11*i10*p00 + i11*i11*p10
            n11 = i10*i00*p01 + i10*i01*p11 + i11*i10*p01 + i11*i11*p11
            self.p00, self.p01, self.p11 = n00, n01, n11
        else:
            self.soc, self.vp = soc_pred, vp_pred
        return self.soc


class UKF:
    """无迹卡尔曼滤波，对称 sigma 点（2n+1=5）。"""
    def __init__(self, dt, soc0):
        self.dt = dt
        self.soc, self.vp = soc0, 0.0
        self.p00, self.p11 = 1e-4, 1e-4
        self.q0, self.q1 = 1e-6, 1e-5
        self.r = 0.003 ** 2
        self.a = math.exp(-dt / (R1 * C1))
        self.alpha, self.beta, self.kappa = 1e-3, 2.0, 0.0

    def _prop(self, s, vp, i):
        sp = clamp(s - i * self.dt / (3600 * CAP_AH), 0.0, 1.0)
        return sp, self.a * vp + R1 * (1 - self.a) * i

    def _obs(self, s, vp, i):
        return ocv(s) - R0 * i - vp

    def step(self, current, vmeas):
        n = 2
        c = self.alpha ** 2 * (n + self.kappa)
        lam = c - n
        wm0 = lam / c
        wc0 = wm0 + (1 - self.alpha ** 2 + self.beta)
        wi = 1.0 / (2 * c)
        p00, p11 = self.p00 + self.q0, self.p11 + self.q1
        d0, d1 = math.sqrt(c * p00), math.sqrt(c * p11)
        sig = [(self.soc, self.vp),
               (clamp(self.soc + d0, 0, 1), self.vp),
               (clamp(self.soc - d0, 0, 1), self.vp),
               (self.soc, self.vp + d1),
               (self.soc, self.vp - d1)]
        prop = [self._prop(s, v, current) for s, v in sig]
        obs = [self._obs(s, v, current) for s, v in prop]
        mean_s = wm0 * prop[0][0] + wi * sum(p[0] for p in prop[1:])
        mean_v = wm0 * prop[0][1] + wi * sum(p[1] for p in prop[1:])
        mean_z = wm0 * obs[0] + wi * sum(obs[1:])
        S = (wc0 * (obs[0] - mean_z) ** 2
             + wi * sum((o - mean_z) ** 2 for o in obs[1:]) + self.r)
        pxz_s = wc0 * (prop[0][0] - mean_s) * (obs[0] - mean_z)
        pxz_v = wc0 * (prop[0][1] - mean_v) * (obs[0] - mean_z)
        for j in range(1, 5):
            pxz_s += wi * (prop[j][0] - mean_s) * (obs[j] - mean_z)
            pxz_v += wi * (prop[j][1] - mean_v) * (obs[j] - mean_z)
        k0, k1 = (pxz_s / S, pxz_v / S) if abs(S) > 1e-12 else (0.0, 0.0)
        self.soc = clamp(mean_s + k0 * (vmeas - mean_z), 0.0, 1.0)
        self.vp = mean_v + k1 * (vmeas - mean_z)
        self.p00 = max(p00 - k0 * pxz_s, 1e-12)
        self.p11 = max(p11 - k1 * pxz_v, 1e-12)
        return self.soc


def rmse(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)) / len(a))


def main():
    truth, meas, currents = simulate()
    ekf, ukf = EKF(1.0, truth[0]), UKF(1.0, truth[0])
    e_est, u_est = [], []
    for c, v in zip(currents, meas):
        e_est.append(ekf.step(c, v))
        u_est.append(ukf.step(c, v))
    print(f"SOC 真值变化: {truth[0]*100:.2f}% -> {truth[-1]*100:.2f}% "
          f"(Δ={(truth[0]-truth[-1])*100:.2f}%)")
    print(f"EKF  RMSE = {rmse(e_est, truth)*100:.3f} %SOC")
    print(f"UKF  RMSE = {rmse(u_est, truth)*100:.3f} %SOC")
    assert rmse(e_est, truth) < 0.02, "EKF 精度不足"
    assert rmse(u_est, truth) < 0.02, "UKF 精度不足"
    print("算法验证通过：EKF/UKF SOC 估算误差均小于 2%")


if __name__ == "__main__":
    main()
