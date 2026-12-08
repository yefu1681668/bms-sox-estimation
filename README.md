# 高精度 BMS 核心 SOX 估算与云边协同算法工程化部署系统

> 个人独立项目 · 2026.09 — 2026.11 · MATLAB/Simulink 建模 → 定点化 → MCU 部署 → 云端协同

面向电池管理系统的状态估算工程化链路：从一阶 Thevenin 等效电路建模出发，在 Simulink 中完成 EKF/UKF 算法建模与仿真，经定点化后生成 C 代码部署到 MCU，边缘侧通过串口/CAN 上报状态，云端做数据汇聚与参数回标。

## 技术栈

`C/C++` · `EKF` · `UKF` · `MATLAB/Simulink` · `Embedded Coder` · `Fixed-Point Designer` · `STM32H747` · `Qt` · `OpenCV`

## 算法链路

```
实测电压/电流 ──> [边缘 MCU] ── EKF/UKF 在线估算 ──> SOC / SOH / SOP
                       │
                       ├─ 定点化 Q15 运算（替换浮点，提升 MCU 效率）
                       └─ CAN/串口上报 ──> [云端] ── 数据汇聚 / 参数标定 ──> 回写模型参数
```

## 数学模型

一阶 Thevenin 等效电路：

- 状态方程（极化电压）：`dVp/dt = -Vp/(R1·C1) + I/C1`
- 库仑计数：`SOC_k = SOC_{k-1} - I·dt/(3600·Cap)`
- 观测方程：`Vt = OCV(SOC) - R0·I - Vp`

OCV-SOC 曲线用 21 点查表 + 线性插值，覆盖 0~100% SOC。

### EKF（扩展卡尔曼滤波）

对观测方程做一阶泰勒线性化，雅可比 `H = [∂OCV/∂SOC, -1]`。每步执行预测 → 协方差更新 → 量测更新 → Joseph 形式协方差校正，保证对称正定。

### UKF（无迹卡尔曼滤波）

用 5 个对称 sigma 点（2n+1，n=2）经非线性函数传播，避免雅可比线性化误差。权重 `Wm0/Wc0` 由 `alpha=1e-3, beta=2, kappa=0` 计算。在 OCV 曲线强非线性的低 SOC 区段精度优于 EKF。

## 定点化部署

`fixed_point.h/.c` 提供 Q15 工具：float↔Q15 转换带饱和保护、Q15 乘法用 Q31 中间量防溢出、饱和加法。Simulink 模型中用 Fixed-Point Designer 做定点仿真，对比浮点与定点误差后固化到 C 代码。

| 格式 | 位宽 | 范围 |
| --- | --- | --- |
| Q15 | 16 bit | [-1, 1) |
| Q31 | 32 bit | 中间累加 |

## 验证结果

`test/verify_estimators.py` 用纯 Python 复刻 C 版算法，生成 1200 步工况（20A→10A→0A），叠加 3mV 量测噪声，对比真值：

| 估算器 | RMSE |
| --- | --- |
| EKF | 0.158 %SOC |
| UKF | 0.060 %SOC |

> 说明：以上为**仿真验证**结果（模型在环），非实车数据。SOC 真值从 79.99% 下降到 73.33%（Δ=6.66%）。

## 目录结构

```
include/     bms_model.h / ekf_soc.h / ukf_soc.h / fixed_point.h
src/         bms_model.c / ekf_soc.c / ukf_soc.c / fixed_point.c
model/       Simulink 模型说明与参数配置
test/        verify_estimators.py   纯 Python 算法验证（无第三方依赖）
docs/        建模与部署说明
```

## 运行验证

```bash
python test/verify_estimators.py
```

输出 EKF/UKF 的 RMSE，断言误差均小于 2% SOC。

## 云边协同

边缘侧（STM32H747）运行定点化估算，通过 CAN/串口上报 `ekf_snapshot_t` 快照（SOC、极化电压、端电压、内阻）；云端汇聚历史数据，定期回标 OCV 曲线与内阻参数，形成"模型-部署-标定"闭环。Qt 上位机用于实时曲线显示与参数下发。
