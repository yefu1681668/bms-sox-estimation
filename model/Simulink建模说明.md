# Simulink 模型结构与代码生成说明

## 模型分层

```
BMS_Estimation.slx
├── Battery_Plant/          被控对象：一阶 Thevenin 电路，仿真电压输出
│   ├── OCV_LUT             21 点查表（Simulink Lookup Table）
│   ├── RC_Polarization     Transfer Fcn：1/(R1*C1*s + 1)
│   └── Coulomb_Counter     SOC 积分器
├── EKF_Subsystem/          扩展卡尔曼滤波
│   ├── Predict             MATLAB Function 实现状态预测
│   ├── Jacobian_H          MATLAB Function 计算 ∂OCV/∂SOC
│   └── Update              MATLAB Function 实现量测更新
├── UKF_Subsystem/          无迹卡尔曼滤波
│   ├── Sigma_Points        生成 2n+1 个 sigma 点
│   ├── Unscented_Transform 非线性传播与加权
│   └── Covariance_Update   量测更新
└── FixedPoint_Convert/     Q15 量化与饱和模块
```

## 关键配置

- 求解器：`ode4 (Runge-Kutta)`，固定步长 1s（与 BMS 采样周期一致）
- 定点化：Fixed-Point Designer，SOC 用 `fixdt(0,16,15)`，电压用 `sfix16_En10`
- 代码生成：Embedded Coder，目标 `ert.tlc`，关闭 `Support floating-point numbers` 以强制定点
- 信号日志：SOC 真值、EKF 估计、UKF 估计、端电压量测，导出到 workspace 供脚本分析

## 参数标定流程

1. 在 Simulink 中用实测 HPPC 数据拟合 R0/R1/C1 与 OCV-SOC 曲线
2. Fixed-Point Designer 做定点仿真，对比浮点与定点 RMSE
3. Embedded Coder 生成 C 代码，替换 `src/` 中对应函数
4. 边缘侧运行，云端回标参数后更新模型，形成闭环

## 与 C 代码的对应

| Simulink 模块 | C 实现 |
| --- | --- |
| Battery_Plant | `src/bms_model.c` |
| EKF_Subsystem | `src/ekf_soc.c` |
| UKF_Subsystem | `src/ukf_soc.c` |
| FixedPoint_Convert | `src/fixed_point.c` |

> 模型文件（.slx）因体积与工具链依赖未随仓库分发，目录内文档描述模型结构与代码生成配置，C 代码为等价实现。
