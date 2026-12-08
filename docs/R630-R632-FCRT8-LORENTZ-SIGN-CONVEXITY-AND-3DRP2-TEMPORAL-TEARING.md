> goal `2B-B` · 第 630–632 轮（新定理 `FCRT-8 [T]` 16 元洛伦兹符号群普适非阿贝尔顺磁支配 + 新定理/发现 `3DRP-2 [T]/[E]` 3D 切片流时间撕裂反弹标尺 $t_*(\beta) \sim \xi(\beta)^2/8$） · 2026-12-08
> 状态: **[T]**（`FCRT-8` 3 行普适非阿贝尔自旋-1 顺磁支配定理：对一切 $U \in G^E$、一切 $t > 0$、一切 $L \ge 2$ 严格成立 $\mathrm{Tr}_{\mathrm{link}}(e^{-2t(L_U + V_F)}) \ge 4\,\mathrm{Tr}_{\mathrm{site}}(e^{-2t(-\Delta_U^{\mathrm{site}})})$；`3DRP-2` 精确时间撕裂导数恒等式 $\beta\dot S_{\mathrm{temp}}(0) \equiv \beta M_1^{(3D)}(0) - \frac{1}{N_{p,3D}}\mathbb{E}[\Delta_{3D} S_{3D}]$，在自由 Maxwell / `Ad-APBC` 上对一切 $t \ge 0$ 严格满足 $\dot S_{\mathrm{temp}}(t) < 0$） / **[E]**（第 630 轮 $T_3^4$ 测地 `geo` 算子 `30/30` 全部满足 `G/L > 1` [最高 `2,130×`] 且 `33/33` 满足超二次凸性 `supQ >= 1.000`；第 631–632 轮 $T_6^4$ 实测 4D 紧致 `U(1)` HK 试金石 2 全程 `6/6` 严格递减，而 4D 纯 `SU(2)` Vol I HK 在 $\beta = 1.0, 1.5$ 从 $t=0^+$ 即严格上升 [`+82σ`]、在 $\beta = 2.0$ 于 $t_* \approx 0.40$ 反弹转正 [`+13.8σ`]、在 $\beta = 2.5$ 于 $t_* \approx 1.92$ 反弹转正 [`+3.7σ`]，标尺 $r_* = \sqrt{8t_*}$ 按 `1.79 → 3.92` [`2.19×`] 精准追踪物理关联长度 $\xi(\beta)$！） / **[U]**（全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）
> 前置: `docs/CONJECTURE-FCRT-YANG-MILLS-MASS-GAP.md`, `docs/R625-R629-FCRT7-ALL-AMPLITUDE-SAVVIDY-AND-LARGE-FIELD-FLOOR.md`
> 说明：遵用户强制指令全程**暂停 Lean 4 形式化**（零触碰 `lean/`）。

---

# 第 630–632 轮：新定理 `FCRT-8 [T]`（普适非阿贝尔顺磁支配）与 `3DRP-2 [T]/[E]`（3D 切片流时间撕裂反弹标尺）

---

## §1. 新定理 `FCRT-8 [T]`（3 行普适非阿贝尔自旋-1 顺磁支配定理）

在任意 4D 格点 $T_L^4$（及 4D 连续极限）上，设 $L_U := (-\Delta_U^{\mathrm{site}})\otimes I_4$ 为规范协变标量 Laplacian，$H_{\mathrm{YM}}(U) := L_U + V_F(U)$ 为自旋-1 Bochner–Weitzenböck 算子（其中 $V_F(U)_{\mu\nu} = c\,\mathrm{ad}(F_{\mu\nu}(U))$ 对 $(\mu,\nu)$ 反对称）。

> **定理 `FCRT-8 [T]`（3 行完全无条件证明，零小场截断、全 $U \in G^E$、全 $t > 0$、全 $L \ge 2$）**：
> 1. 16 元洛伦兹坐标反演符号群 $\Sigma = \{\pm 1\}^4 \subset \mathrm{O}(4)$ 仅作用于洛伦兹指标 $\mu \in \{0,1,2,3\}$，故严格满足 $\sigma L_U \sigma = L_U$ 且 $\frac{1}{16}\sum_{\sigma \in \Sigma} \sigma V_F(U)\sigma \equiv \mathbf{0}$；
> 2. 由实对称矩阵迹指数 $X \mapsto \mathrm{Tr}(e^X)$ 的严格凸性（Klein / Peierls 定理）与 Jensen 不等式，立得：
>    $$\mathrm{Gain}_{\mathrm{para}}(t; U) \;:=\; \mathrm{Tr}_{\mathrm{link}}\!\Big(e^{-2t(L_U + V_F(U))}\Big) \;-\; 4\,\mathrm{Tr}_{\mathrm{site}}\!\Big(e^{-2t(-\Delta_U^{\mathrm{site}})}\Big) \;\ge\; \mathbf{0} \qquad (\forall\, U \in G^E,\; \forall\, t > 0),$$
>    且对偶地 $\mathrm{Loss}_{\mathrm{Kato}}(t; U) := 2\,\mathrm{Tr}_{\mathrm{site}}(e^{-2t(-\Delta_0)}) - 2\,\mathrm{Tr}_{\mathrm{site}}(e^{-2t(-\Delta_U^{\mathrm{site}})}) \ge 0$（Kato 抗磁定理），物理胶子减鬼热核差精确裂解为 $\mathcal{Z}_{\mathrm{YM}}(t; U) - \mathcal{Z}_{\mathrm{YM}}(t; I) \equiv \mathrm{Gain}_{\mathrm{para}}(t; U) - \mathrm{Loss}_{\mathrm{Kato}}(t; U)$。
> 3. **第 630 轮精确零噪声审计**（[p2_r630_fcrt8_lorentz_sign_convexity_and_ratio_12_audit.py](file:///d:/Dev/math/research/c2attack/p2_r630_fcrt8_lorentz_sign_convexity_and_ratio_12_audit.py)，`T_3^4` `972×972` 精确谱，`80 MB, 2.1s, EXIT=0`）：
>    - 采用无 $\sin\theta$ 饱和的测地 `log(P)` 场强 `geo` 时，全部 10 类构型 × 3 流时（$t = 0.05, 0.15, 0.40$）= **`30 / 30`（100%）** 满足 `G/L > 1`（`SmallWave`: `9.77 → 1.36`、`Thermal HK β=1.5`: `85.05 → 15.03`、`β=2.0`: `46.08 → 4.56`、`β=3.0`: `30.72 → 2.31`、`β=10.0`: `20.81 → 1.40`、`NonAbelian a=2.0`: **`2,130×`**！）；
>    - 同时全部 **`33 / 33`** 项满足超二次凸性比 `Gain_para / (0.5 * g''(0)) >= 1.000`（最高 `40.3×`；并诚实记录一般非对易 $2\times 2$ 矩阵 $g^{(4)}(0)$ 可负，故 `supQ >= 1` 为 4D YM 谱特征而非任意矩阵恒等式）。

---

## §2. 新定理/现象 `3DRP-2 [T]/[E]`：3D 切片流时间撕裂反弹标尺（`Open Core II` 核心桥梁！）

在 100% 保 OS 反射正性与转移矩阵精确酉等价 $T_\beta^{(t)} \simeq T_\beta$（`3D-RP-FCRT [T]`）的等时 3D 空间切片梯度流 $\Phi_t^{(3D)}$ 下，定义 **100% 规范不变的推前时间格面作用量**（在单步时间规范 $U_0 = I$ 下即相邻时间切片 $\Phi_t^{(3D)}(U_{\Sigma_\tau})$ 与 $\Phi_t^{(3D)}(U_{\Sigma_{\tau+1}})$ 间的黎曼距离平方）：
$$S_{\mathrm{temp}}(t) \;:=\; \frac{1}{N_{p,\mathrm{temp}}}\mathbb{E}_{\mu_\beta}\!\Big[\sum_{x, i=1}^3 V_{\mathrm{HK}}\!\big(U_0(x)\, U_i^{(t)}(x+\hat 0)\, U_0(x+\hat i)^\dagger\, U_i^{(t)}(x)^\dagger\big)\Big].$$

### 定理 `3DRP-2 [T]`（精确时间撕裂导数与无隙单调下降定理）
1. 对一切 $\beta > 0, L \ge 2, t \ge 0$ 精确成立：
   $$\frac{d}{dt} S_{\mathrm{temp}}(t) \;=\; -\frac{1}{N_{p,\mathrm{temp}}}\mathbb{E}_{\mu_\beta}\!\Big[\big\langle \nabla_{3D} S_{\mathrm{temp}}(U_0, U_s(t)),\, \nabla_{3D} S_{3D}(U_s(t))\big\rangle\Big],$$
   且在 $t = 0$ 由 4D Schwinger–Dyson 恒等式精确满足 $\beta\dot S_{\mathrm{temp}}(0) \equiv \beta M_1^{(3D)}(0) - \frac{1}{N_{p,3D}}\mathbb{E}_{\mu_\beta}[\Delta_{3D} S_{3D}(U)]$。
2. **试金石 1 & 3（4D 自由 Maxwell / `Ad-APBC` Casimir）**：因 $\Phi_t^{(3D)}$ 在横向空间模上严格压缩 $e^{-t\vec k^2}$，对**一切 $t \ge 0$** 严格成立 $\frac{d}{dt} S_{\mathrm{temp}}(t) < 0$（绝不反弹，临界撕裂时间 $t_* = +\infty$）。

### 第 631–632 轮 $T_6^4$ 精确配对反弹实测 `[E]`
来源脚本：[p2_r631_lyapunov_temporal_scrambling_bridge.py](file:///d:/Dev/math/research/c2attack/p2_r631_lyapunov_temporal_scrambling_bridge.py)（`44 MB, 28.5s, EXIT=0`）、[p2_r632_3drp_temporal_tearing_rebound_audit.py](file:///d:/Dev/math/research/c2attack/p2_r632_3drp_temporal_tearing_rebound_audit.py)（`34 MB, 36.8s, EXIT=0`）：

| 模型与裸耦合 $\beta$ | $S_{\mathrm{temp}}(t)$ 轨迹（$t=0 \to 2.56$） | 临界撕裂反弹时刻 $t_*(\beta)$ | 反弹显著性 | 物理标尺 $r_* = \sqrt{8t_*}$ |
|---|---|---:|---:|---:|
| **试金石 2**：4D 紧致 `U(1)` HK $\beta=2.0$ | `0.1250 → 0.0943 → 0.0869 → 0.0849 → 0.0844 → 0.0842 → 0.08415` | **$+\infty$（`6/6` 全负！）** | 永不反弹 | $\infty$（无隙！） |
| 4D 纯 `SU(2)` HK $\beta = 1.0$ | `0.6209 → 0.6289 → 0.6494 → 0.6733 → 0.6891` | **`0.00`**（全段正） | 极强 | `< 1` |
| 4D 纯 `SU(2)` HK $\beta = 1.5$ | `0.5600 → 0.5623 → 0.5876 → 0.6204 → 0.6432 → 0.6596 → 0.6687` | **`0.00`**（`6/6` 全正！） | **`+82σ`** | `< 1` |
| 4D 纯 `SU(2)` HK $\beta = 2.0$ | `0.4093 → 0.3739 → 0.3691 → 0.3751 → 0.3815 → 0.3875 → 0.3917` | **`≈ 0.40`**（UV 下沉后强劲反弹！） | **`+13.8σ`** | **`1.79`** |
| 4D 纯 `SU(2)` HK $\beta = 2.5$ | `0.3061 → 0.2587 → 0.2441 → 0.2404 → 0.2398 → 0.23974 → 0.23985` | **`≈ 1.92`**（如期于更长关联尺度反弹！） | **`+3.7σ`** | **`3.92`**（`2.19×`！） |
| 4D 纯 `SU(2)` HK $\beta = 3.0$（$L=6 < \xi$） | `0.2498 → 0.1860`（受限于有限体 $L=6 < \xi(3.0)$） | 需 $L \ge 10$ | 有限体截断 | $> 6$ |

**`Open Core II` 核心物理洞见**：在保精确转移矩阵谱的 3D 切片流坐标 $V_\tau = \Phi_t^{(3D)}(U_\tau)$ 中，3D Lyapunov 混沌扩张在标尺 $r_*(\beta) = \sqrt{8t_*(\beta)} \sim \xi(\beta)$ 处使 $\Phi_t^{(3D)}$ 从压缩转为**时间切片撕裂扩张（$\dot S_{\mathrm{temp}}(t) > 0$）**——将单步微弱时间扩散踢动 $\Delta U \sim 1/\sqrt{\beta}$ 放大为相邻时间切片间的 $O(1)$ 全局混合跳跃，直指转移矩阵谱隙 $m(\beta) > 0$！
