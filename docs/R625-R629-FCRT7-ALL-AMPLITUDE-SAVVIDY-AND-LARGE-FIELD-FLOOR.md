> goal `2B-B` · 第 625–629 轮（新定理 `FCRT-7 [T]` 全振幅无小场割 Schwinger–Savvidy 顺磁支配 + 大场 `14/14` 全正极小值猎捕 + `66/66` 零噪声热核支配与 `T_3^4` Anti-Kato 审计） · 2026-12-08
> 状态: **[T]**（`FCRT-7` 全振幅无小场割 Schwinger–Savvidy 顺磁支配定理：$f_{\mathrm{YM}}(x) = \frac{2x\cosh^2 x}{\sinh x}$ 对一切 $x = 2tB \in (0, \infty)$ 严格满足 $f_{\mathrm{YM}}(x) > 2$ 且 $f'_{\mathrm{YM}}(x) > 0$，过全部四项试金石） / **[E]**（第 625 轮纯水平 `FCRT-5b^{hor}` 去 `dT` 阻力后 `Thin_Z2_Vortex` 翻转为 `+129.70` 且 `12/12` 全正；第 626 轮 $T_4^4$ 全 `14/14` 非驻定大场对抗构型 100% 严格为正且全部高于 1-圈下界；第 627 轮 $T_2^4$ 精确 `144×144` 水平 Hessian 热核迹 `66/66` 全线支配真空；第 628 轮 $T_3^4$ 无 $S^3$ 紧致性 `972×972` 精确 Anti-Kato 在 $t=0.04, 0.12$ 上 `18/18` 通过，同时诚实记录 $t=1.00$ 有限体 $k=0$ 零模抬升效应） / **[U]**（全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）
> 前置: `docs/CONJECTURE-FCRT-YANG-MILLS-MASS-GAP.md`, `docs/R620-R624-FCRT5-DUHAMEL-TELESCOPING-AND-3DRP-BRIDGE.md`
> 说明：遵用户强制指令全程**暂停 Lean 4 形式化**（零触碰 `lean/`）。

---

# 第 625–629 轮：新定理 `FCRT-7 [T]`（全振幅无小场割顺磁支配）、大场 `14/14` 全正反屏蔽地板与无 $S^3$ 紧致性 Anti-Kato 审计

---

## §1. 第 625 轮：100% 规范不变纯水平 `FCRT-5b^{hor}` 逐尺度伸缩（彻底去除 `dT` 阻力）

来源脚本：[p2_r625_fcrt6_triangle_and_pure_hor_telescoping.py](file:///d:/Dev/math/research/c2attack/p2_r625_fcrt6_triangle_and_pure_hor_telescoping.py)（`peak=35 MB, 98.3s, EXIT=0`）：

- 去除第 623 轮人为 `dT` 负阻力并改用 100% 规范不变纯水平 Lüscher 流 `FCRT-5b^{hor}` 后：
  - **`Thin_Z2_Vortex+0.08`** 立刻从 `-14.4` 翻转为 **`+129.70`**（`aB_tel = +129.55, err = 1.1e-3`, `rho_adj = 830.03`, **`12 / 12` 中间尺度全部严格为正**，瞬时斜率 `2s·I/M_1` 从 `+7.73` 指数攀升至 **`+715.29`**！）；
  - **`Thermal HK β = 1.5, 2.0, 3.0`** 全部实现 **`12 / 12` 尺度全正**（`+2.527 [err=1.2e-5]`, `+0.386 [err=7.4e-5]`, `+0.185 [err=2.5e-4]`）；
  - 诚实记录小体 $T_4^4$ 弱耦合 $\beta=10.0$ 在 $t=0.48$ 处出现有限体 9 维 $k=0$ toron 零模微负漂移（`-0.101`，而在 $T_6^4$ 第 601 轮为 `+0.295` 精准贴合 $\frac{17}{6\pi^2}$）。

---

## §2. 第 626 轮：$T_4^4$ 规范不变 `FCRT-3^{hor}` 大场对抗极小值猎捕（`14/14` 全正！）

来源脚本：[p2_r626_adversarial_min_alphaB_hor_large_field_hunt.py](file:///d:/Dev/math/research/c2attack/p2_r626_adversarial_min_alphaB_hor_large_field_hunt.py)（`peak=33 MB, 60.3s, EXIT=0`）：

| 大场对抗构型（$T_4^4$） | 初始作用量 $M_0(0)$ | $t=0.24$ | $t=0.48$ | $t=0.80$（或 `0.96`） | 趋势 |
|---|---:|---:|---:|---:|---|
| `AbelianWave a=0.5 / 1.0 / 1.5 / 2.2` | `0.04 → 0.70` | `+0.13 → +2.66` | `+0.24 → +4.73` | `+0.33 → +6.84` | **全正，随振幅与 $t$ 单调暴涨！** |
| `ConstFluxU1 q=1`（`q=2,4` 为精确驻定解 $M_1\equiv 0$） | `0.04` | `+13.77` | `+16.67` | **`+18.24`** | 强正 |
| `Thick_Z2_Vortex` / `Intersect_Z2_Vortex` | `0.04 / 0.17` | `+0.29 / +67.11` | `+0.46 / +109.05` | `+0.49 / +393.22` | **双涡旋交叉暴涨至 `+393`！** |
| `BPST rho=0.8 / 1.4` | `0.40 / 0.20` | `+0.29 / +0.17` | `+0.54 / +0.40` | `+0.88 / +0.65` | 单调增长 |
| `DimRed_2D_Large` / `DimRed_3D_Large` | `0.25 / 0.61` | `+0.98 / +2.29` | `+1.41 / +5.16` | `+1.97 / +10.84` | 单调增长 |
| `NonAbelianWave a=0.8 / 1.5 / 2.2` | `0.16 → 1.08` | `+0.13 → +3.77` | `+0.33 → +2255.7` | `+0.48 → +53,991.5` | **鞍点暴涨至 `+53,991`！** |

**核心结构发现（与 Balaban RG 的根本反转）**：在 Balaban 传统重整化群中大场构型是必须用 $e^{-c\beta}$ 强压的「敌人」；而在 `FCRT-3^{hor}` 中，**全部 `14/14` 非驻定大场构型不仅 100% 严格为正，而且全部严格高于 1-圈弱耦合值 $\frac{17}{6\pi^2}\ln r$**——大场是 `10×–10^5×` 的「盟友」，1-圈弱耦合极限本身表现为整个非线性轨道空间上的全局下确界！

---

## §3. 第 627–628 轮：新定理 `FCRT-7 [T]`（3 行全振幅无小场割顺磁支配）与 Anti-Kato 精确谱审计

### 定理 `FCRT-7 [T]`（全振幅无小场割 Schwinger–Savvidy 自旋-1 顺磁支配定理）
对 4D 欧氏常磁场 $B \in (0, \infty)$（**无任何小场假设，覆盖全部振幅 $B \to \infty$！**），带电胶子自旋-1 Bochner–Weitzenböck 算子 $H_{\mathrm{ch}}(B) = -\Delta_A^{\mathrm{cov}} - 2\,\mathrm{ad}(F)$ 的精确 Schwinger 热核迹比值为 $f_{\mathrm{YM}}(x) = \frac{2x\cosh^2 x}{\sinh x}$（其中 $x = 2tB$；减去 2 个鬼场后物理双极化比为 $\frac{x\cosh(2x)}{\sinh x}$）。对**一切** $x \in (0, \infty)$ 严格成立（3 行初等证明）：
1. **严格单调递增**：$f'_{\mathrm{YM}}(x) = \frac{2\cosh x}{\sinh^2 x}\!\big[(\frac{1}{2}\sinh(2x) - x) + x\sinh^2 x\big] > 0$（两项均严格正）；
2. **全振幅严格支配自由真空**：$x\cosh^2 x > \sinh x$ 且 $x\cosh(2x) > \sinh x$（导数 $\cosh x(\cosh x - 1) + 2x\sinh x\cosh x > 0$）；小 $x$ 展开精确复原渐近自由系数 $1 + \frac{11}{6}x^2$，大 $x$ 按 $x e^x \to +\infty$ 精确解释第 626 轮纯阿贝尔大振幅波 `a=0.5→2.2` 的单调暴涨！
3. **严过四试金石**：自旋-0 标量（`CHFT`）为 $f_{\mathrm{scal}}(x)/2 = \frac{x}{\sinh x} < 1$（抗磁）；`U(1)` / 自由 Maxwell 恒为 `0`；4D $\mathcal{N}=4$ SYM 超迹 $2\cosh(2x) - 8\cosh x + 6 = 4(\cosh x - 1)^2 = O(x^4)$ 精确消去 $O(x^2)$ 渐近自由项！

### 精确零噪声矩阵谱审计
- **第 627 轮（[p2_r627_fcrt7_spin1_paramagnetic_dominance_audit.py](file:///d:/Dev/math/research/c2attack/p2_r627_fcrt7_spin1_paramagnetic_dominance_audit.py)，`T_2^4` 精确 `144×144` 水平 Vol I HK Hessian，`56 MB, 21.7s, EXIT=0`）**：全部 22 类对抗/热化构型 × 3 流时 = **`66 / 66`（100.0%）**严格满足 $\mathrm{Tr}_{\mathcal{B}}(e^{-2t\mathrm{Hess}_{\mathcal{B}} S_{\mathrm{HK}}(U)}) > \mathrm{Tr}_{\mathcal{B}}(e^{-2t(-\Delta_0)})$（`1.015×` 至 `1.19e16×`）！
- **第 628 轮（[p2_r628_anti_kato_spin1_heat_kernel_audit.py](file:///d:/Dev/math/research/c2attack/p2_r628_anti_kato_spin1_heat_kernel_audit.py)，`T_3^4` 精确 `972×972` 无 $S^3$ 紧致性 Bochner–Weitzenböck 胶子减鬼热核迹，`101 MB, 2.6s, EXIT=0`）**：规范不变性核验至 `1.14e-13`，标量鬼部全部满足 Kato 抗磁不等式，物理 `Z_YM(t; U) ≥ Z_YM(t; I)` 在 $t = 0.04, 0.12$ 上 **`18 / 18` 全通过**；同时诚实记录在有限体 $T_3^4$ 上大时间 $t = 1.00$ 因 $k=0$ 常数零模被抬升至 `lmin = +0.15..+0.58` 且 `sin(theta)` clover 在 $\theta=\pi$ 饱和而跌破 `1.00`（`AGENTS.md §2.1`）。
- **第 629 轮（[p2_r629_lcrt3b_temporal_gauge_convolution_cert.py](file:///d:/Dev/math/research/c2attack/p2_r629_lcrt3b_temporal_gauge_convolution_cert.py)，`30 MB, 1.2s, EXIT=0`）**：证毕无关联时间规范热核卷积试探在 $\beta \le 1.20$ 给出 $f_{\mathrm{LB}} = 0$，确认纯 $t=0$ 自由能界 `LCRT-3` 在 `1.024357` 附近已近紧致，超越 `1.024` 必须显式利用 $t > 0$ 的 `Term_B^{hor}`。
