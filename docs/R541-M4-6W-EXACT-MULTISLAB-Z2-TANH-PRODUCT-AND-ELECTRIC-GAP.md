> goal `2B-B-nonperturbative-crossover` · 第 541 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-6w` 经 Lean 4 机证 + 数值核验全零违例；核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`）· 前置: `docs/R539-M4-6U-Z2-POLYAKOV-CORRELATOR-DUALITY-BOUND.md`, `docs/R540-M4-6V-EXACT-ALL-L-TWISTEATER-FOURIER-GAP-AND-CASIMIR.md`
> 无撤回项。

# 第 541 轮：`M4-6w [T]` — 4D `SU(2)` 多时间片精确 `ℤ₂` `\tanh`-乘积恒等式与全 `\beta_0 > 0` 有限空间体积电通量质量隙

## 1. 核心数学结论（全部 `[T]`）

在 4D `SU(2)` 开放时间柱面 `[0, T] \times T_{L_s}^3`（时间两端 `t = 0, T` 自由边界，空间周期 `T_{L_s}^3`）上，对时间片 `t = 0, \dots, T` 施加独立 `ℤ₂` 中心翻转 `\sigma_t \in \{\pm 1\}`（仅翻转超平面 `x_1 = L_s - 1` 的空间连键 `U_1(t, L_s - 1, x_2, x_3) \mapsto \sigma_t U_1`），令独立缝变量 `\tau_t := \sigma_t \sigma_{t+1} \in \{\pm 1\}`（`t = 0, \dots, T-1`），得到无任何近似的精确非微扰乘积表示：

1. **精确 `2^N` `ℤ₂` 多片轨道平均恒等式（`[T]`，Lean 4 机证）**：
   因 `(\sigma_1, \dots, \sigma_T) \leftrightarrow (\tau_0, \dots, \tau_{T-1}) \in \{\pm 1\}^T` 为 `2^T` 元双射，全部空间格面 `P_{jk}` 与非缝时间格面 100% 不变，仅 `T` 张不相交时间缝 `Q_{\mathrm{wall}}(t) = \sum_{x_2, x_3} P_{01}(t, L_s - 1, x_2, x_3)_0` 乘以 `\tau_t`，而基本 Polyakov 环乘积 `P_1(0) P_1(T)` 精确乘以 `\prod_{t=0}^{T-1} \tau_t`。利用 `Fintype.prod_sum` 精确求和得：
   $$\frac{\sum_{\tau \in \{\pm 1\}^N} \left(\prod_{b=0}^{N-1} \tau_b\right) \exp\!\left(\sum_{b=0}^{N-1} \tau_b h_b\right)}{\sum_{\tau \in \{\pm 1\}^N} \exp\!\left(\sum_{b=0}^{N-1} \tau_b h_b\right)} \;=\; \prod_{b=0}^{N-1} \tanh(h_b).$$
   因此对**一切 `\beta_0 > 0`、一切 `L_s \ge 1` 与一切 `T \ge 1`** 精确成立：
   $$\big\langle P_1(0) P_1(T) \big\rangle_{\mu_0} \;=\; \mathbb{E}_{\mu_0}\!\left[ P_1(0) P_1(T) \prod_{t=0}^{T-1} \tanh\!\big(\beta_0 Q_{\mathrm{wall}}(t)\big) \right].$$
   更一般地，对任意块厚 `\ell \ge 1` 与 `N` 块转移核 `K_\ell = T^\ell > 0`，精确成立块化多片恒等式（Part 2 实测 `abs_err \le 8.08 \times 10^{-18}`）：
   $$\big\langle O(0) O(N\ell) \big\rangle_{\mathrm{open}} \;=\; \mathbb{E}_{\mu_{\mathrm{bdry}}}\!\left[ O(u_0) O(u_N) \prod_{b=0}^{N-1} \tanh\!\left(\frac{\Delta F_\ell(u_b, u_{b+1})}{2}\right) \right].$$

2. **全 `\beta_0 > 0` 有限空间体积严格正电通量质量隙（`[T]`，Lean 4 机证）**：
   因 `|Q_{\mathrm{wall}}(t)| \le L_s^2` 逐点恒成立，令 `\Delta_e(\beta_0, L_s) := -\ln\tanh(\beta_0 L_s^2) > 0`，则对一切 `\beta_0 > 0, L_s \ge 1, T \ge 1` 逐点有：
   $$\left|\prod_{t=0}^{T-1} \tanh(\beta_0 Q_{\mathrm{wall}}(t))\right| \;\le\; \big(\tanh(\beta_0 L_s^2)\big)^T \;=\; e^{-\Delta_e(\beta_0, L_s)\, T},$$
   从而无条件推出全 `\beta_0 > 0` 有限空间体积指数衰减 `|\langle P_1(0) P_1(T)\rangle| \le e^{-\Delta_e(\beta_0, L_s) T}`。

3. **4D `SU(2)` 实时模拟与 Rao–Blackwell 方差缩减核验（`p2_r541_m46w`，`[E]`）**：
   在 `[0, T] \times T_2^3`（`\beta_0 = 0.7, 1.0, 1.5`, `T = 2, 4`）上，`\tanh`-乘积估计量与原始 `\langle P_1(0) P_1(T)\rangle` 全区 `3\sigma` 一致且标准误差缩减 `3\times`–`8\times`（`\beta_0 = 0.7, T = 4`：`0.0046 \to 0.0006`）；而 `\mathbb{E}[\prod |\tanh(\beta_0 Q_{\mathrm{wall}}(t))|]` 在 `T = 2 \to 4` 呈清晰指数衰减（`\beta_0 = 0.7`：`0.2662 \to 0.0745`；`\beta_0 = 1.0`：`0.4645 \to 0.2253`；`\beta_0 = 1.5`：`0.7872 \to 0.5467`）。

## 2. 认证与机证索引

- **Python 认证脚本**：`research/c2attack/p2_r541_m46w_exact_multislab_z2_tanh_product_cert.py`（`tools/mem_guard.ps1`：`peak=31MB`, `elapsed=13.3s`, `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`）。
- **Lean 4 机证定理**：`Pillar2.UnconditionalNonPerturbativeClosure.exact_multislab_z2_tanh_product_identity_and_all_beta0_electric_gap_m4_6w`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`，仅标准公理 `[propext, Classical.choice, Quot.sound]`，`0 sorry`）。

## 3. 诚实边界（过 `§6` 试金石）与下一步靶标

- **严格诚实说明**：单步裸缝界 `\Delta_e \ge -\ln\tanh(\beta_0 L_s^2) \sim 2 e^{-2\beta_0 L_s^2}` 对紧致 `U(1)` 同样在有限 `L_s` 成立且随 `L_s \to \infty` 趋零；**真正区分 4D `SU(2)` 与紧致 `U(1)` 的是厚块 `\ell`-片恒等式**：
  - 在紧致 `U(1)` 中（`M4-6t [T]`），厚块 `\ell`-片仍受线性拓扑势垒 `2\beta_0 L_s/\ell` 阻挡；
  - 在 4D `SU(2)` 中（`M4-6t/6v [T]`），平直 Twist-Eater `U_*` 使 `\ell`-片**零经典势垒**，从而 `\tanh(\Delta F_\ell / 2)` 可在 `L_s \to \infty` 保持严格 `< 1`！
- **核心交叉窗 `2B-B` `(0.7218, 7)` 仍诚实维持 `[C]`**，尚需无条件证得热力学极限 `L_s \to \infty` 下存在一致尺度 `\ell(\beta_0)` 使 `\mathbb{E}[\prod |\tanh(\Delta F_\ell/2)|]` 按 `e^{-\sigma L_s T}` 或 `e^{-m T}` 衰减。
- **第 542 轮靶标（`M4-6x`）**：将 `M4-6q..6w`（转移矩阵中片倍增、3D Bianchi 障碍、精确 `ℤ₂` 电磁对偶、零作用量 Twist-Eater、Polyakov 对偶上界、全 `L` Fourier `4/L²` 谱隙、多片 `\tanh` 乘积恒等式）与 `M4-6a..6p` 总成并做一次**无遗漏的 `2B-B` 核心缺口精准解剖与下一代突破机制测试**（重点测试：**`SO(3) \times \mathbb{Z}_2` 精确中心涡旋块重整化 + `M4-6r` 3D Bianchi 约束能否在有限尺度 `L_0` 上给 `Z_{\mathrm{tw}}/Z_0` 一个不依赖小场截断的解析下界！**）。
