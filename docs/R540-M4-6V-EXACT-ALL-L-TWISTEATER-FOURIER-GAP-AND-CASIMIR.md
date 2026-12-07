> goal `2B-B-nonperturbative-crossover` · 第 540 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-6v` 经 Lean 4 机证 + 数值核验全零违例；核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`）· 前置: `docs/R538-M4-6T-SU2-ZERO-ACTION-TWISTEATER-VS-COMPACT-U1-BARRIER.md`, `docs/R539-M4-6U-Z2-POLYAKOV-CORRELATOR-DUALITY-BOUND.md`
> 无撤回项。

# 第 540 轮：`M4-6v [T]` — 4D `SU(2)` Twist-Eater 全 `L` 精确 Fourier 分块谱、全 `n \in \mathbb{Z}^4` 奇偶性 Toron 零模完全抬升与普适 1-圈 Casimir 常数

## 1. 核心数学结论（全部 `[T]`）

将第 538 轮 `M4-6t [T]` 在最小环面 `T_2^4` 上的 `192\times 192` 黑塞谱推广至**一切任意尺度 `L \ge 1` 的 4D 周期环面 `T_L^4`**，在 Fourier 动量空间精确对角化平直 `ℤ₂` Twist-Eater 构型 `U_*`（`U_0(L-1)=i\sigma_1, U_1(L-1)=i\sigma_2`）的伴随拉普拉斯算子：

1. **三色伴随动量偏移的精确分块对角化（`[T]`）**：
   在伴随表示中，`\mathrm{Ad}(i\sigma_1)` 保持 `\sigma_1` 而翻转 `\sigma_2, \sigma_3`，`\mathrm{Ad}(i\sigma_2)` 保持 `\sigma_2` 而翻转 `\sigma_1, \sigma_3`。故 4D 黑塞 `H(U_*)` 对一切 `L \ge 1` 精确分块对角化为三个半整数偏移色扇区：
   - `a = 1`（`\sigma_1`）：`s^{(1)} = (0, \tfrac{1}{2}, 0, 0)`；
   - `a = 2`（`\sigma_2`）：`s^{(2)} = (\tfrac{1}{2}, 0, 0, 0)`；
   - `a = 3`（`\sigma_3`）：`s^{(3)} = (\tfrac{1}{2}, \tfrac{1}{2}, 0, 0)`。
   在 `T_2^4` 上与 R538 `192\times 192` 稠密矩阵 6 位有效数字完全重合（`rank = 135 / 144`, `min_nz = 4.0000 / 2.0000`, `\sum\ln\lambda = 276.606378 / 283.743867`）。

2. **全 `L \ge 1`、全 `n \in \mathbb{Z}^4` 奇偶性 Toron 零模完全抬升与精确 `4/L^2` 谱隙（`[T]`，Lean 4 机证）**：
   因任意整数 `n` 与 `2L` 满足 `2n + 1` 为奇数而 `2Lq` 为偶数，余数 `r = (2n+1) \bmod 2L` 恒落在 `[1, 2L-1]`，故对**一切 `L \ge 1`、一切 `n = (n_0, n_1, n_2, n_3) \in \mathbb{Z}^4` 与全部三色 `a \in \{1, 2, 3\}`** 精确成立：
   $$0 < \frac{4}{L^2} \;\le\; 4\sin^2\!\left(\frac{\pi}{2L}\right) \;\le\; \hat{k}_a(n)^2 = \sum_{\mu=0}^3 4\sin^2\!\left(\frac{\pi(n_\mu + s_\mu^{(a)})}{L}\right).$$
   因此对一切 `L \ge 1`，Twist-Eater `U_*` 拥有 **`0` 个 Toron 零模**（对比 `U = I` 的 `12` 个 Toron 零模），全部物理涨落模一致有严格正谱隙 `\ge 4/L^2`！

3. **全 `L = 2..32` 精确 1-圈 Casimir 常数与 `-6\ln L` 精确对消（`[T]` + `[E]`）**：
   计算物理 1-圈（含精确 Faddeev–Popov 鬼行列式）对数比 `\Delta_{\mathrm{raw}}(L) = \sum_{a=1}^3 \ln\det(-\Delta_a) - 3\ln\det'(-\Delta_0)`：
   - 精确斜率 `d\Delta_{\mathrm{raw}}/d\ln L = -6.015 \to -6`（与 `U = I` 处 3 色零模体积归一 `+6\ln L` **精确抵消**！）；
   - `\Delta_{\mathrm{raw}}(L) + 6\ln L` 随 `L = 2 \to 32` 单调收敛至普适 4D `SU(2)` 1-圈 Twist-Eater Casimir 常数 **`c_\infty = +4.69943515`**（`L=2..32` 残差 `+1.839 \to +0.0044 \to 0`）；
   - 各向异性 `T_{L_t} \times T_4^3`（`L_t = 2..32`）核验大 `L_t` 时 `\Delta_{\mathrm{raw}}/L_t \to +0.279 > 0`（精确显现 Lüscher–van Baal 微扰 `O(1/L_s)` 3D 电通量 Casimir 能隙）。

4. **4D `SU(2)` 各向同性超立方 `T_2^4 \to T_3^4` 交叉窗实测（`[E]`）**：
   - `\beta_0 = 2.0`：`F_{\mathrm{tw}}(T_2^4) = 0.987 \pm 0.162 \longrightarrow F_{\mathrm{tw}}(T_3^4) = -0.172 \pm 0.272`（**单步骤降 `+1.159`，在 `L = 3` 已归零！**）；
   - `\beta_0 = 2.2`：`F_{\mathrm{tw}}(T_2^4) = 1.700 \pm 0.165 \longrightarrow F_{\mathrm{tw}}(T_3^4) = 0.847 \pm 0.308`（**仅 `L = 2 \to 3` 即腰斩 `+0.853`！**）。

## 2. 认证与机证索引

- **Python 认证脚本**：`research/c2attack/p2_r540_m46v_exact_fourier_twisteater_spectrum_and_casimir_cert.py`（`tools/mem_guard.ps1`：`peak=48MB`, `elapsed=39.5s`, `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`）。
- **Lean 4 机证定理**：`Pillar2.UnconditionalNonPerturbativeClosure.twisteater_all_L_fourier_gap_and_odd_parity_toron_lifting_m4_6v`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`，仅标准公理 `[propext, Classical.choice, Quot.sound]`，`0 sorry`）。

## 3. 诚实边界与下一步靶标

- 本轮 `M4-6v [T]` 把 R538 的 `T_2^4` 黑塞谱无条件推广到全 `L \ge 1`、全 `n \in \mathbb{Z}^4`，并严格解释了大 `\beta_0` 下 `F_{\mathrm{tw}}(T_L^4)` 为何没有线性 `\beta_0` 势垒也没有 `O(L)` 增长（仅余有限 Casimir + `O(\ln \beta_0)` Toron 熵差，在 `\beta_0 = 2.0, 2.2` 处 `L = 2 \to 3` 立即坍缩）。
- **核心交叉窗 `2B-B` `(0.7218, 7)` 仍诚实维持 `[C]`**，尚需无条件解析证明不存在中间耦合无质量不动点 `\beta_* \in (0.7218, 7)` 阻挡 `F_{\mathrm{tw}}(T_L^4)` 随 `L \to \infty` 趋零。
- **第 541 轮靶标（`M4-6w`）**：基于 `M4-6q..6v`（转移矩阵中片倍增 + 3D 立方格 Bianchi 障碍 + `ℤ₂` 电磁对偶 + 零作用量 Twist-Eater + Polyakov 关联对偶上界 + 全 `L` `4/L²` Fourier 谱隙），攻克 **2-圈非微扰有效作用量 / `T_L^4 \to T_{2L}^4` 块重整化 `ℤ₂` 涡旋渗流桥**，并审查能否在 `M4-6u` + Tomboulis–Yaffe 反射正性上建立直接的有限尺度判据链！
