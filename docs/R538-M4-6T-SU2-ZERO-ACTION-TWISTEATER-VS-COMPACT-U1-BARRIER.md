> goal `2B-B-nonperturbative-crossover` · 第 538 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-6t` 经 Lean 4 机证 + 数值核验全零违例；核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`）· 前置: `docs/R537-M4-6S-Z2-SF-ELECTRIC-MAGNETIC-DUALITY-AND-GIBBS-CONTRACTION.md`
> 无撤回项。

# 第 538 轮：`M4-6t [T]` — 4D `SU(2)` 周期环面 `T_L^4` 零作用量平直 `ℤ₂` Twist-Eater vs 紧致 `U(1)` 全 `\beta_0` 全 `L` 线性拓扑势垒

## 1. 核心数学结论（全部 `[T]`）

按 `AGENTS.md §6` 试金石原则，任何试图证明 4D `SU(2)` 交叉窗禁闭的机制都必须严格区分 **4D `SU(2)`** 与 **4D 紧致 `U(1)`**（后者在 `\beta_0 > \beta_c^{U(1)} \approx 1.01` 存在无质量库仑相，与 4D 自由 Maxwell 同属反例！）。本轮在 4D 周期环面 `T_{L_0} \times T_{L_1} \times T_{L_2} \times T_{L_3}` 的 `(0, 1)` 平面施加单条 `'t Hooft` `ℤ₂` 磁通扭转（扭转缝 `(x_0 = L_0 - 1, x_1 = L_1 - 1)` 处 `P_{01}` 乘 `-1`），证明了两者在经典作用量与 1-圈谱层面的**精确拓扑分离**：

1. **非阿贝尔 `SU(2)` 精确零作用量平直 Twist-Eater（`[T]`，Lean 4 机证）**：
   在单位四元数表示中取非对易元 `a = (0, 1, 0, 0) = i\sigma_1` 与 `b = (0, 0, 1, 0) = i\sigma_2`，精确满足
   $$a b a^{-1} b^{-1} = (-1, 0, 0, 0) = -I \in Z(\mathrm{SU}(2)).$$
   令构型 `U_*` 为 `U_0(x_0 = L_0 - 1, \cdot) = i\sigma_1`，`U_1(x_1 = L_1 - 1, \cdot) = i\sigma_2`，其余全部连键为 `+I`。则对**一切 `\beta_0 > 0` 与一切 `L_\mu \ge 1`**，所有非缝格面全为 `+I`，且扭转缝格面为 `(-1)\cdot(-I) = +I`，故**扭转作用量严格为零**：
   $$S_{\mathrm{tw}}^{\mathrm{SU(2)}}(U_*) \equiv 0.$$
   在 `T_2^4, T_3^4, T_4^4` 上实测 `S_{\mathrm{tw}}^{\mathrm{SU(2)}}(U_*) = 0.00\times 10^0`（`0` 误差）。

2. **紧致 `U(1)` 全 `\beta_0` 全 `L` 线性拓扑势垒（`[T]`，Lean 4 机证）**：
   因 `U(1)` 阿贝尔（无非对易 Twist-Eater），对每个横向坐标 `(x_2, x_3)`，`(0, 1)` 切片上 `M = L_0 L_1` 个格面角 `\theta_i \in [-\pi, \pi]` 必满足拓扑通量约束 `|\sum_{i=1}^M \theta_i| \ge \pi`。利用精确 Jordan–余弦下界（Lean 4 由 `Real.mul_le_sin` 机证）：
   $$\forall \theta \in [-\pi, \pi],\quad 1 - \cos\theta = 2\sin^2\!\left(\frac{|\theta|}{2}\right) \ge \frac{2}{\pi^2}\theta^2,$$
   联立 Cauchy–Schwarz 并对 `N_\perp = L_2 L_3` 张切片求和，对**一切紧致 `U(1)` 构型**证得严格正线性势垒：
   $$S_{\mathrm{tw}}^{\mathrm{cU(1)}}(U) \ge 2\beta_0 \frac{L_2 L_3}{L_0 L_1} > 0, \qquad T_L^4 \text{ 上 } S_{\mathrm{tw}}^{\mathrm{cU(1)}}(U) \ge 2\beta_0 > 0.$$
   （`T_L^4` 上精确最小值为 `\beta_0 L^4(1 - \cos(\pi/L^2)) \to \frac{\pi^2}{2}\beta_0 \approx 4.935\beta_0`，在 `\beta_0 = 7.0, L = 2, 3, 4` 分别达 `32.804 / 34.194 / 34.433 \ge 14.0`！）

3. **`T_2^4` 精确 `192\times 192` 黑塞谱与 Toron 零模完全抬升（`[T]` + `[E]`）**：
   - `U = I`（无扭转）：`rank = 135`, `nullity = 57`（`45` 规范轨道 + **`12` 个 Toron 零模**），`min_nz = 4.0000`, `\sum \ln \lambda = 276.6064`；
   - `U = U_*`（Twist-Eater）：`rank = 144`, `nullity = 48`（`48` 规范轨道 + **`0` 个 Toron 零模**，全部物理模严格有隙！），`min_nz = 2.0000`, `\sum \ln \lambda = 283.7439`；
   - 1-圈高斯行列式偏移 `\frac{1}{2}(\ln\det H(U_*) - \ln\det H(I)) = +3.5687` 严格 `O(1)`，加上 Toron 零模积分因子仅给出**对数增长 `F_{\mathrm{tw}}^{\mathrm{SU(2)}}(T_L^4) = \frac{3}{2}\ln\beta_0 + O(1)`**（**彻底消除线性 `\beta_0` 势垒！**）。

4. **4D `SU(2)` 周期环面 `T_2^4` 实测 `'t Hooft` `ℤ₂` 自由能（12-节点分段 Gauss–Legendre 缝积分，`[E]`）**：
   | `\beta_0` | `S_{\min}^{\mathrm{cU(1)}}` | `F_{\mathrm{tw}}^{\mathrm{SU(2)}}(T_2^4)` | `Z_{\mathrm{tw}}/Z_0 = e^{-F}` | `Z_-/Z_+ = \tanh(F/2)` | `F_{\mathrm{tw}}/\beta_0` |
   |---|---|---|---|---|---|
   | `1.5` | `7.029` | `0.158 ± 0.077` | `0.8536` | `0.0790` | `0.106` |
   | `2.5` | `11.716` | `3.081 ± 0.127` | `0.0459` | `0.9122` | `1.232` |
   | `4.0` | `18.745` | `4.357 ± 0.173` | `0.0128` | `0.9747` | `1.089` |
   | `7.0` | `32.804` | `5.356 ± 0.205` | `0.0047` | `0.9906` | `0.765` |

   - `\beta_0 = 1.5` 处仅在最小 `2^4` 环面即达 `F_{\mathrm{tw}} = 0.158`（`Z_{\mathrm{tw}}/Z_0 = 0.854`，已深处 Tomboulis–Yaffe 中心涡旋渗流禁闭区）；
   - `\beta_0 = 4.0 \to 7.0` 增量 `+0.999` 与理论 1-圈对数预测 `\frac{3}{2}\ln(7/4) = +0.839` 高度吻合，且 `F_{\mathrm{tw}}/\beta_0` 严格单调趋零（`1.232 \to 1.089 \to 0.765`），与紧致 `U(1)` 恒定线性增长 `4.686` 形成本质对立！

## 2. 认证与机证索引

- **Python 认证脚本**：`research/c2attack/p2_r538_m46t_su2_twisteater_zero_action_and_t4_z2_duality_cert.py`（`tools/mem_guard.ps1`：`peak=34MB`, `elapsed=37.1s`, `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`）。
- **Lean 4 机证定理**：`Pillar2.UnconditionalNonPerturbativeClosure.su2_zero_action_twisteater_vs_compact_u1_topological_barrier_m4_6t`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`，仅标准公理 `[propext, Classical.choice, Quot.sound]`，`0 sorry`）。

## 3. 诚实边界与下一步靶标

- 本轮定理 `M4-6t [T]` 机证了 4D `SU(2)` 在周期 `T_L^4` 上拥有零作用量 `ℤ₂` Twist-Eater（彻底区别于 4D 自由 Maxwell 与 4D 紧致 `U(1)` 的线性 `\beta_0` 势垒），解释了为何小 `\beta_0` 与大 `L` 处 `F_{\mathrm{tw}}(L)` 能轻松掉入 Tomboulis–Yaffe 禁闭阈值；但诚实而言，在固定小盒子 `T_2^4` 的大 `\beta_0` 区，Toron 零模熵差仍使 `F_{\mathrm{tw}}(T_2^4) \approx \frac{3}{2}\ln\beta_0 + O(1)`（`3.08..5.36`）高于 Tomboulis–Yaffe 阈值，故**核心交叉窗 `2B-B` `(0.7218, 7)` 仍诚实维持 `[C]`**。
- **第 539 轮靶标（`M4-6u`）**：研究 **`L` 增大如何系统性地吞噬那 `O(\ln \beta_0)` 的 Toron 熵差**！具体地，在 4D `T_L^4` 上存在 **`O(L^4)` 个独立 2D `(0,1)` 平面位置与 3 种非阿贝尔色方向 `(i\sigma_1, i\sigma_2)` / `(i\sigma_2, i\sigma_3)` / `(i\sigma_3, i\sigma_1)`**——检验并精确计算**多尺度 `T_L^4 \to T_{2L}^4` 下 `F_{\mathrm{tw}}(L)` 的精确非微扰缩减机制（含 Tomboulis–Yaffe 棋盘反射正性触发条件与 `L \to 2L` 块自旋/中心涡旋稀释机制）**！
