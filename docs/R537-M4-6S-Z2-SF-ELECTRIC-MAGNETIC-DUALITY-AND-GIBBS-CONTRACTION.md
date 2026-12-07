> goal `2B-B-nonperturbative-crossover` · 第 537 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-6s` 经 Lean 4 机证 + 数值核验全零违例；核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`）· 前置: `docs/R535-M4-6Q-TRANSFER-MATRIX-MIDSLICE-DOUBLING-AND-ROUGH-DROP.md`, `docs/R536-M4-6R-NONABELIAN-3D-BIANCHI-HOLONOMY-OBSTRUCTION.md`
> 无撤回项。

# 第 537 轮：`M4-6s [T]` — 4D `SU(2)` Schrödinger Functional 精确 `ℤ₂` 电磁对偶、无 `T ≥ 0` 中片 `V₁`-重叠正性与 Gibbs/Jensen 自由能收缩

## 1. 核心数学结论（全部 `[T]`）

在 4D `SU(2)` Schrödinger Functional 柱面 `[0, L_t] × T_{L_s}^3`（底面 `t = 0` 固定平直连键 `U_j(0, x) = I`，顶面 `t = L_t` 固定扭转连键 `U_1(L_t, x) = W_1(\eta) = e^{i (\eta/L_s) \sigma_3}`, `U_{2,3}(L_t, x) = I`）上，当 `\eta = \pi` 时，顶面沿方向 1 的 Polyakov 环恰为非平凡中心元 `P_1^{\mathrm{top}}(\pi) = (e^{i (\pi/L_s)\sigma_3})^{L_s} = -I \in Z(\mathrm{SU}(2))`。

1. **精确周期规范等价与中心翻转对易（`[T]`）**：
   定义空间超平面 `x_1 = L_s - 1` 的 `ℤ₂` 中心翻转算子 `(V_1 \Psi)(U) = \Psi(\{(-1)^{\delta_{j,1}\delta_{x_1, L_s-1}} U_j(x)\})`。则：
   - `V_1` 酉且对合（`V_1^* = V_1, V_1^2 = I`），与体转移矩阵精确对易 `[T, V_1] = 0`（因每个空间/时间格面均含 `0` 或 `2` 条超平面连键）；
   - 单值周期空间规范变换 `g(x) = e^{-i (\pi x_1 / L_s) \sigma_3}` 精确将顶面边界 `|W_1(\pi)\rangle` 映为 `V_1 |I\rangle`（4D 实测 `max_gauge_eq_err = 3.51e-16`），且 `ℤ₂` 缝作用量精确满足 `S_{SF}(U; \pi) - S_{SF}(U; 0) = 2 \beta_0 \sum_{x_\perp} P_{01}(t_0, x_1^*, x_\perp)_0`（实测 `max_seam_action_err = 3.95e-14`）。

2. **精确 `ℤ₂` 电磁对偶恒等式（`[T]`，Lean 4 机证）**：
   设 `Z_{SF}(L; 0) = Z_+(L) + Z_-(L) > 0`，`Z_{SF}(L; \pi) = Z_+(L) - Z_-(L) > 0`（由路径积分被积函数 `e^{-S} > 0` 严格正），定义中心扭转自由能 `F_{SF}(L; \pi) := -\ln(Z_{SF}(L; \pi)/Z_{SF}(L; 0)) \ge 0`。则对一切 `0 \le Z_- < Z_+` 有精确恒等式：
   $$\frac{Z_-(L)}{Z_+(L)} = \tanh\!\left(\frac{F_{SF}(L; \pi)}{2}\right) \in [0, 1).$$
   由此直接给出 `ℤ₂` 电通量激发能隙 `\Delta_e = E_0^- - E_0^+` 与有限尺度磁扭转自由能的精确双向锁定：`F_{SF}(L; \pi)` 指数趋零等价于电通量谱隙严格正 `\Delta_e > 0`。

3. **无 `T \ge 0` 依赖的精确 `2L` 中片 `V_1`-重叠分解与 Gibbs/Jensen 收缩（`[T]`，Lean 4 机证）**：
   令 `f_L(U) := \langle U | T^L | I \rangle > 0`，因 `[T, V_1] = 0` 有 `f_L(V_1 U) = \langle U | V_1 T^L | I \rangle > 0`。对任意对合 `\sigma` 与 `f > 0` 精确成立：
   $$Z_{SF}(2L; 0) - Z_{SF}(2L; \pi) = \frac{1}{2}\int \big(f_L(U) - f_L(V_1 U)\big)^2\, dU = 2 Z_-(2L) \ge 0,$$
   $$Z_{SF}(2L; 0) + Z_{SF}(2L; \pi) = \frac{1}{2}\int \big(f_L(U) + f_L(V_1 U)\big)^2\, dU = 2 Z_+(2L) > 0,$$
   从而无需任何转移矩阵正定假设即证 `Z_{SF}(2L; \pi) \le Z_{SF}(2L; 0)`；进而由 `e^{x} \ge 1 + x` 推出精确中片 Gibbs/Jensen 自由能收缩：
   $$F_{SF}(2L; \pi) \le \mathbb{E}_{\mu_{\mathrm{mid}}}\!\big[F_L(U_{\mathrm{mid}}; \pi)\big], \qquad F_L(U; \pi) := -\ln\frac{f_L(V_1 U)}{f_L(U)}.$$

4. **4D 自由 Maxwell 试金石与 4D `SU(2)` 实测（`[T]` + `[E]`）**：
   - **4D Free Maxwell（精确解析）**：`F_{SF}^{\mathrm{Max}}(L_t, L_s; \pi) = \frac{\pi^2}{2}\beta_0 \frac{L_s}{L_t}`，倍增比恒为 `F(2L_t)/F(L_t) = 1/2`（4D 超立方 `L_t = L_s` 时精确标度不变 `= \frac{\pi^2}{2}\beta_0`）。
   - **4D `SU(2)` 实测（`[0, L_t] \times T_2^3`，`L_t = 1, 2, 4`，`4`-点 Gauss–Legendre 热力学积分）**：
     - `\beta_0 = 1.5`：`F(1)=5.991 \to F(2)=1.735`（比 `0.290`）`\to F(4)=0.359`（比 **`0.207`** vs Maxwell `0.500`！`F_{\mathrm{SU(2)}}/F_{\mathrm{Max}} = 0.097`，`Z_-/Z_+ = 0.1778`，有效电通量隙 `0.4318`）；
     - `\beta_0 = 2.5`（交叉窗核心！）：`F(1)=12.729 \to F(2)=6.942`（比 `0.545`）`\to F(4)=1.844`（比骤降至 **`0.266`** vs Maxwell `0.500`！`F_{\mathrm{SU(2)}}/F_{\mathrm{Max}}` 由 `0.563` 跌至 `0.299`，`Z_-/Z_+` 由 `0.9981` 跌至 `0.7268`）；
     - `\beta_0 = 4.0, 7.0`：`L_s = 2, L_t \le 4` 尚处紫外区，`F(4)/F(2) = 0.532, 0.489 \approx 0.500`（与渐近自由紫外行为完全吻合）。

## 2. 认证与机证索引

- **Python 认证脚本**：`research/c2attack/p2_r537_m46s_z2_sf_electric_magnetic_duality_cert.py`（`tools/mem_guard.ps1`：`peak=32MB`, `elapsed=28s`, `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`）：
  - Part 1（逐元素正 PSD 转移矩阵）：`||[T,V]|| = 0`, `duality_err <= 1.30e-17`, `mid_err <= 1.42e-14`, `jensen_gap >= 0` 全非负；
  - Part 2（4D `SU(2)` 规范等价与缝作用量）：`max_gauge_eq_err = 3.51e-16`, `max_seam_action_err = 3.95e-14`；
  - Part 3–4（解析 `dS/d\eta` 差分核验 `err = 2.03e-9` + 4D `SU(2)` 交叉窗超-Maxwell 塌缩实测）。
- **Lean 4 机证定理**：`Pillar2.UnconditionalNonPerturbativeClosure.z2_sf_electric_magnetic_duality_and_midslice_overlap_gibbs_m4_6s`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`，仅标准公理 `[propext, Classical.choice, Quot.sound]`，`0 sorry`）。

## 3. 诚实边界与下一步靶标

- 本轮定理 `M4-6s [T]` 在 4D 规范不变 SF 上建立了无任何假设的精确 `ℤ₂` 电磁对偶与中片重叠收缩框架，且数值清楚显现了交叉窗 `\beta_0 = 2.5` 从紫外类 Maxwell（`0.545`）向红外指数屏蔽（`0.266`）的相变式越墙；但**核心交叉窗 `2B-B` `(0.7218, 7)` 仍诚实维持 `[C]`**，尚需无条件解析证明不存在中间耦合不动点 `\beta_* \in (0.7218, 7)` 使 `F_{SF}(L, L; \pi)` 滞留于正值（即证 `L \to 2L` 下 `F_{SF}(L, L; \pi)` 在任意 `\beta_0 > 0` 严格收缩至 Tomboulis–Yaffe 阈值以下）。
- **第 538 轮靶标（`M4-6t`）**：直接攻击 `F_{SF}(2L; \pi)` 的**精确非阿贝尔中片 `V_1`-重叠下界 / 变分 Gibbs 试验测度** `F_{SF}(2L; \pi) \le E_\nu[F_L(U; \pi)] + D_{\mathrm{KL}}(\nu \,\|\, \mu_{\mathrm{mid}})`，利用 `SU(2)` 非阿贝尔群流形（`\pi_1(\mathrm{SU}(2))=0` vs `\pi_1(U(1))=\mathbb{Z}`，以及 `M4-6r` 3D 立方格 Bianchi 障碍与伴随旋转通道）构造超越 4D Free Maxwell 平移的严格更优变分试验分布 `\nu`！
