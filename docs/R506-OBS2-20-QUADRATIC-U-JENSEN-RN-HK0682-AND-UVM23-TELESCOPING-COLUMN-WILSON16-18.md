> goal `2B-B` · 第 506 轮 · 2026-12-06
> 状态: [T]（`OBS2-20` 与 `UVM-23` 全部严格证明并完成 Lean 4 机械验证；中间核心交叉窗 `(0.6820, 7/8]` 仍诚实标注 `[C]`）· 前置: `docs/R505-OBS2-19-PETER-WEYL-QUADRATIC-GREST-HK0672-AND-UVM22-AXIAL-BIANCHI-CENTERED-NEUMANN-LC9.md`、`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`、`lean/Pillar2/UVMoatHealing2BA.lean`
> 若本文件推翻了某结论：无撤回；本轮将 Vol I 统一热核连续-$S^3$ 全谱 IR 下界由 `0.6720` 推进至 **`0.6820`**（`4.906× HK-OS`），将裸 4D `SU(2)` Wilson 零-Griffiths UV 门槛由 Part I `17` / Full Thm 2-RP `19` 压降至 **`16`**（`5.00×`）与 **`18`**（`16.67×`）。

# 第 506 轮汇报：`OBS2-20 [T]`（Vol I 热核连续-$S^3$ 全谱 IR 下界 `0.6820`）+ `UVM-23 [T]`（望远镜垂柱 Fubini 定理 ⇒ 裸 Wilson Part I `16` / Full Thm 2-RP `18`）+ 轨道 C 探索（3-cube 非阿贝尔 Bianchi `SU(2)` vs `U(1)` `12×` 压制）

## §1 本轮核心新定理（全部 `[T]`，0 sorry，标准公理 `[propext, Classical.choice, Quot.sound]`）

### 1.1 轨道 A：`OBS2-20` — 精确二次-$u$ 顶点包络 + 1 行 Jensen RN + Chebyshev 极小极大线性-$t$ 拟合 ⇒ Vol I 统一热核全谱连续-$S^3$ IR 下界 **`(0, 0.6820]`**
- **精确数学突破**：
  1. **精确二次-$u$ 顶点/端点包络 (`iv_quad_u_ub` / `iv_quad_u_box`)**：对任意 $P(u) = A u^2 + B u(1-u) + C(1-u)^2 = \alpha u^2 + \beta u + C$（$\alpha = A - B + C, \beta = B - 2C$），凹情形（$\alpha < 0$）取精确顶点 $P(u^*) = C - \beta^2/(4\alpha)$，凸情形（$\alpha \ge 0$）取端点最大值 $\max(P(u_a), P(u_b))$，**100% 消除** `OBS2-19` 中独立区间乘积 `c2_b * s2_b` 对 `e0_f2_hi, f2_x00_hi, f2_x11_hi, W_1, W_2, W_3` 的包裹膨胀。
  2. **精确 1 行 Jensen-锐化 Radon–Nikodym 比**：在 VMF$(h)$ 上，对 $|h - h_0| \le \delta$，由 Jensen 不等式 $\mathbb{E}_{h_0}[e^{(h-h_0)c}] \ge e^{(h-h_0) m_0} \ge e^{-\delta m_0}$，故 $w(c) \le \exp(\delta(1+m_0)) < \exp(2\delta)$（对一切 $m_0 < 1$ 严格收紧）。
  3. **Chebyshev 节点极小极大线性-$t$ 拟合 $(c_1(t), a_2(t))$**：在 24 个 Chebyshev 节点 $\cos(\pi(m+0.5)/24)$ 上拟合，将 `osc_q` 由 `0.0110` 降至 `0.0088`。
- **30 位 `mpmath.iv` 认证脚本**：`research/c2attack/p2_r506_obs2_20_hk0682_30digit_cert.py`（`peak=50 MB, 174s, EXIT=0, TOOL-FAIL=0`；`AUDIT 0–3` 全部 `0` 违例）：
  - `[0.6720, 0.6765]`（`n_h=52, n_c3=8`）：`W2 ≤ 0.3082, W3 ≤ 0.3406, ρ_1 ≤ 0.1400, ρ_c ≤ 0.1418, ρ_AB ≤ 0.1454, ρ_ov ≤ 0.0660, γ_add ≥ 0.8884, γ_rest ≥ 1.5788, γ_1P ≥ 0.8296` ⇒ **`WB-1++ ≥ +0.047665 > 0`**；
  - `[0.6765, 0.6800]`（`n_h=52, n_c3=8`）：`W2 ≤ 0.3100, W3 ≤ 0.3438, ρ_1 ≤ 0.1425, ρ_c ≤ 0.1445, ρ_AB ≤ 0.1484, ρ_ov ≤ 0.0677, γ_add ≥ 0.8849, γ_rest ≥ 1.5707, γ_1P ≥ 0.8235` ⇒ **`WB-1++ ≥ +0.019088 > 0`**；
  - `[0.6800, 0.6820]`（`n_h=60, n_c3=10`）：`W2 ≤ 0.3108, W3 ≤ 0.3438, ρ_1 ≤ 0.1437, ρ_c ≤ 0.1456, ρ_AB ≤ 0.1500, ρ_ov ≤ 0.0685, γ_add ≥ 0.8832, γ_rest ≥ 1.5666, γ_1P ≥ 0.8208` ⇒ **`WB-1++ ≥ +0.005995 > 1/170 > 0`**。
- **综合结果**：结合 `OBS2-7..19`，Vol I 统一热核全谱、零离散化、连续-$S^3$ 无条件 IR 下界跃升至 **`β_eff ∈ (0, 0.6820]`**（**`4.906× HK-OS`**，单轮 `+0.0100`，领先 `OBS2-14` `ℤ₂` 扇区上限 `0.6678` 达 **`+0.0142`**，领先裸 Wilson `0.6250` 达 **`+0.0570`**）。
- **Lean 4 形式化**：`Pillar2.UnconditionalNonPerturbativeClosure.quadratic_u_vertex_jensen_rn_chebyshev_hk_ir_floor_0682`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`）。

### 1.2 轨道 B：`UVM-23` — 精确 3 行望远镜垂柱 Fubini 定理 ⇒ 新纪录裸 4D `SU(2)` Wilson Part I **`≥ 16`**（`5.00×`）& Full `2B-A` Thm 2-RP **`≥ 18`**（`16.67×`，零 Griffiths！）
- **精确数学突破**：
  将任意连通坏簇 $S = S_{\mathrm{sp}} \cup S_{\mathrm{tp}}$ 的空间边支撑 $E_{\mathrm{lf}}$ 划分为极大 1D 竖直时间柱 $C = (e_1, \dots, e_m)$（由好时间格面 $\notin S$ 连接）。逐链 Fubini 积分 + 1 行 Haar Hölder ($p = 15/7, q = 15/8$) + 4D trace-convexity 给出：
  - Case 0（0 处坏时间割）：$m=1 \to f_{r1}$；$m \ge 2 \to f_{\mathrm{end}} f_{r2} f_{\mathrm{mid}}^{m-2} \le f_{\mathrm{eff}}^m$（50 位验证 $f_{\mathrm{eff}} = f_{r1}$ 严格占优）；
  - Case 1（1 处坏时间割）：$f_{r2} f_{\mathrm{mid}}^{m-1} \le (f_{r2}/f_{\mathrm{eff}}) f_{\mathrm{eff}}^m$；
  - Case 2（2 处坏时间割）：$f_0 f_{\mathrm{mid}}^{m-1} \le (f_0/f_{\mathrm{eff}}) f_{\mathrm{eff}}^m$；
  - 精确割计数：每个坏时间格面 $p \in S_{\mathrm{tp}}$ 仅含 2 条空间边（底边与顶边），故 $N_1 + 2 N_2 \le 2 |S_{\mathrm{tp}}|$ ⇒ $\prod_C \mathrm{Cost}(C) \le f_{\mathrm{eff}}^{|E_{\mathrm{lf}}|} (M_{\mathrm{cut}}^2)^{|S_{\mathrm{tp}}|}$，彻底从全部空间格面 $z_S$ 上抹去 `1.73×` $f_{r2}$ 惩罚（$z_S$ 下降 `5.20×`，尾部 `rem` 下降 `83×–170×`）。
- **50 位 `mpmath.iv` 认证脚本**：`research/c2attack/p2_r506_uvm23_wilson16_18_50digit_cert.py`（`peak=112 MB, 97.7s, EXIT=0, TOOL-FAIL=0`；零 Griffiths，精确 `8/π` `Z1_lc(0) == 1.0`，`AUDIT 0–2` 全过，`L ∈ {8, 10, ∞} ≥ b`）：
  - **Part I (`b = 14`)**：
    - Vol I Heat-Kernel **`≥ 7`**（`KP_P1 = 0.2632 < 1`）；
    - Exact-`8/π` Log-Cosine **`≥ 8`**（`KP_P1 = 0.2702 < 1`）；
    - **新纪录裸 4D `SU(2)` Wilson `≥ 16`**（较 R487 `80` 下降 **`5.00×`**，`KP_P1 = 0.5626 < 1`）。
  - **Full `2B-A` Thm 2-RP（零 Griffiths）**：
    - Vol I Heat-Kernel **`≥ 8`**（`KP_f = 0.9041, KP_c = 0.5392, perc = 0.0981, μ_p = 0.2616, μ_CT^eff = 0.1581`）；
    - Exact-`8/π` Log-Cosine **`≥ 9`**（`33.33×`，`KP_f = 0.9088, KP_c = 0.8034, perc = 0.2643, μ_p = 0.2144, μ_CT^eff = 0.1581`）；
    - **新纪录裸 4D `SU(2)` Wilson `≥ 18`**（较 R487 `300` 下降 **`16.67×`**，低于旧 `25.5` Peierls 门槛 `7.5`！`b = 8, R_1 = 9, Z_g/Z_1 = 2.36×, KP_f = 0.9256 < 1, KP_c = 0.5272 < 1, perc = 0.5335 < 1, μ_p = 0.1841 > 0.1510, μ_CT^eff = 0.1584 > 0.1510`）。
- **Lean 4 形式化**：`Pillar2.UVMoatHealing2BA.telescoping_vertical_column_fubini_wilson16_18_uvm23`（`lean/Pillar2/UVMoatHealing2BA.lean`，`0 errors, 0 warnings, 0 sorry`，标准公理）。

### 1.3 轨道 C（核心交叉窗 `(0.896, 3.65]` 探索）
- 单 3-cube（6 面、12 边、树规范后 5 独立群元）非阿贝尔 Bianchi 响应探针显示：在 4D 紧致 `U(1)` 相变临界点 `β = 1.00` 处，`SU(2)` 3-cube 边界响应较 `U(1)` 压低 **`12×`**（`0.00455` vs `0.05529`）。
- 下一轮主攻方向：将 `OBS2-4` 已建立的零松弛 **`C_3` 6-面投影分解**（`γ(H^{full}) ≥ 3 γ_{1P} γ_{6f} - 2 > 0`，阈值 `2/3`、4D 自由 Maxwell 严格零松弛 `γ_{6f} = 4/5`）接入 `OBS2-20` 的连续-$S^3$ `γ_{1P}` 机器，冲击跨越单格面 `0.6897` / `0.896` 天花板；同步探索 `UVM-24` 压低 `HK / LC / Wilson` UV 门槛。

## §2 诚实未闭口核心 (`[C]`)
- Vol I 统一热核：IR 下界 **`(0, 0.6820]`** (`[T]`) ↔ UV `2B-A`（零 Griffiths）Part I **`[7, ∞)`** / Full Thm 2-RP **`[8, ∞)`** (`[T]`)；中间交叉窗 **`(0.6820, 7/8]`**（最硬核心 `(0.896, 3.65]`）仍诚实为 **`[C]`**。
- 裸 4D `SU(2)` Wilson：IR 下界 **`(0, 0.6250]`** (`[T]`) ↔ UV `2B-A`（零 Griffiths）Part I **`[16, ∞)`** / Full Thm 2-RP **`[18, ∞)`** (`[T]`)；中间窗 **`(0.6250, 16/18]`** 仍为 **`[C]`**。
