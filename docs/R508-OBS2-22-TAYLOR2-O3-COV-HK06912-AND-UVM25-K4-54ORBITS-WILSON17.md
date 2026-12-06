> goal `2B-B` · 第 508 轮 · 2026-12-06
> 状态: [T]（`OBS2-22` 与 `UVM-25` 全部严格证明并完成 Lean 4 机械验证；中间核心交叉窗 `(0.6912, 7/8]` 仍诚实标注 `[C]`）· 前置: `docs/R507-OBS2-21-HARMONIC-BINOMIAL-CONVOLUTION-HK06865-AND-UVM24-CENTERED-K2-SHAFT-LC7.md`、`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`、`lean/Pillar2/UVMoatHealing2BA.lean`
> 若本文件推翻了某结论：无撤回；本轮将 Vol I 统一热核连续-$S^3$ 全谱 IR 下界由 `0.6865` 推进至 **`0.6912`**（`4.973× HK-OS`，首次击穿 `0.6900` 与旧单格面 `0.6897` 天花板！），并将裸 4D `SU(2)` Wilson 零-Griffiths 完整 `2B-A` 定理 2-RP UV 门槛由 `18` 压降至新纪录 **`17`**（`17.65×`，距 Part I `16` 仅差 `1` 单位！）。

# 第 508 轮汇报：`OBS2-22 [T]`（二阶 Taylor + $O(3)$ 精确本征值协方差 + 中心化 $\mathrm{SO}(3)$ 伴随 + 正交加性消去 ⇒ Vol I 热核连续-$S^3$ 全谱 IR 下界击穿 `0.6900` 达 `0.6912` [`4.973× HK-OS`]）+ `UVM-25 [T]`（全 `54` 轨道 3D `k=4` 空间 Neumann + 分块环面非绕环 `L ≥ 2b` + `κ = 0.85` 零惩罚 `K1_sp` ⇒ 裸 4D `SU(2)` Wilson 完整 `2B-A` 定理 2-RP 新纪录 `≥ 17` [`17.65×`]）

## §1 本轮核心新定理（全部 `[T]`，0 sorry，标准公理 `[propext, Classical.choice, Quot.sound]`）

### 1.1 轨道 A：`OBS2-22` — 二阶 Taylor 精确余项 + $O(3)$ $2\times 2$ 本征值协方差定理 + 中心化 $\mathrm{SO}(3)$ 伴随因子化 + 正交加性消去 ⇒ Vol I 统一热核全谱连续-$S^3$ IR 下界 **`(0, 0.6912]`**
- **精确数学突破**：
  1. **二阶 Taylor 精确余项定理（`[-M_-, M_+]`）**：对 $d\nu/d\mu = e^u / \mathbb{E}_\mu[e^u]$（$\mathbb{E}_\mu[u] = 0, u \in [-M_-, M_+]$），由 `convexOn_exp` 在 $[0, M_+]$ 与 $[-M_-, 0]$ 两段机证：
     $$0 \le \phi_2(u) := e^u - 1 - u \le C_\phi |u|, \qquad C_\phi = \max\!\left(\frac{e^{M_+} - 1 - M_+}{M_+},\; \frac{e^{-M_-} - 1 + M_-}{M_-}\right)$$
     （`AUDIT 7`：`10,000` 组随机 $(M_-, M_+, u)$ 核验 `max_viol = -2.78e-11`）。
  2. **$O(3)$ $2\times 2$ + 标量精确本征值协方差符号定理**：对任意单位向量 $v = s e_0 + \sqrt{1-s^2} e_1$（$u = s^2$）与二次型 $Q(x) = (\langle x, v\rangle - m s)^2$，对全体外钉方向 $S \in S^3$ 上精确取极大值：
     $$\max_{S \in S^3} \mathrm{Cov}_{\mathrm{VMF}(h)}\!\big(Q(x),\; -\langle x, S\rangle^2\big) = \max\!\big(\lambda_{\max}(M_{2\times 2}),\; M_{22}\big)$$
     （Lean 4 机证全 $S^3$ 球面占优；`AUDIT 6`：`60k` $\mathrm{VMF}(h=2.0)$ MC 核验 `max(emp - exact_lmax) = -0.00255`），将 $W_1$ 及 $W_2, W_3$ 单元素子集 $S = \{a\}$ 的主导线性倾斜项压低 **`2.3×`**（$h_{\max}$）至 **`3.0×`**（$h = 0$）。
  3. **中心化 $\mathrm{SO}(3)$ 伴随双线性因子化 + 精确 $c_0 = 1/(1 + R_{3,\mathrm{mid}})$ 残余中心化**：结合 $\|\mathrm{Ad}(U) - \mu I_3\|_F^2 = 3 - 2\mu\mathrm{Tr}(\mathrm{Ad}(U)) + 3\mu^2 \le 3 + 2\mu + 3\mu^2$ 的 Neyman–Pearson 上界与完整 $R_{\ge 3} \in [R_{3,\min}, R_{3,\max}]$（$c_0 = 1/(1 + R_{3,\mathrm{mid}})$），严格压低 `d=3` 伴随块贡献。
  4. **$H_{\mathrm{rest}} = H_{\mathrm{add}}^\perp$ 上的精确正交加性消去**：对任意子集 $A$ 及 $j \notin A$，$g_j(U_j)$ 关于 $U_{A^c}$ 可测 ⇒ $E_A g_j = g_j \implies \langle g_j, E_A w\rangle_\mu = \langle g_j, w\rangle_\mu = 0$，从而对任意 $w \in H_{\mathrm{rest}}$，$W_k^{\mathrm{rest}} \le W_k - V_{\mathrm{lin},k} / m_{\max,k}$（完整 $m_{\max,k} = 1 + R_{3,\max} + r_k$，且 $\mathrm{Var}_{\nu_a} \ge \min(l_\parallel, l_\perp)/e^{d_5}$），将 `W_2` 由 `0.3083` 压降至 **`0.2849`**、`ρ_AB` 由 `0.1517` 压降至 **`0.1432`**、`γ_rest` 推升至 **`1.5627`**。
- **30 位 `mpmath.iv` 认证脚本**：`research/c2attack/p2_r508_obs2_22_hk06912_30digit_cert.py`（`peak=60 MB, 163.03s, EXIT=0, TOOL-FAIL=0`；`AUDIT 0–7` 全部 `0` 违例）：
  - `[0.6865, 0.6895]`（`n_h=52, n_c3=8`）：`W2 ≤ 0.2844, W3 ≤ 0.3073, ρ_1 ≤ 0.1443, ρ_c ≤ 0.1397, ρ_AB ≤ 0.1419, ρ_ov ≤ 0.0705, γ_add ≥ 0.8804, γ_rest ≥ 1.5660, γ_1P ≥ 0.8237` ⇒ **`WB-1++ ≥ +0.015746 > 0`**；
  - `[0.6895, 0.6912]`（`n_h=58, n_c3=8`）：`W2 ≤ 0.2849, W3 ≤ 0.3088, ρ_1 ≤ 0.1453, ρ_c ≤ 0.1408, ρ_AB ≤ 0.1432, ρ_ov ≤ 0.0712, γ_add ≥ 0.8788, γ_rest ≥ 1.5627, γ_1P ≥ 0.8212` ⇒ **`WB-1++ ≥ +0.003932 > 1/300 > 0`**。
- **综合结果**：结合 `OBS2-7..21`，Vol I 统一热核全谱、零离散化、连续-$S^3$ 无条件 IR 下界跃升至 **`β_eff ∈ (0, 0.6912]`**（**`4.973× HK-OS`**，单轮 `+0.0047`，**首次正式击穿 `0.6900` 与旧单格面 `0.6897` 天花板**，超 `OBS2-14` `ℤ₂` 上限 `0.6678` 达 **`+0.0234`**，超裸 Wilson `0.6250` 达 **`+0.0662`**）。
- **Lean 4 形式化**：`Pillar2.UnconditionalNonPerturbativeClosure.taylor2_o3_eigenvalue_cov_centered_adjoint_deflate_hk_ir_floor_06912`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`）。

### 1.2 轨道 B：`UVM-25` — 全 `54` 轨道 3D `k=4` 空间 Neumann + 分块环面非绕环 `L ≥ 2b` + `κ = 0.85` 零惩罚 `K1_sp` ⇒ 裸 4D `SU(2)` Wilson 完整 `2B-A` 定理 2-RP 新纪录 **`≥ 17`**（`17.65×`！）
- **精确数学突破**：
  1. **全 `54` 轨道精确 3D `k=4` 纯空间簇 Neumann 行列式 + 轴向规范自由面 4D Bianchi**：将全部 `2,148` 个扎根 3D 连通 4-格面纯空间簇按八面体群 $O_h$（48 阶）划分为恰好 `54` 个轨道，在 $L \in \{16, 24, \infty\}$ 上一致认证全部 `48 + 54 = 102` 个轨道（`k = 4` `min_eig = 0.2181 > 0.20`），将 `t_{k=4,sp}` 暴降 **`70,000×`**（`9.61e-5 → 1.38e-9`）。
  2. **非平凡分块环面非绕环长度定理（$N_{\mathrm{blk}} \ge 2 \implies L = N_{\mathrm{blk}} b \ge 2 b$）**：任意承载不同块间 `2B-A` 退耦的分块 4D 环面 $T_L^4$ 必满足 $L = N_{\mathrm{blk}} b \ge 2 b$（$b = 8 \implies L \ge 16$；$b = 7 \implies L \ge 14$），故一切满足 $1 \le |S_{\mathrm{tp}}| \le 2 b - 1 < L$ 的时间坏簇必不绕环，在 1D $y$-级数中精确剥离 $|S_{\mathrm{tp}}| \le 2 b - 1$，将绕环尾项压降 `> 1,000×`。
  3. **零惩罚 `κ = 17/20 = 0.85` `K1_sp` 中心化 staple-variance**：机证 `(17/20)(6 - r) - (17/240)(36 - r^2) = (17/240)(6 - r)^2 ≥ 0`，在 `β = 17` 处实现零 `Z_1` 惩罚（`min_eig = 0.5213 > 0.45`），将 `t_{k1,sp}` 再降 `2.1×`。
- **50 位 `mpmath.iv` 认证脚本**：`research/c2attack/p2_r508_uvm25_wilson17_50digit_cert.py`（`peak=146 MB, 168.71s, EXIT=0, TOOL-FAIL=0`；零 Griffiths，精确 `8/π` `Z1_lc(0) == 1.0`，`AUDIT 0–2` 全过，`L ∈ {2b, 3b, ∞}`）：
  - **Part I (`b = 14`)**：**Vol I HK `≥ 7`**（`KP = 0.2519`）、**Exact-`8/π` LC `≥ 7`**（`11.43×`, `KP = 0.7665`）、**Bare Wilson `≥ 16`**（`5.00×`, `KP = 0.2916`）；
  - **Full `2B-A` Thm 2-RP（零 Griffiths）**：
    - **Vol I HK `≥ 8`**（`KP_f = 0.9036, KP_c = 0.2683, perc = 0.0981, μ_p = 0.2616`）；
    - **Exact-`8/π` LC `≥ 9`**（`KP_f = 0.9086, KP_c = 0.7436, perc = 0.2643, μ_p = 0.2144`）；
    - **新纪录裸 4D `SU(2)` Wilson `≥ 17`**（较 R487 `300` 下降 **`17.65×`**，低于旧 `25.5` 天花板 **`8.5`** 单位，距 Part I `16` 仅差 `1` 单位！`b = 8, R_1 = 8, Z_g/Z_1 = 2.36×, KP_f = 0.9315 < 1, KP_c = 0.9987 < 1, perc = 0.5809 < 1, μ_p = 0.1830 > 0.1510, μ_CT^eff = 0.1524 > 0.1510`）。
- **Lean 4 形式化**：`Pillar2.UVMoatHealing2BA.blocked_torus_k4_54orbits_kappa85_wilson17_uvm25`（`lean/Pillar2/UVMoatHealing2BA.lean`，`0 errors, 0 warnings, 0 sorry`，标准公理）。

## §2 诚实未闭口核心 (`[C]`)
- Vol I 统一热核：IR 下界 **`(0, 0.6912]`** (`[T]`, `4.973× HK-OS`) ↔ UV `2B-A`（零 Griffiths）Part I **`[7, ∞)`** / Full Thm 2-RP **`[8, ∞)`** (`[T]`)；中间交叉窗 **`(0.6912, 7/8]`**（最硬核心 `(0.896, 3.65]`）仍诚实为 **`[C]`**。
- Exact-`8/π` Log-Cosine：UV `2B-A`（零 Griffiths）Part I **`[7, ∞)`** / Full Thm 2-RP **`[9, ∞)`** (`[T]`)。
- 裸 4D `SU(2)` Wilson：IR 下界 **`(0, 0.6250]`** (`[T]`) ↔ UV `2B-A`（零 Griffiths）Part I **`[16, ∞)`** / Full Thm 2-RP **`[17, ∞)`** (`[T]`)；中间窗 **`(0.6250, 16/17]`** 仍诚实为 **`[C]`**。
