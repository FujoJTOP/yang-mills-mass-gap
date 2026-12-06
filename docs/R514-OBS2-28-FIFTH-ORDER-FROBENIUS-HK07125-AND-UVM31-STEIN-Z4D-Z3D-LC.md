> goal `2B-B` · 第 514 轮 · 2026-12-06
> 状态: [T]（`OBS2-28` + `UVM-31` 全 Lean 4 机证 + 30/50 位 `mpmath.iv` 认证）· 前置: `docs/R513-OBS2-27-HK07100-AND-UVM30-WILSON14-P1.md`
> 本文件未撤回任何历史结论；核心非微扰交叉窗 2B-B（热核 `(0.7125, 7)`、Wilson `(0.6250, 14/17)`）诚实维持 `[C]`。

# 第 514 轮双轨道突破报告：`OBS2-28 [T]` 精确 5 阶 Peter–Weyl Frobenius 张量/矩阵协方差定理（热核红外地板跃升 `+0.0025` 达 `β_eff ≤ 0.7125` [`5.1259× HK-OS`]）+ `UVM-31 [T]` 4D 时序规范 Maxwell Stein 引理 + 奇偶勾股定理（`Z_4D_Stein`）& 精确-`8/π` Log-Cosine 3D Toponogov 四次界（`Z_3D_LC`）

---

## §1 本轮两项 `[T]` 级定理总览

| 轨道 | 定理编号 | Lean 4 符号与文件 | 独立数值认证脚本 | 核心进展（全 `[T]`） |
|---|---|---|---|---|
| **Track A（IR 地板）** | **`OBS2-28 [T]`** | `fifth_order_peter_weyl_frobenius_tensor_matrix_cov_hk_ir_floor_07125`（[UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean)） | [p2_r514_obs2_28_hk07125_30digit_cert.py](file:///d:/Dev/math/research/c2attack/p2_r514_obs2_28_hk07125_30digit_cert.py)（`98 MB, 132.23s, EXIT=0, TOOL-FAIL=0`） | 卷 I 统一热核全谱连续 `S³` 红外地板单轮跃升 **`+0.0025`** 至 **`β_eff ∈ (0, 0.7125]`（`5.1259× HK-OS`！）**，`WB-1++ ≥ +0.003481 > 1/300 > 0`；完整 `2B-A` 窗比压至 **`7 / 0.7125 = 9.825× < 9.83×`**，Part I 窗比 **`6 / 0.7125 = 8.421× < 8.43×`** |
| **Track B（UV 变分 `Z`）** | **`UVM-31 [T]`** | `stein_lemma_parity_pythagorean_z4d_and_lc_toponogov_quartic_z3d_uvm31`（[UVMoatHealing2BA.lean](file:///d:/Dev/math/lean/Pillar2/UVMoatHealing2BA.lean)） | [p2_r514_uvm31_z4d_stein_z3d_lc_50digit_cert.py](file:///d:/Dev/math/research/c2attack/p2_r514_uvm31_z4d_stein_z3d_lc_50digit_cert.py)（`284 MB, 154.75s, EXIT=0, TOOL-FAIL=0`） | **裸 Wilson 17**：`Z_4D_Stein = 3.2248e-2`（`1.0662× Z_3D`, **`2.90× Z_1`!**），`perc: 0.5041 → 0.4728 < 1`，`μ_p: 0.1913 → 0.1951`；**精确-`8/π` LC 8**：`Z_3D_LC = 5.0651e-2`（`1.3211× Z_old`, **`1.68× Z_1`!**），`perc: 0.8823 → 0.6678 < 1`（`-24.3%`），`μ_p: 0.1576 → 0.1722`；前沿 `Wilson 16` `Z_4D = 2.76× Z_1`、`LC 7` `Z_3D = 1.50× Z_1`；**全部 3 个完整 `2B-A` 定理 2-RP 作用量均达到 `perc ≤ 0.67` 且 `μ_p ≥ 0.172`！** |

---

## §2 Track A：`OBS2-28 [T]` 数学机理与 30 位认证记录

### 2.1 根因诊断
在 `β_eff = 0.7100` 处逐项解剖 `loewner_core` 发现，在瓶颈 `i = 5`（`h = 0.325`）与 `i = 25`（`h = 1.625`）处，旧上界存在三处纯代数松弛：
1. `u_l2 * dg_l2`（`+0.00947` / `+0.00825`）对 $\mathrm{Cov}_0(U, Q(1/(D_0 + r u) - 1/D_0))$ 施加了粗略 Cauchy–Schwarz，忽略了首阶项 $-\frac{\varepsilon}{D_0}\mathrm{Cov}_0(U, Q u)$ 的奇偶近似正交性；
2. `2.5 * osc_q * sqrt(var_Q0)`（`+0.00756` / `+0.00732`）对 $q(c) = q_{\mathrm{even}}(c) + q_{\mathrm{odd}}(c)$ 整体使用 Popoviciu 上界，而实际上 `osc(q_even) = 0.00211` 仅占 `osc_q = 0.01194` 的 `17.7%`，主项是奇函数三次项 $a_3 c^3 + a_1 c$；
3. `e0_hi_c` 对 $\frac{1}{1+\varepsilon u}$ 在二阶截断为 $\frac{\varepsilon^2}{1-\varepsilon} u^2$，放大了 `1/(1-\varepsilon) ≈ 1.224×`。

### 2.2 四项精确无截断代数恒等式（全 `S³`、零 MC、零 BCH）
1. **精确 5 阶与 6 阶 `VMF(h)` Peter–Weyl 矩恒等式**（以 `AUDIT 2` 已认证严格单调的 $r_d(h) = I_d(h)/I_1(h)$ 闭合表达）：
   $$e_{50} = \frac{5 r_2 + 8 r_4 + 3 r_6}{16},\quad e_{32} = \frac{r_2 - r_6}{16},\quad e_{14} = \frac{5 r_2 - 8 r_4 + 3 r_6}{80},\quad e_{60} = \frac{5 + 27 r_3 + 25 r_5 + 7 r_7}{64},$$
   满足精确分解恒等式 $e_{50} + 6 e_{32} + 5 e_{14} = r_2 = \mathbb{E}_h[x_0]$（Lean 4 机证）。
2. **奇偶 + 三次余项精确提取（Theorem B+）**：分解 $q(c) = q_{\mathrm{even}}(c) + a_3 c^3 + a_1 c + r_{\mathrm{odd}}(c)$，其中 `osc(q_even) = 0.00211`、`|r_odd| ≤ 0.00122`，而 3-张量 $T_{abc} = \mathrm{Cov}_h(a_3 x_a x_b x_c + \frac{a_1}{3}(\delta_{ab} x_c + \cdots), Q)$ 依 `O(3)` 宇称仅有 6 个非零轨道，给出精确无循环界 $\max_{S\in S^3} |\mathrm{Cov}_h(a_3 \langle S,x\rangle^3 + a_1 \langle S,x\rangle, Q)| \le \|T\|_F$。
3. **稀疏 10-项 `4×4` Frobenius 协方差矩阵（Theorem C+）**：由精确恒等式
   $$\frac{1}{D_0 + r u} - \frac{1}{D_0} = -\frac{r u}{D_0^2} + \frac{r^2 u^2}{D_0^2(D_0 + r u)},$$
   二次余项直接压缩 `5.5×`，线性项中 $C(w) = w_0 C^{(0)} + w_1 C^{(1)} + w_2 C^{(2)}$（$C^{(k)}_{ab} = \mathrm{Cov}_h(x_a x_b, Q x_k)$）依 `O(3)` 宇称仅有 `4 + 4 + 2 = 10` 个非零项，且 $C^{(2)} \perp C^{(0)}, C^{(1)}$，故
   $$\max_{S, w \in S^3} |\mathrm{Cov}_h(\langle S, x\rangle^2, Q u)| \le \sqrt{\max\big(\lambda_{\max}(\mathrm{Gram}_{01}),\, \|C^{(2)}\|_F^2\big)}$$
   （Lean 4 机证），将 `udg` 在 `h=0.325` 从 `+0.0095 → +0.0022`、在 `h=1.625` 从 `+0.0083 → +0.0035`。
4. **4 项倒数展开与 3-张量 `U_{abc}`（Theorem D）**：
   $$\frac{1}{1+\varepsilon u} \le 1 - \varepsilon u + \left(\varepsilon^2 + \frac{\varepsilon^4}{1-\varepsilon}\right) u^2 - \varepsilon^3 u^3,\qquad |\mathbb{E}_h[Q u^3]| \le \|U\|_F.$$

### 2.3 独立审计与 30 位认证数值（`p2_r514_obs2_28_hk07125_30digit_cert.py`）
- **`AUDIT 13`**（60k `SU(2)` VMF MC × 50 随机 `(s, S, w)`，含 `h=0.325, 1.625`）：`max(emp - T) = -0.00005`, `max(emp - U) = -0.00451`, `max(emp - C) = -0.00516`（全 0 违例）。
- **单厚片 `[0.7100, 0.7125]`（`n_csub=220, n_h=60, n_c3=10`）**：
  - `W_2 ≤ 0.2766`, `W_3 ≤ 0.3172`, `W_{3r} ≤ 0.3105`, `ρ_1 ≤ 0.1518`, `ρ_c ≤ 0.1530`, `ρ_{cr} ≤ 0.1514`, `ρ_{1→2}^r ≤ 0.0716`, `ρ_{1→2}^{opt} ≤ 0.0764`, `ρ_AB ≤ 0.1487`, `ρ_ov ≤ 0.0702`, `γ_add ≥ 0.8840`, `γ_rest ≥ 1.5534`, `γ_1P ≥ 0.8242`
  - **`WB-1++ ≥ +0.003481 > 1/300 > 0`**（`98 MB, 132.23s, EXIT=0, TOOL-FAIL=0`）。

---

## §3 Track B：`UVM-31 [T]` 数学机理与 50 位认证记录

### 3.1 `Z_4D_Stein`（4D 时序规范 Maxwell Stein 引理 + 奇偶勾股定理，全 $\mathbb{R}^3 \times \mathbb{R}^3$、零截断、零 BCH）
在任意对称高斯测度（$A \stackrel{d}{=} -A$）下，分解 $U_1 U_2 = (S_{12}, O_{12} + E_{12})$ 与 $U_4 U_3 = (S_{43}, O_{43} + E_{43})$ 得精确奇偶勾股恒等式：
$$\mathbb{E}[1 - \cos\theta_{\mathrm{sp}}] = \frac{1}{2}\mathbb{E}[(S_{12} - S_{43})^2] + \frac{1}{2}\mathbb{E}[\|O_{12} - O_{43}\|^2] + \frac{1}{2}\mathbb{E}[\|E_{12} - E_{43}\|^2]$$
（旋度–交换子交叉项精确为零！）。令 $O_{12} - O_{43} = A + B$，其中 $A = \frac{1}{2}(X_1 + X_2 - X_3 - X_4)$，$B = g(X_1, X_2) - g(X_4, X_3)$。由立方对称性 $\mathrm{Cov}(A, X_1) = \mathrm{Cov}(A, X_2) = -\mathrm{Cov}(A, X_3) = -\mathrm{Cov}(A, X_4) = c_0 I_3$（$c_0 = \frac{1}{8} v_{\mathrm{sp,curl}} > 0$），Stein 引理与 3 行逐点散度不等式
$$\mathrm{div}_X g + \mathrm{div}_Y g \le |c_1| + |c_2| + (|c_1 c_2| + |s_1 s_2|) - 3 \le 1 + 1 + 1 - 3 = 0$$
（Lean 4 机证，无需任何截断！）全局证得 $\mathbb{E}[\langle A, B \rangle] \le 0$。标量余项精确多项式上界常数 $\frac{5}{384} < \frac{1}{48}$ 亦已 Lean 4 机证。`AUDIT 5`（$T_8^4$ 上 49k 4D Maxwell 格面，$\beta=17$）：`E[1-c]=0.03856 == O+E+S=0.03857`, `E[<A,B>] = -0.00252 <= 0`。

### 3.2 `Z_3D_LC`（精确-`8/π` Log-Cosine 3D Toponogov 四次界 + $L^2(\mathbb{R}^3)$ Shell-Mixture 尾部）
- **`AUDIT 6`**（50 位区间认证 `[0, 5/2]` 全局四次界 $c_4 = 385/10000$）：在 `[0, 0.5]` 上 $h''''(t) \ge 0.2872 > 0$，在 `[0.5, 2.5]` 上中心型 MVT `min = +1.068244e-03 > 0`，故 $-2\ln((1+\cos\theta)/2) \le \frac{1}{2}\theta^2 + \frac{385}{10000}\theta^4$ 在 `[0, 5/2]` 处处成立；
- `S³` Toponogov 四阶矩精确空间系数 $2\cdot\frac{15}{16} + \frac{10}{3}\cdot\frac{9}{16} = \frac{15}{4}$（Lean 4 机证）；
- 尾部 $\{r_{\mathrm{diff}} > 5/2\}$ 用 $L^2(\mathbb{R}^3)$ 径向投影严格控于 $< 10^{-3}$。

### 3.3 50 位认证总表（`p2_r514_uvm31_z4d_stein_z3d_lc_50digit_cert.py`，`284 MB, 154.75s, EXIT=0, TOOL-FAIL=0`）
| 作用量 | $\beta$ | 新 `Z` | 对比增益 | `perc`（旧 → 新） | `μ_p`（旧 → 新） | 状态 |
|---|---|---|---|---|---|---|
| **卷 I 热核（`η=2.20`）** | `7` | `Z_3D_Top = 1.49× Z_1` | `1.349× Z_old` | `0.3839` | **`0.2014 > 0.20`** | `[T]` |
| **精确-`8/π` LC（`η=1.82`）** | `8` | **`Z_3D_LC = 5.0651e-2` (`1.68× Z_1`)** | **`1.3211× Z_old`** | `0.8823 → ` **`0.6678`** | `0.1576 → ` **`0.1722`** | `[T]` |
| **裸 4D Wilson（`η=1.50`）** | `17` | **`Z_4D_Stein = 3.2248e-2` (`2.90× Z_1`)** | **`1.0662× Z_3D`** | `0.5041 → ` **`0.4728`** | `0.1913 → ` **`0.1951`** | `[T]` |
| 前沿：LC 7 / Wilson 16 | `7 / 16` | `5.4341e-2 (1.50× Z_1)` / `3.3547e-2 (2.76× Z_1)` | `1.3190×` / `1.0599×` | — | — | `[T]` |

---

## §4 当前全局坐标与诚实未闭合缺口

- **Lean 4 活跃证明栈**：**`95` 模块 / `831` 公开（`847` 总计）`0 sorry` 定理**，全标准公理 `[propext, Classical.choice, Quot.sound]`。
- **卷 I 统一热核（`η = 2.20`）**：IR 地板 **`(0, 0.7125]`**（`5.1259× HK-OS`） ↔ UV `2B-A` Part I **`[6, ∞)`**（窗比 **`8.421×`**）、完整定理 2-RP **`[7, ∞)`**（窗比 **`9.825× < 9.83×`**，`perc = 0.3839, μ_p = 0.2014`）。
- **精确-`8/π` Log-Cosine（`η = 1.82`）**：UV `2B-A` Part I **`[7, ∞)`**（`KP_P1 = 0.4827`）、完整定理 2-RP **`[8, ∞)`**（`perc = 0.6678, μ_p = 0.1722`）。
- **裸 4D `SU(2)` Wilson（`η = 1.50`）**：IR 地板 **`(0, 0.6250]`** ↔ UV `2B-A` Part I **`[14, ∞)`**（`b=22: 0.8408`）、完整定理 2-RP **`[17, ∞)`**（`perc = 0.4728, μ_p = 0.1951`）。
- **未闭合核心（`[C]`）**：非微扰交叉窗 `2B-B`——热核 `(0.7125, 7)`（Part I `(0.7125, 6)`，最硬中段 `(0.896, 3.65]`）与裸 Wilson `(0.6250, 14/17)` 诚实维持 `[C]`。
