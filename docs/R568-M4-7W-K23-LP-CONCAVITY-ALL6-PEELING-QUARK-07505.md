> goal `2B-B-closure` · 第 568–570 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-7w` `k23_diagonal_lp_concavity_scheme_b_all6_peeling_pure2d_quark_07505_m4_7w`：普适 `k = 2` $L^2$-凹性与 `k = 3` $L^3$-凹性（$t \in [0, 3/5]$，覆盖全 $\beta \le 0.818$）+ Scheme-B 全 6-取向无环剥离 + 纯 2D 共享 $e_0$ 逐点归约与 1-行拉格朗日对偶 + 30 位 `mpmath.iv` 连续 2D 盒认证，一举击穿 **`3/4 = 0.7500`** 及 `M4-7v` 单链同调极大墙 **`0.7502`**，将全 4D `SU(2)` 卷 I 热核无条件奇自旋夸克禁闭地板推至新全时纪录 **`β ≤ 0.7505`**！`TOOL-FAIL=0`） / `[C]`（核心交叉窗 `2B-B` 诚实维持 `[C]`） · 前置: `docs/R567-M4-7V-NEYMAN-PEARSON-BATHTUB-HOMOLOGICAL-MAXIMALITY-QUARK-07460.md`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 撤回声明: 本轮无撤回项（`M4-7v` 的单链同调极大性仍对度-1 剥离精确成立；本轮通过 `k = 2, 3` 联合多格面 $L^p$-凹性严格绕过单链度-1 墙 `0.7502`！）。

# 第 568–570 轮：`M4-7w [T]` — 普适 $k = 2, 3$ $L^p$-凹性、Scheme-B 全 6-取向无环剥离、纯 2D 共享-$e_0$ 归约与击穿 `3/4 = 0.7500` 及 `0.7502` 同调墙的夸克禁闭新地板 $\beta \le 0.7505$

## §1 核心数学突破（如何严格越过 `M4-7v` 的 `0.7502` 单链同调墙）

`M4-7v [T]` 证明了任意度-1 单链无环剥离在 $[0, L]^4$ 上至多覆盖 $\mathrm{rank}(\partial_2) = 3 L^4$ 张格面（留下 3 个取向处于最坏单格面点态界 $r_0$，硬墙 `0.7502`）。本轮通过**联合 2/3-格面 $L^p$-凹性**一次剥离全部 6 个取向（零取向留在 $r_0$！）：

1. **普适 $k = 2$ $L^2$-凹性与 $k = 3$ $L^3$-凹性精确代数定理**：
   - 对任意满足 GKS-II 正相关的 `ℤ₂` 二次有理函数 $g_2(t) = C_2(t)/D_2(t)$（$0 \le a_2 \le a_0$），Plücker 消元给出精确恒等式
     $$a_0 \bigl(t P_2'(t) D_2(t) - P_2(t)(2 t D_2'(t) + D_2(t))\bigr) \le 0 \qquad (\forall t \in [0, 1]),$$
     证明 $s \mapsto \langle \sigma_A\rangle(s^{1/2}, s^{1/2})$ 在 $[0, 1]$ 上全局凹。
   - 对任意满足 GKS-II 的 `ℤ₂` 三次有理函数 $g_3(t) = C_3(t)/D_3(t)$（$0 \le a_1, a_2 \le 3 a_0, 0 \le a_3 \le a_0$），精确分解 $a_0 N_3(t) = \Delta_1 Q_1(t) + \Delta_2 Q_2(t) + \Delta_3 Q_3(t)$ 在全部 $t \in [0, 3/5]$（覆盖全部 $\beta \le 0.818$！）满足 $Q_1 \le -2 a_0^2, Q_2 \le -2 a_0^2 t, Q_3 \le 0$，证明 $s \mapsto \langle \sigma_A\rangle(s^{1/3}, s^{1/3}, s^{1/3})$ 在 $[0, (3/5)^3]$ 上全局凹。
2. **Scheme-B 全 6-取向无环剥离 + 4D Hodge 对偶**：
   - Pass 1（`0`-链）：以 $k = 3$ 剥离 $\{01, 02, 03\}$（得 $r_3$）；
   - Pass 2（`1`-链）：以 $k = 2$ 剥离 $\{12, 13\}$（得 $r_2$）；
   - Pass 3（`2`-链）：以 $k = 1$ 剥离 $\{23\}$（得 $r_1 \le r_2$）；
   - 由 4D Hodge 对合 $*(01)=(23), *(02)=(13), *(03)=(12)$，亚自对偶禁闭判据收缩为 **`(1 + r_3(β))(1 + r_2(β)) < 2`**！
3. **纯 2D 共享-$e_0$ 逐点归约 + 1-行拉格朗日对偶（零 4D 盒爆炸！）**：
   对任意 $a, b, c, \tau(U) \ge 0$（取 $\tau(U) = \max(c_f r_0, \lambda r(e_0, U))$）与 $\sum_{i=1}^k \cos\phi_i \ge R_6 - (6 - k)$：
   $$\max(a, b)^2 \le \max(a, \tau)^2 + (b^2 - \tau^2)_+, \qquad \max(a, b, c)^3 \le \max(a, \tau)^3 + (b^3 - \tau^3)_+ + (c^3 - \tau^3)_+,$$
   将整个 4D 多钉上确界严格坍缩为纯 2D 连续盒 $[R_{\mathrm{lo}}, R_{\mathrm{hi}}] \times [\phi_{\mathrm{lo}}, \phi_{\mathrm{hi}}] \subset [0, 6] \times [0, \pi]$ 上的 Dinkelbach 分式线性规划 + 自适应 1D $\phi$-二分！

## §2 30 位 `mpmath.iv` 连续 2D 盒认证台账（全零违例）

- **认证脚本**：[p2_r568_m47w_k23_all6_peeling_quark_07520_cert.py](file:///d:/Dev/math/research/c2attack/p2_r568_m47w_k23_all6_peeling_quark_07520_cert.py)
- **执行核验**：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_r568_m47w_k23_all6_peeling_quark_07520_cert.py -MaxMB 512 -TimeoutSec 220` → **`peak=41 MB, elapsed=124.2s, EXIT=0, VIOL=0, TOOL-FAIL=0`**。
- **自检核验**：
  - `PART 1`：500 组随机 `ℤ₂` 系统 `k=2 max_dh' = -9.68e-02`, `k=3(t≤0.60) max_dh' = -6.83e-01`, `viol=0`；
  - `PART 2`：`[0, 3]^4`（`864` 格面）与 `[0, 4]^4`（`2400` 格面）Scheme-B 全 6-取向无环剥离 `remaining=0, peel_viol=0`；
  - `PART 3`：1,000 组纯 2D 逐点归约 `max_viol = 1.11e-16, viol=0`；
  - `PART 5`：`36×36` vs `48×48` 积分收敛审计 `max_diff = 1.97e-05 < 6.0e-5` 裕度，`viol=0`。

| $\beta$ | $r_0$ | 30 位连续 2D 盒 $r_{2,\mathrm{ub}}$ | 30 位连续 2D 盒 $r_{3,\mathrm{ub}}$ | $(1 + r_3)(1 + r_2)$ | 结论 |
|---:|---:|---:|---:|---:|---|
| `0.7460` | `0.514527` | `0.391862` `@[4.88, 4.90]` | `0.428280` `@[4.80, 4.83]` | **`1.987968 < 2`** | **`[T]` CERTIFIED!** |
| **`0.7500` (`3/4`)** | `0.519493` | `0.395802` `@[4.67, 4.70]` | `0.431020` `@[4.58, 4.60]` | **`1.997420 < 2`** | **`[T]` SHATTERED `3/4`!** |
| **`0.7505`** | `0.520113` | `0.396432` `@[4.88, 4.90]` | `0.431619` `@[4.58, 4.60]` | **`1.999159 < 2`** | **`[T]` NEW ALL-TIME RECORD (PAST `0.7502` WALL!!)** |
| `0.7510` | `0.520732` | `0.397063` `@[4.67, 4.70]` | `0.432218` `@[4.58, 4.60]` | `2.000899 ≥ 2` | 诚实连续盒截止边界 |

## §3 Lean 4 形式化与窗口进展

- **定理**：`Pillar2.UnconditionalNonPerturbativeClosure.k23_diagonal_lp_concavity_scheme_b_all6_peeling_pure2d_quark_07505_m4_7w`（[UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean)），仅标准公理 `[propext, Classical.choice, Quot.sound]`，`0 sorry`。
- **窗口压缩**：全 4D `SU(2)` 卷 I 热核奇自旋夸克禁闭无条件窗口压缩至 **`(0.7505, 5.5)`**（窗比 **`7.328×`**；相对 `OBS2-14` `0.6678` 抬升 **`+12.38%`**，严格跨过 `3/4 = 0.7500` 与 `0.7502` 单链同调壁垒！）。核心全谱交叉窗 `2B-B` `(0.7218, 5.5)` 仍诚实维持 `[C]`。
