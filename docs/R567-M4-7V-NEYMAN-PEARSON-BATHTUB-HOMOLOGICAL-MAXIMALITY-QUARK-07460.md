> goal `2B-B` · 第 567 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-7v` `neyman_pearson_bathtub_homological_peeling_maximality_and_quark_07460_m4_7v`：`3`-行免微积分 Neyman–Pearson Bathtub 界 + 无环单链剥离精确同调极大性 `rank(∂₂) = |E| - |V| + 1 = 3 L⁴` + `(S³)^5` 精确 `10 - 2R` 对齐距离恒等式 + 30 位 `mpmath.iv` & 自适应连续 2D 盒认证将全 4D `SU(2)` 卷 I 热核无条件奇自旋夸克禁闭地板由 `0.7400` 推进至 **`β ≤ 0.7460`** [`+11.71%` 超 `OBS2-14` `0.6678`，`+0.0242` 超 `OBS2-30` `0.7218`，逼近精确同调单链无环剥离物理极限 `0.7502` 达 **`99.44%`**！]；`TOOL-FAIL=0`） / `[C]`（核心交叉窗 `2B-B` 诚实维持 `[C]`） · 前置: `docs/R564-M4-7T-ACYCLIC-3ORIENT-PEELING-QUARK-CONFINEMENT-07400.md`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 撤回声明: 本轮无撤回项（未改动任何 Clay / `2B-A` 锁死常数 `m_IR=0.1510, eta_HK=2.20, eta_LC=1.82, eta_W=1.50`）。

# 第 567 轮：`M4-7v [T]` — 3 行 Neyman–Pearson Bathtub 界、单链无环剥离精确同调极大性（`rank(∂₂) = 3L⁴`）与全 4D `SU(2)` 卷 I 热核无条件夸克禁闭新地板 `β ≤ 0.7460`（`99.44%` 精确极限）

---

## §0 核心定理与数学意义

1. **3 行免微积分 Neyman–Pearson Bathtub 界**：
   对任意有限概率测度 `p_i ≥ 0, ∑ p_i = 1`、任意有界倾斜 `0 < m_lo ≤ H_i ≤ R_ε`（满足 `0 < q ≤ ∑ p_i H_i`）、任意可观测量 `f_i` 与任意阈值 `t ∈ ℝ`，令
   $$B(t) := \sum_i p_i \bigl(R_\varepsilon \max(0, f_i - t) - m_{\mathrm{lo}} \max(0, t - f_i)\bigr).$$
   由逐点不等式 $(f_i - t) H_i \le R_\varepsilon \max(0, f_i - t) - m_{\mathrm{lo}} \max(0, t - f_i)$ 立即同时把 `M4-7t` 中分离处理的 `h_2 = e^{-c_2 U^T P_5 U} ∈ [m_lo, 1]` 与 `h_ε ∈ [1, R_ε]` 合并为单一有界倾斜 `H = h_2 h_ε ∈ [m_lo, R_ε]` 并对 `|r_β(θ)|` 真实分布收紧比值上界：
   $$\frac{\mathbb{E}[f H]}{\mathbb{E}[H]} \;\le\; \begin{cases} t + B(t)/q, & B(t) \ge 0,\\ t + B(t)/R_\varepsilon, & B(t) \le 0. \end{cases}$$
2. **精确同调极大性定理（`H_1([0, L]^4; 𝔽_2) = 0 ⇒ |S| ≤ rank(∂₂) = |E| - |V| + 1 = 3 L⁴ + O(L³)`）**：
   任意具有下三角主元链（`M k (piv k) ≠ 0` 且 `∀ j > k, M j (piv k) = 0`）的格面子集 `S` 在 1-链空间中必线性无关（Lean 4 内经强归纳法 12 行机证）。从而在 4D 格点 `[0, L]^4` 上，任何（哪怕非取向均匀的！）单链无环剥离至多剥离 `rank(∂₂) = |E| - |V| + 1 = 3 L⁴ + O(L³)` 张格面，证明 `M4-7t` 的 3-取向剥离 `{01, 12, 23}` 达到了**100% 的精确同调极大密度**！
3. **精确 `(S³)^5` `10 - 2 R` 对齐距离恒等式**：
   $$\sum_{a=0}^4 \|S_a - e_0\|^2 = 10 - 2 R \ge 0 \qquad (R = \sum_{a=0}^4 \langle S_a, e_0\rangle),$$
   揭示对齐极值 `R = 5` 处 `P_5 = 0` 与 5-钉残差同步归零。

---

## §1 机械验证台账（`AGENTS.md §1, §7`）

| 项 | 文件 / 工具 | 状态 / 指标 |
|---|---|---|
| **30 位 `mpmath.iv` + 自适应连续 2D 盒认证** | [p2_r567_m47v_neyman_pearson_bathtub_quark_07460_cert.py](file:///d:/Dev/math/research/c2attack/p2_r567_m47v_neyman_pearson_bathtub_quark_07460_cert.py) (`mem_guard.ps1`) | `EXIT=0, VIOL=0, TOOL-FAIL=0`, `peak=36 MB, elapsed=80.8s`：`1,000` 组 Bathtub 随机验证 `max_viol=0.00e+00`；`L=2,3` 同调秩验证；连续盒认证 **`β=0.7400: 1.984900 < 2`**, **`β=0.7450: 1.995316 < 2`**, **`β=0.7460: 1.998703 < 2`**（诚实截止 `0.7470: 2.002093 ≥ 2`；精确对齐物理极限 `0.7502`，达到 `99.44%`！） |
| **Lean 4 形式化** | [UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean) | `neyman_pearson_bathtub_homological_peeling_maximality_and_quark_07460_m4_7v`（`0 errors, 0 warnings, 0 sorry`，标准公理 `[propext, Classical.choice, Quot.sound]`） |
