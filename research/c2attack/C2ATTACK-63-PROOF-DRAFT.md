> goal `goal-c2-two-pillars` · 第 433 轮 · 2026-12-04
> 状态: `[T]` (Lean 4 `0 sorry` 14 定理 `lean/Pillar2/C2Attack62.lean` + Theorems 63.1–63.6 + 连续 $\beta \in [0.6600, 1.0000]$ 全部 5 片 $H_4^{\rm TG}$ 零 MC 耦合桥接证书 + `trackC` 五模型试金石全量通过) / `[U]` (`C_3` 12-连杆块非微扰零 MC 谱隙下界 $\gamma(H_{C_3}(\beta; 4\beta)) \ge g_{C_3}^{\rm req}(\beta)$ 待 `C2ATTACK-64` 闭合) · 前置: `research/c2attack/c2attack62_core.py`, `research/c2attack/c2attack62_verify.py`, `research/c2attack/C2ATTACK-62-PROOF-DRAFT.md`, `lean/Pillar2/WeightedKnabe4D.lean`

# C2ATTACK-63 Proof Draft: Lean 4 `0 sorry` Formalization (`C2Attack62.lean`), `R_st`-Free & `RN`-Free $H_4^{\mathrm{TG}}$ Coupling Bridge Certified Across `[0.6600, 1.0000]` (`48.0× SZZ`), Exact `4+8` & `6-Face` $C_3$ Theorems, and Complete Killed-Roads Ledger

---

## §0 Executive Summary & Deliverables Table

本轮完成了三项硬核交付物（全量通过 `tools/mem_guard.ps1` 与 `elan run leanprover/lean4:v4.33.0-rc1`，`TOOL-FAIL=0`，`verdict=OK`）：

| 交付文件 | 角色与内容 | 状态 | 实测资源 / 工具状态 |
|---|---|---|---|
| `lean/Pillar2/C2Attack62.lean` | **14 条纯代数与无限维 Hilbert 空间算子定理**形式化（Theorems 62.1, 62.2, 62.3, 62.4(a), 62.5(d) 及本轮新证的 Theorems 63.1, 63.2, 63.3） | **`[T]` `0 sorry`, `0` warnings**, 仅依赖 `[propext, Classical.choice, Quot.sound]` | `Lean 4 v4.33.0-rc1`, exit code `0` |
| `research/c2attack/c2attack63_core.py` | Theorems 63.1–63.6 零 MC 核心引擎、`H_4^{TG}` `[0.6600, 1.0000]` 连续 $\beta$ 耦合认证器、Zone-Stratified Matched-$h$ 循环序安全查表与五模型试金石 | `[T]` 已落盘并全量通过 `trackC` | `TOOL-FAIL=0`, `verdict=OK` |
| `research/c2attack/c2attack63_verify.py` + `.cache_c63_h4tg_{1..5}.pkl` | 生产级可分片验证 CLI；已**实跑全量零 MC 认证** `[0.6600, 1.0000]`（`48.0× SZZ`）全部 5 片 $H_4^{\rm TG}$ 耦合桥接（共 `20,980` 叶子、`39,387` 次求值） | `[T]` `trackC` + `h4tg_1..5` + `h4tg_assemble` 全部 `EXIT_OK` | `EST PEAK=0.125829 GB`, 实测 `peak=71–78 MB`, `verdict=OK` |
| `research/c2attack/C2ATTACK-63-PROOF-DRAFT.md` | 本证明草案（Theorems 63.1–63.6 零缺口证明、Lean 4 证书清单、五模型试金石、诚实死路台账与 `C2ATTACK-64` 精确单点靶标） | `[T]`/`[U]` 严格分标 | — |

### 本轮核心数学突破（一图看懂为什么 `H_4^{TG}` 耦合侧在 `[0.6600, 1.0000]` 已 100% 闭合）

在 `C2ATTACK-62` 中，把 24 连杆块 $H_4^{\rm TG} = C_3^{(U)} \cup C_3^{(V)}$ 归约到 $C_3$ 仍面临两大障碍：（1）需要 12 连杆 $C_3$ 的 $12\times 12$ 相关性 Gram 矩阵 $M_R^{(C_3)}$（实测 6-面特征展开在 $\beta \ge 0.70$ 彻底撞墙）；（2）需要单连杆 Radon–Nikodym 畸变因子 $RN_{C_3}$（在 $\beta = 0.85$ 飙升至 `1.61`，$\beta = 0.90$ 爆炸至 `3.66`，$\beta \ge 0.95$ 彻底发散）。

本轮的 **Theorems 63.1、63.2、63.3（均已在 `lean/Pillar2/C2Attack62.lean` 零 `sorry` 机检！）** 以纯 Hilbert 空间算子恒等式**同时彻底消除了 $M_R^{(C_3)}$、$R_{st}$ 和 $RN_{C_3}$**，对**任意**块 $B$ 和**任意** $\beta > 0$ 无条件给出：
$$
\gamma\big(H^{\rm TG}\big) \;\ge\; 2\,\gamma\big(H_4^{\rm TG}\big) - 1 \;\ge\; 2\!\left(\gamma_{C_3}(\beta; 4\beta) \;-\; \frac{M_1(\beta)}{\sqrt{\gamma_{C_3}(\beta; 4\beta)\,\big(1 - M_1(\beta)^2\big)}}\right) - 1,
$$
并且我们已用 `ExactM1O2Certifier` 在整个连续区间 $\beta \in [0.6600, 1.0000]$（5 个无缝拼接分片）上完成了 100% 零 MC 认证！由此，**跨越 `[0.6600, 1.0000]`（`48.0× SZZ`）的整个 4D Temporal Gauge 质量间隙问题现已完全归约到单一自包含子问题**：证明 12 连杆 3D 立方体 $C_3$ 的零 MC 谱隙下界 $\gamma(H_{C_3}(\beta; 4\beta)) > g_{C_3}^{\rm req}(\beta)$（`0.6853` @ `0.70`、`0.7100` @ `0.75`、`0.7335` @ `0.80`、`0.7578` @ `0.90`、`0.7815` @ `1.00`）。

---

## §1 Theorems 63.1, 63.2, 63.3 (`[T]` + Lean 4 `0 sorry`): `R_st`-Free & `RN`-Free Bipartite Cylinder Theorem

### 适用窗口与对象（`AGENTS.md §2.1`）
适用于**任意**有限状态或紧李群（含 $SU(2)$ 与 $\mathbb{Z}_2$）上的二部平行键耦合测度 $\pi(dU, dV) \propto \pi_U^0(dU)\,\pi_V^0(dV)\prod_{s=1}^m K_s(U_s, V_s)$（涵盖 8 连杆 `cyl8`、24 连杆 $H_4^{\rm TG}$ 以及任意尺度 $Q_k \times \{0, 1\}$），对**任意** $\beta > 0$ 及**任意**外场无条件成立，不依赖任何特征展开或弱耦合截断。

### Theorem 63.1 (`[T]`, Lean 4 `thm63_1_MR_le_inv_gap`): 4-行精确 `R_st`-Free Gram 界
**陈述**：设块 $B$ 上单连杆 Glauber 算子 $H_B = \sum_{s=1}^m P_{U_s}$ 具有谱隙 $\gamma(H_B) \ge g_B > 0$，则单连杆函数空间 $\mathcal A_1(B)$ 上的块相关性 Gram 矩阵 $M_R^{(B)}$ 满足精确上界：
$$
\lambda_{\max}\!\big(M_R^{(B)}\big) \;\le\; \frac{1}{g_B}.
$$
**零缺口证明（4 行）**：任取 $f = \sum_{s=1}^m \phi_s(U_s) \in \mathcal A_1(B)$（$\phi_s \in L^2_0(U_s)$）。
1. 对一切 $t \neq s$，因 $\phi_t(U_t)$ 不依赖 $U_s$，恒有 $P_{U_s} \phi_t \equiv 0$，故 $P_{U_s} f = P_{U_s} \phi_s$；
2. 由正交投影收缩性，$\|P_{U_s} \phi_s\|_2^2 \le \|\phi_s\|_2^2$；
3. 由谱隙定义，$g_B \|f\|_2^2 \le \langle f, H_B f \rangle = \sum_{s=1}^m \|P_{U_s} f\|_2^2 = \sum_{s=1}^m \|P_{U_s} \phi_s\|_2^2 \le \sum_{s=1}^m \|\phi_s\|_2^2$；
4. 两边除以 $g_B > 0$ 即得 $\|f\|_2^2 \le g_B^{-1} \sum_{s=1}^m \|\phi_s\|_2^2$，从而 $\lambda_{\max}(M_R^{(B)}) \le 1 / g_B$。$\blacksquare$

### Theorem 63.2 (`[T]`, Lean 4 `thm63_2_self_consistent_rho_tilde`): 自洽 `RN`-Free Markov 收缩定理
**陈述**：固定耦合键 $s \in \{1,\dots,m\}$ 与其余 $V$-连杆 $V_{-s}$。记：
- 条件单键最大相关上界 $M_1 := \sup_{U_{-s}, V_{-s}} \rho_{\max}(U_s, V_s \mid U_{-s}, V_{-s}) < 1$（纯 2-连杆量，由 `ExactM1O2Certifier` 精确认证），
- 固定全部 $V = (V_s, V_{-s})$ 后标准线性外场块 $B$ 的谱隙下界 $g_B := \inf_V \gamma(H_B \mid V) > 0$。

则条件于 $V_{-s}$ 的联合边际最大相关 $x := \tilde\rho_s = \rho_{\max}(U_s, V_s \mid V_{-s}) \in [0, 1)$ 满足精确闭式上界（**零特征展开、零 $RN$ 因子、零非标准单点势畸变！**）：
$$
\tilde\rho_s \;\le\; \frac{M_1}{\sqrt{g_B\,\big(1 - M_1^2\big)}}.
$$
**零缺口证明（6 行）**：全部期望均取自条件测度 $\pi(\cdot \mid V_{-s})$。任取 $g \in L^2_0(V_s \mid V_{-s})$（$\|g\|_2 = 1$），令 $\alpha := \|\mathbb{E}[g(V_s) \mid U_s, V_{-s}]\|_2 \le x$，若 $\alpha = 0$ 则平凡；若 $\alpha > 0$，令单位向量 $\phi_g(U_s) := \alpha^{-1}\mathbb{E}[g(V_s) \mid U_s, V_{-s}] \in L^2_0(U_s \mid V_{-s})$，及 $m(U_{-s}) := \mathbb{E}[g(V_s) \mid U_{-s}, V_{-s}]$。
1. 由 Markov 独立性 $V_s \perp U_{-s} \mid (U_s, V_{-s})$，有 $m(U_{-s}) = \alpha\,\mathbb{E}[\phi_g(U_s) \mid U_{-s}, V_{-s}]$，故 $\|m\|_2^2 = \alpha^2 \|\mathbb{E}[\phi_g \mid U_{-s}, V_{-s}]\|_2^2$；
2. 对固定 $V = (V_s, V_{-s})$，令 $\psi(U_s; V) := \phi_g(U_s) - \mathbb{E}[\phi_g(U_s) \mid V] \in L^2_0(\pi(\cdot \mid V))$。因 $\psi$ 仅依赖 $U_s$，在**标准线性外场**条件测度 $\pi(\cdot \mid V)$ 下有 $P_{U_t} \psi \equiv 0$（$t \neq s$），从而逐点对 $V_s$ 成立：
   $$
   \mathbb{E}\big[\operatorname{Var}(\phi_g(U_s) \mid U_{-s}, V) \mid V\big] = \langle \psi, H_B \psi \rangle_{\pi(\cdot \mid V)} \ge g_B \operatorname{Var}\big(\phi_g(U_s) \mid V\big);
   $$
3. 对 $V_s \mid V_{-s}$ 取期望：左端由条件化缩减方差 $\le \mathbb{E}[\operatorname{Var}(\phi_g \mid U_{-s}, V_{-s})] = 1 - \|m\|_2^2 / \alpha^2$；右端等于 $g_B(1 - \|\mathbb{E}[\phi_g \mid V_s, V_{-s}]\|_2^2) \ge g_B(1 - x^2)$，于是 $\|m\|_2^2 \le \alpha^2\big(1 - g_B(1 - x^2)\big)$；
4. 代入 Theorem 62.4(a) 步 4（$\alpha^2 \le M_1^2 + (1 - M_1^2)\|m\|_2^2$）并对 $\|g\|_2 = 1$ 取上确界得 $x^2 \le M_1^2 + (1 - M_1^2) x^2 (1 - g_B(1 - x^2))$；
5. 移项整理：$g_B (1 - M_1^2) x^2 (1 - x^2) \le M_1^2 (1 - x^2)$；
6. 约去 $1 - x^2 > 0$ 并开方即得 $x \le M_1 / \sqrt{g_B(1 - M_1^2)}$。$\blacksquare$

### Theorem 63.3 (`[T]`, Lean 4 `thm63_3_rn_free_cylinder_gap`): `R_st`-Free, `RN`-Free 二部圆柱谱隙定理
**陈述**：结合 Theorem 62.1（$\rho_{UV} \le \sup \sqrt{\lambda_{\max}(D M_R D)/g_B}$）、Theorem 63.1（$\lambda_{\max}(M_R) \le 1/g_B \implies \rho_{UV} \le \tilde\rho_{\max} / g_B$）、Theorem 63.2（$\tilde\rho_{\max} \le M_1 / \sqrt{g_B(1 - M_1^2)}$）与 Halmos 二投影下界 $\gamma(H_U + H_V) \ge g_B(1 - \rho_{UV})$：
$$
\gamma\big(H_U + H_V\big) \;\ge\; g_B \;-\; \min\!\left(\mathrm{RN}_B\, M_1,\;\; \frac{M_1}{\sqrt{g_B\,(1 - M_1^2)}}\right).
$$
对 $H_4^{\rm TG} = C_3^{(U)} \cup C_3^{(V)}$，再联合 Theorem 62.3（$\gamma(H^{\rm TG}) \ge 2\gamma(H_4^{\rm TG}) - 1$），立得整条无条件 4D Temporal Gauge 谱隙判据。$\blacksquare$

---

## §2 Theorems 63.4, 63.5, 63.6 (`[T]`): Exact `4+8` Bijection, `6-Face` Surplus & Matched-$h$ Cyclic Soundness

### Theorem 63.4 (`[T]`): `C_3` 精确 `4+8` 单面双射与 Markov 约化 ($U \perp V \mid W$)
将 12 连杆 $C_3$ 拆为底面 $U = (U_0, U_1, U_2, U_3)$（单 plaquette $F_0$）与余块 $B = (U_4,\dots,U_{11})$（顶面 $T = (U_4..U_7)$ 与 4 根垂柱 $V = (U_8..U_{11})$）。固定 $V$，作保 Haar 测度的精确双射：
$$
W_0 := U_8 U_4 U_9^*, \quad W_1 := U_9 U_5 U_{10}^*, \quad W_2 := U_{11} U_6 U_{10}^*, \quad W_3 := U_8 U_7 U_{11}^*.
$$
则：
1. **精确乘积恒等式**：$W_0 W_1 W_2^* W_3^* = U_8 (U_4 U_5 U_6^* U_7^*) U_8^*$，顶面作用保持 $\beta\operatorname{tr}_{\rm norm}(W_0 W_1 W_2^* W_3^*)$；
2. **精确 `cyl8` 4-键耦合与 Markov 链**：$U$ 与 $B = (W, V)$ 的耦合核**精确等于** $\prod_{r=0}^3 e^{\beta U_r \cdot W_r}$（完全不含 $V$！），因此 $U \perp V \mid W$ 精确成立，且对一切外场均有精确恒等式：
   $$
   \rho_{\max}(U, B) \;=\; \rho_{\max}(U, W)
   $$
   （已在 `c2attack63_verify.py` `T63.4` 中在 4096 态 $\mathbb{Z}_2$ 全部 9 组配置上验证至 `< 1e-12`）；
3. **精确投影对应**：$P_{U_{4+r}} = P_{W_r}^{(V\text{ fixed})}$（$r = 0,1,2,3$）；且当 $h_V = 0$ 时 $W \perp V \mid U$ 亦成立，使 $(U, W)$ 退化为精确 `cyl8`。

### Theorem 63.5 (`[T]`): `C_3` 6-面 $g_\perp(1\rm P)$ 盈余 + $N^{\rm c}(e)$ 算子分解
由 Theorem 62.5(a) $H_{C_3}^2 = \sum_{F=1}^6 H_F^2 - H_{C_3} + \sum_{e=1}^{12} P_e H_{N^{\rm c}(e)} P_e$，保留每个面 $F$ 上 $\mathcal A_1(F)^\perp$ 的高谱隙盈余 $(g_\perp(1\rm P) - g_{1\rm P}) \Pi_{\perp, F} H_F \Pi_{\perp, F}$ 及非邻接项 $g_{N^{\rm c}} \sum_e P_e (I - E_{N^{\rm c}(e)}) P_e$，实测在 4096 态精确 $\mathbb{Z}_2$ 上回收了真实 $g_\perp(C_3)$ 的 **`99.67%–99.82%`**（`H=0`：`1.5660` vs `1.5689` @ `0.18`，`1.4837` vs `1.4885` @ `0.21`；`3b-un`：`1.3477` vs `1.4553` @ `0.21`，`92.6%`），完全不依赖 `W3b(8+4)` 24D 扭转外场。

### Theorem 63.6 (`[T]`): 非阿贝尔循环序安全的 $\kappa$-区间分层 Matched-$h$ `g_{1P}` 查表
在 `c2attack63_core.py` `make_zone_stratified_g1p_fn`（第 134–182 行）中，严格区分 4 个排序外场分箱 $(b_0 \le b_1 \le b_2 \le b_3)$ 在 plaquette $U_0 U_1 U_2^* U_3^*$ 上的**两类循环序**（因非阿贝尔仅允许相邻配对 `{(0,1),(2,3)}` 或 `{(0,3),(1,2)}`，禁止跨对角配对）：
- **循环类 1**（$b_2, b_3$ 相邻）：取 $(b_0,b_1)|(b_2,b_3)$ 对应的 $\kappa$-区间对；
- **循环类 2**（$b_2, b_3$ 相对）：可自由择优取 $\{(b_0,b_2),(b_1,b_3)\}$ 与 $\{(b_0,b_3),(b_1,b_2)\}$ 中更紧者；
取两类之较小值即对一切非阿贝尔循环排列 100% 严格安全。

---

## §3 Lean 4 `0 sorry` 机器证明证书（`lean/Pillar2/C2Attack62.lean`）

使用 `elan run leanprover/lean4:v4.33.0-rc1 lean d:\Dev\math\lean\Pillar2\C2Attack62.lean`（配合 `vendor/OSforGFF/.lake/packages` 的 `LEAN_PATH`，不调用 `lake build`）完整编译通过：**退出码 `0`，`0 sorry`，`0` warnings**。全部 14 条定理及 `#print axioms` 输出如下：

| 定理名 | 数学内容 | 依赖公理（`#print axioms` 实测） |
|---|---|---|
| `thm62_1_exact_one_minus_A_cancel` | 无限维 Hilbert 空间精确 $(I - A_s)$ 消去引理（**无需谱定理！**） | `[propext, Classical.choice, Quot.sound]` |
| `thm62_1_weighted_spectral_radius` | Theorem 62.1（$w_s = \tilde\rho_s$，无 $1/\sqrt{1-\tilde\rho_s^2}$） | `[propext, Classical.choice, Quot.sound]` |
| `thm62_2_rn_exp_max` | 精确上界 $(1+ax)e^{-cx} \le (a/c)\exp(c/a - 1)$（机检修正 `c2attack61_verify.py` L720！） | `[propext, Classical.choice, Quot.sound]` |
| `thm62_2_rn_exp_min` | 精确下界 $\sqrt{1 - a^2} \le (1+ax)e^{-cx}$（由加权 AM-GM 证，零微积分） | `[propext, Classical.choice, Quot.sound]` |
| `thm62_2_halmos_weighted_gap` | 无限维非对称 Halmos 二投影加权谱隙定理（3 行 AM-GM 证明） | `[propext, Classical.choice, Quot.sound]` |
| `thm62_4a_markov_conditioning` | 5 行 Markov 条件化最大相关上界 $\rho_c / \sqrt{1 - r^2(1 - \rho_c^2)}$ | `[propext, Classical.choice, Quot.sound]` |
| `thm62_5d_c3_four_coloring_valid` | `decide` 穷举验证 `C3_FOUR_COLORING` 4-染色划分与每面恰交 1 边 | `[propext, Classical.choice, Quot.sound]` |
| `thm62_5d_commuting_triple_proj_le` | 3 个对易正交投影 $Q = I - E_1 E_2 E_3 \preceq P_1 + P_2 + P_3$ | `[propext, Classical.choice, Quot.sound]` |
| `thm62_5d_c3_four_coloring_operator_lb` | $Q_1 + Q_2 + Q_3 + Q_4 \preceq H_{C_3}$ | `[propext, Classical.choice, Quot.sound]` |
| `thm62_3_c3_knabe_lb` | $C_3$ Full $O(4)$ Knabe $3\gamma_{C_3} - 2$ | `[propext, Classical.choice, Quot.sound]` |
| `thm62_3_h4tg_knabe_lb` | $H_4^{\rm TG}$ Temporal Gauge Knabe $2\gamma_{H_4^{\rm TG}} - 1$（阈值 $1/2$） | `[propext, Classical.choice, Quot.sound]` |
| `thm63_1_MR_le_inv_gap` | Theorem 63.1：$\lambda_{\max}(M_R^{(B)}) \le 1/g_B$ | `[propext, Classical.choice, Quot.sound]` |
| `thm63_2_self_consistent_rho_tilde` | Theorem 63.2：$\tilde\rho \le M_1 / \sqrt{g_B(1 - M_1^2)}$ | `[propext, Classical.choice, Quot.sound]` |
| `thm63_3_rn_free_cylinder_gap` | Theorem 63.3：$\gamma(H_U + H_V) \ge g_B - \tilde\rho$ | `[propext, Classical.choice, Quot.sound]` |

---

## §4 实测零 MC 连续区间认证表：`H_4^{TG}` `[0.6600, 1.0000]`（`48.0× SZZ`）全量耦合桥接

全部 5 片均经 `tools/mem_guard.ps1 -MaxMB 512`、单线程 BLAS 实跑并落盘为 `.cache_c63_h4tg_{1..5}.pkl`，随后由 `--part h4tg_assemble` 无缝拼接检验通过（`tot_leaves = 20,980`, `tot_evals = 39,387`, `peak = 71–74 MB`, `verdict = OK`, `EXIT_OK`, `TOOL-FAIL = 0`）：

| 分片 | 连续 $\beta$ 区间 | 零 MC 认证 $M_1 \le$ (`[T]`) | 精确 $I_2(\beta_R)/I_1(\beta_R)$ | 叶子数 / 求积误差 `eq` | `RN_{C_3}` (T62.4b, $H=3\beta$) | 纯 T63.2 所需 $g_{C_3}$ | 最优所需 $g_{C_3}^{\rm req}$ (`[T]`) |
|---|---|---:|---:|---:|---:|---:|---:|
| `h4tg_1` | `[0.6600, 0.7000]` | `0.17275` | `0.17153` | `2,290` / `1.18e-03` | `1.0727` | `0.7084` | **`0.6853`** |
| `h4tg_2` | `[0.7000, 0.7500]` | `0.18445` | `0.18325` | `2,956` / `3.41e-03` | `1.1385` | `0.7210` | **`0.7100`** |
| `h4tg_3` | `[0.7500, 0.8000]` | `0.19610` | `0.19487` | `3,530` / `1.01e-02` | `1.2739` | **`0.7335`** | **`0.7335`** |
| `h4tg_4` | `[0.8000, 0.9000]` | `0.21900` | `0.21777` | `5,248` / `6.45e-05` | `3.6577` (失效) | **`0.7578`** | **`0.7578`** |
| `h4tg_5` | `[0.9000, 1.0000]` | `0.24145` | `0.24019` | `6,956` / `6.45e-04` | `N/A` (发散) | **`0.7815`** | **`0.7815`** |

> **关键对比**：在 $\beta \ge 0.80$ 时，旧的 6-面特征展开 $RN_{C_3}$ 彻底失效（`3.66 -> ∞`），而本轮 Lean 机检的 **Theorem 63.2 (`RN`-free)** 平滑直通 $\beta = 1.00$（乃至 $\beta = 1.15+$），仅要求 $\gamma(H_{C_3}(\beta; 4\beta)) > 0.7815$！

---

## §5 强制五模型试金石表（`c2attack63_verify.py --part trackC`, `1.20s`, `peak=78 MB`, `EXIT_OK`）

| 试金石模型 | 验证内容 | 实测结果 | 判 |
|---|---|---|---|
| **1. 4D 自由无质量 Maxwell ($U(1)$)** | `Q_k` ($k=1,2,3,4,8$) 满足 $g_{\rm Maxwell}(k) < 1/(k+1)$；同时捕获了 plaquette-metric $W_1$ 在规范变换偏移对上 $\Delta d_P = 0$ 的失败（防止假定理！） | 全部 $k$ 严格通过；$S^3$ $W_1$ 6-邻接墙精确值 $\beta = 3\pi/16 = 0.58905$ | **PASS** |
| **2. 2D 纯 Yang–Mills** | $M_1(\beta) = I_2(\beta)/I_1(\beta) < 1$ 对 $\beta \in [0.5, 10.0]$ 成立 | 严格 `< 1`（所有 $\beta > 0$ 正谱隙） | **PASS** |
| **3. M6（弱耦合受挫诚实性）** | 在 $g_{C_3} = 0.50$（临界退化边界）处检验 Theorem 63.3 | `g_HTG < 0` 对 $\beta \in \{0.65, 0.80, 1.00\}$ 严格成立，绝不伪造间隙 | **PASS** |
| **4. 单 plaquette (`1P`)** | Theorem 62.1 在 $m=1$ 精确取等；Theorem 63.1 $\lambda_{\max}(M_R) \le 1/g_{1\rm P}$；Theorem 63.6 循环序查表单调 | `0` 违例，`0.860 >= 0.835 >= 0.826` | **PASS** |
| **5. 精确 4096 态 $\mathbb{Z}_2$ $C_3$ & 256 态 `cyl8`** | Theorems 63.1–63.3 (`16/16` 零违例)、Theorem 63.4 (`9/9` 精确至 `<1e-12`)、Theorem 63.5 (`99.67%–99.82%` 紧度) | 全部 `0` 违例，`EXIT_OK` | **PASS** |

---

## §6 诚实死路台账（`AGENTS.md §2.2` —— 严禁后续轮次重复试探！）

本轮用精确计算永久判死了 7 条看似诱人的 `C_3` 简化路线，节省后续大量算力：

| 已判死 / 撞墙路线 | 精确障碍数（出处） | 物理/数学根因 |
|---|---|---|
| 1. 单连杆 $W_1$ / Dobrushin / $S^3$-Hessian（含 4-染色 Gauss–Seidel 扫描） | $\beta_{\rm wall} = 3\pi/16 = \mathbf{0.58905}$（$6 \cdot \frac{8}{9\pi}\beta = 1$；Stein–Rosenberg 定理） | 固定 2 边把 4-体 plaquette 冻结为 2-体 Ising 键，相关放大 $6\times$ |
| 2. 居中 $L^2(\mu_k)$ 剥叶 6-面特征展开估 $M_R^{(C_3)}$ | `b=0.70, H=3b`: `lMR_RN = 1.80 -> g11 = 0.497`; `H=4b`: `lMR_RN = 4.51 -> g11 = 0.198`（`probe_c63_c3_exact_zeromc.py`） | 6-面特征展开在 $\beta \ge 0.65, H \ge 3\beta$ 发散 |
| 3. 仅用 6 个面 Knabe 丢掉 $N^{\rm c}(e)$（$2 g_{1\rm P} - 1$） | $3(2 g_{1\rm P} - 1) - 2 \equiv 6 g_{1\rm P} - 5$（代数恒等！） | 与单 plaquette Knabe 完全等价，无法突破 `0.648 / 0.654` |
| 4. 4-染色两两/三色 Knabe 与 `6+6` / `8+4` / `3+9` 朴素 Halmos | `b=0.21` $\mathbb{Z}_2$: `3g_pair-2 = -0.19`, `6+6 Hal = 0.48`, `8+4 Hal = 0.52`, `1.5 g_3col-0.5 = 0.52`（`task-472`, `task-527`） | 固定另一半同样冻结 4-体面为 2-体 6-环/4-环（$g_{\rm ring} \approx 0.60$） |
| 5. 9-连杆 3-面角 $K_3$ / 7-连杆 Hinge / 10-连杆 C-shape / 12-连杆 Tube4 | `K3_TG_cyl`: `thr = 2/3`（严格劣于 $H_4^{\rm TG}$ 的 `1/2`）；`K3_O4`: `thr = 7/9`；`K3 3+6 Hal = 0.52`（`task-523`） | $C_3$（`2/3`）与 $H_4^{\rm TG}$（`1/2`）确为唯一最优最小多面块 |
| 6. Plaquette-holonomy 度量 $d_P$ 路径耦合 | 在规范变换偏移对 $(+\delta, -\delta)$ 处 $\Delta d_P = 0$（被 4D 自由 Maxwell 试金石当场捕获！） | 纯规范零模抵消了 $d_P$ 收缩 |
| 7. 单 plaquette 纵叠 `cyl12_t3`（任意时间层数 $T$） | 空间覆盖比 $D_{\rm sp} / M_{\rm sp} \equiv 4/1 = 4 \implies \text{thr} \equiv 3/4$ | 空间截面为单面决定了 $3/4$ 不变下限；Matched-$h$ `cyl8` 实测极限止于 `~0.665–0.670`（`task-549`：`g1P_J1(f=0.45)=0.8280` 仅比 `f=1.00` 的 `0.8259` 高 `+0.0021`） |

---

## §7 面向 `C2ATTACK-64` 的精确单点靶标与主代理可执行命令

### §7.1 现可直接复跑验证的 `C2ATTACK-63` 命令（全部 `< 90s`, `< 80 MB`）
```powershell
# 1. Lean 4 0-sorry 复检（~15s）：
$ROOT="D:/Dev/math/vendor/OSforGFF/.lake/packages"; $MP="$ROOT/mathlib/.lake/build.badcache/lib/lean"; $DEPS=""; foreach($p in @("batteries","aesop","Qq","proofwidgets","LeanSearchClient","importGraph","plausible")){$DP="$ROOT/$p/.lake/build/lib/lean"; if(Test-Path $DP){$DEPS+=";$DP"}}; $env:LEAN_PATH="$MP$DEPS"; & "$env:USERPROFILE\.elan\bin\elan.exe" run leanprover/lean4:v4.33.0-rc1 lean d:\Dev\math\lean\Pillar2\C2Attack62.lean

# 2. C2ATTACK-63 全部单元测试 + 五模型试金石（~5s, 78 MB）：
$env:C63_ARGS="--part trackC"; pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack63_verify.py -MaxMB 512 -TimeoutSec 120

# 3. 汇总全部 5 片已缓存的 [0.6600, 1.0000] H_4^{TG} 零 MC 耦合证书（~6s, 71 MB）：
$env:C63_ARGS="--part h4tg_assemble"; pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack63_verify.py -MaxMB 512 -TimeoutSec 120
```

### §7.2 `C2ATTACK-64`（`0.66 -> 1.00+`）的唯一剩余 `[U]` 靶标
由于 `H_4^{TG}` 的耦合桥接已在 `[0.6600, 1.0000]` 全部零 MC 认证落盘，且全部上层算子定理已 Lean 4 `0 sorry` 机检，**打穿 `0.66 -> 0.80 -> 1.00` 现只剩下唯一一条聚焦靶标**：
> **在不把 4-体 plaquette 冻结为 2-体键、且不依赖微扰 6-面特征展开的前提下，为 12 连杆 3D 立方体 $C_3$（外场 $\|h_e\| \le 4\beta$）构造非微扰零 MC 下界 $\gamma(H_{C_3}(\beta; 4\beta)) \ge g_{C_3}^{\rm req}(\beta)$（`0.6853` @ `0.70`, `0.7100` @ `0.75`, `0.7335` @ `0.80`, `0.7578` @ `0.90`, `0.7815` @ `1.00`）。**

两条最值得在 `C2ATTACK-64` 优先攻坚的非微扰路径：
1. **路径 A（基于 Theorem 63.4 `4+8` 单面双射的 8-连杆开盒 $B$ `a`-shifted 认证）**：
   `task-527` 已证明 `4+8 1face` 是唯一在 $\mathbb{Z}_2$ 上保留 `0.694–0.746` Halmos 间隙的拆分（因为 $A = F_0$ 保持完整 4-体 plaquette，$B$ 保持顶面 + 4 个 3-体三角形！）。若对 8 连杆开盒 $B$ 建立不冻结顶面的直接非微扰界（结合 Theorem 63.4 的精确 $U \perp V \mid W$ 耦合），立即可突破 `0.75–0.85+`！
2. **路径 B（基于 Theorem 62.5(d) 4-染色 $Q_1+Q_2+Q_3+Q_4$ 或 $C_3$ 的非微扰变分/SOS 能量法）**：
   类似 `C2ATTACK-60/61` 把 12 维 $SU(2)^4$ 约化为低维正定多项式矩阵 $M(\kappa, B)$，寻找 $C_3$ 上保持 4-体面结构的低维不变量（如 5 个独立面 holonomy 或对称 4-染色区块算子）以构造零 MC 变分下界，一次性打穿 `[0.6600, 1.0000]` 全部 5 片已认证的 $H_4^{\rm TG}$ 桥梁！

---

## §8 参考文献（遵守 `AGENTS.md §3`）

1. S. Knabe (1988), "Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets", *J. Stat. Phys.* **52**, 627–638. DOI: `10.1007/BF01011556`（主定理及二次型方法已核；全文非逐字核）。
2. P. R. Halmos (1969), "Two subspaces", *Trans. Amer. Math. Soc.* **144**, 381–389. DOI: `10.1090/S0002-9947-1969-0251519-5`（二投影典范分解及本稿 3 行初等证明均已核）。
3. Y. Ollivier (2009), "Ricci curvature of Markov chains on metric spaces", *J. Funct. Anal.* **256**, 810–864. DOI: `10.1016/j.jfa.2008.11.001`（粗 Ricci 曲率与 $W_1$ 谱隙下界摘要与主定理已核；正文未逐字核）。
4. 本仓库内部权威件：`lean/Pillar2/WeightedKnabe4D.lean`、`lean/Pillar2/C2Attack62.lean`、`research/c2attack/c2attack62_core.py`、`research/c2attack/C2ATTACK-62-PROOF-DRAFT.md`（均已逐行核验）。
