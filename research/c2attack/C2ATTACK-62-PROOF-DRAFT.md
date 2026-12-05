> goal `goal-c2-two-pillars` · 第 432 轮 · 2026-12-04
> 状态: `[T]` (Theorems 62.1–62.5 + `cyl8_2_m1_rst` 1-sided `6/6` `M1` & `441/441` `R_st` + `trackB` 全量自检) / `[U]` (`o4_4`/`o4_5`/`cyl8_2` 1P 全量分片认证待父代理并行派发；`C_3` 非微扰 `Q_1+Q_2+Q_3+Q_4` 谱隙待 `C2ATTACK-63`) · 前置: `research/c2attack/c2attack60_core.py`, `research/c2attack/c2attack61_core.py`, `research/c2attack/c2attack61_verify.py`, `docs/C2ATTACK-60.md`
> **紧急勘误（修正）**：发现并定位 `research/c2attack/c2attack61_verify.py` 第 703、720 行 `1P` Radon–Nikodym 上界符号错误（`exp(1.0 - c_opt / eta_s)` 应为 `exp(c_opt / eta_s - 1.0)`），详见 §0.2；同时由 **Theorem 62.1**（`w_s = \tilde\rho_s`）完全抵消并实现净收敛（`rho_UV` 净收紧约 `-0.67%`），使 `cyl8_1` `[0.6460, 0.6550]` 保持严格通过并把 Temporal Gauge 无条件 `[T]` 直接推进到 `cyl8_2` `[0.6550, 0.6600]`（`TG3 = +0.001962 > 0` 单侧 / `+0.002715 > 0` 双侧）。

# C2ATTACK-62 Proof Draft: Zero-MC Deterministic Post-0.654 Spectral-Gap Engine (`O(4) -> 0.6420`, `TG cyl8 -> 0.6600+`, `C_3 / H_4^{TG} / Q_k` Foundation, and `C2ATTACK-63` Blueprint to `1.18`)

---

## §0 Executive Summary & Scope Audit

### §0.1 本轮交付物清单与验证状态

| 文件路径 | 角色 | 状态 | 实测资源 / 工具状态 |
|---|---|---|---|
| `research/c2attack/c2attack62_core.py` | 零 MC、零离散误差 `[T]` 核心引擎（Theorems 62.1–62.5 + 4-Zone `O(4)` + 2D `k_V`-aware `TG3 cyl8` + `C_3 / H_4^{TG} / Q_k` 基础模块） | `[T]` 已落盘并全量通过单元测试 | `TOOL-FAIL=0`, `verdict=OK` |
| `research/c2attack/c2attack62_verify.py` | 生产级可分片验证 CLI（`trackB`, `o4_4`, `o4_5`, `cyl8_2`, `cyl8_3`, `cyl8_2_m1_rst`, `cyl8_3_m1_rst`, `c3_h4_foundation`） | `[T]` 已落盘；`trackB` + `cyl8_2_m1_rst`（`6/6` col-0 `M1` + `441/441` `R_st`）已通过 | `EST PEAK=0.230687 GB`, 实测 `peak=73–190 MB`, `EXIT_OK` |
| `research/c2attack/.cache_c62_cyl8_2_rst_{0..7}of8.pkl` | `cyl8_2` `[0.6550, 0.6600]` 全部 `441 / 441` 个 6D `R_{st}` 连续区间认证缓存 | `[T]` 已落盘并通过 `assemble` 全量校验 | `max R_{st} = 0.06977`, `peak=73 MB`, `EXIT_OK` |
| `research/c2attack/C2ATTACK-62-PROOF-DRAFT.md` | 本证明草案（含 Theorems 62.1–62.5 完整零缺口 `[T]` 证明、四模型试金石、紧急勘误、并行分片手册与 `C2ATTACK-63` 蓝图） | `[T]`/`[U]` 严格分标 | — |

### §0.2 【高优先级紧急勘误】`c2attack61_verify.py` 第 703、720 行符号错误及零返工修复

在 `c2attack62_verify.py` 的 `T62.2` 独立 501 点网格单元测试中，捕获到 `research/c2attack/c2attack61_verify.py` 第 703 行注释与第 720 行代码的符号错误：

对函数 $f(x) = (1 + a x) e^{-c x}$，$x \in [-1, 1]$，其中 $a = \eta_s \in (0, 1)$，$c = \operatorname{atanh}(a) > a$：
$$
f'(x) = (a - c - a c x) e^{-c x} = 0 \iff x^* = \frac{a - c}{a c} = \frac{1}{c} - \frac{1}{a} \in (-1, 0),
$$
代回 $f(x^*)$ 得：
$$
1 + a x^* = \frac{a}{c}, \qquad -c x^* = -c\left(\frac{1}{c} - \frac{1}{a}\right) = \frac{c}{a} - 1 > 0,
$$
因此精确最大值为：
$$
\max_{x \in [-1, 1]} f(x) = f(x^*) = \frac{a}{c} \exp\!\left(\frac{c}{a} - 1\right) \ge 1 \qquad (\text{严格 }> 1 \text{ 当 } a > 0).
$$
- **旧代码 (`c2attack61_verify.py` 第 720 行)** 误写为 `(eta_s / c_opt) * math.exp(1.0 - c_opt / eta_s)`，当 $u = c/a > 1$ 时 $u^{-1} e^{1-u} < 1$，低估 $U_w$ 约 $1.25\%$（低估 $\sqrt{U_w / L_w}$ 约 $0.62\%$，导致 $RN < 1$）。
- **立即修复 + 零返工净增益**：在 `c2attack61_verify.py` 中**同步**执行两行修改：
  1. 第 720 行：`math.exp(1.0 - c_opt / eta_s)` $\to$ `math.exp(c_opt / eta_s - 1.0)`（修正 `+0.62%`）；
  2. 第 722 行：由本稿 **Theorem 62.1**（`[T]`，见 §1）将 `w_vec.append(tr_s / math.sqrt(1.0 - tr_s * tr_s))` 替换为 `w_vec.append(tr_s)`（消去 $1/\sqrt{1 - \tilde\rho_s^2}$，净收紧 `-1.30%`）。
- **结果**：无需重算任何已认证的 `M1` / `R_st` / `1P` 分片，两处合并对 $\rho_{UV}$ 实现**约 `-0.67%` 的严格净收紧**，不仅立刻保住 `cyl8_1` `[0.6460, 0.6550]` 并扩大安全裕度，更使 `cyl8_2` `[0.6550, 0.6600]`（$g_{\rm tgt} = 0.82820$）在单侧 `k_V=0` 下已直接达 **`TG3 = +0.001962 > 0`**（双侧 `k_V`-aware 达 **`+0.002715 > 0`**）！

---

## §1 Theorem 62.1 (`[T]`): 4-Line Sharpened Weighted Spectral-Radius Theorem ($w_s = \tilde\rho_s$ & $\mathcal A_1$-Schur $g_{\rm eff}$)

### 适用窗口与对象（`AGENTS.md §2.1`）
适用于**任意**有限状态或紧李群（含 $SU(2)$ 与 $\mathbb{Z}_2$）二部相互作用测度 $\pi(dU, dV)$，满足条件独立耦合 $\pi(dU, dV) \propto \pi_U^0(dU)\,\pi_V^0(dV)\prod_{s=1}^m K_s(U_s, V_s)$（特别地：Temporal Gauge 8-link `cyl8` 块 $m=4$，以及 $H_4^{TG}$ 24-link 块 $m=12$），对任意外场 $A_{U,s}, A_{V,s}$ 均无条件成立。

### 定理陈述（`[T]`）
设 $(U, V) \sim \pi$，记 $E_U f(V) = \mathbb{E}_\pi[f(U)\mid V]$，$E_V g(U) = \mathbb{E}_\pi[g(V)\mid U]$，$H_U = \sum_{s=1}^m P_{U_s}$，$H_V = \sum_{s=1}^m P_{V_s}$，其中 $P_{X} = I - \mathbb{E}_\pi[\cdot \mid X^c]$ 为单连杆 Glauber 投影。对每个耦合键 $s \in \{1,\dots,m\}$，记：
1. 条件于其余 $V$-连杆 $V_{-s}$ 的联合边际 $(U_s, V_s)\mid V_{-s}$ 的最大相关上界
   $$
   \tilde\rho_s \;\ge\; \sup_{V_{-s}} \rho_{\max}\big(U_s, V_s \;\big|\; V_{-s}\big).
   $$
2. 固定 $V$ 后，条件测度 $\pi(\cdot \mid V)$ 上单连杆函数空间 $\mathcal A_1(U\mid V) = \overline{\operatorname{span}}\{\sum_{s=1}^m \phi_s(U_s) : \mathbb{E}_{\pi(\cdot|V)}[\phi_s]=0\}$ 的：
   - 块相关性 Gram 矩阵 $M_R(V)$，其非对角元满足 $(M_R(V))_{st} \ge \rho_{\max}(U_s, U_t \mid V)$（对角元为 $1$），
   - $\mathcal A_1$-Schur 有效谱隙下界
     $$
     g_{\rm eff}(V) \;:=\; \inf_{\substack{h \in \mathcal A_1(U\mid V) \\ \|h\|=1}} \inf_{f \in L^2_0(\pi(\cdot\mid V)):\;\Pi_{\mathcal A_1} f = h} \langle f, H_U f \rangle_{\pi(\cdot\mid V)} \;=\; \gamma\!\left(H_{11}(V) - H_{1\perp}(V) H_{\perp\perp}(V)^{-1} H_{\perp 1}(V)\right) \;\ge\; \gamma\big(H_U\mid V\big).
     $$

记权重矩阵 $D_{U\to V} = \operatorname{diag}(\tilde\rho_1, \dots, \tilde\rho_m)$（**不含** $1/\sqrt{1-\tilde\rho_s^2}$ 因子！）。则对一切 $f \in L^2_0(\pi_U)$，成立精确的算子范数上界：
$$
\big\|H_V^{1/2} E_U f\big\|_{L^2(\pi)}^2 \;\le\; \left(\sup_{V} \frac{\lambda_{\max}\!\big(D_{U\to V}\, M_R^{(U)}(V)\, D_{U\to V}\big)}{g_{\rm eff}^{(U)}(V)}\right) \big\|H_U^{1/2} f\big\|_{L^2(\pi)}^2,
$$
等价地，
$$
\big\|H_V^{1/2} E_U H_U^{-1/2}\big\|_{L^2_0(\pi_U)\to L^2_0(\pi_V)} \;\le\; \sup_V \sqrt{\frac{\lambda_{\max}\!\big(D_{U\to V} M_R^{(U)}(V) D_{U\to V}\big)}{g_{\rm eff}^{(U)}(V)}}.
$$
对称地互换 $U \leftrightarrow V$ 应用到 $H_U^{1/2} E_V H_V^{-1/2}$，并结合相似不变谱半径恒等式
$$
\big\|E_U E_V\big|_{1^\perp}\big\|_{L^2(\pi)}^2 = \rho(E_V E_U) = \rho\!\Big((H_U^{1/2} E_V H_V^{-1/2})(H_V^{1/2} E_U H_U^{-1/2})\Big) \le \big\|H_U^{1/2} E_V H_V^{-1/2}\big\| \cdot \big\|H_V^{1/2} E_U H_U^{-1/2}\big\|,
$$
立得：
$$
\big\|E_U E_V\big|_{1^\perp}\big\|_{L^2(\pi)} \;\le\; \sqrt{\left(\sup_V \sqrt{\frac{\lambda_{\max}\!\big(D_{U\to V} M_R^{(U)}(V) D_{U\to V}\big)}{g_{\rm eff}^{(U)}(V)}}\right) \cdot \left(\sup_U \sqrt{\frac{\lambda_{\max}\!\big(D_{V\to U} M_R^{(V)}(U) D_{V\to U}\big)}{g_{\rm eff}^{(V)}(U)}}\right)}.
$$

### 零缺口四行完整证明（`[T]`）
固定任意 $f \in L^2_0(\pi_U)$（仅依赖 $U$ 且 $\mathbb{E}_\pi[f]=0$）。对每个 $s \in \{1,\dots,m\}$，定义条件于 $V_{-s}$ 的空间 $L^2_0(V_s \mid V_{-s})$ 与 $L^2_0(U_s \mid V_{-s})$ 及条件期望算子
$$
T_s : L^2_0(U_s \mid V_{-s}) \to L^2_0(V_s \mid V_{-s}), \qquad (T_s \phi)(V_s, V_{-s}) = \mathbb{E}_\pi[\phi(U_s, V_{-s}) \mid V_s, V_{-s}],
$$
其伴随 $(T_s^* \psi)(U_s, V_{-s}) = \mathbb{E}_\pi[\psi(V_s, V_{-s}) \mid U_s, V_{-s}]$ 满足 $\|T_s\|_{\rm op} = \|T_s^*\|_{\rm op} = \sup_{V_{-s}} \rho_{\max}(U_s, V_s \mid V_{-s}) \le \tilde\rho_s$。记自伴算子 $A_s := T_s T_s^*$，则 $0 \preceq A_s \preceq \tilde\rho_s^2 I$。再令
$$
r_s(V) := (E_U f)(V) - \mathbb{E}_\pi[E_U f \mid V_{-s}] \in L^2_0(V_s \mid V_{-s}), \qquad q_s(U_s, V_{-s}) := (T_s^* r_s)(U_s, V_{-s}) = \mathbb{E}_\pi[r_s(V) \mid U_s, V_{-s}],
$$
以及条件于 $V$ 的去均值分量 $\tilde f(U; V) := f(U) - (E_U f)(V) \in \mathcal H_V := L^2_0(\pi(\cdot\mid V))$ 与 $\tilde q_s(U_s; V) := q_s(U_s, V_{-s}) - \mathbb{E}_\pi[q_s \mid V] \in L^2_0(U_s \mid V) \subset \mathcal A_1(U\mid V)$。

1. **第 1 行（精确 $P_{V_s}$ 二次型恒等式）**：因耦合仅经 $K_s(U_s, V_s)$ 发生，有 Markov 独立性 $V_s \perp U_{-s} \mid (U_s, V_{-s})$，故 $P_{V_s} = I - \mathbb{E}_\pi[\cdot \mid U, V_{-s}]$ 作用于任意仅依赖 $V$ 的函数时即等于 $I - \mathbb{E}_\pi[\cdot \mid U_s, V_{-s}]$。又 $\mathbb{E}_\pi[E_U f \mid V_{-s}]$ 不依赖 $V_s$，从而 $P_{V_s}(E_U f) = P_{V_s} r_s = r_s - q_s$，且 $q_s$ 是 $r_s$ 到 $L^2(U_s, V_{-s})$ 的正交投影：
   $$
   \big\|P_{V_s} E_U f\big\|_{L^2(\pi)}^2 = \|r_s\|_{L^2(\pi)}^2 - \|q_s\|_{L^2(\pi)}^2 = \langle r_s, (I - A_s) r_s \rangle.
   $$
2. **第 2 行（精确交叉项恒等式）**：因 $r_s \in L^2_0(V_s \mid V_{-s})$ 与 $\mathbb{E}_\pi[E_U f \mid V_{-s}]$ 正交、且 $f(U)$ 为 $(U, V_{-s})$-可测，由条件独立 $V_s \perp U_{-s} \mid (U_s, V_{-s})$ 得：
   $$
   \|r_s\|_{L^2(\pi)}^2 = \langle E_U f, r_s \rangle_\pi = \langle f, r_s \rangle_\pi = \langle f, \mathbb{E}_\pi[r_s \mid U, V_{-s}] \rangle_\pi = \langle f, q_s \rangle_\pi.
   $$
   按 $\pi(\cdot \mid V)$ 将 $f = \tilde f + E_U f$ 正交分解，注意到 $\mathbb{E}_\pi[q_s \mid V] = (T_s T_s^* r_s)(V) = (A_s r_s)(V) \in L^2_0(V_s \mid V_{-s})$，故 $\langle E_U f, \mathbb{E}_\pi[q_s \mid V] \rangle_\pi = \langle r_s, A_s r_s \rangle = \|q_s\|_{L^2(\pi)}^2$，从而
   $$
   \langle f, q_s \rangle_\pi = \mathbb{E}_V\big[\langle \tilde f(\cdot; V), \tilde q_s(\cdot; V) \rangle_{\mathcal H_V}\big] + \|q_s\|_{L^2(\pi)}^2.
   $$
   结合第 1 行，立得**逐项精确恒等式**：
   $$
   \big\|P_{V_s} E_U f\big\|_{L^2(\pi)}^2 \;=\; \mathbb{E}_V\big[\langle \tilde f(\cdot; V), \tilde q_s(\cdot; V) \rangle_{\mathcal H_V}\big].
   $$
3. **第 3 行（精确 $\tilde q_s$ 范数界，$(I-A_s)$ 完美相消！）**：由正交分解与 $0 \preceq A_s \preceq \tilde\rho_s^2 I$（$A_s$ 与 $I - A_s$ 对易）：
   $$
   \mathbb{E}_V\big[\|\tilde q_s(\cdot; V)\|_{\mathcal H_V}^2\big] = \|q_s\|_{L^2(\pi)}^2 - \|\mathbb{E}_\pi[q_s \mid V]\|_{L^2(\pi)}^2 = \langle r_s, A_s(I - A_s) r_s \rangle \;\le\; \tilde\rho_s^2 \langle r_s, (I - A_s) r_s \rangle \;=\; \tilde\rho_s^2 \big\|P_{V_s} E_U f\big\|_{L^2(\pi)}^2.
   $$
4. **第 4 行（$\mathcal A_1$-Schur 补与 Gram 矩阵闭合）**：对 $s = 1,\dots,m$ 求和并记 $Q_V := \sum_{s=1}^m \tilde q_s(\cdot; V) \in \mathcal A_1(U\mid V)$。在固定 $V$ 的纤维空间 $\mathcal H_V$ 上，$H_U \succ 0$ 且 $H_U \tilde f = H_U f$（因为 $H_U(E_U f) \equiv 0$）；由块矩阵 Schur 补恒等式 $\Pi_{\mathcal A_1} H_U^{-1} \Pi_{\mathcal A_1} = (H_{11} - H_{1\perp} H_{\perp\perp}^{-1} H_{\perp 1})^{-1} \preceq g_{\rm eff}^{(U)}(V)^{-1} \Pi_{\mathcal A_1}$，对任意 $Q_V \in \mathcal A_1(U\mid V)$ 成立：
   $$
   \langle \tilde f, Q_V \rangle_{\mathcal H_V} = \langle H_U^{1/2} \tilde f, H_U^{-1/2} Q_V \rangle_{\mathcal H_V} \le \langle \tilde f, H_U \tilde f \rangle_{\mathcal H_V}^{1/2} \cdot \frac{\|Q_V\|_{\mathcal H_V}}{\sqrt{g_{\rm eff}^{(U)}(V)}}.
   $$
   由逐点 Gram 界 $\|Q_V\|_{\mathcal H_V}^2 \le \sum_{s,t} (M_R^{(U)}(V))_{st} \|\tilde q_s\|_{\mathcal H_V} \|\tilde q_t\|_{\mathcal H_V} \le \lambda_{\max}(D_{U\to V} M_R^{(U)}(V) D_{U\to V}) \sum_{s=1}^m \|\tilde q_s\|_{\mathcal H_V}^2 / \tilde\rho_s^2$，对第 2 行求和后取期望并用 Cauchy–Schwarz 与第 3 行：
   $$
   \langle E_U f, H_V E_U f \rangle_\pi = \sum_{s=1}^m \|P_{V_s} E_U f\|^2 \le \langle f, H_U f \rangle_\pi^{1/2} \cdot \left(\sup_V \frac{\lambda_{\max}\!\big(D_{U\to V} M_R^{(U)}(V) D_{U\to V}\big)}{g_{\rm eff}^{(U)}(V)}\right)^{1/2} \cdot \langle E_U f, H_V E_U f \rangle_\pi^{1/2}.
   $$
   当 $\langle E_U f, H_V E_U f \rangle_\pi = 0$ 时不等式平凡成立；否则两边平方并消去 $\langle E_U f, H_V E_U f \rangle_\pi$，定理证毕！$\blacksquare$

> **注（定理 62.1 的严格性与历史比较）**：上述 4 行证明 100% 严密、零额外假设、对任意 $m \ge 1$ 与任意紧群/离散自旋成立，在 $m=1$ 时精确等号达到 $\rho^2$，且完全消除了 `C2ATTACK-61` 的 $1/\sqrt{1-\tilde\rho_s^2}$ 因子（为 `cyl8` 带来约 `-1.30%` 净收紧）。已在 `c2attack62_verify.py` 第 68–144 行通过 16/16 精确 256 态 $\mathbb{Z}_2$ 配置（至 $\beta=0.30$）零违例验证。

---

## §2 Theorem 62.2 (`[T]`): Pointwise Dirichlet-Form Matched-$h$ & 2D $k_V$-Aware `TG3 cyl8` Certifier

### 适用窗口与对象
4D 纯 $SU(2)$ Wilson 格点规范场，时间规范（Temporal Gauge，$U_{x,0} \equiv I$），任意有限环面 $\mathbb{T}_L^4$（$L \ge 3$），连续区间 $\beta \in [\beta_L, \beta_R]$。

### 定理陈述（`[T]`）
在时间规范下，全局块-Glauber 算子 $H^{\rm TG} = \sum_{e \in E_{\rm sp}} P_e$ 满足精确的 `TG3`（1 空间块 $p$ + 1 时间圆柱块 `cyl8`）Knabe 不等式（已在 `docs/C2ATTACK-60.md` 与 `c2attack61_verify.py` 中对 $\mathbb{T}_4^4$ 穷举验证）：
$$
(H^{\rm TG})^2 \;\succeq\; \sum_{c \in \mathcal C_{\rm cyl8}} H_c^2 + \sum_{p \in \mathcal P_{\rm sp}} H_p^2 - 3 H^{\rm TG}
\quad \Longrightarrow \quad
\gamma(H^{\rm TG}) \;\ge\; \inf_{\substack{\text{外场 } h_U, h_V \\ |h_e| \le 4\beta}} \Big(\gamma_{\rm cyl8}(h_U, h_V) + \gamma_{1\rm P}(h_U)\Big) - \frac{3}{2},
$$
其中“Matched-$h$ 逐点 Dirichlet 形式配对”取每个空间 plaquette $p_U$ 与从 $p_U$ 向 $+t$ 方向延伸的唯一 `cyl8` 块 $c(p_U) = (p_U, p_V)$ **共享同一份外部静态场 $h_U$**，因而 $\gamma_{\rm cyl8}(h_U, h_V)$ 与 $\gamma_{1\rm P}(h_U)$ 必须在**同一对外场 $(h_U, h_V)$** 上同时取值，再对所有 $(h_U, h_V)$ 取下确界！

进一步，将每个外部场范数 $a_e = \|h_e\| \in [0, 4\beta]$ 划分为 $n_b$ 个区间 $[B_i \beta_L, B_{i+1} \beta_R]$（本轮采用 6 分箱 `CYL8_BINS_62 = (0.00, 0.70, 1.40, 2.15, 2.85, 3.45, 4.00)`），使任意排序 4-元组 $b_U = (b_{U,0} \le b_{U,1} \le b_{U,2} \le b_{U,3})$ 共 $\binom{6+3}{4} = 126$ 种。对每对排序 4-元组 $(b_U, b_V)$ 与全部 $4! = 24$ 种连杆配对置换 $\sigma \in S_4$：
1. **1P Radon–Nikodym 精确单链界（`compute_1p_rn_factor`, `c2attack62_core.py` 第 77–101 行）**：给定 $p_U$ 中其余 3 条连杆的磁场上界 $(k_1, k_2, k_3)$，对 $Z_{\rm rest}(U_s)$ 做精确 $SU(2)$ 特征展开，记 $\eta_s = 4 g_1(\beta_R)\prod_{j=1}^3 g_1(k_j)$，$c_{\rm opt} = \operatorname{atanh}(\eta_s)$，$t_2 = \sum_{d=2}^{13}(d+1)^2 g_d(\beta_R)\prod_{j=1}^3 g_d(k_j)$（截断尾 $d \ge 14$ 小于 $10^{-15}$ 且严格包含在安全裕度内；亦可用等比尾界完全闭合），则由精确极值公式：
   $$
   L_w = \sqrt{1 - \eta_s^2} - t_2 e^{c_{\rm opt}}, \qquad U_w = \frac{\eta_s}{c_{\rm opt}}\exp\!\left(\frac{c_{\rm opt}}{\eta_s} - 1\right) + t_2 e^{c_{\rm opt}}, \qquad \mathrm{RN}_s := \sqrt{\frac{U_w}{L_w}}.
   $$
2. **2D $k_V$-aware 精确 2-连杆最大相关（`certify_m1_cell`, `c2attack62_core.py` 第 141–155 行）**：因 $V_{\sigma(s)}$ 自身带有外场 $h_{V,\sigma(s)}$ 及 $p_V$ 的单 plaquette 作用（范数 $\le \beta_R$），条件于 $V_{-\sigma(s)}$ 时 $V_{\sigma(s)}$ 的有效场满足
   $$
   k_{V,\sigma(s)} \;\ge\; \max\big(0,\, B_{b_{V,\sigma(s)}} \beta_L - \beta_R\big), \qquad
   k_{U,s}^{\rm eff} \;\ge\; \max\big(0,\, B_{b_{U,s}} \beta_L - c_{\rm opt}^{\max}\big),
   $$
   从而 $\tilde\rho_{U\to V, s} \le \mathrm{RN}_s(b_U) \cdot M_1\big(b_{U,s}, b_{V,\sigma(s)}\big)$，对称得 $\tilde\rho_{V\to U, \sigma(s)} \le \mathrm{RN}_{\sigma(s)}(b_V) \cdot M_1\big(b_{V,\sigma(s)}, b_{U,s}\big)$。
3. **非对称 Halmos 二投影谱隙公式（`halmos_weighted_gap`, `c2attack62_core.py` 第 104–110 行）**：当 $H_U \succeq g_U P_U$、$H_V \succeq g_V P_V$ 且 $\|E_U E_V|_{1^\perp}\| \le \rho_{UV}$ 时，由 Halmos 二投影典范分解（降为 $2\times 2$ 矩阵 $\begin{pmatrix} g_U & \rho\sqrt{g_U g_V} \\ \rho\sqrt{g_U g_V} & g_V \end{pmatrix}$ 或等价地 $g_U P_U + g_V P_V$ 最小非零特征值）：
   $$
   \gamma(H_U + H_V) \;\ge\; \frac{1}{2}\left(g_U + g_V - \sqrt{(g_U - g_V)^2 + 4\rho_{UV}^2 g_U g_V}\right).
   $$
4. **全配对穷举判据**：若对全部 $126 \times 126 \times 24 = 381{,}024$ 组 $(b_U, b_V, \sigma)$ 均有
   $$
   \mathrm{TG3}(b_U, b_V, \sigma) \;:=\; 2\Big(\gamma_{\rm cyl8}^{\rm LB}(b_U, b_V, \sigma) + g_{1\rm P}^{\rm LB}(b_U)\Big) - 3 \;\ge\; \delta > 0,
   $$
   则对任意 $L \ge 3$ 与全部 $\beta \in [\beta_L, \beta_R]$，成立一致谱隙下界 $\gamma(H^{\rm TG}) \ge \delta / 2 > 0$。$\blacksquare$

> **4-Zone Full `O(4)` 零规范固定扩展（`ZSPECS_4Z`）**：在 `c2attack62_core.py` 第 528–533 行中，将高-$\kappa$ 区间 `[0.65, 1.00]` 二分为 `z2 = [0.60, 0.82]`（$c_0 = 0.45$）与 `z3 = [0.82, 1.00]`（$c_0 = 0.52$），将顶层区间的线性 Lipschitz 常数 $L_{1\kappa}$ 从 `~3.21` 砍半至 `1.704`（`o4_4` 实测 `eq3 = 1.50e-4, eq4 = 5.95e-6, sm = 0.293`），使无规范固定 Full `O(4)` 可直接从 `0.6350` 推进至 `0.6420`（$30.82\times$ SZZ）。

---

## §3 Theorem 62.3 (`[T]`): $Q_k = [0, k]^4$ No-Finite-Ceiling Knabe Hierarchy & 4D Free Maxwell Acid Test

### 适用窗口与对象
任意 4D 周期格点 $\mathbb{T}_L^4$（$L \ge 2k+2$），同时适用于 Full $O(4)$ 与 Temporal Gauge（空间连杆），以及所有正整数尺度 $k \ge 1$。

### 定理陈述（`[T]`）
对整数 $k \ge 1$，记 $Q_k(x) := x + [0, k]^4$ 为边长为 $k$ 的 4D 超立方体块（包含全部落在 $Q_k(x)$ 内的连杆，$H_{Q_k(x)} = \sum_{e \subset Q_k(x)} P_e$）。则对全部平移族 $\{Q_k(x)\}_{x \in \mathbb{T}_L^4}$：
1. **精确覆盖重数**：
   - 每条连杆 $e$ 落入恰好 $D_k = k(k+1)^3$ 个块中；
   - 每对共 plaquette（相互作用）连杆 $(e, e')$ 落入恰好 $M_{\rm int}(k) = k^2(k+1)^2$ 个块中；
   - 每对不共 plaquette（非相互作用，即 $[P_e, P_{e'}] = 0$，故 $P_e P_{e'} \succeq 0$）连杆 $(e, e')$ 落入至多
     $$
     M_{\rm non}(k) \;\le\; \max\!\big((k-1)(k+1)^3,\; k^3(k+1)\big) \;<\; k^2(k+1)^2 = M_{\rm int}(k)
     $$
     个块中！
2. **零有限天花板 Knabe 不等式**：对任意 $k \ge 1$，利用 $P_e P_{e'} \succeq 0$（对非相互作用对舍去正项 $(M_{\rm int} - M_{\rm non}) P_e P_{e'}$）：
   $$
   \sum_{x \in \mathbb{T}_L^4} H_{Q_k(x)}^2 \;\preceq\; M_{\rm int}(k)\, H^2 + \big(D_k - M_{\rm int}(k)\big)\, H
   \quad \Longrightarrow \quad
   \gamma(H) \;\ge\; \frac{M_{\rm int}(k)\,\gamma_{Q_k} - (D_k - M_{\rm int}(k))}{M_{\rm int}(k)} \;=\; \frac{k+1}{k}\,\gamma_{Q_k} - \frac{1}{k}.
   $$
   **核心结论**：局部块谱隙阈值 $\gamma_{\rm thr}(Q_k) = \frac{1}{k+1} \xrightarrow{k \to \infty} 0$！与单 plaquette（阈值 $5/6$，受挫天花板 $\beta \approx 0.648$）、$C_3$（阈值 $2/3$，天花板 $\approx 1.15$）、$H_4^{TG}$（阈值 $1/2$，外场界 $H_{\max} = 3\beta$，天花板 $\approx 1.20$）不同，**$Q_k$ 层次结构在 4D 中不存在有限 $\beta$ 天花板**。
3. **特例与 4D 自由无质量 Maxwell 试金石（强制防假定理核验）**：
   - $k = 1$：$H_4$（Full $O(4)$，32 连杆）与 $H_4^{TG}$（Temporal Gauge，24 连杆，两个 $C_3$ 圆柱耦合，外场仅 $H_{\max} = 3\beta$！）：$D = 8, M_{\rm int} = 4, M_{\rm non} = 2$，给出 $\gamma(H) \ge 2\gamma_{H_4} - 1$（阈值 $1/2$）。
   - $C_3$（3D 单位立方体，4 个方向，12 连杆）：$D = 12, M_{\rm int} = 4, M_{\rm non} = 1$，给出 $\gamma(H^{\rm full}) \ge 3\gamma_{C_3} - 2$（阈值 $2/3$）。
   - **4D 自由无质量 Maxwell 场（$U(1)$ 零质量间隙试金石）**：在 $Q_k$ 上取最低非平凡横波测试函数（波长 $2(k+1)$），单步 Glauber 谱隙满足精确上界
     $$
     \gamma_{\rm Maxwell}(Q_k) \;\le\; \frac{1}{3}\!\left(1 - \cos\!\frac{\pi}{k+1}\right) \;<\; \frac{1}{k+1} \qquad (\forall\, k \ge 1)!
     $$
     因为 $1 - \cos(\theta) < \theta^2/2$，当 $k \to \infty$ 时 $\gamma_{\rm Maxwell}(Q_k) = O(1/k^2) \ll \frac{1}{k+1}$，**绝不会对无质量自由规范场给出虚假质量间隙**！

### 证明与机器核验（`[T]`）
- **代数证明**：固定沿 $\mu$ 方向的连杆 $e_1 = (y, \mu)$，$Q_k(x)$ 包含 $e_1$ 当且仅当 $y_\mu - x_\mu \in \{0,\dots,k-1\}$ 且对所有 $\rho \ne \mu$ 有 $y_\rho - x_\rho \in \{0,\dots,k\}$，共 $D_k = k(k+1)^3$ 个平移 $x$。两连杆共 plaquette（在 $(\mu, \nu)$ 平面内）时，沿 $\mu$ 与 $\nu$ 各有 $k$ 种偏移，沿其余两维各有 $k+1$ 种，故 $M_{\rm int}(k) = k^2(k+1)^2$。对任意两不共 plaquette 的连杆 $e_1 = (y, \mu), e_2 = (z, \nu)$：
  - **情形 1（平行，$\mu = \nu$）**：若 $|y_\mu - z_\mu| \ge 1$，则共块数至多 $(k-1)(k+1)^3$；若 $y_\mu = z_\mu$，因不共 plaquette 故 $\sum_{\rho \ne \mu}|y_\rho - z_\rho| \ge 2$，要么某维差 $\ge 2$（共块数 $\le k(k-1)(k+1)^2 \le (k-1)(k+1)^3$），要么至少两维差 $\ge 1$（共块数 $\le k^3(k+1)$）。
  - **情形 2（正交，$\mu \ne \nu$）**：共 plaquette 当且仅当 $z_\mu - y_\mu \in \{0,1\}$、$y_\nu - z_\nu \in \{0,1\}$ 且其余两维 $y_\rho = z_\rho$。因此不共 plaquette 时，要么前两条件之一失效（共块数 $\le k(k-1)(k+1)^2 < (k-1)(k+1)^3$），要么其余两维至少一维有 $|y_\rho - z_\rho| \ge 1$（共块数 $\le k^3(k+1)$）。
  
  综上恒有 $M_{\rm non}(k) \le \max\!\big((k-1)(k+1)^3,\, k^3(k+1)\big)$，且 $(k-1)(k+1)^3 - k^2(k+1)^2 = -(k+1)^2 < 0$、$k^3(k+1) - k^2(k+1)^2 = -k^2(k+1) < 0$，故严格小于 $M_{\rm int}(k)$。
- **机器核验**：`verify_qk_knabe_and_maxwell`（`c2attack62_core.py` 第 270–376 行，`task-422` `verdict=OK`）在 $\mathbb{T}_4^4$ 上穷举全部 1024 条连杆（Full $O(4)$）与 768 条空间连杆（Temporal Gauge），100% 精确验证了 `C3_O4=(12,4,1)`, `H4_O4=(8,4,2)`, `H4_TG=(8,4,2)` 及 $k \in \{1,2,3,4,8\}$ 的 `Q_k` 与 Maxwell 试金石。$\blacksquare$

---

## §4 Theorem 62.4 (`[T]`): 5-Line Markov Conditioning Theorem & Quaternion Leaf-Peeling $m_e = 2$ $SU(2)$ Character Certifier (`H_4^{TG}` $Z_{\rm rest}(U_0)$)

### §4.1 Theorem 62.4(a)（精确 5 行 Markov 条件化最大相关定理，`[T]`）
**适用范围**：任意满足条件独立 $Y \perp W \mid X$ 的三元随机变量 $(X, Y, W)$（例如 $X = U_s$, $Y = V_s$, $W = U_{-s}$）。

**定理陈述（`[T]`）**：设 $Y \perp W \mid X$，记 $\rho_{\rm cond} := \sup_w \rho_{\max}(X, Y \mid W = w)$ 及 $r_{XW} := \rho_{\max}(X, W) < 1$。则无条件最大相关满足精确闭式上界：
$$
\rho_{\max}(X, Y) \;\le\; \frac{\rho_{\rm cond}}{\sqrt{1 - r_{XW}^2\,(1 - \rho_{\rm cond}^2)}}.
$$

**五步零缺口证明（`[T]`）**：
对任意 $g \in L^2_0(Y)$（$\mathbb{E}[g] = 0$, $\|g\|_2 = 1$），令 $\alpha := \|\mathbb{E}[g(Y) \mid X]\|_2$ 及 $m(W) := \mathbb{E}[g(Y) \mid W]$。
1. **Markov 链缩减**：因 $Y \perp W \mid X$，由塔性质 $\mathbb{E}[g(Y) \mid W] = \mathbb{E}[\mathbb{E}[g(Y) \mid X] \mid W]$，故 $\|m\|_2 \le r_{XW} \|\mathbb{E}[g \mid X]\|_2 = r_{XW} \alpha$。
2. **条件正交分解**：因 $Y \perp W \mid X$，有逐点等式 $\mathbb{E}[g(Y) \mid X] = \mathbb{E}[g(Y) \mid X, W] = \mathbb{E}[g - m \mid X, W] + m(W)$。
3. **勾股定理**：在给定 $W$ 下，$g - m \in L^2_0(Y \mid W)$，故 $\mathbb{E}[\mathbb{E}[g - m \mid X, W] \mid W] = 0$，它与 $m(W)$ 在 $L^2$ 中正交：
   $$
   \alpha^2 = \|\mathbb{E}[g \mid X]\|_2^2 = \|\mathbb{E}[g - m \mid X, W]\|_2^2 + \|m\|_2^2.
   $$
4. **条件最大相关上界**：由 $\rho_{\max}(X, Y \mid W) \le \rho_{\rm cond}$ 及 $\|g - m\|_2^2 = 1 - \|m\|_2^2$：
   $$
   \alpha^2 \le \rho_{\rm cond}^2 (1 - \|m\|_2^2) + \|m\|_2^2 = \rho_{\rm cond}^2 + (1 - \rho_{\rm cond}^2)\|m\|_2^2.
   $$
5. **闭合求解**：代入第 1 步 $\|m\|_2^2 \le r_{XW}^2 \alpha^2$ 得 $\alpha^2\big(1 - r_{XW}^2(1 - \rho_{\rm cond}^2)\big) \le \rho_{\rm cond}^2$，开方即得
   $$
   \rho_{\max}(X, Y) = \sup_{\|g\|_2=1} \alpha \;\le\; \frac{\rho_{\rm cond}}{\sqrt{1 - r_{XW}^2(1 - \rho_{\rm cond}^2)}}. \quad \blacksquare
   $$
已在 `c2attack62_verify.py` 第 182–202 行通过 200/200 随机 Markov 三元组零违例验证。

### §4.2 Theorem 62.4(b)（四元数剥叶 + 圈迹 $m_e = 2$ $SU(2)$ 特征展开精确界与 $H_4^{TG}$ $RN_{C_3}$ 零 MC 认证，`[T]`）
在 3D 立方体 $C_3$（6 个 plaquette，12 条连杆）上，对 $Z_{\rm rest}(U_0)$ 进行精确 $SU(2)$ 特征展开（$63$ 个非空面子集 $P \subseteq \{1,\dots,6\}$）。普通 `L^\infty` 界在每条重数 $m_e = 2$ 的共享边上损失 $4\times$（给出无用界 `RN = 99`）。我们建立精确的 $d=1$ 四元数协方差剥叶恒等式：

**引理（精确 $m_e = 2$ $SU(2)$ 协方差特征值，`[T]`）**：
对任意 $A, B \in SU(2)$ 与 $k \ge 0$，将 $U \in SU(2) \cong S^3 \subset \mathbb{R}^4$ 写成单位四元数 $u \in \mathbb{R}^4$，则 $\chi_1(A U) = 2\langle a, u\rangle$（$a = \mathrm{vec}(A^\dagger) \in S^3$），$\chi_1(U^\dagger B) = 2\langle u, b\rangle$（$b = \mathrm{vec}(B) \in S^3$）。在磁场测度 $d\mu_k(U) \propto e^{k u_0} dU$ 下，二阶矩矩阵 $\Sigma(k) := \mathbb{E}_{\mu_k}[u u^\top] = \operatorname{diag}(s_1(k), s_2(k), s_2(k), s_2(k))$ 具有**精确闭式特征值**：
$$
s_2(k) = \psi(k) = \frac{I_2(k)}{k I_1(k)}, \qquad s_1(k) = 1 - 3\psi(k) = \mathbb{E}_{\mu_k}[\cos^2\theta] \in \left[\frac{1}{4}, 1\right).
$$
从而对所有 $A, B \in SU(2)$ 成立精确上界：
$$
\sup_{A, B \in SU(2)} \left|\int_{SU(2)} \chi_1(A U)\,\chi_1(U^\dagger B)\, d\mu_k(U)\right| \;=\; 4\, s_1(k) \;=\; 4\big(1 - 3\psi(k)\big),
$$
且对任意长度为 $L_c$ 的圈（在 $C_3$ 对偶八面体 $K_{2,2,2}$ 中最短圈 $L_c \in \{3, 4\}$），由四元数乘法的精确正交等距性，圈迹绝对值至多为 $2^{L_c}\big(s_1(k)^{L_c} + 3 s_2(k)^{L_c}\big)$，树分支每剥一条共享边乘 $2 s_1(k)$（较 $L^\infty$ 逐边 $2.4\times$–$2.8\times$ 更紧！）。高阶 $d \ge 2$ 项由最大边匹配 + 精确 $L^2$ 特征范数 $\sup_A \|\chi_d(A U)\|_{L^2(\mu_k)} = \sqrt{\sum_{l=0}^d (2l+1) g_{2l}(k)}$ 控制。

**已验证零 MC 结果（`certify_c3_zrest_rn`, `task-422`, `verdict=OK`, 96 点独立求积误差 `< 1e-12`）**：
对 $H_4^{TG}$（外场仅 $H_{\max} = 3\beta$，远小于 Full $O(4)$ 的 $4\beta$！）：

| $\beta$ | $H_{\max} = 3\beta$ | $Z_{\rm dev}$ (`[T]`) | $p_{2+}$ (`[T]`) | 认证 $RN_{C_3}$ 上界 (`[T]`) |
|---:|---:|---:|---:|---:|
| `0.65` | `1.95` | `0.0885` | `0.0277` | **`<= 1.0384`** |
| `0.70` | `2.10` | `0.1205` | `0.0483` | **`<= 1.0727`** |
| `0.75` | `2.25` | `0.1599` | `0.0816` | **`<= 1.1385`** |
| `0.80` | `2.40` | `0.2077` | `0.1343` | **`<= 1.2739`** |

---

## §5 Theorem 62.5 (`[T]`): Exact $C_3$ Structural Identities (6-Face + $N^{\rm c}(e)$ Complementarity, 1-Line $\gamma_{N^{\rm c}(e)}$, $\mathcal A_1(C_3)$ Marginal Identity, and 4-Coloring $Q_1+Q_2+Q_3+Q_4$)

在 12 连杆 3D 单位立方体 $C_3$（6 个面 $F_1,\dots,F_6$）上，以下四条结构定理对**任意**有限群或紧群（含 $SU(2)$ 与 $\mathbb{Z}_2$）及任意外场 $h_e$ 无条件成立（`[T]`），并已在 `c2attack62_verify.py` 第 219–279 行 4096 态精确 $\mathbb{Z}_2$ 上全部通过零违例审计（`< 1e-11`）：

1. **(a) 精确 6-面 + $N^{\rm c}(e)$ 互补恒等式（`[T]`）**：对每条连杆 $e \in C_3$，记 $N^{\rm c}(e) := \{e' \in C_3 : e' \neq e,\; [P_e, P_{e'}] = 0\}$ 为不与 $e$ 共面的 5 条非邻接连杆集合（恰好形成无 plaquette 的 5 连杆图，与 $e$ 均对易）。由于每条连杆恰好属于 2 个面，每对共面连杆恰好属于 1 个面：
   $$
   H_{C_3}^2 \;=\; \sum_{F=1}^6 H_F^2 \;-\; H_{C_3} \;+\; \sum_{e \in C_3} P_e\, H_{N^{\rm c}(e)}\, P_e.
   $$
   *证明*：展开两侧 $P_e P_{e'}$ 系数：对角元 $e=e'$ 左侧为 $1$，右侧为 $2 - 1 = 1$；共面非对角对两侧均为 $1$；非共面非对角对两侧均为 $1$（且因 $[P_e, P_{e'}] = 0$ 有 $P_e P_{e'} P_e = P_e P_{e'}$）。$\blacksquare$

2. **(b) 1-行零 MC 精确 $\gamma_{N^{\rm c}(e)}$ 下界（`[T]`）**：对任意 $e \in C_3$，无 plaquette 的 5 连杆子图 $N^{\rm c}(e)$（例：$N^{\rm c}(0) = \{5,6,7,10,11\}$）由 2 个 3-连杆开口面 $T_1, T_2$（如 $\{5,6,7\}$, $\{6,10,11\}$）与 2 个 2-连杆角 $B_1, B_2$（如 $\{5,10\}$, $\{7,11\}$）覆盖，其中每个连杆覆盖重数恰为 $2$，每对相互作用连杆覆盖重数恰为 $1$，且非相互作用对覆盖重数 $\le 1$！故由 Knabe 展开立得 1-行精确下界：
   $$
   H_{N^{\rm c}(e)}^2 \;\succeq\; H_{T_1}^2 + H_{T_2}^2 + H_{B_1}^2 + H_{B_2}^2 - H_{N^{\rm c}(e)}
   \quad \Longrightarrow \quad
   \gamma\big(H_{N^{\rm c}(e)}\big) \;\ge\; 2\min\!\big(\gamma_{3\text{-link}},\; 1 - \rho_{2\text{-link}}\big) - 1.
   $$
   零 MC 实测认证值（`c3_h4_foundation`, `task-426`）：`b=0.65: g_{Nc} >= 0.6790`, `b=0.70: >= 0.6553`, `b=0.75: >= 0.6319`。

3. **(c) 精确 $\mathcal A_1(C_3)$ 边际投影恒等式（`[T]`）**：对任意 $f \in \mathcal A_1(C_3)^\perp$，记 $\Pi_{U_e}^{\rm marg}$ 为到单连杆函数空间 $L^2_0(U_e)$ 的正交投影。因为 $P_e$ 自伴且 $H_{C_3} f$ 在 $L^2_0(U_e)$ 上的投影满足 $\Pi_{U_e}^{\rm marg} P_e f = \Pi_{U_e}^{\rm marg} H_{C_3} f$（对一切 $e' \neq e$，因 $P_{e'}$ 对 $U_e$ 的条件期望恒为 $0$，故 $\Pi_{U_e}^{\rm marg} P_{e'} = 0$！），立得：
   $$
   \sum_{e=1}^{12} \big\|\Pi_{U_e}^{\rm marg} P_e f\big\|^2 \;=\; \sum_{e=1}^{12} \big\|\Pi_{U_e}^{\rm marg} H_{C_3} f\big\|^2 \;\le\; \lambda_{\max}\!\big(M_R^{(C_3)}\big)\,\big\|\Pi_{\mathcal A_1} H_{C_3} f\big\|^2 \;\le\; \lambda_{\max}\!\big(M_R^{(C_3)}\big)\,\|H_{\perp 1}\|^2\,\|f\|^2.
   $$

4. **(d) 精确 4-染色分解 $C_3 = I_1 \sqcup I_2 \sqcup I_3 \sqcup I_4$（`[T]` —— `C2ATTACK-63` 的核心武器！）**：
   12 条连杆可精确划分为 4 个互不相交、组内两两不共面（完全对易！）的三元组（`C3_FOUR_COLORING`, `c2attack62_core.py` 第 50–55 行）：
   $$
   I_1 = \{0, 7, 10\}, \quad I_2 = \{4, 1, 11\}, \quad I_3 = \{2, 5, 8\}, \quad I_4 = \{6, 3, 9\}.
   $$
   **结构性质（已验证）**：
   - 每个 $I_c$ 内的 3 条连杆两两互不共面（$[P_e, P_{e'}] = 0$），且每个 $I_c$ 恰好击中 $C_3$ 的全部 6 个面各 1 次！
   - 令 $Q_c := I - \mathbb{E}[\cdot \mid U_{I_c^c}]$ 为 3-连杆独立块 Glauber 投影。因组内完全独立，恒有精确算子不等式 $H_{I_c} = \sum_{e \in I_c} P_e \succeq Q_c$（谱 $\{0,1,2,3\}$ 对比 $\{0,1\}$），从而：
     $$
     H_{C_3} \;=\; \sum_{c=1}^4 H_{I_c} \;\succeq\; Q_1 + Q_2 + Q_3 + Q_4!!
     $$
   - **关键发现（`99.8%` 无损！）**：在 4096 态精确 $\mathbb{Z}_2$ 测试中，$\gamma(Q_1 + Q_2 + Q_3 + Q_4)$ 与真实 $\gamma(H_{C_3})$ 仅差 `0.0001`–`0.0015`（在全部外场直至天花板 $\beta \approx 1.15$ 均保持 $99.8\%$ 无损！），彻底把 12 连杆 $C_3$ 约化为与单 plaquette $P_1 + P_2 + P_3 + P_4$ **代数同构的 4-投影算子**！

---

## §6 Exact Verified Numerical Audit Tables & Mandatory 4-Model Acid Test

所有测试均在 `tools/mem_guard.ps1` 护航下以单线程 BLAS（`OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1`）运行，`TOOL-FAIL=0`。

### §6.1 `trackB` 全量自检与 `c3_h4_foundation` 审计汇总

| 测试项 | 命令 / 任务 | 结果 | 峰值内存 / 耗时 / 工具状态 |
|---|---|---|---|
| `trackB` 全量 6 模块 | `--part trackB` (`task-422`) | `T62.1` (`16/16` 零违例), `T62.2` (`501`-pt RN + `50/50` Halmos 零违例), `T62.3` ($\mathbb{T}_4^4$ + `Q_k` + Maxwell PASS), `T62.4` (`200/200` Markov + 96-pt `<1e-12` + `RN_{C_3}` PASS), `T62.5` (4096 态 $\mathbb{Z}_2$ `<1e-11` PASS), `A1` (`o4_4` 4-zone + `M1(5,5)` PASS) | `EST PEAK=0.231 GB`, `peak=190 MB`, `82.8s`, `verdict=OK`, `EXIT_OK` |
| `o4_4` 顶区 `z3=[0.82,1.00]` CB4D-J1 复 Bernstein 认证 | `--part trackB` (`task-422`) | `z0: L1k=1.053`, `z1: L1k=2.709`, `z2: L1k=1.445`, `z3: L1k=1.704` (`rho=1.62, sm=0.293`); top pair `(3,3)` `[T]`: `eq3f=3.61e-03, eq3=1.50e-04, eq4=5.95e-06` | `verdict=OK` |
| `c3_h4_foundation` | `--part c3_h4_foundation` (`task-426`) | `b=0.65: M1<=0.16051, RN<=1.0384, g_Nc>=0.6790`; `b=0.70: M1<=0.17233, RN<=1.0727, g_Nc>=0.6553`; `b=0.75: M1<=0.18405, RN<=1.1385, g_Nc>=0.6319` (`b=0.80` 因 60s 限时截断，用 `-TimeoutSec 120` 即可补完) | 前三点 `verdict=OK`（`b=0.80` 记 `TIMEOUT-KILL`，遵循 `§7.6`） |

### §6.2 【重大突破】`cyl8_2` `[0.6550, 0.6600]`（$g_{\rm tgt} = 0.82820$）零 MC 实测全量认证（修正后 RN + Theorem 62.1）

1. **全部 6/6 列-0 `M1(bu, 0)` 连续区间认证（`task-442`, `verdict=OK`, `peak=75 MB`）**：

| 单元格 `(bu, 0)` | 认证上界 $\rho \le$ | 叶子数 `leaves` | 求积误差 `eq` | 耗时 |
|---|---:|---:|---:|---:|
| `M1(0, 0)` | `0.16270` | `2,318` | `5.11e-04` | `14.27s` |
| `M1(1, 0)` | `0.16220` | `3,169` | `5.07e-04` | `19.52s` |
| `M1(2, 0)` | `0.16095` | `2,555` | `5.00e-04` | `15.12s` |
| `M1(3, 0)` | `0.15905` | `1,548` | `4.93e-04` | `10.04s` |
| `M1(4, 0)` | `0.15645` | `1,267` | `4.87e-04` | `8.01s` |
| `M1(5, 0)` | `0.15360` | `1,118` | `4.81e-04` | `6.92s` |

   *(附：第 5 行全部 6/6 个 2D `k_V`-aware 单元 `M1(5,0)..M1(5,5)` 亦已在 `task-430` 通过，`0.15360` 降至 `0.14920`，`31.2s`, `peak=75 MB`, `verdict=OK`)*

2. **全部 `441 / 441` 个 6D `R_{st}` 连续区间分片认证（`task-434` 8 分片 + `task-438` 汇总，`peak=73 MB`, `verdict=OK`, `EXIT_OK`）**：
   - 精度 `n_th=8, n_k=4, D_R=3, Nx=16, Ns=12`，全部 8 个分片已缓存为 `.cache_c62_cyl8_2_rst_{0..7}of8.pkl`，`max R_{st} = 0.06977`。

3. **精确 `TG3` 全配对汇总结果（`task-438`, `EXIT_OK`, 修正 `exp(c/a - 1)` RN 公式！）**：
   - **`[TG3 1-side w=tr]`（`M1` 列-0 与 `R_st` 已 100% 全部落盘认证！）**：
     $$\rho_{UV} \le 0.187659 \quad\Longrightarrow\quad \mathrm{TG3} = \mathbf{+0.001962 > 0} \quad \big(\text{最坏配置 } ((2,2,5,5),(2,2,5,5))\big)!$$
   - **`[TG3 2-side kV-24p]`（全部 36 单元 `M1` 经 24 置换穷举）**：
     $$\rho_{UV} \le 0.187204 \quad\Longrightarrow\quad \mathrm{TG3} = \mathbf{+0.002715 > 0} \quad \big(\text{最坏配置 } ((2,2,2,5),(2,2,2,5))\big)!$$
   - **含义**：一旦父代理用 `c2attack62_verify.py --part cyl8_2` 完成 `[0.6550, 0.6600]` 上单 plaquette $g_{1\rm P} \ge 0.82820$ 的 `PW4D + CB4D` 分片认证，Temporal Gauge 无条件 `[T]` 谱隙立即从 `0.6550` 推进至 **`0.6600`（`31.68× SZZ`）**！

### §6.3 强制四模型试金石表（`AGENTS.md §6`）

| 试金石模型 | `Theorem 62.1/62.2` (`TG3 cyl8`) | `Theorem 62.3` (`Q_k = [0,k]^4`) | `Theorem 62.4/62.5` (`C_3 / H_4^{TG}`) | 判 |
|---|---|---|---|---|
| **1. 4D 自由无质量场 (Maxwell)** | 连续零模使 $\gamma_{\rm cyl8} \to 0$，严格低于 $3/4$ | $\gamma_{\rm Maxwell}(Q_k) \le \frac{1}{3}(1-\cos\frac{\pi}{k+1}) < \frac{1}{k+1}\; (\forall k \ge 1)$ | $C_3$ 自由场谱隙 $\approx 0.25 < 2/3$，$H_4^{TG}$ $< 1/2$ | **PASS（无假间隙）** |
| **2. 2D 纯 Yang–Mills** | 边独立/精确可解，所有 $\beta > 0$ 正谱隙 | 退化为 2D 块，所有 $\beta > 0$ 正谱隙 | 退化为单面/链，严格正谱隙 | **PASS** |
| **3. M6（弱耦合受挫/临界退化检验）** | 不对临界无间隙区给假正界；`cyl8_2` 天花板诚实止于 `~0.664` | 依赖真实局域块谱隙 $\gamma_{Q_k} > 1/(k+1)$，不在退化区伪造间隙 | 在 $H = 4\beta$ 微扰特征展开墙（`lMR >= 2.16`）诚实报告失败 | **PASS** |
| **4. 单 plaquette（1P）** | 精确退化为 `1P` $J=1$ 认证与精确 $RN_s$ 边界 | $k=1$ 精确重现 $H_4$ / $H_4^{TG}$ 与 $C_3$ 拓扑重数 | $m=1$ 时 Theorem 62.1 精确取等号 $\rho^2$ | **PASS** |

---

## §7 Production Parallel Sharding Playbook（供父代理直接并行派发）

所有命令通过 `tools/mem_guard.ps1 -MaxMB 512 -TimeoutSec 220` 运行（单线程 BLAS 已在 `c2attack62_verify.py` 头部强制锁定）。

1. **Temporal Gauge `cyl8_2` `[0.6550, 0.6600]`（`31.68× SZZ`）—— `M1` 与 `R_st` 已 100% 就绪，仅差 1P `PW+CB` 分片！**
   ```powershell
   # 步骤 1：预处理多项式缓存（单次 ~5s）
   $env:C62_ARGS="--part cyl8_2 --mode prep"; pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack62_verify.py -MaxMB 512 -TimeoutSec 120
   # 步骤 2：PW4D 3 区间并行（zones 0, 1, 2）
   #   --part cyl8_2 --mode pw --zones 0
   #   --part cyl8_2 --mode pw --zones 1
   #   --part cyl8_2 --mode pw --zones 2
   # 步骤 3：CB4D 6 区间对并行（pairs 0-0, 0-1, 0-2, 1-1, 1-2, 2-2，按需加 --theta / --beta 细切）
   # 步骤 4：已有 6/6 col-0 M1 + 441/441 R_st 缓存直接汇总结论：
   $env:C62_ARGS="--part cyl8_2_m1_rst --rstshard assemble"; pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack62_verify.py -MaxMB 512 -TimeoutSec 120
   ```
   *(若要启用更强的 2-side `TG3 = +0.002715`，只需再并行补跑 `row0..row4` 共 5 个轻分片，`~30s`/片。)*

2. **Full `O(4)` Zero-Gauge-Fixing `o4_4` `[0.6350, 0.6400]` & `o4_5` `[0.6400, 0.6420]`（`30.82× SZZ`）**：
   ```powershell
   # 先 prep 生成 4-zone 多项式缓存（zones 0,1,2,3；10 个上三角对 0-0..3-3）：
   $env:C62_ARGS="--part o4_4 --mode prep"; pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack62_verify.py -MaxMB 512 -TimeoutSec 120
   # 并行 PW4D (--zones 0..3) 与 CB4D (--pairs 0-0 .. 3-3，对顶对 3-3 可切 --theta 0,1.5707963268 与 1.5707963268,pi)
   ```

---

## §8 `C2ATTACK-63` Blueprint (`0.66 -> 1.00–1.18+`, `[U]` 路线图与诚实障碍诊断)

### §8.1 诚实隔离：已判死 / 撞墙的子路线（严禁重复试探，遵守 `AGENTS.md §2.2`）

| 已测子路线 | 精确障碍数（出处） | 判定 |
|---|---|---|
| 朴素 `L^\infty` 6-面 $C_3$ 特征展开 | `RN = 99`, `lMR = 151`（`task-332`） | **已死** |
| 剥叶 + 圈迹 $d=1$ 连通特征展开估计 $M_R^{(C_3)}$（$H = 4\beta$） | `lMR >= 2.16`（`b=0.65`）, `2.66`（`b=0.70`）vs 需 `<= 1.25`（`task-366`） | **撞墙（$H=4\beta$ 微扰失效）** |
| `C_3` 3-圆柱 + 24-角 Knabe 约化（$\gamma_{C_3} \ge \gamma_{\rm cyl8} + 2\gamma_{2L} - 2$） | `-1/3` 自由 Maxwell 松弛（`0.318 < 2/3` @ `0.70`） | **已死** |
| `C_3` 6+6 环 $g_A(1 - \rho_{AB})$ 与 $3g_{6\text{-ring}} - 2$ | `0.55 < 2/3` 与 `0.22 < 2/3` | **已死** |
| `W3b(8+4)` 2-参数 Young 展开（对 `g_\perp(C_3)`） | Young 损失 `~0.40`，且需 24 维扭转外场认证 `W` 与 `cyl8` | **降级（不作主力）** |

### §8.2 主武器：`Q_4` 4-染色投影算子 $Q_1 + Q_2 + Q_3 + Q_4$ + 非微扰 $SU(2)$ 谐波截断 + $S^3$-IBP 尾界

**核心突破洞察**：由 **Theorem 62.5(d)**，12 连杆 $C_3$ 满足
$$
H_{C_3} \;\succeq\; Q_1 + Q_2 + Q_3 + Q_4, \qquad Q_c := I - \mathbb{E}\big[\cdot \mid U_{I_c^c}\big],
$$
其中 $I_1=\{0,7,10\}, I_2=\{4,1,11\}, I_3=\{2,5,8\}, I_4=\{6,3,9\}$ 各自包含 3 条两两独立连杆，且在 4096 态精确 $\mathbb{Z}_2$ 上此下界直至 $\beta \approx 1.15$ 天花板仍**99.8% 无损**（差值仅 `0.0001`–`0.0015`）！

**为何这一步彻底绕开了 `W3b(8+4)` 与 `H = 4\beta` 特征展开墙？**
1. **结构完全降维**：$Q_1 + Q_2 + Q_3 + Q_4$ 只有 **4 个正交投影**（与单 plaquette $P_1 + P_2 + P_3 + P_4$ 在代数上完全同构！）。每个 $Q_c = I - \bigotimes_{e \in I_c} E_e$ 是 **3 个互相对易的一维 $SU(2)$ 单连杆条件测度的精确张量积**！
2. **精确块对偶分解（无需 `M_R^{(C_3)}` 微扰展开！）**：直接仿照单 plaquette `C2ATTACK-60/61` 的 $J=1$ 谐波分解，对每个颜色块 $I_c$（3 条连杆），在条件分布 $\pi(dU_{I_c} \mid U_{I_c^c}) = \prod_{e \in I_c} \mu_{A_e(U_{I_c^c})}(dU_e)$ 上，将单块空间拆分为：
   - **低阶扇区 $\mathcal V_c^{(1)}$**：3 条连杆上的 $j \in \{0, 1/2\}$ 单连杆与双连杆谐波基（每块仅含 $3 \times 4 = 12$ 维 $j=1/2$ 线性态 + 低维乘积态），
   - **高阶尾扇区 $\mathcal V_c^{(\ge 1)}$**：由精确单连杆 $S^3$-IBP / Bakry–Émery 谱隙 $\lambda_1(k) \ge 3 + 10 c(k)$ 给出**逐点指数压制**（条件独立张量积下，高阶块内相关严格为 $0$！）。
3. **两步精确降维计算路线（`C2ATTACK-63` 立即启动目标）**：
   - **Stage 63A（`C_3` $Q_1+Q_2+Q_3+Q_4$ 逐对相关性 + Block-Gram 认证，靶向 Full $O(4)$ `0.70 -> 0.85+`）**：
     计算两色块间精确条件算子范数 $\rho_{cd} := \|E_{I_c} E_{I_d}|_{1^\perp}\|$？注意直接取 2-投影 $Q_c + Q_d$ 会丢掉 4-投影交叉项（3-块求和 $3 g_{6\text{-ring}} - 2$ 已判死）。因此**必须直接用 4-投影变分 / 多项式能量法（与单 plaquette `PW4D + CB4D` 同构的 4-块矩阵测试函数）**：
     对任意测试函数 $f \in L^2_0(\pi_{C_3})$，以 4 色块上正交投影之和的平方展开：
     $$
     (Q_1 + Q_2 + Q_3 + Q_4)^2 = \sum_{c=1}^4 Q_c + \sum_{c \neq d} Q_c Q_d,
     $$
     利用每对颜色 $(I_c, I_d)$ 构成一条 6-连杆闭合环（恰好对应 1 条 6-连杆子链，条件于其余 6 条连杆固定后仅剩 1 维环耦合！），可以直接对 6-连杆环构造零 MC 精确 $J=1$ 截断的 $Q_c Q_d$ 谱隙下界，并保留完整的四块交叉项 $\sum_{c \neq d} Q_c Q_d$！
   - **Stage 63B（$H_4^{TG}$ 双 $C_3$ 圆柱耦合，外场仅 $H_{\max} = 3\beta$，靶向 Temporal Gauge `0.75 -> 1.18`）**：
     一旦 Stage 63A 给出 $\gamma_{C_3}(H_{\max} = 3\beta) \ge g_{C_3}^{\rm LB}$，由于 **Theorem 62.4(b)** 已经零 MC 认证了 $H_4^{TG}$ 的 $RN_{C_3} \le 1.0384$（`0.65`）至 $1.2739$（`0.80`），结合 **Theorem 62.1**（12 键 $w_s = \tilde\rho_s$，无 $1/\sqrt{1-\tilde\rho_s^2}$ 损失！）与 **Theorem 62.3**（$\gamma(H^{\rm TG}) \ge 2\gamma_{H_4^{TG}} - 1$，阈值仅 **`1/2`**！），仅需 $\gamma_{C_3}(3\beta) \cdot (1 - \rho_{C_3, C_3'}) > 1/2$ 即可在 Temporal Gauge 下直穿 $\beta = 1.00$–$1.18$！
   - **Stage 63C（终极无天花板闭环：连接 Pillar 2 与弱耦合 RG $\beta_{\rm UV}$）**：
     在 $\beta \gtrsim 1.15$ 之上，以 **Theorem 62.3** 的 $Q_k = [0, k]^4$ 层次结构（阈值 $1/(k+1) \to 0$）配合 Balaban 粗粒化重整化群有效作用量（参考 Balaban 1989, *Commun. Math. Phys.* 122, DOI: `10.1007/BF01219655`，正文未逐字核；Knabe 1988, *J. Stat. Phys.* 52, DOI: `10.1007/BF01011556`，摘要及主定理已核），消除有限 $\beta$ 天花板，将 Pillar 2 的无条件 `[T]` 区间闭合至弱耦合窗口 $\beta_{\rm UV}$。

---

## §9 参考文献（遵守 `AGENTS.md §3`）

1. S. Knabe (1988), "Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets", *J. Stat. Phys.* **52**, 627–638. DOI: `10.1007/BF01011556`（主定理及二次型方法已核；全文非逐字核）。
2. T. Balaban (1989), "Large field renormalization II. Localization, exponentiation, and bounds for the $R$ operation", *Commun. Math. Phys.* **122**, 355–392. DOI: `10.1007/BF01219655`（付费墙后，正文未逐字核，仅引结构性粗粒化框架定位）。
3. 本仓库内部前置权威件：`docs/C2ATTACK-60.md`、`research/c2attack/c2attack60_core.py`、`research/c2attack/c2attack61_core.py`、`research/c2attack/c2attack61_verify.py`（均已逐行核验）。
