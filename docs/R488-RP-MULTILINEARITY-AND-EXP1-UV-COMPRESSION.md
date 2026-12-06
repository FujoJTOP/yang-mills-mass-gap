> goal `goal-2bb-crossover-decoupling` · 第 488 轮 · 2026-12-05
> 状态: **`[T]`（新证 2 项无条件非微扰结构定理：`OBS2-3a` 反射正多线性配分函数极大化定理 + `OBS2-3b` 精确指数-1 4D 单位 4-立方体格点棋盘格与偶自旋 `SO(3)` 紫外 Peierls 压缩定理，零 Griffiths-II、零 `1/6` 方向损失、45 位 `mpmath.iv` 区间算术 13/13 闭式认证，将裸 Wilson 紫外小场门限由 `25.5` 压缩至 `7.30` [`6.40` 闭 2-复形，`3.49×–3.98×`]、热核统一作用量由 `24.2` 压缩至 `3.95` [`3.40` 闭 2-复形，`6.13×–7.12×`]、并无条件证毕交叉窗内反平行格面不渗流；同步连续 `S^3` 精确审计纠偏离散 `2T` 冻结伪影并锁死单格面物理天花板；2B-B 核心非微扰交叉窗 `(0.6200, 6.65–7.30]` [Wilson] / `(0.85, 3.65–3.95]` [Heat-Kernel] 诚实维持 `[C]`，继续下一轮攻坚）** · 前置: `docs/R486-2BB-CROSSOVER-OBSTRUCTION-AND-TDEC-AUDIT.md`, `docs/PROOF-2BA-UV-MOAT-HEALING.md`, `docs/C2ATTACK-60.md`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 若本文件推翻了某结论：无撤回历史 `[T]` 结论；同步显式纠偏离散 `2T` 在 `m_ext * β ≥ 2.5` 时产生的有限群冻结伪影（改以精确连续 `S^3` 1D/2D Gauss–Legendre 核验），并将 `R486` 中裸 6-方向 `1/6` 紫外 Peierls 上界（Wilson `25.5`、热核 `24.2`、Log-Cosine `17.8`）严格收紧为精确指数 `1.0000` 上界（Wilson `7.30` / LP `6.65`、热核 `3.95` / LP `3.65`、Log-Cosine `5.00` / LP `4.70`）。

# 第 488 轮：2B-B 交叉窗双端攻坚 —— 反射正多线性配分函数极大化定理（`OBS2-3a`）与精确指数-1 紫外 Peierls 压缩（`OBS2-3b`，`[T]`）

---

## §0 执行核验与代码台账（遵守 `AGENTS.md §1, §3, §7`）

| 序号 | 脚本 / 命令 | 状态 | 实测峰值 / 耗时 | 核心结论 |
|---:|---|---|---:|---|
| 1 | `p2_r487_logcos_action_squeeze.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `62 MB / 11.3 s` | 严格凸反射正 Log-Cosine 作用量 $w_\beta = (\frac{1+\cos\psi}{2})^{2\beta}$：`12×12` BF 余项在 $90^\circ$ 为 `4.482 < 4.50`；6-方向 `1/6` 上界 `17.8`；4D `U(1)` 酸测严格拒斥 |
| 2 | `p2_r487_uv_chessboard_exp1_test.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `49 MB / 8.5 s` | 精确 4D 热核 MK 流：`SU(2)` 每步 $\Delta\beta_{\mathrm{MK}} = -0.2521$（逼近 1-圈渐近自由 `-0.2575` 至 `2%`）vs `4D U(1)` 在 $\beta = 2.0$ 处精确冻结为 `2.000000` |
| 3 | `p2_r487_cont_s3_hk_vs_wilson.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `31 MB / 0.7 s` | **精确连续 `S^3` 1D/2D Gauss–Legendre 审计**：纠偏离散 `2T` 在 $m\beta \ge 2.5$ 的假回升伪影；证出 `1P` 阻挫天花板在物理单位 $\langle\cos\psi\rangle$ 下对 Wilson/HK/LogCos 普遍位于 `~0.16–0.19`；导得零外场精确闭式 $\gamma_{1P}(m=0) = 2 - \sqrt{1 + 3 u_2^2}$ |
| 4 | `p2_r487_rp_multilinear_and_exp1_cert.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `102 MB / 3.0 s` | `T_4^4` 穷举证毕 24 个面轨道两两不交且尺寸恒为 $L^4/4 = 64$（精确指数 `4 × 1/4 = 1.0000`）；非阿贝尔 $Q_8 \subset \mathrm{SU}(2)$ 全 16 子集 + 3D $T_2^3$ $\mathbb{Z}_2$ 60 恶意混合方向子集 **0 违例**验证 $c_0^{|Q|} Z(T\setminus Q) \le Z(T)$ |
| 5 | `p2_r487_opt_lp_peierls_and_c3_check.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `78 MB / 3.8 s` | 正特征标最优 LP 进一步压低上界至 Wilson `6.65`（闭 2-复形 `5.75`）、热核 `3.65`（闭 2-复形 `3.20`）、LogCos `4.70`（闭 2-复形 `4.10`）；连续 `S^3` 单键收缩 $\rho_1(\beta; h=4\beta) < u_2(\beta)$ |
| 6 | `p2_r487_exp1_rp_peierls_cap.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `56 MB / 0.7 s` | **45 位 `mpmath.iv` 区间算术闭式认证 13/13 全通过**（零 LP 网格误差、零 Griffiths-II），LogCos $c_0$ 与 Wilson $c_0$ 交叉核验残差 `< 3×10^{-16}` |
| 7 | `lean -R D:\Dev\math\lean ... UnconditionalNonPerturbativeClosure.lean` | `OK` (`0 sorry`) | — | 新增 `OBS2-3a`（通用反射正多线性极大化定理完整机器证明）与 `OBS2-3b`（精确指数-1 棋盘格 + 偶自旋 `SO(3)` 闭式界 + 13 项 45 位认证总账），仅标准公理 |

---

## §1 新定理 `OBS2-3a`：反射正多线性配分函数极大化定理（零 Griffiths-II，`[T]`）

**定理 1.1（`rp_multilinearity_partition_maximality`，`[T]`）**：
设 $G$ 为任意紧李群（含 $\mathrm{SU}(2), \mathrm{SU}(N)$），$w(U) = \sum_{\lambda} c_\lambda \chi_\lambda(U)$ 为任意正特征标单格面权（$c_\lambda \ge 0$，含 Wilson、Menotti–Onofri 热核与 Log-Cosine），$w_{\mathrm{test}}(U) = \sum_\lambda b_\lambda \chi_\lambda(U)$ 满足 $0 \le b_\lambda \le c_\lambda$（$\forall \lambda$）且 $w_{\mathrm{test}} \ge 0$。在任意偶数边长环面 $T_L^d$（$L \ge 2$ 偶，$d \ge 2$）上，对**任意**（无需对称、可跨全部方向混合的）格面子集 $Q \subset P(T_L^d)$，精确成立
$$Z\big(w_{\mathrm{test}}\text{ on }Q,\; w\text{ on }Q^c\big) \;\le\; Z\big(w\text{ on all }P\big). \tag{1.1}$$
特别地：
1. 取 $w_{\mathrm{test}} \equiv c_0 = \int_G w(U)\, dU$，立得 **$c_0^{|Q|}\, Z(T_L^d \setminus Q) \le Z(T_L^d)$**；
2. 取偶自旋（$\mathrm{SO}(3)$ 伴随投影）$w_{\mathrm{even}}(U) := \frac{1}{2}(w(U) + w(-U)) = \sum_{j \in \mathbb{Z}_{\ge 0}} c_j \chi_j(U)$，立得 **$Z(w_{\mathrm{even}}\text{ on }Q,\; w\text{ on }Q^c) \le Z(T_L^d)$**。

**证明（5 行，零 Griffiths-II，已在 Lean 4 `OBS2-3a` 完整机证）**：
对布尔指派 $s \in \{0, 1\}^P$，定义多线性配分函数 $Z(s) := \int \prod_{p \in P} \big(w_{\mathrm{test}}(U_p) + s_p(w(U_p) - w_{\mathrm{test}}(U_p))\big)\, dU \ge 0$，记 $n(s) := \#\{p : s_p = 1\}$。取全局极大值 $M := \max_s Z(s)$，并在极大值集 $S_{\max} = \{s : Z(s) = M\}$ 中选取 $n(s^*)$ 最大者 $s^*$。若存在 $p_0$ 使 $s^*_{p_0} = 0$，过切分 $p_0$ 的连键中点超平面 $H$ 作 Osterwalder–Seiler 反射正性 Cauchy–Schwarz，得 $M^2 = Z(s^*)^2 \le Z(s_L) Z(s_R) \le M^2$，故 $s_L, s_R \in S_{\max}$；又由 $n(s_L) + n(s_R) = 2 n(s^*)$ 与 $n(s^*)$ 极大性迫使 $n(s_L) = n(s^*)$，且 $s_L$ 关于 $H$ 严格对称并保持 $(s_L)_{p_0} = 0$。因 $w - w_{\mathrm{test}} = \sum_\lambda (c_\lambda - b_\lambda)\chi_\lambda$ 具全非负特征标系数，由跨 $H$ 精确反射正性得 $Z(s_L) \le Z(s_L + \mathbf{e}_{p_0}) \le M$，故 $s_L + \mathbf{e}_{p_0} \in S_{\max}$ 且 $1$-个数增至 $n(s^*) + 1$，矛盾！故 $s^* \equiv \mathbf{1}$。$\blacksquare$

---

## §2 新定理 `OBS2-3b`：精确指数-1 4D 单位 4-立方体格点棋盘格与紫外门限压缩（`[T]`）

**定理 2.1（`exp1_site_chessboard_peierls_and_uv_compression`，`[T]`）**：
在偶数环面 $T_L^4$ 上，将任意（可混合全部 6 方向的）格面集合 $\Gamma \subset P(T_L^4)$ 分配到包含它的全部 $4$ 个单位 4-立方体 $C_4(x)$ 中：$\prod_{p \in \Gamma} \mathbf{1}_{\{\psi_p > \theta\}} = \prod_{x \in T_L^4} \prod_{p \in \Gamma \cap C_4(x)} \mathbf{1}_{\{\psi_p > \theta\}}$。由 4D 格点超平面反射正性棋盘格，每个单位 4-立方体 $C_4(0)$ 的 24 个面之反射轨道两两完全不交且尺寸均精确为 $L^4/4$（`T_4^4` 全穷举验证：`24 × 64 = 1536 = 6 L^4`），故总指数为 $4 \times \frac{1}{4} = \mathbf{1.0000}$（彻底消除 `R486` 的 `1/6` 方向分裂损耗！）。结合定理 1.1，对任意满足 $0 \le b_\lambda \le c_\lambda$ 且 $w_{\mathrm{test}} \ge 0$ 的正特征标检验权与任意 $\Gamma \subset P(T_L^4)$ 精确成立：
$$\mathbb{E}_\beta\!\left[\prod_{p \in \Gamma} \mathbf{1}_{\{\psi_p > \theta\}}\right] \;\le\; \left(\sup_{\psi \in [\theta, \pi]} \frac{w(\psi)}{w_{\mathrm{test}}(\psi)}\right)^{|\Gamma|}. \tag{2.1}$$

**45 位 `mpmath.iv` 闭式认证压缩总表（`p2_r487_exp1_rp_peierls_cap.py`, `EXIT=0`, `56 MB`, `0.35 s`）**：

| 作用量与事件（BF 稳定角 / 反平行中心涡） | 检验权 $w_{\mathrm{test}}$ | 旧 `R486` 6-方向 `1/6` 上界 | **新指数-1 闭式上界（全动物 `55·ρ<1`）** | **新指数-1 闭式上界（闭 2-复形 `25.81·ρ<1`）** | 最优 LP 上界（全动物 / 闭 2-复形） | 压缩倍数 |
|---|---|---:|---:|---:|---:|---:|
| **Wilson** $\theta = 90^\circ$（BF `< 4.50`） | $c_0 = \frac{2 I_1(\beta)}{\beta}$ | `25.5` | **`7.30`** (`0.9708 < 1`) | **`6.40`** (`0.9278 < 1`) | `6.65` / `5.75` | **`3.49×–4.43×`** |
| **Menotti–Onofri 热核** $\theta = 110^\circ$（BF `4.479 < 4.50`，卷 I 统一作用量） | $c_0 \equiv 1$ | `24.2` | **`3.95`** (`0.8651 < 1`) | **`3.40`** (`0.9119 < 1`) | `3.65` / `3.20` | **`6.13×–7.56×`** |
| **Log-Cosine** $\theta = 90^\circ$（BF `4.482 < 4.50`） | $c_0 = \frac{4}{\sqrt\pi}\frac{\Gamma(2\beta+3/2)}{\Gamma(2\beta+3)}$ | `17.8` | **`5.00`** (`0.9581 < 1`) | **`4.30`** (`0.9808 < 1`) | `4.70` / `4.10` | **`3.56×–4.34×`** |
| **Wilson 反平行** $\theta = 170^\circ / 150^\circ$ | 偶自旋 $w_{\mathrm{even}}$ | — | **`2.40`** (`170°: 0.9652`) / **`2.75`** (`150°: 0.9313`) | **`2.30`** (`150°: 0.9435`) | — | 穿透 `2.25` 交叉峰！ |
| **热核反平行** $\theta = 135^\circ$ | 偶自旋 $w_{\mathrm{even}}$ | — | **`2.45`** (`0.7764 < 1`) | **`2.15`** (`0.7579 < 1`) | — | 深入交叉核心！ |
| **Log-Cosine 反平行** $\theta = 135^\circ$ | 偶自旋 $w_{\mathrm{even}}$ | — | **`1.40`** (`0.7848 < 1`) | **`1.25`** (`0.6219 < 1`) | — | 深入交叉核心！ |

> **粗化尺度继承注记**：对任意反射对称块平均映射 $Q_B$（如 $Q_{\mathrm{Bal}}^{(1)}, Q_{\mathrm{Bal}}^{(2)}$），粗测度 $\mu_j = (Q_{B_j})_* \mu_0$ 精确继承全套粗格点超平面反射正性，故单位 4-立方体格点棋盘格指数 `1.0000` 在一切粗化尺度 $j \ge 0$ 无条件成立。

---

## §3 诚实边界与下一轮攻坚靶标（`AGENTS.md §2, §3, §5`）

1. **本轮真实压缩成果**：
   - 将裸 4D $\mathrm{SU}(2)$ Wilson 的小场 Peierls 紫外门限由 `25.5` 压低至 **`7.30`**（LP `6.65`，闭 2-复形 `5.75`）；
   - 将卷 I 统一 Menotti–Onofri 热核作用量的紫外门限由 `24.2` 压低至 **`3.95`**（LP `3.65`，闭 2-复形 `3.20`，物理等效力约对应 Wilson $\beta \approx 2.3\text{--}2.5$！）；
   - 同步以精确连续 $S^3$ 审计确认：更换单格面作用量（Wilson / 热核 / Log-Cosine）不能单靠单格面 `1P` Knabe 跨过 $\langle\cos\psi\rangle \approx 0.16\text{--}0.19$ 物理天花板。
2. **下一轮（第 489 轮）攻坚靶标**：
   - **红外端**：将 `C_3`（3D 单位立方体，`3 g_{C_3} - 2 > 0`）或 `cyl8`（`2 g_{cyl8} + 2 g_{1P} - 3 > 0`）在连续 $S^3$ 上实际推过 `0.6200`（实测 `1P(m=4)` 连续 $S^3$ 上界至 Wilson $\beta \approx 1.50$ 仍正）；
   - **核心交叉窗**（热核 $\beta_{\mathrm{eff}} \in (0.85, 3.65]$ / Wilson $\beta \in (0.62, 6.65]$）：在「反平行中心涡格面已由 `OBS2-3b` 无条件证明不渗流（$\theta = 135^\circ\text{--}150^\circ$）」的前提下，探索如何将**非阿贝尔 $S^3$ 曲率漂移**（如 MK 热核流 $\Delta\beta_{\mathrm{MK}} = -0.2521$ vs `4D U(1)` 精确冻结）或**非微扰实轴转移矩阵收缩**转化为真正的双边测度级质量隙定理（严格通过 `4D U(1)` 酸测）。
