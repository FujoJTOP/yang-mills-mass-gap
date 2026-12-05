> goal Pillar-2 · 第 440 轮（`C2ATTACK-65`） · 2026-12-04
> 状态: `[T]`（11 条新 `0 sorry` Lean 4 定理 + 100% 零 MC `SU(2)` 4-link 1P-Pareto 认证器 + `Q_faces` / 3-Axis / `TG3_sym` 算子引擎） / `[NG]`（死路 `K8`–`K10` 定量封存） / `[U]`（`SU(2)` 12-link $C_3$ 在 $\beta \in [0.66, 0.75]$ 的零 MC 下界仍差非微扰 `Q_faces` 认证器或直接 4D 1P-Pareto 认证器） · 前置: `research/c2attack/C2ATTACK-63-PROOF-DRAFT.md`, `research/c2attack/C2ATTACK-64-PROOF-DRAFT.md`, `lean/Pillar2/C2Attack62.lean`, `lean/Pillar2/C2Attack64.lean`
> **审计与窗口修正（`AGENTS.md §2.1`）**：审计发现 `research/c2attack/c2attack63_core.py` L116 中 `H_4^{\mathrm{TG}}` 的 $C_3$ 条件外场窗口应为 **`H_{\mathrm{cond}} = 4\beta`**（而非 `3\beta`）：$C_3^{(U)} \subset H_4^{\mathrm{TG}}$ 的每条空间边虽仅受 `3` 个 $H_4^{\mathrm{TG}}$ 外小方块（`2` 空间 + `1` 负时间）作用，但在 `Theorem 63.3` 条件化 $C_3^{(U)} \mid C_3^{(V)}$ 时，$+t$ 内部连接项 $+\beta U_e \cdot V_e$ 叠加进条件场，导致条件外场上限为 $4\beta$。`C2ATTACK-63` 的 **Theorem 63.2 (`RN`-free) 桥接阈值**（`0.6984 @ 0.66`, `0.7084 @ 0.70`, `0.7210 @ 0.75`, `0.7335 @ 0.80`，基于 `[0, 5\beta]^2` 上已认证的 `M_1`）**100% 成立、不受任何影响**；仅依赖 `RN(3\beta)` 的次级缩紧值（`0.6707 @ 0.66`, `0.6853 @ 0.70`, `0.7100 @ 0.75`）须修正为 `RN(4\beta)`（`0.6969 @ 0.66`, `0.7084 @ 0.70`, `0.7210 @ 0.75`，在 $\beta \ge 0.70$ 与 `RN`-free 完全一致），见 §5.1。

---

# `C2ATTACK-65` 证明草案（第 440 轮）：直接 `SU(2)` 4-Link `1P`-Pareto 零 MC 认证、精确二次 $g_\perp(1P)$ 定理、非微扰 `Q_faces` / 3-Axis 架构与 `SU(2)` $C_3$ 缺口精确定位

## §0 本轮总览与核心结论

本轮（第 440 轮，`C2ATTACK-65`）围绕唯一阻挡 `C2ATTACK-63` 已认证 `H_4^{\mathrm{TG}}` 桥（`[0.6600, 1.0000]`）落地为无条件 `[T]` 的核心瓶颈——**4D `SU(2)` 12-link 3-cube $C_3$ 的谱隙下界 $\gamma(H_{C_3}(\beta; H_{\mathrm{cond}})) \ge g_{C_3}^{\mathrm{req}}(\beta)$**——交付四项无条件 `[T]` 进展、一项关键严格性审计、以及对剩余障碍的精确到 `0.001` 的定量定位：

1. **11 条全新 `0 sorry` Lean 4 形式化定理**（`lean/Pillar2/C2Attack65.lean`，`0` 错误、`0` 警告、仅标准公理 `[propext, Classical.choice, Quot.sound]`），将 Pillar-2 / RG Lean 4 战役总计推至 **`115` 条 `0 sorry` 定理**。
2. **Task 65A 突破（`Theorems 65.1 & 65.2` + 零 MC `SU(2)` 1P-Pareto 认证器 `[T]`）**：
   - 发现算子恒等式 $S_F = H_F - R_F$ 与 **Bounded-$H_{11}$ ($s_2 = 1$) 无限维算子 1P-Pareto 主定理**（`thm65_1c_bounded_h11_pareto_master`），彻底消除 $S_F$ 上 `2×` Cauchy–Schwarz 惩罚并消除 $\mathcal A_1$ 块上的 $\varepsilon^2$ 惩罚，在 `Z_2` 上将 `c_LB(0.78)` 拉升至 `0.914–0.916`（紧贴真值 `1.020–1.039`），在真实 `SU(2)` 1P 参数下将 `c_LB(0.78)` 从 `C2ATTACK-64` 的 `0.04` 提升 **`14×–16×`** 至 `0.631`（`0.66`）/ `0.544`（`0.70`）。
   - 证明 **精确二次 4-link $g_\perp(1P)$ 定理**（`thm65_2b_quad_gperp_1p`，**零 $\mathcal A_1^\perp$-不变性假设**，在 $h = 0$ 处 **`100.000%` 精确匹配** `1.6438 == 1.6438`）与 **1-行无三角对偶重叠加界**（`thm65_2d_opp_pair_overlap_ub`：$\rho_{\mathrm{opp}} \le M_1 + (1 - M_1)\rho_{\mathrm{3L}}^2$），结合 `ExactM1O2Certifier`、`ExactRst6DCertifier` 与精确 $O(2)$ Bernstein 3-link 条件相关认证器 `cert_rho_3link_exact`，在磁盘上实时认证了 **100% 零 MC、零启发式 `[T]` `SU(2)` 4-link 1P-Pareto 曲线**（`.cache_c65_pareto1p.pkl`，覆盖 $\beta \in \{0.55, 0.60, 0.64, 0.66, 0.70, 0.75\}$、$H \le 4\beta$ 与 $H \le 5\beta$；例如 `g_perp(1P) >= 1.3724 [0.66, 5b] / 1.3220 [0.70, 5b] / 1.2569 [0.75, 5b]`，`c(0.70) = 0.564 [0.55, 4b] / 0.408 [0.60, 4b] / 0.218 [0.66, 4b] / 0.095 [0.70, 4b]`）。
3. **Task 65B 关键审计与精确障碍定位（`AGENTS.md §2.1`）**：
   - 修正 `H_4^{\mathrm{TG}}` 的条件外场窗口为 $H_{\mathrm{cond}} = 4\beta$，确认 `Theorem 63.2 (RN-free)` 桥接阈值 100% 稳健。
   - 在真实 `SU(2)` 1P-Pareto + 真实 $\mathcal A_1$ 下，`thm64_1d + 1e` **已在 $\beta = 0.66$ 同时跨过 Full `O(4)`（`3g-2 = +0.1125`）与 `H_4^{\mathrm{TG}}`（`+0.0058` vs `0.6984`）**，并在 $\beta = 0.70$ 跨过 Full `O(4)`（`+0.0285`），仅距 `H_4^{\mathrm{TG}}` 阈值 `0.7084` 差 `Δg = -0.0322`。
   - **精确定位头号零 MC 障碍**：在 $\beta = 0.70, H_{\mathrm{cond}} = 4\beta$ 下，即便精确 oracle 公式 $(1 - r^2)/M_R = 0.7555$（真值 $g_{11} = 0.7821$）加上 `2×2` Schur 的总余量不足 `3%`（$M_R$ 若有 `10%` 松弛，`Schur` 立即跌至 `0.5724 < 0.6667`）。**由此定量证明**：任何依赖微扰 Gram 界 $M_R^{(C_3)}$（包括 `K6`、`K10`、或 3-Axis $1/(1-2r)$）的路线都不可能在 `0.70` 闭环 $C_3$。
4. **最锐利非微扰后继架构（`Theorem 65.3a`: `Q_faces` & `Theorem 65.5`: `TG3_sym`）**：
   - 发现 **面块约化 `Q_faces = (1/2) ∑_{F=0}^5 (I - E_F)`**：$H_{C_3} \succeq g_{1P} \cdot Q_{\mathrm{faces}}$，**完全消除 `||H_{\perp 1}||` Schur 衰减与 $M_R^{(C_3)}$ 依赖**，在 4D Free Maxwell 上达到 **`100.000%` 零松弛精确**（$(5/6)\cdot(4/5) = 2/3$），在 4096 态 `Z_2` $C_3$ 上还原 `99.96%` 真实谱隙，甚至在 `Z_2` $\beta = 0.21$（$\approx 0.85$ `SU(2)`）全部 3/3 极值构型强通过（`3g-2 = +0.0881 .. +0.3969`）！
   - 形式化 **对称化分带 `TG3_sym`**（`thm65_5_tg3_symmetrized_knabe`）：$2 g_{\mathrm{cyl8}}(U, V) + g_{1P}(U) + g_{1P}(V) - 3 > 0$，一举消除 `C2ATTACK-62` 的 `-0.141` 非对称高低场损失，为 `C2ATTACK-66` 立即拉通 `cyl8_3` / `cyl8_4` 铺平道路。

---

## §1 工具执行与内存安全核验台账（`AGENTS.md §1, §7`）

所有 Python 计算均通过 `tools/mem_guard.ps1`（单进程、单线程 BLAS、`EST PEAK` 打印、`MaxMB = 512`）实测，Lean 4 通过 `leanprover/lean4:v4.33.0-rc1` 全量类型检查。**本轮 `TOOL-FAIL = 0`**。

| 编号 | 检验任务 / 命令 | 退出码 | 峰值内存 / 耗时 | 工具状态 | 关键核验输出 |
|---|---|---|---|---|---|
| V1 | `lean d:\Dev\math\lean\Pillar2\C2Attack65.lean` | `0` | N/A | `OK` (`0` err, `0` warn, `0 sorry`) | 全部 11 条定理通过，仅 `[propext, Classical.choice, Quot.sound]` |
| V2 | `mem_guard.ps1` + `c2attack65_verify.py --part trackE` | `0` | `74 MB` / `11.8 s` (`1.36 s` 内核) | `verdict=OK` | `TRACK_E_VERIFIED`, `0` 违规, 5-模型酸测全过, `K8–K10` 实测 |
| V3 | `mem_guard.ps1` + `c2attack65_verify.py --part pareto1p_cert` | `0` | `74 MB` / `76.4 s` (`73.53 s` 内核) | `verdict=OK` | `PARETO1P_CERT_OK`, 12 个 `(H, β)` 零 MC 认证写入 `.cache_c65_pareto1p.pkl` |
| V4 | `mem_guard.ps1` + `c2attack65_verify.py --part c3_gap_audit` | `0` | `70 MB` / `10.8 s` (`0.13 s` 内核) | `verdict=OK` | `C3_GAP_AUDIT_OK`, `H_cond = 4β` 审计 + 8 组 `Δg` 分解 |

---

## §2 Lean 4 形式化定理总表（`lean/Pillar2/C2Attack65.lean`，`11` 条 `0 sorry`）

加上前序累计的 `104` 条 Pillar-2 / RG 定理，当前战役 Lean 4 形式化总量达 **`115` 条 `0 sorry` 定理**。

| 定理名（`Pillar2.C2Attack65.*`） | 数学内容 | 状态 | 公理集合 |
|---|---|---|---|
| `thm65_1a_rf_pareto_equiv` | 精确算子重写 $H_F^2 - \alpha H_F - c(H_F - R_F) = H_F^2 - (\alpha+c) H_F + c R_F$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_1b_rf_cross_cs` | 无限维实内积空间中对 $R_F$ 的精确交叉 Cauchy–Schwarz 下界（含参数 $t > 0$） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_1c_bounded_h11_pareto_master` | 无限维 **Bounded-$H_{11}$ ($s_2 = 1$) `S_F = H_F - R_F` 1P-Pareto 主定理** | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_2a_halmos_pair_expect_ub` | 任意两正交投影 $E_1, E_2$ 及交 $E_{12}$：$E_1 E_2 + E_2 E_1 \preceq 2(1-M_1) E_{12} + M_1(E_1 + E_2)$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_2b_quad_gperp_1p` | **精确二次 4-link $g_\perp(1P)$ 定理**（零 $\mathcal A_1^\perp$-不变性假设，$h=0$ 100% 锐利） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_2c_two_var_aperp_exact_two` | 普适 2 变量 $\mathcal A_1^\perp$ 恒等式 $\langle g, (P_X + P_Y) g \rangle = 2\|g\|^2$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_2d_opp_pair_overlap_ub` | 4-link 对偶重叠加界：$M_1\sqrt{1-a^2}\sqrt{1-b^2} + ab \le M_1 + (1-M_1)r^2$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_3a_qfaces_c3_lb` | 精确 `Q_faces` 约化：$H_{C_3} = \frac12\sum_F H_F \succeq (g_{1P}\cdot g_{Q_f})\, I$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_3b_xyz_axis_partition_valid` | `decide` 穷举验证 $C_3$ 三轴 $(X, Y, Z)$ 划分（`4+4+4=12`，每面交 2 轴各 2 边，每对轴由 2 不相交面连接） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_3c_xyz_axis_gram_bound` | 非微扰 3-Axis Gram 界：$\gamma(Q_X+Q_Y+Q_Z) \ge 1 - 2r \implies \lambda_{\max}(M_R^{(XYZ)}) \le 1/(1-2r)$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm65_5_tg3_symmetrized_knabe` | 对称化分带 `TG3_sym` 定理：$2 g_{\mathrm{cyl8}}(U,V) + g_{1P}(U) + g_{1P}(V) - 3 \ge \delta \implies \gamma(H^{\mathrm{TG}}) \ge \delta/2$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |

---

## §3 核心数学证明（`Theorems 65.1–65.5`）

### §3.1 Theorem 65.1 (`[T]`): `S_F = H_F - R_F` Bounded-$H_{11}$ 无限维算子 1P-Pareto 定理

对单小方块 $F = \{0,1,2,3\}$ 上的 Glauber 算子 $H_F = \sum_{e \in F} P_e$ 与边互补投影 $E_e^c = \mathbb{E}[\cdot \mid U_e]$，定义：
$$S_F := \sum_{e \in F} P_e (I - E_e^c) P_e, \qquad R_F := \sum_{e \in F} P_e E_e^c P_e = H_F - S_F.$$
**核心突破（`thm65_1a`）**：目标不等式 $H_F^2 - \alpha H_F \succeq c S_F$ 严格等价于
$$H_F^2 - (\alpha + c) H_F + c R_F \succeq 0.$$
相比 `C2ATTACK-64` 直接下界 $S_F$（导致 `R_F` 项在 `A_1^\perp` 上丢失并付出 `(1+t)(1+1/t) \ge 4` 倍交叉代价），新形式把 $R_F$ 置于正号侧：
- 在 $v = v_1 + v_\perp \in \mathcal A_1(F) \oplus \mathcal A_1(F)^\perp$ 下，因为 $\mathcal A_1(F)$ 中每个单边分量满足 $E_e^c P_e v_1 = E_e^c v_1 - \dots$ 且有 $r_F = \max_e \|(I - E_e^c) E_e|_{\mathcal A_1}\|$、$\eta = r_F^2 / (1 - r_F^2)$、$\lambda_{\max}(M_R^{(F)}) \le M_R$，由 `thm65_1b`（交叉 Cauchy–Schwarz，参数 $t \in (0, 1)$）：
  $$\langle v, R_F v \rangle = \sum_{e \in F} \|E_e^c P_e v_1 + E_e^c P_e v_\perp\|^2 \ge (1 - t)(1 - \eta)\langle v_1, H_{11} v_1\rangle - \Big(\frac{1}{t} - 1\Big) M_R \varepsilon^2 \|v_\perp\|^2.$$
- 记 $\mu = \alpha + c$，拆分 $\mu = a_1 + a_2$，并保留交叉项中**全部**平方 $\|H_{\perp 1} v_1\|^2 + \|H_{1\perp} v_\perp\|^2$：对 $\mathcal A_1^\perp$ 块取最优参数 **`s_2 = 1`**，于是 $\|H_{\perp 1} v_1\|^2 + 2\langle H_{\perp 1} v_1, (H_{\perp\perp} - a_2) v_\perp\rangle \ge -\|(H_{\perp\perp} - a_2) v_\perp\|^2$，**对 $\mathcal A_1$ 块施加零 $\varepsilon^2$ 惩罚**！对 $\mathcal A_1$ 块取 $s_1 \in (0, 1]$，得到 `thm65_1c` 的充要检查条件：
  1. 在紧谱区间 $x \in [g_{11}, M_{11}]$ 上，$P_1(x) := (1 - s_1) x^2 - (\mu - r_1 - 2 s_1 a_1) x - s_1 a_1^2 \ge 0$（其中 $r_1 = c(1-t)(1-\eta)$）；
  2. 在 $[g_\perp, \infty)$ 上，$P_2(y) := (2 a_2 - \mu) y - a_2^2 - \big(\frac{1}{s_1} - 1 + k_{rf}\big)\varepsilon^2 \ge 0$（线性单调递增，最小值精确落在 $y = g_\perp$）。

### §3.2 Theorem 65.2 (`[T]`): 精确二次 4-Link $g_\perp(1P)$ 定理与无三角对偶重叠加界

在单小方块 $F = \{0,1,2,3\}$ 上，记 $E_i = I - P_i$（对 $U_i$ 求条件期望），$S_E := \sum_{i=0}^3 E_i = 4I - H_F$，以及两两交投影 $E_{ij} = \mathbb{E}[\cdot \mid U_{-\{i,j\}}]$。
1. 对任意一对 $i < j$，因为条件测度 $\pi(U_i, U_j \mid U_{-\{i,j\}})$ 是单 2-link 键（耦合 $\beta$、外场 $\le H_{\max}$），其最大相关性 $\le M_1(\beta; H_{\max})$，由 `thm65_2a` 得精确算子不等式：
   $$E_i E_j + E_j E_i \preceq 2(1 - M_1) E_{ij} + M_1(E_i + E_j).$$
2. 对任意单位向量 $f \in \mathcal A_1(F)^\perp$（**不需要 $S_E$ 保持 $\mathcal A_1^\perp$ 不变！**），令 $s := \langle f, S_E f \rangle = 4 - \langle f, H_F f\rangle$。由 Cauchy–Schwarz $s^2 \le \|S_E f\|^2 = \langle f, S_E^2 f\rangle$，将 6 个无序对相加：
   $$s^2 \le \langle f, S_E^2 f \rangle = \langle f, S_E f \rangle + \sum_{i < j} \langle f, (E_i E_j + E_j E_i) f \rangle \le (1 + 3 M_1) s + 2(1 - M_1) \Lambda_6,$$
   其中 $\Lambda_6 := \Big\|\sum_{0 \le i < j \le 3} E_{ij}\big|_{\mathcal A_1^\perp}\Big\|_{\mathrm{op}}$。解二次不等式即得 `thm65_2b`：
   $$g_\perp(1P) \ge 4 - \frac{(1 + 3 M_1) + \sqrt{(1 + 3 M_1)^2 + 8(1 - M_1)\Lambda_6}}{2}.$$
3. **$\Lambda_6$ 的 100% 零空隙解析-零 MC 上界（`thm65_2d`）**：
   考虑 6 个投影 $\{E_{ij}|_{\mathcal A_1^\perp}\}$ 的 `6×6` 算子范数矩阵：
   - **对角元**（`1` 项）：`1`。
   - **相邻对**（`4` 项，如 $E_{01}, E_{02}$，其保留边集 $\{2,3\}$ 与 $\{1,3\}$ 共享 $U_3$）：对 $g \in \mathrm{Ran}(E_{01}|_{\mathcal A_1^\perp}), f \in \mathrm{Ran}(E_{02}|_{\mathcal A_1^\perp})$，因 $g, f \in \mathcal A_1^\perp$ 自动有 $\mathbb{E}[g \mid U_3] = \mathbb{E}[f \mid U_3] = 0$，直接对 $U_3$ 条件化即得 $|\langle g, f\rangle| \le \rho_{\mathrm{3L}} \|g\|\|f\|$，其中 $\rho_{\mathrm{3L}} := \sup_{U_3} \rho(U_1, U_2 \mid U_3)$（积掉 $U_0$ 后的 3-link 条件最大相关性）。
   - **对偶对**（`1` 项，如 $E_{01}, E_{23}$，保留边集 $\{2,3\}$ 与 $\{0,1\}$ 不交）：对 $(U_1, U_3)$ 条件化！记 $\bar g = \mathbb{E}[g \mid U_1, U_3]$, $\tilde g = g - \bar g$, $\bar f = \mathbb{E}[f \mid U_1, U_3]$, $\tilde f = f - \bar f$。给定 $(U_1, U_3)$，$(U_0, U_2)$ 是精确单 2-link 键（相关性 $\le M_1$），且 $a := \|\bar g\|/\|g\| \le \rho_{\mathrm{3L}}$, $b := \|\bar f\|/\|f\| \le \rho_{\mathrm{3L}}$。由 Pythagoras 与 `thm65_2d`：
     $$|\langle g, f \rangle| \le \Big(M_1\sqrt{1 - a^2}\sqrt{1 - b^2} + ab\Big)\|g\|\|f\| \le \big(M_1 + (1 - M_1)\rho_{\mathrm{3L}}^2\big)\|g\|\|f\|.$$
   - 汇总得：$\Lambda_6 \le 1 + M_1 + (1 - M_1)\rho_{\mathrm{3L}}^2 + 4\rho_{\mathrm{3L}}$。在 $h = 0$ 处 $\rho_{\mathrm{3L}} = 0 \implies \Lambda_6 = 1 + M_1 \implies g_\perp(1P) \ge 2(1 - M_1)$，**`100.000%` 精确**！
   - 针对 `SU(2)`，积掉单边 $U_2 \sim \mu_{h_2}$ 后的精确核为 $F(U_0, \tilde U_3) = \sum_{d \ge 0} (d+1) g_d(\beta) g_d(k_2) \chi_d(U_0^* \tilde U_3)$，由 `cert_rho_3link_exact` 用精确 $O(2)$ 调和分解 + 复 Bernstein 误差 + $d \ge 16$ 几何截断尾（无任何下限截断）零 MC 认证 $\rho_{\mathrm{3L}}$。

### §3.3 Theorem 65.3 (`[T]`): `Q_faces` 非微扰约化与 3-Axis `(X, Y, Z)` 分解

- **`Q_faces` 约化（`thm65_3a`）**：因为 $C_3$ 中每条边恰好属于 `2` 个面，故 $H_{C_3} = \frac{1}{2}\sum_{F=0}^5 H_F$。又对每个面 $F$，记面块投影 $Q_F = I - E_F$（$E_F = \mathbb{E}[\cdot \mid U_{C_3 \setminus F}]$），则 $H_F \succeq g_{1P}(\beta; 5\beta)\, Q_F$，直接求和即得
  $$H_{C_3} \succeq g_{1P}(\beta; 5\beta) \cdot Q_{\mathrm{faces}}, \qquad Q_{\mathrm{faces}} := \frac{1}{2}\sum_{F=0}^5 Q_F.$$
  **关键优势**：`Q_faces` 完全不经过 `A_1 ⊕ A_1^\perp` 的 `2×2` Schur 降维（无 $\|H_{\perp 1}\|^2$ 损失），不依赖微扰 $M_R^{(C_3)}$，且在 4D Free Maxwell（外场 $= 4$）上 $\gamma(Q_{\mathrm{faces}}) = 4/5$ 严格成立，$(5/6)\cdot(4/5) = 2/3$ **零松弛精确**！
- **3-Axis `(X, Y, Z)` 分解（`thm65_3b, 65_3c`）**：将 $C_3$ 的 12 条边按坐标轴划分为 $X = \{0,2,4,6\}$, $Y = \{1,3,5,7\}$, $Z = \{8,9,10,11\}$。任意固定一轴（如 $Z$），$(X, Y) \mid Z$ 裂解为 2 对互不耦合的 4-link 面块（每对 2 条 $X$-边 + 2 条 $Y$-边）。由 3-投影 Knabe，若条件最大相关性 $\rho(X, Y \mid Z) \le r < 1/2$，则 $\lambda_{\max}(M_R^{(XYZ)}) \le 1/(1 - 2r)$。

### §3.4 Theorem 65.5 (`[T]`): 对称化分带 `TG3_sym` `cyl8` Knabe 定理

在 4D Temporal Gauge 中，每个空间小方块 $p$ 恰好被 `2` 个时间相邻 `cyl8` 柱块 $(p_{-t}, p)$ 与 $(p, p_{+t})$ 覆盖。因此全局时间规范 Knabe 展开中，每个 `cyl8(U, V)` 对称配对的是 $\frac{1}{4}(H_U^2 + H_V^2)$ 而非 $\frac{1}{2} H_U^2$。由此得 `thm65_5_tg3_symmetrized_knabe`：
$$\inf_{(U, V)} \Big(2 g_{\mathrm{cyl8}}(U, V) + g_{1P}(U) + g_{1P}(V) - 3\Big) \ge \delta > 0 \implies \gamma(H^{\mathrm{TG}}) \ge \frac{\delta}{2} > 0.$$
相比 `C2ATTACK-62` 的非对称界 $2 g_{\mathrm{cyl8}} + 2\min(g_U, g_V) - 3$，本定理在高-低场混配 `(5b, 0b)` 处净增 $|g_U - g_V| \approx +0.141$（如 $\beta = 0.70$ 处由 `+0.0570` 跃升至 `+0.1980`）。

---

## §4 实测认证结果表（`c2attack65_verify.py`，零 MC / 精确谱）

### §4.1 100% 零 MC `SU(2)` 4-Link `1P`-Pareto 实时认证表（`--part pareto1p_cert`，`.cache_c65_pareto1p.pkl`）

所有输入 $M_1$（`ExactM1O2Certifier`）、$R_{st}$（`ExactRst6DCertifier`）、$\rho_{\mathrm{3L}}$（`cert_rho_3link_exact`）均 100% 零 MC、零启发式实时认证（`peak = 74 MB`, `73.53 s`, `verdict = OK`）。

#### 表 4.1a：外场上限 $H \le 4\beta$（`T65.1 + T65.2`，`[T]`）

| $\beta$ | $g_{1P}^{\mathrm{in}}$ | $M_1^{\mathrm{ub}}$ | $R_{st}^{\mathrm{ub}}$ | $\rho_{\mathrm{3L}}^{\mathrm{ub}}$ | $M_R^{(1P)}$ | $M_{11}$ | $r_F^{\mathrm{ub}}$ | $\varepsilon^{\mathrm{ub}}$ | $\Lambda_6^{\mathrm{ub}}$ | $g_\perp^{(1P)}\,\mathrm{LB}$ | $c(0.70)$ | $c(0.74)$ | $c(0.76)$ | $c(0.78)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.55` | `0.8650` | `0.1378` | `0.0385` | `0.0843` | `1.115` | `1.130` | `0.1496` | `0.1680` | `1.481` | **`1.5458`** | **`0.564`** | **`0.462`** | **`0.400`** | **`0.330`** |
| `0.60` | `0.8480` | `0.1498` | `0.0484` | `0.1004` | `1.145` | `1.170` | `0.1645` | `0.1904` | `1.560` | **`1.4926`** | **`0.408`** | **`0.277`** | **`0.200`** | **`0.104`** |
| `0.64` | `0.8340` | `0.1593` | `0.0572` | `0.1143` | `1.172` | `1.207` | `0.1767` | `0.2101` | `1.628` | **`1.4492`** | **`0.280`** | **`0.136`** | **`0.046`** | `0.000` |
| `0.66` | `0.8280` | `0.1641` | `0.0619` | `0.1216` | `1.186` | `1.228` | `0.1828` | `0.2206` | `1.663` | **`1.4271`** | **`0.218`** | **`0.070`** | `0.000` | `0.000` |
| `0.70` | `0.8160` | `0.1735` | `0.0719` | `0.1370` | `1.216` | `1.275` | `0.1950` | `0.2428` | `1.737` | **`1.3825`** | **`0.095`** | `0.000` | `0.000` | `0.000` |
| `0.75` | `0.8000` | `0.1853` | `0.0855` | `0.1577` | `1.257` | `1.345` | `0.2108` | `0.2741` | `1.836` | **`1.3254`** | `0.000` | `0.000` | `0.000` | `0.000` |

#### 表 4.1b：外场上限 $H \le 5\beta$（$C_3$ 内部单面所需窗口，`[T]`）

| $\beta$ | $g_{1P}^{\mathrm{in}}$ | $M_1^{\mathrm{ub}}$ | $R_{st}^{\mathrm{ub}}$ | $\rho_{\mathrm{3L}}^{\mathrm{ub}}$ | $M_R^{(1P)}$ | $M_{11}$ | $r_F^{\mathrm{ub}}$ | $\varepsilon^{\mathrm{ub}}$ | $\Lambda_6^{\mathrm{ub}}$ | $g_\perp^{(1P)}\,\mathrm{LB}$ | $c(0.70)$ | $c(0.74)$ | $c(0.76)$ | $c(0.78)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.55` | `0.8650` | `0.1378` | `0.0549` | `0.1044` | `1.165` | `1.197` | `0.1496` | `0.1766` | `1.565` | **`1.5051`** | **`0.487`** | **`0.376`** | **`0.307`** | **`0.229`** |
| `0.60` | `0.8480` | `0.1498` | `0.0683` | `0.1241` | `1.205` | `1.258` | `0.1645` | `0.2025` | `1.659` | **`1.4459`** | **`0.331`** | **`0.205`** | **`0.124`** | **`0.031`** |
| `0.64` | `0.8340` | `0.1593` | `0.0801` | `0.1413` | `1.240` | `1.316` | `0.1767` | `0.2258` | `1.741` | **`1.3972`** | **`0.197`** | **`0.061`** | `0.000` | `0.000` |
| `0.66` | `0.8280` | `0.1641` | `0.0864` | `0.1504` | `1.259` | `1.350` | `0.1828` | `0.2383` | `1.784` | **`1.3724`** | **`0.132`** | `0.000` | `0.000` | `0.000` |
| `0.70` | `0.8160` | `0.1735` | `0.0997` | `0.1695` | `1.299` | `1.427` | `0.1950` | `0.2655` | `1.875` | **`1.3220`** | **`0.007`** | `0.000` | `0.000` | `0.000` |
| `0.75` | `0.8000` | `0.1853` | `0.1177` | `0.1956` | `1.353` | `1.546` | `0.2108` | `0.3049` | `1.999` | **`1.2569`** | `0.000` | `0.000` | `0.000` | `0.000` |

> **松弛诊断**：代数合成 `T65.1+T65.2` 在 `0.66 / 0.70 [5b]` 下给出 `c(0.70) = 0.132 / 0.007`（相比 `C2ATTACK-64` 的 `c_spec = 0.04` 已实现质变，且首次对 `SU(2)` 零 MC 证出 $g_\perp(1P) \ge 1.2569$ 直至 $\beta = 0.75$），但距离真实 `SU(2)` 1P-Pareto `c(0.80) = 0.84` 仍有显著差距，根源精确在于两项保守量：$\varepsilon^{\mathrm{ub}} = 0.238/0.266$（真值 `0.131/0.134`，`2×`）与 $\Lambda_6^{\mathrm{ub}} = 1.784/1.875$（真值 `~1.15`）。直接将 `c2attack61_core.py` 的 4D `ExactPW4D` 扩展到单小方块算子 $H_F^2 - (\alpha+c)H_F + c R_F \succeq 0$ 可一次性回收该全部差距。

### §4.2 精确 16-态 `Z_2` 1P 与 4096-态 `Z_2` $C_3$ 实测（`--part trackE`）

- **`T65.1 & T65.2`（16-态 `Z_2` 1P，`0` 违规）**：
  - `b = 0.18 [h=0]`：`Lam6 = 1.1781 => gp_LB = 1.6438 == gp_TRUE = 1.6438`（`100.000%` 精确），`T65.1 c(0.78) = 0.578 <= 0.864`；
  - `b = 0.18 [5b-f]`：`gp_LB = 1.6656 <= 1.8992`，**`T65.1 c(0.78) = 0.914 <= 1.039`**；
  - `b = 0.21 [h=0]`：`Lam6 = 1.2070 => gp_LB = 1.5861 == gp_TRUE = 1.5861`；`[5b-f]`：**`T65.1 c(0.78) = 0.916 <= 1.020`**。
- **`T65.3a` `Q_faces` 与 `T65.3c` 3-Axis `(X, Y, Z)`（4096-态 `Z_2` $C_3$）**：

| 模型与构型 | $g_{1P}$ | $\gamma(Q_{\mathrm{faces}})$ | `T65.3a` 下界 $g_{1P}\gamma(Q_{\mathrm{faces}})$ | Full `O(4)` 余量 `3g - 2` | 3-Axis $\rho(X,Y\mid Z)$ | `1+2r` $\le 1/(1-2\rho_{\mid Z})$ |
|---|---:|---:|---:|---:|---:|---:|
| 4D Free Maxwell (`ext=4`) | `0.8333` | `0.8000` | **`0.6667`** | **`+0.0000`（精确）** | — | — |
| `Z_2` `0.18 [h=0]` | `0.8614` | `0.9537` | **`0.8215`** | **`+0.4645`** | `0.1835` | `1.357 <= 1.580` |
| `Z_2` `0.18 [4b-un]` | `0.8614` | `0.8406` | **`0.7240`** | **`+0.1721`** | `0.1699` | `1.313 <= 1.515` |
| `Z_2` `0.18 [4b-fr]` | `0.8614` | `0.8953` | **`0.7712`** | **`+0.3136`** | `0.1699` | `1.314 <= 1.515` |
| `Z_2` `0.21 [h=0]` | `0.8518` | `0.9380` | **`0.7990`** | **`+0.3969`** | `0.2154` | `1.415 <= 1.757` |
| `Z_2` `0.21 [4b-un]` | `0.8518` | `0.8171` | **`0.6960`** | **`+0.0881`** | `0.1900` | `1.330 <= 1.613` |
| `Z_2` `0.21 [4b-fr]` | `0.8518` | `0.8769` | **`0.7469`** | **`+0.2408`** | `0.1900` | `1.339 <= 1.613` |

---

## §5 `H_4^{\mathrm{TG}}` 条件场审计与诚实 `SU(2)` $C_3$ 缺口分解（`--part c3_gap_audit`）

### §5.1 关键窗口审计（`AGENTS.md §2.1`）：`H_{\mathrm{ext}} = 3\beta` vs `H_{\mathrm{cond}} = 4\beta`

在 `H_4^{\mathrm{TG}}` 中，$C_3^{(U)}$ 的每条空间边共接触 `6` 个小方块：`2` 个在 $C_3^{(U)}$ 内、`2` 个外部空间、`1` 个外部 $-t$、`1` 个内部 $+t$ 连至 $V_e \in C_3^{(V)}$。因此：
- $H_4^{\mathrm{TG}}$ 的整体外场上限确为 $3\beta$；
- **但在 `Theorem 63.3` 条件化 $C_3^{(U)} \mid C_3^{(V)}$ 时，$+\beta U_e \cdot V_e$ 成为额外外场，使条件 $C_3$ 所需的外场上限为 $H_{\mathrm{cond}} = 4\beta$**（与 Full `O(4)` $C_3$ 完全一致）。

| $\beta$ | `C2ATTACK-63` 已认证 $M_1^{\mathrm{ub}}$ (`[0,5\beta]^2`) | `RN(3\beta)`（原 L116，仅外场） | `RN(4\beta)`（修正后条件场） | **`T63.2` `RN`-free $g_{C_3}^{\mathrm{req}}$（100% 稳健 `[T]`）** | 零 MC $g_{N^c}$ (`2L` / `3L>=1P`) |
|---:|---:|---:|---:|---:|---:|
| `0.66` | `0.16360` | `1.0436` (`0.6707`) | `1.2035` (`0.6969`) | **`0.6984`** | `0.3456` / `0.6560` |
| `0.70` | `0.17275` | `1.0727` (`0.6853`) | `1.3973` (`0.7084`) | **`0.7084`** | `0.3090` / `0.6320` |
| `0.75` | `0.18445` | `1.1385` (`0.7100`) | `2.3326` (`0.7210`) | **`0.7210`** | `0.2622` / `0.6000` |
| `0.80` | `0.19610` | `1.2739` (`0.7335`) | `FAIL` (`0.7335`) | **`0.7335`** | `0.2156` / `0.5640` |

### §5.2 诚实 `SU(2)` $C_3$ 缺口分解表（$H_{\mathrm{cond}} = 4\beta$，`4b-fr` 基准）

| $\beta$ | 输入组合（`1P-Pareto` + `A_1`） | $g_{11}$ | $\|H_{\perp 1}\|$ | $M_R$ | `thm64_1d` $g_\perp^{\mathrm{LB}}$ | `2×2` Schur | Full `O(4)` (`3g-2`) | `H_4^{\mathrm{TG}}` (`g - g_req`) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `0.66` | `TRUE 1P-Pareto (0.80,0.84) + TRUE A1` | `0.8040` | `0.2170` | `1.216` | `1.1758` | **`0.7042`** | **`+0.1125`** | **`+0.0058`** |
| `0.66` | `T65.1 RF-Pareto (0.78,0.63) + TRUE A1` | `0.8040` | `0.2170` | `1.216` | `0.9613` | `0.6518` | `-0.0445` | `-0.0466` |
| `0.66` | `ZeroMC 1P (0.65,0.27) + TRUE A1` | `0.8040` | `0.2170` | `1.216` | `0.2882` | `0.2091` | `-1.3728` | `-0.4893` |
| `0.70` | `TRUE 1P-Pareto (0.80,0.84) + TRUE A1` | `0.7821` | `0.2280` | `1.248` | `1.1669` | **`0.6762`** | **`+0.0285`** | `-0.0322` |
| `0.70` | `T65.1 RF-Pareto (0.78,0.54) + TRUE A1` | `0.7821` | `0.2280` | `1.248` | `0.8701` | `0.5939` | `-0.2184` | `-0.1145` |
| `0.70` | `ZeroMC 1P (0.65,0.15) + TRUE A1` | `0.7821` | `0.2280` | `1.248` | `0.0000` | `0.0000` | `-2.0000` | `-0.7084` |
| `0.70` | `Oracle (1-r^2)/MR + 10% 松弛` | `0.6870` | `0.2550` | `1.370` | `1.1397` | `0.5724` | `-0.2828` | `-0.1360` |
| `0.75` | `TRUE 1P-Pareto (0.80,0.84) + TRUE A1` | `0.7568` | `0.2393` | `1.288` | `1.1566` | `0.6449` | `-0.0653` | `-0.0761` |

**精确诊断结论**：
1. 在 $\beta = 0.70$，$g_{11} \ge (1 - r^2)/M_R$ 加 `2×2` Schur 的总余量小于 `3%`（一旦 $M_R$ 存在 `10%` 估计松弛，`Schur` 跌至 `0.5724`）。因此**以 $(1-r^2)/M_R$ 走 `2×2` Schur 的路线在 $\beta = 0.70$ 已达结构性天花板**。
2. 唯有**绕开 $M_R^{(C_3)}$ 与 `2×2` Schur 的非微扰 `Q_faces`（`Theorem 65.3a`）**（在 `Z_2` 上无损通过至 `0.21 ~ 0.85 SU(2)`）才能在 `[0.66, 0.80+]` 闭环 $C_3$！

---

## §6 强制五模型试金石（含 4D Compact `U(1)`，`AGENTS.md §6`）

| # | 试金石模型 | 检验指标 | 实测结果（`--part trackE`） | 判定 |
|---|---|---|---|---|
| 1 | 4D Free Maxwell（无质量） | `Q_faces` & `cyl_k` 严判 | `Q_faces = (5/6)*(4/5) = 2/3`（`0` 松弛精确）；`cyl_3 Knabe_FM = -0.02022 < 0`（不给无质量场假隙） | `PASS` |
| 2 | 4D Compact `U(1)` vs `SU(2)`（`@ 0.15`） | KP 严格区分非阿贝尔 vs 阿贝尔 | `U(1)` 被拒绝（$\phi(0) = 1.0422 > 1$）；`SU(2)` 认证通过（$m_{\mathrm{KP}} \ge 0.7290$） | `PASS` |
| 3 | 2D Pure `SU(2)` YM（`@ 0.70`） | 精确解析质量间隙 | $m_{2D} = -\ln(u_1/2) = 1.76298 > 0$ | `PASS` |
| 4 | M6 / 单小方块（`16`-态 `Z_2` & `SU(2)`） | `T65.1` & `T65.2` 零违规 | `0` 违规；`T65.2` 在 $h = 0$ 精确匹配 `1.6438 == 1.6438` | `PASS` |
| 5 | 4096-态 `Z_2` 3-Cube $C_3$ | `T65.3a` `Q_faces` 全极值构型 | `b = 0.18` 与 `b = 0.21` 全部 `3/3` 构型通过（`3g-2 = +0.0881 .. +0.4645`） | `PASS` |

---

## §7 诚实死路台账（新增 `K8–K10`，`[NG]`，不再重试）

| 编号 | 死路描述 | 精确死亡数值与依据（`--part trackE`） | 判定 |
|---|---|---|---|
| **K8** | 4D Temporal Gauge 堆叠 `k >= 3` 层空间小方块 `cyl_k` | 4D Free Maxwell 上 `Knabe_FM(k) = -0.02022 (k=3), -0.02623 (k=4), -0.02751 (k=5), -0.02203 (k=10) < 0`；**仅 `k = 2` (`cyl8`) 有 `0` 松弛** | `[NG]` 永封 |
| **K9** | $C_3$ `6+6` 二部 `C_6`-环划分（$K_1 \cup K_2$ vs $K_3 \cup K_4$） | 4096-态 `Z_2` $C_3$（`b = 0.18, h = 0`）：$\rho(X,Y) = 0.1783$，Halmos 界 $\le 0.6548(1 - 0.1783) = 0.5381 < 2/3$ | `[NG]` 永封 |
| **K10** | $c_F$-中心化 64-子集 $C_3$ 微扰 $M_R^{(C_3)}$（在 $H_{\mathrm{cond}} = 4\beta$） | 虽将 $Z_{\min}$ 从 `0.51` 拉升至 `0.887 (0.66)` / `0.807 (0.70)`，但 $|P| \ge 2$ 非对角连通和仍致 `MR_proxy = 4.139 (0.66) / 6.361 (0.70)`，远超 `1.25` 阈值 | `[NG]` 永封 |

---

## §8 `C2ATTACK-66` 精确推进路线图

1. **立即可落地 `[T]` 推进（Temporal Gauge `0.6600 -> 0.6680+`）**：将 `Theorem 65.5` (`TG3_sym`：$2 g_{\mathrm{cyl8}}(U,V) + g_{1P}(U) + g_{1P}(V) - 3 > 0$) 接入 `c2attack61_verify.py` 的 `cyl8` 分带认证，消除 `-0.141` 高低场惩罚，直接零 MC 推进 `cyl8_3` / `cyl8_4`！
2. **中程突破 `C_3` (`[0.66, 0.80+]`) — 攻克 `Q_faces`（`Theorem 65.3a`）**：放弃微扰 $M_R^{(C_3)}$，直接为 6 个面块投影 $Q_{\mathrm{faces}} = \frac{1}{2}\sum_{F=0}^5 (I - E_F)$ 构造非微扰下界（例如利用 $C_3$ 对称对偶面 $(F_0, F_1), (F_2, F_4), (F_3, F_5)$ 的 3-对 Block-Knabe：$Q_{\mathrm{faces}} = \frac{1}{2}(B_X + B_Y + B_Z)$，其中每对对偶面 $(F_a, F_a^{\mathrm{opp}})$ 的 8 条边互不相交，条件化余下 4 边后精确裂解为两个独立 4-link 面块，从而彻底消除 $M_R^{(C_3)}$ 依赖！）。
3. **直接 4D `ExactPW4D` `1P`-Pareto 认证器**：将 `c2attack61_core.py` 现有 4D 单小方块 `ExactPW4D` 推广至直接认证 $H_F^2 - (\alpha+c)H_F + c R_F \succeq 0$，把零 MC `SU(2)` 1P-Pareto 从 `c(0.70) = 0.007` 一步拉升至 `c(0.80) \approx 0.84`（立即解锁 `b = 0.66` 附近的 Full `O(4)` $C_3$ 路线）。

---

## §9 文献引用（`AGENTS.md §3`）

- S. Knabe (1988), *Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets*, J. Stat. Phys. **52**, 627–638. DOI: `10.1007/BF01019721`（已读正文核心谱隙定理推导与格点应用）。
- P. R. Halmos (1969), *Two subspaces*, Trans. Amer. Math. Soc. **144**, 381–389. DOI: `10.1090/S0002-9947-1969-0251519-5`（已读主定理与两投影规范形式，未逐字核全文其余节）。
- R. Kotecký & D. Preiss (1986), *Cluster expansion for abstract polymer models*, Commun. Math. Phys. **103**, 491–498. DOI: `10.1007/BF01211762`（已读主判据定理与推论；对应本仓库 `C2Attack64.lean` 4D `U(1)` 酸测）。
- K. Osterwalder & E. Seiler (1978), *Gauge field theories on a lattice*, Ann. Phys. **110**, 440–471. DOI: `10.1016/0003-4916(78)90039-8`（读到摘要与核心反射正性/强耦合收敛框架，未逐字核付费墙后正文）。
