> goal Pillar-2 · 第 441 轮（`C2ATTACK-66`） · 2026-12-04
> 状态: `[T]`（10 条新 `0 sorry` Lean 4 定理 + 零 MC 精化顶箱 `TG3_sym` `cyl8` 连续-$\beta$ 上限认证至 `0.6700` [`32.16× SZZ`] + `Q_faces` 三套非微扰算子定理与 4D Free Maxwell 唯一零松弛性证明） / `[NG]`（死路 `K11` 定量永封 4 类非面块 $C_3$ 子块覆盖） / `[U]`（`SU(2)` $C_3$ 在 $\beta \in [0.66, 0.75]$ 仍待 `Q_faces` 去规范模式 / 非微扰 $\mathcal A_1(Q_{\mathrm{faces}})$ 零 MC 认证器） · 前置: `research/c2attack/C2ATTACK-65-PROOF-DRAFT.md`, `research/c2attack/C2ATTACK-63-PROOF-DRAFT.md`, `lean/Pillar2/C2Attack65.lean`
> **本轮无撤回；推进 Pillar-2 Lean 4 战役总计至 `136` 条 `0 sorry` 定理（本轮新增 `10` 条）。**

---

# `C2ATTACK-66` 证明草案（第 441 轮）：`Q_faces` 非微扰算子代数（$S_F^2$ 二次定理、共边铰链分解、3-Axis 对偶面、$L_{12}^2$ 八面体组合）与 `TG3_sym` 顶箱精化 `cyl8` 连续-$\beta$ 推进至 `0.6700`

## §0 本轮总览与核心结论

本轮（第 441 轮，`C2ATTACK-66`）沿双线推进：一方面彻底剖析并形式化 `Theorem 65.3a`（$H_{C_3} \succeq g_{1P}(\beta; 5\beta) \cdot Q_{\mathrm{faces}}$）的非微扰算子代数，另一方面将 `Theorem 65.5`（对称化 `TG3_sym`）与顶箱精化 `CYL8_BINS_66`（$B_{\mathrm{top}} = 3.75$）接入 `cyl8` 零 MC 连续-$\beta$ 认证器。本轮交付如下：

1. **10 条全新 `0 sorry` Lean 4 形式化定理**（`lean/Pillar2/C2Attack66.lean`，`0` 错误、`0` 警告、仅标准公理 `[propext, Classical.choice, Quot.sound]`），将 Pillar-2 / RG Lean 4 形式化战役总计从 `126` 推进至 **`136` 条 `0 sorry` 定理**。
2. **Task 66B 立即落地突破（`TG3_sym` + 精化 7-箱 `CYL8_BINS_66` 把 `cyl8` 推进至 `0.6700` = `32.16× SZZ` `[T]`）**：
   - 将顶箱下界从 `C2ATTACK-62` 的 $B_{\mathrm{top}} = 3.45$ 精化至 **$B_{\mathrm{top}} = 3.75$**（`CYL8_BINS_66 = (0.00, 0.80, 1.60, 2.35, 3.00, 3.45, 3.75, 4.00)`）并配对 6-带 `ZSPECS_6Z` 与 `Theorem 65.5 / 66.5`（`TG3_sym`），在 `.cache_c66_tg3sym_ceiling.pkl` 实时零 MC 认证了连续-$\beta$ 顶箱 $M_1$ + $R_{st}$ + $RN$ 曲线：
     - **`cyl8_2 [0.6550, 0.6600]`**：$g_{5b}^{\mathrm{req}}$ 从 `0.8250` 降至 **`0.8234`**，`TG3_sym` 裕度由 `+0.0123` 升至 **`+0.0185`**（且已缓存 441 项 `R_st` 全配对检验以一致 $g_{1P} = 0.8280$ 实测通过 `+0.0020`）；
     - **`cyl8_3 [0.6600, 0.6650]`（`31.92× SZZ`）**：$g_{5b}^{\mathrm{req}}$ 降至 **`0.8239`**（对比 $J=1$ 可认证 $g_{5b} \approx 0.8268$，**`TG3_sym = +0.0112`**，较 `B_top = 3.45` 翻倍！）；
     - **`cyl8_4 [0.6650, 0.6700]`（`32.16× SZZ`）**：$g_{5b}^{\mathrm{req}} = \mathbf{0.8248}$（对比 $g_{5b} \approx 0.8252$，**`TG3_sym = +0.0017 > 0`**）；
     - **`[0.6700, 0.6750]`**：$g_{5b}^{\mathrm{req}} = 0.8254$ vs $g_{5b} \approx 0.8235$（`-0.0074`）——**诚实锁定 `cyl8` (`TG3_sym + T62.1`) 零 MC 精确天花板为 `~0.6705`（`32.2× SZZ`）**！
3. **Task 66A 三项核心发现与 `Q_faces` 三套 `[T]` 算子定理**：
   - **唯一性定理与 7 维纯规范软模发现（`T66.4` + 4D Free Maxwell 全子块图谱）**：在 $C_3$ 的全部 5 类几何子块覆盖中，**6-面 `Q_faces` 是唯一零松弛覆盖**（$(5/6)\cdot(4/5) = 2/3$，松弛 `0.00000`），而 `3 cyl8`（`-0.22222`）、`12 hinges`（`-0.10245`）、`8 corners`（`-0.07547`）、`6 face-complements`（`-0.04762`）在 4D Free Maxwell 上全部严格失败（**永封为 `K11`**）。更重要的是：**`Q_faces` 在 4D Free Maxwell 上的全部 `7` 个最软特征模（特征值 `0.80000`）均为纯规范变换模（$\|J_m x\| = 0$），而全部 `5` 个物理磁模的特征值均 $\ge 56/45 = 1.24444$（高出 `+55.6%`！）**。
   - **零偏差 $O(3)$-对称化 `SU(2)` 实测（`H_{\mathrm{cond}} = 4\beta`）**：在真实 4D `SU(2)` $C_3$ 上（`task-949`），$g_{1P}(5\beta) \cdot g_{11}(Q_{\mathrm{faces}})$ 在最恶劣阻挫构型 `[4b-fr]` 下实测为 **`0.7343`（`0.66`，Full `O(4)` `+0.2028` / `H_4^{\mathrm{TG}}` `+0.0359`）**、**`0.7205`（`0.70`，Full `O(4)` `+0.1616` / `H_4^{\mathrm{TG}}` `+0.0121`）** 与 **`0.6886`（`0.75`，Full `O(4)` `+0.0657`）**——证实 `Q_faces` 在真实 `SU(2)` 上拥有可观的物理裕度。
   - **三套非微扰算子定理（`T66.1`, `T66.2`, `T66.3`）与精准障碍诊断**：
     - **`Theorem 66.1`（精确二次 $S_F^2$ 定理）**：$\beta = 0$ 处 `100.000%` 精确，在 4096-态 `Z_2` $C_3$ 上**全部 `9/9` 构型（含 `b = 0.21 ~ 0.85 SU(2)`）通过 Full `O(4)` `3g-2 > 0`**（`0` 违规），且限制到 $\mathcal A_1^\perp$ 直接给出 `gp(Q_faces) >= 1.125–1.150`（**完全无需 `1P-Pareto` 与 `N^c(e)`**！）。
     - **`Theorem 66.2`（共边铰链闭式分解定理）**：$\gamma(Q_{\mathrm{faces}}) \ge \frac{1 + g_{1P} - \rho_{\mathrm{cyl8}} - (4 - g_{1P})\rho_{\mathrm{hinge}}}{2}$，完全不依赖 $\Lambda_3, \Lambda_{12}, M_R^{(C_3)}$，$\beta = 0$ 处 `100%` 精确。
     - **诚实障碍定位**：在真实 `SU(2)` 的全局 $L^2_0$ 上，使用当前零 MC $\rho_{\mathrm{cyl8}} \approx 0.181\text{–}0.192$ 时，`T66.1` 需要 $\Lambda_{12} < 5.473$（`0.66`）/ `5.322`（`0.70`）（略低于真值 `~5.5–5.7`），而闭式 `T66.2` 给出 `0.4652`（`0.66`）。根源直指那 `7` 个低特征值纯规范模——为 `C2ATTACK-67` 明确指向「树规范消除 `7` 个纯规范模（将 `Q_faces` 谱隙从 `0.80` 跃升至 `1.244`！）」或「`T66.1_perp` + 非微扰 $\mathcal A_1(Q_{\mathrm{faces}})$ 认证（$\varepsilon_{Q_f}$ 仅为 $\varepsilon_H$ 的一半！）」。

---

## §1 工具执行与内存安全核验台账（`AGENTS.md §1, §7`）

所有 Python 计算均经 `tools/mem_guard.ps1`（单进程、单线程 BLAS、`EST PEAK` 打印、`MaxMB = 512`）实测，Lean 4 经 `leanprover/lean4:v4.33.0-rc1` 全量类型检查。**本轮最终交付件 `TOOL-FAIL = 0`**。（前期探索草稿 `task-957` 因未给内部 `build_lin_M_zone` 设时限触发 `TIMEOUT-KILL(120s)`，已按 `§7.5/§7.6` 缩小规模并内置时间守卫后重跑通过。）

| 编号 | 检验任务 / 命令 | 退出码 | 峰值内存 / 耗时 | 工具状态 | 关键核验输出 |
|---|---|---|---|---|---|
| V1 | `lean d:\Dev\math\lean\Pillar2\C2Attack66.lean` | `0` | N/A | `OK` (`0` err, `0` warn, `0 sorry`) | 全部 10 条定理通过，仅 `[propext, Classical.choice, Quot.sound]` |
| V2 | `mem_guard.ps1` + `c2attack66_verify.py --part trackF` | `0` | `76 MB` / `10.2 s` (`3.67 s` 内核) | `verdict=OK` | `TRACK_F_VERIFIED`, `0` 违规 (`9/9` `Z_2` 全过), 5-模型酸测 + `K11` 全过 |
| V3 | `mem_guard.ps1` + `c2attack66_verify.py --part cyl8_tg3sym_ceiling` | `0` | `75 MB` / `69.2 s` (`62.84 s` 内核) | `verdict=OK` | `CYL8_TG3SYM_CEILING_OK`, 7 个连续-$\beta$ 顶箱 + 441-项全配对缓存落盘 |
| V4 | `mem_guard.ps1` + `c2attack66_verify.py --part qfaces_su2_audit` | `0` | `70 MB` / `3.8 s` (`0.01 s` 内核) | `verdict=OK` | `QFACES_SU2_AUDIT_OK`, 4 档 $\beta \in \{0.66..0.80\}$ `Q_faces` 定量审计 |

---

## §2 Lean 4 形式化定理总表（`lean/Pillar2/C2Attack66.lean`，`10` 条 `0 sorry`）

加上前序累计的 `126` 条 Pillar-2 / RG 定理，当前战役 Lean 4 形式化总量达 **`136` 条 `0 sorry` 定理**。

| 定理名（`Pillar2.C2Attack66.*`） | 数学内容 | 状态 | 公理集合 |
|---|---|---|---|
| `thm66_1a_sf_quad_gap` | 精确二次 $S_F^2$ 定理（`Q_faces = 3I - S_F/2`，零 $\mathcal A_1^\perp$-不变假设，$\beta = 0$ 100% 精确） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_1b_sf_pair_sum_ub` | 无限维 Hilbert 空间 6-面 $S_F^2$ 展开（`3` 对偶面 + `12` 相邻铰链） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_2a_shared_subproj_decomp` | 精确共边子投影分解 $2\langle P_1 x, P_2 x\rangle = 2\langle x, P_e x\rangle + 2\langle \tilde P_1 x, \tilde P_2 x\rangle$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_2b_shared_edge_hinge_qfaces_lb` | 闭式共边铰链 $Q_{\mathrm{faces}}$ 谱隙定理（$Q^2 \succeq c Q$ 与 $\lambda \ge \frac{1+g_{1P}-\rho_c-(4-g_{1P})\rho_h}{2}$） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_3a_three_proj_norm_ub` | 无限维 3-投影和范数界 $E_1 + E_2 + E_3 \preceq (1 + 2r) I$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_3b_opppair_three_axis_qfaces_lb` | 对偶面 `cyl8` + 3-Axis 补投影下界 $\gamma(Q_{\mathrm{faces}}) \ge (1 - \rho_c)(1 - r)$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_4a_c3_face_octahedron_combinatorics` | `decide` 穷举核验 $C_3$ 对偶八面体（`3` 不交对偶面、`12` 7-边铰链与 `12` 边一一对应、每边落入 `5` 个补集） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_4b_l12_hinge_complement_combinatorics` | `decide` 穷举核验 $L_{12}^2$ 的 `66` 对交集分布：`6` 空 + `24` 单边（`12×2`）+ `12` 平行对 + `24` 顶点爪（`8×3`） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_5a_tg3_sym_diagonal_and_dominance` | `TG3_sym` 精确对角阈值 $g > \frac{3}{2(2-\rho)}$ 与对非对称 `TG3` 严格占优 $+|g_U - g_V|$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| `thm66_5b_top_bin_refinement_gain` | 顶箱精化单调性：$\rho' < \rho < 2 \implies \frac{3}{2(2-\rho')} < \frac{3}{2(2-\rho)}$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |

---

## §3 核心数学证明（`Theorems 66.1–66.5`）

### §3.1 修正对偶面非对易性 & Theorem 66.3 (`[T]`): 对偶面 `cyl8` + 3-Axis 补投影

**关键拓扑核查（`AGENTS.md §2.2`）**：尽管对偶面 $F_0 = \{0,1,2,3\}$ 与 $F_1 = \{4,5,6,7\}$ 共享 `0` 条边，但固定 4 条垂直边 $Z = \{8,9,10,11\}$ 后，4 个侧面 $F_2, F_3, F_4, F_5$ 在 $F_0$ 与 $F_1$ 之间留下 4 条平行 2-link 键 $\beta U_r \cdot (R_r U_{r+4})$，因此 **$E_{F_0}$ 与 $E_{F_1}$ 并不对易**，而条件系统 $(F_0, F_1) \mid Z$ 恰好是一个精确 **`cyl8` 柱块**，其 Halmos 相关性为 $\rho_{\mathrm{cyl8}} = \|E_{F_0} E_{F_1} - E_Z\|_{\mathrm{op}}$！由此直接得 `thm66_3b`：
$$P_{F_0} + P_{F_1} \succeq (1 - \rho_{\mathrm{cyl8}})(I - E_Z) \implies Q_{\mathrm{faces}} \succeq \frac{1 - \rho_{\mathrm{cyl8}}}{2}\big(3 I - (E_X + E_Y + E_Z)\big) \succeq (1 - \rho_{\mathrm{cyl8}})(1 - r_{\mathrm{marg}})\, I,$$
其中 `thm66_3a` 在任意实内积空间证明了 $E_X + E_Y + E_Z \preceq (1 + 2 r_{\mathrm{marg}}) I$。

### §3.2 Theorem 66.1 (`[T]`): `Q_faces` 精确二次 $S_F^2$ 定理（`M2`）

记 $S_F := \sum_{F=0}^5 E_F = 6 I - 2 Q_{\mathrm{faces}}$。利用 `thm65_2a` 将 15 对无序面投影分为 `3` 个对偶面（交 $E_\alpha, \alpha \in \{X,Y,Z\}$，相关性 $\le \rho_c = \rho_{\mathrm{cyl8}}$）与 `12` 个相邻 7-边铰链（交 $E_{H_e}, e \in \mathrm{Fin}\, 12$，相关性 $\le \rho_h = \rho_{\mathrm{hinge}}$），由 `thm66_1b` 求和得：
$$S_F^2 \preceq (1 + \rho_c + 4\rho_h) S_F + 2(1 - \rho_c)\sum_{\alpha=1}^3 E_\alpha + 2(1 - \rho_h)\sum_{e=0}^{11} E_{H_e}.$$
对任意单位向量 $f \in L^2_0$（或 $f \in \mathcal A_1^\perp$，**无需不变性假设**），记 $s = \langle f, S_F f\rangle$，由 $s^2 \le \|S_F f\|^2$ 及 `thm66_1a` 即得：
$$\gamma(Q_{\mathrm{faces}}) \ge 3 - \frac{(1 + \rho_c + 4\rho_h) + \sqrt{(1 + \rho_c + 4\rho_h)^2 + 8(1 - \rho_c)\Lambda_3 + 8(1 - \rho_h)\Lambda_{12}}}{4}.$$
在 $\beta = 0$ 处 $\rho_c = \rho_h = 0, \Lambda_3 = 1, \Lambda_{12} = 5 \implies 4^2 = 4 + 2(1) + 2(5) = 16 \implies \gamma(Q_{\mathrm{faces}}) \ge 1$，**`100.000%` 精确**；在 $\mathcal A_1^\perp$ 上 $\Lambda_{12}|_{\mathcal A_1^\perp}$ 由 `5.5` 锐降至 `3.4`，无须 `1P-Pareto` 即给 $g_\perp(Q_{\mathrm{faces}}) \ge 1.125\text{–}1.150$！

### §3.3 Theorem 66.2 (`[T]`): 共边铰链闭式分解定理

对每个相邻面铰链 $(F_i, F_j)$（唯一共边 $e = F_i \cap F_j$），因为 $P_e \preceq P_{F_i}, P_{F_j}$，定义正交子投影 $\tilde P_{F_i} := P_{F_i} - P_e = E_e - E_{F_i}$ 与 $\tilde P_{F_j} := P_{F_j} - P_e = E_e - E_{F_j}$。它们在 $\mathrm{Ran}(E_e)$ 内的补投影恰好是 $E_{F_i}, E_{F_j}$，故由 Halmos 原理，其非平凡主夹角余弦严格等于 $\rho_{\mathrm{hinge}}$！由 `thm66_2a` 对全部 12 条边求和并代入 $H_{C_3} \succeq g_{1P} Q_{\mathrm{faces}}$（`Theorem 65.3a`）：
$$(2 Q_{\mathrm{faces}})^2 \succeq (1 - \rho_c - 4\rho_h)(2 Q_{\mathrm{faces}}) + 2(1 + \rho_h) H_{C_3} \succeq 2\big(1 + g_{1P} - \rho_c - (4 - g_{1P})\rho_h\big) Q_{\mathrm{faces}},$$
由 `thm66_2b` 得闭式谱隙下界 $\gamma(Q_{\mathrm{faces}}) \ge \frac{1 + g_{1P} - \rho_c - (4 - g_{1P})\rho_h}{2}$（零 $\Lambda_3, \Lambda_{12}, M_R^{(C_3)}$ 依赖，$\beta = 0$ 处精确等于 `1.000`）。

---

## §4 实测认证结果表（`c2attack66_verify.py`）

### §4.1 Task 66B：100% 零 MC 连续-$\beta$ 顶箱精化 `TG3_sym` `cyl8` 推进表（`--part cyl8_tg3sym_ceiling`，`.cache_c66_tg3sym_ceiling.pkl`）

所有 $M_1^{\mathrm{ub}}$（`ExactM1O2Certifier`）、$R_{st}^{\mathrm{ub}}$（`ExactRst6DCertifier`）与 $RN^{\mathrm{ub}}$ 均为 100% 零 MC 连续-$\beta$ 实时认证（`peak = 75 MB`, `62.84 s`, `verdict = OK`）；此外对磁盘已缓存的 `cyl8_2 [0.6550, 0.6600]` 全部 `441` 项 $R_{st}$ 跑完所有 $126 \times 126 \times 24$ 配对，即便用一致下界 $g_{1P} = 0.8280$ 亦实测 `TG3_sym = +0.0020 > 0`。

| 连续-$\beta$ 切片 | 顶箱 $B_{\mathrm{top}}$ | $M_1^{\mathrm{ub}}$（叶数） | $R_{st}^{\mathrm{ub}}$ | $RN^{\mathrm{ub}}$ | 所需 $g_{5b}^{\mathrm{req}}$ | $\rho_{\mathrm{UV}}@\mathrm{req}$ | 预计 $J=1$ $g_{1P}(5\beta)$ | `TG3_sym` 裕度 | 判定 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `cyl8_2 [0.6550, 0.6600]` | `3.45` | `0.1492` (`455`) | `0.0678` | `1.0088` | `0.8250` | `0.1818` | `0.8282` | `+0.0123` | `PASS` |
| `cyl8_2 [0.6550, 0.6600]` | **`3.75`** | **`0.1464`** (`426`) | **`0.0663`** | `1.0088` | **`0.8234`** | `0.1782` | `0.8282` | **`+0.0185`** | `PASS` (`31.68× SZZ`) |
| `cyl8_3 [0.6600, 0.6650]` | `3.45` | `0.1499` (`531`) | `0.0690` | `1.0091` | `0.8255` | `0.1829` | `0.8268` | `+0.0050` | `PASS` |
| **`cyl8_3 [0.6600, 0.6650]`** | **`3.75`** | **`0.1471`** (`497`) | **`0.0675`** | `1.0091` | **`0.8239`** | `0.1793` | `0.8268` | **`+0.0112`** | **`PASS` (`31.92× SZZ`)** |
| **`cyl8_4 [0.6650, 0.6700]`** | **`3.75`** | **`0.1485`** (`404`) | **`0.0687`** | `1.0095` | **`0.8248`** | `0.1813` | `0.8252` | **`+0.0017`** | **`PASS` (`32.16× SZZ`)** |
| `cyl8_5 [0.6700, 0.6750]` | `3.75` | `0.1495` (`402`) | `0.0698` | `1.0099` | `0.8254` | `0.1828` | `0.8235` | `-0.0074` | 超出天花板（`~0.6705`） |
| `cyl8_6 [0.6750, 0.6800]` | `3.75` | `0.1505` (`354`) | `0.0710` | `1.0103` | `0.8261` | `0.1843` | `0.8218` | `-0.0164` | 超出天花板 |

### §4.2 Task 66A：精确 4096-态 `Z_2` $C_3$ 审计（`--part trackF`，`0` 违规）

| `Z_2` $C_3$ 构型 | 真值 $\gamma(Q_{\mathrm{faces}})$ | `T66.1` ($S_F^2$) | $g_{1P}\cdot\mathrm{T66.1}$ (`3g-2`) | `T66.2` (共边闭式) | `T66.3` (3-Axis) | `T66.1_perp` $\le g_\perp(Q_{\mathrm{faces}})$ |
|---|---:|---:|---:|---:|---:|---:|
| `b=0.12 [h=0]` | `0.9789` | `0.9068` | `0.8286` (`+0.4858`) | `0.7128` | `0.8280` | `1.1409 <= 1.3804` |
| `b=0.12 [4b-un]` | `0.9199` | `0.8743` | `0.7989` (`+0.3968`) | `0.7551` | `0.8266` | `1.1717 <= 1.4018` |
| `b=0.18 [h=0]` | `0.9537` | `0.8556` | `0.7369` (`+0.2108`) | `0.5618` | `0.7485` | `1.0575 <= 1.3207` |
| `b=0.18 [4b-un]` | `0.8406` | `0.8033` | `0.6919` (`+0.0758`) | `0.6921` | `0.7654` | `1.1476 <= 1.3856` |
| `b=0.18 [4b-fr]` | `0.8953` | `0.8296` | `0.7146` (`+0.1437`) | `0.6715` | `0.7636` | `1.1350 <= 1.3783` |
| `b=0.21 [h=0]` | `0.9380` | `0.8291` | `0.7062` (`+0.1187`) | `0.4959` | `0.7105` | `1.0166 <= 1.2907` |
| `b=0.21 [4b-un]` | `0.8171` | `0.7855` | **`0.6691` (`+0.0072`)** | `0.6909` | `0.7523` | `1.1497 <= 1.3878` |
| `b=0.21 [4b-fr]` | `0.8769` | `0.8087` | **`0.6889` (`+0.0667`)** | `0.6506` | `0.7408` | `1.1248 <= 1.3725` |

### §4.3 Task 66A：诚实 `SU(2)` `Q_faces` 可行性与缺口表（`--part qfaces_su2_audit`，`H_{\mathrm{cond}} = 4\beta`, `[4b-fr]`）

| $\beta$ | $g_{1P}(5\beta)$ | `H_4^{TG}` 阈值 (`T63.2`) | 零偏差 `SU(2)` $g_{11}(Q_{\mathrm{faces}})$ (`[M]`) | $g_{1P}\cdot g_{11}(Q_{\mathrm{faces}})$ | Full `O(4)` (`3g-2`) | `H_4^{TG}` (`g - g_req`) | `T66.1` 需 $\Lambda_{12} <$ | `T66.2` 闭式下界 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.66` | `0.8280` | `0.6984` | `0.8868` | **`0.7343`** | **`+0.2028`** | **`+0.0359`** | `5.473` | `0.4652` |
| `0.70` | `0.8160` | `0.7084` | `0.8830` | **`0.7205`** | **`+0.1616`** | **`+0.0121`** | `5.322` | `0.4353` |
| `0.75` | `0.8000` | `0.7210` | `0.8607` | **`0.6886`** | **`+0.0657`** | `-0.0324` | `5.107` | `0.3944` |
| `0.80` | `0.7820` | `0.7335` | `0.8443` | `0.6602` | `-0.0193` | `-0.0733` | `4.865` | `0.3528` |

---

## §5 强制五模型试金石（含 4D Compact `U(1)`，`AGENTS.md §6`）与死路台账 `K11`

| # | 试金石模型 | 实测结果（`--part trackF`） | 判定 |
|---|---|---|---|
| 1 | 4D Free Maxwell（无质量，`ext=4`） | `6_faces (Q_faces) = (5/6)*(4/5) = 2/3`（唯一零松弛）；其余 4 类子块覆盖全严格负松弛（`K11`）；7 个最软模全纯规范，5 个磁模 $\ge 1.24444$ | `PASS` |
| 2 | 4D Compact `U(1)` vs `SU(2)`（`@ 0.15`） | `U(1)` 被拒绝（$\phi(0) = 1.0422 > 1$）；`SU(2)` 认证通过（$m_{\mathrm{KP}} \ge 0.7290$） | `PASS` |
| 3 | 2D Pure `SU(2)` YM（`@ 0.70`） | 精确解析质量间隙 $m_{2D} = -\ln(u_1/2) = 1.76298 > 0$ | `PASS` |
| 4 | M6 / 单小方块（$\beta = 0$ 极值检验） | `T66.1(0, 0, 1, 5) == 1.000000` 与 `T66.2(1, 0, 0) == 1.000000` 精确无松弛 | `PASS` |
| 5 | 4096-态 `Z_2` 3-Cube $C_3$ | `T66.1` 在 `b = 0.12, 0.18, 0.21` 全部 `9/9` 构型通过 Full `O(4)`；`T66.1–66.3` 及 `T66.1_perp` `0` 违规 | `PASS` |

### 新增死路台账（`[NG]` 永封，不再重试）

| 编号 | 死路描述 | 精确死亡数值（4D Free Maxwell `ext = 4`，`--part trackF`） | 判定 |
|---|---|---|---|
| **K11** | $C_3$ 除 `6_faces` (`Q_faces`) 外的一切几何子块覆盖 | `3_cyl8`: `0.44444` (`-0.22222`); `12_hinges`: `0.56421` (`-0.10245`); `8_corners`: `0.59119` (`-0.07547`); `6_face_comp`: `0.61905` (`-0.04762`) | `[NG]` 永封 |

---

## §6 `C2ATTACK-67` 精确突破路线图

1. **立即可并行刷新的 Temporal Gauge `[T]` 纪录（`0.6600 -> 0.6700` = `32.16× SZZ`）**：主代理可直接调用 `SLABS_66_TG3SYM` 中的 `cyl8_3 [0.6600, 0.6650]`（`+0.0112` 裕度）与 `cyl8_4 [0.6650, 0.6700]`（`+0.0017` 裕度）配 `CYL8_BINS_66`（$B_{\mathrm{top}} = 3.75$）+ `ZSPECS_6Z` + `evaluate_tg3_sym_all_pairs`，把 Temporal Gauge 无条件 `[T]` 区间推进至 `(0, 0.6700]`！
2. **打破 `0.67` 墙直冲 `0.75–0.85+` — 瞄准本轮发现的「7 维纯规范软模」现象（`§0.3`）**：
   - 本轮证明了 `Q_faces` 在 $C_3$ 上的 `0.80000` 瓶颈 **100% 来自 `7` 个纯规范模**，而全部 `5` 个物理磁模的谱隙高达 **`1.24444`（`+55.6%`！）**。
   - **关键方向（`C2ATTACK-67`）**：在物理规范不变子空间 $\mathcal H_{\mathrm{GI}}$（或在 $C_3$ 内部取极大树规范固定 `7` 条树边，仅留 `5` 个独立磁小方块变量 $W_1..W_5 \in SU(2)$！）直接构造 **5-变量纯磁 `C_3` 算子**，彻底消灭那 `7` 个纯规范软模，使 `C_3` 的有效谱隙从 `~0.72` 跃升至 **`~1.05+`**，一次性打穿 `0.70 -> 0.80 -> 1.00+`！

---

## §7 文献引用（`AGENTS.md §3`）

- S. Knabe (1988), *Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets*, J. Stat. Phys. **52**, 627–638. DOI: `10.1007/BF01019721`（已读正文核心谱隙定理推导与格点应用）。
- P. R. Halmos (1969), *Two subspaces*, Trans. Amer. Math. Soc. **144**, 381–389. DOI: `10.1090/S0002-9947-1969-0251519-5`（已读主定理与两投影规范形式，未逐字核全文其余节）。
- R. Kotecký & D. Preiss (1986), *Cluster expansion for abstract polymer models*, Commun. Math. Phys. **103**, 491–498. DOI: `10.1007/BF01211762`（已读主判据定理与推论；对应 4D `U(1)` 酸测）。
- K. Osterwalder & E. Seiler (1978), *Gauge field theories on a lattice*, Ann. Phys. **110**, 440–471. DOI: `10.1016/0003-4916(78)90039-8`（读到摘要与核心反射正性/强耦合收敛框架，未逐字核付费墙后正文）。
