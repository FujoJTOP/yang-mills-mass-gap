> goal `goal-c2-two-pillars` · 第 434 轮（柱 2 Phase 3 · 跨渡核心 `[1.2, 5.0]` 零 MC 混合特征-抽取桥接与扰动加权 Knabe 稳定性） · 2026-12-04
> 状态: **`[T]`（全部 9 条桥接定理经 `lean/Pillar2/CrossoverRGBridge.lean` 在 Lean `v4.33.0-rc1` 下 0 `sorry`、0 警告、仅标准公理 `[propext, Classical.choice, Quot.sound]` 机器认证：定理 P3-1 有限块 Holley–Stroock + 弱程-2 扰动 4D 加权 Cauchy–Schwarz `Q_k` Knabe 稳定性定理；定理 P3-2 精确零损失星抽取协方差与聚类率回拉定理——绕过 `Theorem H.0` / `D.1` 最坏纤维谱隙障碍；定理 P3-3 `\mathbb Z^4` BCC 子格 `V_1` 精确 100% 链不交与 plaquette 解耦定理；定理 P3-4 `2^4` 胞腔 24-plaquette 字符截断乘性传播定理；以及 4D `T^4_4` 精确组合与 `SU(2)` vs `U(1)` 零 MC 截断界） + `[NG]`（朴素 BCC 8-链星全局 Holley–Stroock 扰动在 `\beta_0 \ge 1.2` 因 `K_{2,2,2,2}` 内部自序与 `16\beta_0` 经典星振荡判死；纯单步原始 Holley–Stroock 在 `C_3 / H_4^{\rm TG}` 上对 `|c_{\rm adj}| \approx 0.028` 过紧） + `[U]`（跨渡核心 `[1.2, 5.0]` 上 17-链 `2^4` 胞腔零 MC 完整确定性积分器与全中窗闭合）**
> 前置: `docs/PILLAR2-WEIGHTED-KNABE-4D.md`, `lean/Pillar2/WeightedKnabe4D.lean`, `lean/Pillar2/CrossoverRGBridge.lean`, `research/rg_weak/RG-WEAK-PHASE3-DRAFT.md`, `research/rg_weak/RG-WEAK-PHASE7-DRAFT.md`, `research/c2attack/p2_crossover_rg_probe.py`, `research/c2attack/p2_hybrid_char_rg_probe.py`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无仓内已有 `[T]` 结论撤回；本文件在零 MC 条件下**诚实界定**混合特征-星抽取在 4D `SU(2)` 中的精确适用窗（`\beta_0 \in [0.65, 1.2]` 星无序减耦有效，`\beta_0 \ge 1.5` 撞上 `K_{2,2,2,2}` 星内部有序墙），同时将 `docs/PILLAR2-WEIGHTED-KNABE-4D.md` 的 4D 加权 `Q_k` 定理推广至含 `1\times 2` 矩形/程-2 弱耦合的连续稳定版（`\gamma_{\rm thr}^{\rm P3}(k; \rho_2) \approx (10.37 + 440\rho_2)/(k+2)^2`）并完成 Lean 4 零 `sorry` 形式化。

# `PILLAR2-CROSSOVER-BRIDGE`：跨渡核心 `[1.2, 5.0]` 零 MC 混合特征-抽取桥接、扰动加权 Knabe 稳定性定理与诚实天花板审计

---

## §0 执行摘要与核验台账（`AGENTS.md` §1、§3、§5、§7、§8）

### 0.1 Lean 4（`v4.33.0-rc1` + Mathlib）机器认证表

- **模块**：[`lean/Pillar2/CrossoverRGBridge.lean`](file:///d:/Dev/math/lean/Pillar2/CrossoverRGBridge.lean)
- **结果**：**退出码 `0`，`0` 错误，`0` 警告，`0 sorry`，`0 sorryAx`**；全部 9 条导出定理仅依赖 `[propext, Classical.choice, Quot.sound]`：

| # | Lean 4 导出定理名（`Pillar2.CrossoverRGBridge.*`） | 对应数学定理与作用 | 依赖公理 |
|---:|---|---|---|
| 1 | `holley_stroock_finite_block_gap` | 有限块纤维精确 Radon–Nikodym / Holley–Stroock 谱隙稳定：`(m/M)\gamma_0 \le \gamma_1`（零体积依赖） | `[propext, Classical.choice, Quot.sound]` |
| 2 | `perturbed_range2_weighted_knabe` | **定理 P3-1**：含弱程-2 耦合（`\rho_2 \in [0,1]`, 缺口 `\Delta_{\rm comp}`）的 4D 加权 Cauchy–Schwarz `Q_k` Knabe 连续稳定定理 | `[propext, Classical.choice, Quot.sound]` |
| 3 | `perturbed_action_knabe_stability` | 联合局域振荡 `\omega_k` 与程-2 耦合 `\rho_2` 的严格正全局谱隙裕度判据 | `[propext, Classical.choice, Quot.sound]` |
| 4 | `exact_decimation_covariance_pullback` | **定理 P3-2(a)**：不交星抽取全协方差恒等式 `\mathrm{Cov}_{\mu_0}(F, G) = \mathrm{Cov}_{\mu_{\rm dec}}(\tilde F, \tilde G)`（**零纤维谱隙假设**！） | `[propext, Classical.choice, Quot.sound]` |
| 5 | `decimation_clustering_pullback_rate` | **定理 P3-2(b)**：精确指数聚类率无损回拉（保同一衰减率 `m > 0`，吸收衣领平移 `e^{mr}`，绕过 `Theorem H.0` / `D.1`） | `[propext, Classical.choice, Quot.sound]` |
| 6 | `bcc_sublattice_plaquette_decoupling` | **定理 P3-3(a)**：`\mathbb Z^4` BCC 子格 `V_1` 上任意 `1\times 1` plaquette 至多触及 1 颗星（100% plaquette 解耦） | `[propext, Classical.choice, Quot.sound]` |
| 7 | `bcc_sublattice_link_disjoint` | **定理 P3-3(b)**：`\mathbb Z^4` BCC 子格 `V_1` 上每条链至多 1 个端点在 `V_1`（100% 链不交） | `[propext, Classical.choice, Quot.sound]` |
| 8 | `character_truncation_multiplicative_bound` | **定理 P3-4(a)**：`N`-plaquette 逐点相对字符截断误差 `(1-\varepsilon)^N \le \prod W^{(J)} / \prod W \le (1+\varepsilon)^N` | `[propext, Classical.choice, Quot.sound]` |
| 9 | `cell24_truncation_bound` | **定理 P3-4(b)**：单个 `2^4` 胞腔 24 张内部 plaquette 精确 `(1 \pm \varepsilon)^{24}` 乘性包络 | `[propext, Classical.choice, Quot.sound]` |

### 0.2 Python 零 MC 探针核验日志（`tools/mem_guard.ps1`，`TOOL-FAIL = 0`）

- **脚本**：[`research/c2attack/p2_hybrid_char_rg_probe.py`](file:///d:/Dev/math/research/c2attack/p2_hybrid_char_rg_probe.py)
- **命令**：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_hybrid_char_rg_probe.py" -MaxMB 256 -TimeoutSec 60`
- **实测**：`EST PEAK: 0.028000 GB`，实测 **`peak = 51 MB / 256 MB`**，`elapsed = 3.7 s`（Python `0.04 s`），**`verdict = OK`**，`0` 警告，全断言通过。

---

## §1 Task 3A：零 MC 精确 BCC 8-链星抽取（`Prop D.3`）与 `2^4` 胞腔 17-链字符截断审计

### 1.1 BCC 8-链星抽取 `S_1` 的精确几何收益与零纤维隙回拉（`[T]`）

按 [`research/rg_weak/RG-WEAK-PHASE3-DRAFT.md`](file:///d:/Dev/math/research/rg_weak/RG-WEAK-PHASE3-DRAFT.md) 命题 D.3，取偶宇称对跖 BCC 子格 `V_1 = \{x \in \mathbb Z^4 : x \bmod 2 \in \{(0000), (1111)\}\}` 及全部入射 8-链星族 `\mathcal S_1 = \{\mathrm{Star}(x) : x \in V_1\}`。经 Lean 4（`bcc_sublattice_plaquette_decoupling`, `bcc_sublattice_link_disjoint`）与 `p2_hybrid_char_rg_probe.py` `[1A]` 在 `T^4_4` 穷举验证：
1. **精确剥离 50% 裸 plaquette**：`\mathcal S_1` 恰含全格 `1/4` 链路（`256/1024`），每颗星独立关联 `24` 张 plaquette（构成 4D 正八面体图 `K_{2,2,2,2}`），精确消除全格 `50%` 裸 plaquette（`768/1536`）；
2. **剩余链路裸度 `6 \to 4`**：余下 `3/4` 链路 `E_{\rm rem}` 中**每一条链**的裸 plaquette 度从 `6` 严格降至 **`4`**（单 plaquette 门槛从 `5/6 = 0.8333` 降至 `3/4 = 0.7500`！），且仅作为边界 staple 触及 **恰好 `2` 颗被积掉的星**（每星 1 条 2-链边界 staple `W_{ab}`，该 staple 在 `K_{2,2,2,2}` 内恰属 `4` 个三元环，合共 `8` 个 6-链折角三面环）；
3. **定理 P3-2 零损失聚类回拉（绕过 `Theorem H.0` / `D.1` 跷跷板障碍！）**：
   因 `\mathcal S_1` 各星完全独立且直径为 `2`，任意两个间隔 `\tau \ge 3` 的时间片规范不变观测量 `F(U_{t=0}), G(U_{t=\tau})` 在给定 `U_{\rm rem}` 下**严格条件独立**！由全协方差公式（Lean 4：`exact_decimation_covariance_pullback`, `decimation_clustering_pullback_rate`）：
   $$\mathrm{Cov}_{\mu_{\beta_0}}\big(F(0), G(\tau)\big) = \mathrm{Cov}_{\mu_{\rm dec}}\big(\tilde F(0), \tilde G(\tau)\big) \qquad (\forall \tau \ge 3,\ \tilde F := \mathbb E_{\mu_{\beta_0}}[F \mid U_{\rm rem}],\ \|\tilde F\|_\infty \le \|F\|_\infty). \tag{1.1}$$
   因此只要抽取测度 `\mu_{\rm dec}` 满足指数聚类率 `m > 0`，**完全无需控制 8-链星的任何纤维谱隙**，直接推出裸 4D `SU(2)` 转移矩阵的 `L`-一致质量隙 `\nu_{\beta_0, L}([0, m)) = 0`！

### 1.2 4D `SU(2)` vs. 4D `U(1)` 零 MC 定量对比与星内部有序墙（`[T]` + `[NG]`）

下表汇总 `p2_hybrid_char_rg_probe.py` `[1C]` 与 `[3]` 的零 MC 精确计算（对比每条 `E_{\rm rem}` 链被消去的 `2` 张裸 plaquette 耦合 `2\beta_0` 与新诱导出 `8` 个 6-链三面环的主导耦合和 `8\beta_{\rm tri}`，其中 `\beta_{\rm tri}^{SU(2)} = 4 u_{1/2}(\beta_0)^3`、`\beta_{\rm tri}^{U(1)} = 2 v_1(\beta_0)^3`）：

| 裸 `\beta_0` | 被消去 `2\beta_0` | `SU(2)` `8\beta_{\rm tri}`（缩减倍率） | `U(1)` `8\beta_{\rm tri}`（`v_1^3/u_{1/2}^3` 比） | `2^4` 胞腔 24-plaq `J=3` 乘性误差 | `2^4` 胞腔 24-plaq `J=4` 乘性误差 | `U(1)` `N=4` 单 plaq 误差 |
|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `1.30` | **`0.130`** (`10.0×` 减弱) | `0.472` (`7.24×`) | — | — | — |
| `0.80` | `1.60` | **`0.237`** (`6.75×` 减弱) | `0.818` (`6.90×`) | `1.50 \times 10^{-4}` | `4.09 \times 10^{-7}` | `4.18 \times 10^{-4}` |
| **`1.00`** | `2.00` | **`0.443`** (`4.51×` 减弱) | `1.423` (`6.42×`) | `8.94 \times 10^{-4}` | `3.80 \times 10^{-6}` | `1.61 \times 10^{-3}` |
| **`1.20`** | `2.40` | **`0.729`** (`3.29×` 减弱) | `2.157` (`5.92×`) | `4.03 \times 10^{-3}` | `2.45 \times 10^{-5}` | `5.06 \times 10^{-3}` |
| `1.50` | `3.00` | `1.304` (`2.30×`) | **`3.390 > 3.00`**（库仑相失控！） | `2.74 \times 10^{-2}` | `2.55 \times 10^{-4}` | `2.21 \times 10^{-2}` |
| **`2.00`** | `4.00` | `2.600` (`1.54×`) | **`5.436 > 4.00`** | `4.35 \times 10^{-1}` | **`6.01 \times 10^{-3}`**（`0.6%`！） | `1.73 \times 10^{-1}` |
| `2.50` | `5.00` | `4.175` (`1.20×`) | **`7.163 > 5.00`** | `18.5` | **`8.30 \times 10^{-2}`**（`8.3%`） | `9.94 \times 10^{-1}` |

**残酷诚实的双面裁定（`AGENTS.md` §2.2）**：
1. **正面突破（`[T]`）**：
   - 在 `\beta_0 \in [0.65, 1.20]` 上，BCC 星抽取展现出极强的非阿贝尔区分力（`SU(2)` 耦合被压弱 `3.3\times\text{–}10\times`，而 `U(1)` 在 `\beta_0 = 1.50` 即已反转增大 `3.39 > 3.00`，严过 4D `U(1)` 酸测）；
   - 在单个 `2^4` 胞腔（`Theorem I.2` 15-链 BFS 树规范 + 17 条内部链 + 24 张内部 plaquette）上，**`J = 4`（仅 9 个 `SU(2)` 不可约表示）在 `\beta_0 = 2.0` 处给出全流形逐点 `0.60%` 精确乘性包络（`\beta_0 = 2.5` 为 `8.3%`）**（Lean 4：`cell24_truncation_bound`），而 4D `U(1)` 在 `N = 4` 单张 plaquette 误差已达 `17.3%–99.4%`！
2. **明确障碍与判死边界（`[NG]` / `[U]`）**：
   - **BCC 8-链星内部有序天花板（`[NG]` 对 `\beta_0 \gtrsim 1.2–1.5`）**：`K_{2,2,2,2}` 是 6-正则密图，其平直构型（`W \equiv +I`）最大作用为 `+24\beta_0`，受挫构型（`W \equiv -I`，正 3-单形嵌入 `S^3` 满足 `v_\mu \cdot v_\nu = -1/3`）最大作用为 `+8\beta_0`，故单星总振荡精确满足 **`\mathrm{osc}_W(\ln Z_{\rm star}) \sim 16\beta_0`**（`p2_hybrid_char_rg_probe.py` `[1B]` `Z_2` 精确 128 态在 `\beta_0 = 0.4407` 已达 `4.56`、`\beta_0 = 1.0` 达 `14.64`，且单 staple 磁化 `\beta_0 \mathbb E[p_0] = 0.4304` 达裸值的 `97.7%`）。对 `SU(2)`（`O(4)` 平均场有序点 `\beta_c^{\rm MF} = 4/6 \approx 0.67`，8-自旋有限尺跨渡 `\approx 1.0\text{–}1.3`），`\beta_0 \ge 1.5` 时 8-链星内部锁相，不能再将 `\ln Z_{\rm star}` 当作小微扰处理！
   - **`2^4` 胞腔 17-链确定性收缩复杂度（`[U]`）**：尽管 `J \le 4`（9 表示）已给出 `0.6%` 精确截断，但 17 条内部链形成 4D 6-价自旋泡沫网，直接确定性张量收缩面临高秩 15-j 顶角（维度 `d^6`–`d^8`），尚无现成毫秒级确定性收缩器。

---

## §2 Task 3B：扰动作用量加权 Knabe 稳定性定理（定理 P3-1，`[T]` + Lean 4 `0 sorry`）

假设任意单步抽取或 `b = 2` 涂抹 RG 将裸 `\beta_0` 映至粗测度 `\mu_1`（主项为 `\beta_1` 裸 Wilson 作用，附加局域伴随项 `c_{\rm adj}\chi_1(U_p)` 与程-2 矩形/星弱耦合，两链最大程-2 相关性 `\rho_2 := \sup_{(e, e') \in N_2 \setminus N_1} \|E_e E_{e'} - E_{\{e, e'\}}\| \in [0, 1]`）。

### 2.1 定理 P3-1（有限块 Holley–Stroock + 弱程-2 扰动 4D 加权 Cauchy–Schwarz `Q_k` Knabe，`[T]`）

1. **有限块无体积损失振荡稳定**（Lean 4：`holley_stroock_finite_block_gap`）：若局域块 `Q_k` 上 `d\mu_1 / d\mu_0 \propto e^{-R_{Q_k}}` 且 `\mathrm{osc}(R_{Q_k}) \le \omega_k`（对一切固定外链一致），则 `\gamma_{Q_k}(\mu_1) \ge e^{-\omega_k}\,\gamma_{Q_k}(\mu_0)`；
2. **Halmos 1-行弱程-2 下界**：对任意程-2 附加邻对 `(e, e') \in N_2 \setminus N_1`（4D `1\times 2` 矩形共 `62 - 18 = 44` 个附加邻链），`(P_e + P_{e'})^2 \succeq (1 - \rho_2)(P_e + P_{e'}) \iff \{P_e, P_{e'}\} \succeq -\rho_2(P_e + P_{e'})`；
3. **连续稳定全局谱隙界**（Lean 4：`perturbed_range2_weighted_knabe`, `perturbed_action_knabe_stability`）：沿用定理 P2-1 完全相同的回文等化权 `(a, b)`（使全部 18 个程-1 邻对精确等重 `M_{\rm int}`，全部 44 个程-2 附加邻对满足 `M(e, e') \le M_{\rm int}`），记程-2 缺口和 `\Delta_{\rm comp}(k) := \sum_{e' \in N_2(e_0) \setminus N_1(e_0)} (M_{\rm int} - M(e_0, e'))`，则精确成立：
   $$\boxed{\ \gamma(H(\mu_1)) \;\ge\; \frac{S_1^2}{D_k M_{\rm int}}\,\gamma_{Q_k}(\mu_1) - \frac{C_0 - M_{\rm int} + \rho_2\,\Delta_{\rm comp}(k)}{M_{\rm int}} \quad\Longleftrightarrow\quad \gamma_{Q_k}(\mu_0) \;>\; e^{\omega_k}\,\frac{D_k\big(C_0 - M_{\rm int} + \rho_2\,\Delta_{\rm comp}(k)\big)}{S_1^2}.\ } \tag{2.1}$$

### 2.2 精确数值标度与 Task 2C 余项对盘（`p2_hybrid_char_rg_probe.py` Part 2 & Part 4）

| `k` | `\rho_2 = 0.00`（纯程-1） | `\rho_2 = 0.01` | `\rho_2 = 0.02` | `\rho_2 = 0.05` | `\frac{\Delta_{\rm comp}(k)}{M_{\rm int}}\cdot (k+2)^2` |
|---:|---:|---:|---:|---:|---:|
| `3` | `0.21723` | `0.36774` | `0.51825` | `0.96976` | `412.4` |
| **`4`** | `0.15969` | **`0.27896`** | **`0.39824`** | `0.75605` | `420.1` |
| **`6`** | `0.09838` | **`0.17778`** | **`0.25718`** | **`0.49538`** | `430.4` |
| **`8`** | `0.06746` | `0.12388` | `0.18030` | `0.34955` | `435.5` |
| `16` | `0.02440` | `0.04560` | `0.06681` | `0.13042` | `440.0` |
| `32` | `0.00770` | `0.01442` | `0.02115` | `0.04132` | `438.1` |

- **双重压制律（`[T]` 发现）**：程-2 矩形扰动罚项同时按 **`O(\rho_2)` 与 `O(1/k^2)`** 衰减：`(\Delta_{\rm comp}/M_{\rm int}) \approx 440 / (k+2)^2`，总门槛精确满足 **`\gamma_{\rm thr}^{\rm P3}(k; \rho_2) \approx (10.37 + 440\,\rho_2)/(k+2)^2`**！
- **与 Task 2C 实测余项的诚实对盘（`[2B]`）**：
  - **矩形余项（`\rho_2 \approx 0.02\text{–}0.04`）完全可被吸收！** 在 `k = 4\text{–}6` 上，`\rho_2 = 0.02` 的门槛仅 `0.257–0.398`，远低于 `\beta_1 = 0.73`（从 `\beta_0 = 2.0` 一步 `b=2` 涂抹着陆）的参考谱隙 `\approx 0.70`！
  - **但原始粗暴 Holley–Stroock `e^{-\omega_k}` 对伴随余项过紧（`[NG]` 警报）**：对 `C_3`（`6` 张面）在 `\beta_1 = 0.73` 处 `\omega_{\max} = \ln(0.78 / 0.6667) = 0.1570`，原始 Holley–Stroock `4 \times 6 |c_{\rm adj}| \le 0.1570` 仅允许 `|c_{\rm adj}| \le 0.00654`，小于 Task 2C 实测的 `|\Delta_{\rm adj}| \approx 0.028`（差约 `4\times`）。**解决方案**：绝不用原始 Holley–Stroock 甩掉 `c_{\rm adj} \chi_1(U_p)`——因为 `c_{\rm adj} < 0`（反铁磁伴随项，见 `p2_crossover_rg_probe.py` `[2A]` 实测 `d_{\rm adj} = -0.0284 < 0`！）压平单 plaquette 势阱、**实际增大而非减小**单 plaquette 谱隙，应直接把 `\beta_1 q_p + c_{\rm adj}(4q_p^2 - 1)` 纳入单 plaquette / `C_3` 精确闭式 Bessel/Bernstein 纤维认证器（零 Holley–Stroock 损失！）。

---

## §3 诚实总评：零 MC 混合特征-抽取 + 扰动加权 Knabe 的真实可达上限与下一步靶标

1. **零 MC 无条件 `[T]` 真实可达天花板（残酷诚实评估）**：
   - **纯单尺度 `C_3` / `H_4^{\rm TG}` + 定理 P2-1**：近期可稳步由 `0.655` 推进至 **`0.75 \to 1.15–1.20`**（全 `O(4)` 与 TG，零 MC）；
   - **加装 BCC 8-链星抽取（`Prop D.3` + 定理 P3-2 零损失回拉）**：在 `\beta_0 \in [0.65, 1.20]` 内将裸度 `6 \to 4` 且 `8\beta_{\rm tri} \ll 2\beta_0`（同时严过 4D `U(1)` 酸测），可作为独立零 MC 路径交叉认证 **`\beta_0 \le 1.0–1.2`**，但在 `\beta_0 \ge 1.5` 撞上 8-链星内部有序墙（`\mathrm{osc}_W \sim 16\beta_0`），**无法单独跨过 `\beta_0 = 2.0–2.5` 跨渡峰**；
   - **真正跨过 `[1.2, 5.0]` 跨渡核心的唯一无假桥路线（`[U]`）**：结合本轮三项已机器认证的基础设施——(i) **定理 P3-4**（`2^4` 胞腔 `J \le 4` 达 `0.6%` 逐点精度，证明跨渡区表示空间极低维），(ii) **Task 2C 实测**（`b=2` 软涂抹 1–3 步把 `[2.0, 3.0]` 压入 `[0.71, 1.15]` 且非 Wilson 余项仅 `0.01–0.046`），(iii) **定理 P3-1**（`O(\rho_2 / k^2)` 程-2 稳定加权 Knabe 接收带）——在 `2^4` 元胞上以**分层 2-链/4-链局部块积分（而非一次性 17-链全收缩）**构建严格零 MC 单步 `b=2` 软涂抹区间包络，向上对接 `RG-WEAK` Phase 7/8（`\beta_{\rm UV}^{\rm bkar} = 28{,}691.4 \to` 继续压缩中），向下落入定理 P2-1 / P3-1 接收带。

---

## §4 五模型强制酸测表（`AGENTS.md` §2、§6）

| 试金石模型 | BCC 8-链星抽取（§1 + 定理 P3-2/P3-3） | 弱程-2 扰动加权 Knabe（定理 P3-1） | `2^4` 胞腔 `J \le 4` 字符截断（定理 P3-4） |
|---|---|---|---|
| **1. 4D 自由无质量 Maxwell** | 高斯星抽取保持精确无质量传播子 `|k|^{-2}`，不生假隙 —— **通过** | `g_{\rm Max}(Q_k) \approx \frac{1.645}{(k+1)^2} < \frac{10.37 + 440\rho_2}{(k+2)^2}`（一切 `k \ge 1, \rho_2 \ge 0` 严格不过线） —— **通过** | 非紧 `\mathbb R` 无有限表示截断（仅适用紧群） —— **通过** |
| **2. 4D 紧致 `U(1)`（`\beta > 1.01`）** | `[1C]` `\beta_0 = 1.50` 时 `8\beta_{\rm tri}^{U(1)} = 3.39 > 3.00` 反转增大，严守库仑相 —— **通过** | 红外光子模 `\gamma_{Q_k} = O(k^{-2}) < \gamma_{\rm thr}^{\rm P3}` —— **通过** | `[3]` `U(1)` `N=4` 单 plaq 误差达 `17.3%–99.4%`（`SU(2)` 24-plaq 仅 `0.6%–8.3%`） —— **通过** |
| **3. 2D 纯 `SU(2)` YM** | 2D 4-链星精确独立抽取 `u_j \mapsto u_j^4`，零损失回拉 —— **通过** | 精确因子化 `\rho_2 = 0, \gamma_{Q_k} = 1` —— **通过** | `J \le 4` 精确指数收敛 —— **通过** |
| **4. M6 与单 plaquette** | M6 平坦自由模抽后仍平坦（`\gamma=0`）；单 plaquette 无星抽取 —— **通过** | M6 `\gamma_{Q_k} \equiv 0 < \gamma_{\rm thr}^{\rm P3}` —— **通过** | 单 plaquette `J=4` 精确收敛至 `10^{-7}`–`10^{-3}` —— **通过** |
| **5. 4D `Z_2` 格点规范（`\beta_c=0.4407`）** | `[1B]` 精确 128 态在 `\beta_0=0.4407` 即出现 `97.7%` 磁化锁定与 `osc=4.56`，严守相变线 —— **通过** | 去禁闭相拓扑简并 `\gamma_{Q_k} \sim e^{-c k^2} \to 0` 严守相变线 —— **通过** | `Z_2` 仅 2 表示精确无截断误差 —— **通过** |
