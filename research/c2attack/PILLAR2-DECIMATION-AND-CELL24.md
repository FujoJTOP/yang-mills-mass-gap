> goal `goal-c2-two-pillars` · 第 435 轮（Phase 4） · 2026-12-04
> 状态: `[T]`（5 条新 Lean 4 机检定理 + 精确图论/树宽/`Z_2` 恒等式） / `[NG]`（粗 1-link Dobrushin BCC 1P 认证器上限 `0.24`；稠密非阿贝尔 `{0,1}^4` 17-link / 24P 6j 收缩 `tw=15`, `10^{13}–10^{15}`） / `[E]`（物理 leading-order BCC 1P 上限 `~0.80–0.82` 与稀疏 77-曲面贡献） / `[U]`（跨区核心 `[1.2, ~20]` 无条件闭合仍未完成） · 前置: `docs/INDEX-CANONICAL.md`, `docs/PILLAR2-WEIGHTED-KNABE-4D.md`, `research/c2attack/PILLAR2-CROSSOVER-BRIDGE.md`, `research/rg_weak/RG-WEAK-PHASE7-DRAFT.md`
> 否定/判死边界声明（本轮新增）：
> 1. 判死 `[NG]` **裸单链 4-cycle Knabe 于 `K_{2,2,2,2}`**：对边非相互作用对 `(+\mu, -\mu)` 具有反号重数 `3 > 1`（已被精确 4-Pair Knabe `k2222_four_pair_knabe_lb` `[T]` 修复）。
> 2. 判死 `[NG]` **粗 1-link Dobrushin 界下的零-MC BCC 1P 抽稀认证器**：`\Sigma_{\rm rig}` 在 `\beta_0 = 0.25` 即已达 `0.3430 > 1/3` 并在 `\beta_0 = 2/3` 处发散，严格弱于裸 1P（`0.635–0.655`）；即便换用精确零-MC 星关联器，BCC 1P 抽稀的**真实物理天花板也仅为 `\beta_0 \approx 0.80–0.82`**（`\Sigma_{\rm phys} < 1/3` 交叉点 `\approx 0.817`），**无法直达 `1.20`**。
> 3. 判死 `[NG]` **在 `\beta_0 = 1.5–2.0` 对整块 `{0,1}^4` 17-link / 24-plaquette 做无稀疏化的稠密确定性收缩**：原图 17-link 树宽 `tw \le 7`（8 个 `SU(2)` 链 = 24 维连续积分），非阿贝尔 16-顶点 Wigner 6j 自旋泡沫因子图树宽 `tw \le 15`（`J = 3` 需 `3.32 \times 10^{13}` 态、`J = 4` 需 `1.85 \times 10^{15}` 态）。

# Pillar 2 Phase 4（第 435 轮）：零-MC BCC 8-链星抽稀认证器与 `{0,1}^4` 单胞因子化收缩的精确边界审计

---

## §0 核心结论（三行诚实定性）

1. **Task 4A（BCC 8-链星 `K_{2,2,2,2}` 抽稀）**：在 `K_{2,2,2,2}` 上发现并由 Lean 4 机检了**精确 4-Pair Knabe 恒等式** `∑_{μ<ν} ‖(Q_μ+Q_ν)ψ‖² = ‖H_pair ψ‖² + 2⟨ψ, H_pair ψ⟩ ⇒ γ(H_star) ≥ γ(H_pair) ≥ 3γ_{2-pair} - 2`（`[T]`, `k2222_four_pair_knabe_lb`）与**抽稀 1P Knabe 精确阈值** `4γ_{1P}^{dec} - 3 - Σ_star > 0`（优于裸 1P `5/6` 当且仅当 `Σ_star < 1/3`，`[T]`, `bcc_beats_bare_1p_iff`）。诚实定量判定：粗 Dobrushin 界在 `\beta_0 = 0.25` 即爆（`0.3430 > 1/3`，`[NG]`）；即便使用精确零-MC 星关联器，每条剩余链仍通过两颗星耦合到 `2 × 47 = 94` 条链，使 BCC 1P 的真实物理天花板落在 **`\beta_0 \approx 0.80–0.82`**（对比 4D `U(1)` 在 `\beta_0 \gtrsim 0.41` 即全线失败），因此 `\beta_0 \ge 0.85` 区间应由 `C_3 / H_4^{TG} / Q_k` 加权 Knabe 主导，而非单纯 BCC 1P 抽稀。
2. **Task 4B（`{0,1}^4` 17-链三角脱壳与确定性收缩）**：验证了 `Theorem I.2` 的精确 17-链脱壳 + 7 Bianchi 面拓扑，并发现 `{0,1}^4` 的每条链恰触 `3` 个内部 plaquette、每个顶点恰触 `6` 个 plaquette（正四面体 `K_4`），从而其精确 24-plaquette `SU(2)` 配分函数是一个**无重数 16-顶点 Wigner 6j 自旋泡沫网络**（`[T]`，`Z_2` 对偶 128 态与原图 `2^{17} = 131,072` 态交叉校验相对误差 `2.36 \times 10^{-15}`）。诚实定量判定：**无稀疏化稠密收缩撞上精确树宽墙 `[NG]`**——原图 17-link `tw \le 7`（24 维连续积分），非阿贝尔 24P 6j 图 `tw \le 15`（`J = 3` 达 `3.32 \times 10^{13}`、`J = 4` 达 `1.85 \times 10^{15}`），尽管阿贝尔对偶 7-cube 仅 `tw = 5`（`5.31 \times 10^5` 完全可算）。但同时发现 `{0,1}^4` 的低面积闭合曲面谱仅含 **`1 + 8 + 24 + 44 = 77`** 个面积 `≤ 12` 的拓扑面（`\beta_0 = 1.5` 时单立方体 `Z_{C_3}/c_0^6 = 1.006648`、双立方体面积-10 项仅 `2.24 \times 10^{-3}`），指明了**稀疏低面积曲面截断 + 尾部 Peierls 界**与**局域 `C_3` / `RG-WEAK` 分步收缩**这两条绕开 `tw = 15` 墙的可行路线。
3. **Lean 4 机检进展**：在 [CrossoverRGBridge.lean](file:///d:/Dev/math/lean/Pillar2/CrossoverRGBridge.lean) 末尾追加 **5 条新 `0 sorry` 定理**（该文件总计 **14 条**；与 [WeightedKnabe4D.lean](file:///d:/Dev/math/lean/Pillar2/WeightedKnabe4D.lean) 15 条合计 **29 条 Pillar-2 `0 sorry` 定理**），`leanprover/lean4:v4.33.0-rc1` 退出码 `0`、`0` 错误、`0` 警告、公理仅含 `[propext, Classical.choice, Quot.sound]`。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Task 4A 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_bcc_decimation_cert.py" -MaxMB 256 -TimeoutSec 60` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.024000 GB`, `peak=70 MB / 256 MB`, `elapsed=2.8 s` (Py `0.16 s`), `verdict=OK`, exit `0` | 所有 `assert` 通过（含 `256`-态 `Z_2` 恒等式误差 `≤ 7.1e-15`） |
| Task 4B 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_cell24_factorized_probe.py" -MaxMB 256 -TimeoutSec 60` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.024000 GB`, `peak=60 MB / 256 MB`, `elapsed=3.4 s` (Py `0.07 s`), `verdict=OK`, exit `0` | 所有 `assert` 通过（含 `Z_2` 原/对偶 `rel_diff=2.36e-15`） |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\CrossoverRGBridge.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 14 条定理仅依赖 `[propext, Classical.choice, Quot.sound]`（`hypercube4_euler_bianchi_count` 仅 `[propext]`） |

---

## §2 Task 4A：零-MC BCC 8-链星（`K_{2,2,2,2}`）抽稀间隙认证器

### §2.1 关键修正与新定理：裸 4-cycle Knabe 在 `K_{2,2,2,2}` 失败 `[NG]`，精确 4-Pair Knabe 成立 `[T]`

在 BCC 子格 `V_1` 的单颗 8-链星中，8 条链 `U_{±μ}`（`μ ∈ {0,1,2,3}`）通过 24 个共享中心顶点的 plaquette 成对耦合，交互图恰为完全 4 部图 **`K_{2,2,2,2}`**（`6`-正则，24 条边，4 组不直接相互作用的对边对 `(+\mu, -\mu)`）。

1. **为什么裸单链 4-cycle Knabe 失败 `[NG]`**（见 [p2_bcc_decimation_cert.py](file:///d:/Dev/math/research/c2attack/p2_bcc_decimation_cert.py#L26-L40)）：
   对 6 个坐标平面四元环 `K_{2,2}^{(μ,ν)} = \{U_{±μ}, U_{±ν}\}` 求平方和 `\sum_{μ<ν} H_{K_{2,2}^{(μ,ν)}}^2` 时：
   - 8 个对角投影 `P_a` 出现 `3` 次；
   - 24 个相互作用对 `(a ⊥ b)` 出现 `1` 次；
   - **但 4 个非相互作用对边对 `(+\mu, -\mu)` 出现 `3` 次 > `1` 次**！因为 `[P_{+\mu}, P_{-\mu}] = 0 ⇒ 2 P_{+\mu} P_{-\mu} \succeq 0`，多余的 `+4 P_{+\mu} P_{-\mu}` 落在上界方向的**反号侧**，无法直接得到 `H_{\rm star}^2` 下界！
2. **精确修复：4-Pair 投影哈密顿量 `H_{\rm pair}`（`Theorem P4-1`, `[T]`）**（机检于 [CrossoverRGBridge.lean](file:///d:/Dev/math/lean/Pillar2/CrossoverRGBridge.lean#L425-L466)）：
   定义 4 个对边联合投影 `Q_μ := I - E_{+μ} E_{-μ} = P_{+μ} + P_{-μ} - P_{+μ} P_{-μ}`（`μ = 0,1,2,3`）与 `H_{\rm pair} := \sum_{μ=0}^3 Q_μ`。由于 `H_{\rm star} \succeq H_{\rm pair} \succeq \frac{1}{2} H_{\rm star}` 且 `\{Q_0, Q_1, Q_2, Q_3\}` 构成完全图 `K_4`（**零非相互作用对**），由实内积空间恒等式 `k2222_four_pair_norm_identity`：
   $$\sum_{0 \le \mu < \nu \le 3} \|(Q_\mu + Q_\nu)\psi\|^2 \;\equiv\; \|H_{\rm pair}\psi\|^2 + 2\langle \psi, H_{\rm pair}\psi\rangle,$$
   立得精确星内部谱隙下界（`k2222_four_pair_knabe_lb`, `[T]`）：
   $$\gamma(H_{\rm star}) \;\ge\; \gamma(H_{\rm pair}) \;\ge\; 3\,\gamma_{2\text{-pair}}(\beta_0;\, 4\beta_0) - 2.$$
   在精确 256 态 `Z_2` `K_{2,2,2,2}` 模型上的全谱校验（[p2_bcc_decimation_cert.py](file:///d:/Dev/math/research/c2attack/p2_bcc_decimation_cert.py#L51-L92)，`[T]` 数值精确到 `10^{-14}`）：

| `Z_2` `\beta_0` | 精确 `\gamma(H_{\rm star})` | 精确 `\gamma(H_{\rm pair})` | 精确 `\gamma_{2\text{-pair}}` | `3\gamma_{2\text{-pair}} - 2` | 恒等式误差 `id_err` |
|---:|---:|---:|---:|---:|---:|
| `0.10` | `0.44050` | `0.44044` | `0.80262` | **`+0.40787`** | `7.1e-15` |
| `0.15` | `0.23964` | `0.23936` | `0.70869` | **`+0.12606`** | `5.3e-15` |
| `0.20` | `0.11325` | `0.11274` | `0.62005` | `-0.13985` | `7.1e-15` |
| `0.25` | `0.04702` | `0.04652` | `0.53788` | `-0.38635` | `7.1e-15` |
| `0.30` | `0.01748` | `0.01716` | `0.46295` | `-0.61115` | `7.1e-15` |

在 `SU(2)` 上，单对 `E_{\rm pair0}` 在和度量 `d(u_+,v_+)+d(u_-,v_-)` 下的精确弦-Lipschitz 收缩常数满足 `\rho_{2\text{-pair}}(\beta_0) \le \beta_0/2`（[p2_bcc_decimation_cert.py](file:///d:/Dev/math/research/c2attack/p2_bcc_decimation_cert.py#L117-L125)），给出 `3(1 - \rho_{2\text{-pair}}) - 2 \ge 1 - 1.5\beta_0 > 0`（对 `\beta_0 < 2/3 = 0.6667` 成立，与 8-spin Dobrushin 条件 `\|C_{\rm star}\|_\infty = 6(\beta_0/4) = 1.5\beta_0 < 1` 精确一致）。

### §2.2 抽稀 1P Knabe 精确门槛 `Σ_star < 1/3` 与诚实定量上限审计

积分掉全部 plaquette 不相交的 BCC 星子格 `S_1` 后（`Theorem P3-2` & `P3-3`, `[T]`），每条剩余链 `e \in E_{\rm rem}` 仅剩 **`4`** 个裸 plaquette（由 `6` 降为 `4`），并受两端两颗星的抽稀有效作用耦合（每颗星含 `1` 条同 staple 伴侣链 `e_{\rm mate}` 与 `23 \times 2 = 46` 条异 staple 链，共 `2 \times 47 = 94` 条星诱导耦合链）。

由 `Theorem P4-2a/b`（[CrossoverRGBridge.lean](file:///d:/Dev/math/lean/Pillar2/CrossoverRGBridge.lean#L468-L492), `[T]`）：
$$\gamma(H_{\rm rem}) \;\ge\; 4\,\gamma_{1P}^{\rm dec}(\beta_0) - 3 - \Sigma_{\rm star}(\beta_0), \qquad \frac{1 - \Sigma_{\rm star}}{4} > \frac{1}{6} \;\Longleftrightarrow\; \Sigma_{\rm star} < \frac{1}{3} \approx 0.3333.$$

对照 [p2_bcc_decimation_cert.py](file:///d:/Dev/math/research/c2attack/p2_bcc_decimation_cert.py#L221-L277) 的逐点零-MC 严格 Dobrushin 上界 `\Sigma_{\rm rig}`（`[T]` 仅限 `\beta_0 < 2/3`）与领头阶物理星关联和 `\Sigma_{\rm phys} = 2[\frac{1}{4}\beta_0 u_{1/2} + 16 u_{1/2}^3]`（`[E]`），并与 4D `U(1)` 直接对比：

| `\beta_0` | `SU(2)` `\Sigma_{\rm rig}` (`[T]` 粗 Dobrushin) | `SU(2)` `\Sigma_{\rm phys}` (`[E]` 领头物理) | 需 `\gamma_{1P}^{\rm dec} >` (`(3+\Sigma_{\rm phys})/4`) | 胜过裸 1P (`5/6=0.8333`)? | `4D U(1)` `\Sigma_{\rm phys}` (`[E]`) | 外场 `h_{\rm bare} \to h_{\rm rig} / h_{\rm phys}` |
|---:|---:|---:|---:|:---:|---:|---:|
| `0.25` | `0.3430` (`>1/3`!) | `0.0155` | `0.7539` | 物理胜 / Dobrushin 败 | `0.0921` | `1.250 → —` |
| `0.50` | `3.1420` | `0.0915` | `0.7729` | 物理胜 | `0.5776` (**败!**) | `2.500 → 2.068 / 1.624 (0.649×)` |
| `0.65` | `50.9114` | `0.1823` | `0.7956` | 物理胜 | `1.1446` (**败!**) | `3.250 → 2.796 / 2.158 (0.664×)` |
| `0.75` | `DIVERG` (`\ge 2/3`) | **`0.2657`** | **`0.8164`** | **仍胜过裸 1P!** | `1.6456` (**败!**) | `—` |
| `0.80` | `DIVERG` | `~0.315` | `~0.829` | 临界线附近 | `~1.93` (**败!**) | `4.000 → 3.534 / 2.712 (0.678×)` |
| `0.85` | `DIVERG` | **`0.3690`** | **`0.8422`** | **开始输给裸 1P!** | `2.2410` (**败!**) | `—` |
| `1.00` | `DIVERG` | `0.5635` | `0.8909` | 输给裸 1P | `3.2928` (**败!**) | `5.000 → 4.525 / 3.480 (0.696×)` |
| `1.20` | `DIVERG` | `0.8991` | `0.9748` | 接近 1 失效 | `4.9300` (**败!**) | `6.000 → 5.520 / 4.280 (0.713×)` |

**Task 4A 诚实定性结论**：
- **4D `U(1)` 酸测试完美通过**：`U(1)` 在 `\beta_0 = 0.50` 即有 `\Sigma_{\rm phys} = 0.5776 > 1/3`（交叉点约 `0.41`），在 `0.65` 已破 `1.1446 > 1`（全线无正下界），而 `SU(2)` 凭非阿贝尔 `d_{1/2}=2` 因子将 `\Sigma_{\rm phys} < 1/3` 推至 `\beta_0 \approx 0.817`。
- **粗 Dobrushin 界判死 `[NG]`**：由于 24 边 `K_{2,2,2,2}` 上 1-link Dobrushin 矩阵在 `1.5\beta_0 = 1`（`\beta_0 = 2/3`）发散且对全部 `46` 条异 staple 链取最坏上界，`\Sigma_{\rm rig}` 在 `\beta_0 = 0.25` 即已越过 `1/3`，无法改进裸 1P 的 `0.635–0.655`。
- **BCC 1P 的真实物理上限是 `\beta_0 \approx 0.80–0.82`，而非 `1.20`**：若用精确零-MC 星关联器替换 Dobrushin，配合外场缩减 `5\beta_0 \to 2.71\beta_0`（`0.678×`），BCC 1P 可将单 plaquette 认证区从 `0.654` 推升至 **`~0.80–0.82`**（甚至 `~0.85` 配合局部修正）；但因 `\Sigma_{\rm star}` 在 `0.817` 越过 `1/3`、在 `1.25` 越过 `1.0`，**在 `\beta_0 \ge 0.85` 处 `C_3` / `H_4^{\rm TG}` / `Q_k` 加权 Knabe 严格占优**。

---

## §3 Task 4B：`{0,1}^4` 单胞（17 内部链，24 Plaquette）的精确拓扑、6j 自旋泡沫网络与树宽墙

### §3.1 精确拓扑与 `Theorem I.2` 脱壳验证（`[T]`）

在 [p2_cell24_factorized_probe.py](file:///d:/Dev/math/research/c2attack/p2_cell24_factorized_probe.py#L29-L113)（与 Lean 4 定理 `hypercube4_euler_bianchi_count`, [CrossoverRGBridge.lean](file:///d:/Dev/math/lean/Pillar2/CrossoverRGBridge.lean#L494-L505)）中完全零-MC 验证：
- `{0,1}^4` 有 `V = 16` 顶点、`E = 32` 边、`F = 24` 内部 plaquette、`C_3 = 8` 个三维边界面立方体，边界面 `\partial([0,1]^4) \cong S^3` 欧拉示性数 `16 - 32 + 24 - 8 = 0`。
- BFS 生成树恰含 `15` 条树链；剩余 **`17` 条活跃链**按 `Theorem I.2` 精确完成**全三角脱壳**（`17` 个被剥离 plaquette，雅可比恒为 `1`），余下 **`7 = C_3 - 1` 个独立 Bianchi 面**。
- 脱壳后的 7 个 Bianchi 面所依赖的剥离和乐子集规模为 `[5, 16, 5, 9, 5, 5, 10]`（[p2_cell24_factorized_probe.py](file:///d:/Dev/math/research/c2attack/p2_cell24_factorized_probe.py#L205-L207)），且**全部 `17` 个和乐变量均至少出现在 `2` 个 Bianchi 面中**（出现 `0` 次或 `1` 次的个数均为 `0` —— 说明不存在可免费单步消元的树状悬垂和乐！）。

### §3.2 结构发现：精确无重数 16-顶点 Wigner 6j 自旋泡沫网络与 `Z_2` 128 态校验（`[T]`）

检查 `{0,1}^4` 的链-面与顶点-面关联度（[p2_cell24_factorized_probe.py](file:///d:/Dev/math/research/c2attack/p2_cell24_factorized_probe.py#L240-L278)）：
- **每条链恰触 `3` 个内部 plaquette**（`32 \times 3 = 24 \times 4`）`⇒` 链上 Haar 积分的 3-价 Clebsch–Gordan 纠缠子**唯一且零重数**（`\dim \mathrm{Inv}(V_{j_1}\otimes V_{j_2}\otimes V_{j_3}) \le 1`）！
- **每个顶点恰触 `6` 个内部 plaquette**（`16 \times 6 = 24 \times 4`，顶点链环同构于正四面体 `K_4`）`⇒` `{0,1}^4` 的精确 `SU(2)` 配分函数严格化为 **16 个 Wigner 6j 符号乘积**：
  $$Z_{\{0,1\}^4}^{SU(2)}(\beta_0) \;=\; c_0(\beta_0)^{24} \sum_{j_1,\dots,j_{24} \in \frac{1}{2}\mathbb{Z}_{\ge 0}} \left(\prod_{p=1}^{24} d_{j_p}\, u_{j_p}(\beta_0)\right) \prod_{v=1}^{16} \{6j\}_v.$$
- **精确 `Z_2` 对偶 7-Cube 交叉校验**（[p2_cell24_factorized_probe.py](file:///d:/Dev/math/research/c2attack/p2_cell24_factorized_probe.py#L323-L351)）：固定第 8 个立方体为 `0`，对余下 `2^7 = 128` 个对偶自旋态求精确闭合 2-曲面面积谱：
  $$\{0:\, 1,\;\; 6:\, 8,\;\; 10:\, 24,\;\; 12:\, 44,\;\; 14:\, 48,\;\; 16:\, 3\}, \qquad \sum = 128.$$
  在 `\beta = 0.50` 处直接对全部 `2^{17} = 131,072` 个原图活跃链构型求和，得：
  $$Z_{\rm primal} = 19.537615976522, \qquad Z_{\rm dual} = 19.537615976522, \qquad \mathrm{rel\_diff} = 2.36 \times 10^{-15}.$$

### §3.3 诚实判定：非阿贝尔稠密收缩的精确树宽墙 `[NG]` vs 稀疏 77-曲面出路

使用 min-fill 消元计算三种精确表述的树宽与收缩复杂度（[p2_cell24_factorized_probe.py](file:///d:/Dev/math/research/c2attack/p2_cell24_factorized_probe.py#L204-L301)）：

| 表述方式 | 节点数 | Min-Fill 树宽 `tw` | 最大团规模 (`tw+1`) | 确定性收缩可算性判定 |
|---|---:|---:|---:|---|
| 原图 17-link 交互图（连续 `S^3` 积分） | `17` | `≤ 7` | `8` 条 `SU(2)` 链（`24` 实维） | **`[NG]` 不可算**（24D 确定性求积指数爆炸） |
| 阿贝尔对偶 7-cube 图（`K_{2,2,2,2} \setminus \{v_8\}`） | `7` | **`5`** | `6` 个立方体自旋 | **`[T]` 完全可算**（`J=3` 仅 `1.18e5`，`J=4` 仅 `5.31e5`） |
| 非阿贝尔 `SU(2)` 24P 6j 共顶点因子图 | `24` | **`≤ 15`** | `16` 个自旋变量 | **`[NG]` 稠密不可算**（下表 `J=3,4` 达 `10^{13}–10^{15}`） |

精确 `J`-截断 24-plaquette 乘性误差（`Theorem P3-4`, `cell24_truncation_bound`）与稠密状态数对照表：

| 截断 `J`（不可约表示数） | 24P 误差 (`\beta_0 = 1.5`) | 24P 误差 (`\beta_0 = 2.0`) | 阿贝尔对偶 7-cube (`tw=5`) | 非阿贝尔 `SU(2)` 6j 稠密 (`tw=15`) |
|---:|---:|---:|---:|---:|
| `J = 1.0` (`3`) | `inf` | `inf` | `7.29 \times 10^2` | `4.30 \times 10^7` |
| `J = 1.5` (`4`) | `2.77 \times 10^3` | `inf` | `4.10 \times 10^3` | `4.29 \times 10^9` |
| `J = 2.0` (`5`) | `3.75`（无用） | `2.39 \times 10^4`（无用） | `1.56 \times 10^4` | `1.53 \times 10^{11}` |
| `J = 3.0` (`7`) | **`2.74 \times 10^{-2}`** | `4.35 \times 10^{-1}` | `1.18 \times 10^5` | **`3.32 \times 10^{13}`** (`[NG]`) |
| `J = 4.0` (`9`) | **`2.55 \times 10^{-4}`** | **`6.01 \times 10^{-3}`** | `5.31 \times 10^5` | **`1.85 \times 10^{15}`** (`[NG]`) |

**但与此同时，`[3B]` 揭示了一个至关重要的结构突破口**（[p2_cell24_factorized_probe.py](file:///d:/Dev/math/research/c2attack/p2_cell24_factorized_probe.py#L360-L370)）：
之所以稠密枚举 `9^{16} = 1.85 \times 10^{15}` 显得绝望，是因为它傻傻地把 24 个面全取高自旋的指数抑制构型也算进去了！而在真实的 `{0,1}^4` 闭合曲面谱中，高面积与高自旋构型被 `u_j(\beta_0)^A` 呈双指数压制：

| `\beta_0` | 精确单立方体 `C_3` (`1` Bianchi) `Z_{C_3}/c_0^6` | `{0,1}^4` 8-立方体领头和 `1 + 8(Z_{C_3}/c_0^6 - 1)` | 面积-6 项 `u_{1/2}^6` | 24-双立方体面积-10 项 `24 d_{1/2}^2 u_{1/2}^{10}` |
|---:|---:|---:|---:|---:|
| `0.8` | `1.000219` | `1.001752` | `5.476 \times 10^{-5}` | `7.581 \times 10^{-6}` |
| `1.0` | `1.000768` | `1.006145` | `1.920 \times 10^{-4}` | `6.136 \times 10^{-5}` |
| `1.5` | **`1.006648`** | **`1.053183`** | `1.661 \times 10^{-3}` | **`2.237 \times 10^{-3}`** |
| `2.0` | **`1.026461`** | **`1.211685`** | `6.602 \times 10^{-3}` | **`2.231 \times 10^{-2}`** |

**构造性启示**：在 `\beta_0 \in [1.2, 2.0]` 处，绝不应对 `{0,1}^4` 做 `tw = 15` 稠密收缩；真正可行的是：
1. **稀疏低面积曲面 / 分枝-定界（Branch-and-Bound）6j 展开**：按 `∏ d_{j_p} u_{j_p} ≥ ε` 剪枝（优先精确计算 `1 + 8 + 24 + 44 = 77` 个低面积支撑面及有限个低总自旋分支），并对剩余尾部用解析几何级数给出**严格零-MC 上界**；
2. **避免 17-链整块同时积分**：在 IR 端继续推进 `C_3`（仅 `1` 个 Bianchi 恒等式，精确 `1`-spin 特征和！）+ `H_4^{\rm TG}` + `Theorem P2-1`（`Q_k` 加权 Knabe `9.1335/(k+2)^2`），在 UV 端与 `RG-WEAK` Phase 7/8（小场高斯 + 大场 Peierls）相向压缩。

---

## §4 Lean 4 机检定理增量索引（本轮新增 5 条，模块共 14 条，Pillar 2 合计 29 条 `0 sorry`）

全部新增定理已合入 [CrossoverRGBridge.lean](file:///d:/Dev/math/lean/Pillar2/CrossoverRGBridge.lean#L415-L522) 并通过 `leanprover/lean4:v4.33.0-rc1` 独立编译（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 定理名 | 行号 | 数学内容 | 依赖公理（`#print axioms` 实测） |
|---|---:|---|---|
| `k2222_four_pair_norm_identity` | L425–434 | 任意实内积空间 4 向量 `K_4` 平行四边形恒等式 `\sum_{i<j}\|q_i+q_j\|^2 = \|q_0+q_1+q_2+q_3\|^2 + 2\sum_i \|q_i\|^2` | `[propext, Classical.choice, Quot.sound]` |
| `k2222_four_pair_knabe_lb` | L443–466 | `K_{2,2,2,2}` 8-链 BCC 星精确 4-Pair Knabe 谱隙下界 `3\gamma_{2\text{-pair}} - 2 \le \lambda` | `[propext, Classical.choice, Quot.sound]` |
| `bcc_decimated_1p_knabe_lb` | L474–485 | BCC 抽稀后 4-plaquette 1P Knabe 谱隙下界 `4\gamma_{1P} - 3 - \Sigma_{\rm star} \le \lambda` | `[propext, Classical.choice, Quot.sound]` |
| `bcc_beats_bare_1p_iff` | L491–493 | 精确充要判据 `(1 - \Sigma_{\rm star})/4 > 1/6 \iff \Sigma_{\rm star} < 1/3` | `[propext, Classical.choice, Quot.sound]` |
| `hypercube4_euler_bianchi_count` | L503–506 | `{0,1}^4` 精确计数 `16-1=15`, `32-15=17`, `24-17=7=8-1`, `16-32+24-8=0`, `32\cdot 3=24\cdot 4`, `16\cdot 6=24\cdot 4` | `[propext]` |

---

## §5 五模型试金石表（`AGENTS.md §6` + 4D `U(1)` 必测酸试）

| 模型 | BCC 4-Pair & 抽稀 1P Knabe（Task 4A） | `{0,1}^4` 6j 拓扑与稀疏展开（Task 4B） | 物理一致性判定 |
|---|---|---|---|
| **1. 4D 自由 Maxwell 场** | 无紧凑群截断，`h \to \infty` 时 `\gamma_{1P} \to 0` 且 `\Sigma_{\rm star} \to \infty`，无正谱隙下界 | 非紧凑连续谱，无有限 `J` 特征收敛 | **通过（不误证无质量场有隙）** |
| **2. 4D 紧凑 `U(1)`（酸测试）** | `\Sigma_{\rm phys}^{U(1)} = 0.5776 > 1/3`（`\beta_0 = 0.50`）、`1.1446 > 1`（`\beta_0 = 0.65`），全线在库仑相前远早失效 | 对偶 7-cube `tw = 5` 可算，但 `I_n/I_0` 衰减慢于 `SU(2)` 的 `I_{2j+1}/I_1`（无 `d_j=2j+1` 群体积熵压制） | **通过（清晰区分 `SU(2)` 与 `U(1)`）** |
| **3. 2D 纯 Yang–Mills** | 无 3D 立方体 / Bianchi 约束，精确退化为独立 plaquette 乘积（`\Sigma_{\rm star} = 0`） | 仅 1 个 plaquette，零 Bianchi 面，精确可解 | **通过** |
| **4. 单 Plaquette / 单立方体 `C_3`** | `1P` 为精确子积木；`K_{2,2,2,2}` 4-Pair Knabe 退化至 `2`-pair `C_4` 子问题 | `C_3` 仅 `1` 个 Bianchi 恒等式，精确 1-spin 和 `Z_{C_3} = c_0^6 \sum d_j^2 u_j^6`（零树宽墙！） | **通过（凸显 `C_3` 相对 `{0,1}^4` 的决定性计算优势）** |
| **5. 4D 纯 `SU(2)`** | 精确星关联器理论上限 `\beta_0 \approx 0.80–0.82`（粗 Dobrushin 仅 `0.24`, `[NG]`）；`\ge 0.85` 交由 `C_3/H_4^{TG}/Q_k` | 稠密 24P 6j 撞 `tw = 15` 墙（`[NG]`）；稀疏 77-低面积曲面在 `1.5–2.0` 收敛极快（`2.24e-3..2.23e-2`），可配合 `C_3/Q_k` 与 `RG-WEAK` 协同推进 | **诚实定位：无伪桥，边界精确** |
