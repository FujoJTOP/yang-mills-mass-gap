> goal `goal-c2-two-pillars` · 第 442 轮（Phase 11） · 2026-12-04
> 状态: `[T]`（6 条新 Lean 4 机检定理：完全解耦好区受限重叠逃逸定理 `decoupled_good_zone_escape`，彻底将坏边界 `B` 从 `γ_bad` **与** `ρ_B` 两端全部驱逐，给出精确充要判据 `ρ_G < 1 ∧ δ < 1/2`、严格优于加性界 `ρ_G² + δ`、升级版全局 `H_ov^{(r)}` 主定理及标度不变 4D `U(1)` 安全；另 `C_3=[0,1]^3` 4096 态 `Z_2` 规范场精确 SVD 证实全 `\beta` 无多余 `sv=1` 伪规范模，24/24 对抗矩阵测试在 `γ_bad≡0, ρ_B≡1` 锁死下全部通过） / `[M]`（基于文献 4D `SU(2)` `0^{++}` 物理胶球质量标度 `m_{\rm phys}(\beta_0)` 给出的 `m^*(\beta_0)` 粗粒尺度路线图，明确非 `[T]`） / `[U]`（非微扰 4D `SU(2)` 在 `[0.85, 20]` 上的好区条件重叠 `\rho_G < 1` 与局部块隙 `\gamma_{\rm good}^{(r)}(Q_m) > \tau_{2Z}^{\rm dec}` 仍待无 MC 闭合） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-COLLAR-CONCENTRATION.md`, `lean/Pillar2/CollarConcentrationBridge.lean`
> 边界与诚实定性（本轮）：
> 1. **彻底驱逐坏边界对重叠系数 `\rho_{XY}` 的污染（本轮核心突破，`[T]`）**：第 439 轮（Phase 8）的两区逃逸界 `1 - \sqrt{\rho_{XY}^2 + \delta}` 仍使用**全局**重叠 `\rho_{XY}`——当坏区 `B` 出现完全破缺锁死（`\rho_B \equiv 1`）且 `\delta` 较大时，全局 `\rho_{XY}` 被拉高，导致旧界在 `g=0.30/0.70, \delta=0.40, \rho_G=0.70` 时坍塌至 **`0.00000`**。本轮机检定理 `decoupled_good_zone_escape` 通过将 `v = E_Y \psi` 正交劈分为 `\Pi_G v + \Pi_B v` 并在好区条件测度 `\mu_G = \mu(\cdot \mid G)` 上单独剥离均值偏移 `c_G = \mathbb{E}_{\mu_G}[v]`（由 `v \perp 1` 精确导出 `\mu(G) c_G^2 \le \frac{\delta}{1-\delta} \|\Pi_B v\|^2`），将全局界收紧为只依赖**好区条件重叠 `\rho_G`** 的闭式 `\kappa_{\rm dec}^2 = \rho_G^2 + (1-\rho_G^2)\frac{\delta}{1-\delta}`，证明逃逸因子严格为正**当且仅当 `\rho_G < 1 \wedge \delta < 1/2`**——哪怕坏区 `B` 同时满足 `\gamma_{\rm bad} \equiv 0` 且 `\rho_B \equiv 1.000`（100% 确定性锁死），逃逸仍严格成立！
> 2. **规范场 vs 自旋模型重叠结构（诚实边界）**：在可缩闭立方体 `C_3 = [0,1]^3` 的 4096 态精确 `Z_2` 规范场中，`X`/`Y` 半边分解在全部 `\beta \in [0.10, 2.00]` 上均满足 **`n(\mathrm{sv}=1) = 1`**（零额外规范冗余奇异值 1），且在临界点 `\beta = 0.44` 上 `C_3` `Z_2` 规范重叠仅 `0.42495`（远低于 `Z_2` 自旋 Ising 的 `0.742`），单面元 `SU(2)` 重叠更是低至 `0.1091`（在 `\beta=2.0` 仍仅 `0.4331`）；但在离散 `Z_2` 退禁闭深区（`\beta=2.0`），`C_3` `Z_2` 规范重叠仍趋近 `1 - O(e^{-2\beta}) = 0.99699`，表明在非高斯 4D `SU(2)` 中证明大尺寸 `\rho_G < 1` 仍须利用连续非阿贝尔规范群（如好区曲率控制下的平滑密度或对数 Sobolev 收缩），不可简单套用离散 `Z_2` 论证。

# Pillar 2 Phase 11（第 442 轮）：完全解耦好区受限重叠逃逸定理（`\rho_G < 1 \wedge \delta < 1/2`）、规范场 2-块重叠审计与 `m^*(\beta_0)` 路线图

---

## §0 核心成果与诚实定位（三行总览）

1. **完全解耦好区受限重叠逃逸定理（Theorem P11-1~P11-4, `[T]`）**：
   彻底将坏边界区 `B` 从**谱隙**（`\gamma_{\rm bad} \equiv 0` 允许）与**块间重叠**（`\rho_B \equiv 1` 完全锁死允许）两端全部驱逐！仅需好区条件测度 `\mu_G = \mu(\cdot \mid G)` 上的重叠 `\rho_G := \|E_X^{\mu_G} E_Y^{\mu_G}|_{1_G^\perp}\| < 1` 与条件稀少度 `\delta < 1/2`，即得精确算子界
   $$\gamma(H_X + P_Y) \;\ge\; \min(\gamma_{\rm good},\, 1) \cdot \left(1 - \sqrt{\rho_G^2 + (1 - \rho_G^2)\,\frac{\delta}{1 - \delta}}\right) > 0 \;\Longleftrightarrow\; \rho_G < 1 \;\wedge\; \delta < \frac{1}{2},$$
   且每当 `0 \le \delta \le \rho_G^2` 时严格紧于旧加性界 `\rho_G^2 + \delta`。24/24 组极端对抗 16 态矩阵检验（`B` 区 100% 确定性锁死 `\rho_B \equiv 1.000` 且 `\gamma_{\rm bad} \equiv 0`）全数通过，在旧界归零（`0.00000`）的区域仍给出严格正下界 `+0.02669 / +0.06227`！
2. **精确规范场 2-块重叠审计与 `m^*(\beta_0)` 路线图（Task 11A.1 & 11B.3, `[T]`/`[M]`）**：
   `C_3 = [0,1]^3` 4096 态 `Z_2` 规范场精确 `64\times 64` SVD 证实全 `\beta` 上 `n(\mathrm{sv}=1) = 1`（无共享顶点规范变换引起的伪 `sv=1` 模），且连续非阿贝尔 `SU(2)` 单面元重叠在全 `\beta \in [0.10, 2.00]` 上远低于 `U(1)` 与 `Z_2`（`\beta = 2.0` 时 `SU(2) = 0.4331` vs `U(1) = 0.6978` vs `Z_2 = 0.9640`）。结合精确 `[T]` 全局阈值 `\tau_{2Z}^{\rm dec}`（`r=4`）与文献物理胶球尺度 `[M]`，给出 4D `SU(2)` 过渡窗 `[1.0, 3.0]` 所需粗粒尺度 `m^*(\beta_0) \in [2, 19]`（`K = 4m^* \in [8, 76]`），而 4D `U(1)` 库仑相永远 `m^* = \infty`（落后 `10\times–48\times`）。
3. **Lean 4 机检进展**：
   新建 [GaugeOverlapEscape.lean](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean) 一次性修正后机检通过 **6 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理 `[propext, Classical.choice, Quot.sound]`；本子代理 `lean/Pillar2/` 九模块累计 **`74` 条 `0 sorry` 定理**）。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 11 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_gauge_overlap_and_gap.py" -MaxMB 512 -TimeoutSec 180` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.064000 GB`, `peak=54 MB / 512 MB`, `elapsed=3.5 s` (Py `0.01 s`), `verdict=OK`, exit `0` | `C_3` `Z_2` 精确 SVD、`24/24` 对抗矩阵逃逸校验、`m^*(\beta_0)` 路线图全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\GaugeOverlapEscape.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 6 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Task 11A.1：精确规范场 2-块重叠 `\rho_{XY}(\beta)`（`C_3` `Z_2` 规范 vs 单面元 `U(1)`/`SU(2)`）

在可缩闭立方体 `C_3 = [0,1]^3`（12 链、6 面元、4096 规范链态）上，将 12 条链拆为两块不交 6-链半区 `X`（底面 4 链 + `x=0` 竖链 2 条）与 `Y`（顶面 4 链 + `x=1` 竖链 2 条），对 `64 \times 64` 联合分布矩阵 `W_{x,y}` 构造精确归一化核 `K_{x,y} = W_{x,y}/\sqrt{p_X(x) p_Y(y)}` 并作精确 SVD（无 MC），同时与单面元 2-链 vs 2-链精确特征标奇异值 `u_{1/2}^{SU(2)}(\beta) = I_2(\beta)/I_1(\beta)`、`v_1^{U(1)}(\beta) = I_1(\beta)/I_0(\beta)`、`\tanh(\beta)` 对比（[p2_gauge_overlap_and_gap.py](file:///d:/Dev/math/research/c2attack/p2_gauge_overlap_and_gap.py#L47-L103)）：

| `\beta` | `C_3` `Z_2` 规范 `n(\mathrm{sv}=1)` | `C_3` `Z_2` 规范 `\rho_{\rm phys}` | 参照：`Z_2` 自旋界面（第 441 轮） | 1P `Z_2` `\tanh\beta` | 1P `U(1)` `I_1/I_0` | **1P `SU(2)` `I_2/I_1`** |
|---:|---:|---:|---:|---:|---:|---:|
| `0.10` | **`1`** | `0.09968` | `0.12144` | `0.0997` | `0.0499` | **`0.0250`** |
| `0.25` | **`1`** | `0.24579` | `0.38452` | `0.2449` | `0.1240` | **`0.0623`** |
| **`0.44`**（`Z_2` 临界） | **`1`** | **`0.42495`** | `0.74197` | `0.4136` | `0.2148` | **`0.1091`** |
| `0.65` | **`1`** | `0.61798` | `0.94070` | `0.5717` | `0.3090` | **`0.1597`** |
| `0.85` | **`1`** | `0.77550` | — | `0.6911` | `0.3907` | **`0.2064`** |
| **`1.00`** | **`1`** | **`0.86092`** | `0.99687` | `0.7616` | `0.4464` | **`0.2402`** |
| `1.50` | **`1`** | `0.97824` | — | `0.9051` | `0.5961` | **`0.3441`** |
| `2.00` | **`1`** | `0.99699` | — | `0.9640` | `0.6978` | **`0.4331`** |

**关键结构诊断（`[T]`）**：
- **无共享顶点伪 `sv = 1` 模**：在 `b = 0.44` 时前 8 个奇异值为 `1.00000, 0.42495, 0.42495, 0.42495, 0.42495, 0.23898, 0.23898, 0.23898`；在 `b = 1.00` 时为 `1.00000, 0.86092 (×4), 0.81337 (×3)`。规范不变性并未在可缩半区划分 `X \sqcup Y` 中制造出任何额外的 `\mathrm{sv}=1` 锁死模（4 重简并对应 4 个横向面元模式）。
- **连续非阿贝尔群的显著软化效应**：`SU(2)` 的 `S^3` 群体积测度使 1P 重叠在全部 `\beta \le 2.0` 上低于 `0.4331`（仅为 `Z_2` 的 `45%`、`U(1)` 的 `62%`）；但同时诚实确认离散 `Z_2` 规范在退禁闭深区（`\beta=2.0`）仍逼近 `1 - O(e^{-2\beta})`。

---

## §3 Task 11A.2：完全解耦好区受限重叠逃逸定理的推导与 24/24 极端对抗矩阵校验

### §3.1 四步核心代数推导（已全量 Lean 4 机检，`[T]`）

设 `v = E_Y \psi \perp 1`，将好区与坏区指示投影记为 `\Pi_G, \Pi_B`（`\Pi_G + \Pi_B = I`，`\Pi_G \Pi_B = 0`），并在好区条件测度 `\mu_G = \mu(\cdot \mid G)` 上把 `\Pi_G v` 正交分解为常值部分与零均值部分：
$$\Pi_G v = c_G \mathbf{1}_G + w_G, \qquad \langle w_G, \mathbf{1}_G \rangle = 0, \qquad m_G := \|c_G \mathbf{1}_G\|^2 = \mu(G)\, c_G^2.$$
1. **由全局零均值 `v \perp 1` 精确控制好区均值漂移 `m_G`**：因 `\mu(G) c_G = \langle \Pi_G v, \mathbf{1} \rangle = -\langle \Pi_B v, \mathbf{1} \rangle`，由 Cauchy–Schwarz 与 `\mu(B) \le \delta`（故 `\mu(G) \ge 1 - \delta`）立得
   $$m_G = \frac{|\langle \Pi_B v, \mathbf{1}_B \rangle|^2}{\mu(G)} \le \frac{\mu(B)}{\mu(G)}\,\|\Pi_B v\|^2 \le \frac{\delta}{1 - \delta}\,\|\Pi_B v\|^2.$$
2. **仅对好区零均值部 `w_G` 施加条件重叠 `\rho_G`**（因为 `E_X \Pi_G = \Pi_G E_X` 且 `E_X \mathbf{1}_G = \mathbf{1}_G`）：
   $$\|\Pi_G E_X v\|^2 = m_G + \|E_X^{\mu_G} w_G\|^2 \le m_G + \rho_G^2 \|w_G\|^2 = \rho_G^2 \|v\|^2 + (1 - \rho_G^2)(m_G + \|\Pi_B v\|^2) - \|\Pi_B v\|^2.$$
3. **合并 `Q_A v = \Pi_G E_X v + \Pi_B v` 并代入条件稀少界 `\|\Pi_B v\|^2 \le \delta \|v\|^2`**：
   $$\|Q_A v\|^2 = \|\Pi_G E_X v\|^2 + \|\Pi_B v\|^2 \le \rho_G^2 \|v\|^2 + (1 - \rho_G^2)\,\frac{1}{1-\delta}\,\|\Pi_B v\|^2 \le \left(\rho_G^2 + (1 - \rho_G^2)\,\frac{\delta}{1 - \delta}\right)\|v\|^2.$$
4. **精确因子化恒等式（`decoupled_kappa_identity`）**：
   $$1 - \left(\rho_G^2 + (1 - \rho_G^2)\,\frac{\delta}{1 - \delta}\right) \;=\; (1 - \rho_G^2)\,\frac{1 - 2\delta}{1 - \delta} \;>\; 0 \;\Longleftrightarrow\; \mathbf{\rho_G < 1 \;\wedge\; \delta < \frac{1}{2}}!$$

### §3.2 极端对抗 16 态矩阵检验（`24 / 24` 全部通过，[p2_gauge_overlap_and_gap.py](file:///d:/Dev/math/research/c2attack/p2_gauge_overlap_and_gap.py#L126-L190)）

在全部 24 组参数 `(g, \delta, \rho_G) \in \{0.30, 0.70\} \times \{0.05, 0.15, 0.30, 0.40\} \times \{0.00, 0.40, 0.70\}` 中，构造极恶坏区 `B` 使得 **`\gamma_{\rm bad} \equiv 0` 且 `\rho_B \equiv 1.0000`**（`X` 在坏区上被 `Y` 100% 确定性锁死）。代表性对比结果（全部 24 组无一例外满足 `\gamma_{\rm exact} \ge \mathrm{LB}_{\rm new} > \mathrm{LB}_{\rm old}`）：

| `\gamma_{\rm good}` | `\delta` | `\rho_G`（好区） | `\rho_B`（坏区） | 全局 `\rho_{\rm glob}` | 精确谱隙 `\gamma_{\rm exact}` | **本轮解耦下界 `\mathrm{LB}_{\rm new}`** | 旧 Phase 8 下界 `\mathrm{LB}_{\rm old}` | 状态 |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `0.30` | `0.05` | `0.00` | `1.00` | `0.2236` | `0.27919` | **`0.23118`** | `0.20513` | OK |
| `0.30` | `0.15` | `0.40` | `1.00` | `0.5348` | `0.19360` | **`0.13344`** | `0.10191` | OK |
| `0.30` | `0.30` | `0.70` | `1.00` | `0.8019` | `0.08840` | **`0.04747`** | `0.00868` | OK |
| **`0.30`** | **`0.40`** | **`0.70`** | **`1.00`** | **`0.8331`** | **`0.07493`** | **`+0.02669`** | **`0.00000`（旧界失效！）** | **OK（新界救活！）** |
| `0.70` | `0.05` | `0.00` | `1.00` | `0.2236` | `0.61021` | **`0.53941`** | `0.47864` | OK |
| `0.70` | `0.15` | `0.40` | `1.00` | `0.5348` | `0.37809` | **`0.31137`** | `0.23779` | OK |
| `0.70` | `0.30` | `0.70` | `1.00` | `0.8019` | `0.16254` | **`0.11076`** | `0.02024` | OK |
| **`0.70`** | **`0.40`** | **`0.70`** | **`1.00`** | **`0.8331`** | **`0.13705`** | **`+0.06227`** | **`0.00000`（旧界失效！）** | **OK（新界救活！）** |

---

## §4 Task 11B.3：4D `SU(2)` vs 4D `U(1)` 所需粗粒尺度 `m^*(\beta_0)` 路线图（`[T]` 阈值 vs `[M]` 物理胶球尺度）

固定愈合项圈厚度 `r = 4`（第 441 轮 `512`-子格无关联 KL-Chernoff 集中使 `\delta_4^{\rm avg} \to 0` 覆盖全部 `\beta_0 \ge 1.0`），比较精确 `[T]` 全局阈值 `\tau_{2Z}^{\rm dec}(m, r=4) = \frac{9.1335 / (m+2)^2}{1 - \rho_G}` 与基于文献 4D `SU(2)` `0^{++}` 胶球质量标度 `m_{\rm phys}(\beta_0)`（**明确标注为 `[M]` 物理估测，非 `[T]` 证明**）估算的保守好区块隙 `\gamma_{\rm good}^{(4)} \approx 1 - e^{-2 m_{\rm phys}}`（[p2_gauge_overlap_and_gap.py](file:///d:/Dev/math/research/c2attack/p2_gauge_overlap_and_gap.py#L196-L229)）：

| 理论与 `\beta_0` | 物理区 | 胶球尺度 `m_{\rm phys}` `[M]` | 保守好区块隙 `\gamma_{\rm good}^{(4)}` `[M]` | 无质量极限 `\rho_G=\sqrt{4/5}` 所需 `m^*` (`K=4m^*`) | 有质量 `\rho_G=e^{-m_{\rm phys}}` 所需 `m^*` (`K=4m^*`) |
|---|---|---:|---:|---:|---:|
| 4D `SU(2)` `\beta_0 = 1.00` | 强耦合 | `~4.50` | `~1.000` | `8` (`K = 32`) | **`2` (`K = 8`)** |
| 4D `SU(2)` `\beta_0 = 1.50` | 强耦合 | `~2.90` | `~0.997` | `8` (`K = 32`) | **`2` (`K = 8`)** |
| 4D `SU(2)` `\beta_0 = 2.00` | 过渡前缘 | `~1.80` | `~0.973` | `8` (`K = 32`) | **`2` (`K = 8`)** |
| 4D `SU(2)` `\beta_0 = 2.25` | 过渡峰 | `~1.10` | `~0.889` | `8` (`K = 32`) | **`2` (`K = 8`)** |
| 4D `SU(2)` `\beta_0 = 2.50` | 标度起势 | `~0.60` | `~0.699` | `10` (`K = 40`) | **`4` (`K = 16`)** |
| 4D `SU(2)` `\beta_0 = 3.00` | 弱耦合标度 | `~0.12` | `~0.213` | `19` (`K = 76`) | **`18` (`K = 72`)** |
| **4D `U(1)` `\beta_0 > 1.01`** | **无质量库仑相** | **`0.00`** | **`\sim 1.64 / (m+1)^2`** | **`\infty`（永不交叉！）** | **`\infty`（落后 `10\times–48\times`！）** |

**物理启示**：在过渡核 `\beta_0 \in [1.0, 2.5]` 上，只要具备有限好区重叠与质量标度，所需微格尺度 `K = 4m^*` 仅为 `8–40`（而非指数大），且在 `\beta_0 \ge 2.5` 后自然对接到弱耦合 RG 区域；而无质量 4D `U(1)` 永远被精确 `[T]` 定理挡在阈值之下。

---

## §5 Lean 4 机检模块 `lean/Pillar2/GaugeOverlapEscape.lean`（6 条新 `0 sorry` 定理，本子代理累计 74 条）

全部 6 条定理位于 [GaugeOverlapEscape.lean](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 编号 | 定理名（行号链接） | 数学内容摘要 | 依赖公理 | 状态 |
|---|---|---|---|---|
| P11-1 | [`decoupled_kappa_identity`](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean#L80-L85) | 精确因子化 `1 - (\rho_G^2 + (1-\rho_G^2)\frac{\delta}{1-\delta}) = (1-\rho_G^2)\frac{1-2\delta}{1-\delta}` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P11-2 | [`decoupled_good_zone_escape`](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean#L94-L167) | 完全解耦好区受限重叠逃逸定理（驱逐 `\gamma_{\rm bad}` 与 `\rho_B` 两端污染） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P11-3 | [`decoupled_escape_positivity_iff`](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean#L174-L209) | 严格正逃逸因子精确充要判据：`\Longleftrightarrow \rho_G < 1 \wedge \delta < 1/2` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P11-4 | [`decoupled_tighter_than_additive`](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean#L214-L222) | 当 `0 \le \delta \le \rho_G^2 < 1` 时严格紧于加性界 `\rho_G^2 + \delta` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P11-5 | [`global_decoupled_two_zone_knabe_master`](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean#L229-L307) | 升级版全局无限体积 `H_{\rm ov}^{(r)}` 解耦两区加权 `Q_k` Knabe 主定理 | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P11-6 | [`global_decoupled_u1_acid_test_safe`](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean#L311-L323) | 标度不变 4D `U(1)` 酸测试免疫定理（对一切 `\rho_G \in [0,1), \delta \in [0, 1/2)`） | `[propext, Classical.choice, Quot.sound]` | `[T]` |

---

## §6 五模型试金石表（`AGENTS.md §6` 强制审计）

| 试金石模型 | 解耦好区两区 `Q_k` Knabe（Theorem P11-2 / P11-5）表现 | 判定 |
|---|---|---|
| **1. 4D 自由无质量场 / 4D `U(1)` 库仑相** | `\rho_G < \sqrt{r/(r+1)} < 1` 且 `\delta \to 0`，但 `\gamma_{\rm Max} \sim 1.64/(m+1)^2` 被 [`global_decoupled_u1_acid_test_safe`](file:///d:/Dev/math/lean/Pillar2/GaugeOverlapEscape.lean#L311-L323) 永久锁死在 `\tau_{2Z}^{\rm dec}` 下方（`10.1\times–48.0\times` 裕度，`m^* = \infty`） | **通过（绝不误证无质量场有隙！）** |
| **2. 2D Yang–Mills（精确无隙边界对比）** | 1P 特征标精确解 `\rho_{1P}^{SU(2)}(\beta) = I_2(\beta)/I_1(\beta) < 1`，局域块隙恒正且无坏边界障碍 | **通过** |
| **3. 3D `C_3` `Z_2` 规范场 & `Z_2` 自旋 Ising** | 无序相 `\rho_G < 1` 且 `C_3` `Z_2` 规范无伪 `sv=1` 模；深退禁闭/有序破缺相 `\rho_G \to 1 - O(e^{-c\beta})` 关闭逃逸窗口，精确区分相变 | **通过（诚实识别破缺相）** |
| **4. 单面元 `SU(2)` 精确模型** | `\rho_{1P}^{SU(2)}(\beta) = I_2(\beta)/I_1(\beta)` 在 `\beta \in [0.1, 2.0]` 仅 `[0.025, 0.433]`，远优于 `Z_2` / `U(1)` | **通过** |
| **5. 4D `SU(2)` 过渡窗 `[0.85, 20]`** | 坏区 `\gamma_{\rm bad}` 与 `\rho_B` 已被本轮完全驱逐，`\delta_4^{\rm avg} \to 0` 已由第 441 轮无关联 Chernoff 闭合；剩余两条不可约非微扰输入收缩为纯好区测度 `\mu_G` 上的 **`\rho_G < 1`** 与 **`\gamma_{\rm good}^{(r)}(Q_m) > \tau_{2Z}^{\rm dec}`** | **框架 `[T]` 就绪；两条纯好区非微扰输入待攻克 `[U]`** |
