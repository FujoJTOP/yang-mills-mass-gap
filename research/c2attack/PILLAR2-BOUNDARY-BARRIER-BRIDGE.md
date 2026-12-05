> goal `goal-c2-two-pillars` · 第 439 轮（Phase 8） · 2026-12-04
> 状态: `[T]`（5 条新 Lean 4 机检定理，含**两区好/坏边界逃逸定理** `two_zone_good_bad_boundary_escape` 与 4 行无穷维精确双投影谱隙定理 `two_projection_exact_gap_lb`，在 `\gamma_{\rm bad} \equiv 0` 时仍给出严格正谱隙下界；单块局域化判死 `single_block_bad_localization_kill`；指数壁垒压倒 `A/(k+2)^2` 定理 `exp_barrier_beats_inv_ksq`） / `[E]`（`C_2 = [0,2]^3` 镜像对称非阿贝尔 `(j,k,-I)` 阻挫边界的显式 `SU(2)` 经典隧穿壁垒见证 `\Delta S / \beta = +0.25357`） / `[NG]`（朴素单块 `1_{G_k}` 截断必因坏边界局域化给零谱隙；存在随 `k` 增长壁垒时逐点最坏边界 `\inf_{U_\partial} \gamma(Q_k)` 无法击败 `9.1335/(k+2)^2`） / `[U]`（中间窗 `[1.0, 20]` 上将 `γ_good(Q_k)` 与条件 Peierls 稀缺度 `\delta` 及 2-块重叠 `\rho_{XY}` 联合闭合仍待完成） · 前置: `docs/INDEX-CANONICAL.md`, `docs/PILLAR2-WEIGHTED-KNABE-4D.md`, `research/c2attack/PILLAR2-SHATTERED-BLOCK-GAP.md`
> 否定/判死边界声明（本轮新增）：
> 1. 判死 `[NG]` **朴素单块好边界截断 `H_{Q_k} \ge \gamma_{\rm good} \Pi_G P_{Q_k}^\perp`**：只要 `\mu(B_k) > 0`，任意支撑在 `B_k` 上的测试态 `\psi` 满足 `\Pi_G \psi = 0`，立使好区下界恒为 `0`（`single_block_bad_localization_kill`, `[T]`）。
> 2. 风险定界 `[NG]`（条件性）：在 `C_2 = [0,2]^3`（54 链，首次出现 `h = 0` 内部链）的镜像对称非阿贝尔 `(j, k, -I)` 阻挫边界上，显式构造出相距 `6.84` 的分离全局极大值与严格正 NEB 隧穿壁垒 **`\Delta S / \beta = +0.25357`**（而 `k=1` 块 `1P/C_3/H_4` 仍为连通谷或单峰 `\Delta S/\beta \le 0.015`）；同时证明若存在线性增长壁垒 `\Delta S(k) = c \cdot k`，则 `e^{-ck}` 必在大 `k` 跌破 `9.1335/(k+2)^2`（`exp_barrier_beats_inv_ksq`, `[T]`），从而确认逐点最坏边界 `\inf_{U_\partial}` 在大 `\beta_0` 下易遭阻挫壁垒攻破，**必须升级为两区逃逸框架**。

# Pillar 2 Phase 8（第 439 轮）：重叠 `Q_k` 加权 Knabe 的最坏边界壁垒压测与「两区好/坏边界逃逸定理」

---

## §0 核心突破与诚实边界（三行定性）

1. **Task 8A（最坏阻挫边界压力测试，`[E]`/`[NG]` 预警）**：
   在向量化四元数 `S^3` 精确优化与弹性带（NEB）极小极大鞍点搜索中发现清晰的分界：单 plaquette `1P` 上 `U(1)` 有深双阱（`\Delta S/\beta = 1.47124`）而 `SU(2)` 是连通 `S^2`（`\Delta S/\beta = 0.00018 \approx 0`）；`k = 1` 块 `C_3`（`12` 链）与 `H_4 = Q_1`（`32` 链）在多组镜像对称与随机 `Q_8` 阻挫边界下壁垒仍近零（`\le 0.0015` / `0.0148`）。但一旦进入 **`k = 2` 出现严格内部 `h = 0` 链的 `C_2 = [0,2]^3`（54 链）**，镜像对称非阿贝尔 `(j, k, -I)` 阻挫外壳即显式激发出相距 `6.84` 的分离极大值与严格正隧穿壁垒 **`\Delta S / \beta = +0.25357`**！配合理性定理 `exp_barrier_beats_inv_ksq`（`[T]`），证实单纯依赖逐点最坏边界 `\inf_{U_\partial} \gamma(Q_k | U_\partial)` 在强 `β_0` 下无法免疫大场阻挫壁垒。
2. **Task 8B（本轮核心理论突破——「两区好/坏边界逃逸定理」，Lean 4 `[T]`！）**：
   在证伪单块 `1_{G_k}` 截断（`single_block_bad_localization_kill`）后，发现了仅需 **4 行无穷维希尔伯特空间代数** 的精确双投影谱隙定理（`two_projection_exact_gap_lb`）与**两区好/坏边界逃逸定理**（`two_zone_good_bad_boundary_escape`）：即使坏边界 `B` 上内部谱隙**完全归零（`\gamma_{\rm bad} \equiv 0`！）**，只要将块扩充一层边界项圈更新 `P_Y = I - E_Y` 且满足条件 Peierls 稀缺度 `\|\Pi_B E_Y\|^2 \le \delta` 与两块重叠 `\|E_X E_Y|_{1^\perp}\| \le \rho_{XY}`，便无条件成立：
   $$\gamma(H_X + P_Y) \;\ge\; \min(\gamma_{\rm good},\, 1) \cdot \Big(1 - \sqrt{\rho_{XY}^2 + \delta}\Big) \;>\; 0 \qquad (\forall\, \rho_{XY}^2 + \delta < 1)!!$$
   全部 `18` 组精确矩阵实测（`H_X` 精确谱隙 `0.0000`）全部严格满足该下界，且在 4D `U(1)` 好边界（平边界 `U_\partial = I`）酸测试中，自由 Maxwell 谱隙在一切 `k` 上均落后 `Theorem P2-1` 门槛 `3.04×–5.55×`（绝不误证库仑相！）。
3. **Lean 4 机检里程碑**：
   新建 [BoundaryBarrierAndBridge.lean](file:///d:/Dev/math/lean/Pillar2/BoundaryBarrierAndBridge.lean) 机检通过 **5 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理 `[propext, Classical.choice, Quot.sound]`）；本子代理负责的 `lean/Pillar2/` 六模块累计达 **57 条 `0 sorry` 定理**。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 8 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_boundary_barrier_and_bridge.py" -MaxMB 512 -TimeoutSec 180` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.048000 GB`, `peak=31 MB / 512 MB`, `elapsed=101.5 s` (Py `100.77 s`), `verdict=OK`, exit `0` | 向量化 `S^3` 多起点优化 + NEB 鞍点 + 18 组精确矩阵逃逸校验 + `U(1)` 酸试全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\BoundaryBarrierAndBridge.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 5 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Task 8A：阻挫边界经典极小值与 NEB 隧穿壁垒审计（`1P`, `C_3`, `H_4`, `C_2`, `C_3=[0,3]^3`）

汇总 [p2_boundary_barrier_and_bridge.py](file:///d:/Dev/math/research/c2attack/p2_boundary_barrier_and_bridge.py#L165-L270) 的精确多起点优化与弹性带鞍点测量：

| 块与阻挫边界配置 | 规范群 | 最高作用 `E_{\max}` | 聚类极大值数 `#max` | 最大欧氏距 `max_dist` | NEB 鞍点壁垒 `\Delta S / \beta` | 物理定性 |
|---|---|---:|---:|---:|---:|---|
| `1P` `(I,I,I,-I)`, `h = 0.5\beta` | `U(1)` | `2.4720` | `2` | `2.59` | **`1.47124`** | 真双阱（`e^{-1.47\beta}` 隧穿） |
| `1P` `(I,I,I,-I)`, `h = 0.5\beta` | `SU(2)` | `2.4720` | `18` (`S^2` 采样) | `2.44` | **`0.00018`** | 连通 `S^2` 谷（零壁垒） |
| `C_3` (`[0,1]^3`, 12L) 镜像 `(j,k,-I)`, `h=0.25–3.0\beta` | `SU(2)` | `7.79–32.51` | `7–28` | `3.00–5.08` | `0.00069–0.00146` | 连通零壁垒谷 |
| `H_4` (`[0,1]^4`, 32L) 镜像 `(j,k,-I)`, `h=0.5\beta` | `SU(2)` | `34.1835` | `5` | `5.39` | `0.01484` | 极浅鞍点（`h=1..3\beta` 更降至 `0.0017`） |
| `H_4` (`[0,1]^4`, 32L) 随机 `Q_8` #0–#3, `h=1.5\beta` | `SU(2)` / `U(1)` | `60.4–65.5` | `1` | `0.00` | `0.00000` | 破除对称后退化为唯一全局极大 |
| **`C_2` (`[0,2]^3`, 54L, `6` 条 `h=0` 内链) 镜像 `(j,k,-I)`** | **`SU(2)`** | **`93.4589`** | **`5`** | **`6.84`** | **`+0.25357`** | **显式见证正 `SU(2)` 非阿贝尔阻挫壁垒！** |
| `C_3` (`[0,3]^3`, 144L) 镜像 `(j,k,-I)` | `SU(2)` | `227.3975` | `1`（有限步收敛单枝） | `0.00` | `0.00000` | 注：大维有限步未完全遍历多枝 |

**Task 8A 诚实裁定**：
1. 在 `k = 1` 块（`1P, C_3, H_4`）上，因为所有链都直接暴露在外场中，`SU(2)` 连通群拓扑极大地抑制了经典双阱（壁垒 `\le 0.015`）；
2. 但一旦进入 **`k \ge 2`** 且内部出现 `h = 0` 自由链（`C_2 = [0,2]^3`），外部非阿贝尔阻挫外壳即可在内部锚定分离极大值并催生 **`\Delta S/\beta = +0.25357`** 的正隧穿壁垒（Cheeger 瓶颈 `\le C e^{-0.253 \beta_0}`）。因此大 `\beta_0` 下的 `Q_k` Knabe **不能依赖逐点 `\inf_{U_\partial} \gamma(Q_k | U_\partial)`**，必须转入两区逃逸框架！

---

## §3 Task 8B：两区好/坏边界逃逸定理的精确矩阵实测与 4D `U(1)` 酸测试

### §3.1 4 行精确证明梗概（`two_projection_exact_gap_lb` + `two_zone_good_bad_boundary_escape`, Lean 4 `[T]`）

记 `u := Q_A \psi = \Pi_G E_X \psi + \Pi_B \psi`（`\psi - u = \Pi_G P_X \psi`）与 `v := E_Y \psi`（`\psi - v = P_Y \psi`）。
1. **坏区正交分解**：因 `\Pi_G \perp \Pi_B`，故 `\|Q_A v\|^2 = \|\Pi_G E_X v\|^2 + \|\Pi_B v\|^2 \le (\rho_{XY}^2 + \delta)\|v\|^2`，立得夹角界 `\langle u, v\rangle \le \kappa \|u\|\|v\|`（`\kappa := \sqrt{\rho_{XY}^2 + \delta}`）；
2. **4 行无穷维精确双投影下界**：`(\|u\|^2+\|v\|^2)^2 = \langle\psi, u+v\rangle^2 \le \|\psi\|^2\|u+v\|^2 \le (1+\kappa)\|\psi\|^2(\|u\|^2+\|v\|^2) \implies \|u\|^2+\|v\|^2 \le (1+\kappa)\|\psi\|^2`，从 `2\|\psi\|^2` 相减即得 `\|\psi-u\|^2+\|\psi-v\|^2 \ge (1-\kappa)\|\psi\|^2`；
3. **代入好区谱隙**：哪怕坏区 `\gamma_{\rm bad} \equiv 0`，仍有 `\langle \psi, (H_X + P_Y)\psi\rangle \ge \min(\gamma_{\rm good}, 1)(1 - \sqrt{\rho_{XY}^2 + \delta})\|\psi\|^2`！

### §3.2 精确 8-态 `(X, Y)` 矩阵检验（[p2_boundary_barrier_and_bridge.py](file:///d:/Dev/math/research/c2attack/p2_boundary_barrier_and_bridge.py#L276-L320) 摘录，18/18 全通过）

| `\gamma_{\rm good}` | 条件稀缺度 `\delta` | 耦合偏置 `bias` | 精确 `\rho_{XY}` | 单块 `gap(H_X)`（局域化判死） | 扩块精确 `gap(H_X + P_Y)` | 理论下界 `LB` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.02` | `0.0 / 0.7` | `0.0000 / 0.0764` | `0.0000` | **`0.24339 / 0.24339`** | `0.21464 / 0.20982` |
| `0.25` | `0.10` | `0.0 / 0.7` | `0.0000 / 0.1750` | `0.0000` | **`0.21803 / 0.21803`** | `0.17094 / 0.15964` |
| `0.25` | `0.25` | `0.0 / 0.7` | `0.0000 / 0.2907` | `0.0000` | **`0.17431 / 0.17431`** | `0.12500 / 0.10541` |
| `0.60` | `0.02` | `0.0 / 0.7` | `0.0000 / 0.0764` | `0.0000` | **`0.57196 / 0.57196`** | `0.51515 / 0.50356` |
| `0.60` | `0.10` | `0.0 / 0.7` | `0.0000 / 0.1750` | `0.0000` | **`0.48377 / 0.48377`** | `0.41026 / 0.38315` |
| `0.60` | `0.25` | `0.0 / 0.7` | `0.0000 / 0.2907` | `0.0000` | **`0.36411 / 0.36411`** | `0.30000 / 0.25299` |

### §3.3 4D `U(1)` 平边界酸测试（`[2B]`）

即使在完全没有阻挫壁垒的平边界 `U_\partial = I`（好区 `G_k`）上，4D 自由 Maxwell / 库仑相 `U(1)` 的 Dirichlet 谱隙 `\gamma_{\rm Max}(Q_k) = \frac{2}{3}\sin^2\frac{\pi}{2(k+1)}` 对一切 `k` 均严格低于 `Theorem P2-1` 门槛 `9.1335/(k+2)^2`：
- `k=1`: `0.3333 < 1.0148`（`3.04×`）；`k=3`: `0.0976 < 0.3653`（`3.74×`）；`k=10`: `0.0135 < 0.0634`（`4.70×`）；`k=20`: `0.00372 < 0.01887`（`5.07×`，渐近 `5.55×`）！
故**两区逃逸定理绝不误证 4D `U(1)` 库仑相**，而对 4D `SU(2)` 只要好边界谱隙 `\gamma_{\rm good}(Q_k)` 保持一致正下界（或慢于 `O(1/k^2)` 衰减）且大场项圈 Peierls 稀缺度 `\delta` 与 2-块重叠 `\rho_{XY}` 满足 `\rho_{XY}^2 + \delta < 1`，即可彻底绕开最坏阻挫边界壁垒！

---

## §4 Lean 4 机检模块 `lean/Pillar2/BoundaryBarrierAndBridge.lean`（5 条新 `0 sorry` 定理，累计 57 条）

全部 5 条定理位于 [BoundaryBarrierAndBridge.lean](file:///d:/Dev/math/lean/Pillar2/BoundaryBarrierAndBridge.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 定理名 | 行号 | 数学内容 | 依赖公理（`#print axioms` 实测） |
|---|---:|---|---|
| `two_projection_exact_gap_lb` | L58–94 | 任意实内积空间 4 行精确双投影谱隙下界 `(1 - \kappa)\|\psi\|^2 \le \|\psi-u\|^2 + \|\psi-v\|^2` | `[propext, Classical.choice, Quot.sound]` |
| `two_zone_good_bad_boundary_escape` | L111–156 | 两区好/坏边界逃逸定理：`\gamma_{\rm bad}\equiv 0` 时仍有 `\min(\gamma_{\rm good},1)(1-\sqrt{\rho^2+\delta})\|\psi\|^2 \le \langle\psi,H_X\psi\rangle + \|\psi-E_Y\psi\|^2` | `[propext, Classical.choice, Quot.sound]` |
| `single_block_bad_localization_kill` | L167–173 | 单块坏边界局域化判死：`\Pi_G \psi = 0 \implies \gamma_{\rm good}\|\Pi_G(\psi - E_X\psi)\|^2 = 0` | `[propext, Classical.choice, Quot.sound]` |
| `two_zone_escapes_iff` | L179–193 | 两区逃逸严格正隙充要判据 `0 < \min(\gamma_{\rm good},1)(1-\sqrt{\rho^2+\delta}) \iff \rho^2+\delta < 1` | `[propext, Classical.choice, Quot.sound]` |
| `exp_barrier_beats_inv_ksq` | L200–234 | 线性壁垒压倒 `A/(k+2)^2` 定理：`\forall c,A>0\ \exists k: e^{-ck} < A/(k+2)^2` | `[propext, Classical.choice, Quot.sound]` |

---

## §5 五模型试金石表（`AGENTS.md §6` + 4D `U(1)` 必测酸试）

| 模型 | 阻挫边界隧穿壁垒审计（Task 8A） | 两区好/坏边界逃逸 + `Theorem P2-1`（Task 8B） | 物理一致性判定 |
|---|---|---|---|
| **1. 4D 自由 Maxwell 场** | 凸二次作用，无非平凡多阱，但平边界谱隙 `\sim c/k^2` | 好区 `\gamma_{\rm good}` 永远低于 `9.1335/(k+2)^2` 达 `3.04×–5.55×` | **通过（不误证无质量场）** |
| **2. 4D 紧凑 `U(1)`（酸测试）** | 即使在 `1P` 上即有深双阱 `\Delta S/\beta = 1.47124` | 好区库仑相 `\gamma_{\rm good} \sim c/k^2` 永远落后 `P2-1` 门槛 `5.55×` | **通过（绝不误证库仑相）** |
| **3. 2D 纯 Yang–Mills** | 开边界可精确规范消去至独立 plaquette，零多阱 | `\rho_{XY} = 0`, `\delta = 0`, 精确恢复全谱隙 | **通过** |
| **4. 单 Plaquette / `C_3` / `H_4`** | `k=1` 块无严格内部 `h=0` 链，壁垒 `\le 0.015` | 可直接作为两区逃逸的好边界子积木 | **通过** |
| **5. 4D 纯 `SU(2)`** | `C_2 = [0,2]^3` 首次见证非阿贝尔阻挫壁垒 `\Delta S/\beta = +0.25357` | 两区逃逸定理以 4 行严格希尔伯特代数完全绕开 `\gamma_{\rm bad} = 0` 壁垒；下一步将之直接并入 `Theorem P2-1` 与 `RG-WEAK` Peierls 大场界 | **精确破障，零伪桥** |
