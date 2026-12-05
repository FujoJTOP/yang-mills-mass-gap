> goal `goal-c2-two-pillars` · 第 438 轮（Phase 7） · 2026-12-04
> 状态: `[T]`（7 条新 Lean 4 机检定理，含全 `ℤ⁴` 四色 `{0,1}⁴` 彩虹超立方体划分定理 `rainbow_four_color_*` + `D`-正则块 Knabe `1 - D \rho` + 四色勾股伸缩恒等式 + 单链规范零均值选择律） / `[NG]`（50% `S_{\rm all-H4}` 非面不交；`S_{\rm even-H4}` 超级自旋 `H_{\rm even}` 因子 KP 于 `\beta_0 = 0.50` 即爆 `13×`；裸四色 `D=24` 块 Knabe 止于 `0.1669`；碎裂 `G_{\rm shat}` `D=40` 成对块 Knabe 即使在乐观 HGR 极限也仅达 `0.6434`） / `[U]`（跨区核心 `[0.85, ~20]` 须由重叠 `Q_k` 加权 Knabe `9.1335/(k+2)^2` + `C2ATTACK-62/63` Schur 补与 `RG-WEAK` Phase 7/8 `b=2` 软涂抹 RG 双向闭合） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-ZEROMC-RG-STEP.md`, `lean/Pillar2/ZeroMCRGStep.lean`
> 否定/判死边界声明（本轮新增，4 条精确判死 `[NG]`）：
> 1. 判死 `[NG]` **50% 全顶点划分抽稀 `S_{\rm all-H4} = H_{\rm even} \cup H_{\rm odd}` 作为有限块因子化抽稀**：全部 `50%` 彩虹桥接面均同时触碰 `H_{\rm even}` 与 `H_{\rm odd}`，故 `50%` 被抽稀链构成**单一巨连通分量**（不具备面不交性）。
> 2. 判死 `[NG]` **在 `H_{\rm even}` 因子图（无穷 `ℤ⁴` 度 `D_H = 48`）上直接做超级自旋因子级 KP 展开**：KP 要求 `\|\delta_H\| < 1/(49e) = 0.00751`，而即便精确 `L^2` RMS 范数 `\|\delta_H\|_2` 在 `\beta_0 = 0.50` 也已达 `0.0992`（超限 `13×`，`L^\infty` 范数达 `277`），在 `\beta_0 = 1.00` 达 `1.5024`。
> 3. 判死 `[NG]` **裸四色 `{0,1}⁴` 块图（`D = 24`）上的成对块 Knabe**：即使在最乐观并行链 HGR 极限（忽略 12 面重数），`24 u_{1/2}(\beta_0) < 1` 在 `\beta_0 = 0.1669` 即失效。
> 4. 判死 `[NG]` **碎裂图 `G_{\rm shat}`（`D_{\rm bent} = 40`）上的成对块 Knabe 用于突破 `0.655`**：即使在最乐观 HGR 并行链极限（忽略 `8–24×` 弯曲面重数），`40 u_{1/2}(4 u_{1/2}^2) < 1` 仅达 **`\beta_0 = 0.6434`**（严格低于 `C2ATTACK-61` TG 的 `0.6550`；对比 `4D U(1)` 于 `0.3203` 失效）。

# Pillar 2 Phase 7（第 438 轮）：全 `ℤ⁴` 四色 `{0,1}⁴` 彩虹超立方体划分定理与碎裂块 `L^2` Knabe / 超级自旋 KP 彻底审计

---

## §0 核心结构发现与诚实决断（三行定性）

1. **全 `ℤ⁴` 四色 `{0,1}⁴` 彩虹超立方体划分定理（Task 7A, Lean 4 `[T]`）**：
   发现并由 Lean 4 机检了 4D 超立方格 `ℤ⁴` 的一个完美 4 色分解：全部链按 `25% × 4` 分为 `(H_{\rm even}, H_{\rm odd}, H'_{\rm even}, H'_{\rm odd})`（每色内部 **100% 面不交**），而全部 `1×1` plaquette 按 **50% / 50%** 分为 `50%` 单色纯内部面（每色 `12.5%`）与 `50%` **四色彩虹桥接面**（每个面恰含 `4` 种颜色各 **`1`** 条链！）。该定理一次性确立：(a) `50%` `S_{\rm all-H4}` 不面不交（`[NG]`）；(b) 任选 `1` 色即可 `100%` 碎裂其余 `3` 色；(c) 全局 `{0,1}⁴`-块 Glauber 动力学色数由裸单链 `g = 8` 精确减半至 **`g = 4`**（配合勾股无损伸缩恒等式 `four_color_pythagorean_telescoping`）。
2. **精确无穷 `ℤ⁴` 图不变量与四条不交块路线的彻底判死（Task 7B–7C, `[NG]`）**：
   消除 `4^4` 周期折返混叠后，在无穷 `ℤ⁴` 上精确测定 `S_{\rm even-H4}` 的交互图不变量：`H_{\rm even}` 触 `24` 存活块、因子重叠度 **`D_H = 48`**；存活 `H_{\rm odd}` 块的弯曲面邻居度 **`D_{\rm bent} = 40`**（`24×8 + 16×24 = 576` 次入射），`H'_Y` 为 `16`（`8×12 + 8×24 = 288` 次）。定量审计诚实判死全部三条碎裂块直接展开路线：因子级 KP（`\|\delta_H\|_2 = 0.099 > 0.0075` 于 `0.50`）、裸四色成对块 Knabe（`D=24 \implies 0.1669`）、以及碎裂 `G_{\rm shat}` 成对块 Knabe（`D=40 \implies 0.6434`，即便乐观 HGR 极限亦 `< 0.6550`）。
3. **跨第 435–438 轮（Phases 4–7）的根本结构定论**：
   凡是在**互不重叠大块**上做 `k=1` 边级/因子级局部判据的方案，均因 4D 块表面邻居度暴增（`D = 24, 40, 48`）而将上限压死在 `\beta_0 \le 0.65–0.82`。能突破 `\beta_0 > 1.0` 的唯二存活主线被精确锁定为：(1) **IR 侧**：重叠块 `Q_k` 加权 Knabe（阈值 `9.1335/(k+2)^2 \to 0` 克服表面积度壁垒！）+ `C_3 / H_4^{\rm TG}` Schur 补（`C2ATTACK-62/63`）；(2) **UV 侧**：`RG-WEAK` Phase 7/8 软涂抹多尺度 RG 向下压缩 `\beta_{\rm UV}`，同时体块无外场 `{0,1}^4` 积木已由第 436 轮 `Z_2`-奇偶 6j 引擎零-MC 认证至 `2.06–2.48`！

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 7 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_shattered_block_cert.py" -MaxMB 512 -TimeoutSec 180` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.064000 GB`, `peak=56 MB / 512 MB`, `elapsed=13.7 s` (Py `10.42 s`), `verdict=OK`, exit `0` | 4 色彩虹划分、无穷 `ℤ⁴` `G_{\rm shat}`、`{(1,1,2,2)}` 规范选择律全断言通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\ShatteredBlockGap.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 7 条定理仅依赖 `[propext, Classical.choice, Quot.sound]`（`phase7_infinite_z4_graph_counts` 仅 `[propext]`） |

---

## §2 Task 7A：四色 `{0,1}⁴` 彩虹超立方体划分与 50% `S_{\rm all-H4}` 审计

在周期 `4^4`（[p2_shattered_block_cert.py](file:///d:/Dev/math/research/c2attack/p2_shattered_block_cert.py#L22-L130)）与全无穷 `ℤ⁴`（[ShatteredBlockGap.lean](file:///d:/Dev/math/lean/Pillar2/ShatteredBlockGap.lean#L54-L185)）上零例外证得：
- **四色链划分**：每条链 `(e, \mu)` 唯一归属 `0: H_{\rm even}`、`1: H_{\rm odd}`、`2: H'_{\rm even}`、`3: H'_{\rm odd}`（`4^4` 上各 `256` 条，精确 `25% × 4`），且每色内部 100% 面不交；
- **面色多重集**：`{(0,0,0,0): 192, (1,1,1,1): 192, (2,2,2,2): 192, (3,3,3,3): 192, (0,1,2,3): 768}` —— **`50%` 纯内部面 + `50%` 四色彩虹面**；
- **50% `S_{\rm all-H4} = H_{\rm even} \cup H_{\rm odd}` 诚实判死 `[NG]`**：因全部 `768` 个彩虹面均同时包含颜色 `0` 与颜色 `1` 的链，被抽稀的 `512` 条链形成 **`1` 个巨连通分量**，无法因子化为有限块积分（尽管其余 `50%` 存活补集 `H'_{\rm even} \cup H'_{\rm odd}` 在裸面层碎裂为 `16` 个独立 `{0,1}⁴` 块）。

---

## §3 Task 7B–7C：无穷 `ℤ⁴` `G_{\rm shat}` 不变量、超级自旋 KP 与块级 `L^2` Knabe 审计（`SU(2)` vs `4D U(1)`）

### §3.1 无穷 `ℤ⁴` 精确拓扑不变量（无折返混叠，`[T]`）

| 对象 | 精确无穷 `ℤ⁴` 计数 | 说明 |
|---|---|---|
| 单块 `H_{\rm even}` 触碰的存活 `{0,1}⁴` 块 | **`24`**（`8 H_{\rm odd} + 8 H'_{\rm even} + 8 H'_{\rm odd}`） | 每对恰共享 `12` 个彩虹桥接面（`24 \times 12 = 288 = 96 \times 3`） |
| 存活 `H_{\rm odd}` 块的弯曲面邻居（`A=2`） | **`D_{\rm bent} = 40`**（`24` 个重数 `8` + `16` 个重数 `24`，共 `576` 次） | 触碰 `8` 块 `H_{\rm even}`（`96` 条不同抽稀链）、`112` 个 `O(u^5)` 邻居 |
| 存活 `H'_Y` 块的弯曲面邻居（`A=2`） | **`D_{\rm bent} = 16`**（`8` 个重数 `12` + `8` 个重数 `24`，共 `288` 次） | 触碰 `8` 块 `H_{\rm even}`（`32` 条不同抽稀链）、`112` 个 `O(u^5)` 邻居 |
| `H_{\rm even}` 因子图重叠度 `D_H` | **`48`** 个其他 `H_{\rm even}` 块 | 因子 KP 阈值 `1/((D_H+1)e) = 0.00751` |
| 单弯曲双面 `(B_i B_j^\dagger)` 块链分布 | **`{(1, 1, 2, 2)}`**（`1` 链在 `H_{\rm odd,1}`、`1` 链在 `H_{\rm odd,2}`、`2` 在 `H'_1`、`2` 在 `H'_2`） | 严格触发规范零均值选择律 `\mathbb{E}_{\mu_B^0}[U_f] \equiv 0 \implies` 单个 `A=2` 弯曲面均值为 `0`！ |

### §3.2 超级自旋因子范数 & 成对块 Knabe 诚实定量表（`SU(2)` vs `4D U(1)`）

汇总 [p2_shattered_block_cert.py](file:///d:/Dev/math/research/c2attack/p2_shattered_block_cert.py#L284-L430) 的逐点精确零-MC 审计：

| `\beta_0` | `SU(2)` 单链 `\|\delta_e\|_2` | `SU(2)` 整块 `\|\delta_H\|_2` (`KP < 0.00751`!) | `4D U(1)` `\|\delta_H\|_2` | 裸四色 `24\rho` (`<1` 才过) | 碎裂 `SU(2)` `40\rho_{\rm 1bent}` (`<1` 才过) | 碎裂 `4D U(1)` `40\rho_{\rm 1bent}` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.40` | — | — | — | `2.384` (`[NG]`) | **`0.395 < 1`** | `1.537` (`[NG]`) |
| `0.50` | `0.0175` | `0.0992` (`13×` 超 KP!) | `0.967` | `2.969` (`[NG]`) | **`0.612 < 1`** | `2.348` (`[NG]`) |
| `0.65` | `0.0728` | `0.4292` (`\|\delta_H\|_\infty=9.3e3`) | `2.13` | `3.833` (`[NG]`) | `1.020` (**刚超 1!**) | `3.801` (`[NG]`) |
| `0.80` | `0.1217` | `0.7750` | `5.61` | `4.67` | `1.52` | `5.46` |
| `1.00` | `0.1939` | `1.5024` | `32.3` | `5.765` | `2.303` | `7.816` |
| `1.50` | `0.4124` | `12.304` | `1.25 \times 10^4` | — | — | — |
| `2.00` | `0.6713` | `384.77` | `4.75 \times 10^6` | — | — | — |

**精确 HGR 乐观上限**：裸四色 `{0,1}⁴`（`D=24`）仅 **`\beta_{\max} = 0.1669`**；碎裂 `G_{\rm shat}`（`D_{\rm bent}=40`）在完全忽略 `8–24×` 弯曲面重数的最乐观 HGR 极限下亦仅达 **`\beta_{\max} = 0.6434`**（`4D U(1)` 为 `0.3203`），严格低于 `C2ATTACK-61` TG 的 `0.6550`。

### §3.3 第 435–438 轮（Phases 4–7）不交抽稀全路线总台账

| 路线 | 轮次 | 4D `SU(2)` 诚实上限 | 4D `U(1)` 酸试 | 裁定 |
|---|---|---:|---:|---|
| 裸 1P Knabe（`C2ATTACK-61`） | 既往 | `0.6350` Full / `0.6550` TG | `< 0.45` | **`[T]` 已认证** |
| BCC 8-链星抽稀 1P Knabe（`6 -> 4`） | Phase 4 | 粗 Dobrushin `0.24` / 物理 `~0.80–0.82` | `0.41` | 物理上限 `0.82`（不达 `1.20`） |
| 自由边界 `{0,1}⁴` `Z_2`-奇偶 6j 自旋泡沫 | Phase 5 | **`2.0601` (`10%`) / `2.4822` (`100%`)** | **`0.7760`** | **`[T]` 零-MC 体块突破** |
| `b=2` 1-骨架抽稀（`87.5%` 连通体块）KP | Phase 6 | `0.0154` rig / `0.271` sharp（`<` 裸 OS） | `0.088` | **`[NG]` 判死** |
| 50% `S_{\rm all-H4}` 顶点划分抽稀 | Phase 7 | `1` 巨连通分量（不面不交） | — | **`[NG]` 判死** |
| `S_{\rm even-H4}` 因子级 KP（`D_H=48`） | Phase 7 | `< 0.50`（`0.50` 即超 `13×`） | `< 0.25` | **`[NG]` 判死** |
| `S_{\rm even-H4}` 成对块 Knabe（`D=40`） | Phase 7 | `0.6434`（乐观 HGR 极限） | `0.3203` | **`[NG]` 判死（`< 0.655`）** |
| **唯一双活主线（`\beta_0 > 1.0`）** | **Phases 1–7** | **IR 重叠 `Q_k` 加权 Knabe (`9.1335/(k+2)^2`) + `C_3/H_4^{\rm TG}` Schur 补 ⟷ UV `RG-WEAK` Phase 7/8 软涂抹** | **均通过** | **主攻方向锁定！** |

---

## §4 Lean 4 机检模块 `lean/Pillar2/ShatteredBlockGap.lean`（7 条新 `0 sorry` 定理，Pillar 2 累计 52 条）

全部 7 条定理位于 [ShatteredBlockGap.lean](file:///d:/Dev/math/lean/Pillar2/ShatteredBlockGap.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 定理名 | 行号 | 数学内容 | 依赖公理（`#print axioms` 实测） |
|---|---:|---|---|
| `rainbow_four_color_pure_same` | L99–120 | 全 `ℤ⁴` 纯 plaquette（`p\mu \equiv p\nu \pmod 2`）4 条链同色 | `[propext, Classical.choice, Quot.sound]` |
| `rainbow_four_color_mixed_distinct` | L125–183 | 全 `ℤ⁴` 混合 plaquette（`p\mu \not\equiv p\nu \pmod 2`）4 条链恰取遍四色 `(0,1,2,3)` | `[propext, Classical.choice, Quot.sound]` |
| `block_knabe_d_regular_lb` | L193–204 | `D`-正则块图成对 Knabe 谱隙下界 `1 - D \cdot \rho \le \lambda` | `[propext, Classical.choice, Quot.sound]` |
| `block_knabe_positivity_iff` | L208–210 | 精确正隙充要判据 `1 - D \cdot \rho > 0 \iff D \cdot \rho < 1` | `[propext, Classical.choice, Quot.sound]` |
| `four_color_pythagorean_telescoping` | L221–236 | 四色全局块投影 `E_0 E_1 E_2 E_3` 精确无损勾股范数伸缩恒等式 | `[propext, Classical.choice, Quot.sound]` |
| `gauge_zero_mean_bent_loop_factor` | L244–246 | 积测度下由单链局域规范零均值推出的弯曲面零均值消除律 | `[propext, Classical.choice, Quot.sound]` |
| `phase7_infinite_z4_graph_counts` | L258–267 | 无穷 `ℤ⁴` `G_{\rm shat}` 精确度计数（`24, 40, 16, 576, 288`）与 `4^4` 彩虹计数 | `[propext]` |

---

## §5 五模型试金石表（`AGENTS.md §6` + 4D `U(1)` 必测酸试）

| 模型 | 四色 `{0,1}⁴` 彩虹划分与 `g=4` 勾股伸缩 | 碎裂 `G_{\rm shat}` 块 Knabe & 超级自旋 KP | 物理一致性判定 |
|---|---|---|---|
| **1. 4D 自由 Maxwell 场** | 几何划分成立，`g=4` 恒等式恒真，但 `\rho \to 1` 不产正隙 | `\|\delta_H\| \to \infty`, `D\rho \to \infty`，无正隙 | **通过** |
| **2. 4D 紧凑 `U(1)`（酸测试）** | `g=4` 几何划分成立 | `\|\delta_H\|_2 = 0.967`（`0.50`）、`32.3`（`1.00`）；`40\rho_{\rm 1bent} = 1` 于 **`0.3203`**（远低于 `1.01`） | **通过（`SU(2)` 较 `U(1)` 呈 `2×` 清晰分离）** |
| **3. 2D 纯 Yang–Mills** | 退化为 2 色棋盘 `1×1` 方块划分，零混合桥接增生 | 精确可解 | **通过** |
| **4. 单 Plaquette / 单 `{0,1}⁴` 块** | 每色内部即为完全独立的单 `{0,1}⁴` 块 | 单块内自由边界 `Z_2`-奇偶 6j 精确至 `2.06` | **通过** |
| **5. 4D 纯 `SU(2)`** | `g=4` 全局块 Glauber 色数减半 + 勾股无损伸缩 `[T]` 确立 | 证明一切不交块 `k=1` 边级/因子级局部展开皆卡在 `D=24/40/48` 壁垒（`\le 0.643`），彻底清场并锁定重叠 `Q_k` 加权 Knabe + `RG-WEAK` 双活主线 | **诚实清场，零伪桥** |
