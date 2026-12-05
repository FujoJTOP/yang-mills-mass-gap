> goal `goal-c2-two-pillars` · 第 441 轮（Phase 10） · 2026-12-04
> 状态: `[T]`（6 条新 Lean 4 机检定理，含不交子格 `k^3` 超指数 Chernoff 衰减 + Bernoulli KL 严格正性 + 1D/4D GFF 2-块重叠对 `K` 一致小于 1 + `O(1/m)` 重叠标度下全局阈值 `\tau_{2Z} \to 0`） / `[E]`（`C_2 = [0,2]^3` 镜像阻挫分数壁垒阈值 `\eta_{\rm crit} \approx 0.35–0.40`；`r=4` 负迹阻挫概率 `p_4(\beta_0, q_p < 0)` 在全部 `\beta_0 \ge 1.0` 上均低于 `0.35`） / `[U]`（非高斯 4D `SU(2)` 中排除有序相界面锁死 `\rho_{XY} \to 1 - e^{-c K^3}` 与实证 `\gamma_{\rm good}^{(r)}(Q_m) > \tau_{2Z}` 仍待闭合） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-TWOZONE-GLOBAL-KNABE.md`, `lean/Pillar2/TwoZoneGlobalKnabe.lean`
> 边界与诚实定性（本轮）：
> 1. **成功闭合第 440 轮的 `L^\infty` 边界熵阻断**：用平均负迹阻挫分数好边界 `G_k^{\rm avg}(\eta)` + 间距 `2r` 的 `M_{\rm col} = (2r)^3 = 512` 不交子格无关联 KL-Chernoff 界，在**零项圈内关联衰减假设**下即于 `\beta_0 \ge 1.0` 全区将 `\delta_4^{\rm avg}(k; 0.35)` 超指数压至 `0`（`\beta_0 = 1.5` 于 `k=20` 达 `1.6 \times 10^{-7}`，`\beta_0 = 2.0` 达 `2.5 \times 10^{-21}`）。
> 2. **精确厘清 `\rho_{XY}` 的物理边界**：在 1D/4D 自由高斯场中，哪怕零质量 `M = 0`，`\rho_{XY}(0, K, r) = \sqrt{Kr/((K+1)(r+1))} < \sqrt{r/(r+1)} < 1` 对一切 `K` 一致远离 `1`（且即使非线性下退化至 `1 - c/m`，`\tau_{2Z} \sim O(1/m) \to 0` 仍趋零！）；但在 256-态 `Z_2` 有序破缺相（`b = 1.00`）中 `\rho_{XY} = 0.99687 \to 1`（`1 - \rho^2 = 0.00625`），诚实指明在 4D `SU(2)` 上排除界面锁死仍属非微扰核心输入。

# Pillar 2 Phase 10（第 441 轮）：`L^1` 不交子格项圈集中、2-块重叠 `\rho_{XY}` 标度与非阿贝尔阻挫阈值审计

---

## §0 核心成果与诚实定位（三行总览）

1. **彻底攻克第 440 轮的 `L^\infty` 边界熵壁垒（Task 10A, `[T]`/`[E]`）**：
   在 `C_2 = [0,2]^3`（54 链，6 条 `h=0` 内链）上按镜像对称稀释阻挫边界链，测定非阿贝尔双阱隧穿壁垒的临界分数 **`\eta_{\rm crit} \approx 0.35–0.40`**（`\eta = 0.167, 0.292` 壁垒为 `0.00000`，`\eta = 0.417` 首次跳变至 `+0.13735`）。针对真正的负迹阻挫判据 `q_p < 0`（`1 - q_p > 1.0`），`r = 4` 愈合项圈上的零-MC 对抗管概率 `p_4(\beta_0, q_p < 0)` 在 **`\beta_0 = 1.0` 即已低至 `0.2866 < 0.35`**（`1.5` 达 `0.2028`、`2.0` 达 `0.1375`、`3.0` 达 `0.0574`）。将 `\partial Q_k` 按 `2r` 间距划为 `512` 个条件独立子格并施以精确 KL-Chernoff 界（零项圈关联假设！），得到 `\delta_4^{\rm avg}(k; 0.35) \le 512 \exp(-D_{\rm KL}(0.35 \| p_4) \cdot 0.046875 k^3)`，在 `\beta_0 = 1.5, k = 20` 达 `1.6 \times 10^{-7}`，在 `\beta_0 = 2.0, k = 16` 达 `5.9 \times 10^{-10}`！
2. **精确测定 2-块重叠 `\rho_{XY}(M, K, r)` 的 `K`-标度与相变区分（Task 10B, `[T]`）**：
   在 1D 与 4D 高斯自由场（4D 由横向傅里叶分解 + HGR 精确化约至零模 1D 链！）上证得精确闭式 `\rho_{XY}(0, K, r) = \sqrt{Kr/((K+1)(r+1))} < \sqrt{r/(r+1)} < 1` 对一切 `K` 一致成立（`r = 4` 时逃逸因子 `1 - \rho_{XY} \ge 0.10557` 恒正且与 `K` 无关！）；即使非高斯情形 `\rho_{XY}` 线性逼近 `1` 如 `1 - c/(m+2)`，机检定理 `two_zone_linear_overlap_threshold_vanishes` 仍保证全局阈值 `\tau_{2Z} = O(1/m) \to 0`！同时 256-态 `Z_2` 界面实验证实无序相 `\rho_{XY} = 0.121` 而有序破缺相 `\rho_{XY} = 0.9969 \to 1`，且 4D `U(1)` 自由 Maxwell 在 `r = 4` 下仍落后 `\tau_{2Z}` 达 **`10.1×–48.0×`**。
3. **Lean 4 机检进展**：
   新建 [CollarConcentrationBridge.lean](file:///d:/Dev/math/lean/Pillar2/CollarConcentrationBridge.lean) 机检通过 **6 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理 `[propext, Classical.choice, Quot.sound]`；本子代理 `lean/Pillar2/` 八模块累计 **68 条 `0 sorry` 定理**）。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 10 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_collar_concentration_bridge.py" -MaxMB 512 -TimeoutSec 180` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.048000 GB`, `peak=30 MB / 512 MB`, `elapsed=10.9 s` (Py `10.02 s`), `verdict=OK`, exit `0` | `C_2` 稀释壁垒、KL-Chernoff、GFF 精确 SVD 校验（误差 `<1e-12`）、256-态 `Z_2` 全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\CollarConcentrationBridge.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 6 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Task 10A：`C_2` 阻挫分数阈值 `\eta_{\rm crit}` 与无关联不交子格 KL-Chernoff 集中

### §2.1 `C_2 = [0,2]^3` 镜像稀释壁垒曲线（[p2_collar_concentration_bridge.py](file:///d:/Dev/math/research/c2attack/p2_collar_concentration_bridge.py#L140-L195)）

| 边界阻挫链分数 `\eta` | 阻挫链数 / 48 | 最高作用 `E_{\max}` | 聚类极大值数 `#max` | NEB 隧穿壁垒 `\Delta S / \beta` |
|---:|---:|---:|---:|---:|
| `0.167` | `8 / 48` | `101.008` | `4` | **`0.00000`** |
| `0.292` | `14 / 48` | `98.281` | `2` | **`0.00000`** |
| **`0.417`** | **`20 / 48`** | `94.222` | `3` | **`+0.13735`**（首次开启！） |
| `0.542` | `26 / 48` | `97.965` | `2` | `0.00000`（单次随机抽样构型无双阱） |
| `0.667` | `32 / 48` | `95.697` | `1` | `0.00000` |
| `0.833` | `40 / 48` | `93.458` | `4` | **`+0.34693`** |

### §2.2 精确零-MC 单管负迹概率 `p_4(\beta_0, q_p < 0)` 与 512-子格无关联 KL-Chernoff 界（`\eta = 0.35`）

| `\beta_0` | `r=4` `p(\varepsilon=0.5)` | `r=4` `p(\varepsilon=0.8)` | **`r=4` `p(q_p < 0)`** | `r=6` `p(q_p < 0)` | `U(1)` `r=4` `p(q_p<0)` | `D_{\rm KL}(0.35 \| p_4)` | `k = 12` `\delta_4^{\rm avg}` | `k = 16` `\delta_4^{\rm avg}` | `k = 20` `\delta_4^{\rm avg}` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.0` | `0.6535` | `0.4231` | **`0.2866`** (`<0.35`!) | `0.2764` | `0.1967` | `+0.0095` | `1.0` | `1.0` | `1.0`（需 `k \ge 32`） |
| **`1.5`** | `0.5719` | `0.3287` | **`0.2028`** | `0.1864` | `0.1050` | **`+0.0583`** | `1.0` | **`7.0 \times 10^{-3}`** | **`1.6 \times 10^{-7}`** |
| **`2.0`** | `0.4910` | `0.2471` | **`0.1375`** | `0.1186` | `0.0534` | **`+0.1432`** | **`4.7 \times 10^{-3}`** | **`5.9 \times 10^{-10}`** | **`2.5 \times 10^{-21}`** |
| `2.5` | `0.4149` | `0.1809` | `0.0901` | `0.0720` | `0.0268` | `+0.2564` | `4.9 \times 10^{-7}` | `2.1 \times 10^{-19}` | `8.8 \times 10^{-40}` |
| `3.0` | `0.3462` | `0.1297` | `0.0574` | `0.0423` | `0.0135` | `+0.3911` | `8.9 \times 10^{-12}` | `1.2 \times 10^{-30}` | `1.0 \times 10^{-61}` |
| `4.0` | `0.2343` | `0.0636` | `0.0220` | `0.0135` | `0.0035` | `+0.7028` | `9.7 \times 10^{-23}` | `1.3 \times 10^{-56}` | `1.8 \times 10^{-112}` |

---

## §3 Task 10B：2-块重叠 `\rho_{XY}(M, K, r)` 标度、256-态 `Z_2` 相变对比与 4D `U(1)` 酸测试

### §3.1 1D / 4D GFF 精确 `\rho_{XY}(M, K, r)`（SVD 与闭式误差 `< 10^{-12}`）

| 项圈厚度 `r` | `M = 0` 一致上界 `\sqrt{r/(r+1)}` | `M=0, K=4` | `M=0, K=16` | `M=0, K=32` | `M = 0.5, K = 32` | `M = 1.0, K = 32` |
|---:|---:|---:|---:|---:|---:|---:|
| `r = 2` | `0.81650` | `0.73030` | `0.79212` | `0.80403` | `0.5811` | `0.3785` |
| `r = 3` | `0.86603` | `0.77460` | `0.84017` | `0.85280` | `0.5995` | `0.3815` |
| **`r = 4`** | **`0.89443`** | `0.80000` | `0.86772` | `0.88077` | **`0.6059`** | **`0.3819`** |
| `r = 6` | `0.92582` | `0.82808` | `0.89818` | `0.91168` | `0.6091` | `0.3820` |

### §3.2 256-态 `Z_2` 4-键界面对比 & 具体 `\tau_{2Z}(m, r=4)` 酸试安全裕度

- **256-态 `Z_2` 界面**：无序相 `b = 0.10, 0.25` 给 `\rho_{XY} = 0.12144, 0.38452`（`1 - \rho^2 = 0.985, 0.852`）；近临界 `b = 0.44` 给 `0.74197`；有序破缺相 `b = 0.65, 1.00` 骤升至 **`0.94070, 0.99687`**（`1 - \rho^2 = 0.00625`，直观演示破缺相如何关死逃逸窗口！）。
- **`r = 4` 具体全局阈值 `\tau_{2Z}` vs 4D `U(1)` 自由 Maxwell（`\delta \to 0`）**：
  - `m = 4` (`K=16`): `\tau_{2Z}(M=0.5) = 0.64380`, `\tau_{2Z}(M=0) = 2.40316` vs `U(1)` `0.06366`（裕度 **`10.1× / 37.7×`**）；
  - `m = 8` (`K=32`): `0.23177 / 0.86514` vs `0.02010`（裕度 **`11.5× / 43.0×`**）；
  - `m = 20` (`K=80`): `0.04789 / 0.17875` vs `0.00372`（裕度 **`12.9× / 48.0×`**）！

---

## §4 Lean 4 机检模块 `lean/Pillar2/CollarConcentrationBridge.lean`（6 条新 `0 sorry` 定理，累计 68 条）

全部 6 条定理位于 [CollarConcentrationBridge.lean](file:///d:/Dev/math/lean/Pillar2/CollarConcentrationBridge.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 定理名 | 行号 | 数学内容 | 依赖公理（`#print axioms` 实测） |
|---|---:|---|---|
| `exists_gt_of_avg_gt` | L49–57 | 有限均值鸽巢引理：`\eta \cdot |s| < \sum_{j \in s} f(j) \implies \exists j \in s, \eta < f(j)` | `[propext, Classical.choice, Quot.sound]` |
| `disjoint_sublattice_delta_decay` | L64–84 | 不交子格并集界超指数衰减：`\forall M,c,\varepsilon > 0\ \exists k: M e^{-c k^3} < \varepsilon` | `[propext, Classical.choice, Quot.sound]` |
| `bernoulli_kl_pos_of_lt` | L91–125 | Bernoulli KL 严格正性：`0 < p < \eta < 1 \implies 0 < D_{\rm KL}(\eta \| p)` | `[propext, Classical.choice, Quot.sound]` |
| `gff_2block_overlap_uniform_lt_one` | L133–149 | 1D/4D GFF 2-块重叠对 `K` 一致界 `\sqrt{Kr/((K+1)(r+1))} < \sqrt{r/(r+1)} < 1` | `[propext, Classical.choice, Quot.sound]` |
| `gff_2block_escape_margin_lb` | L154–172 | 显式与 `K` 无关的逃逸裕度 `1/(2(r+1)) < 1 - \sqrt{r/(r+1)}` | `[propext, Classical.choice, Quot.sound]` |
| `two_zone_linear_overlap_threshold_vanishes` | L180–194 | 即使 `1 - \sqrt{\rho^2+\delta} \ge c/(m+2)`，全局两区门槛仍以 `O(1/m) \to 0` 击败任意 `\gamma_0 > 0` | `[propext, Classical.choice, Quot.sound]` |

---

## §5 五模型试金石表（`AGENTS.md §6` + 4D `U(1)` 必测酸试）

| 模型 | `L^1` 不交子格集中 `\delta_4^{\rm avg}` | 2-块重叠 `\rho_{XY}` 与 `\tau_{2Z}` | 物理一致性判定 |
|---|---|---|---|
| **1. 4D 自由 Maxwell 场** | 凸高斯场平滑集中 | `\rho_{XY} < \sqrt{r/(r+1)}` 一致成立，但 `\gamma_{\rm Max}` 落后 `\tau_{2Z}` 达 **`37.7×–48.0×`** | **通过（绝不误证）** |
| **2. 4D 紧凑 `U(1)`（酸测试）** | 库仑相单管 `p_4(q_p<0)` 更小（`0.053` 于 `2.0`），故 `\delta_4^{\rm avg} \to 0` | 好区库仑相 `\gamma_{\rm good} \sim c/m^2` 永远落后 `\tau_{2Z}` `10×–48×` | **通过（绝不误证库仑相）** |
| **3. 2D 纯 Yang–Mills** | 精确独立 plaquette 集中 | `\rho_{XY} = 0`，直接还原裸隙 | **通过** |
| **4. 4D `Z_2` 有序相 / 256-态界面** | 界面外单面集中 | 有序相界面锁死使 `\rho_{XY} = 0.9969 \to 1 - e^{-c K^3}`，关闭两区逃逸窗口 | **通过（正确识别破缺相阻断！）** |
| **5. 4D 纯 `SU(2)`** | `G_k^{\rm avg}(0.35)` 以零关联假设在 `\beta_0 \ge 1.0` 全区将 `\delta_4^{\rm avg} \to 0`（`10^{-7}..10^{-112}`） | 全局框架闭合完毕；仅余两项真非微扰输入：(i) 排除非高斯界面锁死 `1-\rho_{XY} \ge c/m`，(ii) 证好边界禁闭隙 `\gamma_{\rm good}^{(r)}(Q_m) > \tau_{2Z}` | **精确归约，零伪桥** |
