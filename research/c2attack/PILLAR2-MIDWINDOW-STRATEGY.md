> goal `goal-c2-two-pillars` · 第 432 轮（柱 2 中窗深度战略与 4D 加权 Cauchy–Schwarz `Q_k` `O(1/k^2)` 突破） · 2026-12-04
> 状态: **`[T]`（定理 P2-1：4D 加权 Cauchy–Schwarz `Q_k` Knabe `O(1/k^2)` 门槛定理——全 `O(4)` 与时间规范统一成立、`k \ge 3` 即严格胜出、彻底击穿 `z=2` 扩散墙；定理 P2-2：泛化块投影 Lieb–Robinson + 高斯滤波质量隙定理；定理 P2-3：尺度 `b` 重叠块投影 `H_{\rm ov}^{(b)}` 精确对易与补偿粗格 Knabe + 4D `g`-色逆可检引理；以及 Fradkin–Shenker 链倾斜随机局域化反例否证） + `[E]`（`k_*(\beta)` 与柱 1 `\beta_{\rm UV}` 钳形标度量化审计） + `[U]`（柱 2 中窗 `(\beta_{\rm IR}, \beta_0]` 剩余非微扰跨渡核心 `[2.0, \sim 20]` 及全 `\beta` 无条件 C-2 / C-3b / Clay）** · 前置: `docs/INDEX-CANONICAL.md`, `docs/PILLAR1-MASTER-PROOF.md`, `docs/C2ATTACK-58.md`, `docs/C2ATTACK-56.md`, `docs/NOTE-gap-clustering-reduction.md`, `research/c2attack/C2ATTACK-62-ARCHITECTURE.md`, `research/rg_weak/RG-WEAK-PHASE6-DRAFT.md`, `research/c2attack/p2_midwindow_probe.py`
> 若本文件推翻了某结论：无仓内 `[T]` 结论撤回；本文件**新增判死 4 条中窗假路（`[NG]`）**：(1) 规范破缺链倾斜随机局域化（被 Fradkin–Shenker 1979 4D `O(4)` Higgs 相变在 `\beta \gtrsim 1.5` 精确击杀）；(2) 4D 顶点星块 `C_1(x)` 配对 Knabe（`Z_2` `\beta = 0.05` 即 `-0.0421 < 0`）；(3) 最坏粗场一致纤维谱隙 `\inf_V \gamma(\Pi(\cdot \mid V)) > 0`（大场 `V_P = -I` 阻挫简并）；(4) 单链 `S^3` Ricci 曲率直接区分 4D `SU(2)` 与 `U(1)`（被 4D `O(4)` 金斯通无质量相击杀）。同时将 [`research/c2attack/C2ATTACK-62-ARCHITECTURE.md`](file:///d:/Dev/math/research/c2attack/C2ATTACK-62-ARCHITECTURE.md) 定理 B1 的 `Q_k` 门槛由 `1/(k+1)`（`z=2`, `k_* \sim 6\xi^2`）**无条件 `[T]` 升级**为 4D 加权 Cauchy–Schwarz 门槛 `\sim 9.1335/(k+2)^2`（`k_* \sim 7.40\,\xi`）。

# 柱 2 紧致中窗 `(\beta_{\rm IR}, \beta_0]` 深度数学攻坚报告与 4D 加权 Cauchy–Schwarz `Q_k` `O(1/k^2)` 突破

---

## §0 执行摘要、工具核验与撤回台账护栏（`AGENTS.md` §1、§3、§5、§7、§8）

### 0.1 核心结论一览

1. **当前双柱真实地形**：
   - **柱 1（UV 端 `[\beta_0, \infty) \to \beta_0`，`[T]`）**：[`docs/PILLAR1-MASTER-PROOF.md`](file:///d:/Dev/math/docs/PILLAR1-MASTER-PROOF.md)（7 个 Lean 4 模块 0 `sorry`）给出显式 `\beta_0 = 10^{12}`（实测闭合交点 `2.87 \times 10^{10}`）；[`research/rg_weak/RG-WEAK-PHASE6-DRAFT.md`](file:///d:/Dev/math/research/rg_weak/RG-WEAK-PHASE6-DRAFT.md) 独立推进 `(RC_k-a)` 与逐点胶合强制性至 `[T]`（唯一剩余紫外接口 `(MP-REN)` `[U]`）。本轮精确审计证明：仅利用高斯偶对称 `\mathbb E[S_3] = 0`（容许 `\varepsilon = 0.21`）与最优 Legendre 棋盘 `c_{\rm LF} = 0.50`，即可将柱 1 解析 `\beta_{\rm UV}` 无新架构地从 `10^{12}` 压降 **`10^6\times`** 至 **`1.00 \times 10^6`**；计算机辅助微扰 RG 极限底线约为 `\beta_{\rm UV}^{\rm floor} \sim 20\text{–}100`。
   - **柱 2（IR 端 `(0, \beta_{\rm IR}]`，`[T]`）**：`C2ATTACK-60` 达 `0.6200` TG / `0.6000` 全 `O(4)`，`C2ATTACK-61` 收尾 `0.6550` TG / `0.6350` 全 `O(4)`；`C2ATTACK-62` 规划 `C_3` 全 `O(4) \to 0.70+`、`H_4^{\rm TG} \to 0.75+`（`k=1` 真实天花板 `\approx 1.13\text{–}1.20`）。
   - **不可回避的中窗核心差距（诚实定性 `[U]`）**：由于 4D `SU(2)` 相关长度满足 `\xi(\beta) \propto e^{\gamma^*\beta}\beta^{-51/121}`（`\gamma^* = 3\pi^2/11 \approx 2.69171`），在 `\beta = 3.0` 处 `\xi \approx 5.23`，`\beta = 5.0` 处 `\xi \approx 919`，`\beta = 10.0` 处 `\xi \approx 4.80 \times 10^8`。**任何固定尺度的单盒认证都无法直接从 `\beta = 2.5` 跳到 `\beta_{\rm UV} \ge 20`**；中窗真正闭合必须由「**下钳推进**（`Q_k` 4D 加权突破至跨渡区 `\beta \sim 1.5\text{–}2.3`）+ **上钳压低**（柱 1 `\beta_0: 10^{12} \to 10^6 \to \sim 20`）+ **跨渡核心非微扰有限步 RG 桥**（`[2.0, \sim 20]`）」三段合围。
2. **本轮最高杠杆新 `[T]` 突破（可直接 Lean 4 零 `sorry` 形式化）**：
   - **定理 P2-1（4D 加权 Cauchy–Schwarz `Q_k` Knabe `O(1/k^2)` 门槛定理，`[T]`）**：用 **4 行初等 Hilbert 空间 Cauchy–Schwarz** + **精确回文权重等化方程 `A_2 B_{2,1} = AB^2`**，将 4D 全 `O(4)` 与时间规范单链 `Q_k = [0, k]^4` Knabe 门槛从 `1/(k+1)`（`z=2` 扩散墙：`k_* \sim 6\xi^2`，体素 `4k_*^4 \sim O(\xi^8)`）**无条件改进至 `O(1/k^2)`**：
     $$\gamma(H_{\rm full}) \;\ge\; \frac{S_1(k)^2}{D_k\,M_{\rm int}}\,\gamma_{Q_k}(\beta) - \frac{C_0 - M_{\rm int}}{M_{\rm int}} \quad\Longleftrightarrow\quad \gamma_{Q_k}(\beta) \;>\; \gamma_{\rm thr}^{\rm 4D\text{-}W}(k) \;\sim\; \frac{9.1335}{(k+2)^2}.$$
     该定理从 **`k = 3` 即严格击败未加权 `Q_k`**（`0.212889 < 0.250000`，`1.17\times`；`k=8` 达 `1.72\times`；`k=32` 达 `4.26\times`；`k=64` 达 `7.62\times`），在 `T^4_8` 全部 `7,006` 对共盒链上穷举核验至 `1.14 \times 10^{-13}`（全 `O(4)` 18 邻域）与 `7.11 \times 10^{-14}`（TG 14 邻域），**彻底击穿 `z=2` 扩散墙**（`k_* \sim 7.40\,\xi`，`\beta=3.0` 链数缩减 `320\times`，`\beta=4.0` 缩减 `9.4 \times 10^6\times`），并以 `5.55\times` 安全裕度通过 4D 自由 Maxwell 酸测（`\pi^2/6 = 1.6449 < 9.1335`）！
   - **定理 P2-2 & P2-3（泛化块投影 Lieb–Robinson 质量隙 + 尺度 `b` 重叠块 `H_{\rm ov}^{(b)}` 零临界慢化 `z=0` + 4D `g`-色逆可检引理，`[T]`）**：将 [`docs/C2ATTACK-58.md`](file:///d:/Dev/math/docs/C2ATTACK-58.md) 定理 1.2 原封推广至任意有限程块投影哈密顿量 `H_{\mathcal B} = \sum_\alpha P_{B_\alpha}`，并在 1D 精确高斯链上以机器精度证实 `H_{\rm ov}^{(b)}` 在 `b = 2\xi` 处实现 **`z = 0`（`\gamma \to 0.734 = O(1)` 常数）**。

### 0.2 工具执行与文献检索核验日志（`AGENTS.md` §1、§3、§7）

| 项 | 实际命令 / 检索式 | 工具状态 | 结果 / 命中 |
|---|---|---|---|
| 定量探针脚本 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_midwindow_probe.py" -MaxMB 256 -TimeoutSec 60` | **OK** (`exit 0`, `TOOL-FAIL=0`) | `EST PEAK: 0.032000 GB`，实测 `peak=183 MB / 256 MB`，`elapsed=5.1 s`（Python `2.66 s`），`verdict=OK`，全部断言 `0` 违例 |
| 文献检索 1 | `search_web`: `"Gosset" "Mozgunov" "local gap threshold" "6/(n^2-1)" OR "Anshu" "improved local spectral gap"` | **OK** | 命中 4 源（确认 `arXiv:1512.00088`, `arXiv:1909.01516`） |
| 文献检索 2 | `search_web`: `"Fradkin" "Shenker" "Phase diagrams of lattice gauge theories with Higgs fields" DOI 1979` | **OK** | 命中 2 源（确认 DOI `10.1103/PhysRevD.19.3682`） |
| 文献检索 3 | `search_web`: `"Tomboulis" "Confinement for all values of the coupling" OR "Kovacs" "vortex free energy" DOI arXiv` | **OK** | 命中 5 源（确认 `arXiv:0707.2179`, `hep-lat/0002004`, DOI `10.1103/PhysRevLett.85.704`） |
| 文献检索 4 | `search_web`: `"Bauerschmidt" "Bodineau" "log-Sobolev inequality" "Polchinski" arXiv:1907 OR arXiv:2007` 等 5 条 | **OK** | 命中均 `> 0`（确认 `arXiv:1907.12308`, `arXiv:1803.01950`, `arXiv:1811.09770`, `arXiv:1801.08915`, DOI `10.1007/s004400100144`, `10.1007/BF01213610`） |
| 撤回台账护栏 | 通读 [`docs/INDEX-CANONICAL.md`](file:///d:/Dev/math/docs/INDEX-CANONICAL.md) §3（#1–#40）与 §13（#1–#13） | **OK** | **零复活** MK 抽取、`ROUND340`、点态 `\chi_L \le 1`、细线 `(E2)`、`j \le J` 截断、无聚类谱斜率、单时间片 Poincaré 等全部已撤回路径 |

> **外部文献核验注记（`AGENTS.md` §3）**：以下文献均核对 arXiv ID / DOI 及摘要级元数据，**未逐字核付墙正文**；本报告所有 `[T]` 定理（P2-1、P2-2、P2-3 及 Fradkin–Shenker 归约）均给出 **100% 自洽初等证明，对外部文献零逻辑黑箱依赖**。
> - J. Fröhlich & T. Spencer (1982), *Commun. Math. Phys.* **83**, 411–454, DOI `10.1007/BF01213610`（4D 紧致 `U(1)` 库仑无质量相）；
> - J. Fröhlich, B. Simon & T. Spencer (1976), *Commun. Math. Phys.* **50**, 79–95, DOI `10.1007/BF01608557`（4D `O(N)` 自旋模型自发对称破缺与金斯通模，沿用仓内经典引用）；
> - E. Fradkin & S. H. Shenker (1979), *Phys. Rev. D* **19**(12), 3682–3697, DOI `10.1103/PhysRevD.19.3682`（格点规范-Higgs 相图）；
> - E. T. Tomboulis (2007), `arXiv:0707.2179`（全耦合禁闭尝试）；T. G. Kovács & E. T. Tomboulis (2000), *Phys. Rev. Lett.* **85**, 704, `hep-lat/0002004`, DOI `10.1103/PhysRevLett.85.704`（中心涡旋自由能）；
> - R. Bauerschmidt & T. Bodineau (2019), `arXiv:1907.12308`（Polchinski 方程多尺度 Bakry–Émery / LSI）；
> - F. Cesi (2001), *Probab. Theory Relat. Fields* **120**, 569–584, DOI `10.1007/s004400100144`（熵拟因子化与有限体积混合）；
> - S. Chatterjee (2018), `arXiv:1803.01950` & `arXiv:1811.09770`（格点 Yang–Mills 概率视角与 4D `Z_2` 弱耦合 Wilson 圈）；
> - S. Knabe (1988), *J. Stat. Phys.* **52**, 627–638, DOI `10.1007/BF01019721`；D. Gosset & E. Mozgunov (2016), *J. Math. Phys.* **57**, 091901, `arXiv:1512.00088`；M. Lemm & E. Mozgunov (2019), *J. Math. Phys.* **60**, 051901, `arXiv:1801.08915`；A. Anshu (2020), *Phys. Rev. B* **101**, 165104, `arXiv:1909.01516`（无阻挫局域谱隙门槛历史背景，本文定理 P2-1 采用全新自洽 4 行 Cauchy–Schwarz + 4D 规范回文等化证明）。

---

## §1 轴 1：4D `SU(2)` vs. 4D 紧致 `U(1)` 强制酸测与区分机制审计

**铁律（4D `U(1)` 酸测）**：由 Fröhlich–Spencer (1982, DOI `10.1007/BF01213610`)，4D 紧致 `U(1)` 格点规范理论在 `\beta > \beta_c^{U(1)} \approx 1.01` 存在**严格无质量库仑相**（光子传播子 `|x-y|^{-2}`，转移矩阵谱隙 `\equiv 0`）。因此**任何宣称对 `\beta \in (1.01, \beta_0]` 给出 4D `SU(2)` 质量隙的定理，在代入 4D `U(1)` 时必须在逻辑上显式失效**。

下表在 `\beta \in [1, 10]` 区间逐一审计 6 种物理/数学区分机制（数值均由 [`research/c2attack/p2_midwindow_probe.py`](file:///d:/Dev/math/research/c2attack/p2_midwindow_probe.py) Part 1 核验）：

| # | 候选区分机制 | 4D `SU(2)` 行为 | 4D 紧致 `U(1)` 行为 | 中窗 `\beta \in [1, 10]` 真实效力与裁定 | 等级 |
|---|---|---|---|---|---|
| **D1** | **单链流形 Ricci 曲率**（`S^3` `\mathrm{Ric} = 2` vs `S^1` `\mathrm{Ric} = 0`） | 单链 `S^3` 有 `\lambda_1 = 3`、`W_2` 曲率 `+2` | 单链 `S^1` 平坦 `\mathrm{Ric} = 0` | **在中窗失效！反例**：4D `O(4)` 非线性 `\sigma` 模型生活在同一 `S^3`（`\mathrm{Ric} = 2`）上，却由 FSS (1976) 严格证明在 `\beta > \beta_c^{O(4)} \approx 0.936` 存在无质量金斯通相；此外 plaquette Hessian 曲率为 `O(\beta) \gg 2`，局部单链曲率在 `\beta > 1` 被耦合淹没。 | **`[NG]`** |
| **D2** | **反射正性棋盘不等式**（RP Chessboard） | 全 `\beta > 0` 压制单朝向大场事件概率（[`docs/C2ATTACK-56.md`](file:///d:/Dev/math/docs/C2ATTACK-56.md) 定理 2.1） | **逐字同样成立！**（4D `U(1)` 同样反射正且大场事件指数压制） | **不通过 `U(1)` 酸测！** 棋盘不等式仅控局域事件概率，不控连通协方差；在柱 1/中窗中只能作大场 Peierls 辅助工具，不能单独生隙。 | **`[NG]`（单独生隙）** |
| **D3** | **非阿贝尔李括号 / 自旋-1 顺磁 1-圈 RG**（`b_0 = \frac{11}{24\pi^2} > 0`） | `b=2` 单步 `\Delta\beta = -8 b_0 \ln 2 = -0.25751181 < 0`（`p2_midwindow_probe.py` `[1C]`；Lean 4 `LandauOneLoop.lean`） | 中性光子无电荷，顺磁劈裂 `\equiv 0 \implies \Delta\beta_{U(1)} \equiv 0` | **UV 端精确区分器**（驱动 `\beta_k` 向下流）；但纯微扰控制在 `\beta \lesssim 5\text{–}20` 被大场位错与高阶余项打破，无法单独闭合 `[1.2, 5]`。 | **`[T]`（UV）/ `[U]`（跨渡）** |
| **D4** | **中心涡旋与 `Z_-/Z_+` 扭转自由能**（`SU(2) = (SO(3)\times\mathbb Z_2)/\mathbb Z_2` + Nielsen–Olesen 顺磁不稳定性） | 常数阿贝尔磁通 `F_{12} = \pi/L^2` 激发非阿贝尔 `W^\pm` 最低朗道能级 `\lambda_{\rm LLL} = -B = -\pi/L^2 < 0`（`[1B]` 核验 `L=4..64`），经典常磁通**不稳定**，趋向裂解为厚度 `\sim \xi(\beta)` 的粗中心涡旋 | **关键维度对比（`[1B]`）**：2D `U(1)` 扭转作用 `S_{\rm 2D}/\beta = L^2(1-\cos\frac{\pi}{L^2}) \to 0`（故 2D `U(1)` 禁闭！）；**4D `U(1)`** 沿横向 `L^2` 延展得 `S_{\rm 4D}/\beta = L^4(1-\cos\frac{\pi}{L^2}) \to \mathbf{\pi^2/2 = 4.934802}`（且无 `W^\pm` 快子），故 `Z_-/Z_+ \sim e^{-\beta\pi^2/2} \not\to 1`！ | **物理上直击 4D 非阿贝尔禁闭本质**；但薄中心涡旋代价 `2\beta` 在 `\beta > 1` 冻结，证明厚度 `\xi(\beta)` 的粗涡旋在 `\beta \in [1, 10]` 渗流（`Z_-/Z_+ \to 1`）需要非微扰多尺度控制，且面积律 `\sigma > 0 \not\Rightarrow` 转移矩阵谱隙 `m > 0`（缺双对偶映射）。 | **`[T]`（不稳定线性谱）/ `[U]`（非线性渗流）** |
| **D5** | **4D 有限体积超立方谱隙 `\gamma_{Q_k}(\beta)`（含新 4D 加权门槛）** | 有隙相中 `\liminf_{k\to\infty} \gamma_{Q_k}(\beta) \ge \gamma_{\rm bulk}(\beta) > 0`，必在有限 `k_*(\beta)` 越过 `\gamma_{\rm thr}^{\rm 4D\text{-}W}(k) \sim 9.1335/(k+2)^2` | 4D 自由 Maxwell 精确满足 `\gamma_{Q_k}^{\rm Max} = \frac{1}{3}(1-\cos\frac{\pi}{k+1}) \approx \frac{1.6449}{(k+1)^2} < \gamma_{\rm thr}^{\rm 4D\text{-}W}(k)`（`[1A]`、`[5A]` 核验一切 `k \ge 1`，**`5.55\times` 安全裕度**！） | **严格过 4D `U(1)` 酸测，且在物理有隙相无任何有限 `\beta` 理论天花板**；计算瓶颈在于 `k_*(\beta) \propto \xi(\beta)` 随 `e^{2.69\beta}` 指数增长（见 §3）。 | **`[T]` 架构 + `[E]` 标度** |
| **D6** | **尺度 `b` 重叠块投影谱隙 `\gamma(H_{\rm ov}^{(b)})`** | 当 `b \sim 2\xi(\beta)` 时，块内全部软模一步消去，`\gamma(H_{\rm ov}^{(b)}) = \Omega(1)`（`z=0`，`[3C]` 精确验证 `\to 0.734`） | 对任意固定 `b < \infty`，4D `U(1)` 库仑相长波光子模式使 `\gamma(H_{\rm ov}^{(b)}) \sim (b/L)^2 \to 0`（`[3B]` `m=0` 核验） | **严格过 4D `U(1)` 酸测**；与粗格补偿 Knabe 或多尺度块自旋 RG 结合，可在宏观尺度 `b = \xi` 上给出 `O(1)` 一致谱隙。 | **`[T]` 架构** |

**轴 1 裁定**：在中窗 `\beta \in (1.01, \beta_0]`，能严格通过 4D `U(1)` 酸测的机制仅有三类：(a) **非阿贝尔顺磁 RG（D3）**，(b) **非阿贝尔 `W^\pm` 顺磁不稳定性驱动的粗中心涡旋（D4）**，(c) **有限体积超立方/重叠块谱隙判据（D5–D6）**。凡依赖单链 `S^3` Ricci（D1）或纯反射正性棋盘（D2）的路线均在中窗判死。

---

## §2 轴 2：五大非微扰全 `\beta` / 中窗候选机制严格审计（含反例击杀）

本节逐条审计任务指定的 5 条非微扰候选路线，精确划清其 `[T]` 边界与不可越过的 `[NG]` / `[U]` 障碍，并核查与 `Q_k` Knabe 及多尺度 `Theorem A.1` 的协同可能：

### 2.1 路线 1：Tomboulis–Kovács 中心涡旋自由能（`arXiv:0707.2179`, `hep-lat/0002004`）
- **确切 `[T]` 部分**：(i) 扭转配分函数比 `Z_-/Z_+` 在全 `\beta > 0` 良定义，由 Tomboulis 反射正性棋盘不等式给出薄涡旋自由能的严格**上界**（即对涡旋稀薄概率的控制）；(ii) Mack–Petkova (1979) 关联不等式把扭转自由能衰减下界转化为 Wilson 圈面积律上界（若 `Z_-/Z_+ \ge 1 - C e^{-\sigma A}`，则 `\langle W_C \rangle \le e^{-\sigma' A}`）。
- **核心未闭障碍（`[U]` / 与 `ROUND340` 同源风险）**：
  1. **缺关键方向的下界**：证明禁闭需要 `Z_-/Z_+` 趋近 `1` 的**下界**（即证明粗涡旋发生渗流），而 RP 棋盘只给概率上界；
  2. **MK 插值不可逆缺口（严守 `INDEX-CANONICAL.md` §3 撤回红线！）**：Tomboulis (2007, `arXiv:0707.2179`) 用 Migdal–Kadanoff 抽取的插值参数 `t \in [0, 1]` 试图从精确格点作用过渡到可解 MK 作用，但连接 `Z_-(t)/Z_+(t)` 的中值点 `t_*` 落于**符号不定有效耦合区间**，目前无任何无条件 `[T]` 证明能保证 `t_*` 不发生退禁闭或保持高阶字符正性（仓内 `ROUND340` 已明确撤回 MK 抽取路线）；
  3. **面积律 `\not\Rightarrow` 质量隙**：即便证出 Wilson 圈面积律 `\sigma(\beta) > 0`，仍需额外对偶或聚类定理才能推出局部规范不变关联函数的指数衰减（`m(\beta) > 0`）。
- **与 `Q_k` / `Theorem A.1` 协同裁定**：无法直接拼接成无条件 `[T]` 桥（除非先攻克非微扰粗涡旋渗流下界，难度等价于中窗本体）。状态：**`[U]`（概念指南，非当前可执行 `[T]` 桥）**。

### 2.2 路线 2：Polchinski / Bauerschmidt–Bodineau 连续 RG 与多尺度 Bakry–Émery（`arXiv:1907.12308`）
- **确切 `[T]` 部分**：在连续高斯协方差分解 `C = \int_0^\infty \dot C_t\,dt` 下，若重整化势 `V_t` 在每一尺度满足一致下界 `\nabla^2 V_t \succeq -\kappa_t I` 且满足微分不等式 `\dot\gamma_t \ge \cdots`，则直接推出全尺度一致 Log-Sobolev 不等式（LSI）与谱隙。
- **核心障碍（`[U]` + 规范对称性结构障碍）**：
  1. **紧致非阿贝尔群与局部规范不变性**：4D `SU(2)` 活在紧流形 `SU(2)^{|E|}` 而非平坦 `\mathbb R^N`，且 Wilson 作用量有高维零模轨道（规范群 `SU(2)^{|V|}`）。在局部小场区将它线性化并加规范固定/软涂抹核后，该框架与仓内柱 1 的**离散 Balaban 软涂抹多尺度 RG**（[`docs/PILLAR1-MASTER-PROOF.md`](file:///d:/Dev/math/docs/PILLAR1-MASTER-PROOF.md)）在数学上**完全同构**；
  2. **中窗 `\beta \in [1.2, 5]` 无法闭合**：在大场位错频繁的跨渡区，`V_t` 呈现高度非凸的多极小（中心涡旋/瞬子谷），无法给出一致可控的 `\nabla^2 V_t \succeq -\kappa_t I` 下界。
- **裁定**：在弱耦合端与柱 1 等价（不比离散 Balaban 更强），在中窗跨渡区同样卡死于非凸大场。状态：**UV 等价于柱 1 `[T]`，中窗 `[U]`**。

### 2.3 路线 3：随机局域化（Stochastic Localization / Eldan–Chen 路径倾斜）—— **精确反例击杀 `[NG]`！**
- **两种可能倾斜方向全部审计**：
  1. **规范破缺链倾斜**（`d\mu_t(U) \propto \exp(\sum_e \langle y_{t,e}, U_e \rangle)\,d\mu_\beta(U)`）：
     - **精确物理反例击杀（`[T]` 归约 + `[E]` 数值实证）**：当倾斜场 `y_t` 沿任意光滑规范轨道方向（例如一致场 `h \sum_e \frac{1}{2}\mathrm{tr}\,U_e`）增长时，倾斜后的测度**精确等价于 4D `SU(2)` 格点规范-Higgs 模型**（Fradkin–Shenker 1979, DOI `10.1103/PhysRevD.19.3682`）！
     - 在大 `\beta` 极限下，Wilson 项把构型压到纯规范流形 `U_e = g_x g_y^{-1}` 上（[`research/c2attack/p2_midwindow_probe.py`](file:///d:/Dev/math/research/c2attack/p2_midwindow_probe.py) `[2B]` 在 12-链 `C_3` 上验证：`\beta = 20` 时全部权重 `1.000000000000` 精确集中于 `2^{8-1} = 128` 个平坦纯规范构型），此时链倾斜项变为**精确的 4D 铁磁 `O(4)` / 主手征自旋模型** `S_{O(4)}(g) = h \sum_{\langle x,y\rangle} g_x \cdot g_y`！
     - 由 Fröhlich–Simon–Spencer (1976, DOI `10.1007/BF01608557`)，该 4D `O(4)` 模型在 `h_c^{O(4)} \approx 0.304` 处存在**严格连续相变**，且对一切 `h > h_c` 存在自发磁化与无质量金斯通模，导致链协方差算子范数 `\|\mathrm{Cov}_{\mu_t}(U)\|_{\rm op} = \Omega(L^2)`（临界处发散、有序相长程关联）！在 `p2_midwindow_probe.py` `[2A]` 的 12-链 `C_3` 精确 `Z_2`（4096 态）求和上，哪怕仅有 12 条链，`\chi_{\rm link}(\beta, h) = \frac{1}{12}\mathrm{Var}(\sum_e \sigma_e)` 在 `\beta = 3.0, h = 0.45` 已飙升至 `1.665`（相对 `h=0` 的 `1.000` 剧增 `+66.5%`，且随体积 `L^4` 发散至 `O(L^4)`）。
     - **判决**：任何试图用 `\int_0^\infty \|\mathrm{Cov}_{\mu_t}(U)\|_{\rm op}\,dt < \infty` 证 LSI/谱隙的链倾斜随机局域化，在 `\beta \gtrsim 1.5` 撞上 Fradkin–Shenker Higgs 临界线必然爆裂！**判死 `[NG]`**。
  2. **规范不变 Plaquette 倾斜**（`d\mu_t \propto \exp(\sum_p z_{t,p} q_p)\,d\mu_\beta`）：
     - 等价于引入随机空间变化耦合 `\beta_p(t) = \beta + z_{t,p}`：正涨落区域进入弱耦合大 `\beta_p \gg 1`（`\xi \sim e^{2.69\beta_p}` 暴涨），负涨落区域引发非阿贝尔 Bianchi 恒等式阻挫自旋玻璃行为（在 `C_3` 上 6 张面满足乘积约束，负 `\beta_p` 制造简并磁单极/涡旋玻璃态）。无任何控制 `\|\mathrm{Cov}_{\mu_t}(q)\|_{\rm op}` 的途径。**判死 `[NG]`**。

### 2.4 路线 4：Chatterjee 格点 Yang–Mills 概率界（`arXiv:1803.01950`, `arXiv:1811.09770`）
- **确切 `[T]` 部分**：在强耦合（或大 `N` 平面主导、或 4D `Z_2` 极弱耦合 `1 - \langle W \rangle` 主导阶展开、或 Higgs 质量项存在）下，以闭曲面/阶梯聚合物统计严格刻画 Wilson 圈渐近行为。
- **核心障碍（`[NG]` 对有限 `N=2` 中窗）**：在有限 `N = 2`、中窗 `\beta \in [1, 10]` 下，曲面聚合物展开撞上与 [`research/c2attack/C2ATTACK-62-ARCHITECTURE.md`](file:///d:/Dev/math/research/c2attack/C2ATTACK-62-ARCHITECTURE.md) §1.4 完全相同的双重障碍：(O-A1) 分叉链 `m_e \ge 3` 维数抵消失效；(O-A2) 闭 2-复形熵常数 `\mu` 过小问题（`L^6`-Hölder 特征/Mayer 展开即便给神谕熵 `\mu = 2.414` 亦死于 `\beta \approx 0.60`）。至于 4D `Z_2` 弱耦合结果（`arXiv:1811.09770`），它描述的是**去禁闭 Higgs/周长律相**，在连续非阿贝尔 `SU(2)` 中无对应物。**判死 `[NG]`（对中窗）**。

### 2.5 路线 5：反射正性棋盘 + 有限体积混合 / 多尺度 `Theorem A.1` 协同审计
- **RP 棋盘单独判死 `[NG]`**（见 §1 D2：无法通过 4D `U(1)` 酸测）；但其唯一正当角色是**大场 Peierls 压制**（[`docs/C2ATTACK-56.md`](file:///d:/Dev/math/docs/C2ATTACK-56.md) 定理 2.1，全 `\beta > 0` `[T]`，以及柱 1 大场启动）。
- **多尺度 `Theorem A.1`（精确条件方差分解）与最坏纤维谱隙的反例剔除（`[NG]` vs `[T]`）**：
  - 对柱 1 的精确软涂抹联合测度 `d\Pi(U, V) = T_{b,\alpha,\beta}(V, U)\,\mu_\beta(dU)\,dV`（`\int dV\,T \equiv 1`），精确恒等式
    $$\mathrm{Var}_{\mu_\beta}(f) = \mathbb E_{\rho_1}\!\big[\mathrm{Var}_{\Pi(\cdot \mid V)}(f)\big] + \mathrm{Var}_{\rho_1}\!\big(\mathbb E_{\Pi(\cdot \mid V)}[f]\big)$$
    对**一切 `\beta > 0`** 精确成立（`[T]`）。
  - **但是（残酷诚实的 `[NG]` 排查）**：**切忌妄图证明最坏粗场一致纤维谱隙 `\inf_V \gamma(\Pi(\cdot \mid V)) > 0`**！当粗场 `V` 含大场涡旋构型 `V_P = -I`（或 `\bar U_{E_c} = 0` 的抵消配置）时，单个粗 plaquette 内的细构型存在连续 `S^2` / 离散磁通位置简并，势垒高达 `O(\beta)`；当大场岛占据宏观体积时，最坏纤维谱隙在固定 `\beta \gtrsim 2` 下可随体积指数坍塌（**判死 `[NG]`**）！
  - **正确协同方式**：必须将 `V` 分解为小场海洋 `\Omega_{\rm SF}`（其上纤维谱隙被柱 1 曲率 `\lambda_{\min}^{\rm fiber}(b) \ge 4\sin^2(\frac{\pi}{4b})` 严格控制）与大场岛 `\Omega_{\rm LF}`（其概率被 RP 棋盘与定理 G.2 逐点胶合强制性以 `e^{-c\beta|D|}` 指数压制），这就是**带大场重整化的有限步多尺度 RG**（§3.3）。
- **顶点星块 `C_1(x)` 配对 Knabe 当场判死（`[NG]`）**：本轮在 `p2_midwindow_probe.py` `[4B]`、`[4E]` 中实测 4-链顶点星划分 `H_{\rm star} = \sum_x P_{C_1(x)}`：尽管交互度仅 `\Delta = 20`（8 面邻 + 12 混号边邻，零 `r=3,4` 邻），其配对 Knabe 界 `1 - 8\rho_{\rm face} - 12\rho_{\rm edge}` 在 4D `Z_2` 上**甚至在 `\beta = 0.05` 即给出 `-0.0421 < 0`**（`\beta=0.38` 为 `-8.5302`），彻底死于 `1/\Delta = 0.05` 门槛。

---

## §3 轴 3：`Q_k` + 有限体积混合（`SM(L)`）+ 柱 1 RG 钳形策略的定量可行性

### 3.1 单链 `Q_k` 的 `z=2` 扩散墙 vs. 新 4D 加权 `Q_k`（`O(1/k^2)`）与重叠块 `H_{\rm ov}^{(b)}`（`z=0`）

在 [`research/c2attack/p2_midwindow_probe.py`](file:///d:/Dev/math/research/c2attack/p2_midwindow_probe.py) Part 3 中，我们对三种动力学机制做了**精确矩阵本征值（零蒙特卡洛）**验证：

1. **4D 有质量 Proca / 自由场标度（`[3A]`）**：单链 Glauber 体谱隙满足 `\gamma_\infty \approx \frac{m^2}{m^2+6} \sim \frac{1}{6\xi^2}`（精确 `z = 2` 临界慢化）。
   - 未加权 `Q_k` Knabe（门槛 `1/(k+1)`）在 `m = 1.0, 0.5, 0.25, 0.10`（`\xi = 1, 2, 4, 10`）分别需 `k_* = 5, 23, 95, 599`（精确收敛至 **`k_*/\xi^2 \to 6.00`**）；
   - 若门槛降至 `O(1/k^2)`（如本文定理 P2-1 的 `9.1335/(k+2)^2`），所需线性尺寸退化为**线性 `k_* \propto \xi`**（`[3A]` 基准 `6/(k+1)^2` 给出 `k_* = 5, 10, 20, 51`，精确 `k_*/\xi \to 5.10`；4D 规范定理 P2-1 给出 `k_* \approx \sqrt{6 \times 9.1335}\,\xi = \mathbf{7.40\,\xi}`）。
2. **精确 1D 高斯链三动力学指数对比（`L = 128`，`[3B]–[3C]`）**：固定 `b = 2\xi`，直接对比单点 `H_{\rm single}`、不交 `b`-块 `H_{\rm part}^{(b)}` 与重叠 `(2b-1)`-块 `H_{\rm ov}^{(b)}` 的精确谱隙：

| `\xi = m^{-1}` | 块尺 `b = 2\xi` | `\gamma(H_{\rm single})`（`z = 2`） | `\gamma(H_{\rm part}^{(b)})`（`z = 1`） | `\gamma(H_{\rm ov}^{(b)})`（**`z = 0`**） |
|---:|---:|---:|---:|---:|
| `1` | `2` | `0.33333`（`g\xi^2=0.333`） | `0.50000`（`g\xi=0.500`） | **`0.71429`** |
| `2` | `4` | `0.11111`（`g\xi^2=0.444`） | `0.31034`（`g\xi=0.621`） | **`0.72896`** |
| `4` | `8` | `0.03030`（`g\xi^2=0.485`） | `0.17240`（`g\xi=0.690`） | **`0.73287`** |
| `8` | `16` | `0.00775`（`g\xi^2=0.496`） | `0.09067`（`g\xi=0.725`） | **`0.73386`**（收敛至 `O(1)` 常数！） |
| `\infty`（`m=0`） | 固定 `b=2..16` | `0.00120`（`\to 0`） | `0.0024..0.0181`（`\to 0`） | `0.0048..0.2929`（`\sim (b/L)^2 \to 0`，过酸测） |

   - **物理机制洞察**：不交块 `H_{\rm part}^{(b)}` 虽把体模提到 `O(1)`，但两块交界面上仍存在跨界局域模，其衰减率仅 `1 - e^{-m} \approx \xi^{-1}`（故降为 `z = 1`）；而**重叠块 `H_{\rm ov}^{(b)}`** 令格点上**每一个链/位点都深陷至少某一个块的内部（距边界 `\ge b/2`）**，彻底消除边界慢模，达到精确 **`z = 0`（零临界慢化）**！

### 3.2 4D 纯 `SU(2)` 物理标度表：`\beta_{\max}(Q_k)` 随 `k` 的定量前沿（`[E]`）

将强耦合 `0^{++}` 胶球质量 `m_{\rm SC} = -4\ln u_{1/2}(\beta)` 与 2-圈渐近标度 `m_{\rm 2loop}(\beta) = C_{\rm glue} e^{-\gamma^*\beta}\beta^{51/121}`（标定于标准 4D `SU(2)` 晶格基准 `\beta=2.5 \implies a m_{0^{++}} \approx 0.68`，`C_{\rm glue} = 386.6`，**严格标 `[E]`**）平滑对接（`p2_midwindow_probe.py` `[3D]`），对比三种有限盒方案所需最小边长与盒内链数 `4k^4`（注：因未加权 `Q_k` 是 4D 加权定理 P2-1 的特例，实际最优 `k_*^{\rm 4DW} \le k_*^{\rm unw}` 对一切 `k \ge 1` 恒成立，下表同时列示小 `k` 实际值与渐近 `7.40\,\xi`）：

| `\beta` | 物理区位 | 估计 `m_{\rm est}` (`[E]`) | 相关长度 `\xi` (`[E]`) | 未加权 `Q_k` `k_*^{\rm unw}`（`4k^4` 链） | **新 4D 加权 `Q_k`** `k_*^{\rm 4DW}`（`4k^4` 链） | 重叠块 `b_*^{\rm ov} \approx \lceil 2\xi\rceil` | 计算可行性判定 |
|---:|---|---:|---:|---:|---:|---:|---|
| `0.65–1.20` | 强耦合（`C_3/H_4^{\rm TG}` 天花板） | `7.34 \to 5.04` | `0.14 \to 0.20` | `k = 1`（`24–32` 链） | `k = 1`（`24–32` 链） | `1` | **直接可证 `[T]`**（`C2ATTACK-62/63` 战场） |
| `1.50` | 强耦合上沿 | `4.27` | `0.23` | `k = 1–2`（`\sim 216` 链） | `k = 1–2` | `1` | **可行**（`Q_2` 递推） |
| `2.00` | 跨渡前缘 | `2.38` | `0.42` | `k \approx 2–3`（`216–768` 链） | `k \approx 2–3`（`k=3` 门槛降 `1.17\times`） | `1` | **边际可行**（需多块分层认证） |
| **`2.30`** | **`SU(2)` 跨渡峰值** | `1.12` | `0.89` | `k \approx 5`（`2{,}500` 链） | `k \approx 4–5`（门槛降 `1.39\times`） | `2` | **极难**（千链级非微扰块谱隙） |
| `2.50` | 渐近标度起点 | `0.68` | `1.47` | `k \approx 13`（`1.14\times 10^5` 链） | **`k \approx 11`**（`5.86\times 10^4` 链，省 `2\times`） | `3` | **超出单盒直接认证能力** |
| `3.00` | 弱耦合渐近区 | `0.191` | `5.23` | `k \approx 165`（`2.96\times 10^9` 链） | **`k \approx 39`**（`9.25\times 10^6` 链，**省 `320\times`**） | `11` | **单盒不可行（须 RG 降尺度）** |
| `4.00` | 深度渐近区 | `1.46\times 10^{-2}` | `68.4` | `k \approx 28{,}058`（`2.48\times 10^{18}` 链） | **`k \approx 507`**（`2.64\times 10^{11}` 链，**省 `9.4\times 10^6\times`**） | `137` | **必须靠 RG 流向强耦合** |
| `5.00` | 深弱耦合 | `1.09\times 10^{-3}` | `919` | `k \approx 5.06\times 10^6`（`2.63\times 10^{27}`） | **`k \approx 6{,}798`**（`8.54\times 10^{15}`，**省 `3.1\times 10^{11}\times`**） | `1{,}838` | **必须靠柱 1 RG** |
| `10.00` | 极弱耦合 | `2.08\times 10^{-9}` | `4.80\times 10^8` | `1.38\times 10^{18}` | `3.55\times 10^9` | `9.6\times 10^8` | **纯柱 1 领地** |

**定量回答任务问题（`\beta_{\max}(Q_k)` 里程碑）**：
- `k = 1`（`H_4^{\rm TG}` / `C_3`）：突破 `\beta = 1.0`，真实天花板 `\approx 1.15\text{–}1.20`；
- `k = 2`（`Q_2`，216 链）：可触达 `\beta \approx 1.5\text{–}1.8`；
- `k = 3\text{–}4`（`Q_3, Q_4` + 新 4D 加权定理 P2-1）：可触达 `\beta \approx 2.0\text{–}2.2`；
- `k \approx 5`（配合新 4D 加权门槛 `0.1197` 取代 `0.1667`）：首次越过 `\beta = 2.3` 跨渡峰；
- `\beta = 3.0`：即便启用新 4D 加权 `O(1/k^2)` 定理将边长从 `165` 暴砍至 `39`，`Q_{39}` 仍有 `9.25 \times 10^6` 条 `SU(2)` 链，**直接单盒认证绝不可行**。

### 3.3 柱 1 上钳极限审计与有限步非微扰 RG 抽取可行性

在 `p2_midwindow_probe.py` `[3E]` 中，我们对 [`research/pillar1/p1_step4_5_cluster_and_closure.py`](file:///d:/Dev/math/research/pillar1/p1_step4_5_cluster_and_closure.py)（L234–246）的精确柱 1 闭合不等式组做了无遗漏参数优化（`M = 1, C_{\rm vol} = 6`）：

| 柱 1 参数方案 | `\varepsilon` | `c_{\rm LF}` | 小场主余项判据（`\le 0.30`） | 精确最小闭合 `\beta_{\rm UV}` | 相对 `10^{12}` 压缩比 |
|---|---:|---:|---|---:|---:|
| **柱 1 现行基准**（`PILLAR1-MASTER-PROOF.md` §3.4） | `0.15` | `0.25` | 粗糙三次 `\beta\delta^3 = \beta^{-0.05}` | `2.87 \times 10^{10}`（取 `10^{12}`） | `35\times`（纯收紧取整） |
| **Legendre 棋盘强化**（`C2ATTACK-56.md` 定理 2.1） | `0.15` | `0.50` | 同上 `\beta^{-0.05}` | `2.87 \times 10^{10}`（卡在三次项！） | `35\times` |
| **高斯偶对称 `\mathbb E[S_3]=0` + 棋盘（立即可证 `[T]`！）** | **`0.21`** | **`0.50`** | 四次 `\beta\delta^4 = \beta^{-0.16}`（`0.110 \le 0.30`） | **`1.00 \times 10^6`**（Peierls `165.9 >` Vol `165.8`） | **`10^6\times`！** |
| **极限微扰计算机辅助 RG（理论下限估计，`[E]`）** | 局域精确高斯+四次积分 | 精确单块大场积分 | 1-圈主项压倒 2-圈与大场位错 | **`\sim 20\text{–}100`**（绝对微扰底线 `\sim 4\text{–}5`） | `10^{10}\times` |

**钳形战略的残酷真相与唯一出路**：
- **下钳（单尺度 `Q_k` + 4D 加权 + 块投影）**：实际可认证极限在 `\beta_{\rm IR}^{\max} \approx 1.5\text{–}2.3`；
- **上钳（解析/计算机辅助柱 1 RG）**：立即可达 `1.00 \times 10^6`，精化极限在 `\beta_{\rm UV}^{\min} \sim 20\text{–}100`；
- **不可压缩的中窗核心 `[2.0, \sim 20]`**：跨度约 `\Delta\beta \approx 18`。在 `b = 2` 软涂抹步长下，每步耦合下移 `\Delta\beta_{b=2} \approx -0.2575`，从 `\beta = 20` 落到 `\beta = 2.0` 仅需 **`K \approx 70` 步有限尺度 RG 迭代**！
- **能否靠有限步非微扰 RG 抽取桥接 `[2.0, 20]`？**
  - **在 `[5, 20]`（`K \approx 58` 步）**：此处 1-圈/2-圈渐近自由已占主导，唯一障碍是把柱 1 的大场/聚合物常数从 `10^6` 精化至 `5\text{–}20`（纯技术性常数攻坚，无原理障碍——核心是去掉 `C_{\rm inv} \sim 10^{15}` 类粗 Combes–Thomas 估计与粗 `\beta^{C_{\rm vol}}` 体积比）；
  - **在 `[2.0, 5.0]`（`K \approx 12` 步，真正的跨渡核心！）**：单步 `b = 2` 有效作用量已出现 `O(1)` 维数-6/高阶表示项与中心涡旋非微扰贡献，必须采用**非微扰单步精确数值区间认证 RG**（用有限块粗格有效作用的严格上下包络 + 大场 Peierls 权重跟踪耦合与聚合物范数走完 12 步，把 `\beta = 5.0` 精确压进 `\beta \le 2.0` 的 4D 加权 `Q_k` / `H_{\rm ov}^{(b)}` 接收带！）。**这正是 Clay 千年难题在纯数学上的真正核心壁垒，当前诚实标为 `[U]`。**

---

## §4 轴 4：立即可证 `[T]` 与 Lean 4 形式化的建设性突破方案

本节给出**一套 3 条完整自洽、零外部黑箱、可直接写入 Lean 4（0 `sorry`）的全新 `[T]` 主定理组**，以 **定理 P2-1** 为最高杠杆核心突破。

### 4.1 核心突破定理 P2-1：4D 加权 Cauchy–Schwarz `Q_k` Knabe `O(1/k^2)` 门槛定理（`[T]`）

> **定理 P2-1（4D 加权 Cauchy–Schwarz `Q_k` Knabe 局域-到-全局谱隙定理——全 `O(4)` 与时间规范统一成立，`[T]`）**：
> 设 `k \ge 1`，在 4D 周期格点 `T^4_L`（`L \ge 2k + 1`）上考虑 4D 纯 `SU(2)` Wilson 格点规范理论（全 `O(4)` 环面 `E_{\rm full}` 或时间规范空间链集 `E_{\rm TG}`），及其全局单链 Glauber 哈密顿量 `H := \sum_{e \in E} P_e`（`P_e = I - E_e`）与局域超立方块哈密顿量 `H_{Q_k(z)} := \sum_{e \in Q_k(z)} P_e`（`Q_k(z) = z + [0, k]^4`），记 `\gamma_{Q_k}(\beta)` 为在任意外部链配置下 `H_{Q_k(z)}` 的一致纤维谱隙下界。
>
> 任取两个正回文 1D 权重向量 `a = (a_0, \dots, a_{k-1}) \in \mathbb R_{>0}^k`（`a_{k-1-j} = a_j`）与 `b = (b_0, \dots, b_k) \in \mathbb R_{>0}^{k+1}`（`b_{k-j} = b_j`），记：
> $$A_1 := \sum_{j=0}^{k-1} a_j,\quad B_1 := \sum_{j=0}^k b_j,\quad A_2 := \sum_{j=0}^{k-1} a_j^2,\quad B_2 := \sum_{j=0}^k b_j^2,\quad B_{2,1} := \sum_{j=0}^{k-1} b_j b_{j+1},\quad AB := \sum_{j=0}^{k-1} a_j b_j,$$
> $$D_k := k(k+1)^3,\qquad S_1 := A_1 B_1^3,\qquad C_0 := A_2 B_2^3,\qquad M_{\rm int} := A_2 B_{2,1} B_2^2.$$
> 假设 `(a, b)` 满足两条纯 1D 初等条件：
> - **(C1) 平行/正交精确等化**：`A_2\,B_{2,1} = AB^2`（保证 4D 每一条链的全部 `18` 个全 `O(4)` 相互作用邻链——以及时间规范全部 `14` 个相互作用邻链——均拥有**严格相等**的权重重数 `M_{\rm int}`）；
> - **(C2) 对易对支配**：`\forall r \ge 1:\ \frac{A_{2,r}}{A_2} \le \frac{B_{2,1}}{B_2}`，`\forall r \ge 2:\ B_{2,r} \le B_{2,1}`，且 `\forall r \notin \{0, 1\}:\ \sum_{j} a_j b_{j+r} \le AB`（其中 `A_{2,r} := \sum_{j=0}^{k-1-r} a_j a_{j+r}`、`B_{2,r} := \sum_{j=0}^{k-r} b_j b_{j+r}`）。
>
> 则在 `L^2(\mu)` 上精确成立全局算子不等式：
> $$M_{\rm int}\,H^2 \;\succeq\; \left(\frac{S_1^2}{D_k}\,\gamma_{Q_k}(\beta) - (C_0 - M_{\rm int})\right) H, \tag{4.1}$$
> 从而**无条件推出全局 Glauber 谱隙与 `L`-一致转移矩阵质量隙下界**：
> $$\boxed{\ \gamma(H) \;\ge\; \frac{S_1^2}{D_k\,M_{\rm int}}\,\gamma_{Q_k}(\beta) - \frac{C_0 - M_{\rm int}}{M_{\rm int}} \quad\Longleftrightarrow\quad \gamma_{Q_k}(\beta) \;>\; \gamma_{\rm thr}^{\rm 4D\text{-}W}(k) := \frac{D_k\,(C_0 - M_{\rm int})}{S_1^2}.\ } \tag{4.2}$$
> 特别地：
> 1. **对一切 `k \ge 3`，存在显式闭式回文等化解**（令 `\bar b_j := \frac{1}{2}(b_j + b_{j+1})`，取与 `\bar b` 正交的回文向量 `v_\perp`，则 `a = \bar b \pm t\,v_\perp` 中 `t = \sqrt{\|\bar b\|^2(\|\bar b\|^2 - B_{2,1}) / (B_{2,1}\|v_\perp\|^2)}` 精确解出 (C1)）；
> 2. **渐近最优 `O(1/k^2)` 门槛**：取 Euler–Lagrange 轮廓 `b_j = 1 - \frac{\cosh(6(\frac{j+1}{k+2} - \frac{1}{2}))}{\cosh 3}`（`k \ge 12` 零底座，`k \in [3, 10]` 微底座 `0.02\text{–}0.05`），满足 (C1)–(C2) 且给出 **`\gamma_{\rm thr}^{\rm 4D\text{-}W}(k) \sim \frac{9.1335}{(k+2)^2}`**，较 [`research/c2attack/C2ATTACK-62-ARCHITECTURE.md`](file:///d:/Dev/math/research/c2attack/C2ATTACK-62-ARCHITECTURE.md) 定理 B1 的 `1/(k+1)` 在 `k \ge 3` 即严格胜出并彻底击穿 `z = 2` 扩散墙！

#### 完整自洽证明（8 步初等 Hilbert 空间代数，零外部引用）

1. **定义 4D 因子化加权块算子**：对每个块 `Q_k(z)` 内方向为 `\mu`、局域坐标为 `u = (u_0, u_1, u_2, u_3)`（`u_\mu \in \{0,\dots,k-1\}`，`u_\nu \in \{0,\dots,k\}` 对 `\nu \neq \mu`）的链 `e`，赋正权 `w(e; z) := a_{u_\mu}\prod_{\nu \neq \mu} b_{u_\nu} > 0`，令
   $$B_z := \sum_{e \in Q_k(z)} w(e; z)\,P_e, \qquad H_z := \sum_{e \in Q_k(z)} P_e, \qquad G_z := I - E_{Q_k(z)}.$$
2. **精确平移求和**：对全 `O(4)`（或时间规范）中的每条链 `e`，其所属全部平移块 `Q_k(z)` 遍历全部 `k(k+1)^3` 个局域坐标 `u`，故 `\sum_z H_z = D_k H` 且 `\sum_z B_z = S_1 H`（各方向 `\mu` 完全对称相等）。
3. **投影吸收律**：对一切 `e \in Q_k(z)`，因 `\mathrm{Ran}(E_{Q_k(z)}) = \ker(H_z) \subset \ker(P_e)`，有 `E_{Q_k(z)} P_e = (P_e E_{Q_k(z)})^* = 0`，故 `G_z P_e = P_e`，线性求和得 **`G_z B_z = B_z`**。
4. **单块 Hilbert 空间 Cauchy–Schwarz**：对任意 `\psi \in L^2(\mu)`，由 `G_z^2 = G_z` 与 `G_z B_z = B_z`：
   $$\langle \psi, B_z \psi \rangle^2 = \langle G_z \psi,\, B_z \psi \rangle^2 \;\le\; \langle \psi, G_z \psi \rangle \cdot \langle \psi, B_z^2 \psi \rangle.$$
5. **纤维谱隙代入**：在每条外链纤维 `U_{E \setminus Q_k(z)}` 上有 `H_z \succeq \gamma_{Q_k}(\beta)\,G_z`；对外部链积分得全局算子序 `H_z \succeq \gamma_{Q_k}(\beta)\,G_z`。若 `\langle \psi, H_z \psi \rangle = 0`，则 `G_z\psi = 0 \implies \langle \psi, B_z \psi \rangle = 0`；若 `\langle \psi, H_z \psi \rangle > 0`，则 `\frac{\langle \psi, B_z \psi \rangle^2}{\langle \psi, H_z \psi \rangle} \le \frac{1}{\gamma_{Q_k}(\beta)}\langle \psi, B_z^2 \psi \rangle`。
6. **全局标量 Cauchy–Schwarz（彻底消除边界权衰减损失！）**：记 `\mathcal Z_+ := \{z : \langle \psi, H_z \psi \rangle > 0\}`，由标量 Cauchy–Schwarz：
   $$\big(S_1 \langle \psi, H \psi \rangle\big)^2 = \left(\sum_{z \in \mathcal Z_+} \langle \psi, B_z \psi \rangle\right)^2 \;\le\; \left(\sum_{z \in \mathcal Z_+} \langle \psi, H_z \psi \rangle\right)\left(\sum_{z \in \mathcal Z_+} \frac{\langle \psi, B_z \psi \rangle^2}{\langle \psi, H_z \psi \rangle}\right) \;\le\; \frac{D_k \langle \psi, H \psi \rangle}{\gamma_{Q_k}(\beta)}\sum_z \langle \psi, B_z^2 \psi \rangle.$$
   约去 `\langle \psi, H \psi \rangle \ge 0`（为 `0` 时两侧同为 `0`），立得全局算子下界：
   $$\sum_z B_z^2 \;\succeq\; \gamma_{Q_k}(\beta)\,\frac{S_1^2}{D_k}\,H.$$
7. **展开 `\sum_z B_z^2` 并应用 (C1)–(C2)**：
   - 对角项 `P_e^2 = P_e`：系数为 `\sum_z w(e;z)^2 = A_2 B_2^3 = C_0`；
   - 任意共享 plaquette（或时间规范 2-链时间键）的相互作用对 `(e, e')`：平行对（全 `O(4)` `6` 对，TG `2+4=6` 对）权重和精确为 `A_2 B_{2,1} B_2^2 = M_{\rm int}`；正交对（全 `O(4)` `12` 对，TG `8` 对，由回文对称 `\sum a_j b_j = \sum a_j b_{j+1} = AB`）权重和精确为 `AB^2 B_2^2`，由 **(C1)** 精确等于 `M_{\rm int}`！
   - 任意非相互作用对 `e \not\sim e'`：`[P_e, P_{e'}] = 0 \implies \{P_e, P_{e'}\} = 2 P_e P_{e'} \succeq 0`，由 **(C2)** 其权重和 `M(e, e') \le M_{\rm int}`，故 `M(e, e')\{P_e, P_{e'}\} \preceq M_{\rm int}\{P_e, P_{e'}\}`。
   合并得 `\sum_z B_z^2 \preceq C_0 H + M_{\rm int}(H^2 - H) = M_{\rm int} H^2 + (C_0 - M_{\rm int}) H`。
8. **谱定理闭合**：联立步骤 6 与步骤 7 即证 (4.1)。因 `H \succeq 0` 为有限体积严格正密度测度下的有界自伴算子且 `\ker H = \mathbb C \mathbf 1`，对一切 `\lambda \in \sigma(H) \setminus \{0\}` 有 `M_{\rm int}\lambda^2 \ge (\frac{S_1^2}{D_k}\gamma_{Q_k} - (C_0 - M_{\rm int}))\lambda`，约去 `\lambda > 0` 即得 (4.2)，接 [`docs/C2ATTACK-58.md`](file:///d:/Dev/math/docs/C2ATTACK-58.md) 定理 1.2 即得 `L`-一致转移矩阵质量隙！`Q.E.D.`

#### 数值与穷举组合核验表（[`research/c2attack/p2_midwindow_probe.py`](file:///d:/Dev/math/research/c2attack/p2_midwindow_probe.py) Part 5）

| `k` | 未加权 `1/(k+1)` | **定理 P2-1 `\gamma_{\rm thr}^{\rm 4D\text{-}W}(k)`** | 门槛降低倍率 | `\gamma_{\rm thr}\cdot(k+2)^2` | 4D 自由 Maxwell `\gamma_{Q_k}^{\rm Max}` | 最大对易比 `M_{\rm comm}/M_{\rm int}` | 最优回文轮廓 |
|---:|---:|---:|---:|---:|---:|---:|---|
| `1` | `0.500000` | `0.500000` | `1.00×` | `4.500` | `0.333333 <` 过 | `1.0000` | `unweighted` |
| `2` | `0.333333` | `0.333333` | `1.00×` | `5.333` | `0.166667 <` 过 | `1.0000` | `unweighted` |
| **`3`** | `0.250000` | **`0.212889`** | **`1.17×`** | `5.322` | `0.097631 <` 过 | `0.8011` | `cosh4+ped0.05`（`T^4_8` 7,006 对穷举误差 `1.14e-13`！） |
| **`4`** | `0.200000` | **`0.155901`** | **`1.28×`** | `5.612` | `0.063661 <` 过 | `0.8635` | `cosh4+ped0.02` |
| **`5`** | `0.166667` | **`0.119716`** | **`1.39×`** | `5.866` | `0.044658 <` 过 | `0.9008` | `cosh4+ped0.05` |
| **`8`** | `0.111111` | **`0.064715`** | **`1.72×`** | `6.472` | `0.020102 <` 过 | `0.9508` | `cosh4+ped0.05` |
| **`16`** | `0.058824` | **`0.022894`** | **`2.57×`** | `7.418` | `0.005676 <` 过 | `0.9840` | `cosh6+ped0.00` |
| **`32`** | `0.030303` | **`0.007114`** | **`4.26×`** | `8.224` | `0.001509 <` 过 | `0.9958` | `cosh6+ped0.00` |
| **`64`** | `0.015385` | **`0.002019`** | **`7.62×`** | `8.793` | `0.000389 <` 过 | `0.9990` | `cosh6+ped0.00` |
| `128` | `0.007752` | `0.000540` | `14.3×` | **`9.1335`** | `0.000099 <` 过 | `< 1.0000` | `cosh(6.0)`（距 Maxwell `1.6449` 有 **`5.55×` 裕度**） |

> **独立精确算子交叉核验（`p2_midwindow_probe.py` `[5D]`）**：在 1D Ising 链 `L = 10`（`2^{10} = 1024` 态全矩阵精确对角化、`n = 4` 抛物线权 `w = (4, 6, 6, 4)`，精确门槛 `\frac{6}{5\times 6} = 0.2000` vs Knabe `0.3333`）上：`\beta = 1.0` 时未加权 Knabe 给出 `-0.039886`（判死），而本 4 行 Cauchy–Schwarz 定理给出 **`+0.023911`**（占精确全局谱隙 `0.035972` 的 **`66.5%`**）！

---

### 4.2 配套定理 P2-2 与 P2-3（块投影 Lieb–Robinson + `z=0` 重叠块 + 4D 逆可检引理，`[T]`）

1. **定理 P2-2（泛化块投影 Lieb–Robinson + 高斯滤波质量隙定理，`[T]`）**：
   设 `\{B_\alpha\}_{\alpha \in \mathcal I}` 为有限体积格点 `T^3_L \times \{-T,\dots,T\}`（或 `T^4_L`）上任意有限覆盖链路块族，满足：(i) `\bigcup_\alpha B_\alpha = E`；(ii) 块投影 `P_\alpha := I - E_{B_\alpha}` 的非对易交互图最大度 `\le \Delta_{\mathcal I}`；(iii) 任意非对易块对 `(B_\alpha, B_{\alpha'})` 的时间跨度差 `\le w_t`。令 `H_{\mathcal I} := \sum_{\alpha \in \mathcal I} P_\alpha`。若 `\gamma(H_{\mathcal I}) \ge \gamma_0 > 0`（对一切 `L \ge L_0` 与充分大 `T` 一致），则逐字沿用 [`docs/C2ATTACK-58.md`](file:///d:/Dev/math/docs/C2ATTACK-58.md) 定理 1.2 的 18 行初等微积分证明（仅需 `\|P_\alpha\| = 1` 与 `[P_\alpha, M_f] = 0` 当 `B_\alpha \cap X = \emptyset`），结合时间片 `0` 与 `\tau` 的交互图距离 `R_{\mathcal I} \ge \lfloor \tau / w_t \rfloor` 及 `docs/NOTE-gap-clustering-reduction.md` 定理 1，无条件得：
   $$\boxed{\ \nu_{\beta, L}\!\left(\left[0,\; \frac{1}{w_t}\min\!\left(\frac{1}{2},\; \frac{\gamma_0}{8\Delta_{\mathcal I} e}\right)\right)\right) = 0 \qquad (\forall L \ge L_0).\ } \tag{4.3}$$
   **意义**：以后任何多尺度/粗粒化/块投影哈密顿量（无需退回单链 `H_{\rm full}`！）只要证出一致谱隙 `\gamma(H_{\mathcal I}) \ge \gamma_0 > 0`，一步直接出转移矩阵质量隙！

2. **定理 P2-3（尺度 `b` 重叠块 `H_{\rm ov}^{(b)}` 精确对易、补偿粗格 Knabe 与 4D `g`-色逆可检引理，`[T]`）**：
   - **(a) 精确重叠块对易律（`b \ge 2`，`T^4_8` 穷举核验 `0` 违例，`[4C]`）**：对粗格点 `y \in T^4_{L/b}` 定义内部块 `B_b(y) := E_{\rm int}(by + [0, 2b]^4)`（即全部不含于边界超面的 `4(2b)(2b-1)^3` 条链；`b=2` 时为 `432` 条链）。则每条链属 `[2, 16]` 个块（故 `\ker H_{\rm ov}^{(b)} = \mathbb C\mathbf 1`），且**凡 `\|y - y'\|_\infty \ge 2$ 必有 `[P_{B_b(y)}, P_{B_b(y')}] = 0` 恒成立**（因任何同时与 `B_b(y), B_b(y')` 相交的 plaquette 必落在公共边界面内，与排除边界面矛盾！），最大交互度严格为与 `b` 无关的常数 **`\Delta_{\rm ov} = 3^4 - 1 = 80`**，时间跨度 `w_t = 2b`。
   - **(b) 精确补偿粗格 Knabe（`[4D]` 精确多项式核验）**：在粗立方块 `K_m(z) = z + \{0,\dots,m\}^4` 上，令 `M_0 := m(m+1)^3`、`\delta_r(m) := M_0 - m^r(m+1)^{4-r}`（`\sum_{r=1}^4 \binom{4}{r}2^r\delta_r(m) = 136 m^3 + 192 m^2 + 72 m`），加入边界对补偿 `\sum_{\|y-y'\|_\infty=1}\delta_{\|y-y'\|_1}(P_y+P_{y'})^2` 即严格等化全部 `80` 邻域重数，立得：
     $$\gamma\!\big(H_{\rm ov}^{(b)}\big) \;\ge\; \frac{m+1}{m}\,\gamma\!\big(H_{K_m}^{(b)}\big) - \frac{1}{m} - \frac{1}{m(m+1)^3}\sum_{r=2}^4 \binom{4}{r}2^r\delta_r(m)\,\rho_r(b). \tag{4.4}$$
     （对不交划分块 `H_{\rm part}^{(b)}` 交互度仅 `20`，补偿项暴减 `11.3\times` 至仅 `12 m(m+1)^2 \rho_2(b)`！）
   - **(c) 4D 精确 `g`-色对易划分与逆可检引理（`[4A]`、`[4F]` 精确核验）**：按 `c(x, \mu) := 2\mu + \big(\sum_{\nu \neq \mu} x_\nu \bmod 2\big)` 将 `T^4_L`（偶数 `L`）全链精确分为 **`g = 8` 色（全 `O(4)`）或 `g = 6` 色（时间规范）**，同色任意两链无公共 plaquette（`T^4_4` 零违例），故 `\Pi_c := \prod_{e \in E_c} E_e` 为精确正交投影；确定性热浴扫描算子 `D := \Pi_g \cdots \Pi_1` 由 4 行伸缩 + Cauchy–Schwarz 满足：
     $$\gamma(H) \;\ge\; \frac{\big(1 - \|D|_{\mathbf 1^\perp}\|\big)^2}{g} \qquad (g = 8\text{ 全 }O(4),\ g = 6\text{ TG}). \tag{4.5}$$

---

### 4.3 Lean 4 零 `sorry` 形式化蓝图与分阶段执行路线

#### Lean 4 形式化规划（`lean/Pillar2/WeightedKnabe4D.lean`，预计 ~180 行，0 `sorry`，仅标准公理）
1. `cauchy_schwarz_weighted_knabe_abstract`：在一般有限维/内积空间上形式化步骤 3–8（投影吸收 `G_z B_z = B_z` + 单块/全局两次 Cauchy–Schwarz + 算子序 `M_{\rm int} H^2 \succeq (\frac{S_1^2}{D_k}\gamma - (C_0 - M_{\rm int})) H`）；
2. `equalization_palindromic_4d`：对有理化验证向量（例如 `k=3` 显式有理向量 `a, b` 经精确分数算术校验 (C1)–(C2)）机器认证 `\gamma_{\rm thr}^{\rm 4D\text{-}W}(3) \le 0.2130 < 0.2500`，并给出一般 `k` 的代数恒等式；
3. `block_lr_gaussian_filter_gap`：将 `docs/C2ATTACK-58.md` 定理 1.2 抽象化至任意 `\Delta_{\mathcal I}` 有限程投影族（定理 P2-2）；
4. `converse_detectability_4d`：4 行形式化 (4.5) 及 `g = 8 / 6` 着色合法性；
5. `pillar1_quartic_beta0_drop`：形式化 `\varepsilon = 0.21, c_{\rm LF} = 0.50` 下 `\beta_0 = 10^6` 的 Peierls-体积闭合不等式（直接把柱 1 落点下压 `10^6\times`！）。

#### 柱 2 彻底转 `[T]` 的三阶段执行路线
- **阶段 I（立即可执行，纯 `[T]` 基础设施升级）**：(1) Lean 4 形式化 `WeightedKnabe4D.lean`（定理 P2-1..P2-3 + 柱 1 `\beta_0: 10^{12} \to 10^6`）；(2) 完成 `C2ATTACK-62` 的 `C_3` 全 `O(4)` `\to 0.70+` 与 `H_4^{\rm TG} \to 0.75+`。
- **阶段 II（下钳推进至跨渡前缘 `0.75 \to 1.18 \to 1.8\text{–}2.2`）**：用定理 P2-1 的 4D 加权 `Q_k`（`k=3`: 门槛 `0.2129` 替代 `0.2500`；`k=4`: `0.1559` 替代 `0.2000`）配合分层 2-块/多块交替投影认证引擎，将无条件 `[T]` 窗推过 `\beta = 1.0` 进入跨渡前缘。
- **阶段 III（攻坚不可约中窗核心 `[2.0, \sim 20]`，`[U]`）**：(1) 上钳深化：消除柱 1 的粗 `C_{\rm inv}` / 体积因子，用计算机辅助单步精确高斯+四次积分与大场 Peierls 把 `\beta_{\rm UV}` 从 `10^6` 压向 `\sim 20`；(2) 核心桥接：在 `[2.0, 20]` 上建立严格有限步（`K \approx 70` 步，`b = 2`）非微扰软涂抹 RG 区间认证流（结合定理 P2-2 与带大场 Peierls 权重的条件方差分解），将 `\beta = 20` 严格推入 `\beta \le 2.0` 的定理 P2-1 接收带，最终实现柱 2 全窗口闭合。

---

## §5 五模型强制酸测总表（`AGENTS.md` §2、§6）

| 试金石模型 | 定理 P2-1（4D 加权 `Q_k` `O(1/k^2)`） | 定理 P2-2/P2-3（重叠块 `H_{\rm ov}^{(b)}` + 泛化 LR） | Fradkin–Shenker 链倾斜 SL（已判死） |
|---|---|---|---|
| **1. 4D 自由无质量 Maxwell** | `\gamma_{Q_k}^{\rm Max} = \frac{1}{3}(1-\cos\frac{\pi}{k+1}) \approx \frac{1.645}{(k+1)^2} < \gamma_{\rm thr}^{\rm 4D\text{-}W}(k) \approx \frac{9.134}{(k+2)^2}`，**对一切 `k \ge 1` 严格不过门槛（`5.55×` 裕度）—— 通过！** | 对任意固定 `b`，`\gamma(H_{\rm ov}^{(b)}) \sim (b/L)^2 \to 0`（`[3B]` `m=0` 核验），**绝不产生假隙 —— 通过！** | N/A（无质量场本身不可用） |
| **2. 4D 紧致 `U(1)` 库仑相（`\beta > 1.01`）** | 红外长波光子模使 `\gamma_{Q_k} = O(k^{-2})` 受 Maxwell 模上控（`\le \frac{1.645}{(k+1)^2}`），**一切 `k` 均不过门槛 —— 通过！** | 固定 `b` 上 `\gamma(H_{\rm ov}^{(b)}) \to 0` —— **通过！** | 同样在纯规范轨道撞上 4D `XY`（`O(2)`）相变 —— **失败** |
| **3. 2D 纯 `SU(2)` YM（开边界/树）** | 单 plaquette 独立因子化，`\gamma_{Q_k} \equiv 1 > \gamma_{\rm thr}^{\rm 4D\text{-}W}(k)` —— **通过！** | `P_{B_b}` 精确独立分解，`\gamma \ge 1` —— **通过！** | 无相变（1D/2D `O(4)` 无长程序，掩盖 4D 致命缺陷！） |
| **4. M6（谐振子 `\otimes` 自由模）与单 plaquette** | M6 含无耦合平坦自由模 `\gamma_{Q_k} \equiv 0 < \gamma_{\rm thr}`（正确失败）；单 plaquette 退化为 `k=1` 精确谱隙 —— **通过！** | M6 上自由模对任意有限 `B_b` 保持 `\gamma = 0`（正确失败）；单 plaquette `P_B = I - E_B` 精确隙 `1` —— **通过！** | — |
| **5. 4D `Z_2` 格点规范（`\beta_c = 0.4407`）** | 禁闭相 `\beta < 0.4407` 存在有限 `k_*(\beta)` 越过 `\gamma_{\rm thr}^{\rm 4D\text{-}W}`；去禁闭相 `\beta > 0.4407` 拓扑简并导致 `\gamma_{Q_k}` 指数坍塌（不越线）；1D Ising `L=10` `[5D]` 精确算子核验通过！ | 禁闭相 `b = O(\xi)` 给出 `O(1)` 谱隙；去禁闭相拓扑扇区间隧穿令 `\gamma \sim e^{-c b^2} \to 0`（严守相变线） —— **通过！** | `C_3` `[2A]` 在 `\beta=3.0, h=0.45` 呈现 `\chi = 1.665` 临界峰，大体积撞上 4D Ising Higgs 相变 —— **精确判死 `[NG]`！** |
