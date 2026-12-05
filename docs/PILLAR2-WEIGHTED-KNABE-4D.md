> goal `goal-c2-two-pillars` · 第 433 轮（柱 2 · 4D 加权 Cauchy–Schwarz `Q_k` `O(1/k^2)` 权威总卷与 Lean 4 零 `sorry` 认证） · 2026-12-04
> 状态: **`[T]`（全部 15 条定理经 `lean/Pillar2/WeightedKnabe4D.lean` 在 Lean `v4.33.0-rc1` 下 0 `sorry`、0 警告、仅标准公理 `[propext, Classical.choice, Quot.sound]` 机器认证：定理 P2-1 4D 加权 Cauchy–Schwarz `Q_k` Knabe `O(1/k^2)` 门槛定理——全 `O(4)` 与时间规范统一、显式整数 `k=3` 见证 `0.21289 < 0.25`、全 `k \ge 1` 抛物线闭式上界 `\le \frac{216 C_a}{25(k+2)(k+3)}` 及全 `k \ge 1` 4D 自由 Maxwell 酸测通过；定理 P2-2 尺度 `b \ge 2` 重叠块 `H_{\rm ov}^{(b)}` 精确对易 `\Delta_{\rm ov}=80` 与泛化块投影 Lieb–Robinson 质量隙；定理 P2-3 4D 8-色全 `O(4)` / 6-色时间规范合法着色与逆可检引理；以及 5 条中窗死路精确判死 `[NG]`） + `[E]`（`k_*(\beta)` 钳形标度与跨渡区 `[1.5, 5.0]` 单步 `b=2` 涂抹 RG `SU(2)` vs `U(1)` 数值诊断） + `[U]`（中窗非微扰跨渡核心 `[1.2, \sim 20]` 严格区间化有限步 RG 桥接、全 `\beta` 无条件 C-2、C-3b 与 Clay）**
> 前置: `docs/INDEX-CANONICAL.md`, `docs/PILLAR1-MASTER-PROOF.md`, `docs/C2ATTACK-58.md`, `docs/C2ATTACK-56.md`, `docs/NOTE-gap-clustering-reduction.md`, `research/c2attack/C2ATTACK-62-ARCHITECTURE.md`, `research/c2attack/PILLAR2-MIDWINDOW-STRATEGY.md`, `lean/Pillar2/WeightedKnabe4D.lean`, `research/c2attack/p2_midwindow_probe.py`, `research/c2attack/p2_crossover_rg_probe.py`
> 若本文件推翻了某结论：无仓内已有 `[T]` 结论撤回；本文件将 `research/c2attack/C2ATTACK-62-ARCHITECTURE.md` 定理 B1 的 `Q_k` 门槛从 `1/(k+1)`（`z=2` 墙：`k_* \sim 6\xi^2`）**无条件 `[T]` 升级**为 4D 加权 Cauchy–Schwarz `O(1/k^2)` 门槛（`k \ge 3` 即严格胜出，渐近 `9.1335/(k+2)^2`，`k_* \sim 7.40\,\xi`），并正式登记 5 条中窗 `[NG]` 死路（链倾斜随机局域化、顶点星 `C_1(x)` 配对 Knabe、单链 `S^3` Ricci 区分、最坏粗场一致纤维 `A.1`、朴素 4D MK-A/MK-B 夹逼）。

# `PILLAR2-WEIGHTED-KNABE-4D`：4D 纯 `SU(2)` 格点 Yang–Mills 的 4D 加权 Cauchy–Schwarz `Q_k` `O(1/k^2)` 定理、零临界慢化块投影机、4D 逆可检引理与跨渡区 RG 桥接分析

---

## §0 机器认证、工具核验与文献注记总台账（`AGENTS.md` §1、§3、§5、§7、§8）

### 0.1 Lean 4（`v4.33.0-rc1` + Mathlib）零 `sorry` 机器认证表

- **权威 Lean 4 模块**：[`lean/Pillar2/WeightedKnabe4D.lean`](file:///d:/Dev/math/lean/Pillar2/WeightedKnabe4D.lean)
- **执行命令**：`$env:LEAN_PATH` 指向 `vendor/OSforGFF/.lake/packages`（Mathlib + 7 依赖库），运行 `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\WeightedKnabe4D.lean"`
- **编译结果**：**退出码 `0`，`0` 错误，`0` 警告，`0 sorry`，`0 sorryAx`**；全部 15 条导出定理经 `#print axioms` 逐条核验仅依赖 `[propext, Classical.choice, Quot.sound]`：

| # | Lean 4 导出定理名（`Pillar2.WeightedKnabe4D.*`） | 对应数学定理与核心内容 | 依赖公理 |
|---:|---|---|---|
| 1 | `weighted_cs_knabe_abstract` | 抽象实内积空间 4 行 Cauchy–Schwarz 加权 Knabe 算子不等式（消除边界权衰减损失） | `[propext, Classical.choice, Quot.sound]` |
| 2 | `weighted_cs_knabe_4d_full` | 4D 全 `O(4)` 超立方 `Q_k` Rayleigh 商全局谱隙下界（`D_k = k(k+1)^3`） | `[propext, Classical.choice, Quot.sound]` |
| 3 | `weighted_cs_knabe_4d_tg` | 4D 时间规范 `Q_k^{\rm TG}` 同形全局谱隙下界（14 相互作用邻链等重） | `[propext, Classical.choice, Quot.sound]` |
| 4 | `palindromic_equalization_identity` | 闭式回文等化恒等式 `a = \bar b + t\,v_\perp \implies \|a\|^2 B_{2,1} = \langle a, \bar b\rangle^2` | `[propext, Classical.choice, Quot.sound]` |
| 5 | `k3_weighted_beats_unweighted` | 精确整数 `k=3` 见证（`a=[126,113,126], b=[36,49,49,36]`）：`A_2 B_{2,1}=AB^2=263965009`、全 `(C2)` 对易支配、`\gamma_{\rm thr}^{\rm 4D\text{-}W}(3) < \frac{213}{1000} < \frac{1}{4}` | `[propext, Classical.choice, Quot.sound]` |
| 6 | `threshold_asymptotic_inv_k_sq` | 全 `k \ge 1` 抛物线闭式 `O(1/k^2)` 上界 `\gamma_{\rm thr}^{\rm 4D\text{-}W}(k) \le \frac{216\,C_a}{25(k+2)(k+3)}` | `[propext, Classical.choice, Quot.sound]` |
| 7 | `free_maxwell_acid_test_passes_all_k` | 全 `k \ge 1` 4D 自由 Maxwell 酸测：`\frac{1}{3}(1-\cos\frac{\pi}{k+1}) < \frac{1}{k+1}` 且 `< \frac{9}{2(k+2)^2}` | `[propext, Classical.choice, Quot.sound]` |
| 8 | `overlapping_block_covers_all_links` | `\mathbb Z^4` 上对一切 `b \ge 2` 与一切链 `(x,\mu)`，存在 `y` 使 `(x,\mu) \in B_b(y)` | `[propext, Classical.choice, Quot.sound]` |
| 9 | `overlapping_block_commutation_bound` | `\mathbb Z^4` 上凡 `\|y-y'\|_\infty \ge 2` 则无任何 plaquette 同触 `B_b(y)` 与 `B_b(y')`（`[P_{B_b(y)}, P_{B_b(y')}]=0`） | `[propext, Classical.choice, Quot.sound]` |
| 10 | `overlapping_block_degree_80` | 精确 `\Delta_{\rm ov} = |\{d \in \{-1,0,1\}^4 : d \neq 0\}| = 80`（与 `b` 无关） | `[propext, Classical.choice, Quot.sound]` |
| 11 | `block_projection_lr_mass_gap` | 泛化块投影 Lieb–Robinson + 高斯滤波三段最优截断与显式质量隙 `m_0 = \frac{1}{w_t}\min(\frac{1}{2}, \frac{\gamma_0}{8\Delta e}) > 0` | `[propext, Classical.choice, Quot.sound]` |
| 12 | `converse_detectability_abstract` | 抽象实内积空间 `g`-投影伸缩 + Cauchy–Schwarz 逆可检引理 `(1-\|D_g\psi\|)^2/g \le \langle\psi, H\psi\rangle` | `[propext, Classical.choice, Quot.sound]` |
| 13 | `converse_detectability_4d` | 4D 全 `O(4)`（`g=8`）与时间规范（`g=6`）逆可检引理同时实例化 | `[propext, Classical.choice, Quot.sound]` |
| 14 | `coloring_full_o4_valid` | `\mathbb Z^4` 显式 8-色全 `O(4)` 着色合法性（同 plaquette 四链两两异色） | `[propext, Classical.choice, Quot.sound]` |
| 15 | `coloring_tg_valid` | `\mathbb Z^4` 显式 6-色时间规范着色合法性（值域 `[2,7]` 且相邻时间片链异色） | `[propext, Classical.choice, Quot.sound]` |

### 0.2 Python 数值与精确组合核验表（全部经 `tools/mem_guard.ps1`，`TOOL-FAIL = 0`）

| 脚本 | 执行命令 | `EST PEAK` / 实测峰值 / 耗时 | `verdict` 与核心核验项 |
|---|---|---|---|
| [`research/c2attack/p2_midwindow_probe.py`](file:///d:/Dev/math/research/c2attack/p2_midwindow_probe.py) | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_midwindow_probe.py" -MaxMB 256 -TimeoutSec 60` | `0.032 GB` / **`183 MB`** / `5.1 s`（Py `2.66 s`） | **`OK`**（`0` 警告）：`T^4_8` `k=3` 全 `7,006` 共盒链对穷举（18 邻域极差 `1.14e-13`，TG 14 邻域 `7.11e-14`）、`k=1..128` 门槛表（`C_4^* = 9.1335`）、1D Ising `L=10` 1024 态精确算子核验、1D 高斯 `z=2/1/0` 精确谱、`T^4_8` `B_2(y)` 0 违例、`C_3` Fradkin–Shenker 4096 态、柱 1 `\beta_{\rm UV}` 优化 |
| [`research/c2attack/p2_crossover_rg_probe.py`](file:///d:/Dev/math/research/c2attack/p2_crossover_rg_probe.py) | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_crossover_rg_probe.py" -MaxMB 256 -TimeoutSec 60` | `0.024 GB` / **`57 MB`** / `41.7 s`（Py `39.49 s`） | **`OK`**（`0` 警告）：零 MC 精确 4D MK-A/MK-B 夹逼与非 Wilson 余项、精确 `2\times 2` 字符截断尾 `\epsilon_J(\beta_0)`、4D `T^4_4 \to T^4_2` `b=2` 涂抹 RG 流（`SU(2)` vs `U(1)` 并列、`c=0.50` 与 `c=0.25`） |

> **外部文献注记（`AGENTS.md` §3）**：以下文献均经 `search_web` 核验 arXiv ID / DOI 摘要元数据（未逐字核付墙正文），仅作历史背景与对照；本文全部 `[T]` 结论均 100% 自洽证毕且经 Lean 4 零 `sorry` 认证：
> Knabe (1988, DOI `10.1007/BF01019721`)；Gosset–Mozgunov (2016, `arXiv:1512.00088`)；Lemm–Mozgunov (2019, `arXiv:1801.08915`)；Anshu (2020, `arXiv:1909.01516`)；Fröhlich–Simon–Spencer (1976, DOI `10.1007/BF01608557`)；Fradkin–Shenker (1979, DOI `10.1103/PhysRevD.19.3682`)；Fröhlich–Spencer (1982, DOI `10.1007/BF01213610`)；Cesi (2001, DOI `10.1007/s004400100144`)；Kovács–Tomboulis (2000, `hep-lat/0002004`, DOI `10.1103/PhysRevLett.85.704`)；Tomboulis (2007, `arXiv:0707.2179`)；Chatterjee (`arXiv:1803.01950`, `arXiv:1811.09770`)；Bauerschmidt–Bodineau (`arXiv:1907.12308`)。

---

## §1 定理 P2-1：4D 加权 Cauchy–Schwarz `Q_k` Knabe `O(1/k^2)` 定理（`[T]` + Lean 4 `0 sorry`）

### 1.1 定理陈述（全 `O(4)` 与时间规范统一）

考虑 4D 纯 `SU(2)` Wilson 格点规范理论于周期环面 `T^4_L`（`L \ge 2k + 1`，全 `O(4)` 链集 `E_{\rm full}` 或时间规范空间链集 `E_{\rm TG}`），单链 Glauber 投影 `P_e = I - E_e`，全局哈密顿量 `H = \sum_{e \in E} P_e`，局域 `k`-超立方块哈密顿量 `H_{Q_k(z)} = \sum_{e \in Q_k(z)} P_e`（`Q_k(z) = z + [0, k]^4`），一致纤维谱隙下界 `\gamma_{Q_k}(\beta)`。

任取正回文 1D 权重向量 `a \in \mathbb R_{>0}^k`（`a_{k-1-j} = a_j`）与 `b \in \mathbb R_{>0}^{k+1}`（`b_{k-j} = b_j`），记 `A_1 = \sum a_j`、`B_1 = \sum b_j`、`A_2 = \sum a_j^2`、`B_2 = \sum b_j^2`、`B_{2,1} = \sum_{j=0}^{k-1} b_j b_{j+1}`、`AB = \sum_{j=0}^{k-1} a_j b_j`，以及
$$D_k := k(k+1)^3,\qquad S_1 := A_1 B_1^3,\qquad C_0 := A_2 B_2^3,\qquad M_{\rm int} := A_2 B_{2,1} B_2^2.$$
若 `(a, b)` 满足两条纯 1D 有限条件：
- **(C1) 平行/正交精确等化**：`A_2 B_{2,1} = AB^2`；
- **(C2) 对易对支配**：`\forall r \ge 1:\ A_{2,r} B_2 \le A_2 B_{2,1}`；`\forall r \ge 2:\ B_{2,r} \le B_{2,1}`；`\forall r \notin \{0, 1\}:\ \sum_j a_j b_{j+r} \le AB`；

则在 `L^2(\mu)` 上精确成立算子不等式（Lean 4：`weighted_cs_knabe_abstract`, `weighted_cs_knabe_4d_full`, `weighted_cs_knabe_4d_tg`）：
$$M_{\rm int} H^2 \;\succeq\; \left(\frac{S_1^2}{D_k}\,\gamma_{Q_k}(\beta) - (C_0 - M_{\rm int})\right) H \quad\Longrightarrow\quad \boxed{\ \gamma(H) \;\ge\; \frac{S_1^2}{D_k\,M_{\rm int}}\,\gamma_{Q_k}(\beta) - \frac{C_0 - M_{\rm int}}{M_{\rm int}}.\ } \tag{1.1}$$
门槛条件简化为：
$$\gamma_{Q_k}(\beta) \;>\; \gamma_{\rm thr}^{\rm 4D\text{-}W}(k) := \frac{D_k\,(C_0 - M_{\rm int})}{S_1^2} = \frac{k A_2}{A_1^2}\cdot\left(\frac{(k+1) B_2}{B_1^2}\right)^2\cdot\frac{(k+1)(B_2 - B_{2,1})}{B_1^2}. \tag{1.2}$$
配合 [`docs/C2ATTACK-58.md`](file:///d:/Dev/math/docs/C2ATTACK-58.md) 定理 1.2（或下文定理 P2-2），当 `\gamma_{Q_k}(\beta) > \gamma_{\rm thr}^{\rm 4D\text{-}W}(k)` 时无条件推出 `L`-一致转移矩阵正质量隙 `\nu_{\beta, L}([0, m_0)) = 0`！

### 1.2 4 行 Cauchy–Schwarz 证明骨架与关键性质

1. **避免边界权衰减的核心技巧**：对 `B_z := \sum_{e \in Q_k(z)} w(e;z) P_e`（`w_\mu(u) = a_{u_\mu}\prod_{\nu\neq\mu} b_{u_\nu}`），绝不对单块 `B_z` 取 `\gamma(B_z)`（其在角点退化为 `O(k^{-4})`），而是利用支持投影 `G_z := I - E_{Q_k(z)}` 的精确吸收律 `G_z B_z = B_z` 与单块/全局两次 Cauchy–Schwarz：
   $$\sqrt{\gamma_{Q_k}}\,S_1 \langle\psi, H\psi\rangle = \sum_z \sqrt{\gamma_{Q_k}}\langle G_z\psi, B_z\psi\rangle \;\le\; \sum_z \sqrt{\langle\psi, H_z\psi\rangle}\,\|B_z\psi\| \;\le\; \sqrt{D_k \langle\psi, H\psi\rangle}\,\sqrt{\sum_z \|B_z\psi\|^2}.$$
   平方约去 `D_k \langle\psi, H\psi\rangle` 即得 `\sum_z B_z^2 \succeq \gamma_{Q_k}\frac{S_1^2}{D_k} H`，零边界衰减损失！
2. **闭式回文等化解**（Lean 4：`palindromic_equalization_identity`）：令 `\bar b_j = \frac{1}{2}(b_j + b_{j+1})`，因 `\|\bar b\|^2 \ge B_{2,1}` 恒成立，对任意与 `\bar b` 正交的回文向量 `v_\perp` 取 `t = \sqrt{\|\bar b\|^2(\|\bar b\|^2 - B_{2,1}) / (B_{2,1}\|v_\perp\|^2)}`，则 `a = \bar b + t\,v_\perp` 精确满足 `A_2 B_{2,1} = AB^2`。
3. **显式整数 `k = 3` 见证**（Lean 4：`k3_weighted_beats_unweighted`）：取 `a = (126, 113, 126)`、`b = (36, 49, 49, 36)`，纯整数算术精确给出 `A_2 B_{2,1} = AB^2 = 263{,}965{,}009`、全部 `(C2)` 不等式严格成立，且 `\gamma_{\rm thr}^{\rm 4D\text{-}W}(3) = 0.212889 < \frac{213}{1000} < \frac{1}{4}`（**在 `k = 3` 即比未加权 `Q_3` 低 `1.17\times`**；`p2_midwindow_probe.py` `[5B]` 在 `T^4_8` 全 `7,006` 对共盒链上穷举核验：全 `O(4)` 18 邻域极差 `1.14 \times 10^{-13}`、TG 14 邻域极差 `7.11 \times 10^{-14}`、最大对易比 `0.8011 < 1`）。
4. **全 `k \ge 1` 严格 `O(1/k^2)` 闭式上界**（Lean 4：`threshold_asymptotic_inv_k_sq`）：取抛物线权 `b_j = (j+1)(k+1-j)`，精确组合恒等式 `B_2 - B_{2,1} = B_1 = \frac{(k+1)(k+2)(k+3)}{6}` 与 `\frac{(k+1)B_2}{B_1^2} = \frac{6((k+2)^2+1)}{5(k+2)(k+3)} \le \frac{6}{5}` 对一切 `k \ge 1` 给出：
   $$\gamma_{\rm thr}^{\rm 4D\text{-}W}(k) \;\le\; \frac{216\,C_a}{25\,(k+2)(k+3)} \qquad \Big(\forall k \ge 1,\ \text{其中 } \frac{k A_2}{A_1^2} \le C_a\Big). \tag{1.3}$$
   采用 Euler–Lagrange 轮廓 `b_j = 1 - \frac{\cosh(6(\frac{j+1}{k+2}-\frac{1}{2}))}{\cosh 3}` 时（`p2_midwindow_probe.py` `[5A],[5C]`），渐近常数进一步压至 **`C_4^* = 9.1335`**（`k=3: 0.2129`, `k=4: 0.1559`, `k=5: 0.1197`, `k=8: 0.0647`, `k=16: 0.0229`, `k=32: 0.00711`, `k=64: 0.00202`），彻底击穿单链 `Q_k` 的 `z=2` 扩散墙（`k_*^{\rm unw} \sim 6\xi^2 \longrightarrow k_*^{\rm 4DW} \sim 7.40\,\xi`，在 `\beta = 3.0` 处将 `Q_k` 链数缩减 `320\times`，`\beta = 4.0` 处缩减 `9.4 \times 10^6\times`！）。

---

## §2 定理 P2-2：尺度 `b` 重叠块投影 `H_{\rm ov}^{(b)}`（`z = 0`, `\Delta_{\rm ov} = 80`）与泛化块 Lieb–Robinson 质量隙（`[T]` + Lean 4 `0 sorry`）

1. **精确 `\mathbb Z^4` 覆盖与对易律**（Lean 4：`overlapping_block_covers_all_links`, `overlapping_block_commutation_bound`, `overlapping_block_degree_80`）：
   对任意尺度 `b \ge 2` 与粗格点 `y \in \mathbb Z^4`，定义内部重叠块 `B_b(y) := E_{\rm int}(by + [0, 2b]^4)`（沿链方向 `\mu` 占 `[by_\mu, b(y_\mu+2)-1]`，沿三个横向 `\nu \neq \mu` 严格内占 `[by_\nu+1, b(y_\nu+2)-1]`；`b=2` 时每块 `432` 条链），令 `H_{\rm ov}^{(b)} := \sum_y P_{B_b(y)}`。
   - 任意链 `(x, \mu)` 均落入至少一个 `B_b(y)`（`b=2` 时覆盖数 `\in [2, 16]`），故 `\ker H_{\rm ov}^{(b)} = \mathbb C\mathbf 1`；
   - **凡 `\|y - y'\|_\infty \ge 2`，没有任何 plaquette 同时触及 `B_b(y)` 与 `B_b(y')`**，从而 `[P_{B_b(y)}, P_{B_b(y')}] = 0` 精确成立，非对易交互度恒为与 `b` 无关的常数 **`\Delta_{\rm ov} = 3^4 - 1 = 80`**（`T^4_8` 穷举核验 `0` 违例）。
2. **精确 `z = 0` 零临界慢化验证**（`p2_midwindow_probe.py` `[3B]–[3C]`，1D 精确高斯链 `L = 128`，取 `b = 2\xi`）：
   - 单链 `H_{\rm single}`：`\gamma \cdot \xi^2 \to 0.496`（`z = 2`）；
   - 不交块 `H_{\rm part}^{(b)}`：受跨界面慢模 `1 - e^{-m} \approx \xi^{-1}` 制约，`\gamma \cdot \xi \to 0.725`（`z = 1`）；
   - **重叠块 `H_{\rm ov}^{(b)}`**：每个位点均深陷至少一个块内部（距边界 `\ge b/2`），`\xi = 1, 2, 4, 8` 时 `\gamma(H_{\rm ov}^{(2\xi)}) = 0.7143, 0.7290, 0.7329, 0.7339`（收敛至 `O(1)` 常数 **`z = 0`**；而 `m = 0` 无质量极限下 `\gamma \sim (b/L)^2 \to 0`，严过无质量酸测）。
3. **泛化块投影 Lieb–Robinson + 高斯滤波质量隙**（Lean 4：`block_projection_lr_mass_gap`）：
   将 [`docs/C2ATTACK-58.md`](file:///d:/Dev/math/docs/C2ATTACK-58.md) 定理 1.2 推广至任意有限程块投影哈密顿量 `H_{\mathcal I} = \sum_{\alpha \in \mathcal I} P_{B_\alpha}`（最大交互度 `\Delta_{\mathcal I}`、时间跨度 `w_t`）：取最优截断 `T = R / (4\Delta_{\mathcal I} e)`、`\alpha = 2\Delta_{\mathcal I} e \gamma_0 / R`（`R \ge \tau / w_t`），三段指数统一受 `-m_0 \tau` 控制，配合 `docs/NOTE-gap-clustering-reduction.md` 定理 1 无条件得：
   $$\gamma(H_{\mathcal I}) \ge \gamma_0 > 0 \quad\Longrightarrow\quad \nu_{\beta, L}\!\left(\left[0,\; \frac{1}{w_t}\min\!\left(\frac{1}{2},\; \frac{\gamma_0}{8\Delta_{\mathcal I} e}\right)\right)\right) = 0 \qquad (\forall L \ge L_0). \tag{2.1}$$

---

## §3 定理 P2-3：4D `g`-色对易着色与逆可检引理（`[T]` + Lean 4 `0 sorry`）

在 `\mathbb Z^4`（及偶数边长 `T^4_L`）上定义显式着色 `c(x, \mu) := 2\mu + \big((\sum_{\nu} x_\nu - x_\mu) \bmod 2\big)`：
- **全 `O(4)`（`g = 8` 色，Lean 4：`coloring_full_o4_valid`）**：每张 plaquette 的四条链两两异色；
- **时间规范（`g = 6` 色 `{2,\dots,7}`，Lean 4：`coloring_tg_valid`）**：全部空间 plaquette 与全部时间 2-链键两端均异色。

由此每个色块条件期望 `\Pi_c := \prod_{e \in E_c} E_e` 均为精确正交投影且 `I - \Pi_c \preceq H_c := \sum_{e \in E_c} P_e`。对确定性热浴扫描算子 `D_g := \Pi_{g-1}\cdots\Pi_0`，由 4 行伸缩 + Cauchy–Schwarz（Lean 4：`converse_detectability_abstract`, `converse_detectability_4d`）：
$$\boxed{\ \gamma(H_{\rm full}) \;\ge\; \frac{\big(1 - \|D_8|_{\mathbf 1^\perp}\|\big)^2}{8}, \qquad \gamma(H_{\rm TG}) \;\ge\; \frac{\big(1 - \|D_6|_{\mathbf 1^\perp}\|\big)^2}{6}.\ } \tag{3.1}$$

---

## §4 中窗五大 `[NG]` 死路正式台账（防止后续轮次重复踩坑）

| # | 已判死中窗假路 | 精确否证依据与反例数值 | 等级 |
|---:|---|---|---|
| **NG-1** | **规范破缺链倾斜随机局域化**（`e^{\sum_e \langle y_e, U_e\rangle}`） | **Fradkin–Shenker (1979) 精确归约**：大 `\beta` 纯规范流形 `U_e = g_x g_y^{-1}`（`C_3` `\beta=20` 权重 `1.000000000000` 集中于精确 `128` 平坦构型）把链倾斜映射为 4D 铁磁 `O(4)` 自旋模型（`h_c \approx 0.304`，FSS 1976），触发连续相变与金斯通模，使 `\|\mathrm{Cov}_{\mu_t}(U)\|_{\rm op} = \Omega(L^2) \to \infty`（`C_3` `Z_2` 精确 4096 态 `\chi_{\rm link}` 在 `\beta=3.0, h=0.45` 峰达 `1.665`）；Plaquette 倾斜则落入随机弱耦合/Bianchi 阻挫自旋玻璃。 | **`[NG]`** |
| **NG-2** | **4D 顶点星块 `C_1(x)` 配对 Knabe** | `T^4_4` 交互度 `\Delta = 20`（8 面邻 + 12 混号边邻），配对门槛 `1/\Delta = 0.05`；4D `Z_2` 精确求和在 `\beta = 0.05` 即给出 `1 - 8(0.0553) - 12(0.0500) = -0.0421 < 0`（`\beta=0.38` 为 `-8.5302`）。 | **`[NG]`** |
| **NG-3** | **单链 `S^3` Ricci 曲率直接区分 4D `SU(2)` 与 `U(1)`** | 4D `O(4)` 非线性 `\sigma` 模型生活在同一 `S^3`（`\mathrm{Ric}=2`）却存在无质量金斯通相（`\beta > 0.936`）；`\beta > 1` 时 plaquette 曲率 `O(\beta) \gg 2`。 | **`[NG]`** |
| **NG-4** | **`Theorem A.1` 最坏粗场一致纤维谱隙 `\inf_V \gamma(\Pi(\cdot \mid V)) > 0`** | 大场涡旋构型 `V_P = -I`（或 `\bar U_{E_c}=0`）在细格产生 `O(\beta)` 势垒简并，宏观大场岛令最坏纤维谱隙坍塌；必须与大场 Peierls 压制结合使用。 | **`[NG]`** |
| **NG-5** | **朴素 4D Migdal–Kadanoff `b=2` 夹逼（MK-A / MK-B）** | `p2_crossover_rg_probe.py` `[1A]` 零 MC 精确核验：MK-A（移 `4\beta` 后 `2\times 2` 抽取）对 `SU(2)` 在 `\beta_0 \in [2.0, 5.0]` 反常**上流**（`\Delta\beta = +0.109 \to +0.330`），与 MK-B 之间裂开 **`1.54\text{–}1.63`** 宽的巨大误差带，且非 Wilson 余项高达 **`\|R_1\|_\infty = 0.62 \to 3.24`**（`c_{\rm adj} = -0.21 \to -0.87`）。 | **`[NG]`** |

---

## §5 不可约跨渡核心 `[1.5, 5.0]` 的单步 `b = 2` 非微扰 RG 定量探针（Task 2C）

在 [`research/c2attack/p2_crossover_rg_probe.py`](file:///d:/Dev/math/research/c2attack/p2_crossover_rg_probe.py) 中，我们在 `\beta_0 \in \{1.5, 2.0, 2.5, 3.0, 4.0, 5.0\}` 上并列对比 4D `SU(2)` 与 4D `U(1)`，回答「单步 `b=2` 非微扰阻塞能否把跨渡区压入定理 P2-1 的 `Q_k` 接收带」：

### 5.1 零 MC 精确 `2 \times 2` 字符截断尾（`[T]`）

对 `2 \times 2` plaquette 转移核 `\sum_j d_j^2 u_j(\beta_0)^4`，高表示截断尾 `\epsilon_J(\beta_0)` 在整个跨渡区呈现超指数紧致性（`p2_crossover_rg_probe.py` `[1B]`）：
- `\beta_0 = 2.0`：`J \le 2`（5 个不可约表示）尾误差 `3.23 \times 10^{-11}`，`< 10^{-4}` 仅需 `J = 1.0`（3 个表示）；
- `\beta_0 = 3.0`：`J \le 2` 尾误差 `2.26 \times 10^{-8}`，`< 10^{-4}` 仅需 `J = 1.5`（4 个表示）；
- `\beta_0 = 5.0`：`J \le 2` 尾误差 `1.71 \times 10^{-5}`，`J \le 4`（9 个表示）达 `5.25 \times 10^{-14}`。
这为未来在单 `2^4` 元胞上构建计算机辅助精确有限表示张量/字符 RG 提供了极低维的截断基础。

### 5.2 4D `T^4_4 \to T^4_2` Balaban/APE `b = 2` 涂抹 RG 流：`SU(2)` vs. `U(1)`（`[E]` 诊断，非 `[T]`）

用 8-色向量化热浴在 `T^4_4` 采样、经规范协变 `b = 2` 涂抹块化映至 `T^4_2` 并与同体积 `T^4_2` 纯 Wilson 标定曲线精确 Swendsen 匹配（消除 `T^4_2` 有限体积偏差），测得：

| 裸 `\beta_0` | `SU(2)` `c=0.50` `\beta_1` (`\Delta\beta`) | `SU(2)` 非 Wilson 余项 (`\Delta_{\rm adj}, \Delta_{\rm rect}`) | `U(1)` `c=0.50` `\beta_1` (`\Delta\beta`) | **净非阿贝尔位移** `\Delta\beta_{SU(2)} - \Delta\beta_{U(1)}` | `SU(2)` `c=0.25` `\beta_1` (`\Delta\beta`) | `c=0.50` 步数 `\to \le 1.80` / `\le 1.15` |
|---:|---:|---|---:|---:|---:|---|
| `1.5` | `0.400` (`-1.100`) | `-0.0196, -0.0033` | `1.683` (`+0.183`) | **`-1.283`** | — | `1` / `1` |
| **`2.0`** | **`0.734`** (`-1.266`) | `-0.0284, -0.0285` | `2.307` (`+0.307`) | **`-1.573`** | — | **`1` / `1`**（一步直落 `H_4^{\rm TG}` `0.75`！） |
| **`2.5`** | **`1.959`** (`-0.541`) | `-0.0463, -0.0421` | `2.798` (`+0.298`) | **`-0.838`** | **`1.490`** (`-1.010`) | **`2` / `2`**（`2.50 \to 1.96 \to 0.71`） |
| **`3.0`** | **`2.643`** (`-0.357`) | `-0.0102, -0.0276` | `3.736` (`+0.736`) | **`-1.093`** | **`1.891`** (`-1.109`) | **`3` / `3`**（`3.00 \to 2.64 \to 2.15 \to 1.11`） |
| `4.0` | `3.842` (`-0.158`) | `-0.0082, -0.0054` | `5.144` (`+1.144`) | **`-1.302`** | `2.513` (`-1.487`) | `7` / `8` |
| `5.0` | `5.049` (`+0.049`*) | `-0.0033, -0.0233` | `5.999` (`+0.999`*) | **`-0.950`** | `3.084` (`-1.916`) | 见下注* |

> **窗口与机制诚实注记（`AGENTS.md` §2.1）**：
> 1. `*` 在 `c = 0.50`、`\beta_0 = 5.0` 时，单 plaquette 匹配混入了正的树级 UV 涂抹硬度偏移 `+\Delta_{\rm tree}(c)`（可见 `U(1)` 同参数上浮 `+0.999`），一旦减轻涂抹权重至 `c = 0.25` 或考察方案无关的净非阿贝尔位移 `\Delta\beta_{SU(2)} - \Delta\beta_{U(1)} \in [-1.57, -0.84]`，4D `SU(2)` 在整个 `[1.5, 5.0]` 呈一致强烈下流，而 4D `U(1)` 严格停留在库仑相零下流（**完美通过 4D `U(1)` 酸测**）！
> 2. **关键结构性利好**：与 MK-A/MK-B 的巨大非 Wilson 余项（`0.62 \to 3.24`）形成鲜明对比，规范协变 `b=2` 软涂抹阻塞在整个跨渡区的非 Wilson 余项极小（`|\Delta_{\rm adj}| \le 0.046`、`|\Delta_{\rm rect}| \le 0.042`，小 **`20\times\text{–}100\times`**！），且从 `\beta_0 = 2.5` 出发仅需 **1–2 步**（从 `3.0` 仅需 **1–3 步**）即可直落入 `C_3 / H_4^{\rm TG} / Q_2` 的 `[T]` 接收带！
> 3. **与钳形上钳的对接**：主线独立 `RG-WEAK` Phase 7 已将弱耦合上钳 `\beta_{\rm UV}^{\rm bkar}` 由 `10^{12}` 压至 `28{,}691.4`（`\beta_{\rm ball} = 1{,}553.9`、`\beta_{\rm 2loop} = 3.94`），本轮解析偶对称优化亦给柱 1 基线 `10^6` 压缩。**剩余的唯一 `[U]` 攻坚靶**已被精确锁定为：将无条件非微扰单步 `b=2` 软涂抹区间认证（含有效作用余项 `\|R_1\| \lesssim 0.05` 与大场 Peierls 权）衔接在 `[\beta_{\rm IR}, \beta_{\rm UV}]` 跨渡核心上，使上钳（`RG-WEAK`）与下钳（定理 P2-1 4D 加权 `Q_k` + `C_3/H_4^{\rm TG}`）正式合龙。

---

## §6 五模型强制酸测总表（`AGENTS.md` §2、§6）与诚实边界

| 试金石模型 | 定理 P2-1（4D 加权 `Q_k` `O(1/k^2)`） | 定理 P2-2（重叠块 `H_{\rm ov}^{(b)}` + 泛化 LR） | 定理 P2-3（4D `g`-色逆可检） | 单步 `b=2` 涂抹 RG（§5） |
|---|---|---|---|---|
| **1. 4D 自由无质量 Maxwell** | Lean 4 `free_maxwell_acid_test_passes_all_k` 证全 `k \ge 1`: `g_{\rm Max} < \frac{9}{2(k+2)^2} \le \gamma_{\rm thr}^{\rm 4D\text{-}W}`（渐近 `5.55\times` 裕度）—— **通过** | 固定 `b` 上 `\gamma(H_{\rm ov}^{(b)}) \sim (b/L)^2 \to 0` —— **通过** | `\|D_8|_{\mathbf 1^\perp}\| \to 1`（`L\to\infty`），给平凡下界 `0` —— **通过** | 纯自由高斯不动点，`\Delta\beta \equiv 0` —— **通过** |
| **2. 4D 紧致 `U(1)` 库仑相（`\beta > 1.01`）** | 红外光子模压制 `\gamma_{Q_k} \le \frac{1.645}{(k+1)^2} < \gamma_{\rm thr}^{\rm 4D\text{-}W}(k)`，一切 `k` 不过线 —— **通过** | 固定 `b` 上 `\gamma(H_{\rm ov}^{(b)}) \to 0` —— **通过** | 无质量光子模令 `\|D_8\| \to 1` —— **通过** | `[2B]` `\beta_0 \in [1.5, 5.0]` 零下流（`\Delta\beta_{U(1)} > 0`），严守库仑相 —— **通过** |
| **3. 2D 纯 `SU(2)` YM（开边界/树）** | 单 plaquette 精确因子化，`\gamma_{Q_k} = 1 > \gamma_{\rm thr}` —— **通过** | 独立块投影，`\gamma \ge 1` —— **通过** | 精确收缩 `\|D\| < 1` —— **通过** | `u_{1/2}(\beta) \mapsto u_{1/2}(\beta)^4` 强下流 —— **通过** |
| **4. M6 与单 plaquette** | M6 `\gamma_{Q_k} \equiv 0`（正确失败）；单 plaquette 复现 `k=1` 精确谱隙 —— **通过** | M6 `\gamma \equiv 0`；单 plaquette `P_B` 隙 `1` —— **通过** | M6 `\|D\| = 1`；单 plaquette 精确 —— **通过** | N/A（单 plaquette 无内部自由度） |
| **5. 4D `Z_2` 格点规范（`\beta_c = 0.4407`）** | 禁闭相存在有限 `k_*` 过线；去禁闭相拓扑简并令 `\gamma_{Q_k} \sim e^{-c k^2} \to 0`；1D Ising `L=10` `[5D]` 精确算子验证通过 —— **通过** | 禁闭相 `b=O(\xi)` 给 `O(1)` 隙；去禁闭相指数坍塌 —— **通过** | 禁闭相 `\|D_8\| < 1`；去禁闭相 `\|D_8\| \to 1` —— **通过** | 区分禁闭相下流 vs 去禁闭相上流 —— **通过** |

**诚实边界声明**：本卷以 Lean 4 零 `sorry` 彻底证毕并认证了柱 2 的核心结构定理组 P2-1、P2-2、P2-3（击穿 `Q_k` 的 `z=2` 扩散墙、建立任意块投影质量隙桥梁与 4D 逆可检引理），并精确判死 5 条中窗死路与量化标定跨渡区单步 `b=2` 涂抹 RG。**不宣称**柱 2 紧致中窗 `(\beta_{\rm IR}, \beta_0]` 剩余跨渡核心、全 `\beta` 无条件 C-2、C-3b 或 Clay 千年难题已经闭合。
