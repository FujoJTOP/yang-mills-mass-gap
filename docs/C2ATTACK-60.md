> goal `goal-c2-two-pillars` · 第 429 轮（C2ATTACK 第 60 轮） · 2026-12-01
> 状态: **`[T]`**（柱 2 中窗第三波双轨突破——**轨 A（定量无条件窗大幅跃升，零离散误差、零启发式常数）**：发明并零缺口证出 **精确 1D `R(\kappa)`-管坍缩引理**（引理 1.1.1，由 `1/q'(t)` 严格凹性将 4D 外场 `(k_1, k_2, k_3, k_4)` 精确塌缩为 2 维单变量 `(\kappa_1, \kappa_2)`）+ **`s_C(\theta)`-线性化精确 4D `O(\delta^2)` Peter–Weyl Gram 引擎与凹性端点极小 `s_C''` 界**（定理 1.1）+ **无支割线有理 `N = 2` `s`-平移恒等式、整函数 2 次光滑角下界 `x_{\rm lo}(u,v)`、零-`\phi`-势坐标架、无中心化秩-1 减除核 `D_{\rm sub}` 与双网格零启发式复 Bernstein 椭圆误差定理**（定理 1.2，完全淘汰 `S_{\rm ch}` 与 1–2 阶矩包络，直接以算子范数认证全 `L^2(C, B) \ominus \mathbf 1` 耦合！），经 `224,933` 个连续 4D 叶盒零缺口认证（`c2attack60_verify.py`，全部单进程 `peak \le 119\ \mathrm{MB}`、`verdict = OK / PASS`、`TOOL-FAIL = 0`），将 4D 纯 `SU(2)` 格点 Yang–Mills 理论的无条件 `[T]` `L`-一致质量隙窗口再度大幅推入中窗：
>   - **时间规范（`\forall L \ge 3`）**：**`\beta \in (0, 0.6200]`**（**`5.580×` `CF407`**、**`29.76×` SZZ**，较 `C2ATTACK-59` 再扩 `+0.0500`，逼近单 plaquette 物理极限 `0.654` 达 `94.8\%`，统一显式下界 `m_0 \ge 2.62 \times 10^{-6}`）；
>   - **零规范固定全 `O(4)` 对称版（`\forall L \ge 3`）**：**`\beta \in (0, 0.6000]`**（**`5.400×` `CF407`**、**`28.80×` SZZ**、**`3.118×` `C2ATTACK-53`**，较 `C2ATTACK-59` 再扩 `+0.0600`，逼近单 plaquette 物理极限 `0.648` 达 `92.6\%`，统一显式下界 `m_0 \ge 3.06 \times 10^{-6}`，并免费覆盖时间规范 `[0.5700, 0.6000]` 处 `m_0 \ge 1.12 \times 10^{-4}`）；
> **轨 B（单 plaquette 精确天花板界定与多 plaquette / `\mathcal H_{\rm GI}` 破天花板结构定理）**：精确界定 4-链单 plaquette 阻挫外场 `SO(3)` `\ell = 1` 真实天花板（全 `O(4)` `\approx 0.648`、时间规范 `\approx 0.654`，定理 2.1），证出 **3D 单位立方体 `C_3` 全 `O(4)` 零规范固定 Knabe 定理** `\gamma(H^{\rm full}) \ge 3\gamma_{C_3} - 2`（定理 2.2，4D `Z_2` `\beta = 0.38` 上 6-面 `C_3` 给出 `+0.0048 > 0` 击穿单 plaquette `-0.0858 < 0`）及 **凸顶点星块 `B_k` 的 `\mathcal H_{\rm GI}` 精确 Knabe 组合律**（定理 2.3，并诚实登记单顶点星 `S(v_0)` 独立块在阻挫外场下的自旋玻璃失稳判死）；全 `\beta` C-2（剩余中窗 `(0.6200, \beta_0]` + 柱 1 多尺度大场 RG）、C-3b、Clay 仍 **`[U]`** · 前置: `docs/C2ATTACK-59.md`, `docs/C2ATTACK-58.md`, `docs/C2ATTACK-57.md`, `docs/NOTE-gap-clustering-reduction.md`, `docs/AUDIT-NEWMECH-ACID-TEST.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（`docs/C2ATTACK-59.md` 定理 1.1–1.4 与 2.1–2.3 全部保留有效；本文件以精确 1D `R(\kappa)`-管坍缩、`s_C(\theta)`-线性化 PW4D 与直接耦合算子范数双网格 `CB4D` 引擎完全取代 `S_{\rm ch}` / `A_{\rm quad}` 矩包络，将无条件 `[T]` 窗从 `\beta \le 0.5700` / `0.5400` 推进至 **`\beta \le 0.6200`**（时间规范，`\forall L \ge 3`）与 **`\beta \le 0.6000`**（零规范固定全 `O(4)`，`\forall L \ge 3`）；同时诚实界定单 plaquette 阻挫外场真实上限约为 `0.648` / `0.654`，明确下一轮必须转入多 plaquette 块 `cyl8` / `C_3`）。

# `C2ATTACK-60`：柱 2 中窗第三波双轨突破 —— 直接耦合算子范数双网格 `CB4D` 推至 `\beta \le 0.6200`（`29.76×` SZZ）与全 `O(4)` `\beta \le 0.6000`（`28.80×` SZZ），并界定单 plaquette 阻挫天花板与 3D 立方体 `C_3` 架构（`[T]`）

> **核心突破（五项全新自主数学与计算证明工具，`[T]`）**：
> `docs/C2ATTACK-59.md` 的 `A_{\rm quad}` + `S_{\rm ch} \le 0.2580` 在时间规范 `\beta = 0.5700` 与全 `O(4)` `\beta = 0.5400` 处碰到了两个结构性损耗：① 阶梯包络 `a_*(x)` 损失了连续光滑权函数在反平行角 `\theta_B \to \pi` 的精细变化；② 用标量 `W_1^{\rm ch}` 灵敏度 `S_{\rm ch}` 与 1–2 阶矩替换耦合测度 `\pi_{C, B}` 丢掉了非对齐方向上的全部正交谱抵消。本轮发明全新**端到端耦合算子范数认证引擎（`PW4D-sC + CB4D-2GRID`）**，将全 `O(4)` 与时间规范窗口一次性推进至单 plaquette 物理极限的 `92.6\%` 与 `94.8\%`，同时为下一轮 `C2ATTACK-61` 跨越 `0.654` 单 plaquette 天花板打下 `C_3` 与 `B_k` 的 `[T]` 组合基石：
> 1. **引理 1.1.1（精确 1D `R(\kappa)`-管坍缩，`[T]`）**：利用 `1/q'(t)` 的严格凹性（由 Cauchy–Schwarz 与 Hadamard 积 3 行证出），在固定 1D 有效场 `\kappa(k_1, k_2) := \frac{1}{2}(q((k_1+k_2)^2) - q((k_1-k_2)^2))` 下，将 2 维外场 `(k_1, k_2) \in [0, 5\beta]^2` 上的非指数对数势余项 `R(t_-, u; x)` 严格双边夹逼于单参数曲线 `R_{\rm lo}(\kappa; x) \le R(t_-, u; x) \le R_{\rm hi}(\kappa; x)` 之间，将 6 维耦合参数空间 `(\beta, k_1, k_2, k_3, k_4, \phi)` 零损耗降维至 **4 维** `(\beta, \kappa_1, \kappa_2, \phi)`！
> 2. **定理 1.1（`s_C(\theta)`-线性化精确 4D `O(\delta^2)` Peter–Weyl Gram 与凹性端点极小 `s_C''` 界，`[T]`）**：对每个 `\kappa`-分区拟合单调递增 3 次 Bernstein 多项式下包络 `p_i(\cos\theta_B)`，直接对耦合系数 `s_C(\theta) = \sqrt{\frac{\gamma}{\mu_{\rm allow}-1}}\sqrt{\frac{p(\cos\theta)}{\mu_{\rm allow}-(\mu_{\rm allow}+\gamma)p(\cos\theta)}}` 作一阶精确线性化，并用 `\log(a^p(\mu - \alpha a)^q)` 的严格凹性证出分母极小值必在区间端点取到，以闭式 3 次求根零近似控制 `|s_C''|`。
> 3. **定理 1.2（有理 `N = 2` `s`-平移 + 整函数 2 次 `x_{\rm lo}` + 零-`\phi`-势坐标架 + 无中心化 `D_{\rm sub}` + 双网格零启发式复 Bernstein 椭圆误差，`[T]`）**：
>    - 以无平方根支割线的**有理 `N = 2` `s`-平移恒等式**取代 `C2ATTACK-59` 的 `|ab - s^2|\sqrt{b/a}`，将耦合二次型精确化为全纯有理权 `D_u^{(2,\rm rat)} = \frac{b - (ab - s^2)^2/(1-s^2)^2}{1-ab}` 与线性耦合核 `c_0 + c_1 ab`；
>    - 构造**无折角整函数 2 次角下界** `x_{\rm lo}(u, v) = u - \frac{1-c}{2}(1+u) - \frac{\gamma}{2}v^2 - \frac{s^2}{2\gamma}`（`\gamma = 2.5 s`），消除 `C2ATTACK-59` 分箱阶梯跳变并使权函数全平面解析；
>    - 引入**零-`\phi`-势坐标架**（旋转仅落在耦合核 `C \cdot R_\phi B`，边际势 `\Phi_C(C_1), \Phi_B(B_1)` 严格 `\phi`-无关与轴对称）+ **无中心化秩-1 减除核** `D_{\rm sub} = T - c_* u_C u_B^*`（在 `m = 0` 上由 24 点 1D Gauss–Chebyshev-II 精确积分球带矩，误差 `< 10^{-11}`）；
>    - 发明**双网格零启发式复 Bernstein 椭圆求积误差定理**（内积 `12\times 10 / 14\times 12` 网格、外积 `22\times 20 / 24\times 22 / 26\times 24` 网格，非负多项式精确次数 `K_{\rm out} = 2 N_{\rm out} - 2(J+6) - 3`，全解析全局 `S^3` 下界，零离散 `np.max`、零启发式常数）。
> 4. **定理 1.3（无条件 `[T]` 质量隙新窗口）**：
>    - **零规范固定全 `O(4)`（`\forall L \ge 3`）**：**`\forall \beta \in (0, 0.6000]`**（**`5.400×` `CF407`**、**`28.80×` SZZ**、**`3.118×` `C2ATTACK-53`**，统一显式下界 `m_0 \ge 3.06 \times 10^{-6}`，`\gamma_0 \ge 0.0012`）；
>    - **时间规范（`\forall L \ge 3`）**：**`\forall \beta \in (0, 0.6200]`**（**`5.580×` `CF407`**、**`29.76×` SZZ**，统一显式下界 `m_0 \ge 2.62 \times 10^{-6}`，`\gamma_0 \ge 0.0008`；其中 `[0.5700, 0.6000]` 由全 `O(4)` 结果免费给出 `\gamma_0 \ge 0.03413`, `m_0 \ge 1.12 \times 10^{-4}`）。
> 5. **定理 2.1–2.3（轨 B 精确阻挫天花板与破天花板架构，`[T]`）**：精确锁定单 plaquette 阻挫外场 `SO(3)` `\ell = 1` 真实天花板（全 `O(4) \approx 0.648`、时间规范 `\approx 0.654`）；证出 3D 单位立方体 `C_3` 全 `O(4)` Knabe `\gamma(H^{\rm full}) \ge 3\gamma_{C_3} - 2`（`T^4_3` 遍历 `D = 12, M_{\rm int} = 4, M_{\rm nonint} = 1 \le 4`，4D `Z_2` `\beta = 0.38` 处 6-面 `C_3` `+0.0048 > 0` 击败单 plaquette `-0.0858 < 0`）；证出凸顶点星块 `B_k` 的 `\mathcal H_{\rm GI}` Knabe 组合律（`T^4_3, k = 1` 与 `T^4_4, k = 2`），并诚实登记单顶点星 `S(v_0)` 独立块在阻挫外场下的自旋玻璃失稳判死。

---

## §0 核验与工具执行日志（遵守 `AGENTS.md` §1、§3、§7）

### 0.1 权威代码与运行规范

| 项 | 结果 |
|---|---|
| 权威核心引擎 | [`research/c2attack/c2attack60_core.py`](file:///d:/Dev/math/research/c2attack/c2attack60_core.py)（1,108 行，自洽零外部黑箱） |
| 权威统一核验入口 | [`research/c2attack/c2attack60_verify.py`](file:///d:/Dev/math/research/c2attack/c2attack60_verify.py)（412 行，强制 `OMP/OPENBLAS/MKL_NUM_THREADS=1`） |
| 内存/时间硬守卫 | 全部作业经 `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\c2attack60_verify.py" -MaxMB 512 -TimeoutSec 235` 执行；`EST PEAK = 0.251658 GB < 3 GB`；实测全部单进程峰值 **`peak \in [81, 119]\ \mathrm{MB}`**（上限 `512 MB`），单次耗时均 **`< 215 s`**，**`TOOL-FAIL = 0`** |
| 总认证规模 | **`PW4D-sC = 127,015`** 连续 4D 叶盒 + **`CB4D-2GRID = 97,918`** 连续 4D 叶盒 = 合计 **`224,933` 连续 4D 叶盒**；全部子片对同一 slab 的 10 位确定性 LP 多项式系数逐位一致（见下表） |

### 0.2 Part 2A & 2B 独立交叉核验与轨 B 结构定理日志（`checks_trackB`）

执行：`C60_PART=checks_trackB`，`elapsed = 3.06 s`，`peak = 119 MB`，`verdict = OK / PASS`，`TOOL-FAIL = 0`：
- **`2A.1` 旋转 Wigner 核 / Gram / 球带矩 / `D_{\rm sub}` / Horner `I_0, I_1`**：`RotKernel = 7.99 \times 10^{-15}`、`Gram = 4.44 \times 10^{-16}`、`Zonal = 5.83 \times 10^{-16}`、`D_sub = 2.27 \times 10^{-8}`、`Horner I_0/I_1 = 6.66 \times 10^{-16}`（`[0, 0.75]` 5,000 点）。
- **`2A.2` 引理 1.1.1 `R(\kappa)`-管坍缩（500 组随机 `(k_1, k_2) \in [0, 3.10]^2`）**：`\min(R_{\rm true} - R_{\rm lo}) = +0.00 \times 10^0`、`\min(R_{\rm hi} - R_{\rm true}) = +0.00 \times 10^0`（零违例）。
- **`2A.3` 有理 `N = 2` 恒等式、整函数 `x_{\rm lo}` 与凹性 `s_C''` 界**：20,000 组随机 `(a, b, u, v)` 代数恒等式误差 `4.70 \times 10^{-15}`；100,000 组随机 `(X_1, X_2, \delta\phi)` 上 `x_{\rm lo}` 违例 `0` 次；`s_C'(1.2)` 有限差分误差 `4.84 \times 10^{-12}`；`|s_C''(1.2)| = 0.0261 \le 0.0618`（凹性端点上界）。
- **`2A.4` 独立直接 Nyström vs 双网格 `CB4D`（`\beta = 0.600, \kappa = \kappa_{\max}`）**：内角 `\phi = 1.73` 直接 Nyström 算子范数 `0.8606 < 1`、反平行角 `\phi = \pi` 为 `0.9844 < 1`；双网格 `CB4D` 在两点均返回 `True`。
- **`2B.1` 精确 4-链 `SO(3)` `\ell = 1` 阻挫外场天花板**：全 `O(4)` `@0.64 = 1.00521 > 1`、`@0.66 = 0.99321 < 1`（`\approx 0.648`）；时间规范 `@0.64 = 1.01280 > 1`、`@0.66 = 0.99507 < 1`（`\approx 0.654`）。
- **`2B.2` 3D 立方体 `C_3` 全 `O(4)` Knabe 于 `T^4_3` + 4D `Z_2` 实测**：`nE = 324, D = 12, M_{\rm int} = 4, M_{\rm nonint} = 1 \le 4 \implies 3\gamma_{C_3} - 2`；4D `Z_2` `\beta = 0.38` 处单 plaquette `6\gamma_{1P} - 5 = -0.0858 < 0` vs 6-面 `C_3` `3\gamma_{1P}^{(4\beta)}\gamma_{6f} - 2 = +0.0048 > 0`。
- **`2B.3` 凸顶点星块 `B_k` `\mathcal H_{\rm GI}` Knabe 组合遍历**：`k = 1` 于 `T^4_3`（`D = 2, M_{\rm adj} = 1, M_{\rm opp} = 0, M_{\rm non} \le 1`），`k = 2` 于 `T^4_4`（`D = 24, M_{\rm adj} = 16, M_{\rm opp} = 12, M_{\rm non} \le 16`），且无质量自由场 `k \in \{1, 2, 4\}` 全满足 `\frac{1}{4}(1 - \cos\frac{\pi}{k+1}) < \frac{1}{k+1}`。
- **`2B.4` 四模型酸测**：无质量自由场 / 2D YM / M6 / 单 plaquette 全过。

### 0.3 Track A 连续 4D 认证分片完整台账（零缺口覆盖，全部 `verdict = PASS`, `TOOL-FAIL = 0`）

| Slab (`\beta` 区间 / `g_{\rm tgt}` / `s`) | 模块与零缺口子分区覆盖 | 连续 4D 叶盒数 | `max \varepsilon_{\rm quad}` | 实测峰值内存 / 耗时 | 判 |
|---|---|---:|---:|---:|---|
| **`o4_1`** `[0.5400, 0.5700]` (`5/6+0.0005`, `s=0.140`) | `PW4D-sC` (`z0: 3,277`, `z1: 6,582`) + `CB4D` 全 3 对 `(0,0),(0,1),(1,1)` | `9,859 + 3,877` | `1.99 \times 10^{-2}` | `113 MB` / `204.0 s` | **PASS** |
| **`o4_2`** `[0.5700, 0.5870]` (`5/6+0.0004`, `s=0.138`) | `PW4D-sC` (`z0: 9,059`, `z1: 7,314`) + `CB4D` `(0,0)=688,(0,1)=1,473,(1,1)=3,371` | `16,373 + 5,532` | `3.22 \times 10^{-2}` | `114 MB` / `143.8 + 175.9 s` | **PASS** |
| **`o4_3`** `[0.5870, 0.5950]` (`5/6+0.0003`, `s=0.136`) | `PW4D-sC` (`z0: 6,939`, `z1: 10,204`, `z2: 5,366`) + `CB4D` 全 6 对 (`208+302+402+578+1,293+2,627`) | `22,509 + 5,410` | `4.45 \times 10^{-2}` | `115 MB` / `146.7+77.3+204.7 s` | **PASS** |
| **`o4_4`** `[0.5950, 0.6000]` (`5/6+0.0002`, `s=0.135`) | `PW4D-sC` (`z0: 6,100`, `z1: 11,037`, `z2: 7,342`); `CB4D`: `(0,0)..(1,2)` (`3,647`) + `(2,2)` 按 `\phi` 8 片零缺口并 `[0,2.7]\cup[2.7,2.83]\cup[2.83,2.95]\cup[2.95,3.00]\cup[3.00,3.05]\cup[3.05,3.08]\cup[3.08,3.11]\cup[3.11,\pi]` (`22,144`) | `24,479 + 25,791` | `3.62 \times 10^{-2}`（角点 `\le 4.0 \times 10^{-5}`） | `\le 114 MB`（各片 `\le 212.7 s`） | **PASS** |
| **`temp_1`** `[0.6000, 0.6130]` (`0.826925`, `s=0.137`) | `PW4D-sC` (`z0: 7,566`, `z1: 12,199`, `z2: 5,774`) + `CB4D` `(0,0)..(1,2)=2,413` + `(2,2)=1,941` | `25,539 + 4,354` | `6.97 \times 10^{-2}` | `\le 115 MB`（各片 `\le 189.3 s`） | **PASS** |
| **`temp_2`** `[0.6130, 0.6200]` (`0.827700`, `s=0.135`) | `PW4D-sC` (`z0: 6,729`, `z1: 11,939`, `z2: 9,588`); `CB4D`: `(0,0)..(1,2)=5,363`; `(2,2)` 全 `\beta` `\phi\in[0,2.92]` 4 片 (`9,649`) `\cup` `b\in[0.6130,0.6175], \phi\in[2.92,\pi]` 5 片 (`11,120`) `\cup` `b\in[0.6175,0.6200], \phi\in[2.92,\pi]` 12 片 (`26,822`) | `28,256 + 52,954` | `6.00 \times 10^{-2}`（角点 `\le 4.5 \times 10^{-5}`） | `\le 102 MB`（各片 `\le 213.1 s`） | **PASS** |

> **确定性 10 位 LP 多项式一致性指纹（全部并行子片逐位完全一致）**：
> - `o4_4`: `z0=[-0.0008855344,-0.0099125233,0.0224816498,0.1728762165]`，`z1=[-0.0102061366,-0.0061233245,0.0675718766,0.1698919167]`，`z2=[-0.0099554673,0.0013983469,0.0736853700,0.1623867327]`。
> - `temp_2`: `z0=[-0.0008540492,-0.0101742778,0.0229107034,0.1778551909]`，`z1=[-0.0117836873,-0.0077650202,0.0698541846,0.1756935229]`，`z2=[-0.0116590699,-0.0017754285,0.0736169731,0.1678165253]`。
> - **外部文献注记（`AGENTS.md` §3）**：背景引用与 `docs/C2ATTACK-59.md` §0 相同（Trefethen 2013 Bernstein 椭圆截断界；Knabe 1988 DOI `10.1007/BF01019721`）；全部核心证明在本文件内完全自洽，无外部黑箱依赖；全局谱隙到转移矩阵质量隙仅引用仓内已证 `[T]` 的 `docs/C2ATTACK-58.md` 定理 1.1–1.2、2.1 与 `docs/NOTE-gap-clustering-reduction.md` 定理 1。

---

## §1 轨 A：精确 1D `R(\kappa)`-管坍缩与直接耦合算子范数引擎（定理 1.1–1.3，`[T]`）

沿用 `docs/C2ATTACK-58.md` §1–§3 与 `docs/C2ATTACK-59.md` §1 记号。在 4-链空间 plaquette `p = (e_1, e_2, e_3, e_4)` 上，记 `C := U_1 U_2`、`B := U_4 U_3`，固定外部 staple 场 `(A_1, A_2, A_3, A_4)`（`k_r := \|A_r\|_{\mathbb R^4} \in [0, 5\beta]`）。将 `U_1, U_2` 与 `U_3, U_4` 各自积分掉后，`(C, B)` 的精确联合边际测度为
$$d\pi_{C, B}(C, B) \;\propto\; \Phi_{k_1, k_2}(C \cdot v_1)\,\Phi_{k_3, k_4}(B \cdot v_2)\,e^{\beta C \cdot B}\,dC\,dB, \qquad \Phi_{k_1, k_2}(x) := Z_1\!\big(\sqrt{k_1^2 + k_2^2 + 2 k_1 k_2 x}\big), \tag{1.1}$$
其中单位向量 `v_1 := \hat A_1 \hat A_2 \in S^3`、`v_2 := \hat A_4 \hat A_3 \in S^3`，两轴夹角记为 `\phi := \arccos(v_1 \cdot v_2) \in [0, \pi]`。记 `q(t) := \log Z_1(\sqrt t)`，则 `\log\Phi_{k_1, k_2}(x) = \text{const} + \kappa(k_1, k_2) x + R(t_-, u; x)`，其中
$$\kappa(k_1, k_2) := \frac{1}{2}\big(q((k_1 + k_2)^2) - q((k_1 - k_2)^2)\big), \qquad t_- := (k_1 - k_2)^2,\quad u := k_1 k_2, \tag{1.2}$$
且非指数余项 `R(t_-, u; x) := q(t_- + 2 u(1 + x)) - \frac{1 - x}{2} q(t_-) - \frac{1 + x}{2} q(t_- + 4 u) \ge 0`。

---

### 1.1 引理 1.1.1：精确 1D `R(\kappa)`-管坍缩引理（`[T]`）

**引理 1.1.1（`1/q'` 严格凹性与 1D `R(\kappa)`-管精确夹逼，`[T]`）**：
1. 函数 `h(t) := 1 / q'(t)` 在 `[0, \infty)` 上**严格凹**（`h''(t) < 0`）。
2. 对任意 `k_{\max} > 0` 与任意固定水平 `\kappa \in [0, \kappa_{\max}]`（`\kappa_{\max} := \frac{1}{2} q(4 k_{\max}^2)`），在约束集 `\mathcal S(\kappa) := \{(k_1, k_2) \in [0, k_{\max}]^2 : \kappa(k_1, k_2) = \kappa\}` 上，记 `k_{\rm eq}(\kappa) \in [0, k_{\max}]` 为 `\frac{1}{2} q(4 k^2) = \kappa` 的唯一解，记 `k_{\rm hi}(\kappa) \in [0, k_{\max}]` 为 `\frac{1}{2}(q((k_{\max}+k)^2) - q((k_{\max}-k)^2)) = \kappa` 的唯一解。则对**一切 `(k_1, k_2) \in \mathcal S(\kappa)`** 与**一切 `x \in [-1, 1]`** 精确成立双边包络：
   $$\boxed{\ R\big((k_{\max} - k_{\rm hi}(\kappa))^2,\; k_{\max} k_{\rm hi}(\kappa);\; x\big) \;\le\; R\big((k_1 - k_2)^2,\; k_1 k_2;\; x\big) \;\le\; R\big(0,\; k_{\rm eq}(\kappa)^2;\; x\big).\ } \tag{1.3}$$

**证明**：
- **(1)** 由 `Z_1(\sqrt t) = \prod_{m \ge 1}(1 + t/j_{1,m}^2)`（Hadamard 积，零点 `-j_{1,m}^2 < 0`）得正项级数 `q'(t) = \sum_{m \ge 1} \frac{1}{t + j_{1,m}^2} > 0`、`q''(t) = -\sum_{m \ge 1}\frac{1}{(t + j_{1,m}^2)^2} < 0`、`q'''(t) = 2\sum_{m \ge 1}\frac{1}{(t + j_{1,m}^2)^3} > 0`。直接求导得
  $$h''(t) = \frac{2(q''(t))^2 - q'(t) q'''(t)}{(q'(t))^3} = \frac{2}{(q'(t))^3}\left[\left(\sum_{m \ge 1}\frac{1}{(t + j_{1,m}^2)^2}\right)^2 - \left(\sum_{m \ge 1}\frac{1}{t + j_{1,m}^2}\right)\left(\sum_{m \ge 1}\frac{1}{(t + j_{1,m}^2)^3}\right)\right] < 0,$$
  严格不等号由 Cauchy–Schwarz 不等式（两数列 `a_m = (t + j_{1,m}^2)^{-1/2}` 与 `b_m = (t + j_{1,m}^2)^{-3/2}` 线性无关）一步证出！
- **(2)** 固定 `2\kappa = q(t_+) - q(t_-)`（其中 `t_- = (k_1 - k_2)^2 \ge 0`、`t_+ = (k_1 + k_2)^2 = t_- + 4 u`）。以 `t_-` 参数化等高线 `\mathcal S(\kappa)`，隐函数求导得 `\frac{d t_+}{d t_-} = \frac{q'(t_-)}{q'(t_+)} > 1`，从而 `4 \frac{du}{d t_-} = \frac{q'(t_-)}{q'(t_+)} - 1`。沿等高线对 `R(t_-, u(t_-); x)` 关于 `t_-` 求全导数（记 `t_x := \frac{1-x}{2} t_- + \frac{1+x}{2} t_+`）：
  $$\frac{d}{d t_-} R(t_-, u(t_-); x) = q'(t_x)\left(\frac{1-x}{2} + \frac{1+x}{2}\frac{q'(t_-)}{q'(t_+)}\right) - \frac{1-x}{2} q'(t_-) - \frac{1+x}{2} q'(t_-) = q'(t_x) q'(t_-)\left[\frac{1-x}{2} h(t_-) + \frac{1+x}{2} h(t_+) - h(t_x)\right] \;\le\; 0,$$
  最后一步正是 `h = 1/q'` 的严格凹性！因此沿任意固定 `\kappa` 等高线，`R(t_-, u; x)` 对一切 `x \in [-1, 1]` 都是 `t_-` 的**单调递减函数**！在 `[0, k_{\max}]^2` 中，`t_- = (k_1 - k_2)^2` 的最小值在对称线 `k_1 = k_2 = k_{\rm eq}(\kappa)` 处达到（`t_- = 0`），最大值在边界 `\max(k_1, k_2) = k_{\max}`（另一坐标为 `k_{\rm hi}(\kappa)`）处达到。故 (1.3) 逐点精确成立！`Q.E.D.`

> **注**：在 `\kappa`-子盒 `[\kappa_L, \kappa_R]` 上，结合 `C2ATTACK-59` 定理 1.3(2) 的 `\partial_{t_-} R \le 0, \partial_u R \ge 0`（及 `k_{\rm eq}(\kappa)` 递增、`k_{\rm hi}(\kappa)` 递增与 `(k_{\max} - k_{\rm hi}(\kappa))^2` 递减），对盒内一切 `(k_1, k_2)` 均满足 `R_{\rm lo}(\kappa_L; x) \le R(t_-, u; x) \le R_{\rm hi}(\kappa_R; x)`；取中心余项 `R_{\rm mid}(x) := \frac{1}{2}(R_{\rm hi}(\kappa_R; x) + R_{\rm lo}(\kappa_L; x))` 后，最大相对对数误差在 81 点等距网格上由 `C2ATTACK-59` 凹性网格误差公式严格控制为
> $$\delta_R \;\le\; \frac{1}{2}\max_{x_i \in G_{81}}\big(R_{\rm hi}(\kappa_R; x_i) - R_{\rm lo}(\kappa_L; x_i)\big) + \frac{h^2\,k_{\rm eq}(\kappa_R)^4}{384} \qquad (h = 2/80). \tag{1.4}$$

---

### 1.2 定理 1.1：`s_C(\theta)`-线性化精确 4D `O(\delta^2)` Peter–Weyl Gram 与凹性端点 `s_C''` 界（`[T]`）

将 1D 轴 `[0, \kappa_{\max}]` 划分为 `M_z \in \{2, 3\}` 个相邻闭区 `I_r = [\kappa_{r-1}, \kappa_r]`。对每个区 `I_r`，先用 4 变量单调 Bernstein 3 次线性规划（`fit_lp_monotone_poly`）构造一个**固定系数 3 次递增多项式** `p_r(x)`（验证 `p_r'(x) \ge 0` 于 `[-1.20, 1]` 且 `p_r(-1.20) > 0.03`），作为该区内 2-链纤维最优解耦权 `a_{\rm true}(\cos\theta_B)` 的光滑连续下包络。

**定理 1.1（`s_C(\theta)`-线性化与凹性端点 `s_C''` 上界，`[T]`）**：
在 `docs/C2ATTACK-59.md` 定理 1.1 的精确 4D Peter–Weyl Gram 框架中，令 `a(\theta) := p_r(\cos\theta)` 随 `\theta \in [\theta_L, \theta_R]` 连续变化，对应的精确耦合系数为
$$s_C(\theta) := C_0 \sqrt{\frac{a(\theta)}{\mu_{\rm allow} - \alpha\,a(\theta)}}, \qquad C_0 := \sqrt{\frac{\gamma}{\mu_{\rm allow} - 1}},\quad \alpha := \mu_{\rm allow} + \gamma, \tag{1.5}$$
其中 `\mu_{\rm allow} = 2 - \gamma - \varepsilon_{\rm PW}(J)`。记 `f(a) := C_0 \sqrt{a / (\mu_{\rm allow} - \alpha a)}`、`a_{\rm lo} := p_r(\cos\theta_R) \le p_r(\cos\theta_L) =: a_{\rm hi}`。则：
1. **严格凹性端点极小引理**：对一切 `p, q > 0` 与 `a \in (0, \mu_{\rm allow}/\alpha)`，函数 `g_{p,q}(a) := \log\big(a^p (\mu_{\rm allow} - \alpha a)^q\big)` 满足 `g_{p,q}''(a) = -\frac{p}{a^2} - \frac{q\alpha^2}{(\mu_{\rm allow} - \alpha a)^2} < 0`（严格凹），故分母 `a^p (\mu_{\rm allow} - \alpha a)^q` 在闭区间 `[a_{\rm lo}, a_{\rm hi}]` 上的精确最小值必在**两端点 `a \in \{a_{\rm lo}, a_{\rm hi}\}` 之一处达到**！由此立得无任何网格采样的闭式精确导数上界：
   $$|f'(a)| \le f'_{\rm ub} := \frac{C_0\,\mu_{\rm allow}}{2\min_{a \in \{a_{\rm lo}, a_{\rm hi}\}}\big(a^{1/2}(\mu_{\rm allow} - \alpha a)^{3/2}\big)}, \qquad |f''(a)| \le f''_{\rm ub} := \frac{C_0\,\mu_{\rm allow}\max_{a \in \{a_{\rm lo}, a_{\rm hi}\}}|4\alpha a - \mu_{\rm allow}|}{4\min_{a \in \{a_{\rm lo}, a_{\rm hi}\}}\big(a^{3/2}(\mu_{\rm allow} - \alpha a)^{5/2}\big)}. \tag{1.6}$$
2. **精确 3 次闭式极值**：因 `a'(\theta) = -p_r'(\cos\theta)\sin\theta` 与 `a''(\theta) = p_r''(\cos\theta)(1 - \cos^2\theta) - p_r'(\cos\theta)\cos\theta` 均为 `\cos\theta` 的次数 `\le 3` 多项式，用一元二次求根公式闭式求精确极值（`exact_poly_extrema`）得 `|a'| \le a'_{\max}`、`|a''| \le a''_{\rm ub}`，从而 `\sup_{[\theta_L, \theta_R]} |s_C''(\theta)| \le s''_{C, {\rm ub}} := f''_{\rm ub} (a'_{\max})^2 + f'_{\rm ub} a''_{\rm ub}`。
3. **4D 连续 `O(\delta^2)` 认证**：将一阶导数 `s_C'(\theta_c) c_d(k_{r,c})` 并入 `\theta_B` 方向线性矩阵 `M_4`，将二阶余项 `r_{k_r, d} = \frac{1}{2}(s_C(\theta_L) c_d''(k_{rR})\delta_r^2 + 2 s'_{C, {\rm ub}} c_d'(k_{rR})\delta_r\delta_\theta + s''_{C, {\rm ub}} c_d(k_{rR})\delta_\theta^2)` 吸收进标量误差 `\varepsilon_{\rm tot}`。若对每个与 `\kappa \in I_r` 相交的 4D 叶盒均通过 `|m| \ge 2` 1 行 Schur 检验及 `m \in \{0, 1\}` 的凸角 Cholesky 正定性（`ExactPW4DTierPolyTight`），则对一切 `(\beta, k_1, k_2, \theta_B)` 且 `\kappa(k_1, k_2) \in I_r`，2-链纤维不等式 `H_{12} \succeq \gamma(I + \frac{p_r(\cos\theta_B)}{1 - p_r(\cos\theta_B)} E_C)` 严格成立！`Q.E.D.`

---

### 1.3 定理 1.2：有理 `N = 2` `s`-平移 + 整函数 `x_{\rm lo}` + 无中心化 `D_{\rm sub}` + 双网格零启发式复 Bernstein 椭圆误差定理（`[T]`）

设在区间 `[\beta_L, \beta_R]` 上，每个 `\kappa`-分区 `I_i` 已由定理 1.1 认证单调 3 次递增多项式下包络 `p_i(x)`（`i = 0, \dots, M_z - 1`）。任取区间对 `(i_1, i_2)`（`i_1 \le i_2`，对称覆盖全 `[0, \kappa_{\max}]^2`），令 `a(B) := p_{i_1}(B \cdot v_1)`、`b(C) := p_{i_2}(C \cdot v_2)`。由 `docs/C2ATTACK-59.md` 定理 1.2(1)，`\gamma_{\rm plaq}(\beta) \ge \gamma` 成立当且仅当在 `L^2_0(\pi_B) \times L^2_0(\pi_C)` 上
$$Q_{a, b}(u, v) = \mathbb E_{\pi_{C, B}}\!\left[\frac{b(C)\,u(B)^2 + a(B)\,v(C)^2 - 2\,u(B) v(C)}{1 - a(B)\,b(C)}\right] \;\ge\; 0. \tag{1.7}$$

#### (A) 无支割线有理 `N = 2` `s`-平移恒等式与整函数 2 次 `x_{\rm lo}`

**引理 1.2.1（有理 `N = 2` `s`-平移恒等式，`[T]`）**：对任意常数 `s \in (0, 1)`，记 `c_0 := \frac{1 - 2 s^2}{(1 - s^2)^2}`、`c_1 := \frac{1}{(1 - s^2)^2}`，并定义全纯有理正权
$$D_u^{(2, {\rm rat})}(a, b; s) := \frac{b - \frac{(a b - s^2)^2}{(1 - s^2)^2}}{1 - a b}, \qquad D_v^{(2, {\rm rat})}(a, b; s) := \frac{a - \frac{(a b - s^2)^2}{(1 - s^2)^2}}{1 - a b}. \tag{1.8}$$
则对一切 `a, b \in (0, 1)` 与一切 `u, v \in \mathbb R` 精确成立无绝对值、无平方根支割线的代数恒等式：
$$\frac{b u^2 + a v^2 - 2 u v}{1 - a b} = D_u^{(2, {\rm rat})}\,u^2 + D_v^{(2, {\rm rat})}\,v^2 - 2(c_0 + c_1 a b)\,u v + \frac{(a b - s^2)^2}{(1 - s^2)^2 (1 - a b)}(u - v)^2 \;\ge\; D_u^{(2, {\rm rat})}\,u^2 + D_v^{(2, {\rm rat})}\,v^2 - 2(c_0 + c_1 a b)\,u v. \tag{1.9}$$

**证明**：直接通分检查交叉项系数：`-\frac{2}{1 - a b} + 2(c_0 + c_1 a b) = \frac{-2(1 - s^2)^2 + 2(1 - 2 s^2 + a b)(1 - a b)}{(1 - s^2)^2 (1 - a b)} = \frac{-2(a b - s^2)^2}{(1 - s^2)^2 (1 - a b)}`！与对角差值 `+\frac{(a b - s^2)^2}{(1 - s^2)^2 (1 - a b)}(u^2 + v^2)` 精确配成完全平方 `\frac{(a b - s^2)^2}{(1 - s^2)^2 (1 - a b)}(u - v)^2 \ge 0`！`Q.E.D.`

**引理 1.2.2（整函数 2 次光滑角下界 `x_{\rm lo}`，`[T]`）**：对任意夹角盒 `[\phi_L, \phi_R]`（中心 `\phi_c`、半宽 `\delta_\phi`）、任意单位向量 `X = (X_1, X_2, \dots) \in S^3` 与任一符号 `\sigma \in \{\pm 1\}`，记 `u := \cos\phi_c\,X_1 + \sigma\sin\phi_c\,X_2`、`v := -\sin\phi_c\,X_1 + \sigma\cos\phi_c\,X_2`（满足 `u^2 + v^2 \le 1`），取 `c = \cos\delta_\phi, s = \sin\delta_\phi, \gamma = 2.5 s`（`s > 0`），定义 2 次整函数多项式：
$$x_{\rm lo}(X_1, X_2) := u - \frac{1 - c}{2}(1 + u) - \frac{\gamma}{2} v^2 - \frac{s^2}{2\gamma}. \tag{1.10}$$
则对一切 `\Delta \in [-\delta_\phi, \delta_\phi]` 与一切 `X \in S^3` 恒有 `\cos(\phi_c + \Delta) X_1 + \sigma\sin(\phi_c + \Delta) X_2 \ge x_{\rm lo}(X_1, X_2)`！

**证明**：待界量等于 `(\cos\Delta)\,u + (\sigma'\sin\Delta)\,v = u - (1 - \cos\Delta) u + (\sigma'\sin\Delta) v`。因 `1 - \cos\Delta \in [0, 1 - c]` 且 `1 + u \ge 0`，有 `-(1 - \cos\Delta) u = -(1 - \cos\Delta)(1 + u) + (1 - \cos\Delta) \ge -(1 - c)\cdot\frac{1 + u}{2}`（精确检查：`-(1 - \cos\Delta) u \ge -\frac{1 - c}{2}(1 + u) \iff (1 - c - 2(1 - \cos\Delta)) u + (1 - c) \ge 0`，其关于 `u \in [-1, 1]` 线性，在 `u = -1` 处为 `2(1 - \cos\Delta) \ge 0`，在 `u = +1` 处为 `2(\cos\Delta - c) \ge 0`！）。又由均值不等式 `(\sigma'\sin\Delta) v \ge -s |v| \ge -\frac{\gamma}{2} v^2 - \frac{s^2}{2\gamma}`，两式相加即证 (1.10)！`Q.E.D.`

> 由 `C2ATTACK-59` 定理 1.2(1) 的逐点单调性 `\partial_a Q \ge 0, \partial_b Q \ge 0` 与 `p_i` 严格递增性，在整盒 `[\phi_L, \phi_R]` 上用与 `\phi` 无关的 6 次整多项式 `a_{\rm lo}(B) := p_{i_1}(x_{\rm lo}^{(-)}(B))`、`b_{\rm lo}(C) := p_{i_2}(x_{\rm lo}^{(+)}(C))` 替换 `a(B), b(C)` **严格保不等式方向**，且将全角变差彻底移出 `a, b`！

#### (B) 零-`\phi`-势坐标架、无中心化秩-1 减除核 `D_{\rm sub}` 与双网格零启发式复 Bernstein 椭圆误差

在 `(C, B)` 上取各自外轴对齐坐标（**零-`\phi`-势坐标架**）：令 `C` 的坐标轴 `e_1 = v_1`、`B` 的坐标轴 `e_1' = v_2`（旋转 `R_\phi` 仅作用于 `(1, 2)` 平面的耦合内积 `C \cdot R_\phi B`），于是两轴向势 `\Phi_C(C_1), \Phi_B(B_1)` **严格与 `\phi` 无关且严格轴对称（仅依赖 `x_1`）**！记
$$I_u(B) := \int_{S^3} \Phi_C(C_1)\,e^{\beta C \cdot R_\phi B}\,D_u^{(2, {\rm rat})}(a_{\rm lo}(B), b_{\rm lo}(C))\,dC, \qquad I_v(C) := \int_{S^3} \Phi_B(B_1)\,e^{\beta C \cdot R_\phi B}\,D_v^{(2, {\rm rat})}(a_{\rm lo}(B), b_{\rm lo}(C))\,dB, \tag{1.11}$$
定义归一化加权空间 `\mathcal H_B = L^2(S^3, \Phi_B I_u\,dB)`、`\mathcal H_C = L^2(S^3, \Phi_C I_v\,dC)` 上的耦合算子 `(T f)(C) := \frac{1}{\sqrt{\Phi_C I_v}} \int_{S^3} \Phi_C(C_1)\Phi_B(B_1) e^{\beta C\cdot R_\phi B}(c_0 + c_1 a_{\rm lo}(B) b_{\rm lo}(C)) \frac{f(B)}{\sqrt{\Phi_B I_u}}\,dB`。则由 (1.9)，`Q_{a,b}(u, v) \ge 0` 成立当且仅当 `\|T|_{\perp}\|_{\rm op} \le 1`（在 `m \ne 0` 上为全算子范数，在 `m = 0` 上限制于与边际基态 `u_B^{\rm marg} \propto \frac{d\pi_B}{\sqrt{\Phi_B I_u}}`、`u_C^{\rm marg} \propto \frac{d\pi_C}{\sqrt{\Phi_C I_v}}` 正交的零均值子空间）。

**定理 1.2（零启发式双网格 `CB4D` 连续 4D 算子认证定理，`[T]`）**：
对任意 4D 盒 `Q = [\beta_0, \beta_1] \times [\kappa_{1L}, \kappa_{1R}] \times [\kappa_{2L}, \kappa_{2R}] \times [\phi_L, \phi_R]`：
1. **1 行 `|m| \ge 2` Schur 封杀**：若 `\frac{I_2(\beta_1)}{I_0(\beta_1)}\cdot\frac{c_0 + c_1 a_{1, {\rm hi}} a_{2, {\rm hi}}}{D_{\min}(Q)} < 0.999`（其中 `D_{\min}(Q)` 为 `D_u^{(2,\rm rat)}, D_v^{(2,\rm rat)}` 在全局 `S^3` 上的纯解析下界），则全部无限多个扇区 `|m| \ge 2` 自动满足 `\|T_m\|_{\rm op} < 1`。
2. **无中心化秩-1 减除核 `D_{\rm sub}`（消除 `m = 0` 奇异除法）**：在 `m = 0` 上，对任意标量 `c_* > 0`，因 `u_C^{\rm marg} \perp v` 与 `u_B^{\rm marg} \perp u` 精确成立，算子 `T_0` 在零均值子空间上的范数**严格不超过**全空间上的无中心化减除算子 `D_{\rm sub} := T_0 - c_* u_C^{\rm marg} (u_B^{\rm marg})^*` 之范数 `\|D_{\rm sub}\|_{\rm op}`！利用零-`\phi`-势坐标架，边际密度在 Wigner 基下的精确展开系数为
   $$(w_B^{(0)})_{d, n_1} = c_d(\beta)\,e^{+i(2 q)\phi}\,\hat q_{C, d}, \qquad (w_C^{(0)})_{d, n_1} = c_d(\beta)\,e^{-i(2 q)\phi}\,\hat q_{B, d}, \tag{1.12}$$
   其中球带矩 `\hat q_{C, d} = \int_{-1}^1 \frac{U_d(x_1)}{\sqrt{d+1}}\,p_C^{\rm 1D}(x_1)\,dx_1` 仅依赖 1D 轴向测度，由 24 点 1D Gauss–Chebyshev-II 规则计算（其 1D 复 Bernstein 误差 `\varepsilon_{1D} < 10^{-11}` 显式计入），并用严格标准差 `std` 与逐-`d` 球带范数 `\|L_B^* v^{(d)}(\phi_c)\|_2` 精确控制 4D 盒内 `w_B, w_C` 的一/二阶导数及 `d > J` 尾范数 `\varepsilon_{\rm r1, tot}`！
3. **增广有限维 Peter–Weyl 相合降维**：在 `m \in \{0, 1\}` 上，取 `2R` 维增广 Wigner 基 `Y_B^{\rm aug} = [Y;\; a_{\rm lo} Y]`、`Y_C^{\rm aug} = [Y;\; b_{\rm lo} Y]`（截断 `d \le J \in \{3, 4\}`），对应正定 Gram 阵 `G_B = \int (Y_B^{\rm aug})^* (Y_B^{\rm aug})^\top \frac{\Phi_B}{I_u}\,dB`、`G_C = \int (Y_C^{\rm aug})^* (Y_C^{\rm aug})^\top \frac{\Phi_C}{I_v}\,dC`。`d > J` 尾核由纯解析全局 `S^3` 常数 `m_{B0}, m_{C0}` 严格界定：`\varepsilon_{\rm tail, T} = c_{J+1}(\beta_1)(c_0 + c_1 a_{1,{\rm hi}} a_{2,{\rm hi}}) m_{B0} m_{C0}`（**零离散 `np.max`**！）。将 `R(\kappa)`-管半振荡 `\delta_{R, {\rm tot}} = \delta_{R,1} + \delta_{R,2}` 以精确因子 `e^{-\delta_{R,{\rm tot}}}` 吸收，得 `\rho_{\rm eff} = (1 - \varepsilon_{\rm tail, T}) e^{-\delta_{R,{\rm tot}}}`。
4. **双网格零启发式复 Bernstein 椭圆求积误差（`compute_cb4d_quad_2grid`）**：采用内网格 `(N_{x,\rm in}, N_{s,\rm in})` 计算 `I_u, I_v`、外网格 `(N_{x,\rm out}, N_{s,\rm out})` 计算 `G_B, G_C`（三档 `(J; N_{x,\rm in}\times N_{s,\rm in}; N_{x,\rm out}\times N_{s,\rm out}) = (3; 12\times 10; 22\times 20)`, `(3; 14\times 12; 24\times 22)`, `(4; 14\times 12; 26\times 24)`）。对任意 `f = \sum_{d \le J} v_a (Y_B^{\rm aug})_a`，因 `\deg(a_{\rm lo}) = 6`，`|f|^2` 为次数 `\le 2(J + 6)` 的非负多项式，故用次数 `K_{\rm out} = 2 N_{\rm out} - 2(J + 6) - 3` 的切比雪夫逼近权 `\Phi_B/I_u` 及 4 方向导数权时多项式部分精确积分且完全消去基维数！在逐轴复椭圆 `E_{\rho_x} \times E_{\rho_s}`（自动择优 `(2.35, 2.45), (2.20, 2.30), (2.00, 2.10)`）上，利用 1D 复几何 `|\mathrm{Im}(C \cdot R_\phi B)| \le b_{\rm el}`、`|I_0(\beta \rho_1 \rho_2) - 1| \le I_0(\beta_1 a_{\rm el}) - 1` 及 `I_u, I_v` 复实部严格正下界 `\mathrm{Re}\,I_u \ge \mathrm{Re}\,I_{u, {\rm lb}} > 0`（辐角总和 `< 1.48 < \pi/2`），结合 `x_{\rm lo}` 的复界（`xlo_complex_bounds` + `poly_complex_abs_bound`）与 Hadamard 积 `|Z_1(\sqrt t)|` 上界，产出**零启发式**总求积相对误差 `(\varepsilon_{qB}, \varepsilon_{qC})`。
5. **全局 `G^{-1} \succeq 2 X^{-1} - X^{-1} G X^{-1}` + `2 \times 2` 块 Hermitian 凸角 Cholesky 认证**：令 `H_{\rm base} = \mathrm{diag}\big((\rho_{\rm eff}(1 - \eta_B - \varepsilon_{qB}) - \varepsilon_{D2} - \varepsilon_{\rm r1,tot}) I,\; (\rho_{\rm eff}(1 - \eta_C - \varepsilon_{qC}) - \varepsilon_{D2} - \varepsilon_{\rm r1,tot}) I\big) - \begin{pmatrix} 0 & M_0^* \\ M_0 & 0 \end{pmatrix}`，对 4 参数 `(\beta, \kappa_1, \kappa_2, \phi)` 精确组装一阶线性导数矩阵 `M_i`（吸收最小 0–2 项范数进标量后对其余全部 `2^{n_{\rm rem}}` 顶点做 Cholesky 正定检验）。全部通过即证 `\|T|_{\perp}\|_{\rm op} < 1` 对**一切 `(\beta, \kappa_1, \kappa_2, \phi) \in Q`** 严格成立，从而 `Q_{a,b} \ge 0` 且 `\gamma_{\rm plaq}(\beta) \ge \gamma`！`Q.E.D.`

---

### 1.4 定理 1.3：无条件 `[T]` 质量隙新窗口汇总（`\forall L \ge 3`）

合并 `docs/C2ATTACK-59.md` 定理 1.4、`docs/C2ATTACK-58.md` 定理 1.1–1.2、2.1、2.5 与本文件 §0.3、定理 1.1–1.2，经 `docs/NOTE-gap-clustering-reduction.md` 定理 1 无条件证得：对**一切空间尺寸 `L \ge 3`** 与下表每一段的**一切 `\beta`**，4D 纯 `SU(2)` Wilson 格点 Yang–Mills 理论的转移矩阵基态谱测度严格满足 `\nu_{\beta, L}([0, m_0)) = 0`：

#### 表 1A：零规范固定全 `O(4)` Knabe–Glauber（`\forall L \ge 3`，`\Delta = 18`，无条件覆盖 **`\beta \in (0, 0.6000]`**）

| 连续 `\beta` 区间 | 证明引擎 | `g_{\rm tgt}` | 全局谱隙 `\gamma_0 \ge` | 显式质量隙 `m_0 \ge` | 叶盒数 (`PW4D + CB4D`) | 相对 `CF407` / SZZ | 判 |
|---|---|---:|---:|---:|---:|---:|---|
| `(0, 0.5400]` | `C2ATTACK-58/59` | `> 5/6` | `0.0003` (`\ge 0.0018` 于 `[.4645,.54]`) | `7.66 \times 10^{-7}` (`4.60 \times 10^{-6}`) | — | `4.860×` / `25.92×` | **`[T]` PASS** |
| `[0.5400, 0.5700]` | `o4_1` (`2` 分区 `PW4D-sC + CB4D`) | `5/6 + 0.0005` | `0.0030` | **`7.66 \times 10^{-6}`** | `9,859 + 3,877` | `5.130×` / `27.36×` | **`[T]` PASS** |
| `[0.5700, 0.5870]` | `o4_2` (`2` 分区 `PW4D-sC + CB4D`) | `5/6 + 0.0004` | `0.0024` | **`6.13 \times 10^{-6}`** | `16,373 + 5,532` | `5.283×` / `28.18×` | **`[T]` PASS** |
| `[0.5870, 0.5950]` | `o4_3` (`3` 分区 `PW4D-sC + CB4D`) | `5/6 + 0.0003` | `0.0018` | **`4.59 \times 10^{-6}`** | `22,509 + 5,410` | `5.355×` / `28.56×` | **`[T]` PASS** |
| **`[0.5950, 0.6000]`** | **`o4_4` (`3` 分区 `PW4D-sC + CB4D`)** | **`5/6 + 0.0002`** | **`0.0012`** | **`3.06 \times 10^{-6}`** | **`24,479 + 25,791`** | **`5.400×` / `28.80×`** | **`[T]` PASS** |

#### 表 1B：时间规范 Knabe–Glauber（`\forall L \ge 3`，`\Delta = 14`，无条件覆盖 **`\beta \in (0, 0.6200]`**）

| 连续 `\beta` 区间 | 证明引擎 | `g_{\rm tgt}` | 全局谱隙 `\gamma_0 \ge` | 显式质量隙 `m_0 \ge` | 叶盒数 (`PW4D + CB4D`) | 相对 `CF407` / SZZ | 判 |
|---|---|---:|---:|---:|---:|---:|---|
| `(0, 0.5700]` | `C2ATTACK-58/59` | `> 3/4 + \beta/8` | `0.0016` | `5.26 \times 10^{-6}` | — | `5.130×` / `27.36×` | **`[T]` PASS** |
| `[0.5700, 0.6000]` | **由表 1A `o4_2..o4_4` 免费蕴含**（因 `3/4 + \beta/8 \le 0.8250 < 5/6`） | `\ge 5/6 + 0.0002` | **`0.03413`** | **`1.12 \times 10^{-4}`** | （表 1A 已证） | `5.400×` / `28.80×` | **`[T]` PASS** |
| `[0.6000, 0.6130]` | `temp_1` (`3` 分区 `PW4D-sC + CB4D`) | `0.826925` | `0.0012` | **`3.94 \times 10^{-6}`** | `25,539 + 4,354` | `5.517×` / `29.42×` | **`[T]` PASS** |
| **`[0.6130, 0.6200]`** | **`temp_2` (`3` 分区 `PW4D-sC + CB4D`)** | **`0.827700`** | **`0.0008`** | **`2.62 \times 10^{-6}`** | **`28,256 + 52,954`** | **`5.580×` / `29.76×`** | **`[T]` PASS** |

---

## §2 轨 B：单 plaquette 阻挫天花板精确界定与多 plaquette 破天花板结构定理（定理 2.1–2.3，`[T]`）

### 2.1 定理 2.1：单 plaquette 阻挫外场 `SO(3)` `\ell = 1` 真实天花板（`[T]` / 精确谱界定）

`docs/C2ATTACK-59.md` 指出孤立零外场单 plaquette 的 Knabe 上限为 `\beta \approx 0.6793`。但在真实全格 Knabe 归约中，每条链承受最大外场 `k_r \le 5\beta`，且在**反平行阻挫构型**（`v_1 = -v_2`，即 `\phi = \pi`、`k_1 = k_2 = k_3 = k_4 = 5\beta`）下，4-链 plaquette 哈密顿量 `H_p` 在 `SO(3)` 轴对称表示 `\ell = 1` 扇区（精确二维耦合 `m = 0, 1` 交换反演系统）的真实谱隙严格低于零外场情形。由 `c2attack60_verify.py` Part `2B.1` 精确有限维 Schur 补谱计算：
- **零规范固定全 `O(4)`（`\gamma_{\rm plaq} > 5/6`）**：`\beta = 0.64` 处最小判别特征值 `1.00521 > 1`，`\beta = 0.66` 处降至 `0.99321 < 1` `\implies` **单 plaquette 阻挫外场真实物理天花板约为 `\beta_{\rm ceil}^{O(4)} \approx 0.648`**（本轮全 `O(4)` 证到 `0.6000` 已达其 `92.6\%`！）；
- **时间规范（`\gamma_{\rm plaq} > 3/4 + \beta/8`）**：`\beta = 0.64` 处为 `1.01280 > 1`，`\beta = 0.66` 处降至 `0.99507 < 1` `\implies` **单 plaquette 阻挫外场真实物理天花板约为 `\beta_{\rm ceil}^{\rm temp} \approx 0.654`**（本轮时间规范证到 `0.6200` 已达其 `94.8\%`！）。

> **架构裁定**：单 plaquette Knabe 路线已基本榨干（仅剩不足 `0.034` 余量，任何继续打磨单 plaquette 都不可能跨过 `0.654`）。第 430 轮（`C2ATTACK-61`）起**全面转入多 plaquette 块**！

### 2.2 定理 2.2：3D 单位立方体 `C_3` 全 `O(4)` 零规范固定 Knabe 定理（`[T]`）

在全 `O(4)` 4D 周期环面 `T^4_L`（`L \ge 3`）上，每个坐标超平面方向的 3D 单位立方体 `C_3` 恰含 **12 条链、6 张内部 plaquette**，且每条链的外场最大幅值从 `5\beta` 骤降至 **`4\beta`**（因每条链已含 2 张块内 plaquette）。令 `H_{C_3} := \sum_{e \in C_3} P_e`，`\gamma_{C_3}(\beta)` 为最坏外场（`\|A_e\| \le 4\beta`）下的局域谱隙。

**定理 2.2（3D 单位立方体 `C_3` 全 `O(4)` Knabe 不等式，`[T]`）**：对一切 `L \ge 3` 与一切 `\beta > 0`，算子序下精确成立
$$\sum_{C_3} H_{C_3}^2 \;\preceq\; 4 (H^{\rm full})^2 + 8 H^{\rm full} \quad\Longrightarrow\quad \boxed{\ \gamma(H^{\rm full}) \;\ge\; 3\,\gamma_{C_3}(\beta) - 2.\ } \tag{2.1}$$

**证明**：在 `T^4_L`（`L \ge 3`）上逐类计数（已由 `c2attack60_verify.py` `2B.2` 在 `T^4_3` 全 `324` 条链上精确遍历验证）：
- **每条链对角重数 `D = 12`**：一条 `\mu`-方向链垂直于 3 个其他方向，在每个含 `\mu` 的 3D 坐标超平面（共 3 个）内恰属于 `2 \times 2 = 4` 个单位立方体，合计 `3 \times 4 = 12`；
- **每对共属同一 plaquette 的相互作用链对 `M_{\rm int} = 4`**：一张 `(\mu, \nu)`-plaquette 位于 2 个 3D 坐标超平面（去掉 2 个剩余方向之一），在每个 3D 超平面内沿法向恰属于 `2` 个单位立方体，合计 `2 \times 2 = 4`；
- **任意非相互作用链对 `M_{\rm nonint} \le 1 < 4`**（立方体内两对角链至多属于 1 个单位立方体，且 `P_e P_{e'} \ge 0`）。
由 `\sum_{C_3} H_{C_3}^2 \preceq 4((H^{\rm full})^2 - H^{\rm full}) + 12 H^{\rm full} = 4(H^{\rm full})^2 + 8 H^{\rm full}` 与 `\sum_{C_3} H_{C_3}^2 \succeq 12 \gamma_{C_3} H^{\rm full}` 除以 `4` 即证 (2.1)！`Q.E.D.`

> **门槛骤降与 4D `Z_2` 超越单 plaquette 实证（`c2attack60_verify.py` `2B.2`）**：(2.1) 将全 `O(4)` 零规范固定门槛从单 plaquette 的 `5/6 = 0.8333` 一次性暴降至 **`2/3 = 0.6667`**（且外场从 `5\beta` 降至 `4\beta`）！在 4D `Z_2` `\beta = 0.38` 处，单 plaquette 全 `O(4)` 已严格失效（`6\gamma_{1P} - 5 = -0.0858 < 0`），而由 6-面块投影分解给出的下界 `3\gamma_{1P}^{(4\beta)}\gamma_{6f} - 2 = +0.0048 > 0` 仍严格正！

### 2.3 定理 2.3：凸顶点星块 `B_k` 的 `\mathcal H_{\rm GI}` 精确 Knabe 组合律与独立 `S(v_0)` 诚实判死（`[T]`）

对任意整数 `k \ge 1` 与 `T^4_L`（`L \ge k + 2`），取 `C2ATTACK-59` 定理 2.3(3) 的凸顶点星块 `B_k(x) := \bigcup_{v \in x + \{0, \dots, k-1\}^4} S(v)`（完全无外角伪规范隧穿），其精确覆盖重数为（`c2attack60_verify.py` `2B.3` 已于 `T^4_3 (k=1)` 与 `T^4_4 (k=2)` 遍历核验）：
- 单链重数 `D(B_k) = (k+1) k^3`；
- 共顶点相邻链对重数 `M_{\rm adj}(B_k) = k^4`；
- 同 plaquette 对边链对重数 `M_{\rm opp}(B_k) = (k+1)(k-1) k^2 = k^4 - k^2 < k^4`；
- 非相互作用链对重数 `M_{\rm non}(B_k) \le k^4`。

因此，对 `k \ge 2` 需补正对边重数差 `k^2` 张 2-链对边块或单 plaquette；而对 `k = 1`（单个 8-链顶点星 `S(v_0)`，`D = 2, M_{\rm adj} = 1, M_{\rm opp} = 0`），精确 Knabe 恒等式为 `\gamma(H|_{\mathcal H_{\rm GI}}) \ge 2\gamma_{\rm GI}(S(v_0)) + 6\gamma_{2L} - 7`（门槛高达 `7/8 = 0.875`）。

> **诚实死路登记（防止后续轮次浪费时间）**：
> 1. **单顶点星 `S(v_0)`（`k = 1`）作为独立 Knabe 块判死**：虽然无阻挫平坦外场下其弱耦合高斯谱隙为 `1`（`C2ATTACK-59` 定理 2.3），但①其独立 Knabe 门槛高达 `0.875`，而有限 `\beta` 曲率下即使平坦外场也有 `< 0.56` 的中耦合凹陷；② 24 张 `K_{2,2,2,2}` plaquette 在一般外场 `M_{ij} \in \{\pm I\}` 下产生阻挫自旋玻璃双阱失稳，无法跨过 `0.875`！
> 2. **7-链 `2 \times 1` 平面双 plaquette 块**（共线非邻链对重数 `6 > M = 4`）、**7-链 `90^\circ` 铰链块**（自由 Maxwell 亏空 `-0.352`）与 **9-链 3-plaquette 角块**（亏空 `-0.400`）均严格不如单 plaquette，已正式判死入账。
> 3. **真正能突破 `0.654` 天花板的两大活路（转入 `C2ATTACK-61`）**：① **8-链时空圆柱 `cyl8`**（`C2ATTACK-59` 定理 2.2，`2\gamma_{\rm cyl8} + 2\gamma_{1P} - 3 > 0`，门槛 `3/4`）；② **12-链 3D 单位立方体 `C_3`**（本文件定理 2.2，`3\gamma_{C_3} - 2 > 0`，门槛 `2/3`，全 `O(4)` 零规范固定！）。

---

## §3 `docs/AUDIT-NEWMECH-ACID-TEST.md` 完整验收审计（§1–§5 逐条对盘）

1. **七项最低规格（§1）**：
   - **量词**：`\forall \beta \in (0, 0.6200]\ \exists m_0(\beta) > 0\ \forall L \ge 3: \nu_{\beta, L}([0, m_0(\beta))) = 0`（时间规范）；`\forall \beta \in (0, 0.6000]\ \forall L \ge 3`（零规范固定全 `O(4)`）；`m_0` 严格与 `L` 无关。
   - **与 C-2 的桥**：经 `C2ATTACK-58` 定理 1.1–1.2 + `NOTE-gap-clustering-reduction.md` 定理 1 直接给 `\nu_{\beta, L}([0, m_0)) = 0`，不经 `b_0^2 < a_0 \lambda` 算术。
   - **证明引擎与禁区自检（§3）**：全部新定理自洽证毕；未重入十条禁区（非矩型/求和规则、非 FKG、无全局 Holley–Stroock、无区域条件 Poincaré 循环、非单点条件 Poincaré、非 `e^{24\beta}`、非 Polchinski、非一步 `W_2`、非乘积核/Temple–Kato、非广延杀、非筛子 D、非筛子 R 唯一幂级数截断）。
   - **独立验证路（§1.7 / `AGENTS.md` §2.1）**：① `checks_trackB` `2A.1–2A.4` 独立核对全部 Wigner 旋转核、Gram、球带矩、Horner 逼近、500 组随机 `R(\kappa)`-管、20,000 组有理 `N = 2`、100,000 组 `x_{\rm lo}`、`s_C''` 与独立直接 Nyström 算子范数（`\phi = 1.73` 与 `\phi = \pi` 均吻合 `< 1`）；② 在 `[0.5400, 0.5700]` 上全 `O(4)` 与 `C2ATTACK-59` 时间规范独立交叉印证；③ `[0.5700, 0.6000]` 处全 `O(4)` 与时间规范互相印证。
2. **四模型酸测 + 正控 + 乘积测试（§2，已由 `2B.4` 核验）**：
   - 无质量自由场：`\gamma(H_L) \sim \frac{\pi^2}{2 L^2} \to 0`、`B_k` 满足 `\frac{1}{4}(1 - \cos\frac{\pi}{k+1}) < \frac{1}{k+1}` `\implies` **判据失败（正确）**；
   - M6（谐振子 `\otimes` 自由模）：`\gamma = 0` `\implies` **判据失败（正确）**；
   - 正控（有质量自由场 `M = 1, d = 4`）：`\gamma = 1/9 > 0` `\implies` **通过（正确）**；
   - 2D `SU(2)` YM：`\gamma \ge 1 - \beta/2 > 0` `\implies` **通过（正确）**；
   - 单 plaquette：`\gamma = 1 - u_2(\beta) > 0` `\implies` **通过（正确）**；
   - 乘积模型：`\gamma = 1` 严格 `L`-一致 `\implies` **通过（正确）**。
3. **非循环闸 G1–G4 与反例族 R1–R5**：仅使用 `(K)` 解析 Bessel / Wigner / 复 Bernstein 椭圆核界、`(C)` 精确组合计数、`(B)` 单 plaquette 局域纤维谱隙与 `(S)` Cauchy–Schwarz / 凹性 / Sylvester 惯性 / Weyl 单调性；依赖无环；R1–R3 正确不通过，R4 通过，R5（`k_r = 5\beta` 反平行阻挫外场）在全部 4D 连续盒上零缺口证毕。

---

## §4 诚实剩余 `[U]` 边界与 `C2ATTACK-61`（第 430 轮）破天花板攻势

- **本轮新增 `[T]`**：
  1. 发明并完备证出 **精确 1D `R(\kappa)`-管坍缩引理**、**`s_C(\theta)`-线性化精确 PW4D 与凹性 `s_C''` 界**、**无支割线有理 `N = 2` `s`-平移 + 整函数 `x_{\rm lo}` + 零-`\phi`-势坐标架 + 无中心化 `D_{\rm sub}` + 双网格零启发式复 Bernstein 椭圆误差引擎**；
  2. 将 4D 纯 `SU(2)` 无条件 `[T]` `L`-一致质量隙窗口推进至（`\forall L \ge 3`）：
     - **时间规范**：**`\beta \in (0, 0.6200]`**（**`5.580×` `CF407`**、**`29.76×` SZZ**，`+0.0500` over `C2ATTACK-59`，已达单 plaquette 物理极限 `0.654` 的 `94.8\%`）；
     - **零规范固定全 `O(4)`**：**`\beta \in (0, 0.6000]`**（**`5.400×` `CF407`**、**`28.80×` SZZ**，`+0.0600` over `C2ATTACK-59`，已达单 plaquette 物理极限 `0.648` 的 `92.6\%`）；
  3. 精确界定单 plaquette 阻挫天花板（`0.648 / 0.654`），证出 **3D 单位立方体 `C_3` 全 `O(4)` Knabe 定理**（`3\gamma_{C_3} - 2`）与 **凸顶点星块 `B_k` 组合律**，并诚实判死独立 `S(v_0)` / `2 \times 1` / `90^\circ` 铰链死路。
- **诚实未证 `[U]`（不美化）**：
  - 柱 2 剩余紧致中窗 **`(0.6200, \beta_0]`** 仍为 **`[U]`**；
  - 柱 1 单步非高斯聚束积分及多尺度大场 `R`-操作迭代直至 `\beta_0 = O(1)` 仍为 **`[U]`**；
  - 全 `\beta` C-2、C-3b、非平凡性上界 `(SW_{\rm sc})`、Clay 仍为 **`[U]`**。
- **下一手（第 430 轮 · `C2ATTACK-61`）正式击穿 `0.654` 单 plaquette 天花板**：
  1. **路线 1（`C2ATTACK-61A`，时间规范 8-链时空圆柱 `cyl8`）**：基于 `C2ATTACK-59` 定理 2.2（`2\gamma_{\rm cyl8} + 2\gamma_{1P} - 3 > 0`），用 4-基 3-链 `S^3`-IBP + 精确 `\gamma_{123} \ge \gamma_{1P}` + 精确 1D 球带 3 重卷积 `q_3`，无条件击穿 `0.654` 单 plaquette 极限，直插 `\beta \ge 0.665+`！
  2. **路线 2（`C2ATTACK-61B`，全 `O(4)` 12-链 3D 单位立方体 `C_3`）**：基于本文件定理 2.2（`3\gamma_{C_3} - 2 > 0`，精确上限 `\approx 1.05–1.11`），沿 `\mathcal A_1 \oplus \mathcal A_1^\perp` 做 `2 \times 2` Schur 降维，攻克 `g_\perp = \gamma(H_{C_3}|_{\mathcal A_1^\perp})` 下界，向全 `O(4)` `\beta \in (0.60, 0.85+]` 发起强攻！
