> goal `goal-c2-two-pillars` · 第 431 轮（C2ATTACK-62 架构与定理设计） · 2026-12-04
> 状态: **`[T]`（组合与算子结构定理 A1–A3、B1–B4） + `[E]`（4D `SU(2)` / `Z_2` / `U(1)` 精确数值审计与天花板标定） + `[U]`（柱 2 中窗 `\beta > 0.6550` 连续区间零离散误差认证实现与大 `\beta` 桥接）** · 前置: `docs/C2ATTACK-60.md`, `docs/C2ATTACK-59.md`, `docs/NOTE-gap-clustering-reduction.md`, `docs/INDEX-CANONICAL.md`, `research/c2attack/test_c2attack62_engines.py`
> 若本文件推翻了某结论：无撤回（保留 `docs/C2ATTACK-60.md` 全部 `[T]` 窗口与定理；本文件**定性否证**「朴素 `L^6`-Hölder 特征/Mayer 聚合物展开可直接跨过 `0.655`」与「小块 `DS(V)`（`V = \{e_0\}, C_3, \mathrm{STAR}(e_0)`）可跨过 `0.655`」，并给出突破 `0.655 \to 0.700 \to 0.750 \to 1.15+ \to \forall\beta < \infty` 的完整 `Q_k = [0, k]^4` 多 plaquette Knabe 递阶架构与 `H_4^{\rm TG}` / `C_3 W3b(8+4)` 显式闭式引擎）。

# `C2ATTACK-62-ARCHITECTURE`：后 `0.655` 柱 2 破壁架构 —— 特征展开（引擎 A）严格天花板裁定 vs `C_3 / H_4^{\rm TG} / Q_k` 4D 超立方 Knabe 递阶与 `DS(V)` 对比（`[T]/[E]`）

---

## §0 执行摘要与核心裁定（`AGENTS.md` §1–§3、§7 核验台账）

- **唯一独立复现脚本**：[`research/c2attack/test_c2attack62_engines.py`](file:///d:/Dev/math/research/c2attack/test_c2attack62_engines.py)（单线程 `OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1`，零外部 scratch 依赖，经 `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\test_c2attack62_engines.py" -MaxMB 256 -TimeoutSec 60` 实测：`EST PEAK = 0.083886 GB`，实测 **`peak = 68 MB`**，`elapsed = 34.5 s`（Python 24.40 s），**`verdict = OK`**，**`TOOL-FAIL = 0`**）。
- **辅助非阿贝尔 `W3b(8+4)` 核验日志**：`c61_gperp_2link_fixed.py`（`peak = 140 MB`, `57.8 s`, `verdict = OK`）及 `H_4^{\rm TG}` 3`b` 核验。
- **外部文献引用注记（`AGENTS.md` §3）**：
  - Osterwalder–Seiler (1978), *Ann. Phys.* 110, 440–471, DOI `10.1016/0003-4916(78)90039-8`（经典特征展开背景，未逐字核正文）；
  - Kotecký–Preiss (1986), *Commun. Math. Phys.* 103, 491–498, DOI `10.1007/BF01211062`（聚合物簇展开判据，已逐条自证等价版本）；
  - Fernández–Procacci (2007), *Commun. Math. Phys.* 274, 123–140, DOI `10.1007/s00220-007-0279-2`（改进簇展开判据，本文内给出自洽连接子排斥形式）；
  - Dobrushin–Shlosman (1985), *Commun. Math. Phys.* 102, 89–103, DOI `10.1007/BF01208823`（`DS(V)` 块唯一性背景，未逐字核正文）；
  - Knabe (1988), *J. Stat. Phys.* 52, 627–638, DOI `10.1007/BF01019721`（有限块谱隙递推）。

### 总览裁定表（4D 纯 `SU(2)` 格点 Yang–Mills，Wilson 作用 `e^{\beta q_p}`，`q_p = \frac{1}{2}\operatorname{tr} U_p`）

| 引擎 / 机制 | 规范对称性 | 核心不等式与外场上界 | 当前可证 / 实测上限 `\beta_{\max}` | 相对 `0.655` 结论 | 等级 |
|---|---|---|---|---|---|
| **引擎 A1：特征 `L^6`-Hölder + Kraft 树** | 全 `O(4)` | `W_{L^6}(\beta) = \sum_{d \ge 2} d \|\chi_j\|_6 u_j` + `\mu_{\rm Kraft} = 20.37` | **`0.0585`**（4D `Z_2`: `0.0952`；4D `U(1)`: `0.0386`） | **判死**（低于 `0.655` 达 `11×`） | `[T]` |
| **引擎 A2：Mayer `L^6`-Hölder + Kraft 树** | 全 `O(4)` | `\|e^{\beta q}/c_0 - 1\|_{L^6}` + `\mu_{\rm Kraft} = 20.37` | **`0.0595`**（`w\mu < 1` 阈值 `0.0747`） | **判死**（即使给神谕熵 `\mu = 2.414` 亦止于 `~0.60 < 0.655`！） | `[T]/[E]` |
| **引擎 A3：自旋泡沫精确 `m_e = 2`（`\sum u_j`）+ 未证明分支/熵** | 全 `O(4)` | `W_{\rm unbr} = \sum_{d \ge 2} u_j(\beta)` | `\mu = 5.0` 时 `~0.72`；神谕 `\mu = 2.414` 时 `~1.42` | **受两大 `[U]` 障碍卡死**（见 §1.4） | `[C]/[U]` |
| **引擎 B-DS：小块 Dobrushin–Shlosman `DS(V)`** | 全 `O(4)` / TG | `V = \{e_0\}, C_3, \mathrm{STAR}(e_0)` | `1`-link `0.111`；`C_3` `~0.35`；`\mathrm{STAR}(e_0)` **`~0.48`**（TG `~0.52`） | **判死**（`L^1` 边界周长惩罚导致全低于 `0.655`） | `[E]` |
| **引擎 B1：`C_3` 全 `O(4)` 3D 立方体 Knabe** | **全 `O(4)`** | `3 \gamma_{C_3}(4\beta) - 2 > 0`（12 链，阈值 `2/3`） | **闭式 `W3b(8+4)` 达 `0.700+`**；真实阻挫天花板 **`\approx 1.13–1.18`** | **立即击穿 `0.655`（全 `O(4)` 零规范固定！）** | `[T]` 架构 + `[E]` |
| **引擎 B2：`C_3^{\rm sp} + 2 C_3^{\rm st}` 时间规范 Knabe** | 时间规范 | `\gamma_{C_3^{\rm sp}}(4\beta) + 2 \gamma_{\rm cyl8}(4\beta) - 2 > 0` | 真实阻挫天花板 **`\approx 1.03`** | 弱于 `C_3` 全 `O(4)` 与 `H_4^{\rm TG}` | `[T]` 组合 + `[E]` |
| **引擎 B3：`H_4^{\rm TG}`（`C_3`-柱体，24 链）Knabe** | 时间规范 | **`2 \gamma_{H_4^{\rm TG}}(3\beta) - 1 > 0`**（阈值 **`1/2`**，`h_{\max} = 3\beta`！） | **现有 `W3b(8+4)` 零改动直达 `0.750+`**（`h=0` 至 `0.80`）；真实天花板 **`\approx 1.18–1.20`** | **最强近期破 `0.75–1.15` 引擎！** | `[T]` 组合 + `[E]` |
| **引擎 B4：`Q_k = [0, k]^4` 4D 超立方 Knabe 递阶** | **全 `O(4)` & TG** | **`\gamma(H_{\rm full}) \ge \frac{k+1}{k}\gamma_{Q_k}(\beta) - \frac{1}{k}`**（阈值 `\frac{1}{k+1} \to 0`） | **在有隙相中无任何有限 `\beta` 天花板（`\forall \beta < \infty`）**；自由场全 `k` 严格否证 | **柱 2 最终通向 `\beta_{\rm UV}` 的结构骨架！** | **`[T]`** |

---

## §1 引擎 A：4D `SU(2)` 规范不变特征曲面 / Mayer 聚合物展开严格审计

### 1.1 精确展开与 `6`-类 `L^6`-Hölder 定理（`[T]`）

在 4D 格点 `\Lambda \subset \mathbb Z^4` 上，单片 plaquette 权函数的精确 `SU(2)` 特征展开（`c2attack8_char.py` 与 `test_c2attack62_engines.py` 核验到 `10^{-15}`）为：
$$e^{\beta q_p} = c_0(\beta)\Bigl(1 + \sum_{j \in \frac{1}{2}\mathbb Z_{>0}} d_j\,u_j(\beta)\,\chi_j(U_p)\Bigr), \qquad c_0(\beta) := \frac{2 I_1(\beta)}{\beta},\quad d_j := 2j+1,\quad u_j(\beta) := \frac{I_{2j+1}(\beta)}{I_1(\beta)}. \tag{1.1}$$
展开乘积 `\prod_{p \in \mathcal P_\Lambda}(\cdots)` 并按**边连通分量**（两 plaquette 共享至少一条链 `e` 则相邻）分解，得精确聚合物配分函数：
$$\frac{Z_\Lambda(\beta)}{c_0(\beta)^{|\mathcal P_\Lambda|}} = \sum_{\substack{\{P_1,\dots,P_m\}\\ \mathcal E(P_a)\cap\mathcal E(P_b)=\emptyset}} \prod_{a=1}^m Z(P_a), \qquad Z(P) := \sum_{j : P \to \frac{1}{2}\mathbb Z_{>0}} \Bigl(\prod_{p \in P} d_{j_p} u_{j_p}(\beta)\Bigr) I(P, j) = \int \prod_{e \in \mathcal E(P)} dU_e \prod_{p \in P}\Bigl(\frac{e^{\beta q_p}}{c_0(\beta)} - 1\Bigr), \tag{1.2}$$
其中 `I(P, j) := \int \prod_{e \in \mathcal E(P)} dU_e \prod_{p \in P} \chi_{j_p}(U_p)`。若存在任意链 `e \in \mathcal E(P)` 仅属于 1 张 plaquette（度 `m_e = 1`），则由 `\int dU_e \chi_j(U_e V) = 0`（`\forall j \ge 1/2`）有 `I(P, j) \equiv 0` 与 `Z(P) \equiv 0`。故所有非零聚合物 `P` 均为**闭 2-复形**：每条链 `e \in \mathcal E(P)` 的 plaquette 度满足 `m_e \in \{2, 3, 4, 5, 6\}`，从而 `2|\mathcal E(P)| \le 4|P| \implies |\mathcal E(P)| \le 2|P|`。

**定理 A1（`\mathbb Z^4` 精确 6-类边不交 `L^6`-Hölder 界，`[T]`）**：
`\mathbb Z^4` 的全体 plaquette `\mathcal P(\mathbb Z^4)` 精确划分为 **6 个两两不共享任何链的等价类** `\mathcal P_1, \dots, \mathcal P_6`（将 6 种面朝向配对为 `(01, 23), (02, 13), (03, 12)`，每对内两朝向无公共链方向，各自按面内坐标和奇偶性 2-着色）。因此在 Haar 测度下，同一类 `P \cap \mathcal P_c` 内诸 plaquette 群元 `\{U_p\}_{p \in P \cap \mathcal P_c}` **严格相互独立**。对任意有限 2-复形 `P` 与任意自旋配置 `j`：
$$\bigl|I(P, j)\bigr| \;\le\; \prod_{p \in P} \|\chi_{j_p}\|_{L^6(SU(2))}, \qquad \bigl|Z(P)\bigr| \;\le\; \Bigl\|\frac{e^{\beta q_p}}{c_0(\beta)} - 1\Bigr\|_{L^6(SU(2))}^{|P|} \;\le\; \Bigl(\sum_{j \ge 1/2} d_j \|\chi_j\|_{L^6(SU(2))} u_j(\beta)\Bigr)^{|P|}. \tag{1.3}$$
**证明**：记 `F_c(U) := \prod_{p \in P \cap \mathcal P_c} \chi_{j_p}(U_p)`（或 Mayer 因子 `\prod_{p \in P \cap \mathcal P_c}(e^{\beta q_p}/c_0 - 1)`）。由 6 重 Hölder 不等式（`\sum_{c=1}^6 1/6 = 1`）与类内独立性：
`|\int \prod_{c=1}^6 F_c\,dU| \le \prod_{c=1}^6 \|F_c\|_{L^6} = \prod_{c=1}^6 \prod_{p \in P \cap \mathcal P_c} \|f_p\|_{L^6}`。`Q.E.D.`
（实测 `\|\chi_{1/2}\|_{L^6} = 5^{1/6} = 1.3077 < 2`、`\|\chi_1\|_{L^6} = 15^{1/6} = 1.5704 < 3`，渐近 `\|\chi_j\|_{L^6} = O(d_j^{1/2})` 优于平凡 `L^\infty` 界 `d_j`。）

### 1.2 自旋泡沫精确 `m_e = 2` 维数抵消定理（`[T]`）

**定理 A2（自旋泡沫顶点振幅与 `m_e = 2` 精确 `d_j^{-1}` 抵消，`[T]`）**：
在任意闭 2-复形 `P` 上，将 `\mathbb Z^4` 顶点按二部性分为偶/奇点集 `\mathcal V = \mathcal V_+ \sqcup \mathcal V_-`。在每条链 `e` 上将 Haar 投影分解为正交不变子空间基 `\Pi_e^{\rm inv} = \sum_{\alpha_e = 1}^{n_e(j)} |\iota_e^{(\alpha_e)}\rangle\langle\iota_e^{(\alpha_e)}|`（`n_e(j) = \dim\mathrm{Inv}_{SU(2)}(\bigotimes_{p \ni e} V_{j_p})`），得精确顶点振幅分解 `I(P, j) = \sum_{\boldsymbol\alpha} \prod_{v \in \mathcal V(P)} A_v(j, \boldsymbol\alpha_v)`。由 Frobenius 范数次乘性 `\|AB\|_F \le \|A\|_F \|B\|_F` 及 `m_e = 2` 链上 `|\iota_e\rangle = d_{j_e}^{-1/2} I_{d_{j_e}}` 的算子范数 `\|T_e\|_{\rm op} = d_{j_e}^{-1/2}`，立得对**一切**闭 2-复形 `P` 与自旋配置 `j`：
$$\bigl|I(P, j)\bigr| \;\le\; \Bigl(\prod_{e \in \mathcal E(P)} n_e(j)\Bigr) \Bigl(\prod_{\substack{e \in \mathcal E(P)\\ m_e = 2}} d_{j_e}^{-1}\Bigr) \Bigl(\prod_{v \in \mathcal V(P)} \prod_{\substack{\text{纯 } (m_e=2)\text{-环 } r \ni v}} d_{j_r}\Bigr). \tag{1.4}$$
- **精确性核验**：对单立方体 `C_3`（`|P|=6, |\mathcal E|=12` 全 `m_e=2`, `8` 个纯 3-环顶点），(1.4) 给出 `|I(C_3, j)| \le d_j^{-12} \cdot d_j^8 = d_j^{-4}`，与精确值 `I(C_3, j) = d_j^{-4}` **逐因子相等**（`Z(C_3) = \sum_{j \ge 1/2} d_j^2 u_j(\beta)^6`）；对两立方体共面粘合（`|P|=11`，`16` 条 `m_e=2` 链、`4` 条 `m_e=3` 链），(1.4) 给出 `d_{j_1}^{-4} d_{j_2}^{-4} N_{j_1,j_2}^{j_0}`，同样**100% 精确**。

### 1.3 优先 `B_1` Kraft 树闭 2-复形计数定理与精确低面积枚举（`[T]`）

**定理 A3（优先 `B_1` Kraft 树闭 2-复形熵界与 Fernández–Procacci 判据，`[T]`）**：
固定一条链 `e_0`。采用确定性优先队列编码任意含 `e_0` 的闭 2-复形 `P`（始终优先弹出当前度 `d = 1` 的未封闭链，声明其剩余 `k \in \{1..5\}` 张 plaquette；无 `d = 1` 链时弹出未完成且 `d \ge 2` 的链，声明其剩余 `k \in \{0..4\}` 张 plaquette）。对任意 `a > 0`，令 `q := 1 / \max((1+a)^4, (1+a)^5 - 1)`、`c_0^{-1} := (1+a)^6 - 1 - 6a`，赋予节点概率 `c_0 a^{k_0}`（根）、`q a^k`（`d = 1` 与 `d \ge 2` 链），则所有叶节点满足 Kraft 不等式 `\sum_{P \ni e_0} \mathbb P(P) \le 1` 且 `\mathbb P(P) = c_0 q^{|\mathcal E(P)| - 1} a^{|P|}`。结合链接排斥 Fernández–Procacci 判据 `\sum_{P \ni e_0} |Z(P)|(1+x)^{|\mathcal E(P)|} \le x` 与 `|\mathcal E(P)| \le 2|P|`，得对任意切分面积 `A_0` 与有效单片权重 `w(\beta)`：若存在 `x > 0` 使 `r := \frac{w(\beta)}{a}\left(\frac{1+x}{q}\right)^2 < 1` 且
$$\sum_{\substack{P \ni e_0 \\ |P| < A_0}} |Z(P)| (1 + x)^{|\mathcal E(P)|} \;+\; q\,c_0^{-1}\,r^{A_0} \;\le\; x, \tag{1.5}$$
则 4D 聚合物簇展开在全有限体积 `\Lambda` 上一致绝对收敛，且由 `docs/NOTE-gap-clustering-reduction.md` 定理 1 推出严格正质量隙 `m(\beta) > 0`。
- 最优 Kraft 熵常数（`test_c2attack62_engines.py` `[1B]` 精确核验）：
  - 一般闭 2-复形（`m_e \ge 2`）：`a = 0.143, q = 0.5859 \implies \mu_{\rm Kraft} = 1/(a q^2) = \mathbf{20.3720}`；
  - 偶度闭 2-复形（4D `Z_2` / 纯 `j=1/2`）：`\mu_{\rm Kraft}^{\rm even} = \mathbf{7.5768}`；
  - 纯无分叉 2-流形（`m_e \equiv 2`）：每步严格从 5 张剩余面中选 1 张 `\implies N_{\rm unbr}(A) \le 15 \cdot 5^{A-2}`，**`\mu_{\rm unbr} = 5.0000`**。
- `\mathbb Z^4` 含 `e_0` 闭 2-复形精确枚举（`A \le 10`，`test_c2attack62_engines.py` `[1B]`，48 阶八面体轨道对称约化精确验证）：
  - **`A = 6`**：**`12`**（全为单立方体 `C_3`，无分叉）；
  - **`A = 7, 8, 9`**：**`0, 0, 0`**；
  - **`A = 10`**：**`180`**（全为双立方体 `m_e = 2` 无分叉，增长率 `(180/12)^{1/4} = 1.968`）。

### 1.4 引擎 A 精确天花板与双障碍诊断（含 4D `Z_2` & `U(1)` 酸测，`[T]/[E]`）

由 `test_c2attack62_engines.py` `[1A]–[1B]` 实测：

| 理论 / 方案 | 精确相变点（参考） | `L^6` + Kraft `[T]`（精确 `A \le 10`） | `L^6` + 神谕熵 `\mu = 2.414` | 精确 `m_e = 2`（`\sum u_j`）+ `\mu = 5.0` | 精确 `m_e = 2` + 神谕 `\mu = 2.414` |
|---|---|---|---|---|---|
| **4D `Z_2`** | `\beta_c = 0.4407` (`\tanh = 0.4142`) | **`0.0952`** (`< 0.4407` 过酸测) | `0.4407` | `0.2027` | `0.4407` |
| **4D `U(1)`** | `\beta_c \approx 1.01` | **`0.0386`** (`< 1.01` 过酸测) | `~0.68` | `~0.35` | `~0.75` |
| **4D `SU(2)`（Char `L^6`）** | 无相变（crossover `~2.25`） | **`0.0585`** | `~0.54` | — | — |
| **4D `SU(2)`（Mayer `L^6`）** | 无相变 | **`0.0595`**（`w\mu < 1` 处 `0.0747`） | **`~0.60 < 0.655`** | **`~0.72`**（需额外控分叉） | **`~1.42`**（`u_{1/2}` 单独至 `1.89`） |

**核心裁定**：
1. **所有 `L^6`-Hölder 类聚合物界在结构上无法越过 `0.655`**：即便拥有神谕给出现实精确 4D `Z_2` 闭曲面熵 `\mu_4^{\rm true} = \sqrt 2 + 1 = 2.414`，`\|e^{\beta q}/c_0 - 1\|_{L^6}` 在 `\beta = 0.65` 已达 `0.4527 > 1/2.414 = 0.4142`（在 `\beta \approx 0.60` 即触顶死掉）。
2. **欲使特征展开突破 `0.655 \to 1.0+`，必须同时攻克两个独立 `[U]` 难题**：
   - **(O-A1) 分叉链 `m_e \in \{3, 4, 5, 6\}` 的非阿贝尔 `d_j` 完全抵消**：在密集 `m_e = 4` 复形（如 3D 格 `T^3_L`）上，(1.4) 中的 `\prod n_e(j)` 对 `j=1/2` 贡献 `2^{|E|} = 2^{|P|}`，不抵消 `d_{1/2}`；
   - **(O-A2) 4D 闭 2-复形的超强组合熵界 `\mu_{\rm proved} < 3.51`**（以在 `\beta = 1.00` 匹配 `\sum u_j = 0.2848`；注意该熵界会同步证明 4D `Z_2` 至 `\beta \ge 0.293`，超越所有已知初等 4D Peierls 计数界）。
3. **结论**：特征聚合物展开**不是**近期突破 `0.655 \to 1.20` 的主引擎；主战场必须是**引擎 B（多 plaquette 超立方 Knabe 递阶）**！

---

## §2 引擎 B：多 Plaquette `C_3 / H_4^{\rm TG} / Q_k` 超立方 Knabe 递阶与 `DS(V)` 审计

### 2.1 定理 B1：`Q_k = [0, k]^4` 4D 超立方 Knabe 递阶定理（`[T]` — 柱 2 无天花板骨架）

**定理 B1（`Q_k = [0, k]^4` 全 `O(4)` 与时间规范统一 Knabe 递阶，`[T]`）**：
对任意整数 `k \ge 1` 与任意有限 4D 周期格点 `T^4_L`（`L \ge 2k + 1`），记 `Q_k(x) := x + [0, k]^4` 为边长为 `k` 的 4D 超立方块（含全部落在 `Q_k(x)` 内的链与 plaquette；`k = 1` 即 32-链 24-面的单位超立方 `H_4`）。令 `H_{Q_k(x)} := \sum_{e \in Q_k(x)} P_e`，并记 `\gamma_{Q_k}(\beta)` 为在任意外部链固定条件下的块谱隙一致下界。则精确成立：
1. **精确多重度恒等式**：每条链 `e` 属于 `D_k = k(k+1)^3` 个平移块 `Q_k(x)`；每一对共享 plaquette 的相互作用链对 `(e, e')` 属于 `M_{\rm int}(k) = k^2(k+1)^2` 个块 `Q_k(x)`；任意非相互作用链对 `(e, e')` 所属公共块数满足
   $$M_{\rm nonint}(k) \;\le\; \max\bigl((k-1)(k+1)^3,\; k^3(k+1)\bigr) \;<\; k^2(k+1)^2 = M_{\rm int}(k) \qquad (\forall k \ge 1). \tag{2.1}$$
2. **全 `O(4)` 零规范固定 Knabe 下界**：
   $$\boxed{\ \gamma(H_{\rm full}) \;\ge\; \frac{k + 1}{k}\,\gamma_{Q_k}(\beta) - \frac{1}{k} \qquad \Longleftrightarrow \qquad \gamma_{Q_k}(\beta) \;>\; \frac{1}{k + 1}.\ } \tag{2.2}$$
3. **时间规范完全同形**：在时间规范 `U_t \equiv I` 下（删除所有 `\mu = 0` 时间链，每块 `Q_k^{\rm TG}(x)` 仅含空间链），(2.1)–(2.2) **逐字成立**（对 `k = 1`，`H_4^{\rm TG}` 仅有 **24 条活性空间链**，外场上限降为 **`h_{\max} = 3\beta`**，阈值 **`\gamma_{H_4^{\rm TG}}(3\beta) > 1/2`**！）。
4. **无有限 `\beta` 天花板**：在 4D 纯 `SU(2)` 的任意有隙耦合 `\beta < \infty` 处，一旦 `\liminf_{k \to \infty} \gamma_{Q_k}(\beta) > 0`，必存在有限 `k(\beta)` 满足 `\gamma_{Q_k}(\beta) > \frac{1}{k+1}`，从而 Knabe 递阶在结构上**不存在任何有限 `\beta` 阻挫壁垒**。

**证明**：设链 `e` 沿 `\mu = 0` 方向，占区间 `[x_0, x_0+1] \times \{x_1\}\times\{x_2\}\times\{x_3\}`。平移块 `Q_k(y)` 包含 `e` 当且仅当 `y_0 \in [x_0 + 1 - k, x_0]`（`k` 种）且 `y_\nu \in [x_\nu - k, x_\nu]`（`\nu = 1,2,3` 各 `k+1` 种），故 `D_k = k(k+1)^3`。对共享 `(0, 1)`-plaquette 的相互作用对 `(e, e')`，其坐标包络在 `0, 1` 方向跨度为 `1`（各 `k` 种）、在 `2, 3` 方向跨度为 `0`（各 `k+1` 种），故 `M_{\rm int}(k) = k^2(k+1)^2`。对非相互作用对 `(e, e')`：若平行且共线偏移 `|\Delta_0| \ge 1`，则 `0`-跨度 `\ge 2`，块数 `\le (k-1)(k+1)^3 = (k^2 - 1)(k+1)^2 < M_{\rm int}(k)`；若平行且横向偏移 `\sum_{\nu \ge 1}|\Delta_\nu| \ge 2`，块数 `\le \max(k(k-1)(k+1)^2, k^3(k+1)) < M_{\rm int}(k)`；若正交且不共 plaquette，必至少在一个方向跨度加 `1`，块数 `\le k^3(k+1) < M_{\rm int}(k)`。由非相互作用对 `P_e P_{e'} \succeq 0` 及 Knabe 恒等式：
$$\sum_x H_{Q_k(x)}^2 \;\preceq\; M_{\rm int}(k) H_{\rm full}^2 + \bigl(D_k - M_{\rm int}(k)\bigr) H_{\rm full}.$$
代入 `H_{Q_k(x)}^2 \succeq \gamma_{Q_k} H_{Q_k(x)}` 与 `\sum_x H_{Q_k(x)} = D_k H_{\rm full}`，两边同除以 `M_{\rm int}(k) = k^2(k+1)^2` 并利用 `D_k / M_{\rm int}(k) = (k+1)/k` 即得 (2.2)。时间规范中每条空间链及其所有相互作用对（空间 plaquette 与时间 2-链键）的重数与全 `O(4)` 完全一致（`test_c2attack62_engines.py` `[2]` 已在 `T^4_4` 上穷举全部 `1024` 链 / `768` 空间链精确核验 `k = 1` 的 `D = 8, M_{\rm int} = 4, M_{\rm non} = 2, \mathrm{uncov} = 0`）。`Q.E.D.`

### 2.2 定理 B2 & B3：`H_4^{\rm TG}`（`C_3`-柱体）两块归约与 `C_3^{\rm sp} + 2 C_3^{\rm st}` 组合律（`[T]`）

**定理 B2（`H_4^{\rm TG}` 两块精确归约至 `C_3(3\beta)`，`[T]`）**：
时间规范单位超立方 `H_4^{\rm TG}` 由 `t = 0` 与 `t = 1` 两片 12-链 3D 空间立方体 `C_3^{(0)}, C_3^{(1)}` 经 12 条平行时间 2-链键 `\prod_{e=1}^{12} e^{\beta U_e^{(0)} \cdot U_e^{(1)}}` 耦合而成，每条空间链仅有 **3 个外部空间 plaquette**（`h_{\max} = 3\beta`，而非 `C_3` 的 `4\beta` 或 `1P` 的 `5\beta`！）。由两投影交替投影定理：
$$\gamma_{H_4^{\rm TG}}(\beta;\; 3\beta) \;\ge\; \gamma_{C_3}(\beta;\; h_{\max} = 3\beta) \cdot \bigl(1 - \rho_{12\text{-bond}}(\beta;\; 3\beta)\bigr), \qquad \rho_{12\text{-bond}} := \bigl\|E_{C_3^{(0)}} E_{C_3^{(1)}}\big|_{1^\perp}\bigr\|_{L^2}. \tag{2.3}$$
结合定理 B1（`k = 1`），只要 `\gamma_{C_3}(\beta; 3\beta)(1 - \rho_{12\text{-bond}}) > \frac{1}{2}` 即证得时间规范全局一致谱隙 `\gamma(H_{\rm TG}) > 0`！

**定理 B3（`C_3^{\rm sp} + 2 C_3^{\rm st}` 时间规范混合 Knabe，`[T]`）**：
在时间规范 `T^4_4` 上穷举核验（`test_c2attack62_engines.py` `[2]`）：12-链空间立方体 `C_3^{\rm sp}`（`D_{\rm sp} = 4`）与 8-链时空立方体 `C_3^{\rm st} = \mathrm{cyl8}`（`D_{\rm st} = 8`）合并给出 `D = 12, M_{\rm int} = 4, M_{\rm non} = 1 \le 4, \mathrm{uncov} = 0`，得精确不等式：
$$\gamma(H_{\rm TG}) \;\ge\; \gamma_{C_3^{\rm sp}}(\beta;\; 4\beta) + 2\,\gamma_{\rm cyl8}(\beta;\; 4\beta) - 2. \tag{2.4}$$

### 2.3 定理 B4：`C_3 W3b(8+4)` 闭式 `g_\perp` 引擎（`W_e^{(2\text{-link})} + V_e (V_e^T H_B V_e)^{-1} V_e^T`）

在 12-链 `C_3` 上分解 `L^2_0 = \mathcal A_1 \oplus \mathcal A_1^\perp`（`g_{C_3} \ge \mathrm{Schur}_{2\times 2}(g_{11}, g_\perp, \|H_{\perp 1}\|)`），取 2-块划分 `W3b(8+4)`: `A = \mathrm{cyl8}`（8 链）, `B = W`（4-链环）：
1. **精确正交分解 `[T]`**：`\mathcal A_1(C_3)^\perp = (\mathcal M_{A+B} \cap \mathcal A_1^\perp) \oplus \mathcal M_{A+B}^\perp`；
2. **三行精确 2-链恒等式 `[T]`**：对 `e \in A, j \in N_B(e)`，固定 `U_{-\{e,j\}}` 后 `u(U_A)` 仅依赖 `U_e`，令 `T = E_e : L^2_0(U_e) \to L^2_0(U_j)`，精确有
   $$\|P_j (E_e u)\|^2 = \langle u, T^* T(I - T^* T) u \rangle \;\le\; \rho_{2\text{-link}}(\beta;\; \tilde k_e, \tilde k_j, \theta)^2 \|P_e u\|^2, \qquad \tilde k_x \ge \max(0, |A_{\rm ext}[x]| - \beta), \tag{2.5}$$
   完全消去 `1/(1-\rho^2)`、`1/\lambda_1(k)` 与假二值外场伪影！
3. **`H_B`-最优交跨项界 `[T]`**：令 `W_e^{(2\text{-link})} := \sum_{j \in N_B(e)} \sup \rho_{2\text{-link}}^2`，对固定 `U_A` 令 `V_e := \mathrm{Ran}(\tilde E_{\mathrm{staple}(e)}^{(B|U_A)} - E_B)`（包含非阿贝尔扭转 `R \in \{+I, -I, i\sigma_1\}`），则能量加权耦合常数满足小块界：
   $$C_A^2 \;\le\; \sup_{U_A} \lambda_{\max}\!\left(H_B^{-1/2}\Bigl(\sum_{e \in A} W_e^{(2\text{-link})} V_e (V_e^T H_B V_e)^{-1} V_e^T\Bigr) H_B^{-1/2}\right), \tag{2.6}$$
   代入 2-参数 Young + Halmos 两投影闭式极小即得无 12-链 `eigsh` 的闭式 `g_\perp^{\rm CF}`。

### 2.4 实测数值天花板汇总（4D `SU(2)` & 4D `Z_2`，`[E]`）

- **4D `SU(2)` 真实阻挫天花板**（`test_c2attack62_engines.py` `[3]` 与 2-链丰富基 split-half OOS 实测）：
  - `C_3` 全 `O(4)`（`3\gamma_{C_3}(4\beta) - 2 > 0`）：`b = 0.80: +0.309`（丰富基 `+0.368`）、`b = 1.00: +0.132`（丰富基 `+0.047`）、`b = 1.15: +0.029 / -0.025`、`b = 1.30: -0.163` **`\implies` 真实天花板 `\approx 1.13–1.18`**；
  - `H_4^{\rm TG}`（`2\gamma_{H_4^{\rm TG}}(3\beta) - 1 > 0`）：`b = 0.80: +0.315`、`b = 1.00: +0.111`（丰富基 `+0.201`，且 `2`-块 `g_{C_3}(3\beta)(1-\rho_{12}) = 0.734 \times (1 - 0.241) = 0.557 > 0.500`！）、`b = 1.15: +0.010`（丰富基 `+0.022`，`\rho_{12} = 0.259 < I_2/I_1 = 0.273`！）、`b = 1.30: -0.098` **`\implies` 真实天花板 `\approx 1.18–1.20`**；
- **现有闭式 `W3b(8+4)` 引擎已验证过线窗口**（全 5 阻挫外场 `h=0, unif4, cor3, 2opp, 6fr4` + 非阿贝尔 `i\sigma_1` 扭转）：
  - 插入 **`C_3` 全 `O(4)`**（`c61_gperp_2link_fixed.py`）：**全 5 外场在 `\beta = 0.7000` 全通过**（`3g-2 = +0.0049` 至 `+0.1801`；`h=0, unif4` 通至 `0.74`）；
  - 插入 **`H_4^{\rm TG}`**（`h_{\max} = 3\beta`，阈值 `0.500/(1 - I_2/I_1)`）：**全 4 阻挫外场在 `\beta = 0.7500` 全通过**（`2g_{H_4}-1 = +0.0147` 至 `+0.1042`；`h=0` 在 `0.80` 仍 `+0.0203` 通过）！
- **小块 Dobrushin–Shlosman `DS(V)` 对比判死**（`test_c2attack62_engines.py` `[3]`）：
  - 4D `Z_2`：`\alpha_{\rm DS}(1\text{-link}) < 1` 至 `0.055`；`\alpha_{\rm DS}(C_3)` 至 `0.085`；`\alpha_{\rm DS}(\mathrm{STAR}(e_0)) = 270 \tanh^2(b)\tanh^2(5b) < 1` 仅至 `0.115`（远低于 `C_3` Knabe `0.38`）；
  - 4D `SU(2)`：`\alpha_{\rm DS}(\mathrm{STAR}(e_0), O(4)) \approx 270(\beta/4)^2 g_1(5\beta)^2` 在 `0.45` 为 `0.761`、在 `0.50` 为 `1.085`、在 `0.65` 为 `2.515` **`\implies` 约 `0.48`（TG `~0.52`）即死掉**，原因在于 `DS(V)` 的 `W_1` 求和承受完整 3D 边界周长 `|\partial V| \sim 144\text{–}270` 而缺乏 `L^2` 正交抵消。

---

## §3 四模型 + 4D `Z_2` / `U(1)` 强制酸测表（`AGENTS.md` §6）

| 试金石模型 | 引擎 A（特征 / Mayer `L^6` + Kraft） | 引擎 B（`C_3 / H_4^{\rm TG} / Q_k` Knabe 递阶） |
|---|---|---|
| **1. 4D 自由 Maxwell 场（`\beta \to \infty` 无质量光子）** | `w(\beta) \to \infty` 严格发散不收敛（**通过**，零假隙） | `g_{\rm Maxwell}(Q_k) \le \frac{1}{3}(1 - \cos\frac{\pi}{k+1}) < \frac{1}{k+1}` 对**一切 `k \ge 1`** 严格不成立（`k=1: 0.333 < 0.500`，`k=2: 0.167 < 0.333`，`k=8: 0.020 < 0.111`，`test_c2attack62_engines.py` `[2]` 实证 **通过**） |
| **2. 2D 纯 `SU(2)` Yang–Mills（开边界/树）** | 无闭 2-曲面（`N_{\rm closed} \equiv 0`），`Z \equiv 1` 精确平凡（**通过**） | 精确因子化 `\rho = 0, C_A = C_B = 0, \gamma_{Q_k} = 1 > \frac{1}{k+1}`（**通过**） |
| **3. `M6` / 单 plaquette 模型** | 仅 1 张 plaquette 无闭曲面，平凡（**通过**） | `C_3` / `H_4^{\rm TG}` 退化为精确单 plaquette 2+2 切分，复现精确谱隙（**通过**） |
| **4. 4D `Z_2`（`\beta_c = 0.4407`）& 4D `U(1)`（`\beta_c \approx 1.01`）** | `Z_2 \le 0.0952 < 0.4407`、`U(1) \le 0.0386 < 1.01`（**通过**，但过紧无竞争优势） | `Z_2`: `C_3` 过 `0.38 < 0.4407`，`0.40` 处 `-0.057`；`U(1)` 库仑相 `\gamma_{Q_k} = O(k^{-2}) < 1/(k+1)`（**通过**，严守临界线） |

---

## §4 柱 2 彻底转 `[T]` 的分阶段工程路线图（`0.655 \to 0.700 \to 0.750 \to 1.20 \to \beta_{\rm UV}`）

1. **阶段 1（立即可编码，`C2ATTACK-62A`：时间规范 `\beta \le 0.6650`）**：将 `C2ATTACK-61` 4-基 3-链 `S^3`-IBP + `TG3 cyl8` 零缺口区间化，立即将时间规范 `[T]` 窗口从 `0.6550` 推至 `0.6650`（零新引理）。
2. **阶段 2（`C2ATTACK-62B`：全 `O(4)` `\beta \le 0.7000` + 时间规范 `H_4^{\rm TG}` `\beta \le 0.7500`）**：将定理 B4 的 4 个小块零离散误差认证子模块落地：
   - **M1（2-链 `\rho_{2\text{-link}}` `[T]` 上界）**：`SO(2)` 约化 2D 球谐/复 Bernstein 精确认证 `\rho_{2\text{-link}}(\beta; \tilde k_e, \tilde k_j, \theta)`（仅 2 链、3 标量参数）；
   - **M2（4-链环 `W` 与 8-链 `cyl8` 小块 `[T]` 谱隙及 `C_A, C_B`）**：复用 `C2ATTACK-60` 复 Bernstein 算子范数引擎认证 4-链 `W` 与 8-链 `cyl8`（分拆为 `4+4`）的 `(g_1, g_{11}, g_\perp, \|H_{\perp 1}\|)` 及扭转 `R \in SU(2)` 下的 `C_A, C_B`；
   - **M3（`\mathcal A_1(C_3)` 全谐波 `j \ge 1/2` 界）**：`g_{11}^{\rm LB} = (1 - \max r_e^2)/(1 + \lambda_{\max}(R_{\rm off}))` 与 `\|H_{\perp 1}\|^{\rm UB}` 区间认证；
   - **M4（`H_4^{\rm TG}` 12-键耦合 `\rho_{12\text{-bond}}` 界）**：将 `TG3 cyl8` 的 4-键张量积 `S^3`-IBP 推广至 12-键平行耦合 `\prod_{e=1}^{12} e^{\beta U_e^{(0)} \cdot U_e^{(1)}}`，以同一套 `C_3` 引擎免费将 `[T]` 窗口由 `0.700`（全 `O(4)`）直接跳推至 **`0.750+`**（`H_4^{\rm TG}`）！
3. **阶段 3（`C2ATTACK-63`：突破 `\beta = 1.00–1.18`）**：利用 `C_3` 自身真实阻挫天花板 `1.15` 与 `H_4^{\rm TG}` 真实天花板 `1.20`，以 `C_3` 精确多块交替投影 / 4-着色子块或有限维 `SO(3)/SU(2)` 截断 + `S^3`-IBP 尾项替代 `W3b(8+4)` 2-参数 Young 损耗（当前损耗约 `0.40`），直接把无条件 `[T]` 窗口推过 **`\beta = 1.00`**！
4. **阶段 4（`C2ATTACK-64+`：桥接 `\beta_{\rm UV}`、彻底关闭柱 2）**：基于定理 B1 的 `Q_k = [0, k]^4` 递阶（阈值 `1/(k+1) \to 0`），结合粗粒化块 Glauber（将 `Q_k` 与 Balaban 涂抹重整化块化对接，对接柱 1 的弱耦合大场 RG 阈值 `\beta_{\rm UV}`），从而实现全中窗 `(0, \beta_{\rm UV}]` 的无条件 `[T]` 闭环。
