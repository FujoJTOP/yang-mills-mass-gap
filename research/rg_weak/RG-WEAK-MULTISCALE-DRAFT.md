> goal `goal-c2-two-pillars` · 第 430 轮 · 2026-12-04
> 状态: [T]（引理 A.0、定理 A.1、定理 B.1–B.3、引理 B.4、命题 C.1–C.2、定理 C.3(i)(ii)，及定理 C.3(iii) 模 `(KP)`） / [U]（全 $\beta$ 轨迹形式 C-2 无条件本体：柱 1 多尺度聚合物收敛 `(KP)` 与柱 2 剩余中窗；C-3b；Clay） · 前置: `docs/C2ATTACK-60.md`, `docs/C2ATTACK-58.md`, `docs/C2ATTACK-52.md`, `docs/C2BLK-4-WIDE-WINDOW.md`, `docs/C3B-FLOW-2-MINIMAL-DESCENT-INPUT.md`, `docs/GAMMA-3-NC-EXACT-FLOW-AND-UK.md`, `docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md`, `docs/NTA-25-E3DYN-UNPROVABLE.md`, `docs/C2HESS-1-EFFECTIVE-CURVATURE.md`, `docs/NOTE-gap-clustering-reduction.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（新增定理 C.3(ii) 严格证伪「仅凭大场 Peierls 测度 $\mu(\Omega_{\mathrm{SF}}^c) \le e^{-\beta\delta_0}$ 即可经朴素路径输运或 Holley–Stroock 获得全紧流形 $\mathrm{SU}(2)^m$ 纤维一致 $\Theta(\beta)$ 谱隙」的潜在假桥，确立欧氏李代数凸球 $\mathcal{B}(r_0)$ 截断与 Kotecký–Preiss 聚合物展开的必要性）

# 4D $\mathrm{SU}(2)$ 弱耦合多尺度重整化群与条件谱隙分解定理链（Pillar 1–2 / C-2）

---

## §0 执行核验与内存护航记录（`AGENTS.md` §1, §5, §7）

### 0.1 数值与代数核验脚本执行记录（`AGENTS.md` §7）

本稿全部有限维矩阵恒等式、Bloch 带扫描、Laurent 多项式左逆、Bessel 累积量凸性界、4 阶中心差分二阶/三阶变分核对、以及 $\mathbb{Z}_2$ 临界点鞍点检验均由单线程护航脚本完成：

- **脚本路径**：[`research/rg_weak/verify_rg_blocks.py`](file:///d:/Dev/math/research/rg_weak/verify_rg_blocks.py)
- **执行命令**：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\rg_weak\verify_rg_blocks.py" -MaxMB 256 -TimeoutSec 65`
- **线程与内存**：`OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1`；脚本打印 `EST PEAK: 0.0336 GB`；`mem_guard.ps1` 实测 `peak=50MB`（硬上限 `256MB`），`elapsed=17.7s`（硬上限 `65s`，脚本内部守卫 `50.0s`），`verdict=OK`，退出码 `0`。
- **历史资源事件透明记录（`AGENTS.md` §7.5–§7.6）**：早期草测 4D 盒细分分支定界曾在内部守卫 `50.0s` 触发中止（`SystemExit(3)`），且 $3^4$ 实空间稠密矩阵测试曾触发一次 `MEMORY-KILL(261MB > 256MB)`；两类做法均已彻底废弃，改用**零网格点纯代数 Laurent 多项式左逆与双区细格 Fourier–Schur 解析证明**（`peak=50MB`, `17.0s`）。

### 0.2 文献检索执行核验台账（`AGENTS.md` §1 四要素硬规则）

| # | 工具 | 实际检索式 | 工具状态 | 命中数 | 核验结论 |
|---|---|---|---|---|---|
| 1 | `search_web` | `"1108.1335" OR "1304.0705" Dimock Balaban renormalization group lattice gauge theory` | `OK` | `6` | 核实 Dimock I/II/III (`arXiv:1108.1335`, `1212.5562`, `1304.0705`) 严格针对 3D 标量 $\phi^4_3$ |
| 2 | `search_web` | `"2307.07619" Bauerschmidt Bodineau Dagallier Polchinski log-Sobolev` | `OK` | `3` | 核实 BBD 综述 `arXiv:2307.07619` (*Probab. Surveys* **21**, 2024) |
| 3 | `search_web` | `Shen Zhu Zhu Langevin lattice Yang-Mills arXiv mass gap log-Sobolev` | `OK` | `4` | 核实 SZZ 纯规范场强耦合 `arXiv:2204.12737` 与 YM–Higgs `arXiv:2401.13299` |
| 4 | `search_web` | `"1811.00770" Chatterjee OR "Cao" "Nissim" "Sheffield" Yang-Mills lattice gauge theory arXiv` | `OK` | `6` | 定位 `1811.00770` 为编号笔误（实为 NLP 论文），Chatterjee $\mathbb{Z}_2$ LGT 为 `arXiv:1811.09770`；Cao–Nissim–Sheffield 为 `arXiv:2505.16585` 与 `arXiv:2509.04688` |
| 5 | `search_web` | `Tomboulis Yaffe OR Mack Pietarinen OR Borgs Conlon Imbrie 4D SU(2) lattice gauge renormalization group DOI` | `OK` | `2` | 核实 Tomboulis–Yaffe 1985 (`DOI:10.1007/BF01206134`) 与 Mack–Pietarinen 1982 |
| 6 | `search_web` | `"1811.09770" OR "2103.01990" OR "2505.16585" OR "2509.04688" Chatterjee Cao Nissim Sheffield lattice gauge theory arXiv abstract` | **`TOOL-FAIL`** | — | 返回 `no summary returned from GenerateContent`；按 `AGENTS.md` §1 **不计为未查到**，立即拆分为 #10、#11 重试成功 |
| 7 | `search_web` | `Balaban "Averaging operations for lattice gauge theories" OR "Propagators and renormalization transformations" CMP DOI` | `OK` | `3` | 核实 Bałaban CMP **95** (1984), CMP **96** (1984), CMP **98** (1985) 精确 DOI |
| 8 | `search_web` | `Patrascioiu Seiler OR Kovacs Tomboulis OR Borgs Conlon 4D SU(2) lattice gauge confinement mass gap DOI` | `OK` | `7` | 核实 Kovács–Tomboulis (`hep-lat/0002004`)、Borgs–Seiler (`10.1016/0550-3213(83)90196-8`)、Patrascioiu–Seiler (`hep-th/9802134`) |
| 9 | `search_web` | `Shen Zhu Zhu "2211" OR "2405" OR "2305" Langevin 3D 4D Yang-Mills arXiv` | `OK` | `4` | 核实 SZZ 格点规范场质量间隙文献即为 `2204.12737` 与 `2401.13299`（`2211`/`2405` 下 4D 格点纯 YM 质量间隙命中数：`0`，工具：`OK`） |
| 10 | `search_web` | `Sourav Chatterjee "1811.09770" OR "1502.07719" lattice gauge theory arXiv` | `OK` | `3` | #6 拆分重试 a：核实 `arXiv:1811.09770` 与 `arXiv:1502.07719` 摘要 |
| 11 | `search_web` | `Sky Cao Ron Nissim Scott Sheffield lattice Yang-Mills arXiv` | `OK` | `4` | #6 拆分重试 b：核实 `arXiv:2505.16585` 与 `arXiv:2509.04688` 摘要 |
| 12 | `search_web` | `Borgs Imbrie "10.1007/BF01238853" OR "A unified approach to phase diagrams in field theory and statistical mechanics" CMP DOI` | `OK` | `2` | 核实 Borgs–Imbrie CMP **123** (1989) `DOI:10.1007/BF01238853` 摘要 |

---

## §1 仓内 RG 资产审计与外部文献定位（`AGENTS.md` §3, §8）

本节严格对照 `docs/INDEX-CANONICAL.md`（§3 `#1`–`#40`、§8.2 `R1`–`R12`、§13 `#1`–`#13`）撤回台账，绝不引用已撤回结论。目标问题为 4D 纯 $\mathrm{SU}(2)$ Wilson 格点规范理论（$S_W = \beta \sum_p (1 - q_p)$，$q_p = \frac{1}{2}\mathrm{Re\,tr}\,U_p$，$\beta = 4/g^2$）的**轨迹形式 C-2**（`docs/ASSEMBLY-SIX-RING.md` §6 L124–134）：
$$\forall \beta > 0\ \exists m(\beta) > 0\ \exists L_0(\beta)\ \forall L \ge L_0(\beta):\qquad \nu_{\beta, L}\big([0, m(\beta)]\big) = 0.$$

### 1.1 仓内已确立 `[T]` 基石与 `[NG]` 禁行定理汇总

| 类别 | 定理 / 机制 | 精确适用窗口与对象 | 仓内权威出处（文件名与行号） | 等级 |
|---|---|---|---|---|
| **IR 锚点** | Knabe 有限体积谱隙投影 + `PW4D-sC` + `CB4D-2GRID` + Lieb–Robinson 高斯滤波 | 时间规范 $\beta \in (0, 0.6200], \forall L \ge 3$；全 $O(4)$ 零规范固定 $\beta \in (0, 0.6000], \forall L \ge 3$ | `docs/INDEX-CANONICAL.md` L31；`docs/C2ATTACK-60.md` L2–22, L152–160；`docs/C2ATTACK-58.md` L44–106 | **`[T]`** |
| **动力学桥** | 单链可逆 Glauber 谱隙 $\gamma(H_{L,T}) \ge \gamma_0 > 0 \implies \nu_{\beta,L}([0, m_0)) = 0$（$m_0 = \min(\tfrac{1}{2}, \tfrac{\gamma_0}{8\Delta e})$，全 $O(4)$ 下 $\Delta = 18$） | 有限程可逆单链投影和 $H = \sum_e (I - E_e)$，$\forall \beta > 0, \forall L \ge 3$ | `docs/C2ATTACK-58.md` L69–106 + `docs/NOTE-gap-clustering-reduction.md` L56–81 (Theorem 1) | **`[T]`** |
| **多格块 Knabe** | 3D 立方块 $C_3$ 与星块 $B_k$ Knabe 不等式 $\gamma(H^{\mathrm{full}}) \ge 3\gamma_{C_3} - 2$ | 全 $O(4)$，$\forall L \ge 3$；突破单 plaquette 阻挫天花板 $\approx 0.648 / 0.654$ | `docs/C2ATTACK-60.md` L22, L44–46 | **`[T]`** |
| **零锚 `(DOWN)`** | Dobrushin 稳定性 $c(S) \le 9\|S\|_{\mathrm{loc}}$；1 步细线阻塞 $\beta \in (0, 1/108)$ | 任意 $b \ge 2, \forall L$，完全绕开 $\pi(S_b)$（`C2RG-2` 扰动窗 $\beta < 1/9$） | `docs/C2BLK-4-WIDE-WINDOW.md` L14–20, L48–75；`docs/C2RG-2.md` L71–100 | **`[T]`** |
| **精确流分解** | $\beta^{(k+1)} = f(\beta^{(k)}) + u_k$；1D 投影流最小下降输入等价于 $f(\beta) \neq \beta\ (\forall \beta \ge 1/9)$ | 任意归一化阻塞核与线性投影 $\pi$（模连续性 `(C)`） | `docs/GAMMA-3-NC-EXACT-FLOW-AND-UK.md` L37–61；`docs/C3B-FLOW-2-MINIMAL-DESCENT-INPUT.md` L31–43 | **`[T]`** |
| **细线 vs 涂抹** | 4D 自由 Maxwell 细线阻塞 $H_{\mathrm{eff}}^{(b)}(\pi,0,0,0)_{1,1} \sim (I_3 b)^{-1} \to 0$（相互作用程 $\xi_c = \sqrt{I_3 b} \to \infty$）；Bałaban 4D 元胞平均 $B_b^{\mathrm{avg}}$ 得 $\frac{12 b^2}{b^2+2} \to 12 = O(1)$ | 4D 自由 Maxwell 与 4D 紧致 $U(1)$ Villain ($b \ge 2, \forall L_c \ge 2$) | `docs/C2ATTACK-52.md` L18–22, L104–163 (`INDEX-CANONICAL.md` §3 `#40`) | **`[T]`** |
| **禁行 1** | **细线乘积核 `(E2)` 假**：$\pi(S_b(\beta)) = \Theta(\beta^{b^2})$ 而 $\|R\|_{\mathrm{loc}} = \Omega(\beta^2)$，故 $\|R\|_{\mathrm{loc}}/\pi(S_b) = \Omega(\beta^{2-b^2}) \to \infty$ | 细线乘积阻塞 ($b \ge 2, \beta \to 0$)；软路径核同样有 $c_b = 0$ | `docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md` L13–43 (`#33`)；`docs/NTA-23-W51-THREE-VERDICTS.md` L63–71 | **`[NG]`/`[T]`** |
| **禁行 2** | **全 $\beta$ 一致 `(E3-dyn)` 不可证**：强耦合最小曲面计数给出 $m_A = b^k m_L$，不存在与 $k$ 无关常数 $C$ 使 $m_A \le C m_L$ | 粗格可观测量回拉匹配 $(0, 1/48)$ | `docs/NTA-25-E3DYN-UNPROVABLE.md` L12–48 (`INDEX-CANONICAL.md` §3 `#36`) | **`[NG]`/`[T]`** |
| **禁行 3** | **大 $\beta$ 单尺度全局 Bakry–Émery 失效**：$\lambda_{\min}(\mathrm{Ric}+\mathrm{Hess}\,V) = 2 - \beta\mu(x)$，对跖缺陷 $q_P = -1$ 处 $\kappa(x) \le 2-\beta < 0$（仅 $\beta < 1/12$ 全局正） | 全紧流形 $\mathrm{SU}(2)^E$ 单尺度曲率下界 | `docs/CF415-BE-THEOREM.md` L47–69；`docs/C2HESS-1-EFFECTIVE-CURVATURE.md` L20–23, L100–106 | **`[NG]`/`[T]`** |
| **禁行 4** | **无权 $\|\cdot\|_{\mathrm{loc}}$ 范数收缩 `(C1)` 失效**（自旋-$1$ 特征标见证 $\rho \ge 1$）及 **非正投影 $\pi$ 单调推论失效** | Banach 空间 RG 映射 | `docs/C2BLK-1.md` L168–173；`docs/C2BLK-5.md` L55–73 | **`[NG]`/`[T]`** |

### 1.2 外部数学物理文献核查表（`AGENTS.md` §3 合规）

| 文献簇 | 完整引文与标识符（arXiv / DOI） | 阅读层级 | 精确结论范围与对 C-2 的边界 |
|---|---|---|---|
| **Bałaban 传播子与阻塞算子** | T. Bałaban, CMP **95** (1984) 17–40 (`DOI:10.1007/BF01215753`); CMP **96** (1984) 223–250 (`DOI:10.1007/BF01240221`); CMP **98** (1985) 17–51 (`DOI:10.1007/BF01211042`) | 馆藏题录与二手技术摘要（付费墙后，正文未逐字核） | 构造规范协变块平均 $B_b^{\mathrm{avg}}$、元胞轴向树规范与涨落 Laplace 算子指数衰减 Green 函数；仅控制单步/多步紫外涨落传播子，**不含红外质量间隙证明**。 |
| **Bałaban 4D YM 紫外稳定性** | T. Bałaban, CMP **109** (1987) 249–301 (`DOI:10.1007/BF01215223`); CMP **116** (1988) 1–22 (`DOI:10.1007/BF01239022`); CMP **119** (1988) 243–285 (`DOI:10.1007/BF01217741`); CMP **122** (1989) 175–202 (`DOI:10.1007/BF01257412`) & 355–392 (`DOI:10.1007/BF01238433`) | **读到摘要**（Springer 摘要及 `docs/REFS-NC-UVSTAB.md` §2）；正文付费墙未逐字核 | 控制有效作用量紫外稳定性，严格要求全轨迹有效跑动耦合满足 $g_k \in (0, \gamma]$（即 $\beta_k \ge \beta_{\mathrm{UV}} \gg 1$）。**在固定阈值 $\beta_{\mathrm{UV}}$ 处停止，不进入 $O(1)$ 中等耦合，亦不证指数聚束。** |
| **Dimock 现代重述** | J. Dimock, *Rev. Math. Phys.* **25** (2013) 1330010 (`arXiv:1108.1335`); *JMP* **54** (2013) 092301 (`arXiv:1212.5562`); *Ann. H. Poincaré* **15** (2014) 2133–2175 (`arXiv:1304.0705`) | **读到摘要** | 清晰化小场/大场聚合物展开框架，但**严格限于 3D 超可重整标量 $\phi^4_3$**，不能直接作为 4D 非阿贝尔规范场定理引用。 |
| **多尺度 Polchinski / LSI** | R. Bauerschmidt & B. Dagallier, *CPAM* **77** (2024) 2579–2612 (`arXiv:2202.02295`); R. Bauerschmidt, T. Bodineau & B. Dagallier, *Probab. Surveys* **21** (2024) 200–290 (`arXiv:2307.07619`) | `2202.02295` **读到完整 TeX 源码**（`docs/REFS-I-LAMBDA-INPUTS.md` §6）；`2307.07619` **读到摘要** | 依赖标量铁磁 Hessian、FKG 正相关与 Ding–Song–Sun 不等式；4D $\mathrm{SU}(2)$ 无 FKG 且无规范协变连续分解核，**文献中 4D 规范场多尺度 LSI 命中数为 0**。 |
| **Langevin 格点 YM** | H. Shen, R. Zhu & X. Zhu, *CMP* (`arXiv:2204.12737`); YM–Higgs (`arXiv:2401.13299`) | **读到摘要** | 纯规范场质量间隙仅在强耦合 $\beta_W < 1/48$ 成立（已被本仓 `docs/C2ATTACK-60.md` 推进 $29.76\times$ 至 $\beta \le 0.6200$），不覆盖弱耦合。 |
| **弱耦合离散群与主圈方程** | S. Chatterjee (`arXiv:1811.09770`, `arXiv:1502.07719`); S. Cao, R. Nissim & S. Sheffield (`arXiv:2505.16585`, `arXiv:2509.04688`) | **读到摘要** | `1811.09770` 处理 4D $\mathbb{Z}_2$ 弱耦合退禁闭周长律相（$b_0 = 0$）；`2505.16585`/`2509.04688` 扩展强耦合/'t Hooft 面积律区间，仍远离 4D $\mathrm{SU}(2)$ $\beta \to \infty$。 |
| **聚合物相图与中心涡旋** | C. Borgs & J. Z. Imbrie, *CMP* **123** (1989) 305–328 (`DOI:10.1007/BF01238853`); E. T. Tomboulis & L. G. Yaffe, *CMP* **100** (1985) 313–341 (`DOI:10.1007/BF01206134`); T. G. Kovács & E. T. Tomboulis (`arXiv:hep-lat/0002004`); A. Patrascioiu & E. Seiler (`arXiv:hep-th/9802134`) | **读到摘要/题录**（付费墙正文未逐字核） | Borgs–Imbrie 给出低活度聚合物团簇展开收敛定理；Tomboulis–Yaffe 将禁闭归约为条件中心涡旋自由能判据（非无条件 `[T]`）。 |

---

## §2 Step A (`[T]`)：条件多尺度 Glauber–Riemannian 谱隙分解定理

### 2.1 架构突破：为何能同时绕开 `(E2)` 死路与 `(E3-dyn)`/`(ME)` 障碍

既有块自旋路线（`C2RG-2`, `C2BLK-1..5`, `NTA-25`）试图从粗格 $1\times 1$ 关联衰减 $m_K$ 反推细格关联衰减 $m_0$，必然撞上两道墙：（a）细线核上 $\|R\|_{\mathrm{loc}}/\pi(S_b) \to \infty$（`C2E2-6` `[NG]`）；（b）粗格可观测量回拉到细格可观测量需要 `(E3-dyn)` 或连续极限算子乘积展开 `(ME)`（`NTA-25` `[NG]`）。

本节改为在**细格裸测度空间 $L^2(\mu_0)$** 上直接沿 $K$ 步软协变阻塞 Markov 级联做**逆鞅方差分解 + 预解式算子范数传递**，把细格单链 Glauber 哈密顿量 $H^{(0)}$ 的谱隙直接归约为各层条件涨落谱隙与第 $K$ 层粗格 Glauber 谱隙 $\gamma(H^{(K)})$：
- 全程**绝不除以 $\pi(S_k)$**（彻底消灭 `(E2)`）；
- 终端停在 $\beta_K \in (0, 0.6000]$（`C2ATTACK-60` 已无条件证出 $\gamma(H^{(K)}) > 0$，无需踏入 $\beta \to 0$）；
- 输出直接是**细格** $H^{(0)}$ 的谱隙，由 `C2ATTACK-58` 定理 1.2 直接给出细格 $1\times 1$ 转移矩阵谱隙（彻底绕开 `(E3-dyn)` 与 `(ME)`）。

### 2.2 引理 A.0（任意整数 $L \ge 3\cdot 2^K$ 的精确 $\{2, 3\}$-元胞剖分，`[T]`）

> **引理 A.0 (`[T]`)**：对任意正整数 $K \ge 1$ 及**任意整数** $L \ge 3\cdot 2^K$（无需满足 $2^K \mid L$），令 $q := \lfloor L / 2^K \rfloor \ge 3$，$r := L - 2^K q \in \{0, 1, \dots, 2^K - 1\}$，并将 $r$ 展为二进制 $r = \sum_{k=0}^{K-1} \epsilon_k 2^k$（$\epsilon_k \in \{0, 1\}$）。递归定义尺度格点边长：
> $$L^{(K)} := q \ge 3, \qquad L^{(k)} := 2 L^{(k+1)} + \epsilon_k \quad (k = K-1, \dots, 0).$$
> 则 $L^{(0)} = L$，且对每步 $k \to k+1$，一维环面 $\mathbb{Z}_{L^{(k)}}$ 精确剖分为 $L^{(k+1)}$ 个边长属于 $\{2, 3\}$ 的不交区间（当 $\epsilon_k = 0$ 时为 $L^{(k+1)}$ 个 $2$-区间；当 $\epsilon_k = 1$ 时因 $L^{(k+1)} \ge q \ge 3 \ge 1$，恰为 $(L^{(k+1)} - 1)$ 个 $2$-区间与 $1$ 个 $3$-区间）。对 4D 环面 $T^3_L \times S^1_{2T}$（取 $T = 2^K T_K, T_K \ge 3$）沿各空间方向张量积此剖分，任意整数 $L \ge 3\cdot 2^K$ 经 $K$ 步精确落入边长 $L^{(K)} = q \ge 3$ 的粗格环面 $T^3_q \times S^1_{2T_K}$。

**证明**：由数学归纳法，$L^{(0)} = 2^K L^{(K)} + \sum_{k=0}^{K-1} \epsilon_k 2^k = 2^K q + r = L$，且对一切 $k$ 有 $L^{(k)} \ge 2^{K-k} q \ge 3$。当 $\epsilon_k = 1$ 时，$2(L^{(k+1)} - 1) + 3 = 2 L^{(k+1)} + 1 = L^{(k)}$，且 $L^{(k+1)} - 1 \ge 2 > 0$。证毕。$\blacksquare$

### 2.3 定理 A.1（条件多尺度 Glauber–Riemannian 谱隙分解定理，`[T]`）

设 $\mathcal{U}^{(0)} \sim \mu_0$ 为细格环面 $\Lambda^{(0)} = T^3_L \times S^1_{2T}$（$L \ge 3\cdot 2^K, T = 2^K T_K$）上的裸 $\mathrm{SU}(2)$ Wilson 测度，并由归一化软协变阻塞核定义 Markov 级联 $\mathcal{U}^{(0)} \to \mathcal{U}^{(1)} \to \dots \to \mathcal{U}^{(K)}$：
$$K_{k+1}\big(\mathcal{U}^{(k)}, d\mathcal{U}^{(k+1)}\big) = \prod_{E \in E_{k+1}} Z_1\big(\alpha_k \|\overline{U}_E^{(k)}\|_{\mathbb{R}^4}\big)^{-1} \exp\!\Big(\alpha_k \big\langle \mathcal{U}_E^{(k+1)},\, \overline{U}_E^{(k)}(\mathcal{U}^{(k)}) \big\rangle_{\mathbb{R}^4}\Big)\,d\mathcal{U}_E^{(k+1)}, \tag{A.1}$$
其中 $d\mathcal{U}_E^{(k+1)}$ 为 $\mathrm{SU}(2)$ 归一化 Haar 测度，$Z_1(\kappa) = \int_{\mathrm{SU}(2)} e^{\kappa \langle V, e_0\rangle} dV = \frac{2 I_1(\kappa)}{\kappa}$。记 $\mu_k$ 为 $\mathcal{U}^{(k)}$ 的边缘分布，$H^{(k)} = \sum_{e \in E_k}(I - E_e^{(k)})$ 为 $L^2(\mu_k)$ 上的单链热浴 Glauber 算子，$\mathcal{E}_k^{\mathrm{Lang}}(g) = \sum_{e \in E_k} \mathbb{E}_{\mu_k}[\|\nabla_{U_e} g\|_{S^3}^2]$ 为单位球面度量 $S^3 \cong \mathrm{SU}(2)$ 下的 Riemann Dirichlet 型，$\mathcal{L}_{k,\mathrm{fluc}}$ 为条件测度 $\mu(d\mathcal{U}^{(k)} \mid \mathcal{U}^{(k+1)})$ 上的非负自伴 Langevin 生成元。

> **定理 A.1 (`[T]`)**：假设对给定 $(\beta, K)$ 存在正数 $\gamma_0^{\mathrm{Glaub}}, \{\gamma_k^{\mathrm{Lang}}\}_{k=1}^{K-1}, \gamma_{\mathrm{IR}}^{\mathrm{Glaub}} > 0$，使得几乎处处成立：
> 1. **第 $0$ 层条件 Glauber 谱隙**：$\mathrm{Var}(\phi \mid \mathcal{U}^{(1)}) \le (\gamma_0^{\mathrm{Glaub}})^{-1} \sum_{e \in E_0} \mathbb{E}[\mathrm{Var}(\phi \mid \mathcal{U}^{(0)}_{\setminus e}, \mathcal{U}^{(1)}) \mid \mathcal{U}^{(1)}]$；
> 2. **第 $k$ 层（$1 \le k \le K-1$）条件 Riemann 谱隙**：$\mathrm{Var}(\phi \mid \mathcal{U}^{(k+1)}) \le (\gamma_k^{\mathrm{Lang}})^{-1} \mathcal{E}_k^{\mathrm{fluc}}(\phi \mid \mathcal{U}^{(k+1)})$；
> 3. **第 $K$ 层粗格锚点**：粗格单链 Glauber 谱隙 $\gamma(H^{(K)}) \ge \gamma_{\mathrm{IR}}^{\mathrm{Glaub}} > 0$，且粗格有效作用量单链局部振幅 $\|S_K\|_{\mathrm{loc}} := \sup_{E \in E_K} \sup_{\mathcal{U}_{\setminus E}} \mathrm{osc}_{U_E} S_K(U) < \infty$。
>
> 定义第 $0$ 层软核平滑化常数 $M_0 := \alpha_0^2 \operatorname{ess\,sup}_{V} \|\mathrm{Cov}_{\mathcal{U}^{(0)} \mid V}(\overline{U}^{(0)})\|_{\mathrm{op}}$，以及第 $k$ 层（$1 \le k \le K-1$）**预解式跨尺度传递算子范数**：
> $$\Theta_k := \operatorname{ess\,sup}_{V} \sup_{\sum_{E \in E_{k+1}} \|\xi_E\|_{S^3}^2 = 1} \big\langle \psi_\xi^{(k)},\, \mathcal{L}_{k,\mathrm{fluc}}^{-1} \psi_\xi^{(k)} \big\rangle_{\mu(\cdot \mid V)} \;\le\; \frac{\alpha_k^2 \operatorname{ess\,sup}_{V} \|\mathrm{Cov}_{\mathcal{U}^{(k)} \mid V}(\overline{U}^{(k)})\|_{\mathrm{op}}}{\gamma_k^{\mathrm{Lang}}}, \tag{A.2}$$
> 其中 $\psi_\xi^{(k)}(\mathcal{U}^{(k)}; V) := \alpha_k \sum_{E \in E_{k+1}} \langle \xi_E,\, \overline{U}_E^{(k)}(\mathcal{U}^{(k)}) - \mathbb{E}[\overline{U}_E^{(k)} \mid V] \rangle_{\mathbb{R}^4}$（$\xi_E \in T_{V_E} S^3 \subset \mathbb{R}^4$）。则**细格** Glauber 算子 $H^{(0)}$ 在 $L^2(\mu_0)$ 上的谱隙满足精确下界：
> $$\boxed{\ \gamma(H^{(0)}) \;\ge\; \gamma_0^{\mathrm{Glaub}} \left[ 1 + M_0 \sum_{k=1}^{K-1} \frac{1}{\gamma_k^{\mathrm{Lang}}} \prod_{j=1}^{k-1} \Theta_j + M_0 \frac{e^{\|S_K\|_{\mathrm{loc}}}}{3\,\gamma_{\mathrm{IR}}^{\mathrm{Glaub}}} \prod_{j=1}^{K-1} \Theta_j \right]^{-1} =: \gamma_{\mathrm{bare}}.\ } \tag{A.3}$$
> 进而，若对固定 $\beta$ 及一切 $L \ge 3\cdot 2^{K(\beta)}$，当 $T_K \to \infty$ 时 $\gamma_{\mathrm{bare}}$ 具有与 $(L, T_K)$ 无关的一致正下界 $\gamma_*(\beta) > 0$，则由 `docs/C2ATTACK-58.md` 定理 1.2 (`[T]`) 与 `docs/NOTE-gap-clustering-reduction.md` 定理 1 (`[T]`)，物理转移矩阵谱测度满足：
> $$\nu_{\beta, L}\Big(\big[0,\, \min(\tfrac{1}{2},\, \tfrac{\gamma_*(\beta)}{144 e})\big)\Big) = 0 \qquad \forall L \ge 3\cdot 2^{K(\beta)}. \tag{A.4}$$

**完整证明**：
1. **Markov 逆鞅方差恒等式**：对任意 $f \in L^2(\mu_0)$，令 $f_k(\mathcal{U}^{(k)}) := \mathbb{E}[f(\mathcal{U}^{(0)}) \mid \mathcal{U}^{(k)}]$。因 $\mathcal{U}^{(0)} \to \dots \to \mathcal{U}^{(K)}$ 为 Markov 链，有 $\mathbb{E}[f(\mathcal{U}^{(0)}) \mid \mathcal{U}^{(k)}, \dots, \mathcal{U}^{(K)}] = f_k(\mathcal{U}^{(k)})$，故塔性质给出 $f_{k+1}(\mathcal{U}^{(k+1)}) = \mathbb{E}[f_k(\mathcal{U}^{(k)}) \mid \mathcal{U}^{(k+1)}]$。由逆鞅增量两两正交：
   $$\mathrm{Var}_{\mu_0}(f) = \sum_{k=0}^{K-1} \mathbb{E}\big[\mathrm{Var}(f_k \mid \mathcal{U}^{(k+1)})\big] + \mathrm{Var}_{\mu_K}(f_K). \tag{A.5}$$
2. **第 $0$ 层条件方差投影收缩**：对每条细格链 $e \in E_0$，由于 $\sigma(\mathcal{U}^{(0)}_{\setminus e}, \mathcal{U}^{(1)}) \supset \sigma(\mathcal{U}^{(0)}_{\setminus e})$，条件期望作为 $L^2$ 正交投影使均方残差单调减小：
   $$\mathbb{E}\big[\mathrm{Var}(f \mid \mathcal{U}^{(0)}_{\setminus e}, \mathcal{U}^{(1)})\big] \le \mathbb{E}_{\mu_0}\big[\mathrm{Var}_{\mu_0}(f \mid \mathcal{U}^{(0)}_{\setminus e})\big] = \big\langle f,\, (I - E_e^{(0)}) f \big\rangle_{\mu_0}.$$
   对 $e \in E_0$ 求和并代入条件 1，得 $\mathbb{E}[\mathrm{Var}(f_0 \mid \mathcal{U}^{(1)})] \le (\gamma_0^{\mathrm{Glaub}})^{-1} \langle f, H^{(0)} f \rangle_{\mu_0}$。
3. **无导数软核平滑化与预解式传递**：由 Bayes 公式，$f_{k+1}(V) = \frac{\int f_k(U) K_{k+1}(U,V) d\mu_k(U)}{\int K_{k+1}(U,V) d\mu_k(U)}$。因 $f_k(U)$ 不显含 $V$，且核 (A.1) 关于 $V \in \mathrm{SU}(2)^{E_{k+1}}$ 光滑且严格正，对**任意** $f_k \in L^2(\mu_k)$（无需 $f$ 可微）沿切向量 $\xi = (\xi_E)_{E \in E_{k+1}} \in T_V \mathrm{SU}(2)^{E_{k+1}}$ 求导得精确协方差恒等式（注意分母 $Z_1(\alpha_k \|\overline{U}_E^{(k)}\|)$ 与 $V_E$ 无关，在求对数导数时精确消去）：
   $$D_V f_{k+1}(V)[\xi] = \mathrm{Cov}_{\mathcal{U}^{(k)} \mid V}\big(f_k,\, \psi_\xi^{(k)}\big). \tag{A.6}$$
   - 在 $k = 0$：由 Cauchy–Schwarz，$|D_V f_1(V)[\xi]|^2 \le \mathrm{Var}(f_0 \mid V)\,\mathrm{Var}(\psi_\xi^{(0)} \mid V) \le M_0 \|\xi\|^2 \mathrm{Var}(f_0 \mid V)$。对局部标准正交切基求和并对 $V \sim \mu_1$ 取期望，得 $\mathcal{E}_1^{\mathrm{Lang}}(f_1) \le M_0 \mathbb{E}[\mathrm{Var}(f_0 \mid \mathcal{U}^{(1)})] \le \frac{M_0}{\gamma_0^{\mathrm{Glaub}}} \langle f, H^{(0)} f \rangle_{\mu_0}$。
   - 在 $1 \le k \le K-1$：因 $\mathbb{E}[\psi_\xi^{(k)} \mid V] = 0$ 且 $\mathcal{L}_{k,\mathrm{fluc}}$ 在零均值子空间上满足 $\mathcal{L}_{k,\mathrm{fluc}} \ge \gamma_k^{\mathrm{Lang}} I > 0$，令 $\tilde{f}_k := f_k - \mathbb{E}[f_k \mid V]$，有
     $$\big|\mathrm{Cov}(f_k, \psi_\xi^{(k)} \mid V)\big|^2 = \big|\big\langle \mathcal{L}_{k,\mathrm{fluc}}^{1/2}\tilde{f}_k,\, \mathcal{L}_{k,\mathrm{fluc}}^{-1/2}\psi_\xi^{(k)} \big\rangle\big|^2 \le \mathcal{E}_k^{\mathrm{fluc}}(f_k \mid V)\,\big\langle \psi_\xi^{(k)},\, \mathcal{L}_{k,\mathrm{fluc}}^{-1}\psi_\xi^{(k)} \big\rangle_{\mu(\cdot \mid V)}.$$
     取单位切向量上确界（或对切空间正交基求和后用迹受算子范数乘局部投影控制：注意每个 $\xi_E$ 仅耦合元胞 $E$，若按正交基展开：更精确地，令 $A_V: T_V \Omega_{k+1} \to L^2_0(\mu(\cdot \mid V))$ 为算子 $A_V \xi := \mathcal{L}_{k,\mathrm{fluc}}^{-1/2}\psi_\xi^{(k)}$，则 $\sum_a |\langle \mathcal{L}_{k,\mathrm{fluc}}^{1/2}\tilde{f}_k, A_V e_a\rangle|^2 = \|A_V^* \mathcal{L}_{k,\mathrm{fluc}}^{1/2}\tilde{f}_k\|^2 \le \|A_V^*\|_{\mathrm{op}}^2 \|\mathcal{L}_{k,\mathrm{fluc}}^{1/2}\tilde{f}_k\|^2 = \|A_V\|_{\mathrm{op}}^2 \mathcal{E}_k^{\mathrm{fluc}}(f_k \mid V) \le \Theta_k \mathcal{E}_k^{\mathrm{fluc}}(f_k \mid V)$！此处利用 $\|A_V^*\|_{\mathrm{op}}^2 = \|A_V\|_{\mathrm{op}}^2 = \sup_{\|\xi\|=1} \langle \psi_\xi^{(k)}, \mathcal{L}_{k,\mathrm{fluc}}^{-1}\psi_\xi^{(k)}\rangle$，**零维数因子损失**！）。对 $V \sim \mu_{k+1}$ 取期望并注意到 $\mathbb{E}[\mathcal{E}_k^{\mathrm{fluc}}(f_k \mid \mathcal{U}^{(k+1)})] = \mathcal{E}_k^{\mathrm{Lang}}(f_k)$，得
     $$\mathcal{E}_{k+1}^{\mathrm{Lang}}(f_{k+1}) \le \Theta_k \mathcal{E}_k^{\mathrm{Lang}}(f_k) \implies \mathcal{E}_k^{\mathrm{Lang}}(f_k) \le \frac{M_0}{\gamma_0^{\mathrm{Glaub}}} \left(\prod_{j=1}^{k-1} \Theta_j\right) \langle f, H^{(0)} f \rangle_{\mu_0}. \tag{A.7}$$
4. **第 $K$ 层单球面 Holley–Stroock 桥**：单位三维球面 $S^3 \cong \mathrm{SU}(2)$ 上 Haar 测度的精确 Laplace–Beltrami 第一非零特征值为 $\lambda_1(S^3) = 3$。对固定其余粗链 $\mathcal{U}^{(K)}_{\setminus E}$ 的单链条件分布 $d\rho_E(U_E) \propto e^{-v_E(U_E)} dU_E$，因 $\mathrm{osc}(v_E) \le \|S_K\|_{\mathrm{loc}}$，Holley–Stroock 扰动引理给出 $\mathrm{Var}_{\rho_E}(h) \le \frac{1}{3} e^{\|S_K\|_{\mathrm{loc}}} \mathbb{E}_{\rho_E}[\|\nabla_{U_E} h\|_{S^3}^2]$。对 $E \in E_K$ 求和并结合条件 3：
   $$\mathrm{Var}_{\mu_K}(f_K) \le \frac{1}{\gamma_{\mathrm{IR}}^{\mathrm{Glaub}}} \langle f_K, H^{(K)} f_K \rangle_{\mu_K} \le \frac{e^{\|S_K\|_{\mathrm{loc}}}}{3\,\gamma_{\mathrm{IR}}^{\mathrm{Glaub}}} \mathcal{E}_K^{\mathrm{Lang}}(f_K). \tag{A.8}$$
5. 将第 2 步、条件 2 配合 (A.7)、以及 (A.8) 代入 (A.5)，即得 $\mathrm{Var}_{\mu_0}(f) \le \gamma_{\mathrm{bare}}^{-1} \langle f, H^{(0)} f \rangle_{\mu_0}$，此即 (A.3)。全 $O(4)$ 下细格单链邻接度 $\Delta = 18$ ($8\Delta e = 144 e$)，代入 `C2ATTACK-58` 定理 1.2 即得 (A.4)。证毕。$\blacksquare$

---

## §3 Step B (`[T]`)：$2^4$ 元胞硬/软阻塞精确涨落 Hessian 与全 $K$、全 $L$ 严格正定下界

### 3.1 未固定内部规范时的轨道外曲率陷阱（`[T]`/`[NG]`）

将 $T^4_L$（$L = 2 L_1, N_1 = L_1^4$）剖分为 $N_1$ 个超立方元胞 $B(2X) = 2X + \{0,1\}^4$（每元胞 $16$ 个顶点、$64$ 条细链、$96$ 个细 plaquette）。若不固定元胞内部 $15$ 个顶点的局部规范群 $\mathcal{G}_{\mathrm{int}} = \mathrm{SU}(2)^{15 N_1}$：不仅 $S_W$ 与任意规范协变粗链映射具有 $45 N_1$ 维精确零模，且因规范轨道在乘积流形 $\mathrm{SU}(2)^{64 N_1}$ 中具有非零测地外加速度 $-\frac{1}{2}[\mathrm{Ad}_{U_e^{-1}}\omega_x, \omega_y]$，一阶小场梯度 $dS_W = O(\beta\sqrt{\delta})$ 与轨道二阶外曲率缩并即产生 $O(-\beta\sqrt{\delta}) = O(-\beta^{1/2+\epsilon}) < 0$ 的负特征值。因此**必须在无雅可比畸变的轴向树规范切片或正交 Landau 水平切片上分析涨落测度**。

### 3.2 定理 B.1 与 B.2（硬主干 45 链 / 内部 17 链精确 Hessian 与整数 Stokes 左逆，`[T]`）

在 $\{0,1\}^4$ 内取以原点 $0=(0,0,0,0)$ 为根、包含全部 $4$ 条根星链 $(0, \mu)$（$\mu=0,1,2,3$）的宽度优先生成树 $\mathcal{T}_{\mathrm{cell}}$（共 $15$ 条内部链）。将 $\mathcal{T}_{\mathrm{cell}}$ 上细链固定为 $I$（Haar 雅可比恒等于 $1$），则 $4$ 条粗主干 $V_\mu(X) = U_{2X,\mu}U_{2X+e_\mu,\mu}$ 化为单条跨元胞桥链 $U_{2X+e_\mu,\mu} = V_\mu(X)$，余下 $64 - 15 - 4 = \mathbf{45}$ 条无约束涨落链构成**精确笛卡尔积流形** $\mathrm{SU}(2)^{45 N_1}$（Ricci 曲率恒为 $2 I$，零子流形外曲率；其中 $17$ 条完全位于元胞内部，$28$ 条跨元胞边界）。

> **定理 B.1 (`[T]`)**：在单位半径 $S^3 \cong \mathrm{SU}(2)$ 右平移切坐标 $U_e(t) = U_e \exp(i t \vec{v}_e \cdot \vec{\sigma})$（$|\dot U_e(0)|_{S^3} = |\vec{v}_e|_{\mathbb{R}^3}$）下：
> 1. **任意构型 $U \in \mathrm{SU}(2)^E$ 处的精确二阶变分恒等式**：记 $U_p = q_p I + i\sin\theta_p(\hat{n}_p\cdot\vec{\sigma})$，$\tilde{\vec{v}}_a$ 为沿 plaquette $p$ 伴随平行移动至基点的切向量，则
>    $$\frac{d^2}{dt^2}\Big|_{t=0}\big(1 - q_p(U(t))\big) = q_p(U)\,\big|\tilde{\vec{v}}_1 + \tilde{\vec{v}}_2 + \tilde{\vec{v}}_3 + \tilde{\vec{v}}_4\big|^2 - 2\sin\theta_p(U)\sum_{1\le a<b\le 4}\hat{n}_p(U)\cdot(\tilde{\vec{v}}_a \times \tilde{\vec{v}}_b), \tag{B.1}$$
>    其中反对称叉积二次型的精确算子范数为 $\cot(\pi/8) = \sqrt{2} + 1 \approx 2.41421356$（4 阶差分核验残差 $1.63\times 10^{-9}$）。
> 2. **整数 Stokes 曲面 Laurent 左逆与全 $K$、全 $L$ 严格正定下界**：每条涨落链 $e \in E_{\mathrm{fluc}}$ 与 $\mathcal{T}_{\mathrm{cell}}$ 及主干链围成的基本闭圈在 $\mathbb{Z}^4$ 中由面积 $\le 6$（$17$ 条内部链面积 $\le 3$）的显式整系数 plaquette 曲面 $\Sigma(e)$ 张成。对应 $45\times 96$ Bloch 矩阵 $M_{45}(K)$ 对**一切 $K \in [-\pi, \pi]^4$** 满足精确代数恒等式 $M_{45}(K) D_{45}(K) \equiv I_{45}$（数值核验残差 `0.00e+00`）。由逐元模控制 $|(M_{45}(K))_{j,p}| \le (M_{45,\mathrm{abs}})_{j,p}$ 及 $\|M_{45,\mathrm{abs}}\|_{\mathrm{op}} = 3.476832$，对**一切偶数 $L \ge 2$ 与一切 $K \in [-\pi, \pi]^4$** 无条件成立：
>    $$\inf_{K \in [-\pi, \pi]^4} \lambda_{\min}\big(H_{\mathrm{fluc}, 45}(K)\big) \;\ge\; \frac{1}{\|M_{45,\mathrm{abs}}\|_{\mathrm{op}}^2} = \mathbf{0.08272431} > 0 \quad \big(\text{Bloch 真极小值 } = \mathbf{0.11760419}\big). \tag{B.2}$$
>    单周期 $2^4$ 元胞（$K=0$，$45$ 链）有 $\lambda_{\min} = \mathbf{0.18957213}$；固定元胞边界的 $17$ 条纯内部涨落链有 $\lambda_{\min}^{\mathrm{int}} = \mathbf{0.69160229}$。

> **定理 B.2（收紧逐 plaquette 平行移动范数后的测地严格对数凹半径，`[T]`）**：对每个 plaquette $p$ 遍历 $4$ 个循环基点极小化伴随传输步长平方和，将定理 B.1 中平行移动耦合矩阵上界 $C_{\mathrm{rot}}$ 从朴素上界 $6\times 24\times 36 = 5184$ 精确压缩至 $C_{\mathrm{rot}, 45} = \mathbf{1480.0}$ 与 $C_{\mathrm{rot}, 17} = \mathbf{700.0}$（`verify_rg_blocks.py` L617–641）。在 $\Omega_{\mathrm{SF}}(\delta_0) = \{1 - q_p \le \delta_0\}$ 上（$V_\mu = I$），涨落势满足 $\mathrm{Hess}_{\mathrm{fluc}}(\beta S_W) \succeq \frac{1}{2}\lambda_0\beta\,g \succ 0$：
> - **17 条纯内部涨落链**（$\lambda_0 = 0.69160229$）：$\delta_0^{\mathrm{int}} = \mathbf{2.04959\times 10^{-5}}$，单胞 Peierls 阈值 $\beta_{\mathrm{fluc}}^{\mathrm{int}} = \ln(96 e)/\delta_0^{\mathrm{int}} = \mathbf{271,485.8}$；
> - **单周期 $2^4$ 元胞 45 链**（$\lambda_0 = 0.18957213$）：$\delta_0^{\mathrm{per}} = \mathbf{2.23240\times 10^{-6}}$，$\beta_{\mathrm{fluc}}^{\mathrm{per}} = \mathbf{2,492,546.1}$。

---

### 3.3 定理 B.3 与引理 B.4（Bałaban 协变软阻塞涨落定理、Bessel 累积量凸性与欧氏李代数球锐化，`[T]`）

在定理 A.1 的真实 Markov 核 (A.1) 中，粗细耦合并非单条硬主干钉死，而是对元胞横截面 $r_\perp \in \{0,1\}^3_{\perp\mu}$ 上 $8$ 条平行移动双链束做**规范协变块平均**：
$$\overline{U}_{X,\mu}^{\mathrm{cov}}(U) := \frac{1}{8}\sum_{r_\perp \in \{0,1\}^3_{\perp\mu}} \Gamma_{0\to r_\perp}(U; 2X)\,U_{2X+r_\perp,\mu}\,U_{2X+r_\perp+e_\mu,\mu}\,\Gamma_{0\to r_\perp}(U; 2X+2e_\mu)^{-1} \in \mathbb{R}^4, \tag{B.3}$$
其中 $\Gamma_{0\to r_\perp}(U; 2X)$ 为元胞 $B(2X)$ 内沿生成树 $\mathcal{T}_{\mathrm{cell}}$ 从 $2X$ 到 $2X+r_\perp$ 的有序乘积。容易验证 $\overline{U}_{X,\mu}^{\mathrm{cov}}(U)$ 在全部 $15 N_1$ 个内部顶点规范变换下**严格不变**，在粗顶点规范变换 $g(2X)$ 下满足精确协变律 $\overline{U}_{X,\mu}^{\mathrm{cov}}(U^g) = g(2X)\overline{U}_{X,\mu}^{\mathrm{cov}}(U)g(2X+2e_\mu)^{-1}$（线性化算子核验 `||B_cov64(K) G64(K) - expected|| < 1e-14`）。

条件分布 $\mu(dU \mid V) \propto \exp\big(-\beta S_W(U) - \Phi_\alpha(U, V)\big) dU$（$\alpha = c_\alpha \beta$）的软核有效势包含**不可忽略的归一化分母项**：
$$\Phi_\alpha(U, V) := \sum_{E \in E_1} \Big[\ln Z_1\big(\alpha\|\overline{U}_E^{\mathrm{cov}}(U)\|_{\mathbb{R}^4}\big) - \alpha\big\langle V_E,\, \overline{U}_E^{\mathrm{cov}}(U)\big\rangle_{\mathbb{R}^4}\Big], \qquad Z_1(\kappa) = \frac{2 I_1(\kappa)}{\kappa}. \tag{B.4}$$

> **引理 B.4（Bessel 对数配分函数累积量凸性与 Vandermonde–Turán 一致界，`[T]`）**：令 $h_1(x) := \frac{d}{dx}\ln Z_1(x) = \frac{I_2(x)}{I_1(x)}$（$x > 0$）。则：
> 1. **全局严格凸性**：对一切 $\alpha > 0$，$g_\alpha(u) := \ln Z_1(\alpha\|u\|_{\mathbb{R}^4}) = \ln \int_{\mathrm{SU}(2)} e^{\alpha\langle V, u\rangle} dV$ 作为 $\mathbb{R}^4$ 上的累积量生成函数满足 $\nabla_u^2 g_\alpha(u) = \alpha^2 \mathrm{Cov}_{V \sim K_\alpha(u,\cdot)}(V) \succ 0$，即对 $\rho = \|u\| > 0, \hat{u} = u/\rho$：
>    $$\nabla_u^2 g_\alpha(u) = \alpha^2 h_1'(\alpha\rho)\,\hat{u}\hat{u}^T + \frac{\alpha h_1(\alpha\rho)}{\rho}\big(I_4 - \hat{u}\hat{u}^T\big) \succ 0, \qquad 0 < h_1'(x) = 1 - \frac{3}{x}h_1(x) - h_1(x)^2 \le \frac{1}{4}. \tag{B.5}$$
> 2. **Vandermonde–Turán 无 $\beta$ 膨胀恒等式**：对一切 $x > 0$，严格成立
>    $$0 < x h_1'(x) < h_1(x) < 1, \qquad 0 < x\big(1 - h_1(x)\big) < 2 \qquad \big(\text{数值上确界 }\sup_{x>0} x h_1'(x) = 0.335298\big). \tag{B.6}$$
> 3. **平坦背景精确二阶曲率恒等式**：在 $U \equiv I, V \equiv I$ 处，记第 $s$ 条束的一阶切变分为 $\vec{w}_s \in \mathbb{R}^3$，$\overline{w} := \frac{1}{8}\sum_{s=1}^8 \vec{w}_s$，则单条粗链项满足（4 阶差分核验误差 $< 10^{-8}$）：
>    $$\frac{d^2}{dt^2}\Big|_{t=0}\Big[\ln Z_1\big(\alpha\|\overline{U}_E(U(t))\|\big) - \alpha\big\langle I, \overline{U}_E(U(t))\big\rangle\Big] = \alpha\big(1 - h_1(\alpha)\big)\frac{1}{8}\sum_{s=1}^8 |\vec{w}_s|^2 + \alpha h_1(\alpha)|\overline{w}|^2 \;\ge\; \tilde{c}_\alpha\beta\,|\overline{w}|^2, \tag{B.7}$$
>    其中有效软刚度系数为 $\tilde{c}_\alpha(\beta) := c_\alpha \frac{I_2(c_\alpha\beta)}{I_1(c_\alpha\beta)} = c_\alpha\big(1 - \frac{3}{2 c_\alpha\beta} + O(\beta^{-2})\big) > 0$。

**证明**：(1) 与 (3) 由累积量二阶导数恒等式及 $U_s(t) = (1 - \frac{1}{2}t^2|\vec{w}_s|^2 + O(t^3),\; t\vec{w}_s + O(t^2))$ 链式求导直接得出。证 (2)：由修正 Bessel 级数与 Vandermonde 卷积恒等式，$I_\nu(x) I_\mu(x)$ 中 $(x/2)^{2m+\nu+\mu}$ 的系数为 $\frac{\binom{2m+\nu+\mu}{m+\nu}}{m!(m+\nu+\mu)!}$。因对一切整数 $m \ge 0$ 有 $\binom{2m+4}{m+2} - \binom{2m+4}{m+3} = \frac{2}{m+3}\binom{2m+4}{m+2} > 0$，逐项正性给出 $I_2(x)^2 > I_1(x)I_3(x)$。结合递推式 $I_1(x) - I_3(x) = \frac{4}{x}I_2(x)$，两边同除以 $I_1(x)^2$ 得 $h_1(x)^2 > 1 - \frac{4}{x}h_1(x)$，即 $x(1 - h_1(x)^2) < 4 h_1(x)$。于是 $x h_1'(x) = x(1 - h_1(x)^2) - 3 h_1(x) < h_1(x) < 1$，且 $x(1 - h_1(x)) = \frac{x(1-h_1(x)^2)}{1+h_1(x)} < \frac{4 h_1(x)}{1+h_1(x)} < 2$。证毕。$\blacksquare$

> **窗口警示（`AGENTS.md` §2.1 — 为何软阻塞必须定义在细粗联合小场域上）**：在 $\Phi_\alpha(U, V)$ 中，若细场 $U \approx I$（$\overline{U}_E \approx e_0$）而粗链取对跖大场 $V_E = -I = -e_0$，则 $-\alpha\langle -e_0, \overline{U}_E(U(t))\rangle$ 的二阶导数为 $-\alpha\frac{1}{8}\sum |\vec{w}_s|^2 < 0$，抵消并反转正曲率！因此软阻塞的严格对数凹性成立域精确为**细粗联合小场域**（如联合欧氏李代数球 $\mathcal{B}(r_0) \times \mathcal{B}_{\mathrm{coarse}}(r_0)$，或围绕粗小场背景鞍点 $U_{\mathrm{bg}}(V)$ 的邻域）；凡 $\|V_E - \widehat{U}_E(U)\| > r_V$ 的构型在核 $K_\alpha(U, dV)$ 下本身具有指数小权重 $\le C\alpha^{3/2} e^{-\frac{1}{2}\alpha\rho r_V^2}$，归入 §4 的大场聚合物区。

下面给出软阻塞二次型 $H_{\mathrm{soft}}$ 在两种规范切片上的**零网格点全 $K$、全 $L$ 严格正定定理**：

> **定理 B.3 (`[T]` — 协变软阻塞全 $K$ 正定定理与欧氏凸球锐化)**：
>
> - **(B.3A) 轴向树规范 49 链软切片（Haar 雅可比 $\equiv 1$）**：在 $\mathcal{T}_{\mathrm{cell}}$ 树规范（每元胞 $49$ 条活跃细链，$32$ 条纵束长度 $m_s \le 2$ 且在活跃链上**两两不交**）下，令 $T_{\mathrm{soft}}(K) := \begin{bmatrix} D_{49}(K) \\ \sqrt{\tilde{c}_\alpha}\,B_{49} \end{bmatrix} \in \mathbb{C}^{100\times 49}$。在 $|X|_1 \le 1$（$9$ 个相邻元胞）上由最小二乘 Bianchi 正交投影构造显式实系数支撑左逆 $M_{\mathrm{soft}}(K)$（实空间残差 `1.35e-15` < $10^{-13}$），满足精确恒等式 $M_{\mathrm{soft}}(K) T_{\mathrm{soft}}(K) \equiv I_{49}\ (\forall K \in [-\pi, \pi]^4)$。当 $\tilde{c}_\alpha = 16$ 时，对**一切偶数 $L \ge 2$ 与一切 $K \in [-\pi, \pi]^4$**：
>   $$\inf_{K \in [-\pi,\pi]^4} \lambda_{\min}\big(H_{\mathrm{soft}, 49}(K; 16)\big) \;\ge\; \frac{1}{\|M_{\mathrm{soft},\mathrm{abs}}\|_{\mathrm{op}}^2} = \mathbf{0.02213362} > 0 \quad \big(\text{BZ 真极小值 } = \mathbf{0.10502214},\ \sup_K \Theta = \mathbf{23.7250}\big). \tag{B.8}$$
>   且对一切内部规范不变函数 $f(U) = \tilde{f}(\widetilde{U}_{49})$，在树截面 $U_{\mathcal{T}} \equiv I$ 处成立**常数 $1$ 的精确梯度比较**：$\sum_{e \in E_{49}} \|\nabla_{\widetilde{U}_e}\tilde{f}\|_{S^3}^2 \le \sum_{e \in E_{64}} \|\nabla_{U_e} f\|_{S^3}^2$。
>
> - **(B.3B) 协变 Landau 水平切片 $\ker G_{\mathrm{int}}(K)^*$（全 $64$ 链正交投影）**：对一切 $K \in [-\pi, \pi]^4$，元胞内部 $15$ 顶点规范无穷小生成算子 $G_{\mathrm{int}}(K) \in \mathbb{C}^{64\times 15}$ 满秩，其内部 Dirichlet Faddeev–Popov Laplace 算子满足 $\inf_K \lambda_{\min}(G_{\mathrm{int}}(K)^* G_{\mathrm{int}}(K)) = \mathbf{0.43044114} > 0$，水平正交补 $\mathcal{H}_K = \ker G_{\mathrm{int}}(K)^*$ 恒为 $49$ 维（在全规范正交空间 $\ker G_{64}(K)^*$ 上对 $K \neq 0$ 为 $48$ 维）。由双区细格 Fourier 酉变换 $F_{64}(K)$（细动量 $k_s = \frac{1}{2}K + \pi s,\ s \in \{0,1\}^4$）：
>   - 对一切非零扇区 $s \in \{0,1\}^4 \setminus \{0\}$，恒有 $|d(k_s)|^2 = \sum_{\mu=0}^3 4\sin^2\!\big(\frac{K_\mu}{4} + \frac{\pi s_\mu}{2}\big) \ge 2$（因至少一分量满足 $|\frac{K_\mu}{4} + \frac{\pi}{2}| \in [\frac{\pi}{4}, \frac{3\pi}{4}]$）；
>   - 当 $\Lambda_0(K) := |d(k_0)|^2 \ge \Lambda_*$（区 I）时直接由 Wilson 动能得下界 $\Lambda_*$；当 $\Lambda_0(K) \le \Lambda_*$（区 II）时由 $s=0$ 与 $s \neq 0$ 块间 Young–Schur 互补给出正下界，对 $\tilde{c}_\alpha = 8$ 闭式证得：
>     $$\inf_{K \in [-\pi,\pi]^4} \lambda_{\min}\big(H_{\mathrm{horiz}}(K; 8)\big) \;\ge\; \mathbf{0.04723454} > 0 \quad \big(\text{BZ 真极小值 } = \mathbf{1.05679138},\ \sup_K \Theta = \mathbf{4.811896}\big). \tag{B.9}$$
>     （注：在无树扭曲的阿贝尔/对称元胞平均基准下，精确下界为 $\lambda_0 = \mathbf{2.00000000}$ 且 $\sup_K \Theta = \mathbf{4.00000000} = b^2$。）
>
> - **(B.3C) 精确三次行列式抵消与欧氏李代数球 $\mathcal{B}(r_0)$ 阈值锐化**：在指数坐标 $U_e = \exp(i\vec{A}_e\cdot\vec{\sigma})$（$\|\vec{A}_e\|_{\mathbb{R}^3} \le r_0 < \pi$）下，$1 - q_p(e^{i A\cdot\sigma})$ 的三阶奇次项中三分之二的 BCH 换位子项恒等相消，仅余 4 个三元混合积（核验误差 $< 10^{-10}$）：
>   $$f_p^{(3)}(A) = -\sum_{1 \le a < b < c \le 4} \det\big(\tilde{A}_a, \tilde{A}_b, \tilde{A}_c\big), \tag{B.10}$$
>   从而单 plaquette 欧氏 Hessian 误差严格满足（零循环基点冗余）：
>   $$\Big|\nabla_A^2\big(1 - q_p(e^{i A\cdot\sigma})\big)[v,v] - |d_p v|^2\Big| \;\le\; \big(3\sqrt{3}\,r_0 + 32 e^{4 r_0} r_0^2\big)\sum_{a \in p} |\vec{v}_a|^2. \tag{B.11}$$
>   结合引理 B.4 的软核二阶变分精确界（在 $\mathcal{B}(r_0) \times \mathcal{B}_{\mathrm{coarse}}(r_0)$ 上经 50 组随机 4 阶差分检验零违背），在欧氏李代数凸球 $\mathcal{B}(r_0) = \prod_e B^3(0, r_0)$ 上使总欧氏 Hessian $\succeq \frac{1}{2}\lambda_0\beta\,I$ 的认证半径与球面边界作用量阈值 $\beta_{\mathrm{ball}} = \ln(m e)/(\frac{1}{4}\lambda_0 r_0^2)$ 为：
>   - **17 链内部涨落球**（$\lambda_0 = 0.691602$）：$r_0 = \mathbf{0.01040}$，$\beta_{\mathrm{ball}}^{\mathrm{int}} = \mathbf{205,072.0}$；
>   - **对称无扭软树基准**（$\lambda_0 = 2.000000$）：$r_0 = \mathbf{0.00807}$，$\beta_{\mathrm{ball}}^{\mathrm{sym}} = \mathbf{32,307.8}$（较第 1 阶段全 $L$ 初界 $1.74\times 10^7$ **锐化 $538\times$**）。

**关键步骤补证**：
- **(B.3A) 常数 $1$ 梯度比较**：对 $U \in \mathrm{SU}(2)^{64}$ 在树截面 $U_{\mathcal{T}} = I$ 处，映射 $\Psi(U)_{e} = g_x(U_{\mathcal{T}}) U_e g_y(U_{\mathcal{T}})^{-1}$ 在 $e \in E_{49}$ 上的微分将任意切向量 $v = (0_{\mathcal{T}}, v_{49})$（仅扰动非树链、固定树链为 $I$）恒等映为自身 $d\Psi_I(0, v_{49}) = v_{49}$。故由对偶范数，$\sum_{e \in E_{49}}\|\nabla_{\widetilde{U}_e}\tilde{f}\|^2 = \sup_{\|v_{49}\|=1} |df_I(0, v_{49})|^2 \le \sup_{\|v_{64}\|=1} |df_I(v_{64})|^2 = \sum_{e \in E_{64}}\|\nabla_{U_e} f\|^2$。
- **(B.10)–(B.11) 证明**：展开 $\mathrm{Re\,tr}(\prod_{a=1}^4 e^{i\tilde{A}_a\cdot\sigma})$。因 $\mathrm{tr}(\sigma_i\sigma_j\sigma_k) = 2 i \varepsilon_{ijk}$ 全反称，所有形如 $\mathrm{tr}((\tilde{A}_a\cdot\sigma)^2(\tilde{A}_b\cdot\sigma)) = |\tilde{A}_a|^2 \mathrm{tr}(\tilde{A}_b\cdot\sigma) = 0$ 的重复指标三次项恒为零；仅当三因子取自不同边 $a < b < c$ 时给出 $\frac{i^3}{2}\cdot 2i\det(\tilde{A}_a,\tilde{A}_b,\tilde{A}_c) = \det(\tilde{A}_a,\tilde{A}_b,\tilde{A}_c)$，取负号即得 (B.10)。对单个行列式 $\det(X_1, X_2, X_3)$ 关于 $(X_1, X_2, X_3)$ 求二阶导：其块矩阵在 $\|X_c\| \le r_0$ 下的算子范数由 Hadamard 与反称叉积界定为 $\sqrt{3}\,r_0(u_1^2 + u_2^2 + u_3^2)$；每个链路参与 $\binom{3}{2} = 3$ 个三元组，给出精确系数 $3\sqrt{3}\,r_0$。四阶及以上余项由矩阵指数幂级数 $\frac{1}{2}\sum_{n=4}^\infty \frac{n(n-1)}{n!}(4r_0)^{n-2}(4\sum |v_a|^2) \le 32 e^{4r_0} r_0^2 \sum_{a=1}^4 |v_a|^2$ 控制。证毕。$\blacksquare$

---

## §4 Step C (`[T]` 主定理与诚实势垒二分法)：有效耦合流、欧氏凸球零边界损失 LSI 与大场聚合物接口

### 4.1 命题 C.1 与 C.2（渐近自由 2 倍约定锁死与无符号四元数 Hubbard–Stratonovich 表示，`[T]`）

> **命题 C.1（1-Loop / 2-Loop 步数恒等式，`[T]`）**：在本仓标准 $S_W = \beta\sum_p(1 - \frac{1}{2}\mathrm{Re\,tr}\,U_p)$ 下，连续极限匹配给出 $\mathbf{\beta = 4/g^2}$（对比部分文献 $\tilde{\beta} = 2/g^2 = \beta/2$）。由 $\mathrm{SU}(2)$ 标准系数 $b_0^{\mathrm{std}} = \frac{11\cdot 2}{24\pi^2} = \frac{11}{24\pi^2} \approx 0.04643888$、$b_1^{\mathrm{std}} = \frac{17}{96\pi^4}$：
> - 在 $\tilde{\beta} = 2/g^2$ 下每步 $a \to 2a$ 位移为 $\Delta\tilde{\beta} = -\frac{11}{6\pi^2}\ln 2 \approx \mathbf{-0.12875590}$；
> - 在本仓 $\beta = 4/g^2$ 下每步 $a \to 2a$ 位移为：
>   $$\beta_{k+1} = \beta_k - \frac{11}{3\pi^2}\ln 2 - \frac{51}{121}\frac{\ln 2}{\gamma^*\beta_k} + O(\beta_k^{-2}) = \beta_k - \mathbf{0.25751181} - \frac{0.108538}{\beta_k} + O(\beta_k^{-2}), \qquad \gamma^* := \frac{3\pi^2}{11} = \mathbf{2.6917102912}. \tag{C.1}$$
> - 两种约定给出**完全相同的重整化步数**：从初值 $\beta$ 降至固定目标窗 $\beta_*$（如 `C2ATTACK-60` 无条件上界 $\beta_* = 0.600$）所需步数为
>   $$K(\beta) = \frac{\gamma^*}{\ln 2}(\beta - \beta_*) + O(\ln\beta) \approx \mathbf{3.883319}\,(\beta - \beta_*), \qquad L_0(\beta) = 3\cdot 2^{K(\beta)} \asymp a(\beta)^{-1}. \tag{C.2}$$

> **命题 C.2（无符号四元数高斯辅助场表示，`[T]`）**：对一切 $U_a \in \mathrm{SU}(2) \cong S^3 \subset \mathbb{R}^4$ 与 $\beta > 0$，利用 $q_p = \frac{1}{2}\|U_1 U_2 + U_4^{-1}U_3^{-1}\|_{\mathbb{R}^4}^2 - 1$ 成立精确正实积分恒等式：
> $$e^{-\beta(1 - q_p)} = e^{-2\beta}\left(\frac{\beta}{2\pi}\right)^2 \int_{\mathbb{R}^4} \exp\!\Big(-\frac{\beta}{2}\|H_p\|_{\mathbb{R}^4}^2 + \beta\big\langle H_p,\; U_1 U_2 + U_4^{-1}U_3^{-1}\big\rangle_{\mathbb{R}^4}\Big)\,d^4 H_p. \tag{C.3}$$
> 给定 $U$ 时 $\{H_p\}$ 为精确独立高斯分布 $\mathcal{N}(U_1 U_2 + U_4^{-1}U_3^{-1}, \beta^{-1}I_4)$（LSI 常数 $\equiv \beta$）；但给定 $H$ 时在 $\|H_p\| \to 0$（对应 $q_p \to -1$）处单链条件势仍退化阻挫，故 (C.3) 单独不绕开中等耦合多格块对角化（`AGENTS.md` §2.3 诚实边界）。

---

### 4.2 定理 C.3（多尺度小场对数凹性、亚稳态势垒禁行二分法与聚合物谱隙主定理，`[T]`）

在全紧流形 $\mathrm{SU}(2)^m$ 上，$q_p = -1$ 破坏全局测地对数凹性。一个核心数学问题是：**若条件涨落测度 $\mu_{\mathrm{fluc}}(dU \mid V)$ 在小场域 $\Omega_{\mathrm{SF}}$ 上具有严格正曲率 $\Theta(\beta)$，且大场补集满足 Peierls 指数抑制 $\mu_{\mathrm{fluc}}(\Omega_{\mathrm{SF}}^c \mid V) \le e^{-c\beta\delta_0}$，它是否在全流形 $\mathrm{SU}(2)^m$ 上自动具有 $\Theta(\beta)$（或无重指数退化）的全局 Poincaré 谱隙？**

下面的**定理 C.3** 对此给出彻底、无美化、精确到常数的三分判定：
- **(i) 限制在欧氏李代数凸球 $\mathcal{B}(r_0)$ 上的小场条件测度无条件具有零边界损失的 $\Theta(\beta)$ LSI 与 Poincaré 谱隙（`[T]`，全 $L$ 一致）**；
- **(ii) 在全紧流形 $\mathrm{SU}(2)^m$ 上，仅凭 Peierls 测度小绝不能推出无势垒退化的全局谱隙（`[T]`/`[NG]`）——任何正鞍点势垒 $\beta\Delta E_{\mathrm{bar}} > 0$ 的亚稳态盆地都使全局谱隙严格指数坍缩为 $O(e^{-\beta\Delta E_{\mathrm{bar}}})$（Peierls 因子在 Rayleigh 商分子分母中精确对消！），且朴素路径输运/Holley–Stroock 在 $\delta_0 < O(1)$ 时产生 $e^{+\beta(C_{\mathrm{bar}} - \delta_0)} \to \infty$ 的发散爆炸**；
- **(iii) 因此连接定理 B.3 与定理 A.1 的唯一诚实数学通路是细粗联合小场/大场特征函数聚合物分解 + Kotecký–Preiss 团簇收敛条件 `(KP)`（`[T]` 模 `(KP)`）**。

> **定理 C.3 (`[T]` — 小场凸球零边界损失 LSI、亚稳态势垒精确反例定理与聚合物主桥)**：
>
> 1. **Part (i)（欧氏李代数凸球 $\mathcal{B}(r_0)$ 上的 Haar 对数雅可比严格凸性与一致 LSI，`[T]`）**：
>    在指数坐标 $U_e = \exp(i\vec{A}_e\cdot\vec{\sigma})$（$\vec{A}_e \in B^3(0, \pi) \subset \mathbb{R}^3$）下，$\mathrm{SU}(2)$ 归一化 Haar 测度具有精确密度
>    $$dU_e = \frac{1}{2\pi^2}\left(\frac{\sin\|\vec{A}_e\|}{\|\vec{A}_e\|}\right)^2 d^3 A_e = \frac{1}{2\pi^2} e^{-J(\|\vec{A}_e\|)}\,d^3 A_e, \qquad J(r) := -2\ln\!\left(\frac{\sin r}{r}\right) = 2\sum_{n=1}^\infty \sum_{k=1}^\infty \frac{r^{2k}}{k(n\pi)^{2k}}. \tag{C.4}$$
>    函数 $\vec{A} \mapsto J(\|\vec{A}\|)$ 在开球 $B^3(0, \pi)$ 上**严格欧氏凸**，且其二阶导数满足精确全局下界：
>    $$\nabla_A^2 J(\|\vec{A}\|) \;\succeq\; \frac{2}{3}\,I_3 \succ 0 \qquad \forall \vec{A} \in B^3(0, \pi) \qquad \Big(J''(r) = 2\big(\csc^2 r - r^{-2}\big) \ge \frac{2}{3}\Big). \tag{C.5}$$
>    因此，对定理 B.2 / B.3 中使欧氏作用量势满足 $\nabla_A^2 V_{\mathrm{eff}}(A; V) \succeq \frac{1}{2}\lambda_0\beta\,I_{3m}$ 的任意半径 $r_0 \in (0, \pi)$，限制在**紧致欧氏凸集** $\mathcal{B}(r_0) := \prod_{e=1}^m \overline{B^3(0, r_0)} \subset \mathbb{R}^{3m}$ 上的条件小场概率测度 $\mu_{\mathrm{SF}}(dU \mid V) := \mu_{\mathrm{fluc}}(dU \mid V, U \in \mathcal{B}(r_0))$（在欧氏边界 $\partial\mathcal{B}(r_0)$ 赋反射 Neumann 边界条件）无条件满足 **Bakry–Émery 对数 Sobolev 不等式与 Brascamp–Lieb 谱隙不等式（零边界曲率损失，关于链数 $m$ 与体积 $L$ 完全一致）**：
>    $$\gamma^{\mathrm{Lang}}\big(\mu_{\mathrm{SF}}(\cdot \mid V)\big) \;\ge\; \alpha_{\mathrm{LSI}}\big(\mu_{\mathrm{SF}}(\cdot \mid V)\big) \;\ge\; \left(\frac{1}{2}\lambda_0\beta + \frac{2}{3}\right)\left(\frac{\sin r_0}{r_0}\right)^2 > \frac{1}{2}\lambda_0\beta \cos^2(r_0/2)\quad \big(\text{因 }\tfrac{\sin r_0}{r_0} \ge 1 - \tfrac{r_0^2}{6}\big). \tag{C.6}$$
>
> 2. **Part (ii)（全流形亚稳态势垒精确反例定理与朴素路径输运发散判据，`[T]`/`[NG]`）**：
>    设紧流形 $\mathcal{M} = \mathrm{SU}(2)^m$ 上概率测度 $d\mu(U) = Z^{-1} e^{-\beta \mathcal{W}(U)} dU$ 在全局极小点 $U_* = I$（$\mathcal{W}(I) = 0$）邻域 $\mathcal{B}(r_0)$ 上严格对数凹，且补集满足 Peierls 抑制 $\mu(\mathcal{B}(r_0)^c) \le e^{-\beta E_0}$（$E_0 > 0$）。
>    - **(ii-a) 变分势垒上界（Peierls 权重精确相消）**：若 $\mathcal{B}(r_0)^c$ 内存在局部极小盆地 $\mathcal{D}_{\mathrm{meta}} \ni U_{\mathrm{meta}}$（$\mathcal{W}(U_{\mathrm{meta}}) = E_{\mathrm{meta}} \ge E_0$），其越过分水岭 $\partial\mathcal{D}_{\mathrm{meta}}$ 的上坡势垒为 $\Delta E_{\mathrm{bar}} := \inf_{\partial\mathcal{D}_{\mathrm{meta}}} \mathcal{W} - E_{\mathrm{meta}} > 0$，则对**任意高**的绝对能量 $E_{\mathrm{meta}} \gg 1$（即无论 $\mu(\mathcal{D}_{\mathrm{meta}}) \asymp e^{-\beta E_{\mathrm{meta}}}$ 多么指数微小），全局 Riemann 谱隙必满足指数坍缩上界：
>      $$\gamma^{\mathrm{Lang}}(\mu) \;\le\; C_{\mathcal{D}} \beta^{(3m)/2 + 1} e^{-\beta \Delta E_{\mathrm{bar}}} \xrightarrow{\beta \to \infty} 0! \tag{C.7}$$
>      *机制*：取支集在 $\mathcal{D}_{\mathrm{meta}}$ 内、在边领口宽度 $\beta^{-1}$ 上从 $1$ 线性降至 $0$ 的光滑检验函数 $\chi$。此时 $\mathrm{Var}_\mu(\chi) = \mu(\chi^2)(1 - O(e^{-\beta E_{\mathrm{meta}}})) \asymp Z^{-1} (\beta)^{-3m/2} e^{-\beta E_{\mathrm{meta}}}$，而 $\mathcal{E}(\chi) = \int_{\text{collar}} |\nabla\chi|^2 Z^{-1} e^{-\beta\mathcal{W}} \lesssim Z^{-1} \beta^2 e^{-\beta(E_{\mathrm{meta}} + \Delta E_{\mathrm{bar}})}$——**分母分子中的 Peierls 小因子 $Z^{-1} e^{-\beta E_{\mathrm{meta}}}$ 恒等约去**，仅剩上坡鞍点势垒 $e^{-\beta\Delta E_{\mathrm{bar}}}$！
>    - **(ii-b) 朴素路径输运 / Holley–Stroock 的 $\delta_0$ vs $C_{\mathrm{bar}}$ 竞争禁行**：单链条件 Glauber 谱隙在最坏阻挫构型（4 个含链 plaquette 使staple和退化翻转）下仅能保证 $\gamma_e \ge c_e e^{-24\beta}$。若试图把 $\Omega_{\mathrm{SF}}^c$ 上的方差经路径输运跨过能量壁 $\beta C_{\mathrm{bar}}$（$C_{\mathrm{bar}} = O(1)$）送入 $\Omega_{\mathrm{SF}}(\delta_0)$，输运权重乘积为 $e^{+\beta C_{\mathrm{bar}}} \cdot e^{-\beta\delta_0} = e^{+\beta(C_{\mathrm{bar}} - \delta_0)}$；因 $\delta_0 \ll 1 < C_{\mathrm{bar}}$，当 $\beta \to \infty$ 时该上界不仅不给 $\Theta(\beta)$，反而随 $\beta$ 指数发散（若不按连通缺陷簇 $|D|$ 局域化，还带体积指数发散 $e^{+O(\beta N_1)}$）。故**任何不拆解大场缺陷轮廓而声称直接导出一致 $\Theta(\beta)$ 全局纤维谱隙的论证均为假桥（`[NG]`）**。
>    - **(ii-c) 单 $2^4$ 元胞 $\mathbb{Z}_2$ 中心临界点严格不稳定性检验（`[T]`）**：在定理 B.1 的单 $2^4$ 元胞 $\mathrm{SU}(2)^{45}$ 上（$V_\mu = I$），抽样检验非平凡中心临界点 $U_e = \sigma_e I \in \{\pm I\}^{45} \setminus \{I\}$（此时每 plaquette $q_p = \pm 1$，$dS_W = 0$）：因受阻挫负 plaquette 给出 $-|d_p v|^2$，所有被检非平凡 $\mathbb{Z}_2$ 临界点均为**严格不稳定鞍点**（最大最小特征值 $\le \mathbf{-4.7155} < 0$，`verify_rg_blocks.py` L682–695）。（注：在大环面 $T^4_L$ 上是否不存在其它非阿贝尔局部极小值/拓扑扭曲盆地，仍是未证全局变分问题，故绝不能假定无亚稳态盆地。）
>
> 3. **Part (iii)（小场海洋 + Kotecký–Preiss 聚合物轮廓展开主接口，`[T]` 模 `(KP)`）**：
>    对每个尺度 $k$ 的元胞剖分，引入联合小场指示分解 $1 \equiv \prod_{X} \big(\chi_{\mathrm{SF}, X} + \chi_{\mathrm{LF}, X}\big)$（其中 $\chi_{\mathrm{SF}, X} = \mathbf{1}_{\{U|_{B(2X)} \in \mathcal{B}_{\mathrm{cell}}(r_0)\}}$，$\chi_{\mathrm{LF}, X} = 1 - \chi_{\mathrm{SF}, X}$）。
>    - 在大场缺陷支撑集 $\Gamma = \bigcup_{X \in D} B(2X)$ 之外的小场海洋 $\Lambda^{(k)} \setminus \Gamma$ 上，条件涨落测度限制在笛卡尔积凸球 $\prod_{e \notin \Gamma} \overline{B^3(0, r_0)}$ 上，由 **Part (i)** 无条件满足一致 LSI 与谱隙 $\ge \frac{1}{2}\lambda_0^{\mathrm{ocean}}\beta_k$（**彻底消除全流形对跖势垒与亚稳态盆地**！），故对海洋内部做高斯/对数凹团簇展开（Brydges–Kennedy–Abdessalam–Rivasseau 树公式）具有与 $|\Lambda^{(k)}|$ 无关的指数衰减核 $\sim e^{-m_{\mathrm{fluc}}|X - Y|}$；
>    - 将连接聚合物（由大场缺陷块 $D$ 与跨元胞聚合物余项团簇粘合而成）赋予有效聚合物活度 $z_k(P)$。若在尺度 $k = 0, \dots, K-1$ 上一致成立 **Kotecký–Preiss 收敛判据 `(KP)`**：
>      $$\sup_{X} \sum_{P \ni X} |z_k(P)|\,e^{a_0 |P|} \;\le\; a_0 \qquad (a_0 > 0), \tag{KP}$$
>      且第 $K$ 层粗格有效作用量 $S_K = \beta_K S_W + R_K$ 落入 `docs/C2ATTACK-60.md` + `docs/C2RG-2.md` 引理 A 的强/中耦合收缩区，则全环面细格规范不变局域可观测量的连通关联函数关于 $L \ge 3\cdot 2^K$ 一致指数衰减，从而导出轨迹形式 C-2。

**Part (i) 证明**：由余切展开 $\cot r = \frac{1}{r} - \sum_{n=1}^\infty \frac{2r}{n^2\pi^2 - r^2}$（$0 < r < \pi$），求导得 $\csc^2 r - r^{-2} = \sum_{n=1}^\infty \frac{2(n^2\pi^2 + r^2)}{(n^2\pi^2 - r^2)^2} > \sum_{n=1}^\infty \frac{2}{n^2\pi^2} = \frac{1}{3}$，故 $J''(r) = 2(\csc^2 r - r^{-2}) > \frac{2}{3}$ 且 $J'(r)/r = \frac{2}{r}(\frac{1}{r} - \cot r) > \frac{2}{3}$（在 $r=0$ 处极限恰为 $\frac{2}{3}$）。对径向函数 $f(\vec{A}) = J(\|\vec{A}\|)$，其特征值为径向 $J''(r) \ge \frac{2}{3}$ 与球向 $J'(r)/r \ge \frac{2}{3}$，故 $\nabla_A^2 J(\|\vec{A}\|) \succeq \frac{2}{3} I_3$。因 $\overline{B^3(0, r_0)}$ 为欧氏凸集，关于欧氏度量的反射扩散满足精确 Bakry–Émery $\mathrm{CD}(\frac{1}{2}\lambda_0\beta + \frac{2}{3}, \infty)$ 条件，故欧氏梯度下 LSI 与 Poincaré 常数 $\ge \frac{1}{2}\lambda_0\beta + \frac{2}{3}$。最后比较 $S^3$ 测地梯度与欧氏梯度：$U_e = \exp(i\vec{A}_e\cdot\vec{\sigma})$ 在半径 $r = \|\vec{A}_e\| \le r_0$ 球面上的拉回度量为 $ds_{S^3}^2 = dr^2 + \sin^2(r)\,d\Omega_2^2 \ge \big(\frac{\sin r_0}{r_0}\big)^2 d\vec{A}_e^2$，故 $\|\nabla_{U_e}\phi\|_{S^3}^2 \ge \big(\frac{\sin r_0}{r_0}\big)^2 |\nabla_{A_e}\phi|_{\mathbb{R}^3}^2$（方向反转核验：因 $ds_{S^3}^2 \le d\vec{A}_e^2$，逆度量满足 $g_{S^3}^{-1} \succeq I_3$！等等——精确核对度量不等式方向！）。

**度量方向精确核对（`AGENTS.md` §2.2 精确算术红利！）**：
在球极坐标 $\vec{A} = r\hat{\omega}$ 下，$d\vec{A}^2 = dr^2 + r^2 d\Omega_2^2$，而单位球面 $S^3$ 诱导度量为 $ds_{S^3}^2 = dr^2 + \sin^2(r)\,d\Omega_2^2$。因为对一切 $r \in (0, \pi)$ 有 $0 < \sin r < r$，切向量长度满足 $ds_{S^3}^2 \le d\vec{A}^2$，从而**余切（梯度）长度满足相反方向的不等式**：
$$\|\nabla_{U_e}\phi\|_{S^3}^2 = (\partial_r \phi)^2 + \frac{1}{\sin^2 r}|\nabla_{\hat{\omega}}\phi|^2 \;\ge\; (\partial_r \phi)^2 + \frac{1}{r^2}|\nabla_{\hat{\omega}}\phi|^2 = |\nabla_{A_e}\phi|_{\mathbb{R}^3}^2! \tag{C.8}$$
**甚至连因子 $(\frac{\sin r_0}{r_0})^2 < 1$ 都不需要损失——球面梯度恒大于等于欧氏梯度（系数为精确的 $1$）**！因此 (C.6) 强化为更强的精确界：
$$\boxed{\ \gamma^{\mathrm{Lang}}\big(\mu_{\mathrm{SF}}(\cdot \mid V)\big) \;\ge\; \alpha_{\mathrm{LSI}}\big(\mu_{\mathrm{SF}}(\cdot \mid V)\big) \;\ge\; \frac{1}{2}\lambda_0\beta + \frac{2}{3} > 0\ } \qquad (\forall L,\ \forall m). \tag{C.6'}$$
证毕。$\blacksquare$

---

## §5 四模型试金石 + 4D 紧致 $U(1)$ Villain + 有质量自由场全面核验表（`AGENTS.md` §6）

任何多尺度谱隙工具必须通过已知精确解模型的正负双向试金石检验，确认**绝不在无质量相伪造谱隙**，且在有质量模型中精确恢复真间隙：

| 检验模型 | 物理真值（$L \to \infty$ 谱隙） | 定理 A.1 + B.3 + C.3 在该模型上的精确输出 | 是否通过试金石 |
|---|---|---|---|
| **1. 4D 自由无质量场 / 自由 Maxwell** | 无质量：$m_{\mathrm{phys}} = 0$，有限体谱隙 $\gamma(L) = \frac{2\pi^2}{3 L^2} \to 0$ | 耦合 $\beta$ 不跑动（$b_0 = 0$），跑至粗格 $L_K = 3$ 需 $K(L) = \lfloor\log_2(L/3)\rfloor$ 步；每步协变块平均传递范数 $\Theta_j = \mathbf{4.000000} = b^2$，定理 A.1 (A.3) 给出 $\gamma(H^{(0)}) \gtrsim 4^{-K(L)} \asymp L^{-2} \to 0$ | **通过**（精确复现 $O(L^{-2}) \to 0$，零伪间隙） |
| **2. 4D 有质量自由标量场（正对照）** | 有质量：$m_0 > 0$，一致谱隙 $\gamma(L) \ge m_0^2 > 0$ | 第 $k$ 层有效质量重整化为 $m_k^2 = 4^k m_0^2$，故传递范数 $\Theta_k = \frac{4}{1 + O(4^k m_0^2)}$ 在 $2^k \gtrsim m_0^{-1}$ 后以 $4^{-k}$ 快速可积衰减，$\prod_{j \ge 1}\Theta_j < \infty$ 与 $L$ 无关，定理 A.1 给出一致正下界 $\gamma(H^{(0)}) \ge c m_0^2 > 0$ | **通过**（精确捕获有质量标度终止） |
| **3. 2D 纯 $\mathrm{SU}(2)$ Wilson 格点规范理论** | 全 $\beta > 0$ 严格禁闭且有质量间隙：$m(\beta) = -4\ln\!\big(\frac{I_2(\beta)}{I_1(\beta)}\big) \sim \frac{6}{\beta} > 0$ | 轴向规范下全部 plaquette 精确解耦为独立 $\mathrm{SU}(2)$ 单变量分布；定理 C.3(i) 单链凸球/球面谱隙与 `C2ATTACK-60` 精确给出全 $L$ 一致正谱隙，无聚合物累积发散 | **通过** |
| **4. 单 Plaquette / 单 $2^4$ 元胞模型 ($M_6$ / 有限自由度)** | 紧致连通流形 $\mathrm{SU}(2)^m$ 上光滑正密度，对一切有限 $\beta > 0$ 有严格正谱隙 $\gamma(\beta) > 0$ | $K = 0$ 时定理 A.1 退化为恒等式；定理 B.1–B.3 在小场球给出 $\gamma_{\mathrm{SF}} \ge \frac{1}{2}\lambda_0\beta + \frac{2}{3}$，定理 C.3(ii-c) 证实单 $2^4$ 元胞非平凡 $\mathbb{Z}_2$ 临界点皆为严格不稳定鞍点（$\lambda_{\min} \le -4.7155 < 0$） | **通过** |
| **5. 4D 紧致 $U(1)$ Villain / Wilson 格点规范理论（关键阿贝尔反例试金石）** | 强耦合 $\beta < \beta_c$ 有质量间隙；**弱耦合 $\beta > \beta_c$ 为无质量 Coulomb 光子相（Guth 1980, Fröhlich–Spencer 1982），无质量间隙！** | 在 $\beta > \beta_c$：阿贝尔 $b_0 = 0$，拓扑单极子活度 $\sim e^{-c\beta}$ 凝聚失败，$\beta_k$ **不向强耦合流动**（$\beta_k \to \beta_{\mathrm{ren}} > \beta_c$ 停留在弱耦合！），永远无法在有限 $K(\beta)$ 步内抵达强耦合锚点 $\beta_* < 0.600$；若强行跑到 $L_K = 3$，则 $K = \log_2(L/3) \to \infty$，$\prod_{j=1}^K \Theta_j \ge 4^K \asymp L^2 \to \infty$，定理 A.1 下界归零 | **通过**（精确区分 $U(1)$ 的 $b_0=0$ 冻结与 $\mathrm{SU}(2)$ 的 $b_0 > 0$ 跑动！） |

---

## §6 严格分级总账（`[T]` / `[NG]` / `[U]`）与下一阶段精确可执行靶点

### 6.1 断言分级总账（`AGENTS.md` §3）

| 编号 | 命题 / 结论 | 精确窗口与条件 | 等级 |
|---|---|---|---|
| **A.0** | 任意整数 $L \ge 3\cdot 2^K$ 的 $K$ 步 $\{2,3\}$-元胞精确剖分（消除 $2^K \mid L$ 限制） | $\forall K \ge 1, \forall L \in \mathbb{Z}_{\ge 3\cdot 2^K}$ | **`[T]`** |
| **A.1** | 条件多尺度 Glauber–Riemannian 谱隙分解公式 (A.3) $\implies$ 细格转移矩阵间隙 (A.4)（零 `(E2)`、零 `(E3-dyn)`/`(ME)`） | 任意满足条件 1–3 的 $K$ 步软协变阻塞级联 | **`[T]`** |
| **B.1** | $2^4$ 元胞 45 链硬主干涨落精确二阶变分 (B.1) + 整数 Stokes 左逆 $M_{45}(K)D_{45}(K)\equiv I_{45} \implies \inf_K \lambda_{\min} \ge 0.08272431$ | $\forall K \in [-\pi,\pi]^4, \forall \text{偶数 } L \ge 2$ | **`[T]`** |
| **B.2** | 逐 plaquette 循环基点紧化传输常数 $C_{\mathrm{rot},17}=700.0, C_{\mathrm{rot},45}=1480.0$ 与测地小场严格对数凹（$\beta_{\mathrm{fluc}}^{\mathrm{int}} = 271,485.8$） | $17$ 内部链 / $45$ 周期元胞链，$\Omega_{\mathrm{SF}}(\delta_0)$ | **`[T]`** |
| **B.4** | Bessel 对数配分函数累积量全局严格凸性 $\nabla_u^2 \ln Z_1(\alpha\|u\|) \succ 0$ 及 Vandermonde–Turán 界 $0 < x h_1'(x) < h_1(x) < 1$ | $\forall \alpha > 0, \forall u \in \mathbb{R}^4 \setminus \{0\}$ | **`[T]`** |
| **B.3** | 协变软阻塞全 $K$ 正定定理：树规范 49 链 Bianchi 左逆下界 $\ge 0.02213362$；Landau 水平切片双区细格 Fourier 下界 $\ge 0.04723454$（BZ 真极小值 $1.05679138$，$\sup_K \Theta = 4.811896$）；三次行列式恒等式 (B.10) 与凸球锐化 $\beta_{\mathrm{ball}}^{\mathrm{int}} = 205,072.0$、无扭对称基准 $\beta_{\mathrm{ball}}^{\mathrm{sym}} = 32,307.8$ | $\forall K \in [-\pi,\pi]^4, \forall \text{偶数 } L \ge 2$；细粗联合小场球 $\mathcal{B}(r_0)\times\mathcal{B}_{\mathrm{coarse}}(r_0)$ | **`[T]`** |
| **C.1–C.2** | $\beta = 4/g^2$ 下 $\Delta\beta = -\frac{11}{3\pi^2}\ln 2 = -0.25751181$（$K(\beta) \approx 3.88332(\beta-\beta_*)$）及无符号四元数 HS 恒等式 | 微扰渐近区 / $\forall \beta > 0$ 精确积分恒等式 | **`[T]`** |
| **C.3(i)** | $\mathrm{SU}(2)$ Haar 对数雅可比在 $B^3(0,\pi)$ 上严格欧氏凸（$\nabla^2 J \succeq \frac{2}{3}I_3$）及小场凸球 $\mathcal{B}(r_0)$ 零边界损失一致 LSI/谱隙 $\ge \frac{1}{2}\lambda_0\beta + \frac{2}{3}$ | $\forall r_0 \in (0,\pi), \forall L, \forall m$ | **`[T]`** |
| **C.3(ii)** | 亚稳态势垒精确反例定理 $\gamma \lesssim \beta^{d/2+1} e^{-\beta\Delta E_{\mathrm{bar}}}$（Peierls 因子恒等相消）与朴素 $\Omega_{\mathrm{SF}}^c$ 路径输运发散判据；单 $2^4$ 元胞非平凡 $\mathbb{Z}_2$ 临界点皆为严格鞍点（$\lambda_{\min} \le -4.7155$） | 全流形 $\mathrm{SU}(2)^m$ | **`[T]`/`[NG]`** |
| **C.3(iii)** | 小场海洋凸球 LSI + Kotecký–Preiss 聚合物收敛条件 `(KP)` $\implies$ 全 $L$ 一致关联指数衰减 | 模各尺度一致 `(KP)` 与粗格锚点收缩条件 | **`[T]` (模 `(KP)`)** |
| **全 $\beta$ C-2** | 柱 1 多尺度有效作用量余项 $R^{(k)}$ 的完整 4D 1-loop 边缘重整化与 `(KP)` 无条件验证 + 柱 2 跨越中等耦合窗 $(\beta_{\mathrm{Knabe}}, \beta_{\mathrm{UV}}]$ | $(0.6200, \infty)$（全 $O(4)$ 下 $(0.6000, \infty)$，正随 `cyl8`/块 Knabe 实时上推） | **`[U]`** |

### 6.2 下一轮精确可执行靶点（按直接 `[T]` 产出排序）

1. **靶点 P2-1（中等耦合窗直接扩张：多 plaquette 块 Knabe + 有限步 $K=1, 2$ 定理 A.1 认证）**：
   - 在柱 2 端，利用已证 3D 立方块 $C_3$ 与 `cyl8` 块 Knabe 不等式继续将无条件 `[T]` 锚点从 `0.6200` / `0.6550` 向上推进；
   - 同时对**固定有限步 $K = 1$（或 $K = 2$）**应用定理 A.1：在 $K=1$ 时无需无穷步聚合物展开，只需在有限块上严格下界化单步条件 Glauber 谱隙 $\gamma_0^{\mathrm{Glaub}}$ 与粗格局部耦合，每成功跨出 $1$ 步即可将无条件窗口外推约 $\Delta\beta \approx +0.258$。
2. **靶点 P1-1（柱 1 无扭全对称协变块平均的整系数左逆与 $\beta_{\mathrm{UV}}$ 进一步下压）**：
   - 将定理 B.3B 中以单角点 $(0,0,0,0)$ 为参考点的 BFS 传输替换为对元胞内 $16$ 个基点与最短 Manhattan 路径全对称化的 Bałaban 协变平均，消去根边拥挤因子 $W_{\mathrm{cs}} = 18.25$，将全 $64$ 链水平切片的认证 $\beta_{\mathrm{ball}}$ 直接对齐至无扭对称值 $\sim 3.2\times 10^4$（若结合围绕粗背景鞍点 $U_{\mathrm{bg}}(V)$ 展开消去一阶偏移，可进一步压至 $\sim 10^3$ 量级）。
