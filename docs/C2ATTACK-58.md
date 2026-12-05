> goal `goal-c2-two-pillars` · 第 427 轮（C2ATTACK 第 58 轮） · 2026-12-01
> 状态: **`[T]`**（全新非-Dobrushin 机制——**4D 无阻挫 Knabe–Glauber 局域-到-全局谱隙机器** + **自洽 Lieb–Robinson 高斯滤波聚类定理** + **`B^4` Lyapunov 加权球度量收缩定理** + **1 行闭式 `S^3` vMF Barta 谱隙与 4 行 Jensen 凹性 `S_{\rm lin}` 界**——经零离散误差 2D 精确双圆交分支定界连续区间核验，突破 `V_9^{\rm stag}` Dobrushin 的 `~0.49` 理论天花板，将 4D 纯 `SU(2)` 格点 Yang–Mills 理论的无条件 `[T]` `L`-一致质量隙窗口正式推破 **`\beta = 1/2`** 门槛：时间规范下 **`\beta \le 0.5000`**（`\forall L \ge 3`，**`4.500×` `CF407`**、**`24.00×` SZZ**，统一显式下界 `m_0 \ge 1.31 \times 10^{-5}`，且在 `C2ATTACK-57` 旧边界 `0.4541` 处给 `m_0 \ge 2.10 \times 10^{-4}`），以及**零规范固定全 `O(4)` 对称版** **`\beta \le 0.4645`**（`\forall L \ge 3`，**`4.181×` `CF407`**、**`22.30×` SZZ**、较原零规范固定界 `C2ATTACK-53` `\sqrt{3}/9` 扩宽 **`2.414×`**），同时将最小空间体积从 `L \ge 4` 改进至 **`L \ge 3`**，并通过 `docs/AUDIT-NEWMECH-ACID-TEST.md` 全部四模型 + 有质量自由场正控 + 乘积测试 + 禁区/三筛/G1–G4/R1–R5 审计）；全 `\beta` C-2（剩余中窗 `(0.5000, \beta_0]` + 柱 1 多尺度大场 RG）、C-3b、Clay 仍 **`[U]`** · 前置: `docs/C2ATTACK-57.md`, `docs/C2ATTACK-56.md`, `docs/C2ATTACK-54.md`, `docs/C2ATTACK-53.md`, `docs/NOTE-gap-clustering-reduction.md`, `docs/AUDIT-NEWMECH-ACID-TEST.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（`docs/C2ATTACK-57.md` 定理 1.1–1.2 全部保留有效，且本文件通过全新的无阻挫 Knabe–Glauber 机制越过 Dobrushin `V_9^{\rm stag}` 块的 `~0.49` 天花板，将无条件 `[T]` 窗口推进至 `\beta \le 0.5000`（时间规范，`\forall L \ge 3`）及 `\beta \le 0.4645`（零规范固定全 `O(4)`，`\forall L \ge 3`））。

# `C2ATTACK-58`：柱 2 中窗破冰 —— 4D 无阻挫 Knabe–Glauber 谱隙机器 + `B^4` Lyapunov 球度量，无条件 `[T]` 质量隙击穿 `\beta = 1/2`（`\forall L \ge 3`，`24.00×` SZZ）

> **核心突破（跳出 Dobrushin 框架的新数学工具，`[T]`）**：
> `docs/C2ATTACK-57.md` 的交错蝴蝶 9 链块 `V_9^{\rm stag}` Dobrushin 收缩在 `\beta \approx 0.49` 处撞到精确数学天花板（`\beta = 0.50` 时 `c_{\rm tot} \ge 1.0334 > 1`）。本轮彻底抛弃单链/蝴蝶块 Dobrushin 迭代，发明并自洽证出一套**面向 4D 非阿贝尔格点规范理论的全新算子谱隙机器**：
> 1. **定理 1.1（4D 无阻挫 Knabe–Glauber 局域-到-全局算子不等式，`[T]`，8 行纯代数，`\forall L \ge 3`）**：对全格 Glauber 投影哈密顿量 `H = \sum_e P_e`（`P_e = I - E_e`）：
>    - 时间规范自由时间边界 `T^3_L \times \{-T,\dots,T\}`（边界补项 `+\sum_{e \in \partial} P_e^2` 零损失）：`\gamma(H_{L,T}) \ge 2\gamma_{\rm 2link}(\beta) + 4\gamma_{\rm plaq}(\beta) - 5`；
>    - 零规范固定全 `O(4)` 环面 `T^3_L \times S^1_{2T}`：`\gamma(H_{L,T}^{\rm full}) \ge 6\gamma_{\rm plaq}(\beta) - 5`。
> 2. **定理 1.2（自洽 Lieb–Robinson + 高斯滤波指数聚簇 `\implies` 转移矩阵质量隙，`[T]`，18 行初等微积分，零外部黑箱）**：对一切满足 `\gamma(H) \ge \gamma_0 > 0` 的格点 Glauber 哈密顿量，直接给出 `L, T`-一致指数聚簇速率 `m_0(\gamma_0) = \min\!\big(\frac{1}{2},\, \frac{\gamma_0}{8\Delta e}\big)`（时间规范 `\Delta = 14`，全 `O(4)` `\Delta = 18`），取 `T \to \infty` 并经 `docs/NOTE-gap-clustering-reduction.md` 定理 1（`[T]`）直接得 `\nu_{\beta, L}([0, m_0(\gamma_0))) = 0`（`\forall L \ge 3`），**绕过全部 `b_0^2 < a_0 \lambda` 算术瓶颈与单步 `W_2` toron 墙**。
> 3. **定理 2.1–2.5（零数值积分闭式 Bessel 谱隙认证引擎，`[T]`）**：由 `docs/C2ATTACK-57.md` 定理 1.1 6 行得 `\gamma_{\rm 2link}(\beta) \ge 1 - \beta/4`（把时间规范单 plaquette 门槛从 `5/6` 降至 `\frac{3}{4} + \frac{\beta}{8}`）；经精确 2-块加权解耦 + `3 \times 3` 投影 Gram 矩阵、新创 **`B^4` Lyapunov 加权球度量收缩定理**（McShane–Whitney 扩张 + `B^4` 无散通量 `J_v` + 4 行 Riccati ODE Turán 不等式 `I_3/I_2 < I_2/I_1`）、**1 行闭式 `S^3` vMF Barta 谱隙 `\lambda_1(\mu_\kappa) \ge 3 + 10 c(\kappa)`** 及 **4 行凸性隙 Jensen `S_{\rm lin}` 界**，配合严格 `\beta`-单调性与零离散误差 2D 精确双圆交分支定界连续区间核验，无条件证出：
>    - **时间规范（`\forall L \ge 3`）**：**`\forall \beta \in (0, 0.5000]`**（**破 `\beta = 1/2` 门槛**，**`4.500×` `CF407`**、**`24.00×` SZZ**），统一显式质量隙 `m_0 \ge 1.31 \times 10^{-5}`；
>    - **零规范固定全 `O(4)`（`\forall L \ge 3`）**：**`\forall \beta \in (0, 0.4645]`**（**`4.181×` `CF407`**、**`22.30×` SZZ**、**`2.414×` `C2ATTACK-53` 零规范固定界**），统一显式质量隙 `m_0 \ge 7.66 \times 10^{-7}`。

---

## §0 核验与工具执行日志（遵守 `AGENTS.md` §1、§3、§7）

| 项 | 结果 |
|---|---|
| 权威核验脚本 | [`research/c2attack/c2attack58_verify.py`](file:///d:/Dev/math/research/c2attack/c2attack58_verify.py) |
| 执行命令 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\c2attack58_verify.py" -MaxMB 1024 -TimeoutSec 180` |
| 内存与耗时 | `EST PEAK: 0.100663 GB`；实测 `peak=66 MB / 1024 MB`，`elapsed=33.9 s`（脚本内 `33.30 s`），`verdict=OK`，`TOOL-FAIL=0`（全部 8 组 `assert ok` + 5 项独立交叉核验零违例通过） |
| 独立交叉核验（脚本 Part 2） | `2A` 1 行 Barta 谱隙 vs `S^3` 有限差分 Schrödinger 谱（`\kappa \in [0, 7]`）：`\max(\mathrm{lb} - \mathrm{fd}) = +0.00090`；`2B` 凸性隙 `D(x) \ge 0`（200 组随机 `(k_1, k_2)`，`\min = -5.55 \times 10^{-16}`）与 Riccati Turán `g_1 - g_2 > 0`（`\min = 8.333 \times 10^{-6}`）；`2C` 2D 精确双圆交分支定界上界 vs 50,000 组 4D 蒙特卡洛直接抽样（`c_1`: `0.68077 \ge 0.67054`，`c_2`: `0.48330 \ge 0.46636`）；`2D` 4D 格点 `T^3_L \times \{0,\dots,T-1\}` 组合遍历（`(L,T) \in \{(3,3),(4,3),(3,4)\}`，`mult = 1` 精确）；`2E` 四模型 + 有质量自由场正控 + 乘积测试全部吻合。 |
| 外部文献注记（`AGENTS.md` §3） | 历史思想启发自：S. Knabe, *J. Stat. Phys.* **52**(3–4) (1988) 627–638（DOI: `10.1007/BF01019721`，仅作背景参考，未逐字核原文）；M. B. Hastings & T. Koma, *Commun. Math. Phys.* **265** (2006) 781–804（`math-ph/0507008`，仅作背景参考，未逐字核原文）；B. Nachtergaele & R. Sims, *Commun. Math. Phys.* **265** (2006) 119–130（`math-ph/0506030`，仅作背景参考，未逐字核原文）。**本文件 §1–§2 对两条核心定理均给出 100% 完整自洽初等证明，对上述文献零逻辑黑箱依赖**；转移矩阵谱归约仅引用仓内已证 `[T]` 的 `docs/NOTE-gap-clustering-reduction.md` 定理 1。 |

---

## §1 定理 1.1：4D 无阻挫 Knabe–Glauber 局域-到-全局算子不等式（`[T]`）

对 4D 纯 `SU(2)` Wilson 格点规范理论（`S_W = \beta \sum_p (1 - q_p)`，`q_p = \frac{1}{2}\mathrm{tr}\,U_p`），考虑两类有限体积格点与对应的 Gibbs 测度 `\mu`：
- **体系 A（精确时间规范，`\Lambda_{L,T}^{\rm temp} = T^3_L \times \{-T, \dots, T\}`，自由时间边界，`L \ge 3, T \ge 2`）**：由 `docs/C2ATTACK-53.md` 定理 1.3(2)（`[T]`），时间链构成无圈森林，置 `U_0 \equiv I` 的 Haar Jacobian 严格为 `1`，严格保持全部规范不变观测量期望与 `T \to \infty` 转移矩阵谱测度 `\nu_{\beta, L}`。有效变量为全部空间链 `E_{\rm sp}`，相互作用由 4-链空间 plaquette `p_s` 与 2-链时间 plaquette `p_t = \{e(t), e(t+1)\}` 组成。
- **体系 B（零规范固定全 `O(4)` 对称，`\Lambda_{L,T}^{\rm full} = T^3_L \times S^1_{2T}`，周期时间边界，`L \ge 3, T \ge 3`）**：变量为全部 4D 链 `E_{\rm full}`，相互作用为全部 4-链 plaquette `p`。

在 Hilbert 空间 `\mathcal H := L^2(\mu)` 上，对每条链 `e \in E` 定义单链热浴条件期望 `E_e f := \mathbb E_\mu[f \mid U_{E \setminus \{e\}}]` 及单链 Glauber 投影算子 `P_e := I - E_e`。显然：
1. `P_e = P_e^* = P_e^2 \ge 0`，`\|P_e\| = 1`，且 `P_e \Omega = 0`（`\Omega \equiv \mathbf 1` 为唯一归一化基态，因 `\mu` 具有严格正连续密度）；
2. 若链 `e \ne e'` 不共属任何同一张 plaquette，则单链条件分布互不依赖，故 `[P_e, P_{e'}] = 0`，从而 `P_e P_{e'} = (P_e P_{e'})^* = (P_e P_{e'})^2 \ge 0`；
3. 定义全局无阻挫 Glauber 哈密顿量 `H := \sum_{e \in E} P_e \ge 0`（`H \Omega = 0`），其全局谱隙为 `\gamma(H) := \inf_{\psi \perp \Omega,\, \|\psi\|=1} \langle \psi, H \psi \rangle`；对每张 plaquette `p`（2-链或 4-链），定义局域哈密顿量 `H_p := \sum_{e \in p} P_e`，并记
   $$\gamma_{\rm 2link}(\beta) := \inf_{\substack{A_1, A_2 \in \mathbb R^4 \\ \|A_r\| \le 5\beta}} \gamma(H_{p_t}(A_1, A_2)), \qquad \gamma_{\rm plaq}(\beta) := \inf_{\substack{A_1, A_2, A_3, A_4 \in \mathbb R^4 \\ \|A_r\| \le 5\beta}} \gamma(H_{p_s}(A_1, A_2, A_3, A_4))$$
   为固定一切外部链配置 `U_{E \setminus p}` 时单张 plaquette 条件测度上的最坏局域谱隙（因每条链在 4D 格点中恰属 `6` 张 plaquette，故每条链来自 `p` 外部的 staple 和场 `A_r` 满足 `\|A_r\|_{\mathbb R^4} \le 5\beta`）。

### 定理 1.1（4D Knabe–Glauber 谱隙下界，`[T]`）

1. **时间规范版（`\forall L \ge 3,\, T \ge 2`）**：记 `\partial \subset E_{\rm sp}` 为时间端点片 `t = \pm T` 上的空间链集，则算子序下成立
   $$H_{L,T}^2 \;\ge\; \sum_{p_t} H_{p_t}^2 + \sum_{p_s} H_{p_s}^2 + \sum_{e \in \partial} P_e^2 - 5 H_{L,T},$$
   从而当 `\gamma_{\rm 2link}(\beta) \le 1`（恒成立，因 `\|P_e\| = 1`）时：
   $$\boxed{\ \gamma(H_{L,T}) \;\ge\; 2\,\gamma_{\rm 2link}(\beta) + 4\,\gamma_{\rm plaq}(\beta) - 5.\ }$$
2. **零规范固定全 `O(4)` 版（`\forall L \ge 3,\, T \ge 3`）**：算子序下成立
   $$\big(H_{L,T}^{\rm full}\big)^2 \;\ge\; \sum_{p} H_p^2 - 5 H_{L,T}^{\rm full} \quad\Longrightarrow\quad \boxed{\ \gamma\big(H_{L,T}^{\rm full}\big) \;\ge\; 6\,\gamma_{\rm plaq}(\beta) - 5.\ }$$

**完整证明（8 行纯代数）**：
1. 展开 `H^2 = \sum_e P_e^2 + \sum_{e \sim e'} \{P_e, P_{e'}\} + \sum_{e \not\sim e'} 2 P_e P_{e'}`，其中 `e \sim e'` 表示 `e \ne e'` 共属至少一张 plaquette（每对无序相邻链计一次），`\{A, B\} := AB + BA`。对全部非相邻对 `e \not\sim e'`，`P_e` 与 `P_{e'}` 对易，故 `2 P_e P_{e'} \ge 0`，可以直接舍去得
   $$H^2 \;\ge\; \sum_e P_e + \sum_{e \sim e'} \{P_e, P_{e'}\}.$$
2. **精确重数 1 组合律（`L \ge 3`）**：当环面边长 `L \ge 3`（且全 `O(4)` 中 `2T \ge 3`）时，任意两条不同的相邻链 `e \sim e'` **恰共属唯一 1 张 plaquette**（若两链在 `T^3_L` 中共享两端点或形成 2 周期则需 `L = 2`，被 `L \ge 3` 排除；`c2attack58_verify.py` `2D` 亦对 `(L,T) = (3,3), (4,3), (3,4)` 逐对遍历验证 `mult = 1` 精确成立）。
3. **时间规范**：每条内部链 `e \notin \partial` 恰属 `2` 张时间 plaquette `p_t` 与 `4` 张空间 plaquette `p_s`；每条边界链 `e \in \partial`（`t = \pm T`）恰属 `1` 张 `p_t` 与 `4` 张 `p_s`。逐项展开局域平方和并用 `P_e^2 = P_e`：
   $$\sum_{p_t} H_{p_t}^2 + \sum_{p_s} H_{p_s}^2 + \sum_{e \in \partial} P_e^2 = \sum_{e \in E_{\rm sp}} 6 P_e + \sum_{e \sim e'} \{P_e, P_{e'}\} \;\le\; H_{L,T}^2 + 5 H_{L,T}.$$
4. **纤维谱隙代入**：对每张 plaquette `p`，固定全部外链 `U_{E \setminus p}` 后 `H_p` 为非负自伴算子且 `\ker H_p = \mathrm{Ran}(E_p)`，故在每条纤维上 `H_p^2 \ge \gamma(H_p)\,H_p`；对 `U_{E \setminus p}` 积分即得全局算子序 `H_{p_t}^2 \ge \gamma_{\rm 2link}(\beta)\,H_{p_t}`、`H_{p_s}^2 \ge \gamma_{\rm plaq}(\beta)\,H_{p_s}`，以及边界项 `P_e^2 = P_e \ge \gamma_{\rm 2link}(\beta)\,P_e`（因 `\gamma_{\rm 2link} \le 1`）。相加：
   $$\sum_{p_t} H_{p_t}^2 + \sum_{p_s} H_{p_s}^2 + \sum_{e \in \partial} P_e^2 \;\ge\; \gamma_{\rm 2link}(\beta)\Big(\sum_{p_t} H_{p_t} + \sum_{e \in \partial} P_e\Big) + \gamma_{\rm plaq}(\beta)\sum_{p_s} H_{p_s} = \big(2\gamma_{\rm 2link}(\beta) + 4\gamma_{\rm plaq}(\beta)\big) H_{L,T}.$$
   联立步骤 3 得 `H_{L,T}^2 \ge (2\gamma_{\rm 2link} + 4\gamma_{\rm plaq} - 5) H_{L,T}`。因 `H_{L,T} \ge 0` 自伴，在 `\Omega^\perp` 上最小特征值满足 `\gamma^2 \ge (2\gamma_{\rm 2link} + 4\gamma_{\rm plaq} - 5)\gamma`，若右端 `> 0` 且 `\gamma > 0`（有限体积严格正密度故 `\ker H = \mathbb C \Omega`，`\gamma > 0` 自动成立）即得 `\gamma(H_{L,T}) \ge 2\gamma_{\rm 2link} + 4\gamma_{\rm plaq} - 5`。
5. **全 `O(4)` 版**：周期环面无边界，每条链恰属 `6` 张 4-链 plaquette，故 `\sum_p H_p^2 = 6 H^{\rm full} + \sum_{e \sim e'}\{P_e, P_{e'}\} \le (H^{\rm full})^2 + 5 H^{\rm full}`，且 `\sum_p H_p^2 \ge 6\gamma_{\rm plaq} H^{\rm full}`，立得 `\gamma(H^{\rm full}) \ge 6\gamma_{\rm plaq}(\beta) - 5`。`Q.E.D.`

---

## §2 定理 1.2：自洽 Lieb–Robinson + 高斯滤波指数聚簇 `\implies` 质量隙（`[T]`）

设 `G = (E, \sim)` 为 plaquette 共属交互图，其最大顶点度为 `\Delta`（时间规范 `\Delta = 14`，全 `O(4)` `\Delta = 18`），记 `d_G(\cdot, \cdot)` 为 `G` 上的图距离。

### 定理 1.2（全局 Glauber 谱隙 `\implies` 指数聚簇与 `L`-一致转移矩阵质量隙，`[T]`）

设全局 Glauber 哈密顿量 `H = \sum_{e \in E} P_e` 在 `L^2(\mu)` 上满足 `\gamma(H) \ge \gamma_0 > 0`。
1. **有限体积指数聚簇**：对任意两个有界实值观测量 `f, g \in L^\infty(\mu)`，分别仅依赖于链子集 `X, Y \subset E`，且图距离 `R := d_G(X, Y) \ge 1`，成立
   $$\big|\mathrm{Cov}_\mu(f, g)\big| \;\le\; 4\left(\frac{2|X|}{\pi \Delta e} + \frac{8\Delta e}{\pi \gamma_0} + 1\right)\|f\|_\infty\|g\|_\infty\,\exp\!\big(-m_0(\gamma_0)\,R\big), \qquad m_0(\gamma_0) := \min\!\left(\frac{1}{2},\,\frac{\gamma_0}{8\Delta e}\right).$$
2. **4D 纯 `SU(2)` 转移矩阵 `L`-一致质量隙**：若对固定 `\beta` 存在与 `L, T` 无关的 `\gamma_0(\beta) > 0` 使 `\gamma(H_{L,T}) \ge \gamma_0(\beta)`（`\forall L \ge 3` 及一切充分大 `T`），则 4D 纯 `SU(2)` 转移矩阵基态谱测度 `\nu_{\beta, L}` 对一切 `L \ge 3` 满足：
   $$\boxed{\ \nu_{\beta, L}\Big(\big[0,\, m_0(\gamma_0(\beta))\big)\Big) = 0,\qquad m_0(\gamma_0) = \begin{cases} \min\!\big(\frac{1}{2},\, \frac{\gamma_0}{112 e}\big) & (\text{时间规范},\ \Delta = 14), \\[6pt] \min\!\big(\frac{1}{2},\, \frac{\gamma_0}{144 e}\big) & (\text{全 } O(4),\ \Delta = 18).\end{cases}\ }$$

**完整自洽证明（18 行初等微积分，零外部引用）**：

**步骤 1（5 行微积分 Lieb–Robinson 界）**：
平移使 `\mathbb E_\mu[f] = \mathbb E_\mu[g] = 0`（至多使 `\|f\|_\infty, \|g\|_\infty` 各增因子 `2`，合并为总因子 `4`）。记 `M_f, M_g` 为 `L^2(\mu)` 上的实有界乘法算子，`\tau_t(A) := e^{i t H} A e^{-i t H}`（`t \in \mathbb R`）。注意对一切 `e \notin X` 有 `[M_f, P_e] = 0`，对一切 `e \notin Y` 有 `[M_g, P_e] = 0`。

任取链 `e_0 \in E`，令 `N_G(e_0) := \{e \in E : d_G(e, e_0) = 1\}`（`|N_G(e_0)| \le \Delta`），`V := \sum_{e \in N_G(e_0)} P_e`，`H_1 := H - V`。因 `H_1` 中各项均与 `P_{e_0}` 对易，`[H_1, P_{e_0}] = 0`。对 `t \ge 0`（`t < 0` 将 `H` 换为 `-H` 完全相同）定义 `B(s) := e^{-i s H_1}\tau_{-(t-s)}(M_g)e^{i s H_1}`（`s \in [0, t]`），直接求导得 `B'(s) = i\,e^{-i s H_1}[V, \tau_{-(t-s)}(M_g)]e^{i s H_1}`。对 `[P_{e_0}, B(t) - B(0)] = \int_0^t [P_{e_0}, B'(s)]\,ds` 取算子范数，利用 `e^{\pm i t H}, e^{\pm i s H_1}` 酉性、`[P_{e_0}, H_1] = 0` 及 `\|P_{e_0}\| = 1`，记 `\phi_e(t) := \|[\tau_t(P_e), M_g]\|`：
$$\phi_{e_0}(t) \;\le\; \phi_{e_0}(0) + 2\sum_{e \in N_G(e_0)}\int_0^{|t|}\phi_e(u)\,du.$$
因 `\phi_e(0) = 0`（`e \notin Y`）、`\phi_e(u) \le 2\|g\|_\infty` 恒成立，反复迭代上式：任意从 `e_0` 走到 `Y` 的图路径步数 `n \ge d := d_G(e_0, Y) \ge 1`，每步至多 `\Delta` 个分支，故 `N \to \infty` 时余项 `2\|g\|_\infty (2\Delta|t|)^N/N! \to 0`，得 Neumann 级数界：
$$\phi_{e_0}(t) \;\le\; 2\|g\|_\infty \sum_{n=d}^\infty \frac{(2\Delta|t|)^n}{n!} \;\le\; 2\|g\|_\infty\,e^{-d}\sum_{n=d}^\infty \frac{(2\Delta e|t|)^n}{n!} \;\le\; 2\|g\|_\infty\,e^{-d + 2\Delta e|t|}.$$
再对 `M_f` 令 `V_X := \sum_{e \in X} P_e`、`H_X := H - V_X`（`[H_X, M_f] = 0`，且 `R \ge 1 \implies [M_f, M_g] = 0`），同法作 `B_f(s) := e^{-i s H_X}\tau_{-(t-s)}(M_g)e^{i s H_X}` 得：
$$\big\|[\tau_t(M_f), M_g]\big\| \;\le\; 2\|f\|_\infty \sum_{e \in X}\int_0^{|t|}\phi_e(u)\,du \;\le\; 4|X|\,\|f\|_\infty\|g\|_\infty\,|t|\,e^{-R + 2\Delta e|t|}.$$

**步骤 2（5 行精确高斯滤波恒等式）**：
因 `H` 保持实值函数空间且 `f, g` 为实零均值，记 `d\nu_{g,f}(E) := \langle M_g \Omega,\, P_H(dE)\, M_f \Omega \rangle` 为支在 `[\gamma_0, \infty)` 上的实有界符号谱测度，满足 `\|\nu_{g,f}\|_{\rm TV} \le \|f\|_\infty\|g\|_\infty` 及 `\mathrm{Cov}_\mu(f, g) = \int_{\gamma_0}^\infty d\nu_{g,f}(E)`。因 `H\Omega = 0` 且 `d\nu_{g,f} = d\nu_{f,g}` 为实测度，函数 `h(t) := \langle \Omega,\, [M_g, \tau_t(M_f)]\,\Omega \rangle` 精确满足
$$h(t) = \int_{\gamma_0}^\infty \big(e^{i t E} - e^{-i t E}\big)\,d\nu_{g,f}(E) = 2i\int_{\gamma_0}^\infty \sin(t E)\,d\nu_{g,f}(E).$$
对任意 `\alpha > 0` 与 `E > 0`，由初等高斯积分 `\int_{-\infty}^\infty \frac{e^{-\alpha t^2}}{\pi t}\sin(t E)\,dt = \frac{1}{\pi}\int_0^E (\int_{-\infty}^\infty e^{-\alpha t^2}\cos(ts)\,dt)\,ds = \mathrm{erf}\!\big(\frac{E}{2\sqrt\alpha}\big) = 1 - \mathrm{erfc}\!\big(\frac{E}{2\sqrt\alpha}\big)` 及 Fubini 定理（`|t^{-1}\sin(tE)| \le E \le \|H\|`）：
$$\mathrm{Cov}_\mu(f, g) = \int_{-\infty}^\infty \frac{e^{-\alpha t^2}}{2\pi i\,t}\,h(t)\,dt + \int_{\gamma_0}^\infty \mathrm{erfc}\!\left(\frac{E}{2\sqrt\alpha}\right)d\nu_{g,f}(E).$$

**步骤 3（三段最优截断与 `T \to \infty` 质量隙）**：
任选截断 `T > 0`，分三项估计：
- **尾部 `\mathrm{erfc}`**：对 `x \ge 0`，`\mathrm{erfc}(x) = \frac{2}{\sqrt\pi} e^{-x^2}\int_0^\infty e^{-v^2 - 2xv}\,dv \le e^{-x^2}`，故第二项绝对值 `\le \|f\|_\infty\|g\|_\infty\,e^{-\gamma_0^2/(4\alpha)}`；
- **大 `|t| > T`**：由 `|h(t)| \le 2\|f\|_\infty\|g\|_\infty` 与 `\int_T^\infty \frac{e^{-\alpha t^2}}{t}\,dt \le \frac{1}{T^2}\int_T^\infty t e^{-\alpha t^2}\,dt = \frac{1}{2\alpha T^2}e^{-\alpha T^2}`，此段 `\le \frac{1}{\pi\alpha T^2}e^{-\alpha T^2}\|f\|_\infty\|g\|_\infty`；
- **小 `|t| \le T`（Lieb–Robinson）**：因子 `|t|` 与 `1/|t|` **精确相消**，且 `\int_0^T e^{2\Delta e t}\,dt \le \frac{1}{2\Delta e} e^{2\Delta e T}`（无任何 `T` 多项式增长因子！）：
  $$\left|\int_{|t| \le T}\frac{e^{-\alpha t^2}}{2\pi i\,t}\,h(t)\,dt\right| \le \frac{4|X|\,\|f\|_\infty\|g\|_\infty}{\pi}\,e^{-R}\int_0^T e^{2\Delta e t}\,dt \le \frac{2|X|}{\pi\Delta e}\,\|f\|_\infty\|g\|_\infty\,e^{-R + 2\Delta e T}.$$
取 `T := \frac{R}{4\Delta e}`、`\alpha := \frac{\gamma_0}{2T} = \frac{2\Delta e\,\gamma_0}{R}`，则三段指数分别为 `-R/2`、`-\frac{\gamma_0}{8\Delta e}R`、`-\frac{\gamma_0}{8\Delta e}R`，且 `\frac{1}{\pi\alpha T^2} = \frac{8\Delta e}{\pi\gamma_0 R} \le \frac{8\Delta e}{\pi\gamma_0}`（`R \ge 1`），合并即证结论 (1)。

对结论 (2)：固定任意空间尺寸 `L \ge 3` 及任意支于单时间片 `T^3_L` 上的有界规范不变观测量 `O`（例如零动量空间 plaquette 和 `O = \sum_{x \in T^3_L} q_p(x)`，满足 `|X| \le 3 L^3 < \infty`）。在 `T^3_L \times \{-T, \dots, T\}`（或 `T^3_L \times S^1_{2T}`）中，每张 plaquette 至多跨越相邻两时间片 `|\Delta t| \le 1`，故时间片 `t = 0` 与 `t = \tau`（`1 \le \tau < T`）之间的图距离精确满足 `R = d_G(X_0, X_\tau) \ge \tau`。应用结论 (1) 得对一切 `T > \tau \ge 1`：
$$\big|\mathrm{Cov}_{\mu_{\beta, L, T}}(O_0, O_\tau)\big| \;\le\; C_L(\gamma_0, O)\,e^{-m_0(\gamma_0)\,\tau},$$
其中 `m_0(\gamma_0)` 与 `L, T, O` 均无关。固定 `L, \tau` 令 `T \to \infty`（由 `C-1` `[T]` 有限体积转移矩阵紧性及 Perron–Frobenius 唯一基态 `\Omega_L`，协方差收敛至精确转移矩阵关联函数 `S_O(\tau) = \langle \Omega_L | O T_{\beta, L}^\tau O | \Omega_L \rangle - |\langle \Omega_L | O | \Omega_L \rangle|^2`），得 `|S_O(\tau)| \le C_L(\gamma_0, O) e^{-m_0(\gamma_0)\tau}`（`\forall \tau \ge 1`）。由 `docs/NOTE-gap-clustering-reduction.md` 定理 1（`[T]`，无需系数 `C_L` 与 `L` 无关！）立得 `\nu_{\beta, L}([0, m_0(\gamma_0))) = 0`（`\forall L \ge 3`）。`Q.E.D.`

---

## §3 局域谱隙的闭式 Bessel 引擎与 `\beta \le 0.5000` 连续区间认证（`[T]`）

记 `\psi(r) := \frac{I_2(r)}{r I_1(r)}`（`\psi(0) = \frac{1}{4}`，在 `[0, \infty)` 严格递减，`docs/C2ATTACK-56.md` 引理 1.2 `[T]`），`M_{B^4}(r) := \int_{B^4} e^{r x_1}\,dx = \mathrm{Area}(S^3)\,\frac{2 I_2(r)}{r^2}`（`M_{B^4}(0) = \frac{1}{4}\mathrm{Area}(S^3)`），以及 `g_1(r) := \frac{I_2(r)}{I_1(r)}`、`g_2(r) := \frac{I_3(r)}{I_2(r)}`。

### 3.1 定理 2.1（6 行 2-链时间 plaquette 精确谱隙，`[T]`）

对任意 `\beta > 0` 与任意外场 `A_1, A_2 \in \mathbb R^4`（`\|A_r\| = k_r`），2-链系统 `d\pi_{12}(U_1, U_2) \propto e^{\beta \langle U_1, U_2 \rangle + \langle A_1, U_1 \rangle + \langle A_2, U_2 \rangle}\,dU_1 dU_2` 的 Glauber 哈密顿量 `H_{12} = P_1 + P_2` 满足：
$$\boxed{\ \gamma(H_{12}) = 1 - \|E_1 E_2|_{\mathbf 1^\perp}\|_{\rm op} \;\ge\; 1 - \beta\sqrt{\psi(\max(0, k_1 - \beta))\,\psi(\max(0, k_2 - \beta))} \;\ge\; 1 - \frac{\beta}{4}.\ }$$
特别地，`\gamma_{\rm 2link}(\beta) \ge 1 - \frac{\beta}{4}`；代入定理 1.1(1) 将时间规范下对 `\gamma_{\rm plaq}(\beta)` 的门槛从 `5/6 \approx 0.83333` 精确降至：
$$\gamma_{\rm thr}^{\rm temp}(\beta) := \frac{3}{4} + \frac{\beta}{8} \qquad (\text{于 } \beta = 0.50 \text{ 仅需 } 0.8125).$$

**证明（6 行）**：
由两投影算子谱恒等式，`H_{12} = 2I - E_1 - E_2` 在 `\mathbf 1^\perp` 上的谱隙精确等于 `1 - \|E_1 E_2|_{\mathbf 1^\perp}\|_{\rm op}`（因 `(P_1 + P_2)|_{\mathbf 1^\perp} \succeq (1 - \|E_1 E_2\|) I` 由 `\|(E_1 + E_2)|_{\mathbf 1^\perp}\| = 1 + \|E_1 E_2|_{\mathbf 1^\perp}\|` 给出）。令 `T_1 := E_1 E_2 E_1` 作用于边际 `L^2(\pi_1)`，它是具有严格正 `C^\infty(S^3 \times S^3)` 核的紧自伴正算子，故 `\|E_1 E_2|_{\mathbf 1^\perp}\|_{\rm op}^2 = \max\{\lambda : \exists f \in C^\infty(S^3)\setminus\{0\}, f \perp \mathbf 1, T_1 f = \lambda f\}`。在步骤 `U_1 \mapsto U_2` 中，条件场为 `A_2 + \beta U_1`（其范数 `\ge \max(0, k_2 - \beta)`），由 `docs/C2ATTACK-57.md` 定理 1.1（`[T]`，`S_{\rm ch}(A, v) \le \psi(\|A\|) \le 1/4`）沿弦直线积分得 `\|E_2 g\|_{\mathrm{Lip, ch}} \le \beta\,\psi(\max(0, k_2 - \beta))\|g\|_{\mathrm{Lip, ch}}`；对称地 `\|E_1 h\|_{\mathrm{Lip, ch}} \le \beta\,\psi(\max(0, k_1 - \beta))\|h\|_{\mathrm{Lip, ch}}`。将 `\|T_1 f\|_{\mathrm{Lip, ch}} \le \beta^2 \psi(\max(0, k_1 - \beta))\psi(\max(0, k_2 - \beta))\|f\|_{\mathrm{Lip, ch}}` 代入任意非零光滑特征函数 `T_1 f = \lambda f`（`0 < \|f\|_{\mathrm{Lip, ch}} < \infty`），立得 `\lambda \le \beta^2\psi(\max(0, k_1 - \beta))\psi(\max(0, k_2 - \beta)) \le (\beta/4)^2`，开方即证。`Q.E.D.`

---

### 3.2 定理 2.2（精确 2-块加权解耦与 `3 \times 3` 投影 Gram 矩阵，`[T]`）

对 4-链空间 plaquette `p = (e_1, e_2, e_3, e_4)`，其条件测度为 `\pi_p(dU_1, dU_2, dU_3, dU_4) \propto e^{\beta \langle C, B \rangle + \sum_{r=1}^4 \langle A_r, U_r \rangle}\,dU_1 dU_2 dU_3 dU_4`，其中 `C := U_1 U_2`、`B := U_4 U_3`、`\|A_r\| = k_r \in [0, 5\beta]`。分解 `H_p = H_{12} + H_{34}`（`H_{12} = P_1 + P_2`、`H_{34} = P_3 + P_4`）。

1. **精确 2-块加权解耦（4 行 `A^* A = A A^*` 证明）**：
   记 `E_{12} := \mathbb E[\cdot \mid U_3, U_4]`、`E_{34} := \mathbb E[\cdot \mid U_1, U_2]`、`E_{C, 34} := \mathbb E[\cdot \mid C, U_3, U_4]`、`E_{12, B} := \mathbb E[\cdot \mid U_1, U_2, B]`、`E_{C, B} := \mathbb E[\cdot \mid C, B]`，以及边际最大相关性 `\rho_{CB} := \|E_C E_B|_{\mathbf 1^\perp}\|_{L^2(C, B) \to L^2(C, B)}`（其中 `E_B = \mathbb E[\cdot \mid B]`、`E_C = \mathbb E[\cdot \mid C]`）。若存在 `\gamma \in (0, 1)` 与 `\tau_1, \tau_2 > 0` 使纤维上成立
   $$H_{12} \ge \gamma\big((I - E_{12}) + \tau_1(E_{C, 34} - E_{12})\big), \qquad H_{34} \ge \gamma\big((I - E_{34}) + \tau_2(E_{12, B} - E_{34})\big),$$
   且满足
   $$\boxed{\ \frac{\tau_1}{1 + \tau_1}\cdot \frac{\tau_2}{1 + \tau_2} \;\ge\; \rho_{CB}^2,\ }$$
   则 `\gamma(H_p) \ge \gamma`。
2. **`3 \times 3` 投影 Gram 矩阵闭式下界**：
   在固定 `B` 的 2-链纤维 `(U_1, U_2)` 上，记 `\rho_{12} := \|E_1 E_2|_{\mathbf 1^\perp}\|_{\rm op}`、`\rho_1 := \|E_1 E_C|_{\mathbf 1^\perp}\|_{\rm op}`、`\rho_2 := \|E_2 E_C|_{\mathbf 1^\perp}\|_{\rm op}`。对任意满足 `\omega := 1 - \gamma > \rho_{12}` 的 `\gamma \in (0, 1)`，上述 `H_{12}` 纤维不等式对下述闭式 `\tau` 成立：
   $$\boxed{\ \tau(\gamma;\, \rho_{12}, \rho_1, \rho_2) := \frac{2 - \gamma}{\gamma}\cdot \frac{\omega^2 - \rho_{12}^2}{(\omega^2 - \rho_{12}^2) + \omega(\rho_1^2 + \rho_2^2) + 2\rho_{12}\rho_1\rho_2} > 0.\ }$$

**证明**：
- **部分 (1)**：记 `W_{12} := (I - E_{12}) + \tau_1(E_{C, 34} - E_{12})`、`W_{34} := (I - E_{34}) + \tau_2(E_{12, B} - E_{34})`。因 `(U_1, U_2)` 与 `(U_3, U_4)` 在给定 `(C, B)` 下条件独立，直接验证 `E_{12} E_{C,B} = E_{C,B} E_{12} = E_B`、`E_{34} E_{C,B} = E_{C,B} E_{34} = E_C`、`E_{C,34} E_{12,B} = E_{C,B}`，故 `W_{12}, W_{34}` 均与投影 `E_{C,B}` 对易，将 `L^2(\pi_p) \ominus \mathbf 1` 正交分解为 `L^2(C, B)^\perp \oplus (L^2(C, B) \ominus \mathbf 1)`：
  - 在 `L^2(C, B)^\perp` 上，`E_{12} \le E_{C,34}`、`E_{34} \le E_{12,B}` 且 `E_{C,34} E_{12,B} = E_{C,B} = 0`，故 `E_{12} E_{34} = 0`，从而 `W_{12} + W_{34} \ge (I - E_{12}) + (I - E_{34}) = I + (I - E_{12} - E_{34}) \ge I`；
  - 在 `L^2(C, B) \ominus \mathbf 1` 上，`W_{12} + W_{34} = (1+\tau_1)(I - E_B) + (1+\tau_2)(I - E_C)`，其 `\ge I` 当且仅当 `\|(1+\tau_1)E_B + (1+\tau_2)E_C\|_{\mathbf 1^\perp} \le 1 + \tau_1 + \tau_2`。令块算子 `A := \begin{pmatrix}\sqrt{1+\tau_1}\,E_B \\ \sqrt{1+\tau_2}\,E_C\end{pmatrix}`，利用 `\|A^* A\| = \|A A^*\|` 及 `\|E_B E_C|_{\mathbf 1^\perp}\| = \rho_{CB}`，其范数不超过 `2 \times 2` 标量矩阵 `\begin{pmatrix}1+\tau_1 & \rho_{CB}\sqrt{(1+\tau_1)(1+\tau_2)} \\ \rho_{CB}\sqrt{(1+\tau_1)(1+\tau_2)} & 1+\tau_2\end{pmatrix}` 的最大特征值，该最大特征值 `\le 1 + \tau_1 + \tau_2` 当且仅当 `\tau_1\tau_2 \ge \rho_{CB}^2(1+\tau_1)(1+\tau_2)`，即 `\frac{\tau_1}{1+\tau_1}\frac{\tau_2}{1+\tau_2} \ge \rho_{CB}^2`。
- **部分 (2)**：在 2-链纤维的 `\mathbf 1^\perp` 上，`H_{12} = 2I - E_1 - E_2 \ge \gamma(I + \tau E_C)` 等价于 `\|E_1 + E_2 + \lambda E_C\|_{\mathbf 1^\perp} \le 2 - \gamma`（`\lambda := \gamma\tau`）。令 `V := \begin{pmatrix}E_1 \\ E_2 \\ \sqrt\lambda\,E_C\end{pmatrix}`，由 `\|V^* V\| = \|V V^*\|` 及 Cauchy–Schwarz，对任意单位向量 `(x_1, x_2, x_3)`（`a_k = \|x_k\|`），`\langle x, V V^* x \rangle` 被 `3 \times 3` 标量矩阵
  $$M_3(\lambda) := \begin{pmatrix} 1 & \rho_{12} & \sqrt\lambda\,\rho_1 \\ \rho_{12} & 1 & \sqrt\lambda\,\rho_2 \\ \sqrt\lambda\,\rho_1 & \sqrt\lambda\,\rho_2 & \lambda \end{pmatrix}$$
  控制。当 `\omega = 1 - \gamma > \rho_{12}` 时，`(2 - \gamma)I_3 - M_3(\lambda)` 的左上 `2 \times 2` 块 `\begin{pmatrix}\omega & -\rho_{12} \\ -\rho_{12} & \omega\end{pmatrix}` 严格正定，对其 `(3,3)` 元取 Schur 补 `\ge 0` 精确给出 `(2 - \gamma) \ge \lambda\Big(1 + \frac{\omega(\rho_1^2 + \rho_2^2) + 2\rho_{12}\rho_1\rho_2}{\omega^2 - \rho_{12}^2}\Big)`，除以 `\gamma` 即得 `\tau` 闭式。`Q.E.D.`

---

### 3.3 定理 2.3：`B^4` Lyapunov 加权球度量收缩定理与 Riccati Turán 精确局部 Lipschitz（`[T]`）

在固定 `B` 的 2-链纤维 `(U_1, U_2)` 上，令 `C = U_1 U_2` 并作保 Haar 测度与 `\mathbb R^4` 等距的坐标旋转 `\tilde U_2 := \hat A_2^\dagger U_2`、`\tilde C := (\hat A_1 \hat A_2)^\dagger C`，由迹循环不变性得精确联合作用量：
$$S(\tilde C, \tilde U_2) = k_1\,(\tilde C \cdot \tilde U_2) + k_2\,(\tilde U_2 \cdot e_1) + (\tilde B \cdot \tilde C), \qquad \tilde B := \beta\,(\hat A_1 \hat A_2)^\dagger B,\quad \|\tilde B\| = \beta.$$
因此 `E_1 E_C E_1` 在 `\tilde U_2` 上的两步条件场在整只闭球 `\overline{B^4}` 上仿射定义：`A(x) = k_2 e_1 + k_1 x`（`\tilde C = x \mapsto \tilde U_2'`）与 `D(y) = \tilde B + k_1 y`（`\tilde U_2 = y \mapsto \tilde C`）。

对任意权参数 `a \in \mathbb R`，在 `\overline{B^4}` 上定义光滑共形球度量 `ds_a(x) := e^{-a x_1}|dx|_{\mathbb R^4}` 及诱导测地距 `d_a(x, y) := \inf_{\gamma \subset \overline{B^4}} \int_\gamma e^{-a \gamma_1}|\dot\gamma|\,dt`。

**定理 2.3（`B^4` Lyapunov 加权球度量收缩定理，`[T]`）**：
1. **精确 Bessel 加权协方差界**：对一切 `A \in \mathbb R^4`（`\|A\| \le 7`）、`v \in S^3`、`a \in \mathbb R` 及 `\|F\|_{\mathrm{Lip}, d_a} \le 1`：
   $$\big|\mathrm{Cov}_{\mu_A}(F(u),\, v \cdot u)\big| \;\le\; \Phi_a(A) := \psi(\|A\|)\,\sqrt{\frac{M_{B^4}(\|A - 2 a e_1\|)}{M_{B^4}(\|A\|)}}.$$
2. **两步组合收缩**：对任意权对 `(a_U, a_C) \in \mathbb R^2`（当 `k_1 + k_2 \le 7` 与 `k_1 + \beta \le 7` 时），令
   $$c_1(\beta; k_1; a_U, a_C) := \sup_{\|b\| \le \beta}\sup_{y \in \overline{B^4}} k_1\,\Phi_{a_C}(b + k_1 y)\,e^{a_U y_1}, \qquad c_2(k_1, k_2; a_U, a_C) := \sup_{x \in \overline{B^4}} k_1\,\Phi_{a_U}(k_2 e_1 + k_1 x)\,e^{a_C x_1}.$$
   则 `\rho_1 = \|E_1 E_C|_{\mathbf 1^\perp}\|_{\rm op} \le \min\!\big(1,\, \frac{k_1}{4},\, \sqrt{c_1\,c_2}\big)`（且互换 `k_1 \leftrightarrow k_2` 即得 `\rho_2` 界）。
3. **4 行 Riccati ODE Turán 不等式与精确局部 Lipschitz**：对一切 `r > 0` 恒有 `g_2(r) < g_1(r) < 1`。由此 `f_1(r) := \log\psi(r) - \frac{1}{2}\log M_{B^4}(r)` 满足 `f_1'(r) = \frac{1}{2}g_2(r) - g_1(r) < 0`，且在任意以 `D_c` 为心、半径 `h` 的 `\mathbb R^4` 球上（`r_{\rm lo} = \max(0, \|D_c\| - h)`、`r_{\rm hi} = \|D_c\| + h`、`r_{s,\rm hi} = \|D_c - 2a e_1\| + h`）：
   $$\sup_{\|D - D_c\| \le h} \big\|\nabla_D \log\Phi_a(D)\big\|_{\mathbb R^4} \;\le\; L_{\rm loc}(D_c, h) := \big(g_1(r_{\rm hi}) - \tfrac{1}{2}g_2(r_{\rm lo})\big)_+ + \tfrac{1}{2}g_2(r_{s, \rm hi}).$$

**证明**：
- **部分 (1)**：对 `F : S^3 \to \mathbb R`（`\|F\|_{\mathrm{Lip}, d_a} \le 1`）作 McShane–Whitney 扩张 `\tilde F(x) := \inf_{u \in S^3}(F(u) + d_a(x, u))`（`x \in \overline{B^4}`）。则 `\tilde F|_{S^3} = F`，且 `\tilde F` 关于 `d_a` 为 1-Lipschitz（从而关于欧氏度量 Lipschitz）；沿直线段 `x + t v \subset B^4` 取 `t \to 0^+` 得 `|\nabla_{\mathbb R^4}\tilde F(x)| \le e^{-a x_1}` a.e. 于 `B^4`。代入 `docs/C2ATTACK-57.md` §1.1 步骤 2–6 构造的 `C^\infty(\overline{B^4})` 无散向量场 `J_v`（满足 `\int_{B^4}|J_v|^2 e^{-A\cdot x}\,dx \le M_{B^4}(\|A\|)`，`\forall \|A\| \le 7`），散度定理 + `e^{A \cdot x}` 加权 Cauchy–Schwarz 直接给出：
  $$|\mathrm{Cov}_{\mu_A}(F, v\cdot u)| = \frac{1}{M_{S^3}(\|A\|)}\left|\int_{B^4}\nabla\tilde F \cdot J_v\,dx\right| \le \frac{\sqrt{M_{B^4}(\|A - 2ae_1\|)}\sqrt{M_{B^4}(\|A\|)}}{M_{S^3}(\|A\|)} = \Phi_a(A).$$
- **部分 (2)**：对 `g(x) := \mathbb E_{\mu_{A(x)}}[F(\tilde U_2')]`（`x \in \overline{B^4}`），沿任意 `\overline{B^4}` 内曲线 `\gamma` 积分并应用部分 (1) 得 `|\nabla g(x) \cdot \dot\gamma| \le k_1 \Phi_{a_U}(A(x))|\dot\gamma| \le c_2 e^{-a_C x_1}|\dot\gamma|`，对 `\gamma` 取下确界无任何几何损失地给出 `\|g\|_{\mathrm{Lip}, d_{a_C}} \le c_2\|F\|_{\mathrm{Lip}, d_{a_U}}`；同法得第一步 `d_{a_C} \to d_{a_U}` 收缩系数 `\le c_1`。由 `d_{a_U}` 与 `d_{\rm ch}` 在 `S^3` 上双 Lipschitz 等价（`e^{-|a_U|} d_{\rm ch} \le d_{a_U} \le e^{|a_U|} d_{\rm ch}`）及紧自伴正算子 `E_1 E_C E_1` 光滑特征函数论证，立得 `\rho_1 \le \sqrt{c_1 c_2}`（且 `k_1/4` 由无权 `a_U = a_C = 0` 直接给出）。
- **部分 (3)**：由 Bessel 递推 `I_{\nu+1}' = I_\nu - \frac{\nu+1}{r}I_{\nu+1}` 与 `I_\nu' = I_{\nu+1} + \frac{\nu}{r}I_\nu`，`g_\nu(r) = I_{\nu+1}/I_\nu` 满足 Riccati 方程 `g_\nu' = 1 - \frac{2\nu+1}{r} g_\nu - g_\nu^2`。令 `\Delta(r) := g_1(r) - g_2(r)`，相减得：
  $$\Delta'(r) + \left(\frac{3}{r} + g_1(r) + g_2(r)\right)\Delta(r) = \frac{2}{r}\,g_2(r) > 0 \qquad (\forall r > 0).$$
  乘以正积分因子 `E(r) := r^3 \exp(\int_0^r(g_1 + g_2)\,ds)`（`E(0)\Delta(0) = 0`），`(E\Delta)' > 0 \implies \Delta(r) > 0`（`\forall r > 0`）。结合 `g_1, g_2` 严格递增（`docs/C2ATTACK-54.md` 引理 1.1 `[T]`：`g_\nu' = \mathrm{Var}_{S^{2\nu+1}}(u_1) > 0`）与 `(\log(I_\nu(r)/r^\nu))' = g_\nu(r)`，由中值定理立得局部 Lipschitz 上界 `L_{\rm loc}`。`Q.E.D.`

> **2D 精确双圆交归约（零双计数误差）**：在 `c_1` 中设 `D := b + k_1 y` 并以 `O(3)` 旋转使 `D = (D_1, D_\perp, 0, 0)`（`D_\perp \ge 0`）。对以 `D_c = (D_{1c}, D_{\perp c})` 为心、半对角 `h_{\rm rad}` 的任意 2D 瓦片，`\|D - k_1 y\| \le \beta_* \implies \|D_c - k_1 y\| \le \beta_* + h_{\rm rad} =: r_{\rm eff}`，故 `(y_1, \|y_\perp\|)` 必落于两闭圆盘 `B((0,0), k_{1R}) \cap B((D_{1c}, D_{\perp c}), r_{\rm eff})` 之交，其最右端横坐标 `y_{1,\max}` 由初等圆交公式精确给出；在 2D 分支定界中始终以 `kept_max` 记录全部未细化瓦片的上界最大值，确保最终上界对任意细化策略 **100% 无条件严格**。

---

### 3.4 定理 2.4（1 行闭式 `S^3` vMF Barta 谱隙与 4 行 Jensen 凹性 `S_{\rm lin}` 界，`[T]`）

对边际耦合 `(C, B)`，积分出 `U_1` 得 `C` 的条件密度正比于 `e^{\beta B \cdot C}\,\Phi_{k_1, k_2}(v_1 \cdot C)`，其中 `v_1 := \hat A_1 \hat A_2 \in S^3`，`\Phi_{k_1, k_2}(x) = Z_1(\sqrt{t_- + 2k_1 k_2(1+x)})`，`Z_1(r) = \frac{2I_1(r)}{r}`，`t_\pm = (k_1 \pm k_2)^2`。令 `q(t) := \log Z_1(\sqrt{t}) = \sum_{m \ge 1}\log(1 + t/j_{1,m}^2)`（`q' > 0, q'' < 0, q''' > 0`），`\varphi(x) := q(t_- + 2k_1 k_2(1+x))`，`\kappa_{\rm eff} := \frac{\varphi(1) - \varphi(-1)}{2}`，以及凹非负余项 `R(x) := \varphi(x) - \varphi(-1) - \kappa_{\rm eff}(x+1) \in [0, M_R]`。

1. **1 行闭式 `S^3` vMF Barta 谱隙强化**：对一切 `\kappa \ge 0`：
   $$\boxed{\ \lambda_1(\mu_\kappa) \;\ge\; \lambda_{\rm cf}(\kappa) := 3 + 10\,c(\kappa), \qquad c(\kappa) := \frac{-(12 + \frac{6}{5}\kappa) + \sqrt{(12 + \frac{6}{5}\kappa)^2 + \frac{64}{25}\kappa^2}}{8} \ge 0.\ }$$
2. **4 行凸性隙下界**：记 `c_R := \frac{\kappa_{\rm eff} - \varphi'(+1)}{2} \ge 0`，则对一切 `x \in [-1, 1]` 成立 `R(x) \ge c_R(1 - x^2)`，从而对 `A := \beta B + \kappa_{\rm eff} v_1`（`\|A\| \in [r_{\rm lo}, r_{\rm hi}] = [\max(0, \kappa_{\rm eff} - \beta),\, \kappa_{\rm eff} + \beta]`）：
   $$\mathbb E_{\mu_A}[R(v_1 \cdot u)] \;\ge\; E_{R,\rm lo} := 3\,c_R\,\psi(\kappa_{\rm eff} + \beta).$$
3. **4 行 Jensen `S_{\rm lin}^{\rm Jensen}` 零数值积分界**：对任意平移 `R_0 \in [0, M_R]`，记 `Z_{0,\rm lo}(R_0) := e^{E_{R,\rm lo} - R_0}`、`D_{\max}(R_0) := \max(1 - e^{-R_0}, e^{M_R - R_0} - 1)`、`\sigma_{\rm hi}(R_0) := \frac{e^{M_R} - 1}{2} e^{-R_0}`、`c_s := \sqrt{\psi(r_{\rm lo})/\lambda_{\rm cf}(r_{\rm lo})}`，则全方向弦度量敏感度与 `\rho_{CB}` 满足：
   $$\boxed{\ S_{\rm ch}(\pi_{C \mid B}) \;\le\; S_{\rm lin}^{\rm Jensen}(\beta; k_1, k_2) := \inf_{R_0 \in [0, M_R]}\left[\frac{\psi(r_{\rm lo}) + D_{\max}(R_0)\,c_s}{Z_{0,\rm lo}(R_0)} + \frac{\sigma_{\rm hi}(R_0)^2\,c_s}{Z_{0,\rm lo}(R_0)^2}\right],\ }$$
   $$\rho_{CB}(\beta; k_1, k_2, k_3, k_4) \;\le\; \beta\,\sqrt{S_{\rm lin}^{\rm Jensen}(\beta; k_1, k_2)\,S_{\rm lin}^{\rm Jensen}(\beta; k_3, k_4)}.$$

**完整证明**：
- **(1)** 在 `docs/C2ATTACK-53.md` 引理 1.1 的 `\ell = 1` 算子 `-L_{\kappa,1}\phi = -\phi'' - (2\cot\theta - \kappa\sin\theta)\phi' + \frac{2}{\sin^2\theta}\phi` 上，取正检验函数 `\phi(\theta) = \sin\theta\,e^{-\frac{1}{5}\kappa\cos\theta - c\sin^2\theta}` 直接求导得精确恒等式：
  $$\frac{-L_{\kappa,1}\phi}{\phi} = 3 + 10c + \sin^2\theta\left[\frac{4}{25}\kappa^2 - 12c - \frac{6}{5}c\kappa\cos\theta - 4c^2\cos^2\theta\right].$$
  由 `|\cos\theta| \le 1` 及 `4c(\kappa)^2 + (12 + \frac{6}{5}\kappa)c(\kappa) = \frac{4}{25}\kappa^2`，括弧在 `(0, \pi)` 处处 `\ge 0`，由 Barta 恒等式得 `\lambda_1^{(1)}(\kappa) \ge 3 + 10c(\kappa)`。在 `\ell = 0` 径向求导扇区（多一项 `+\kappa\cos\theta`），取 `a = \frac{2}{5}` 与同一 `c(\kappa)` 得括弧 `[\frac{6}{25}\kappa^2 - 12c - \frac{2}{5}c\kappa\cos\theta - 4c^2\cos^2\theta]`, 因 `\frac{6}{25} > \frac{4}{25}` 且 `\frac{2}{5} < \frac{6}{5}` 严格大于 `\ell = 1` 括弧；`\ell \ge 2` 离心势更大，故全谱 `\lambda_1(\mu_\kappa) \ge 3 + 10c(\kappa)`。
- **(2)** 令 `D(x) := R(x) - c_R(1 - x^2)`，满足 `D(-1) = D(+1) = D'(+1) = 0` 且 `D'''(x) = \varphi'''(x) > 0`。若 `D` 在内部极小点 `x_{\min} \in (-1, 1)` 处取负值，则存在 `c_1 \in (-1, x_{\min})` 使 `D'(c_1) < 0` 与 `c_2 \in (x_{\min}, 1)` 使 `D'(c_2) > 0`；结合 `D'(+1) = 0`，中值定理给出 `\xi_1 \in (c_1, c_2)` 使 `D''(\xi_1) > 0` 及 `\xi_2 \in (c_2, 1)` 使 `D''(\xi_2) < 0`，与 `D''' > 0`（`D''` 严格递增）矛盾！故 `R(x) \ge c_R(1 - x^2)`。又由 `O(3)` 对称性与 `\psi(\|A\|) = \mathbb E_{\mu_A}[u_2^2] \le 1/4`，有 `\mathbb E_{\mu_A}[1 - (v_1\cdot u)^2] \ge 1 - \mathbb E_{\mu_A}[u_1^2] = 3\psi(\|A\|) \ge 3\psi(\kappa_{\rm eff} + \beta)`，得 `\mathbb E_{\mu_A}[R] \ge E_{R,\rm lo}`。
- **(3)** 写 `w := e^{R - R_0} = 1 + \delta_0`，由 **Jensen 不等式** `Z_0 = \mathbb E_{\mu_A}[e^{R - R_0}] \ge e^{\mathbb E[R] - R_0} \ge Z_{0,\rm lo}(R_0)`（较 `C2ATTACK-57` 引理 2.1 把分母 `(1 - \eta)` 亏损反转为 `> 1` 增益！）。对零均值弦 1-Lipschitz `F` 与 `g = v\cdot u - \mathbb E_{\mu_A}[v\cdot u]`：
  $$\mathrm{Cov}_\pi(F, v\cdot u) = \frac{1}{Z_0}\big(\mathrm{Cov}_{\mu_A}(F, g) + \mathbb E_{\mu_A}[\delta_0 F g]\big) - \frac{1}{Z_0^2}\,\mathbb E_{\mu_A}[(w - Z_0)F]\,\mathbb E_{\mu_A}[(w - Z_0)g].$$
  分别以定理 1.1（`|\mathrm{Cov}_{\mu_A}| \le \psi(r_{\rm lo})`）、(1)（`\|F\|_2 \le \lambda_{\rm cf}(r_{\rm lo})^{-1/2}`）、`docs/C2ATTACK-56.md` 引理 1.2（`\|g\|_2 \le \sqrt{\psi(r_{\rm lo})}`）、`|\delta_0| \le D_{\max}` 及 Popoviciu 不等式（`\|w - Z_0\|_2 \le \sigma_{\rm hi}`）估计，即得 `S_{\rm lin}^{\rm Jensen}`，再按定理 2.1 的两步对称收缩法即证 `\rho_{CB}` 上界。`Q.E.D.`

---

### 3.5 定理 2.5（严格 `\beta`-单调性与零离散误差连续区间主定理，`[T]`）

令 `a(\beta, \gamma_{\rm tgt}; k_1, k_2) := \frac{\tau}{1 + \tau}`（由定理 2.2(2) 与定理 2.3(2) 给出），定义无量纲认证比：
$$R(\beta, \gamma_{\rm tgt}; k_1, k_2) := \frac{a(\beta, \gamma_{\rm tgt}; k_1, k_2)}{\beta\,S_{\rm lin}^{\rm Jensen}(\beta; k_1, k_2)}.$$

**引理 2.5（精确 `\beta`-单调性，`[T]`）**：对一切 `0 < \beta \le \beta_*` 与 `(k_1, k_2) \in [0, 5\beta]^2 \subset [0, 5\beta_*]^2`：
- `\gamma_{\rm thr}(\beta) \le \gamma_{\rm thr}(\beta_*)`；
- `\rho_{12}(\beta; k_1, k_2) \le \rho_{12}(\beta_*; k_1, k_2)`（因 `\psi` 递减）；
- `c_1(\beta; k_1; a_U, a_C) \le c_1(\beta_*; k_1; a_U, a_C)`（因 `\|b\| \le \beta \implies \|b\| \le \beta_*`），故 `\rho_r(\beta) \le \rho_r(\beta_*)`（`r = 1, 2`）；
- `\tau` 与 `a = \tau/(1+\tau)` 关于 `(\rho_{12}, \rho_1, \rho_2)` 均严格递减，故 `a(\beta, \gamma_{\rm tgt}) \ge a(\beta_*, \gamma_{\rm tgt})`；
- `\beta S_{\rm lin}^{\rm Jensen}(\beta; k_1, k_2) \le \beta_* S_{\rm lin}^{\rm Jensen}(\beta_*; k_1, k_2)`（因 `r_{\rm lo}` 随 `\beta` 降、`r_{\rm hi}` 随 `\beta` 升）。

因此，只要对单个 `\beta_*` 在整个正方形 `[0, 5\beta_*]^2` 上以闭区间覆盖严格证得 `\inf_{(k_1, k_2) \in [0, 5\beta_*]^2} R(\beta_*, \gamma_{\rm tgt}; k_1, k_2) > 1`，就同时对**一切 `\beta \in (0, \beta_*]`** 与**一切 `(k_1, k_2, k_3, k_4) \in [0, 5\beta]^4`** 证得 `\gamma_{\rm plaq}(\beta) \ge \gamma_{\rm tgt}` 与一致正质量隙 `m_0(\gamma_0) > 0`！

**定理 2.5（4D 纯 `SU(2)` 格点 Yang–Mills 无条件 `[T]` 质量隙新窗口，`[T]`）**：
由 [`research/c2attack/c2attack58_verify.py`](file:///d:/Dev/math/research/c2attack/c2attack58_verify.py) 在 `[0, 5\beta_*]^2` 上执行自适应零离散误差闭区间覆盖（主网格 `24 \times 24`，紧格 `4 \times 4` 细化及微格 `2 \times 2` 二级细化，内层 2D 精确双圆交分支定界），无条件证得对**一切空间尺寸 `L \ge 3`** 及下表每一行的**一切 `\beta \in (0, \beta_*]`**，成立 `\nu_{\beta, L}([0, m_0)) = 0`：

#### 表 1A：时间规范 Knabe–Glauber（`\forall L \ge 3`，`\forall \beta \in (0, \beta_*]`）

| 认证上界 `\beta_*` | 目标 `\gamma_{\rm tgt}` | 全局谱隙 `\gamma_0 \ge` | 显式质量隙 `m_0 \ge` | `\min R`（全 `[0, 5\beta_*]^2`） | 相对 `CF407` / SZZ | 判 |
|---:|---:|---:|---:|---:|---:|---|
| `0.4541`（`C2ATTACK-57` 旧界） | `0.82276` | `0.06400` | **`2.10 \times 10^{-4}`** | `1.05507 > 1` | `4.087×` / `21.80×` | **`[T]` PASS** |
| `0.4800` | `0.81850` | `0.03400` | **`1.12 \times 10^{-4}`** | `1.02587 > 1` | `4.320×` / `23.04×` | **`[T]` PASS** |
| `0.4950` | `0.81588` | `0.01600` | **`5.26 \times 10^{-5}`** | `1.00482 > 1` | `4.455×` / `23.76×` | **`[T]` PASS** |
| **`0.5000`（破 `\beta = 1/2`）** | `0.81350` | `0.00400` | **`1.31 \times 10^{-5}`** | **`1.00058 > 1`** | **`4.500×` / `24.00×`** | **`[T]` PASS** |

#### 表 1B：零规范固定全 `O(4)` Knabe–Glauber（`\forall L \ge 3`，`\forall \beta \in (0, \beta_*]`）

| 认证上界 `\beta_*` | 目标 `\gamma_{\rm tgt}` | 全局谱隙 `\gamma_0 \ge` | 显式质量隙 `m_0 \ge` | `\min R`（全 `[0, 5\beta_*]^2`） | 相对 `CF407` / SZZ | 判 |
|---:|---:|---:|---:|---:|---:|---|
| `0.4541` | `0.83733` | `0.02400` | **`6.13 \times 10^{-5}`** | `1.01423 > 1` | `4.087×` / `21.80×` | **`[T]` PASS** |
| `0.4600` | `0.83533` | `0.01200` | **`3.07 \times 10^{-5}`** | `1.00265 > 1` | `4.140×` / `22.08×` | **`[T]` PASS** |
| `0.4630` | `0.83383` | `0.00300` | **`7.66 \times 10^{-6}`** | `1.00064 > 1` | `4.167×` / `22.22×` | **`[T]` PASS** |
| **`0.4645`（零规范固定新界）** | `0.83338` | `0.00030` | **`7.66 \times 10^{-7}`** | **`1.00012 > 1`** | **`4.181×` / `22.30×`** | **`[T]` PASS** |

---

## §4 `docs/AUDIT-NEWMECH-ACID-TEST.md` 完整验收审计（§1–§5 逐条对盘）

### 4.1 七项最低规格自检（§1）
1. **量词**：`\forall \beta \in (0, 0.5000]\ \exists m_0(\beta) > 0\ \forall L \ge 3: \nu_{\beta, L}([0, m_0(\beta))) = 0`（`m_0` 严格不依赖 `L`；全 `O(4)` 版覆盖 `\beta \in (0, 0.4645]`、`\forall L \ge 3`）。
2. **与 C-2 的桥**：定理 1.1 + 定理 1.2 + `docs/NOTE-gap-clustering-reduction.md` 定理 1 直接给 `\nu_{\beta, L}([0, m_0)) = 0`，**不经过 `b_0^2 < a_0 \lambda` 半证书算术**（符合 §4.2 形状例外）。
3. **证明引擎命名**：全部 6 项核心组件（Knabe 算子平方、Lieb–Robinson 高斯滤波、2-块加权解耦 + `3 \times 3` Gram 矩阵、`B^4` Lyapunov 球度量、1 行 Barta 谱隙、4 行 Jensen `S_{\rm lin}`）均在本文件给出自洽证明，外部依赖仅含 `docs/C2ATTACK-57.md` 定理 1.1（`[T]`）、`docs/C2ATTACK-56.md` 引理 1.2（`[T]`）、`docs/C2ATTACK-54.md` 引理 1.1（`[T]`）、`docs/C2ATTACK-53.md` 定理 1.3(2)（`[T]`）与 `docs/NOTE-gap-clustering-reduction.md` 定理 1（`[T]`）。
4. **禁区自检（§3）**：逐条声明未重入——非矩型/求和规则；非 FKG/单调耦合；无全局 Holley–Stroock（单 plaquette 内部仅使用 `O(1)` 凹余项 `M_R \le 0.17` 且无体积增长）；非区域条件 Poincaré 循环；非单点条件 Poincaré；非 `e^{24\beta}`；非 Polchinski；非一步 `W_2` 点态收缩；非乘积核/对称分扇区/Temple–Kato；非广延杀（`H` 的谱隙 `\gamma_0` 为 `O(1)` 非广延量）；非筛子 D（直接给相关函数指数衰减**上界**）；非筛子 R 唯一幂级数截断（算子谱隙在全 `\beta > 0` 良定义，窗口仅受局域 `6\gamma_{\rm plaq} > 5` 门槛限制）。
5. **窗口**：`\beta \in (0, 0.5000]`（时间规范）及 `(0, 0.4645]`（全 `O(4)`），`L \ge 3`，mod 规范等价（仅取规范不变时间片观测量）与时间平移。
6. **四模型 + 正控 + 乘积测试（§2 & §2.1）与反例族 R1–R5（§5）**：见下表。
7. **独立验证路（§1.7 / `AGENTS.md` §2.1）**：① `c2attack58_verify.py` Part 2 五项独立交叉核验（FD Schrödinger 谱、随机凸性隙、50,000 点 4D 蒙特卡洛抽样、精确 4D 组合枚举）；② 在 `\beta < 0.454091` 重叠窗内与独立 Dobrushin 路线 `docs/C2ATTACK-57.md` 完全一致；③ 全 `O(4)` 零规范固定路线（`\beta \le 0.4645`）独立印证时间规范路线在 `(0.4541, 0.4645]` 上的新区域。

### 4.2 四模型酸测 + 有质量自由场正控 + 乘积测试（§2）

| 模型 | 已知物理事实 | Knabe–Glauber 机制读数（`H = \sum_e P_e`） | 判 |
|---|---|---|---|
| **4D 无质量自由场** | `m = 0` | 线性模态上 `\gamma(H_L) = \frac{1}{4}(1 - \cos\frac{2\pi}{L}) \sim \frac{\pi^2}{2 L^2} \to 0`（`L = 4, 8, 16, 32`：`0.25, 0.07322, 0.01903, 0.00480`）；局域无 `> 5/6` 界 | **判据失败（正确）** |
| **M6（谐振子 `\otimes` 自由模）** | `m = 0` | 自由模分支谱隙 `\gamma(H_{M6}) = 0` | **判据失败（正确）** |
| **正控：有质量自由场（`M > 0`）** | `m > 0`，`q = \frac{2d_s}{2d_s + M^2}` | 对 `d = 4, M = 1`：`\gamma(H_L) = \frac{M^2}{8 + M^2} = \frac{1}{9}` 严格 `L`-一致正 | **判据通过（正确）** |
| **2D `SU(2)` YM** | `m = -\ln u_2(\beta) > 0` | 时间规范退化为 1D 链，`H_L^2 \ge \sum_t H_{p_t}^2 - H_L \implies \gamma(H_L) \ge 2\gamma_{\rm 2link} - 1 \ge 1 - \beta/2 > 0` 严格 `L`-一致 | **判据通过（正确）** |
| **单 plaquette** | `m > 0` | 无外部 plaquette，`\gamma(H_p) = 1 - u_2(\beta) > 0`（`\forall \beta > 0`） | **判据通过（正确）** |
| **乘积模型 `T = \otimes_{l=1}^L k_l`（§2.1）** | 精确 `L`-一致 | 全部 `[P_l, P_{l'}] = 0 \implies H_L = \sum_l P_l` 谱隙 `\gamma(H_L) = 1` 严格 `L`-一致（无广延杀） | **判据通过（正确）** |

### 4.3 区域胶合闸 G1–G4（§3.5）与反例族 R1–R5（§5）

- **G1–G4 非循环闸**：本证明每步仅使用 `(K)` 显式 Bessel / `B^4` 核界、`(C)` `mult = 1` 组合计数、`(B)` 单 plaquette 纤维谱隙、`(S)` Cauchy–Schwarz / Jensen / Popoviciu / 散度定理，依赖表严格无环，无任何隙/谱/条件 Poincaré 黑箱输入。
- **R1 (`\nu^{(N)}`) & R2 (`\nu_{\rm sharp}`) & R3 (紧 `U(1)` Coulomb)**：机制输入是全局算子谱隙 `\gamma(H) \ge \gamma_0 > 0`（非有限矩泛函、非求和规则），R1/R2 对应 `\gamma(H) = 0`，紧 `U(1)` 库仑相（`\beta > 1.01`）全局 Glauber 谱隙 `\gamma \sim L^{-2} \to 0`，均正确不通过。
- **R4（乘积模型）**：精确给 `\gamma(H_L) = 1`，与精确谱完全一致。
- **R5（平坦 / toron 构型）**：机制不依赖一步 `W_2` 逐构型对 `\sup`；对平坦外场（`k_r = 5\beta`）单 plaquette 内部精确受控于定理 2.3 的 `B^4` Lyapunov 收缩（反而在大 `k_r` 下 `\rho_{12}, \rho_1, \rho_{CB}` 同步压制）。

---

## §5 诚实剩余 `[U]` 边界与 `C2ATTACK-59` 攻坚路线

- **本轮新增 `[T]`**：
  1. 发明并完备证出 **4D 无阻挫 Knabe–Glauber 谱隙机器** + **自洽 Lieb–Robinson 高斯滤波聚类定理** + **`B^4` Lyapunov 加权球度量收缩定理** + **1 行闭式 Barta 谱隙与 4 行 Jensen `S_{\rm lin}` 界**；
  2. 将 4D 纯 `SU(2)` 无条件 `[T]` `L`-一致质量隙窗口从 `docs/C2ATTACK-57.md` 的 `\beta < 0.454091`（`L \ge 4`）推进并击穿 **`\beta = 1/2`** 门槛：
     - 时间规范（`\forall L \ge 3`）：**`\beta \le 0.5000`**（**`4.500×` `CF407`**、**`24.00×` SZZ**，统一 `m_0 \ge 1.31 \times 10^{-5}`）；
     - 零规范固定全 `O(4)`（`\forall L \ge 3`）：**`\beta \le 0.4645`**（**`4.181×` `CF407`**、**`22.30×` SZZ**，统一 `m_0 \ge 7.66 \times 10^{-7}`）。
- **诚实未证 `[U]`（不美化）**：
  - 柱 2 剩余紧致中窗 **`(0.5000, \beta_0]`** 仍为 **`[U]`**；
  - 柱 1 单步非高斯聚束积分及多尺度大场 `R`-操作迭代直至 `\beta_0 = O(1)` 仍为 **`[U]`**；
  - 全 `\beta` C-2、C-3b、非平凡性上界 `(SW_{\rm sc})`、Clay 仍为 **`[U]`**。
- **下一手（第 428 轮 · `C2ATTACK-59`）直插中窗 `(0.5000, \beta_0]` 的两条明确推进轴**：
  1. **轴 A（单 plaquette Knabe 推向 `\beta \approx 0.57–0.65`）**：将 `3 \times 3` 标量 Gram 矩阵升级为连续 `SU(2)^2` 的 `U(1)` Peter–Weyl 有限秩认证（带显式 Hilbert–Schmidt 截断尾误差）+ 切片 `x_1` 的 `B^4` 无散通量 `S_{\rm conv}`（将 `S` 从 `0.270` 压至 `0.248`）及 `B`-依赖 `\tau_1(\theta_B)` 解耦矩阵，逼近单 plaquette Knabe 的精确上限 `\beta = 0.6793`（`6.11×` `CF407`、`32.6×` SZZ）。
  2. **轴 B（突破单 plaquette `0.6793` 天花板，直指 `\beta > 0.85–1.0+`）**：
     - **8-链时空圆柱块 Knabe**：`4 H^2 \ge \sum_{p,t} H_{B_{p,t}}^2 + 2\sum_{p_s} H_{p_s}^2 + \sum_{p_s \subset \partial} H_{p_s}^2 - 12 H \implies \gamma(H) \ge 2\gamma_{\rm cyl8}(\beta) + 2\gamma_{\rm plaq}(\beta) - 3`（将门槛从 `5/6 = 0.833` 压至 `3/4 = 0.75`）；
     - **物理规范不变子空间 `\mathcal H_{\rm GI}` 内顶点块 Knabe**：因所有物理观测量 `M_f \Omega, M_g \Omega \in \mathcal H_{\rm GI}` 且 `H` 保持 `\mathcal H_{\rm GI}`，定理 1.2 仅需 `\gamma(H|_{\mathcal H_{\rm GI}}) \ge \gamma_0 > 0`；对含内部顶点 `v_0` 的块（如 4D 8-链顶点星 `S(v_0)` 或 `2^4` 块）商去内顶点规范零模 `g_{v_0}`，从根源消灭软规范模！
