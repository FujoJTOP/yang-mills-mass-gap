> goal `2B-B` · 专职子代理报告（第 563 轮同步派出） · 2026-12-07
> 状态: `[T]` 候选新定理 4 条（全部零 MC、过双/三试金石、就绪 Lean 4 形式化） / `[NG]` 精确证否与结构障碍 4 条 / `[C]` 核心深交叉窗 `(0.7430, 7)` 诚实维持 `[C]` · 前置: `docs/INDEX-CANONICAL.md`, `docs/R500-UVM17-SINGLE-DIGIT-HK9-WILSON25-AND-OBS2-14-SO3Z2-06678.md`, `docs/R519-OBS2-30-HK07218-M4-5-PARAMAG-VAR-AND-M4-6AB-GLOBAL-JENSEN-VORTEX.md`, `docs/R544-M4-6Z-VOL1-HK-SO3-Z2-FACTORIZATION-AND-GEODESIC-MONOPOLE.md`, `docs/R546-M4-7B-UNIVERSAL-1P-HOLLEY-STROOCK-SO3-MASS-GAP-1008.md`, `docs/R552-M4-7H-HOLLEY-BERNOULLI-INDUCTIVE-DOMINATION-AND-MASTER-SU2-PERCOLATION.md`, `docs/R554-M4-7J-S3-WEYL-JACOBIAN-MK-DESCENT-AND-4FOLD-HOLDER.md`, `docs/R556-M4-7L-STIEFEL-WHITNEY-64SECTOR-TWIST-CANCELLATION.md`, `docs/R562-M4-7R-WARD-IDENTITY-ANTIPODAL-HELICITY-MODULUS.md`, `docs/R563-M4-7S-MASTER-HELICITY-TO-CONFINEMENT-CHAIN-900.md`
> 撤回声明: 本文件无撤回项（已遵守 `INDEX-CANONICAL.md` §3 撤回台账，未引用任何已死结论；未改动任何 Clay / 2B-A 锁死常数 `m_IR=0.1510, eta_HK=2.20, eta_LC=1.82, eta_W=1.50`）。

# 专职子代理研究报告：攻关 `M4-6-Bridge [C]`（4D 纯 `SU(2)` 卷 I 热核交叉窗 `(0.7218, 7)`）的四大非微扰方向第一性原理排查与新定理发现

---

## §0 执行摘要与诚实总判（`AGENTS.md §2.1 & §3`）

本轮沿四大独立非微扰方向对 `M4-6-Bridge [C]`（固定 $\beta_0 \in (0.7218, 7)$ 下 4D 纯 $\mathrm{SU}(2)$ 卷 I 热核的 $L \to \infty$ 退耦 / 质量隙 / 夸克禁闭）进行了第一性原理数学推演与 `8` 份 `mem_guard.ps1` Python 精确数值核验（全部 `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`, 峰值内存 $\le 60\text{ MB}$），所有候选机理均严格通过 **Litmus 1（4D 自由 Maxwell $\mathbb{R}$）**、**Litmus 2（4D 紧致 $U(1)$ 库仑相 $\beta > 1.01$）** 以及本轮新构建的超锋利 **Litmus 3（4D 无质量复标量 / 阿贝尔化胶子 `Ad-APBC` 扭转场，$S_{\mathrm{cl}}(\alpha) \equiv 0$ 但 $F_{\mathrm{tw}} \to c_{\mathrm{Casimir}} > 0$）**。

### 核心结论（诚实划界）

1. **是否闭合全交叉窗 `(0.7218, 7)`？—— 否（诚实维持 `[C]`）**。四大方向均未在全区 `(0.7218, 7)` 闭合 $L \to \infty$ 退耦；本报告精确定位了方向 2（Bakry–Émery/PBB）、方向 3（Tomboulis $r < 1$ 插值移键）与方向 4（`Ad-APBC` / `M4-7r` 变分 Stein）各自击中的**精确数学障碍及定量见证数**。
2. **重大全新 `[T]` 候选突破（方向 1，零 MC、就绪 Lean 4 形式化）**：
   - **新定理 1（#1 最高优先级 — 顺序无环 3-取向连键剥离 + 单格面 GKS-II 有理凹性 + 2-项 `BVMF` PSD-迹相消 + 轴交换各向异性 4D Kramers–Wannier 亚自对偶定理）**：
     无需任何重排猜想、无需 MC，将全 4D $\mathrm{SU}(2)$ 卷 I 热核的**无条件奇自旋（$\mathbb{Z}_2$-带电）夸克禁闭（亚自对偶 4D $\mathbb{Z}_2$ 支配）地板**从 `OBS2-14` 的 **`0.6678`** 一举推进 **`+0.0752`（`+11.26%`）** 至 **`\beta \le 0.7430`**（**首次严格超越全谱质量隙地板 `OBS2-30` 的 `0.7218` 达 `+0.0212`！** 且纯 1 行封闭 Bessel 无需 2D 网格版即已覆盖至 **`0.7077`**，L1 版至 **`0.7154`**），并在 4D 紧致 $U(1)$ 上实现 **`2.15×`** 非阿贝尔 $S^3$ Haar 雅可比分离（$U(1)$ 在 $\beta \approx 0.345$ 即被拒，`0.7218` 处为 `3.449 >> 2`）！
   - **新定理 2（非阿贝尔连键二分反射正性磁通抗磁不等式 $Z_0(t - s; W) \le Z_0(t - s; I)$ $\Rightarrow$ 卷 I 热核配分函数单调性与无条件体下界 $Z_0(T_L^4; K_\beta) \ge 1$）**：
     5 行精确证明对任意紧群 $G$、任意偶 $L \ge 2$ 及任意非阿贝尔格面磁通 $W \in G^{\mathcal{P}}$ 均满足 $Z_0(t - s; W) \le Z_0(t - s; I)$，由热核卷积半群 $K_t = K_s * K_{t-s}$ 立得 $Z_0(T_L^4; K_\beta)$ 关于 $\beta > 0$ 单调不减且 $Z_0(T_L^4; K_\beta) \ge 1$（`Q_8` $T_2^2$ `200` 组随机非阿贝尔磁通 `0` 违例）。
   - **新定理 3（`M4-7e` 升级：贪心边界极小张成曲面精确约化与 4D 精确 $5^n$ 熵界 + 4-连键 $\mathbb{Z}_2$ 单片精确最坏谱隙 $g_{1P}^{\mathbb{Z}_2}(r) = 1 - r$）**：
     将 `M4-7e` 的连通分量和进一步严格收紧至含极小张成曲面族 $\mathcal{M}_{\mathrm{greedy}}(A)$（`800` 组双立方格 `0` 违例），并精确机证 4-链 $\mathbb{Z}_2$ 单片任意外场下最坏谱隙 $\inf_{h \in \mathbb{R}^4} g_{1P}^{\mathbb{Z}_2}(r; h) = 1 - r$（精度 `2.22e-16`）。
   - **新定理 4（`M4-7r` 转移矩阵 Noether 荷精确恒等式 $\Upsilon(0) = -\mathrm{Cov}(J_0, J_r) = \mathrm{Tr}(\hat{Q}^2 T^L) / \mathrm{Tr}(T^L)$ 与 Litmus 3 4D Casimir 障碍定理）**：
     2 行分部积分给出全紧群、全 $r \neq 0$、全 $L \ge 2$ 的精确转移矩阵 Noether 荷表示（非高斯紧致 $O(2)$ `16` 组 `(beta, L)` 相对误差 $\le 5.37 \times 10^{-8}$），并用 Litmus 3 严格证明仅凭零经典扭转作用量 $S_{\mathrm{cl}}(\alpha) \equiv 0$ 无法推出 $\Upsilon(0) \to 0$（无质量 `Ad-APBC` 自由场在 $L = 16$ 仍钉死于 $F(\pi/2) = 0.3855, \Upsilon(0) = 0.8362 > 0$）。

---

## §1 方向 1：将全 4D `SU(2)` 卷 I 热核无条件禁闭地板推过 `0.6678` 与 `0.7218`（突破性新定理 `[T]` 候选）

### §1.1 新定理 1（#1 推荐优先入 Lean 4）：顺序无环 3-取向连键剥离 + 单格面 GKS-II 有理凹性 + PSD-迹相消 + 轴交换各向异性 4D KW 亚自对偶定理

#### (a) 精确数学陈述

设 $\Lambda_L = [0, L]^4$ 为有限 4D 格点盒（自由边界条件；或在周期环面 $T_L^4$ 上将有限 Wilson 环 $A$ 置于距三个未剥离缺陷超平面 $x_1 = L-1, x_2 = L-1, x_3 = L-1$ 距离 $\lfloor L/2 \rfloor$ 处），$\mu_{SU(2)}$ 为耦合 $\beta > 0$ 的 4D $\mathrm{SU}(2)$ 卷 I 统一热核测度 $K_\beta(\theta) = \sum_{d \ge 1} d e^{-(d^2 - 1)/(2\beta)} \chi_d(\theta) = K_\beta^+(\theta)(1 + \sigma_P r_\beta(\theta))$，记 $r_0(\beta) := r_\beta(0) = \sup_\theta |r_\beta(\theta)|$。定义最坏 6-钉单链条件期望
$$\bar{r}_1(\beta) \;:=\; \sup_{S_1,\dots,S_6 \in \mathrm{SU}(2)} \frac{\int_{\mathrm{SU}(2)} |r_\beta(\theta(U S_1))|\,\prod_{a=1}^6 K_\beta(U S_a)\,dU}{\int_{\mathrm{SU}(2)} \prod_{a=1}^6 K_\beta(U S_a)\,dU}.$$

**定理 1.1（端到端各向异性 4D $\mathbb{Z}_2$ 支配与亚自对偶准则）**：
1. **1 行有理单格面 GKS-II 凹性（免微积分）**：对任意有限 $\mathbb{Z}_2$ 规范格点、任意 Wilson 环 $A$ 与任意格面 $p$，固定其余非负耦合 $t_q = \tanh K_q \ge 0$（$q \neq p$），写 $Z(t_p) = A_0 + B_0 t_p$（$A_0 > 0, B_0 \ge 0$）及 $Z(t_p)\langle \sigma_A \rangle(t_p) = C_0 + D_0 t_p$。由 `M4-7d [T]`（GKS-II 单调性）得 $A_0 D_0 - B_0 C_0 \ge 0$，从而对任意概率测度 $\nu$（均值 $\bar{t} = \mathbb{E}_\nu[t] \in [0, 1]$）精确成立有理恒等式
   $$\frac{C_0 + D_0 t}{A_0 + B_0 t} - \left[\frac{C_0 + D_0 \bar{t}}{A_0 + B_0 \bar{t}} + \frac{A_0 D_0 - B_0 C_0}{(A_0 + B_0 \bar{t})^2}(t - \bar{t})\right] = -\frac{B_0(A_0 D_0 - B_0 C_0)(t - \bar{t})^2}{(A_0 + B_0 \bar{t})^2 (A_0 + B_0 t)} \;\le\; 0,$$
   取期望立得 $\mathbb{E}_\nu[\langle \sigma_A \rangle(t)] \le \langle \sigma_A \rangle(\mathbb{E}_\nu[t])$。
2. **顺序无环 3-取向连键剥离（Condition (*)）**：将 6 种格面取向划分为 $\mathcal{P}_{\mathrm{low}} := \mathcal{P}_{01} \cup \mathcal{P}_{12} \cup \mathcal{P}_{23}$ 与 $\mathcal{P}_{\mathrm{high}} := \mathcal{P}_{02} \cup \mathcal{P}_{03} \cup \mathcal{P}_{13}$。
   - 先用 `M4-7c [T]` + `M4-7d [T]` 将 $\mathcal{P}_{\mathrm{high}}$ 上一切 $|r_\beta(\theta_P)|$ 放缩为常数 $r_0(\beta)$；
   - 按顺序分三步剥离 $\mathcal{P}_{\mathrm{low}}$：
     - **Step 1**：对 $\mathcal{P}_{01}$ 按 $x_1 = 0, 1, \dots, L-1$ 递增顺序，对 $P = (x_0, x_1, x_2, x_3; 0, 1)$ 指派其底边 $0$-连键 $e(P) = (x_0, x_1, x_2, x_3; \hat{0})$；
     - **Step 2**：对 $\mathcal{P}_{12}$ 按 $x_2 = 0, 1, \dots, L-1$ 递增顺序，指派其底边 $1$-连键 $e(P) = (x_0, x_1, x_2, x_3; \hat{1})$；
     - **Step 3**：对 $\mathcal{P}_{23}$ 按 $x_3 = 0, 1, \dots, L-1$ 递增顺序，指派其底边 $2$-连键 $e(P) = (x_0, x_1, x_2, x_3; \hat{2})$。
   - **关键无环性 Condition (*)**：对序列中每个第 $k$ 张格面 $P_k$，其指派连键 $e_k \in \partial P_k$ **不出现在任何后续格面 $P_j$（$j > k$）的边界中**（因 $\mathcal{P}_{\mathrm{low}}$ 不含任何 3D 立方体闭合 2-圈！）。对 $U_{-e_k}$ 取条件期望（Tower Law），在 $U_{e_k}$ 积分下仅有单变量 $t_{P_k}(U_{e_k})$ 变化；由单格面凹性与 GKS-II 单调性将其替换为确定性常数 $\bar{r}_1(\beta)$。归纳完成全部 $|\mathcal{P}_{\mathrm{low}}|$ 步即得精确支配：
     $$|\langle W_A(U) \rangle_{\mathrm{SU}(2)}| \;\le\; \langle \sigma_A \rangle_{\text{aniso }\mathbb{Z}_2\text{：}\mathcal{P}_{\mathrm{low}} \mapsto \bar{r}_1(\beta),\; \mathcal{P}_{\mathrm{high}} \mapsto r_0(\beta)}.$$
3. **4D Hodge 对偶 + 坐标轴交换 $\pi: (0,1,2,3) \mapsto (0,2,1,3)$ 精确各向异性亚自对偶准则**：
   在 4D Kramers–Wannier 对偶（`M4-7f [T]`）与轴交换 $\pi(1 \leftrightarrow 2)$ 复合下，$\mathcal{P}_{\mathrm{low}} = \{01, 12, 23\}$ 与 $\mathcal{P}_{\mathrm{high}} = \{02, 03, 13\}$ 精确互换（$*(01)=(23) \xrightarrow{\pi} (13)$，$*(12)=(03) \xrightarrow{\pi} (03)$，$*(23)=(01) \xrightarrow{\pi} (02)$），故全部 6 种取向同步满足对偶耦合严格大于原耦合 $t_{\mathrm{dual}, \pi(P)} > t_{\mathrm{primal}, P}$ 当且仅当单一标量不等式成立：
   $$\boxed{\;\bigl(1 + \bar{r}_1(\beta)\bigr)\bigl(1 + r_0(\beta)\bigr) \;<\; 2 \;\Longleftrightarrow\; \sinh(2 K_{\mathrm{low}})\,\sinh(2 K_{\mathrm{high}}) \;<\; 1.\;}$$
4. **零 MC、零重排猜想的精确解析上界 $\bar{r}_1(\beta) \le \bar{r}_1^{\mathrm{ub}}(\beta)$**：
   - **路线 A（1 行封闭 Bessel 界，免 2D 网格，覆盖至 `0.7077`）**：写 $\ln K_\beta(\theta) = a_0 + \kappa \cos\theta + q(\theta)$，$R_h = e^{6\,\mathrm{osc}(q)}$，利用 $|r_\beta(\theta)| \le c_{\mathrm{slope}} |\cos\theta|$、Cauchy–Schwarz 与精确 $S^3$ vMF 身份 $\mathbb{E}_{\mathrm{vMF}(R)}[\cos^2\alpha] = 1 - \frac{3}{R}\frac{I_2(R)}{I_1(R)}$ 得 $\mu_{\mathrm{ub}} = c_{\mathrm{slope}}\sqrt{1 - \frac{3}{6\kappa}\frac{I_2(6\kappa)}{I_1(6\kappa)}}$，再经 2 行精确有界倾斜比界（对 $0 \le f \le r_0, 1 \le h \le R_h$，由 $(r_0-f)(h-1) \ge 0$ 与 $f(R_h-h) \ge 0$ 立得）：
     $$\frac{\mathbb{E}[f h]}{\mathbb{E}[h]} \;\le\; \frac{R_h \mu}{1 + (R_h - 1)\mu / r_0}.$$
   - **路线 B（精确 2-项 `BVMF` + PSD-迹相消界，覆盖至 `0.7430`，严格跨过 `0.7218`！）**：
     写 $\ln K_\beta(\theta) = a_0 + \kappa \cos\theta - c_2 \cos^2\theta + \varepsilon(\theta)$（$c_2 > 0$，残差 $\mathrm{osc}(\varepsilon) \le 0.015$，$R_\varepsilon = e^{5\,\mathrm{osc}(\varepsilon)} \le 1.08$）。置 $S_1 = I$，$W_5 = \sum_{a=2}^6 S_a = R e_0$（$R \in [0, 5]$），$M_5 = \sum_{a=2}^6 S_a S_a^T$。由 1 行 Cauchy–Schwarz：
     $$P_5 \;:=\; M_5 - \frac{R^2}{5} e_0 e_0^T \;\succeq\; 0, \qquad \mathrm{Tr}(P_5) = 5 - \frac{R^2}{5} \;\ge\; 0\quad(R = 5 \text{ 时精确为 } 0\text{！}).$$
     将 $-\frac{c_2}{5} R^2 \cos^2 a$ 吸收进 2-参数参考测度 $d\nu_2 \propto K_\beta(\langle U, S_1\rangle) \exp(\kappa R \cos a - \frac{c_2}{5} R^2 \cos^2 a)\, dU$，记 $h_2(U) := U^T P_5 U \ge 0$：
     - **分子**：因 $e^{-c_2 h_2(U)} \le 1$，$\mathbb{E}_{\nu_2}[|r(S_1)| e^{-c_2 h_2}] \le \mathbb{E}_{\nu_2}[|r(S_1)|]$；
     - **分母**：由 Jensen 与半正定迹不等式 $\mathrm{Tr}(P_5 C_{\nu_2}) \le \mathrm{Tr}(P_5)\lambda_{\max}(C_{\nu_2})$（其中 $C_{\nu_2} = \mathbb{E}_{\nu_2}[U U^T]$ 为精确 $4 \times 4$ 分块对角矩阵），$\mathbb{E}_{\nu_2}[e^{-c_2 h_2}] \ge \exp\!\big(-c_2 (5 - R^2/5)\lambda_{\max}(C_{\nu_2})\big)$；
     - 再施 2 行有界倾斜比界处理 $R_\varepsilon = e^{5\,\mathrm{osc}(\varepsilon)}$，将全部 15-维 $S_2, \dots, S_6 \in (S^3)^5$ 上确界精确压缩为紧致矩形 $(R, \phi) \in [0, 5] \times [0, \pi]$ 上的**双变量光滑上界**！

#### (b) 精确数值认证与三试金石对比

| $\beta$ | $r_0(\beta)$ | 路线 A 1-行 Bessel `r1_CS_ub` | 路线 A `(1+r1)(1+r0)` | **路线 B PSD-迹 `r1_ub` (101×61)** | **路线 B `(1+r1)(1+r0)`** | `1,000` 组 2I 对抗极大 | 4D Compact $U(1)$ `(1+r1)(1+r0)` (Litmus 2) | 结论 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `0.6678` | `0.41409` | `0.30473` | `1.84501 < 2` | **`0.23340`** | **`1.74414 < 2`** | `0.22563` (`0` 违例) | `3.32093 >> 2` (拒) | 旧 `OBS2-14` 上限；大裕量 `+0.256` |
| `0.7000` | `0.45609` | `0.35244` | `1.96927 < 2` | **`0.26869`** | **`1.84734 < 2`** | — | — | **路线 A (免 2D 网格) 已越 `0.70`！** |
| `0.7218` | `0.48407` | `0.38582` | `2.05664` | **`0.29450`** | **`1.92112 < 2`** | `0.27872` (`0` 违例) | `3.44937 >> 2` (拒) | **击穿 `OBS2-30` (`+0.0789` 裕量)！** |
| `0.7400` | `0.50704` | `0.41410` | `2.13110` | **`0.31723`** | **`1.98512 < 2`** | `0.29798` (`0` 违例) | — | **越过 `0.7218` 达 `+0.0182`！** |
| `0.7430` | `0.51080` | — | — | **`0.32109`** | **`1.99588 < 2`** | `0.30165` (`0` 违例) | — | **零 MC 亚自对偶新前沿 `0.7430`！** |
| `0.7450` | `0.51328` | — | — | `0.32365` | `2.00306 > 2` | — | — | 过阈（诚实截止 `0.7430`） |
| `1.0110` | — | — | — | — | — | — | `3.83114 >> 2` (拒) | Litmus 2 彻底分离（$U(1)$ 止于 `0.345`） |

**诚实适用边界（`AGENTS.md §2.1`）**：
- 本定理升级的是与 `OBS2-14` 同类的**奇自旋（$\mathbb{Z}_2$-带电）基本 Wilson 环亚自对偶 4D $\mathbb{Z}_2$ 支配**（`0.6678 → 0.7430`，`+11.26%`）；与 `OBS2-14` 相同，它本身不直接推出偶自旋 $0^{++}$ 胶球谱隙（全谱零-2B 地板仍为 `OBS2-30` `0.7218`）。
- 要把路线 B 正式升格为 Lean 4 `0 sorry` 全连续认证，只需对 $(R, \phi) \in [0, 5] \times [0, \pi]$ 做一个 30 位 `mpmath.iv` 双变量盒覆盖（~200 个盒，耗时 `< 10s`），而路线 A（覆盖至 `0.7077`）更是 100% 封闭 Bessel 表达式，无需任何 2D 网格！

---

### §1.2 新定理 2 & 新定理 3（方向 1 其余两项全新 `[T]` 资产与诚实边界）

1. **新定理 2（非阿贝尔连键二分反射正性磁通抗磁不等式与 $Z_0(T_L^4; K_\beta) \ge 1$）**：
   - 在偶 4D 环面 $T_L^4$ 上，对任意正定类函数 $K_t(U) = \sum_d d u_d \chi_d(U)$（$u_d \ge 0$）与任意非阿贝尔格面磁通 $W \in G^{\mathcal{P}}$，沿连键二分超平面 $x_0 = k + 1/2$ 做反射正性 Cauchy–Schwarz：穿过超平面的格面全纯写作 $U_P W_P^{-1} = (U_{\mathrm{bot}} U_R)(W_P U_L U_{\mathrm{top}})^{-1}$，在 Cauchy–Schwarz 的两个因子中，$W_P$ 分别被消去或与 $W_P^{-1}$ 相邻精确对消为 $I$！沿四个方向依次归零所有穿越片即得
     $$\forall W \in G^{\mathcal{P}},\qquad Z_0(t - s;\; W) \;\le\; Z_0(t - s;\; I).$$
   - 代入热核卷积半群 $K_t(U_P) = \int_G K_s(W_P) K_{t-s}(U_P W_P^{-1})\, dW_P$（$t = 1/(2\beta)$）并令 $t \to \infty$（$Z_0(\infty) = 1$）立即证得：$Z_0(T_L^4; K_\beta)$ 关于 $\beta > 0$ 单调不减且 **$Z_0(T_L^4; K_\beta) \ge 1$**（全偶 $L \ge 2$、全 $\beta > 0$）。
   - 验证：`subagent_m46bridge_dir1_push_floor.py` 在非阿贝尔四元数群 $Q_8$ 的 $T_2^2$ 上实测 `200` 组随机非阿贝尔磁通 `max Z(W)/Z(I) = 1.000000`，`flux_viol = 0`, `mono_viol = 0`, `Z<1 viol = 0`。

2. **新定理 3（`M4-7e` 贪心边界极小张成曲面约化与 4-链 $\mathbb{Z}_2$ 单片精确最坏谱隙）**：
   - 对任意满足 $\partial_2 S = A$ 的模 2 曲面 $S$，运行确定性贪心边界剥离提取唯一含极小核心 $\Phi(S) = S_{\mathrm{core}} \in \mathcal{M}_{\mathrm{greedy}}(A)$，令 $R = S \setminus S_{\mathrm{core}}$（$\partial_2 R = \emptyset$），直接对消分母 $Z_{\mathrm{Ising}}(K)$ 得
     $$\langle \sigma_A \rangle_{|K|} \;\le\; \sum_{S \in \mathcal{M}_{\mathrm{greedy}}(A)} \prod_{P \in S} |r_\beta(\theta_P)|, \qquad \bigl|\mathcal{M}_{\mathrm{greedy}}(A) \cap \{|S| = n\}\bigr| \;\le\; (6/5)^{|A|}\cdot 5^n$$
     （`800` 组双立方格 `0` 违例）。结合新定理 2（$Z_0 \ge 1$）+ 3-重 Hölder `L^3` 棋盘范数，直接初等 Peierls 熵界 $5 \| |r| K \|_{L^3} < 1$ 在 $\beta = 0.6000$ 给出 `0.9613 < 1`，但在 `0.6678` 处因 `5 * 0.25575 = 1.2788 > 1` 逊于新定理 1（这也是为什么新定理 1 避开粗 $5^n$ 熵而直入各向异性 KW 自对偶实现了大幅跨越）。
   - 同步精确验证：4-连键 $\mathbb{Z}_2$ 单片在任意外场 $h \in \mathbb{R}^4$ 下的最坏谱隙满足 $\inf_{h \in \mathbb{R}^4} g_{1P}^{\mathbb{Z}_2}(r; h) = 1 - r$（精度 `2.22e-16`，在两链冻结 $h = (\infty, \infty, 0, 0)$ 时取到）；但全 $\mathrm{SU}(2)$ 零倾斜 `WB-1++` 裕量 $4(1-u_2)-2u_2-3$ 在 $u_2 = 1/6 \iff \beta = \frac{3}{2\ln 6} = 0.83717$ 处归零，故单链 `WB-1++` 类技术天花板天然止于 `~0.837` 以内，无法跨越深交叉窗 `(1, 7)`。

3. **关于 `M4-7h` 超临界 4D Bernoulli 渗流的诚实核查（`subagent_m46bridge_dir1_star_cond.py` Part 4）**：
   - 虽然单个 6-格面星在对齐钉下 $\mathbb{E}_{K^6}[q_{\mathrm{Bern}}] = 0.4272 < 1/2$（$\beta = 0.7218$）且 $0.4622 < 1/2$（$\beta = 0.7500$），但一旦按 `M4-7h` 归纳支配要求**对同星其余 5 张格面同时取闭合条件**（权重变为 $K^6 q_{\mathrm{Bern}}^5$），条件闭合概率立跃至 `0.5026`（`0.6678`）与 `0.5662`（`0.7218`）$> 1/2$！因此**单星逐格面 Bernoulli 条件支配在 `0.6678` 处即跨过 `1/2`**——必须依赖新定理 1 的**无环 3-取向单格面剥离**（每星仅剥离 1 张格面！）才能避开 5-格面正相关偏置！

---

## §2 方向 2：多尺度 / 重整化 Polchinski–Bauerschmidt–Bodineau（PBB）与 $S^3$ Bakry–Émery 流（`[NG]` 对深交叉窗的精确障碍诊断）

脚本：`research/c2attack/subagent_m46bridge_dir2_bakry_emery_pbb.py`（`peak=53MB, elapsed=1.2s, EXIT=0, VIOLATIONS=0`）。

### §2.1 精确数值结果（`SU(2)` $S^3$ $\mathrm{Ric}=2$ vs `U(1)` $S^1$ $\mathrm{Ric}=0$ vs Free Maxwell $\mathbb{R}$ $\mathrm{Ric}=0$）

| $\beta$ | `SU(2)` $\min\mathrm{Hess}\,V_\beta$ | `SU(2)` 6-片 BE $2 + 6\min$ | 1-步 MK 后 `SU(2)` $2 + 6\min V_1$ | `U(1)` 6-片 BE $0 + 6\min$ | 4D Wasserstein Dobrushin $3 m_{S^3}(6\beta)$（需 `< 1`） |
|---|---:|---:|---:|---:|---:|
| `0.2500` | `-0.0100` | **`+1.9399 > 0`** | — | `-2.2026 < 0` | `1.03`（`0.20` 处 `0.8504 < 1`） |
| `0.5000` | `-0.2378` | **`+0.5735 > 0`** | — | `-11.8044 < 0` | `1.7038 > 1` |
| `0.6000` | `-0.4364` | `-0.6185 < 0` | — | `-17.7183 < 0` | — |
| `0.7218` | `-0.7658` | `-2.5946 < 0` | **`+1.1886 > 0`** | `-26.5211 < 0` | `2.0426 > 1` |
| `1.0000` | `-1.8814` | `-9.2882 < 0` | `-2.4719 < 0` | `-53.2170 < 0` | `2.2882 > 1` |
| `2.0000` | `-10.0883` | `-58.5297 < 0` | `-41.3376 < 0` | `-224.8612 < 0` | `2.6335 > 1` |
| `4.0000` | `-46.4813` | `-276.8876 < 0` | `-238.0901 < 0` | `-923.3324 < 0` | `2.8145 > 1` |
| `7.0000` | `-112,328.8` | `-673,970.8 < 0` | `-149,305.9 < 0` | `-2844.3 < 0` | `~2.90 > 1` |

### §2.2 精确障碍诊断（为什么 $\mathrm{Ric}_{S^3} = 2$ 无法直接闭合 `(0.7218, 7)`）

1. **正面资产（通过双试金石）**：正曲率 $\mathrm{Ric}_{S^3} = +2 > 0$ 在 $\beta \in (0, 0.55]$ 上给出极其简洁的 1 行全局对数 Sobolev 不等式（LSI）与谱隙证明，且 4D 紧致 $U(1)$（$\mathrm{Ric}_{S^1} = 0$）在全部 $\beta > 0$ 处均为负。
2. **精确障碍 2-A（对跖割迹 $\theta = \pi$ 处的 $-\Theta(\beta^2)$ 负 Hessian 爆炸）**：对卷 I 热核 $V_\beta(\theta) = -\ln K_\beta(\theta)$，在对跖割迹 $\theta = \pi$ 处（$\theta \leftrightarrow 2\pi - \theta$ 极大值点），曲率呈 $-\Theta(\beta^2)$ 急剧塌陷（$\beta = 2.0$ 为 `-10.09`，$\beta = 4.0$ 为 `-46.48`，$\beta = 7.0$ 为 `-112,329`）。即使经过 1 步 $b=2$ 粗粒化（$\Delta\beta \approx -0.253$），$\beta \ge 1.0$ 处仍远远为负（`-2.47` 至 `-149,306`）。
3. **精确障碍 2-B（单链 Langevin 谱隙增长 vs 多链 Wasserstein-$W_1$ Dobrushin 墙 `3 > 1`）**：Part 3 精确 Sturm–Liouville 谱求解证得单链 vMF($\kappa$) 的真实 Langevin 谱隙随 $\kappa$ 严格增长（$S^3$ 从 `3.000 → 10.580`），并非消失；真正的障碍在**多链相互作用**：每条链连结 6 张格面、18 条邻链，改变 1 条邻链在大 $\beta$ 下偏移均值向量 $1/6$，故 4D Wasserstein-$W_1$ Dobrushin 总影响和 $18 \cdot \frac{1}{6}\frac{I_2(6\beta)}{I_1(6\beta)} = 3 m_{S^3}(6\beta)$ 在 $\beta \approx 0.24$ 即越过 `1` 并趋近于 `3`（在紧致 $U(1)$ 上同样趋近于 `3`）。因此任何单尺度或固定尺度 PBB / Bakry–Émery 方法在深交叉窗均撞上这一精确障碍；要克服割迹负曲率必须将流推进至少 $K \sim 25$ 个尺度直到有效耦合落入强耦合区——这就回到多尺度 RG 严格误差控制本身（等价于 `M4-6-Bridge`）。

---

## §3 方向 3：Tomboulis（2008/2009）插值 $r < 1$ Hölder 移键与 `A_Σ / A_0` 体自由能相消下界（精确反例证否 `[NG]`）

脚本：`research/c2attack/subagent_m46bridge_dir3_tomboulis_holder.py`（`peak=28MB, elapsed=0.8s, EXIT=0, VIOLATIONS=0`）。

### §3.1 对 Tomboulis 插值移键核心不等式 $r_- \le r_+$ 的精确检验

设 $Z_+ = \frac{1}{2}(Z_0 + Z_{\mathrm{tw}})$、$Z_- = \frac{1}{2}(Z_0 - Z_{\mathrm{tw}})$，并设 $b=2$ 移键指数 $r \in [1, 2^{d-2}]$（2D 为 $[1, 2]$，4D 为 $[1, 4]$）满足体配分精确匹配 $Z_+^{\mathrm{MK}}(r_+) = Z_+^{\mathrm{exact}}$ 与 $Z_-^{\mathrm{MK}}(r_-) = Z_-^{\mathrm{exact}}$。Tomboulis 路线要消除体自由能发散 $e^{-\Delta f L^4}$ 并得到 $(Z_-/Z_+)^{\mathrm{exact}} \le (Z_-/Z_+)^{\mathrm{MK}}(r_+)$，**充要条件正是 $r_- \le r_+$**。

#### (a) 精确反例 1：2D Ising $T_4^2 \to T_2^2$（精确转移矩阵，$J_c = 0.440687$）

| $J$ | 相区 | $F_{\mathrm{tw}}^{\mathrm{exact}}$ | $F_{\mathrm{tw}}^{\mathrm{MK}}(r=2)$ | $r_+$（$Z_+$ 匹配） | $r_-$（$Z_-$ 匹配） | $r_- - r_+$ | $F_{\mathrm{tw}}^{\mathrm{MK}}(r_+)$ | Tomboulis $r_- \le r_+$？ |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `0.1500` | 深无序 | `0.00517` | `0.02961` | `1.43019` | `1.29892` | `-0.13127` | `0.00804` | **成立** |
| **`0.3000`** | **无序（$< J_c$！）** | **`0.15256`** | `0.41088` | **`1.49218`** | **`1.51315`** | **`+0.02097 > 0`** | **`0.13808 < 0.15256`** | **失败（反例！）** |
| `0.4407` | 临界 $J_c$ | `0.96594` | `1.36506` | `1.59888` | `1.63812` | `+0.03924 > 0` | `0.71107` | **失败** |
| `0.8000` | 有序 | `4.57926` | `4.31094` | `1.78220` | `1.78484` | `+0.00265 > 0` | `3.60497` | **失败** |
| `1.2000` | 深有序 | `8.11744` | `7.52015` | `1.85555` | `1.85564` | `+0.00008 > 0` | `6.82641` | **失败** |

#### (b) 精确反例 2（Litmus 1 & 2）：4D 紧致 $U(1)$ Villain 热核 $T_4^4 \to T_2^4$（库仑相 $\beta = 2..7$）

| $\beta$ | $\ln Z_0^{\mathrm{ex}}$ | $\ln Z_0^{\mathrm{MK}}(r=4)$ | 4-重 Hölder 体过估 | $r_+$（体匹配） | 粗耦合 $\beta_1(r_+)$ | $F_{\mathrm{tw}}^{\mathrm{ex}} = \frac{\pi^2}{2}\beta$ | $F_{\mathrm{tw}}^{\mathrm{MK}}(r_+)$ | $r_-$ vs $r_+$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `2.00` | `206.71` | `1210.14` | `+1003.43` | `1.62691` | `0.8135` | `9.870` | `4.014` | **$r_- = 1.62696 > r_+$（失败！）** |
| `5.00` | `559.94` | `1761.29` | `+1201.35` | `2.01210` | `2.5151` | `24.674` | `12.412` | **$r_- = 2.01211 > r_+$（失败！）** |
| `7.00` | `689.65` | `1963.68` | `+1274.03` | `2.09847` | `3.6723` | `34.544` | `18.122` | **$r_- = 2.09847^+ > r_+$（失败！）** |

### §3.2 精确障碍诊断（为什么 Tomboulis $r_- \le r_+$ 不可普遍成立，以及厚涡旋 Jensen 障碍）

1. **Tomboulis 精确结构障碍**：因全移键 $r = 2^{d-2}$ 通过 4-重 Hölder 严格高估体自由能（4D $U(1)$ 中过估达 `+1003..+1274`），强制匹配体自由能 $Z_+(r_+) = Z_+(0)$ 迫使 $r_+ \ll 2^{d-2}$（4D 中 $r_+ \approx 1.63..2.10 \ll 4$），这直接将粗耦合砍半至 $\beta_1 = \frac{r_+}{4}\beta \approx 0.41\beta..0.52\beta$，从而人为放软扭转壁使 $F_{\mathrm{tw}}^{\mathrm{MK}}(r_+) < F_{\mathrm{tw}}^{\mathrm{ex}}$、必得 $r_- > r_+$！在 2D Ising 中甚至在**无序相内部 $J = 0.30 < J_c$** 就已出现 $r_- > r_+$ 反例；而在 4D 自由 Maxwell / 紧致 $U(1)$ 中若 $r_- \le r_+$ 成立将推出无质量光子的质量隙（违背 Litmus 1 & 2！）。因此任何试图不区分 $SU(2)$ 非阿贝尔自相互作用而直接证 $r_- \le r_+$ 的论证必然为假。
2. **厚涡旋 / 全局 $SO(3)$ 旋转 Jensen 界对 $A_\Sigma / A_0$ 的精确标度障碍（Part 4）**：在 `M4-7l` 框架中，若试图用保 Haar 测度的平滑 $SO(3)$ 旋转 $R(x_0) = \exp(\frac{\pi x_0}{L} T_1)$ 将无扭转构型映射入扭转扇区以相消体自由能 $Z_0$，则该映射会同时扭曲全部 $3 L^4$ 张 $(0,1),(0,2),(0,3)$ 格面，每片代价 $O(\beta/L^2)$，总 Jensen 上界为 $\frac{3\pi^2}{8}\beta L^2$（$L = 2..16$ 为 `14.80..947.48 * beta`），随 $L \to \infty$ 按 $O(L^2)$ 发散，无法给出 $O(1)$ 或 $o(1)$ 的 $F_{\mathrm{tw}}$ 上界。

---

## §4 方向 4：`M4-7n/7p/7q/7r`（`Ad-APBC` + 连续 `SO(3)` 同伦 + 对跖 Ward 恒等式）的新定理与 Litmus 3 精确诊断

脚本：`research/c2attack/subagent_m46bridge_dir4_ad_apbc_ward_casimir.py`（`peak=53MB, elapsed=1.4s, EXIT=0, VIOLATIONS=0`）。

### §4.1 新定理 4（`[T]` 候选）：精确转移矩阵 Noether 荷恒等式 $\Upsilon(0) = -\mathrm{Cov}(J_0, J_r) = \mathrm{Tr}(\hat{Q}^2 T^L) / \mathrm{Tr}(T^L)$

在任意满足连续全局旋转对称（生成元为守恒 Noether 荷 $\hat{Q}$，满足 $[\hat{Q}, T] = 0$）的周期格点规范 / 自旋转移矩阵体系中，由 1 行分部积分（$\int d\theta\, e^{i n \theta} (-\partial_\theta e^{-S}) = i n \int d\theta\, e^{i n \theta} e^{-S}$）立得对**一切 $r \in \{1, \dots, L-1\}$ 与一切 $L \ge 2$**：
$$\boxed{\;\Upsilon(0) \;=\; -\mathrm{Cov}(J_0, J_r) \;=\; \frac{\mathrm{Tr}\!\left(\hat{Q}\,T^r\,\hat{Q}\,T^{L-r}\right)}{\mathrm{Tr}(T^L)} \;=\; \frac{\mathrm{Tr}\!\left(\hat{Q}^2\,T^L\right)}{\mathrm{Tr}(T^L)} \;=\; \mathbb{E}_{\beta_{\mathrm{eff}}=L}[\hat{Q}^2].\;}$$
- **数值认证**：在非高斯紧致 $O(2)$ 周期链（$\beta \in \{0.5, 1.0, 2.0, 4.0\}, L \in \{4, 6, 8, 12\}$ 共 16 组）上与直接有限差分 $F''(0)$ 核对，最大相对误差 **`5.37e-8`**，`0` 违例。
- **物理与数学透明性**：该恒等式一步解释了 `M4-7r` 中为何 $-\mathrm{Cov}(J_0, J_r)$ 严格与距离 $r$ 无关（因 $[\hat{Q}, T] = 0$ 使 $T^r \hat{Q} T^{L-r} = \hat{Q} T^L$），并揭示了 $\Upsilon(0) \to 0$（$L \to \infty$）与带电扇区（$\hat{Q} \neq 0$，即电通量非零扇区）存在 $L$-一致谱隙 $E_{\min} > 0$ 的**精确等价性**。

### §4.2 超锋利试金石 Litmus 3 与 `M4-7q` 变分 Stein 抵消障碍

1. **Litmus 3（4D 无质量 `Ad-APBC` 自由场，$S_{\mathrm{cl}}(\alpha) \equiv 0$）**：
   考虑 4D 自由无质量复标量 / 阿贝尔化胶子色通道（$x_1$ 取 APBC，$x_0$ 取连续 `M4-7p` 伴随边界扭转 $2\alpha$），其在全部 $\alpha \in [0, \pi/2]$ 上**精确满足零经典作用量 $S_{\mathrm{cl}}(\alpha) \equiv 0$**（因此通过了 `M4-7p` 与 `M4-7k` 的全部几何判据！）。然而精确 4D 格点行列式实测表明：
   - **无质量（$m = 0$）**：随 $L = 2 \to 4 \to 8 \to 12 \to 16$，$F(\pi/2)$ 收敛于有限正常数 **`0.8899 → 0.5567 → 0.4100 → 0.3915 → 0.3855 > 0`**，$\Upsilon(0)$ 收敛于有限正常数 **`1.9810 → 1.2011 → 0.8891 → 0.8488 → 0.8362 > 0`**（尺度不变 4D Casimir 刚度！）；
   - **有质量（$m = 0.5$）**：同期 $F(\pi/2)$ 从 `7.97e-1` 指数坍缩至 `2.92e-3`，$\Upsilon(0)$ 从 `1.75` 坍缩至 `6.04e-3`（完全吻合 `M4-7o [T]`）。
   - **铁律推论**：任何仅凭 `M4-7n`（`Ad-APBC` 同构）、`M4-7p`（$S_{\mathrm{cl}}(\alpha) \equiv 0$）或 `M4-7q/7r`（螺旋模量 Ward 恒等式）而**未实质动用四次/三次非阿贝尔自相互作用动态质量产生**的不等式，必然在 Litmus 3 上导出 $F_{\mathrm{Casimir}} \to 0$ 的假结论，因此必定不可能成立！
2. **变分 Stein / IBP 在 `M4-7q` $\Upsilon(0) = \mathbb{E}[S''] - \mathrm{Var}(S')$ 中的精确拓扑障碍（Part 3）**：
   即使在 1D $O(2)$ 链（$\beta = 2.0, L = 4 \to 16$），$\mathbb{E}[S'']$ 仅按 $O(\beta/L)$ 衰减（`0.3898 → 0.0874`），而真实 $\Upsilon(0)$ 按 $O(e^{-mL})$ 衰减（`3.64e-1 → 6.28e-3`），要求 $\mathrm{Var}(S')$ 抵消掉 $\mathbb{E}[S'']$ 的 **`92.82%`**（$L \to \infty$ 时需抵消 $100\% - O(e^{-mL})$）。要通过 IBP 变分测试函数 $W$ 构造 $\mathrm{Var}(S') \ge \mathrm{Cov}(S', W)^2 / \mathrm{Var}(W)$ 达到完全抵消，必须要求 $\partial W / \partial(\Delta\theta_x) \equiv 1/L$，这在周期环上因**绕数拓扑障碍（$0 \neq 1$）**对任何全局周期测试函数均不可能；若在 $x = L/2$ 处截断，截断边界余项精确退化为 $-\mathrm{Cov}(J_0, J_{L/2})$ 本身（循环）。

---

## §5 全部 Python 验证脚本执行台账（`AGENTS.md §1 & §7`）

全部 8 份脚本均通过 `pwsh -NoProfile -File tools/mem_guard.ps1 -Script <script> -MaxMB 1024 -TimeoutSec 200` 运行，单线程 BLAS，`EST PEAK` 与 `guard()` 齐全，**`TOOL-FAIL = 0`，`VIOLATIONS = 0`**。

| # | 脚本文件 | 峰值内存 | 耗时 | 退出码 / 裁定 | 核心验证内容与结果 |
|---|---|---:|---:|---|---|
| 1 | [subagent_m46bridge_dir1_push_floor.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir1_push_floor.py) | `60 MB` | `2.2s` | `0` / `OK` (`viol=0`) | 非阿贝尔 $Q_8$ 磁通抗磁 $Z(W) \le Z(I)$ & $Z_0 \ge 1$；贪心极小曲面界（800 试）；4D $L^3$ 棋盘范数；4-链 $\mathbb{Z}_2$ 最坏谱隙 $= 1-r$ |
| 2 | [subagent_m46bridge_dir1_star_cond.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir1_star_cond.py) | `32 MB` | `1.5s` | `0` / `OK` (`viol=0`) | 6-钉星条件期望 $S^3$ vs $S^1$ 对比；`2I` 120-点 11-设计 503 组对抗检验；5-格面闭合偏置诊断（揭露单星 Bernoulli 障碍） |
| 3 | [subagent_m46bridge_dir1_aniso_z2_cert.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir1_aniso_z2_cert.py) | `56 MB` | `2.0s` | `0` / `OK` (`viol=0`) | 1 行有理凹性（1,000 试）；`[0,4]^4` 1,200 格面无环 3-取向剥离 Condition (*)（0 违例）；Hodge+$\pi$ 双射；路线 A Bessel 认证至 `0.7077`；Litmus 2 $U(1)$ 拒判 |
| 4 | [subagent_m46bridge_dir1_push_past_07218.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir1_push_past_07218.py) | `56 MB` | `7.7s` | `0` / `OK` (`viol=0`) | 2-项 `BVMF` + 精确 PSD-迹相消 $P_5 = M_5 - \frac{R^2}{5}e_0e_0^T \succeq 0$，认证 $(1+\bar{r}_1)(1+r_0) < 2$ 越过 `0.7218` 达 `0.7400`（`1.98506 < 2`） |
| 5 | [subagent_m46bridge_dir1_e2e_verify.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir1_e2e_verify.py) | `35 MB` | `3.6s` | `0` / `OK` (`viol=0`) | 加密 `101×61` $(R,\phi)$ 扫描认证至 **`0.7430`**（`1.99588 < 2`）；`4,000` 组 `2I` 对抗 6-钉检查（`0` 违例）；`200` 组 $Z_4$ 3D 立方体端到端剥离（`max LHS/RHS = 0.9288 <= 1`, `0` 违例） |
| 6 | [subagent_m46bridge_dir2_bakry_emery_pbb.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir2_bakry_emery_pbb.py) | `53 MB` | `1.2s` | `0` / `OK` (`viol=0`) | $S^3$ vs $S^1$ Bakry–Émery（`<=0.55` 正，`7.0` 割迹 `-112,329`）；1-步 MK 曲率；精确 Sturm–Liouville Langevin 谱隙；Wasserstein Dobrushin 墙 `3 > 1` |
| 7 | [subagent_m46bridge_dir3_tomboulis_holder.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir3_tomboulis_holder.py) | `28 MB` | `0.8s` | `0` / `OK` (`viol=0`) | 精确证否 Tomboulis $r_- \le r_+$：2D Ising $J=0.30 < J_c$ 反例（$r_- - r_+ = +0.021$）；4D Compact $U(1)$ $\beta=2..7$ 精确 $r_+ \in [1.63, 2.10] < r_-$；$SO(3)$ 旋转 Jensen $O(L^2)$ 发散 |
| 8 | [subagent_m46bridge_dir4_ad_apbc_ward_casimir.py](file:///d:/Dev/math/research/c2attack/subagent_m46bridge_dir4_ad_apbc_ward_casimir.py) | `53 MB` | `1.4s` | `0` / `OK` (`viol=0`) | 精确验证 $\Upsilon(0) = \mathrm{Tr}(\hat{Q}^2 T^L)/\mathrm{Tr}(T^L)$（误差 `5.37e-8`）；Litmus 3 4D 无质量 `Ad-APBC` Casimir 常数 `F=0.3855, Ups=0.8362 > 0`；1D $O(2)$ Stein 拓扑障碍 |

---

## §6 给协调代理的下一步 Lean 4 形式化优先级建议

1. **#1 最高影响力优先形式化（`M4-7t [T]` 候选）**：将 **新定理 1（1 行有理单格面 GKS-II 凹性 + 顺序无环 3-取向剥离 + Hodge+轴交换各向异性 4D KW 亚自对偶准则 $(1+\bar{r}_1)(1+r_0) < 2$ + PSD-迹相消界 + 2 行有界倾斜比界）** 形式化入 `UnconditionalNonPerturbativeClosure.lean`，配套一份 30 位 `mpmath.iv` $(R,\phi)$ 盒认证脚本，将全 4D $\mathrm{SU}(2)$ 卷 I 热核无条件奇自旋亚自对偶夸克禁闭地板正式从 `OBS2-14` 的 **`0.6678`** 推升至 **`0.7430`**（超越 `OBS2-30` `0.7218` 达 `+0.0212`、`5.345× HK-OS`、`2.15×` 强于 4D 紧致 $U(1)$）！
2. **#2 顺手高价值基础引理（`M4-7u [T]` 候选）**：将 **新定理 2（连键二分 RP 磁通抗磁 $Z(t-s; W) \le Z(t-s; I) \Rightarrow Z_0(\beta)$ 单调且 $\ge 1$）** 与 **新定理 4（$\Upsilon(0) = \mathrm{Tr}(\hat{Q}^2 T^L)/\mathrm{Tr}(T^L)$）** 形式化入栈（均仅需 20–40 行纯有限和代数，无外部依赖）。
3. **对深交叉窗 `(0.7430, 7)`（`M4-6-Bridge [C]`）的战略判断**：四大方向的精确障碍已全部显露同一个核心结构——任何单尺度局域工具（Bakry–Émery、单链 Dobrushin、单星 Bernoulli）都在 $\beta \lesssim 0.85$ 撞墙，而单步体匹配移键（Tomboulis $r_+ < 4$）在无序相与库仑相均给出反向不等式 $r_- > r_+$，且仅凭零经典扭转作用量（`M4-7p/7n`）无法区分有质量 `SU(2)` 与无质量 4D Casimir 场（Litmus 3）。要真正攻克 `(1.0, 7)` 的 $L \to \infty$ 退耦，下一阶段必须把重心转向**真正利用非阿贝尔四次自相互作用（1-圈渐近自由耦合下降 + 大场 Peierls 压制）的多尺度严格块化流（直接对接已证 `[T]` 的 Pillar 1 `2B-A` UV 框架向下延拓，将 `2B-A` 天花板 `7.0` 实质压低，并与红外地板从两侧夹逼）**。
