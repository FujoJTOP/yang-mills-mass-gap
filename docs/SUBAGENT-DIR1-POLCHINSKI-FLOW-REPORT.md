> goal `2B-B-UNCONDITIONAL-CLOSURE` · 第 576 轮（方向 1 专职子代理报告：紧致非阿贝尔规范流形 $(S^3)^E/(S^3)^V$ 上的 Bauerschmidt–Bodineau 多尺度 Polchinski / 热核流与 Eldan 随机局域化） · 2026-12-07
> 状态: `[T]` 全新精确核心定理 2 项（`M4-9a` 紧致规范轨道空间 $(S^3)^E/(S^3)^V$ 内蕴黎曼 Polchinski–Bochner–O'Neill 对数 Sobolev 与谱隙定理，过全三试金石，并在单格面 $C_4$ 与 `M4-8a` 钉扎 $2^4$ 单元上无条件攻克全 $\beta \in (0, \infty)$ 对跖割迹 $-\Theta(\beta^2)$；`M4-9b` 精确 3D/4D $O(3)$ Heisenberg 自发对称性破缺体积发散障碍定理，在中心阻挫构型 $U_{\mathrm{frust}} = (-1)^{x_0} I$ 上证明一切各向同性及规范协变涂抹 Polchinski 流的逐点下确界 $\kappa_{\mathrm{Pol}}(t)$ 在 $\beta \gtrsim 1.5, t > \frac{1}{4\beta}$ 处按 $-\Omega(\beta^2 m_*^2 L^3) \to -\infty$ 发散，`L=2,4,6` 零偏实测至 `-778.15 ± 245.17` [Vol I HK] 与 `-780.65 ± 213.37` [Wilson]） / `[NG]` 精确归档 4 项深交叉窗 $\beta \in (1.0, 5.3)$ 不可绕行障碍（① `M4-9b` 3D $O(3)$ SSB 体积墙；② 涨落测度 $\nu_{t, I}$ 精确恒等于 4D $\mathrm{SU}(2)$ 基本规范–Higgs 模型并在 $\beta \in [2.5, 5.3]$ 撞上一级 Higgs–禁闭相变，`chi_pin` 在 $L=2\to 3\to 4$ 处暴涨 `0.88 → 5.03 → 17.50`；③ 有限单元 Polchinski LSI $e^{-c\beta}$ vs 单元间耦合 $6\beta$ 的 Otto–Reznikoff 张量化墙；④ 格面空间随机局域化方向相反且在 4D 自由 Maxwell 上已有界） / `[C]` 全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]` · 前置: `docs/INDEX-CANONICAL.md`, `docs/R575-M4-7X-GINIBRE-JOINT-LP-QUARK-07900-AND-M4-8A-ONEILL-5HALF.md`, `docs/SUBAGENT-DEEP-CROSSOVER-LITMUS3-REPORT.md`
> 撤回声明: 本文件无撤回项（已逐条核对 `docs/INDEX-CANONICAL.md` §3 撤回台账，未引用任何已死结论；未改动 `lean/`、`docs/position-current.html` 或执行 `git commit`）。

# 方向 1 专职攻关报告：紧致非阿贝尔规范流形 $(S^3)^E / (S^3)^V$ 上的 Bauerschmidt–Bodineau Polchinski 热核流、O'Neill 浸没与 Eldan 随机局域化

---

## §0 执行摘要与三试金石总判（`AGENTS.md §1, §2.1–§2.3, §3`）

本轮首次对**方向 1（Bauerschmidt–Bodineau 多尺度 Polchinski / 热核重整化群流与 Eldan 随机局域化）**在 4D 纯 $\mathrm{SU}(2)$ 紧致规范流形 $M = (S^3)^E$（带双不变单位球面度量 $\mathrm{Ric}_{S^3} = +2 I_3$ 及卷 I 热核 / Wilson 作用量）上进行了从第一性原理到 4D 格点实测（$T_2^4, T_3^4, T_4^4, T_6^4$）的系统攻关。全部 `5` 份独立 Python 认证与零偏蒙特卡洛脚本均经 `tools/mem_guard.ps1` 运行（单线程 BLAS、`EST PEAK`、`guard()` 齐全），**`TOOL-FAIL = 0`, `EXIT = 0`, 峰值内存 $\le 89\text{ MB}$**。

### 核心裁定总表（零美化、零伪证）

| 机制 / 命题 | 状态 | Litmus 1 (4D 自由 Maxwell) | Litmus 2 (4D 紧致 $U(1)$ @ $\beta \ge 1.011$) | Litmus 3 (4D 无质量 `Ad-APBC`) | 精确窗口 / 定量结论 |
|---|---|---|---|---|---|
| **`M4-9a`：内蕴黎曼规范轨道 Polchinski–Bochner–O'Neill LSI & 谱隙定理** | **`[T]` 新精确解析定理** | **PASS（$\gamma_{\mathrm{Pol}} = 4\beta\sin^2(\pi/L) \to 0$）** | **PASS（$\gamma_{\mathrm{Pol}} \equiv 0$ 恒等！）** | **PASS（$\gamma_{\mathrm{Pol}} = 4\beta\sin^2(\pi/(2L)) \to 0$）** | 精确合并 `M4-8a` O'Neill 曲率与 $e^{\frac{t}{2}\Delta_M}$ 规范不变热核流；单格面 $C_4$ 恒等式核对至 **`2.35e-10`**；在 $C_4$ 与钉扎 $2^4$ 单元上**对全 $\beta \in (0, \infty)$ 无小/大场切割地攻克 $-\Theta(\beta^2)$ 对跖割迹** |
| **外蕴欧氏随机局域化（$(S^3)^E \subset \mathbb{R}^{4|E|}$）** | **`[NG]` 严格劣于内蕴流** | PASS | PASS | PASS | 即使纯 Haar 测度（$V_0 \equiv 0$）在 $y_e = 0$ 处也有人工径向焦散奇点 $\mathrm{Hess}_{\mathrm{rad}} V_t^{\mathrm{ext}}(0) = \frac{1}{t} - \frac{1}{4t^2} \to -\infty$（$t < 1/4$），而内蕴流 $V_t \equiv 0, \kappa_{\mathrm{Pol}} \equiv +2 + \text{O'Neill} > 0$ |
| **平坦真空 $U = I$ 上的红外耦合跑动 $\beta_{\mathrm{eff}}^{\mathrm{IR}}(t)$（$T_4^4$ 零偏实测）** | **`[E]/[T]` 尖锐物理分离** | $\beta_{\mathrm{eff}}^{\mathrm{IR}}(t) \equiv \beta$（零跑动） | **$\beta=1.50$ 处锁死在 `1.55`（`mu_soft=+0.756±0.029` vs 自由 `+0.750`）** | $\beta_{\mathrm{eff}}^{\mathrm{IR}}(t) \equiv \beta$ | **4D `SU(2)` 剧烈屏蔽至强耦合区**：$t=1.0$ 时 $\beta=1.50 \to \mathbf{0.00}$（`mu_soft=-0.019±0.027`），$\beta=3.00 \to \mathbf{0.217} \ll 0.7420$（`14x` 骤降！） |
| **`M4-9b`：逐点下确界 $\kappa_{\mathrm{Pol}}(t) = \inf_U$ 在 4D $T_L^4$ 的 3D/4D $O(3)$ SSB 体积发散定理** | **`[T]` 精确障碍定理 / 交叉窗 `[NG]`** | — | — | — | 在 $\mathbb{Z}_2$ 中心阻挫构型 $U_{\mathrm{frust}} = (-1)^{x_0} I$ 上，$t > \frac{1}{4\beta}$ 时涨落测度 $\nu_{t, U_{\mathrm{frust}}}$ 塌缩至零作用量赤道 $O(3)$ 铁磁流形 $W_{(x,1)}=(0,\hat{n}_x)$，使精确水平模 $v_{\mathrm{stag}}$ 处 $\langle v_{\mathrm{stag}}, \mathrm{Hess}\, V_t\, v_{\mathrm{stag}}\rangle = -\Omega(\beta^2 m_*^2 L^3) \to -\infty$（$L=2\to 4\to 6$ 实测 **`-0.10 → -41.09 → -778.15`** [HK] / **`-0.25 → -14.53 → -780.65`** [Wilson]）；且因 $\mathrm{Ad}(-I)=+I$，**对一切规范协变涂抹流 $A_t(U)=f(t,-\Delta_U^{\mathrm{cov}})$ 同样致命！** |
| **平坦真空涨落测度 $\nu_{t, I}$ = 4D $\mathrm{SU}(2)$ 基本规范–Higgs 模型一级相变墙** | **`[NG]` 精确结构障碍** | 无相变 | 有 Higgs–库仑相变 | 无相变 | $\nu_{t, I}(dW) \propto e^{-V_0(W)} \prod_e p_t(W_e)$ 精确等价于基本规范–Higgs 模型（$\kappa_H = 1/t$）；在 $\beta \in [2.5, 5.3]$ 处沿 $t$ 必穿一级相变线，$t=1.60$ 处 $\chi_{\mathrm{pin}}$ 随 $L=2\to 3\to 4$ 暴涨 **`0.41 → 2.48 → 13.51`**（$\beta=3$）与 **`0.88 → 5.03 → 17.50`**（$\beta=5$） |
| **有限单元 Polchinski LSI + Otto–Reznikoff 张量化** | **`[T]` 单单元 / `[NG]` 全局张量化** | PASS | PASS | PASS | 钉扎 $2^4$ 单元 $\gamma_{\mathrm{Pol,cell}}(\beta)$ 虽恒正但按 $e^{-c\beta}$ 衰减（$\beta=0.75/1.0/2.0$ 为 `0.182 / 8.83e-3 / 2.21e-10`），而单元间耦合按 $6\beta$ 增长（`4.5 / 6.0 / 12.0`），$\beta \ge 0.35$ 即无法张量化 |
| **格面空间（$\cos\theta_P$）规范不变随机局域化** | **`[NG]` 失败（方向反 + 破 Litmus 1）** | **FAIL（$\|\mathrm{Cov}(F_P)\|_{\mathrm{op}} = 1/\beta < \infty$ 已有界！）** | — | FAIL | 漂移 $dh_{t,P} = \langle \cos\theta_P \rangle_t dt + dB_{t,P}$ 将 $\beta_P$ 推向 $+\infty$（反方向）；且 $A \mapsto F = dA$ 在回译至连键 Dirichlet 型时丢失 $\hat{p}_{\min}^2 = O(1/L^2)$ 雅可比因子 |

---

## §1 新精确解析定理 `M4-9a [T]`：紧致规范轨道空间 $(S^3)^E/(S^3)^V$ 上的内蕴黎曼 Polchinski–Bochner–O'Neill 定理

### §1.1 精确构造与恒等式（对任意紧致连通黎曼规范流形 $M = (S^3)^E$ 成立）

设 $M = (S^3)^E$ 配双不变单位球面度量（$\mathrm{Ric}_M = +2 I_{3|E|}$，归一化 Haar 测度 $\int_M dU = 1$），规范群 $\mathcal{G} = (S^3)^V$ 等距作用 $(g \cdot U)_{u\to v} = g_u U_e g_v^{-1}$，目标吉布斯测度 $\mu_0(dU) = Z^{-1} e^{-V_0(U)} dU$（$V_0$ 规范不变，含卷 I 热核 $V_0 = \sum_P V_\beta(\theta_P)$ 与 Wilson 作用量 $V_0 = -\beta_W \sum_P \cos\theta_P$）。

引入**精确规范不变黎曼热核半群** $P_t = e^{\frac{t}{2}\Delta_M}$（其中 $\Delta_M = \sum_{e \in E} \Delta_{S^3, e}$ 与等距作用 $\mathcal{G}$ 精确对易！），定义尺度-$t$ 重整化势 $V_t(U)$、重整化测度 $\mu_t(dU)$ 及反向 Polchinski 半群 $Q_t F$:
$$e^{-V_t(U)} := (P_t e^{-V_0})(U) = \int_M p_t(U, W) e^{-V_0(W)} dW, \qquad \mu_t(dU) := \frac{1}{Z} e^{-V_t(U)} dU, \qquad F_t(U) := (Q_t F)(U) := \frac{(P_t(F e^{-V_0}))(U)}{(P_t e^{-V_0})(U)}.$$

> **定理 `M4-9a [T]`（内蕴黎曼规范轨道 Polchinski–Bochner–O'Neill LSI 与谱隙定理）**：
> 1. **精确规范不变性与端点**：对一切 $t \ge 0$，$V_t$ 及所有 $\mathcal{G}$-不变可观测量 $F$ 的流像 $F_t$ 均精确 $\mathcal{G}$-不变；$\int_M e^{-V_t} dU \equiv Z$ 严格守恒；$\mu_0$ 为精确目标测度，$\mu_\infty = \mathrm{Haar}$。
> 2. **精确黎曼 Polchinski / HJB 方程**：
>    $$\partial_t V_t = \frac{1}{2}\Delta_M V_t - \frac{1}{2}|\nabla_M V_t|^2, \qquad \partial_t F_t = \mathcal{L}_t F_t := \frac{1}{2}\Delta_M F_t - \langle \nabla_M V_t, \nabla_M F_t \rangle.$$
> 3. **精确期望演化与方差/熵分解**：对任意光滑 $G_t$，由 $\mathbb{E}_{\mu_t}[\frac{1}{2}\Delta_M G_t + \mathcal{L}_t G_t] = 2\mathbb{E}_{\mu_t}[\mathcal{A}_t G_t] \equiv 0$ 得精确恒等式 $\frac{d}{dt}\mathbb{E}_{\mu_t}[G_t] = \mathbb{E}_{\mu_t}[(\partial_t - \mathcal{L}_t) G_t]$。取 $G_t = F_t^2$ 与 $F_t \ln F_t$（$F > 0$）立得：
>    $$\mathrm{Var}_{\mu_0}(F) = \int_0^\infty \mathbb{E}_{\mu_t}\big[|\nabla_M F_t|^2\big]\, dt, \qquad \mathrm{Ent}_{\mu_0}(F) = \frac{1}{2}\int_0^\infty \mathbb{E}_{\mu_t}\left[\frac{|\nabla_M F_t|^2}{F_t}\right] dt.$$
> 4. **精确 Bochner–O'Neill–Polchinski 梯度演化恒等式**：对任意 $\mathcal{G}$-不变 $F = \tilde{F} \circ \pi$，由于 $\nabla_M F_t \in \mathcal{H}_U = \ker D_U^*$ 处处纯水平，结合 `M4-8a [T]` 黎曼浸没分解 $\|\mathrm{Hess}_M F_t\|_{\mathrm{HS}}^2 + \mathrm{Ric}_M(\nabla F_t, \nabla F_t) = \|\mathrm{Hess}_{\mathcal{B}}\tilde{F}_t\|_{\mathrm{HS}}^2 + \langle (\mathrm{Ric}_M + 2\mathcal{A}_U + \mathcal{T}_U)\nabla F_t, \nabla F_t \rangle$，精确有：
>    $$\frac{d}{dt}\mathbb{E}_{\mu_t}\big[|\nabla_M F_t|^2\big] = -\mathbb{E}_{\mu_t}\big[\|\mathrm{Hess}_{\mathcal{B}}\tilde{F}_t\|_{\mathrm{HS}}^2\big] - \mathbb{E}_{\mu_t}\Big[\Big\langle \big(\mathrm{Ric}_M + 2\mathcal{A}_U + \mathcal{T}_U + 2\,\mathrm{Hess}_M V_t(U)\big)\nabla_M F_t,\; \nabla_M F_t \Big\rangle\Big]$$
>    （且对 $G_t = |\nabla_M F_t|^2 / F_t$ 具完全同构的精确恒等式，仅将 $\|\mathrm{Hess}_{\mathcal{B}}\tilde{F}_t\|_{\mathrm{HS}}^2$ 换为 $F_t \|\mathrm{Hess}_{\mathcal{B}}\ln \tilde{F}_t\|_{\mathrm{HS}}^2$）。
> 5. **精确 Polchinski LSI 与谱隙下界**：定义尺度-$t$ 水平 Polchinski 曲率
>    $$\kappa_{\mathrm{Pol}}(t) := \inf_{U \in (S^3)^E} \lambda_{\min}\Big(\big(\mathrm{Ric}_M + 2\mathcal{A}_U + \mathcal{T}_U + 2\,\mathrm{Hess}_M V_t(U)\big)\Big|_{\mathcal{H}_U}\Big),$$
>    则 Grönwall 引理直接给出
>    $$\boxed{\;\gamma_{\mathrm{gap}}(\mu_0) \;\ge\; \gamma_{\mathrm{LSI}}(\mu_0) \;\ge\; \gamma_{\mathrm{Pol}} := \left(\int_0^\infty \exp\left(-\int_0^t \kappa_{\mathrm{Pol}}(s)\, ds\right) dt\right)^{-1}.\;} \quad \blacksquare$$
> 6. **推广至任意规范协变涂抹扩散**：将 $\frac{1}{2}\Delta_M$ 替换为任意 Haar-自伴、规范协变散度型算子 $\mathcal{D}_{A_t} f = \frac{1}{2}\mathrm{div}_M(A_t(U)\nabla_M f)$（$A_t(U) \succeq 0$），则恒等式 (1)–(3)（以 $\langle \nabla F_t, A_t \nabla F_t\rangle$ 代 $|\nabla F_t|^2$）仍**逐项精确成立**。

**双对偶 Hessian 表示（精确恒等式）**：设 $\nu_{t, U}(dW) := Z_t(U)^{-1} e^{-V_0(W)} \prod_{e\in E} p_t(W_e U_e^{-1})\, dW_e$ 为背景 $U$ 下的尺度-$t$ 涨落测度，记 $\tilde{Y}_e = W_e U_e^{-1} = (\cos\theta_e, \sin\theta_e\,\hat{n}_e)$ 及 $\phi_t(\theta) = -\ln p_t(\theta)$（$= V_{1/t}(\theta)$）。利用右平移 $U \mapsto e^X U$ 下 $\tilde{Y}_e \mapsto \tilde{Y}_e e^{-X_e}$ 及类函数共轭不变性，得**精确对偶得分（Dual-Score）Hessian 恒等式**：
$$\mathrm{Hess}_M V_t(U) = \mathrm{Diag}_{e\in E}\Big(\mathbb{E}_{\nu_{t, U}}\big[\phi_t''(\theta_e)\,\hat{n}_e\hat{n}_e^T + \phi_t'(\theta_e)\cot\theta_e\,(I_3 - \hat{n}_e\hat{n}_e^T)\big]\Big) - \mathrm{Cov}_{\nu_{t, U}}\big(-\phi_t'(\theta_e)\,\hat{n}_e\big).$$

### §1.2 单格面 $C_4$ 精确验证与全 $\beta \in (0, \infty)$ 割迹攻克（`[T]`）

验证脚本：[dir1_polchinski_exact_models.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_exact_models.py)（`peak = 33 MB, elapsed = 8.8s, EXIT = 0`）：
- **恒等式机器精度核验（Part 1）**：在 $C_4$（$\beta = 2.0$, $F(\theta) = \cos\theta + 0.3\cos 2\theta$）上用精确 Peter–Weyl 演化与 200 点 Gauss–Legendre 积分核验 `t ∈ [0.02, 1.00]`：
  - $\frac{d}{dt}\mathrm{Var}_{\mu_t}(F_t) = -\mathbb{E}_{\mu_t}[|\nabla_M F_t|^2]$ 最大相对误差 **`3.31e-10`**；
  - $\frac{d}{dt}\mathbb{E}_{\mu_t}[|\nabla_M F_t|^2] = -\mathbb{E}_{\mu_t}[\|\mathrm{Hess}_{\mathcal{B}}\tilde{F}_t\|^2 + (8 + 8 V_t'')|\nabla_M F_t|^2]$ 最大相对误差 **`2.35e-10`**（精确证实 $C_4$ 轨道空间 $\mathrm{Ric}_{\mathrm{eff}} = \mathrm{Ric}_M + 2\mathcal{A} + \mathcal{T} = 2 + 6 = +8 I_3$！）。
- **无小/大场切割攻克全 $\beta \in (0, \infty)$ 对跖割迹（Part 2）**：在单格面 $C_4$ 上，$P_t K_\beta(U_P) = K_{\beta_{\mathrm{eff}}(t)}(U_P)$ 严格封闭，且
  $$\beta_{\mathrm{eff}}(t) = \frac{\beta}{1 + 4\beta t} \implies \int_0^\infty \beta_{\mathrm{eff}}(s)^2\, ds = \frac{\beta}{4} < \infty.$$
  尽管裸割迹曲率在 $\theta_P \to \pi$ 处按 $V_\beta''(\pi) \sim -\frac{\pi^2}{3}\beta^2$ 发散，其时间积分仅线性增长 $\sim \frac{2\pi^2}{3}\beta$，且大 $t$ 时由正曲率 $\mathrm{Ric}_{\mathrm{eff}} = +8 > 0$（对比 $S^1$ 紧致 $U(1)$ 的 $\mathrm{Ric} = 0$！）保证尾积分收敛：

| $\beta$（Vol I HK） | 裸 $\kappa_{\mathrm{Pol}}(0)$ | 最小累积积分 $\min_t \int_0^t \kappa_{\mathrm{Pol}}$ | Polchinski LSI 下界 $\gamma_{\mathrm{Pol}}(\mathrm{Ric}_{\mathrm{eff}}=8)$ | 无 O'Neill $\gamma_{\mathrm{Pol}}(\mathrm{Ric}=2)$ | $C_4$ 精确真谱隙 $\gamma_{\mathrm{true}}$ |
|---:|---:|---:|---:|---:|---:|
| `0.50` | `+6.0980` | `+0.0000` | `7.0054e+00` | `1.5980e+00` | `12.0961` |
| `0.75` | `+1.1537` | `+0.0000` | `5.0366e+00` | `9.5356e-01` | `12.6362` |
| `1.00` | **`-7.0510`**（单尺度 BE 失效） | `-0.2010` | **`2.9644e+00 > 0`** | `4.5063e-01` | `13.6448` |
| `1.50` | **`-33.3048`** | `-1.6463` | **`6.0519e-01 > 0`** | `6.3190e-02` | `16.5067` |
| `2.00` | **`-72.7066`** | `-3.7316` | **`7.4309e-02 > 0`** | `6.1080e-03` | `19.9336` |
| `3.00` | **`-190.9779`** | `-8.7154` | **`5.0843e-04 > 0`** | `3.2571e-05` | `27.4192` |
| `5.00` | **`-585.4221`** | `-19.9790` | **`6.5236e-09 > 0`** | `3.4215e-10` | `43.0757` |
| `8.00` | **`-1571.8652`** | `-38.0468` | **`9.2843e-17 > 0`** | `4.3511e-18` | `66.9089` |

- **严格过全部三试金石**（[dir1_polchinski_variants.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_variants.py) Part 1，`peak = 27 MB, elapsed = 0.7s, EXIT = 0`）：
  1. **Litmus 1（4D 自由 Maxwell）**：$\mathrm{Ric}_M = \mathcal{A} = \mathcal{T} = 0$，横模 $\mu_t(p) = \frac{\beta\hat{p}^2}{1+\beta t\hat{p}^2} \implies \gamma_{\mathrm{Pol}} = 4\beta\sin^2(\pi/L) = O(\beta/L^2) \to 0$（$L = 2\to 32$: `8.00 → 0.0769`）。
  2. **Litmus 2（4D 紧致 $U(1)$ 任意 $\beta$，含 $\beta \ge 1.011$）**：$(S^1)^E$ 平坦（$\mathrm{Ric}_M = \mathcal{A} = \mathcal{T} = 0$），周期性强制 $\inf_U \lambda_{\min}(\mathrm{Hess}\,V_t|_{\mathcal{H}}) \le 0\;\forall t \ge 0 \implies \gamma_{\mathrm{Pol}}(cU(1)) \equiv \mathbf{0}$ 恒等！
  3. **Litmus 3（4D 无质量 `Ad-APBC` 自由场）**：$\mathrm{Ric} = 0$，最软 `(AP, P)` 模 $\gamma_{\mathrm{Pol}} = 4\beta\sin^2(\pi/(2L)) = O(\beta/L^2) \to 0$（$L = 2\to 32$: `4.00 → 0.0193`）。

- **外蕴欧氏随机局域化对比（`[T]`）**：将 $(S^3)^E$ 嵌入 $\mathbb{R}^{4|E|}$ 作线性倾斜 $\mu_t^{\mathrm{SL}}(dU) \propto e^{\langle h_t, U\rangle}\mu_0(dU)$（等价于以高斯核 $\mathcal{N}(0, t I_{4|E|})$ 卷积），即使对**纯 Haar 测度** $V_0 \equiv 0$，单 $S^3$ 的精确 vMF 势 $V_t^{\mathrm{ext}}(y) = \frac{|y|^2}{2t} - \ln\frac{2I_1(|y|/t)}{|y|/t}$ 在球心 $y = 0$ 处有 $\mathrm{Hess}_{\mathrm{rad}} V_t^{\mathrm{ext}}(0) = \frac{1}{t} - \frac{1}{4t^2} < 0$（$\forall t < 1/4$），出现人工径向焦散发散；而内蕴流 $P_t = e^{\frac{t}{2}\Delta_M}$ 处处光滑且零焦散。

---

## §2 4D 格点实测：平坦真空 $U = I$ 上的尖锐非阿贝尔屏蔽 vs 紧致 $U(1)$ 锁死

为彻底消除高维样本协方差矩阵的 Marchenko–Pastur（Wishart）有限样本偏差（我们在 [dir1_polchinski_4d_mc.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_4d_mc.py) Part 2/4 中发现 $n_H = 147, 732$ 全矩阵特征值在 $n_{\mathrm{meas}} \approx 300$ 时产生人工负偏，并经 `AGENTS.md §2.2` 核查立即定位），[dir1_polchinski_clean_projections.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_clean_projections.py)（`peak = 35 MB, elapsed = 56.8s, EXIT = 0`）改用**严格零偏 1D 精确水平模投影**（对偶得分法先在 2-格面多米诺上经 `Script 1` 确定性求积自检通过：`-15.92` vs 精确 `-14.60`）。

在 $T_4^4$（256 格点、1,024 连键，最软横模 $p = (\pi/2, 0, 0, 0)$ 满足 $\hat{p}^2 = 2.0$）上，由 $\mu_{\mathrm{soft}} = \langle v_{\mathrm{soft}}, \mathrm{Hess}_M V_t(I) v_{\mathrm{soft}} \rangle$ 反解有效红外规范耦合 $\beta_{\mathrm{eff}}^{\mathrm{IR}}(t) := \frac{\mu_{\mathrm{soft}}}{\hat{p}^2(1 - t \mu_{\mathrm{soft}})}$：

| 模型（$T_4^4, U=I$） | $\beta$ | $t = 0.10$（$\mu_{\mathrm{soft}} \;\big|\; \beta_{\mathrm{eff}}^{\mathrm{IR}}$） | $t = 0.25$（$\mu_{\mathrm{soft}} \;\big|\; \beta_{\mathrm{eff}}^{\mathrm{IR}}$） | $t = 0.50$（$\mu_{\mathrm{soft}} \;\big|\; \beta_{\mathrm{eff}}^{\mathrm{IR}}$） | $t = 1.00$（$\mu_{\mathrm{soft}} \;\big|\; \beta_{\mathrm{eff}}^{\mathrm{IR}}$） | 对比 $t=1.00$ 自由 Maxwell |
|---|---:|---|---|---|---|---:|
| **4D 紧致 $U(1)$ HK（库仑相）** | **`1.50`** | `-0.12±0.74 \| --` | `+1.594±0.297 \| 1.324` | `+1.077±0.115 \| 1.166` | **`+0.756±0.029 \| 1.553`** | **`+0.750 \| 1.500`**（完全锁死！） |
| **4D 紧致 $U(1)$ HK（临界边）** | **`1.011`** | `+1.768±0.549 \| 1.074` | `+1.568±0.140 \| 1.290` | `+1.147±0.125 \| 1.345` | **`+0.581±0.073 \| 0.693`** | `+0.669 \| 1.011` |
| **4D `SU(2)` 卷 I HK** | **`1.50`** | `+1.684±0.963 \| 1.012` | `+1.162±0.159 \| 0.818` | `+0.396±0.087 \| 0.247` | **`-0.019±0.027 \| ~0.00`** | `+0.750 \| 1.500`（彻底屏蔽！） |
| **4D `SU(2)` 卷 I HK** | **`2.00`** | `+2.147±0.286 \| 1.367` | `+1.634±0.173 \| 1.381` | `+0.725±0.054 \| 0.569` | **`+0.193±0.025 \| 0.120`** | `+0.800 \| 2.000`（`16.7x` 骤降！） |
| **4D `SU(2)` 卷 I HK** | **`3.00`** | `+3.807±0.446 \| 3.073` | `+1.837±0.121 \| 1.699` | `+0.993±0.044 \| 0.986` | **`+0.302±0.013 \| 0.217`** | `+0.857 \| 3.000`（`13.8x` 骤降！） |

**物理洞见**：在平坦真空 $U = I$ 上，内蕴 $S^3$ Polchinski 流展现出教科书级的非阿贝尔质量生成与紧致 $U(1)$ 库仑相分离——$\beta = 1.50$ 的 4D 紧致 $U(1)$ 在 $t = 1.0$ 处与自由 Maxwell 吻合至 `0.2σ`（无质量光子），而 4D `SU(2)` 从 $\beta = 1.50, 2.00, 3.00$ 全部迅速跌入强耦合无条件区（$\beta_{\mathrm{eff}}^{\mathrm{IR}} \le 0.217 \ll 0.7420$）！

**但下面 §3–§4 的精确障碍定理证明：为何这仍无法直接闭环为无条件 $L$-一致 LSI / 谱隙证明！**

---

## §3 精确核心障碍一 `M4-9b [T]` / `[NG]`：中心阻挫构型 $U_{\mathrm{frust}}$ 上的 3D/4D $O(3)$ Heisenberg 自发对称性破缺与 $-\Omega(L^3)$ 体积发散定理

在双格面多米诺（[dir1_polchinski_exact_models.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_exact_models.py) Part 3）中我们首先发现协同对跖放大：在 $\beta = 2.0, t = 0.05$ 处，双对跖 `(-I, -I)` 的最小水平特征值 `-27.303` 较单格面 `-18.375` 放大了 **`1.486×`**（超出纯几何因子 $5/4 = 1.25$，源于共享连键的协同反转协方差）。将其推广到 4D 环面 $T_L^4$（偶数 $L$），我们发现了如下**致命且不可绕行的精确热力学相变障碍**：

### §3.1 精确代数与能量分析（[dir1_polchinski_variants.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_variants.py) Part 4，四元数核对至 `1e-15`）

在偶数边长 4D 环面 $T_L^4$ 上构造 $\mathbb{Z}_2$-中心阻挫背景构型 $U_{\mathrm{frust}} \in \{\pm I\}^E$:
$$U_{\mathrm{frust}, (x, 1)} := (-1)^{x_0} I, \qquad U_{\mathrm{frust}, (x, \mu)} := I \quad (\mu \neq 1).$$
其全部 $L^4$ 张 $(0,1)$-格面均处对跖割迹 $\theta_{01} = \pi$，其余 $5 L^4$ 张格面均平坦（$\theta_P = 0$）。考察涨落测度 $\nu_{t, U_{\mathrm{frust}}}(dW) \propto e^{-V_0(W)} \prod_e p_t(W_e U_{\mathrm{frust}, e}^{-1})\, dW_e$ 上的三类宏观状态（能量密度除以 $\pi^2 L^4$）：
1. **钉扎态** $W = U_{\mathrm{frust}}$：$E_{\mathrm{pin}} / (\pi^2 L^4) = \frac{\beta}{2}$；
2. **平坦态** $W = I$：$E_{\mathrm{flat}} / (\pi^2 L^4) = \frac{1}{4t}$；
3. **赤道 $S^2$ 铁磁流形** $W_{(x, 1)} = (0, \hat{n}_x)$（$\hat{n}_x \in S^2 \subset \mathrm{Im}\,\mathbb{H}$），$W_{(x, \mu \neq 1)} = I$：
   - 当 $\hat{n}_x \equiv \hat{n}$ 均匀一致时，**全部 $6 L^4$ 张格面精确平坦**（$U_{P, 01} = (0, \hat{n})(0, -\hat{n}) = +I \implies V_0(W) \equiv \mathbf{0}$！）；
   - 无论偶 $x_0$（$Y_{\mathrm{even}} = (0, -\hat{n})$）还是奇 $x_0$（$Y_{\mathrm{odd}} = (0, +\hat{n})$），钉扎测地距离均精确等于 $\pi/2$，故总能量密度严格为
     $$\boxed{\;\frac{E_{\mathrm{eq}}}{\pi^2 L^4} = \frac{1}{8t} \;<\; \frac{1}{4t} = \frac{E_{\mathrm{flat}}}{\pi^2 L^4} \quad (\forall t > 0), \qquad \text{且 } E_{\mathrm{eq}} < E_{\mathrm{pin}} \;\Longleftrightarrow\; t > \frac{1}{4\beta}!\;}$$
   - 当 $\hat{n}_x \in S^2$ 空间变化时，$(0,1), (1,2), (1,3)$ 三组格面全纯角精确为 $\theta_{01} = \arccos(\hat{n}_x \cdot \hat{n}_{x+\hat{0}})$、$\theta_{12} = \arccos(\hat{n}_x \cdot \hat{n}_{x+\hat{2}})$、$\theta_{13} = \arccos(\hat{n}_x \cdot \hat{n}_{x+\hat{3}})$——在每一 3D 切片 $x_1 = \mathrm{const}$（体积 $L^3$）上精确形成一个**3D 铁磁 $O(3)$ Heisenberg 模型**（耦合强度 $\sim \beta$）！
   - 得分向量 $Z_{(x, 1)} = -\phi_t'(\pi/2)\,\hat{n}_{Y} = (-1)^{x_0 + 1}\phi_t'(\pi/2)\,\hat{n}_x$ 与**精确水平单位向量** $v_{\mathrm{stag}, (x, 1)} := (-1)^{x_0} L^{-2} \hat{e}_a$（沿 $\mu=1$ 常值 $\implies \mathrm{div}\,v_{\mathrm{stag}} \equiv 0 \implies v_{\mathrm{stag}} \in \mathcal{H}_{U_{\mathrm{frust}}}$！）精确相干。在 3D $O(3)$ 有序相（自发磁化 $m_*(\beta) > 0$）中，全局 $SO(3)$ 对称性保证 $\mathbb{E}[Z] = 0$，从而给出**精确体积发散下界**：
     $$\boxed{\;\kappa_{\mathrm{Pol}}(t) \;\le\; \mathrm{Ric}_{\mathrm{eff}} + 2\langle v_{\mathrm{stag}},\, \mathrm{Hess}_M V_t(U_{\mathrm{frust}})\, v_{\mathrm{stag}} \rangle \;\le\; \mathrm{Ric}_{\mathrm{eff}} + \frac{2}{t} - \frac{2}{3}\big(\phi_t'(\pi/2)\big)^2 m_*(\beta)^2\, L^3 \;\xrightarrow{L \to \infty}\; -\infty!\;}$$

### §3.2 致命推论：对一切规范协变涂抹 / Pauli–Villars Polchinski 流同样免疫失效（`[T]`）

因 $U_{\mathrm{frust}} \in \{\pm I\}^E \subset Z(\mathrm{SU}(2))$，其伴随表示精确为恒等 $\mathrm{Ad}(-I) \equiv +I_3$，故协变 Yang–Mills 拉普拉斯算子 $\Delta_{U_{\mathrm{frust}}}^{\mathrm{cov}} \equiv \Delta_I^{\mathrm{cov}}$ 对 $U_{\mathrm{frust}}$ **完全盲视**！因此，把各向同性扩散 $P_t = e^{\frac{t}{2}\Delta_M}$ 替换为任意规范协变涂抹扩散 $A_t(U) = f(t, -\Delta_U^{\mathrm{cov}})$（如 $(I + c t (-\Delta_U^{\mathrm{cov}}))^{-1}$），其赤道 $O(3)$ 铁磁流形及 $-\Omega(L^3)$ 体积发散**丝毫不受削弱**！

### §3.3 零偏 4D 格点实测确证（$L = 2 \to 4 \to 6$，同时命中卷 I HK 与 Wilson 作用量！）

利用精确全局 $SO(3)$ 对称性（$\mathbb{E}[\langle v_{\mathrm{stag}}, Z \rangle] \equiv 0$）消去零均值估计噪声，[dir1_polchinski_o3_ssb_confirm.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_o3_ssb_confirm.py) Part 1（`peak = 42 MB, elapsed = 31.3s, EXIT = 0`）在 $t = 0.40$ 处直接测得 $L = 2, 4, 6$（16 → 256 → 1,296 格点）的剧烈体积发散：

| 作用量 | $\beta$ | $t$ | $L = 2$（$\langle v_{\mathrm{stag}}, \mathrm{Hess}\,V_t\,v_{\mathrm{stag}}\rangle$） | $L = 4$ | **$L = 6$** | $L=6$ 3D 切片磁化 $m_{\mathrm{3D}}$ | $L=6$ 4D 全局磁化 $m_{\mathrm{4D}}$ | $H / L^3$（$L=2 \to 4 \to 6$） |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Vol I HK** | `2.0` | `0.40` | `+0.07 ± 0.17` | `-0.86 ± 0.55` | **`-117.49 ± 82.11`** | `0.3621` | `0.1348` | `+0.009 → -0.013 → -0.544` |
| **Vol I HK** | **`3.0`** | `0.40` | `-0.10 ± 0.82` | **`-41.09 ± 33.35`** | **`-778.15 ± 245.17`** | **`0.5535`** | **`0.4343`** | `-0.012 → -0.642 → -3.603` |
| **Wilson** | **`3.0`** | `0.40` | `-0.25 ± 0.36` | **`-14.53 ± 13.42`** | **`-780.65 ± 213.37`** | **`0.5488`** | **`0.4429`** | `-0.031 → -0.227 → -3.614` |

（注：$m_{\mathrm{4D}}$ 升至 `0.434 / 0.443` 说明各 $x_1$ 切片经横向规范涨落进一步锁相，使发散速度甚至逼近全 4D 体积标度 $-\Omega(L^4)$！同时 [dir1_polchinski_clean_projections.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_clean_projections.py) Test 1 证实 $\beta = 1.00$ 处尚在 $O(3)$ 无序相，ratio `L4/L2 = 1.06×`，而自 $\beta = 1.50$ 起即爆发 `8×` 跃升。）

---

## §4 精确障碍二、三、四（`[NG]`）：为何绕开逐点 $\inf_U$ 仍撞上三大结构墙

### §4.1 障碍二：平坦真空涨落测度 $\nu_{t, I}$ = 4D $\mathrm{SU}(2)$ 基本规范–Higgs 模型一级相变墙（`[NG]`）

即便放弃逐点 $\inf_U$、试图仅用典型构型 $U \sim \mu_t$（甚至仅看最良态的平坦真空 $U = I$）：
1. **精确模型恒等**：经换元 $W_e = h_u \tilde{W}_e h_v^{-1}$，对任意背景 $U$，涨落测度 $\nu_{t, U}(dW) \propto e^{-V_0(W)} \prod_e p_t(W_e U_e^{-1})\, dW_e$ 精确等同于**带热核基本 Higgs 场 $h \in (S^3)^V$、Higgs 耦合 $\kappa_H(t) = 1/t$ 的 4D $\mathrm{SU}(2)$ 基本规范–Higgs 模型**（处于幺正规范）。
2. **$\beta \in [2.5, 5.3]$ 的一级 Higgs–禁闭相变**：在 4D $\mathrm{SU}(2)$ 基本规范–Higgs 模型（Fradkin–Shenker 1979）中，尽管 $\beta \lesssim 2.0$ 为平滑解析交叉，但大 $\beta$ 区存在一条延伸至 $\beta \to \infty$ 的**一级相变线**（$\kappa_c(\beta) \approx 0.6\text{–}0.8 \iff t_c(\beta) \approx 1.25\text{–}1.60$）。当 Polchinski 时间 $t$ 从 $0$ 扫向 $\infty$ 时，$\kappa_H(t) = 1/t$ 必正面穿越该一级相变线！
3. **直接 4D 格点确证**（[dir1_polchinski_o3_ssb_confirm.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_o3_ssb_confirm.py) Part 2，平坦真空 $U = I$ 连键磁化率 $\chi_{\mathrm{pin}} = |E|\,\mathrm{Var}_{\nu_{t, I}}(\overline{W_0})$）：

| $\beta$（Vol I HK, $U=I$） | $t$ ($\kappa_H = 1/t$) | $L = 2$（$\overline{W_0} \;\big|\; \chi_{\mathrm{pin}}$） | $L = 3$（$\overline{W_0} \;\big|\; \chi_{\mathrm{pin}}$） | **$L = 4$（$\overline{W_0} \;\big|\; \chi_{\mathrm{pin}}$）** | $L=4 / L=2$ 增幅 |
|---:|---:|---|---|---|---:|
| `3.0` | `1.00` (`1.00`) | `0.448 \| 0.280` | `0.442 \| 0.367` | **`0.468 \| 4.824`** | `17.2×` |
| `3.0` | `1.25` (`0.80`) | `0.245 \| 0.641` | `0.288 \| 2.726` | **`0.357 \| 7.142`** | `11.1×` |
| **`3.0`** | **`1.60` (`0.625`)** | `0.245 \| 0.408` | `0.239 \| 2.484` | **`0.227 \| 13.514`** | **`33.1×`**（超过体积比 $16\times$！） |
| `5.0` | `1.25` (`0.80`) | `0.445 \| 0.880` | `0.454 \| 3.168` | **`0.494 \| 11.894`** | `13.5×` |
| **`5.0`** | **`1.60` (`0.625`)** | `0.349 \| 0.876` | `0.375 \| 5.029` | **`0.412 \| 17.498`** | **`20.0×`**（一级相变发散！） |

4. **退火 / 典型背景期望的循环性**：在精确恒等式 $\frac{d}{dt}\mathbb{E}_{\mu_t}[|\nabla F_t|^2] = -\mathbb{E}_{\mu_t}[\|\mathrm{Hess}_{\mathcal{B}}\tilde{F}_t\|^2 + \langle (\mathrm{Ric}_{\mathrm{eff}} + 2\mathrm{Hess}\,V_t)\nabla F_t, \nabla F_t \rangle]$ 中，若想放弃 $\inf_U$ 而利用 $U_{\mathrm{frust}}$ 在 $\mu_t$ 下指数稀有（权重 $\sim e^{-\frac{\pi^2}{8t}L^4}$），就必须排斥 $|\nabla F_t(U)|^2$ 集中到坏背景 $U$ 上——这要么要求 $L^p$-超压缩性（与待证的 $\mu_t$ LSI **逻辑循环**！），要么重新引入**全局小/大场聚合物分解**（退回 Balaban / Kotecký–Preiss 聚合物墙！）。

### §4.2 障碍三：有限单元 Polchinski LSI + Otto–Reznikoff 张量化墙（`[T]` / `[NG]`）

在固定有限体积的 `M4-8a` 钉扎 $2^4$ 单元（8 内连键、24 内格面、21 维水平空间，$\mathrm{Ric}_{\mathrm{eff}} \equiv +\frac{5}{2} I_{21}$）上，无 $L \to \infty$ 体积发散，`M4-9a` 对一切 $\beta > 0$ 均给出严格正单元 LSI 下界 $\gamma_{\mathrm{Pol, cell}}(\beta) > 0$。但 [dir1_polchinski_variants.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_variants.py) Part 3 的乐观单格面速率评估显示，即便忽略 24 格面的协同放大，其与单元间耦合 $\|\mathrm{Hess}_{\mathrm{int, ext}} V_0\|_{\mathrm{op}} \sim 6\beta$ 的比值仍呈指数崩塌：

| $\beta$ | 钉扎 $2^4$ 单元裸 $\mathrm{Ric}_{\mathrm{eff}} + 2 H$ | 乐观单元 $\gamma_{\mathrm{Pol, cell}}(\beta)$ | 单元间耦合 $6\beta$ | 比值 $\gamma_{\mathrm{cell}} / (6\beta)$（张量化需 $> 1$） |
|---:|---:|---:|---:|---:|
| `0.30` | `+2.057` | `2.3045e+00` | `1.8000` | **`1.2803` PASS** |
| `0.50` | `-1.304` | `1.2305e+00` | `3.0000` | `4.1015e-01` FAIL |
| `0.75` | `-11.193` | `1.8183e-01` | `4.5000` | `4.0408e-02` FAIL |
| `1.00` | `-27.602` | `8.8294e-03` | `6.0000` | `1.4716e-03` FAIL |
| `1.50` | `-80.110` | `2.8664e-06` | `9.0000` | `3.1849e-07` FAIL |
| `2.00` | `-158.913` | `2.2142e-10` | `12.0000` | `1.8452e-11` FAIL |
| `3.00` | `-395.456` | `1.5735e-19` | `18.0000` | `8.7419e-21` FAIL |

### §4.3 障碍四：格面空间规范不变随机局域化的双重结构失败（`[T]` / `[NG]`）

若改对规范不变格面向量 $X = (\cos\theta_P)_{P \in \mathcal{P}}$ 施加 Eldan 随机局域化 $\mu_t^{\mathrm{plaq}}(dU) \propto \exp(\sum_P h_{t, P}\cos\theta_P)\mu_0(dU)$（$dh_{t,P} = \langle \cos\theta_P \rangle_t dt + dB_{t,P}$）：
1. **漂移方向完全相反**：$\langle \cos\theta_P \rangle_t > 0$ 使随机耦合 $\beta_{t,P} = \beta_W + h_{t,P}$ 流向 $+\infty$（弱耦合定域），而非强耦合 Haar 区；
2. **违反 Litmus 1（4D 自由 Maxwell）**：在 4D 无质量自由 Maxwell 上，曲率场强关联函数 $\langle \hat{F}_{\mu\nu}(p)\hat{F}_{\mu\nu}(-p) \rangle = \frac{1}{\beta} P_{\mathrm{im}(d)}$ 的算子范数恒为 $1/\beta < \infty$（且 $\mathrm{Cov}(F^2(x), F^2(0)) \sim |x|^{-8}$ 在 4D 绝对可和！），但无质量光子谱隙仍为 $O(1/L^2) \to 0$，因为外微分映射 $A \mapsto F = dA$ 在回译至连键 Dirichlet 型 $\mathbb{E}[|\nabla_A F|^2]$ 时丢失最小非零奇异值 $\hat{p}_{\min}^2 = O(1/L^2)$。

---

## §5 全部验证脚本与内存安全审计台账（`AGENTS.md §1 & §7`）

全部脚本均通过 `pwsh -NoProfile -File tools/mem_guard.ps1` 运行，单线程 BLAS、`EST PEAK`、`guard()` 齐全，**`TOOL-FAIL = 0`, `EXIT = 0`, 峰值内存 $\le 89\text{ MB}$**：

| # | 脚本文件 | 峰值内存 | 耗时 | 退出码 / 裁定 | 核心验证与产出 |
|---|---|---:|---:|---|---|
| 1 | [dir1_polchinski_exact_models.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_exact_models.py) | `33 MB` | `8.8s` | `0` / `OK` | 精确 Peter–Weyl 核验 `M4-9a` Bochner–O'Neill–Polchinski 恒等式（`2.35e-10`）；单格面 $C_4$ 全 $\beta \in [0.5, 8.0]$ $\gamma_{\mathrm{Pol}} > 0$（HK & Wilson）及 $S^1$ 对比；2-格面多米诺 7,168 点确定性 3D 求积协同对跖放大（`-27.30` vs `-18.38`） |
| 2 | [dir1_polchinski_4d_mc.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_4d_mc.py) | `89 MB` | `103.4s` | `0` / `OK` | 对偶得分 MC 自检（多米诺 `-15.92` vs 精确 `-14.60`）；$T_2^4, T_3^4$ SU(2) vs cU(1) 扫描；定位高维全矩阵协方差 Marchenko–Pastur 偏差并转入零偏 1D 投影 |
| 3 | [dir1_polchinski_variants.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_variants.py) | `27 MB` | `0.7s` | `0` / `OK` | 全三试金石解析认证（FreeMax $O(1/L^2)$, cU(1) $\equiv 0$, Ad-APBC $O(1/L^2)$）；规范协变涂抹流 $\Delta_{U_{\mathrm{frust}}}^{\mathrm{cov}} = \Delta_I^{\mathrm{cov}}$ 盲视论证；钉扎 $2^4$ 单元 Polchinski LSI vs $6\beta$ 张量化表；赤道 $O(3)$ 流形四元数恒等式核对（`1e-15`） |
| 4 | [dir1_polchinski_clean_projections.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_clean_projections.py) | `35 MB` | `56.8s` | `0` / `OK` | 零偏 1D 水平投影：$T_4^4$ 平坦真空 $\beta_{\mathrm{eff}}^{\mathrm{IR}}(t)$（cU(1) 锁死 `1.55` vs SU(2) 屏蔽 `1.50→0.00`, `3.00→0.217`）；$L=2$ vs $L=4$ $U_{\mathrm{frust}}$ $O(3)$ SSB 初测（`24x` 跃升） |
| 5 | [dir1_polchinski_o3_ssb_confirm.py](file:///d:/Dev/math/research/c2attack/dir1_polchinski_o3_ssb_confirm.py) | `42 MB` | `31.3s` | `0` / `OK` | 精确零均值 $SO(3)$-不变 $L = 2, 4, 6$ 标度确证 `M4-9b`（`-0.10 → -41.09 → -778.15` [HK], `-0.25 → -14.53 → -780.65` [Wilson]）；$U = I$ 基本规范–Higgs 一级相变磁化率确证（`chi_pin`: `0.41 → 2.48 → 13.51` @ $\beta=3$, `0.88 → 5.03 → 17.50` @ $\beta=5$） |

---

## §6 战略总结：方向 1 的真实资产与对跨窗 `(1.0, 5.3)` 的深层启示

1. **可沉淀的新 `[T]` 基础资产**：
   - **`M4-9a [T]`（内蕴黎曼规范轨道 Polchinski–Bochner–O'Neill LSI 定理）**：纯黎曼几何 + 扩散半群恒等式（与 `M4-8a` 无缝衔接），严过全三试金石，并在单格面与有限单元上彻底消除 $-\Theta(\beta^2)$ 割迹壁垒。
   - **`M4-9b [T]`（3D/4D $O(3)$ Heisenberg SSB 体积发散障碍定理）**：首次以精确解析结构 + 零偏 $L=2,4,6$ 实测证明——在 4D $\mathrm{SU}(2)$ 上，**不存在任何基于逐点背景上确界 $\inf_U \mathrm{Hess}\,V_t(U)$ 的无切割 Polchinski / Bakry–Émery / 规范协变涂抹流闭环证明**，因为中心阻挫构型 $U_{\mathrm{frust}} = (-1)^{x_0} I$ 在 $\beta \gtrsim 1.5$ 处诱发 3D/4D $O(3)$ 自发对称性破缺并令 $\kappa_{\mathrm{Pol}}(t) \le -\Omega(L^3) \to -\infty$。
2. **为何单靠连键热核 Polchinski 无法跨过 `(1.0, 5.3)` 的根本物理原因**：
   - 连键热核卷积 $p_t(W_e U_e^{-1})$ 不可避免地将涨落测度 $\nu_{t, U}$ 映射为 **4D $\mathrm{SU}(2)$ 基本规范–Higgs 模型**，因而在 $\beta \in [2.5, 5.3]$ 处必然正面撞上**一级 Higgs–禁闭相变**（`chi_pin` 随 $L^4$ 发散）。
   - 这反过来精确指明了真正能跨过 `(1.0, 5.3)` 的多尺度机制必须满足的**两条刚性必要条件**：
     1. **必须避免引入基本表示连键 Higgs 钉扎项**（即采用不破坏局部规范不变性的粗粒化/块化流或仅作用于物理规范轨道的尺度分解）；
     2. **必须用加权 / 退火 / 小-大场测度控制取代逐点 $\inf_U$**（从而排除 $U_{\mathrm{frust}}$ 这类权重 $e^{-\Theta(L^4)}$ 却具有 $O(3)$ SSB 体积发散的病态构型）。
