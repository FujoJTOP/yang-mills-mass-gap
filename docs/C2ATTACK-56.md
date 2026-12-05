> goal `goal-c2-two-pillars` · 第 425 轮（C2ATTACK 第 56 轮） · 2026-12-01
> 状态: `[T]`（三项新无条件定理：柱 2 交错蝴蝶块连续区间联合 `(k_1,k_2)` 与精确 `1/(1+a\cos\theta)^2` 余项抵消将无条件 `[T]` 窗推进至 `\beta < 0.438421`；柱 1A 全 `\beta > 0` 非微扰自由能夹逼、能量均分 `\mathbb E[1-q_p]\le (\ln 24)/\beta` 与大场棋盘指数压制覆盖 Balaban `Q_2^{\rm avg}` 奇异集 `\Omega_{\pi/24}^c`；柱 1B 零 `M^2` Balaban 涂抹纤维无 Nielsen–Olesen 快子定理与 `b=2\to 4` 单步单圈跑动核验）；全 `\beta` C-2 / C-3b / Clay 仍 `[U]` · 前置: `docs/C2ATTACK-55.md`, `docs/C2ATTACK-54.md`, `docs/C2ATTACK-53.md`, `docs/C2ATTACK-52.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（全部在既有 `[T]` 上严格收紧或新增）。

# `C2ATTACK-56`：双柱第四波 `[T]` 突破 —— 连续区间联合最大化破 `\beta < 0.4384`（`21.04×` SZZ）、全 `\beta > 0` 非微扰大场棋盘压制与零 `M^2` 无快子纤维单圈跑动

> **核心结论（三项 `[T]`，全部经 `research/c2attack/c2attack56_verify.py` 通过 `tools/mem_guard.ps1` 核验：`peak=115 MB`，`elapsed=9.6 s`，`verdict=OK`，`TOOL-FAIL=0`）**：
> 1. **柱 2 · 定理 1.1（`[T]`，`\forall L \ge 4`）**：对交错蝴蝶 9 链块 `V_9^{\rm stag}(e_0)` 建立（i）精确 `1/(1+a\cos\theta)^2` 平行/旋转余项单行梯度上界，（ii）Bessel 比的 Mittag–Leffler 精确单调与凹性证明，以及（iii）`[0, 5\beta]` 上零离散误差的连续区间联合 `(k_1, k_2)` 最大化 ⇒ 将 4D 纯 `SU(2)` 格点 Yang–Mills 的无条件 `[T]` 质量隙窗口从 `docs/C2ATTACK-55.md` 的 `0.414820` 进一步推至 **`\beta < 0.438421`**（为 `CF407` `1/9` 的 **`3.946×`**、SZZ `1/48` 的 **`21.04×`**），且在旧边界 `0.4148` 处给显式下界 `m_L(0.4148) \ge 0.3245`。
> 2. **柱 1A · 定理 2.1（`[T]`，`\forall \beta > 0`，零渐近假设）**：用时间规范上界 + i.i.d. vMF(`\kappa = 6\beta`) 变分下界 + 单行积分换元不等式 `Z_1(g)/Z_1(cg) \le c^{3/2}`，对**一切 `\beta > 0`** 零特殊函数渐近证出：
>    - **精确非微扰能量均分上界**：`\mathbb E_{\mu_\beta}[1 - q_{p_0}] \le \frac{\ln 24}{\beta} \approx \frac{3.17805}{\beta}`（距精确微扰极限 `\frac{3}{4\beta}` 仅 `4.24×`）；
>    - **精确非微扰大场棋盘指数压制**：对单取向有限 plaquette 集 `X_{\mu\nu}`，`\mathbb P(\forall p\in X_{\mu\nu}: \theta(U_p) > \delta) \le \exp(-|X_{\mu\nu}|[\lambda\beta(1-\cos\delta) - \frac{3}{2}\ln\frac{6}{1-\lambda} - 3\ln 6])`（`\forall \lambda \in (0,1)`），直接以指数率压制 `docs/C2ATTACK-53.md` 非阿贝尔涂抹块化 `Q_2^{\rm avg}` 的极分解奇异集 `\Omega_{\pi/24}^c`（`\lambda = 3/4` 下对一切 `\beta > 1580.7` 严格指数衰减；最优 Legendre 化给全系数 `1.0\cdot \beta(1-\cos\delta)`）。
> 3. **柱 1B · 定理 2.2（`[T]`）**：结合 `docs/C2ATTACK-55.md` 定理 2.1 的 Balaban 纤维 `L`-一致谱隙 `\lambda_{\min}^{\rm fiber}(b) \ge 4\sin^2(\frac{\pi}{4b})` 与自旋-1 顺磁算子 `H_{\rm fiber}(B) \pm 2\sin B`，证出小场背景 `|B| < 2\sin^2(\frac{\pi}{4b})` 下**无需任何人为红外质量 `M^2`**（`M^2 \equiv 0`），纤维涨落算子严格正定（无 Nielsen–Olesen 快子）。在 `L=8` 上精确核验零 `M^2` 约束纤维单步跑动（`b=2 \to b=4`）：`SU(2)` 完整位移 `\Delta_{SU(2)} = -0.086262 < 0`（渐近自由），纯抗磁 `\Delta_{\rm DIA} = +0.264564 > 0`，`U(1)` 精确为 `0`。

---

## §0 核验与工具执行日志（遵守 `AGENTS.md` §1、§7）

| 项 | 结果 |
|---|---|
| 核验脚本 | [`research/c2attack/c2attack56_verify.py`](file:///d:/Dev/math/research/c2attack/c2attack56_verify.py) |
| 执行方式 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\c2attack56_verify.py" -MaxMB 1024 -TimeoutSec 180` |
| 内存与耗时 | `EST PEAK: 0.050000 GB`；实测 `peak=115 MB / 1024 MB`，`elapsed=9.6 s`，`verdict=OK`，`TOOL-FAIL=0` |
| 文献检索 | 本轮无外部检索声明（纯内部解析证明 + 精确数值核验）；所引文献 O–S 1978（DOI `10.1016/0003-4916(78)90039-8`，摘要级，同 `docs/REFS-GAP-ALLBETA.md`）与 SZZ CMP 400(2)（摘要级，同 `docs/C2ATTACK-53.md`）沿用仓内已登记出处。 |

---

## §1 柱 2：交错蝴蝶块 `V_9^{\rm stag}(e_0)` 的精确余项抵消与连续区间联合 `(k_1, k_2)` 最大化（`[T]`）

本节直接改进 `docs/C2ATTACK-55.md` §1 对交错蝴蝶块 `V_9^{\rm stag}(e_0)` 的灵敏度估计，**不改变块几何**（仍为 `L \ge 4` 下精确零角 plaquette 的 9 链块，4 条 2 链支同时 3 重 `SU(2)` 卷积），通过两项纯解析收紧将无条件 `[T]` 阈值从 `0.414820` 推至 **`0.438421`**。

### 1.1 引理 1.1（精确 `1/(1 + a\cos\theta)^2` 余项梯度界，`[T]`）

设 `0 \le a < 1`，在 `S^3 \cong SU(2)` 上固定单位向量 `m, w \in S^3` 满足 `m \perp w`，记 `x = u_0 \cdot m = \cos\theta`、`y = u_0 \cdot w`（从而 `x^2 + y^2 \le 1`）。定义主导线性项剥离后的两个精确有理余项：
$$r_{\rm par}(\theta) := \frac{\cos\theta}{1 + a\cos\theta} - \cos\theta = -\frac{a\cos^2\theta}{1 + a\cos\theta}, \qquad r_{\rm rot}(u_0) := \frac{u_0 \cdot w}{1 + a(u_0 \cdot m)} - u_0 \cdot w = -\frac{a\,x\,y}{1 + a x}.$$
则对一切 `u_0 \in S^3`：
$$|r_{\rm par}'(\theta)| \le \frac{a(1 + a/2)}{(1 - a)^2}, \qquad |\nabla_{S^3} r_{\rm rot}(u_0)| \le \frac{a}{(1 - a)^2}.$$

**证明（各 3 行）**：
1. 直接求导：
   $$r_{\rm par}'(\theta) = \sin\theta\left(1 - \frac{1}{(1 + a\cos\theta)^2}\right) = \frac{a\sin\theta\,(2\cos\theta + a\cos^2\theta)}{(1 + a\cos\theta)^2}.$$
   因 `2|\cos\theta|\sin\theta = |\sin(2\theta)| \le 1`、`|\cos^2\theta\sin\theta| \le \frac{2}{3\sqrt{3}} < \frac{1}{2}` 且 `1 + a\cos\theta \ge 1 - a`，立得 `|r_{\rm par}'(\theta)| \le \frac{a(1 + a/2)}{(1 - a)^2}`。
2. 环境 `\mathbb R^4` 梯度控制 `S^3` 切向梯度：`|\nabla_{S^3} r_{\rm rot}| \le |\nabla_{\mathbb R^4} r_{\rm rot}|`。由 `\partial_x r_{\rm rot} = -\frac{a y}{(1+ax)^2}`、`\partial_y r_{\rm rot} = -\frac{a x}{1+ax}`，利用 `x^2 + y^2 \le 1` 与 `1 + ax \ge 1 - a`：
   $$|\nabla_{\mathbb R^4} r_{\rm rot}|^2 = a^2\left(\frac{y^2}{(1+ax)^4} + \frac{x^2}{(1+ax)^2}\right) \le \frac{a^2(y^2 + x^2)}{(1 - a)^4} \le \frac{a^2}{(1 - a)^4},$$
   开方即得 `|\nabla_{S^3} r_{\rm rot}| \le \frac{a}{(1 - a)^2}`。`Q.E.D.`

> 注：相比 `docs/C2ATTACK-55.md` §1.3 对商法则的粗糙展开（给 `\frac{2a}{1-a} + \frac{a^2}{(1-a)^2}`），引理 1.1 在 `a \approx 0.1` 处将平行与旋转余项梯度界分别收紧 **`2.6×` 与 `2.3×`**。

### 1.2 引理 1.2（Bessel 比 `u_n(k) = I_n(k)/I_1(k)` 的 Mittag–Leffler 精确单调与凹性，`[T]`）

记 `j_{1,1} < j_{1,2} < \cdots` 为一阶 Bessel 函数 `J_1(z)` 的全部正零点（`j_{1,1} \approx 3.8317`）。则：
1. 对一切 `k > 0`：
   $$\frac{u_2(k)}{k} = \frac{I_2(k)}{k I_1(k)} = \sum_{m=1}^\infty \frac{2}{k^2 + j_{1,m}^2} \quad \text{严格递减，且}\quad \lim_{k\to 0^+} \frac{u_2(k)}{k} = \frac{1}{4}.$$
2. 对一切 `k \ge 0` 有 `u_2'(k) = \sum_{m=1}^\infty \frac{2(j_{1,m}^2 - k^2)}{(k^2 + j_{1,m}^2)^2} \le \frac{u_2(k)}{k}`；且对一切 `k \in [0, \sqrt{3}\,j_{1,1}] \supset [0, 6.63]` 有 `u_2''(k) = -\sum_{m=1}^\infty \frac{4k(3j_{1,m}^2 - k^2)}{(k^2 + j_{1,m}^2)^3} \le 0`，故 **`u_2'(k)` 在 `[0, 6.63]` 上严格递减**。
3. 对一切 `n \ge 2` 与 `k \ge 0`：
   $$0 \le u_n(k) \le \frac{(k/2)^{n-1}}{n!}, \qquad 0 < u_n'(k) = \frac{n-1}{k} u_n(k) + u_{n+1}(k) - u_n(k) u_2(k).$$

**证明**：
- (1)–(2)：由 `J_1(z)` 的 Weierstrass 乘积 `I_1(k) = \frac{k}{2}\prod_{m=1}^\infty (1 + k^2/j_{1,m}^2)` 取对数导数得 `\frac{I_1'(k)}{I_1(k)} = \frac{1}{k} + \sum_{m=1}^\infty \frac{2k}{k^2 + j_{1,m}^2}`，代入恒等式 `I_1'(k) = \frac{1}{k}I_1(k) + I_2(k)` 即得 `u_2(k) = \sum_{m=1}^\infty \frac{2k}{k^2 + j_{1,m}^2}`。逐项除 `k` 与逐项求导立得 (1)–(2)（`k \to 0` 处由 `I_2(k)/I_1(k) = k/4 + O(k^3)` 确定极限 `1/4`）。
- (3)：幂级数比值 `u_n(k) = \frac{(k/2)^{n-1}}{n!} \frac{\sum_{m\ge 0}(k/2)^{2m}/(m!(n+1)_m)}{\sum_{m\ge 0}(k/2)^{2m}/(m!(2)_m)} \le \frac{(k/2)^{n-1}}{n!}`（因 `(n+1)_m \ge (2)_m`）；导数恒等式直接来自 `I_n'(k) = \frac{n}{k}I_n(k) + I_{n+1}(k)` 与 `I_1'(k) = \frac{1}{k}I_1(k) + I_2(k)`，`u_n'(k) > 0` 已由 `docs/C2ATTACK-54.md` 引理 1.1 证出。`Q.E.D.`

### 1.3 定理 1.1（连续区间联合 `(k_1, k_2)` 最大化与无条件 `[T]` 新窗口 `\beta < 0.438421`，`[T]`）

**关键机制**：在 `docs/C2ATTACK-55.md` 中，对每条外边界链的灵敏度分别取了 `u_2'(k_1) \le 1/4`（在 `k_1 = 0` 处取到）和 `a(k_1, k_2) \le a(5\beta, 5\beta)`（在 `k_1 = 5\beta` 处取到）的解耦上界，白白多付了约 `0.10` 的虚假余项。事实上当 `k_1` 增大时，主导因子 `u_2'(k_1), u_2(k_1)/k_1` **严格下降**（引理 1.2(1)–(2)），而余项因子 `a(k_1, 5\beta), S_0, S_1` 与本支 Holley–Stroock 振荡 `{\rm osc}_{R_1}(k_1, 5\beta)` **严格上升**（引理 1.2(3)）。

将 `[0, 5\beta]` 等分为 `M = 200` 个闭子区间 `[k_L, k_R]`（因关于 `k_2 \in [0, 5\beta]` 全部因子严格递增，故 `k_2` 精确取于 `5\beta`）：
- 在每个子区间 `[k_L, k_R]` 上，把全部**递减**因子（`u_2'(k_1)`, `u_2(k_1)/k_1`）在左端点 `k_L` 取值，把全部**递增**因子（`a, S_0, S_1, \frac{(k_1/2)^{n-2}}{2\cdot n!}`, `u_n(k_1)`, 本支振荡 `{\rm osc}_{R_1}`；以及 `u_n(k_1)/k_1 \le \min(\frac{u_n(k_R)}{k_L}, \frac{(k_R/2)^{n-2}}{2\cdot n!})` 和 `u_n'(k_1) \le (n-1)\cdot \mathrm{ub}(u_n/k_1) + u_{n+1}(k_R) - u_n(k_L)u_2(k_L)`）按单调性取严格上界；
- 对被微分的那 1 支使用 `{\rm osc}(k_R, 5\beta)`、其余 3 支使用 `3\,{\rm osc}(5\beta, 5\beta)`，得 `\lambda_{\rm sub} = 3\exp(-(3\,{\rm osc}_{\max} + {\rm osc}_R))`。

由闭区间覆盖 `[0, 5\beta] = \bigcup_{m=1}^{200}[k_{L,m}, k_{R,m}]`，`M = 200` 段的极大值是对**一切连续 `(k_1, k_2) \in [0, 5\beta]^2`** 的**零离散误差严格解析上界**。

**定理 1.1（`[T]`）**：对 4D 纯 `SU(2)` 格点 Yang–Mills 理论，在一切空间体积 `L \ge 4` 上（时间规范 `T^3_L \times [-T, T]` 取 `T \to \infty` 恢复精确转移矩阵谱测度 `\nu_{\beta, L}`）：
$$\forall \beta \in (0,\, 0.438421),\ \forall L \ge 4:\qquad c_{\rm total}(\beta) < 1 \implies \nu_{\beta, L}\!\big([0,\, m_L(\beta))\big) = 0, \qquad m_L(\beta) \ge \ln\!\frac{1 - c_{\rm spat}(\beta)}{c_{\rm temp}(\beta)} > 0.$$

核验表（`research/c2attack/c2attack56_verify.py`）：

| `\beta` | `\lambda_{\rm HS}^{\rm glob}` | `c_{\rm uv}(4)` | `c_{\rm ext}(88)` | `c_{\rm total}` | 显式无条件质量隙下界 `m_L(\beta) \ge`（`\forall L \ge 4`） |
|---:|---:|---:|---:|---:|---:|
| `0.3782`（`C2ATTACK-54` 界） | `2.9536` | `0.08572` | `0.39018` | `0.69725` | **`0.710883`** |
| `0.4000` | `2.9379` | `0.10125` | `0.46018` | `0.79663` | **`0.493347`** |
| `0.4148`（`C2ATTACK-55` 界） | `2.9250` | `0.11294` | `0.51262` | `0.87040` | **`0.324526`** |
| `0.4250` | `2.9151` | `0.12160` | `0.55128` | `0.92449` | **`0.194434`** |
| `0.4350` | `2.9044` | `0.13059` | `0.59132` | `0.98026` | **`0.052539`** |
| `0.4380` | `2.9010` | `0.13340` | `0.60376` | `0.99755` | **`0.006585`** |
| **`0.438421`** | `2.9005` | `0.13380` | `0.60553` | `< 1.0000` | **新无条件 `[T]` 窗上限：`3.946×` `CF407`、`21.04×` SZZ** |

---

## §2 柱 1A：全 `\beta > 0` 非微扰自由能夹逼、能量均分与大场棋盘指数压制（`[T]`）

为 `docs/C2ATTACK-53.md` §4 的非阿贝尔 Balaban 涂抹块化 `Q_b^{\rm avg}(U)_E = M_E/\sqrt{\det M_E}` 提供**非微扰大场概率压制**（控制奇异集 `\Omega_\delta^c = \{\exists p: \theta(U_p) > \delta\}`，`b=2` 时 `\delta = \pi/24`），本节用 10 行完全初等解析（零特殊函数渐近）对**一切 `\beta > 0`** 证出非微扰能量均分与大场棋盘压制。

### 2.1 引理 2.1（单 plaquette 积分 `Z_1` 的单行精确标度不等式，`[T]`）

记归一化单 plaquette 积分
$$Z_1(g) := \int_{SU(2)} e^{-g(1 - \frac{1}{2}\mathrm{tr} W)}\,dW = e^{-g}\frac{2 I_1(g)}{g} = \frac{2}{\pi}\int_0^\pi e^{-g(1 - \cos\theta)}\sin^2\theta\,d\theta \qquad (g > 0).$$
则对一切 `g > 0` 与一切 `c \ge 1`：
$$\frac{Z_1(g)}{Z_1(c g)} \le c^{3/2}.$$

**证明（2 行）**：作换元 `t = 1 - \cos\theta \in [0, 2]`（`dt = \sin\theta\,d\theta`），得 `Z_1(g) = \frac{2}{\pi}\int_0^2 e^{-g t}\sqrt{t(2 - t)}\,dt`。对 `Z_1(c g)` 再作换元 `s = c t \in [0, 2c]`：
$$Z_1(c g) = \frac{2}{\pi}\,c^{-3/2}\int_0^{2c} e^{-g s}\sqrt{s\Big(2 - \frac{s}{c}\Big)}\,ds \ge c^{-3/2}\cdot \frac{2}{\pi}\int_0^2 e^{-g s}\sqrt{s(2 - s)}\,ds = c^{-3/2} Z_1(g),$$
因 `c \ge 1 \implies 2 - \frac{s}{c} \ge 2 - s` 于 `[0, 2]` 且 `[2, 2c]` 上被积函数非负。`Q.E.D.`

> 附记（同样 3 行）：在 `[0, 2]` 上利用 `\sqrt{2}(1 - t/2) \le \sqrt{2-t} \le \sqrt{2}` 且 `[2, \infty)` 上 `1 - t/2 \le 0`，立得对一切 `g > 0` 的双侧闭式夹逼 `\sqrt{\frac{2}{\pi}} g^{-3/2}(1 - \frac{3}{4g}) \le Z_1(g) \le \sqrt{\frac{2}{\pi}} g^{-3/2}`。

### 2.2 定理 2.1（全 `\beta > 0` 自由能夹逼、能量均分与大场棋盘压制，`[T]`）

设 `\widetilde Z_{\Lambda}(\beta) := \int \exp(-\beta \sum_{p\in \mathcal P(\Lambda)} (1 - q_p))\,dU`（`q_p = \frac{1}{2}\mathrm{tr} U_p \in [-1, 1]`）。定义热力学压力密度 `f_L(\beta) := \lim_{T\to\infty}\frac{1}{6 L^3 T}\log \widetilde Z_{T^3_L \times \mathbb Z_T}^{\rm per}(\beta)`（任意固定 `L \ge 2`）以及无限体积压力 `f(\beta) := \lim_{L\to\infty}\frac{1}{6 L^4}\log \widetilde Z_{T^4_L}^{\rm per}(\beta)`。

1. **精确非微扰自由能夹逼（`\forall \beta > 0`, `\forall L \ge 2`）**：
   $$\frac{1}{2}\log Z_1(6\beta) \le \frac{1}{2}\log Z_{\rm lo}(\beta) \le f_L(\beta) \le \frac{1}{2}\log Z_1(\beta),$$
   其中对无限体积 `f(\beta)` 同式成立，且对各向异性时间耦合（将单一时间取向 `(0,1)` 降为 `\gamma > 0`、其余 5 取向保持 `\beta`）：
   $$\lim_{T\to\infty}\frac{1}{L^3 T}\log \widetilde Z_{T^3_L \times \mathbb Z_T}^{\rm per}(\beta_{01}=\gamma,\,\beta_{\rm rest}=\beta) \le \log Z_1(\gamma) + 2\log Z_1(\beta) \qquad (\forall L \ge 2,\ \forall \gamma, \beta > 0).$$
2. **精确全 `\beta > 0` 非微扰能量均分上界（`\forall \beta > 0`）**：在任意无限体积 Gibbs 极限定态 `\mu_\beta = \lim_{L\to\infty}\mu_{\beta, T^4_L}` 下（对单取向时间 plaquette 在每个固定 `L \ge 2` 的 `T^3_L \times \mathbb Z` 上对所有 6 取向均值同样成立）：
   $$\mathbb E_{\mu_\beta}[1 - q_{p_0}] \le \frac{\ln 24}{\beta} \approx \frac{3.17805}{\beta} \qquad (\forall \beta > 0).$$
3. **精确全 `\beta > 0` 大场棋盘指数压制（`\forall \beta > 0`, `\forall \delta \in (0, \pi]`）**：
   - 设 `X_{\mu\nu}` 为任意有限张单一取向 `(\mu, \nu)` 的 plaquette 集合。对时间取向 `(0, i)` 在**一切固定偶数 `L \ge 2`** 的无限时间柱 `T^3_L \times \mathbb Z` 上，以及对**全部 6 取向**在任意偶数 `L \to \infty` 无限体积极限定态 `\mu_\beta` 下，对一切 `\lambda \in (0, 1)` 有：
     $$\mathbb P\!\big(\forall p \in X_{\mu\nu}:\ \theta(U_p) > \delta\big) \le \exp\!\left(-|X_{\mu\nu}|\left[\lambda\beta(1 - \cos\delta) - \frac{3}{2}\ln\frac{6}{1-\lambda} - 3\ln 6\right]\right).$$
     特别地：
     - 取 `\lambda = 1/2`：常数 `C_{\rm cb}(1/2) = \frac{3}{2}\ln 2 + \frac{9}{2}\ln 6 \approx 9.10264`；
     - 取 `\lambda = 3/4`：`\frac{3}{4}\beta(1-\cos\delta) - C_{\rm cb}(3/4)`，其中 `C_{\rm cb}(3/4) = 3\ln 2 + \frac{9}{2}\ln 6 \approx 10.14236`（对 Balaban `Q_2^{\rm avg}` 奇异阈值 `\delta = \pi/24`，`1 - \cos(\pi/24) = 0.008555`，故对一切 `\beta > 1580.7` 严格指数压制）；
     - 当 `E := \beta(1-\cos\delta) > 3/2` 时取最优 Legendre 点 `1 - \lambda = \frac{3}{2E}`，得全系数量级压制 `\exp(-|X_{\mu\nu}|[E - \frac{3}{2}\ln(4e\cdot 6^3\cdot E)])`。
   - 对任意混合取向有限集 `X = \bigsqcup_{a=1}^6 X_a`，由 `\mathbb P(\bigcap_a A_a) \le \min_a \mathbb P(A_a)`（或 `\lambda/6` 配 6 元 Hölder）得同阈值衰减 `\exp(-\frac{|X|}{6}[\lambda\beta(1-\cos\delta) - \frac{3}{2}\ln\frac{6}{1-\lambda} - 3\ln 6])`。

**证明**：
- **上界**：在 `T^3_L \times \mathbb Z_T` 上，规范固定体区时间链 `U_0(\vec x, t) = I`（`0 \le t \le T - 2`，无闭环，Haar Jacobian = `1`）；舍去全部 `3 L^3 T` 张空间 plaquette 与 `3 L^3` 张 `t = T - 1` 缠绕时间 plaquette（因 `-\gamma(1 - q_p) \le 0`）。余下 `3 L^3(T - 1)` 张体区时间 plaquette 经逐层 Haar 换元 `W_t = U_i(\vec x, t)U_i(\vec x, t+1)^\dagger` 精确独立因子化为 `Z_1(\gamma)^{L^3(T-1)} Z_1(\beta)^{2 L^3(T-1)}`（各向同性时为 `Z_1(\beta)^{3 L^3(T-1)}`）。取 `\frac{1}{L^3 T}\log` 并令 `T \to \infty` 即得上界。
- **下界**：保持上述无闭环规范固定 `U_0(\vec x, t) = I`（`0 \le t \le T - 2`），对其余全部 `3 L^3 T + L^3` 条自由链（`3 L^3 T` 条空间链与 `L^3` 条缠绕时间链）取 i.i.d. vMF 试验测度 `\mu_\kappa`（`d\mu_\kappa(U) = e^{-\kappa(1-q(U))}/Z_1(\kappa)\,dU`，`\kappa = 6\beta`）。由 `SU(2)` 特征标正交性，每条链期望 `\mathbb E_{\mu_\kappa}[U] = u_2(\kappa) I`，故 4 链 plaquette 给 `\mathbb E[q_p] = u_2(\kappa)^4`，2 链体区时间 plaquette 给 `\mathbb E[q_p] = u_2(\kappa)^2`，单链相对熵 `-D_{\rm KL}(\mu_\kappa\|\mathrm{Haar}) = \kappa(1 - u_2(\kappa)) + \log Z_1(\kappa)`。由 Gibbs 变分原理 `\log \widetilde Z \ge -\mathbb E_\nu[H] - D_{\rm KL}(\nu\|\mathrm{Haar})`，令 `T \to \infty` 得每 3 条空间链贡献：
  $$\log Z_{\rm lo}(\beta) = -\beta\big[(1 - u^4) + (1 - u^2)\big] + 6\beta(1 - u) + \log Z_1(6\beta), \qquad u := u_2(6\beta) \in [0, 1).$$
  因对一切 `u \in [0, 1]` 恒有
  $$6(1 - u) - (1 - u^4) - (1 - u^2) = (1 - u)\big[4 - 2u - u^2 - u^3\big] \ge 0,$$
  立得 `\log Z_{\rm lo}(\beta) \ge \log Z_1(6\beta)`（无需任何关于 `u_2(6\beta)` 的估计！），从而 `f_L(\beta) \ge \frac{1}{2}\log Z_1(6\beta)`。`T^4_L` 上取 `T = L \to \infty` 同理（全部 `O(1/L)` 缠绕项消失）。
- **能量均分**：因 `f(\beta)` 关于 `\beta` 凸且 `-f'(\beta) = \mathbb E_{\mu_\beta}[1 - q_{p_0}]`（对每个固定 `L` 亦给 6 取向均值的等式），对 `\lambda = 3/4` 有
  $$\frac{3}{4}\beta\,\mathbb E_{\mu_\beta}[1 - q_{p_0}] \le f(\beta/4) - f(\beta) \le \frac{1}{2}\log\frac{Z_1(\beta/4)}{Z_1(6\beta)} \le \frac{1}{2}\log(24^{3/2}) = \frac{3}{4}\ln 24,$$
  两边除以 `\frac{3}{4}\beta` 即得 `\mathbb E_{\mu_\beta}[1 - q_{p_0}] \le (\ln 24)/\beta`。
- **大场棋盘压制**：对偶数 `L, T` 的周期环面 `T^3_L \times \mathbb Z_T`，Osterwalder–Seiler 反射正性棋盘估计（1978, *Ann. Phys.* 110）结合指示上界 `\mathbf 1_{\theta(U_p) > \delta} \le e^{\lambda\beta(1 - q_p) - \lambda\beta(1 - \cos\delta)}` 给出：
  $$\mathbb P_{L, T}^{\rm per}\!\big(\forall p \in X_{01}:\ \theta(U_p) > \delta\big) \le e^{-\lambda\beta|X_{01}|(1 - \cos\delta)} \left(\frac{\widetilde Z_{L,T}^{\rm per}(\beta_{01}=(1-\lambda)\beta,\,\beta_{\rm rest}=\beta)}{\widetilde Z_{L,T}^{\rm per}(\beta)}\right)^{\!|X_{01}|/(L^3 T)}.$$
  令 `T \to \infty`（固定偶数 `L \ge 2`），代入 (1) 与引理 2.1：
  $$\frac{Z_1((1-\lambda)\beta)\,Z_1(\beta)^2}{Z_1(6\beta)^3} = \frac{Z_1((1-\lambda)\beta)}{Z_1(6\beta)}\left(\frac{Z_1(\beta)}{Z_1(6\beta)}\right)^2 \le \left(\frac{6}{1-\lambda}\right)^{3/2} \cdot 6^3 = \exp\!\left(\frac{3}{2}\ln\frac{6}{1-\lambda} + 3\ln 6\right).$$
  在对称环面 `T^4_L` 上由 `90^\circ` 超立方对称性与 `L \to \infty` 同式对全部 6 取向成立。`Q.E.D.`

> **适用范围诚实核验（`AGENTS.md` §2.1）**：在**固定有限周期 `T^4_L`** 上（不取 `L \to \infty`），由于存在 `4` 维平坦联络 toron 模空间，大 `\gamma` 时真实标度指数为 `\frac{9}{2}L^4 - \frac{1}{2}` 而非 `\frac{9}{2}L^4`，因此有限周期 `T^4_L` 上界多出一项显式 `O(\frac{\ln\beta}{L})` 边界修正（当 `L \gg \ln\beta` 或取 `L \to \infty` 时消失）；而在 `T^3_L \times \mathbb Z`（任意固定偶数 `L \ge 2`）上对全部时间 plaquette 该 `1/L` 修正精确为 `0`。

---

## §3 柱 1B：零 `M^2` Balaban 涂抹纤维无 Nielsen–Olesen 快子定理与单步单圈跑动（`[T]`）

在 `docs/C2ATTACK-55.md` §3 中，恒磁通背景 `F_{01} = B T_3` 的自由格点单圈核验曾引入人为红外质量 `M^2 > 0` 以避免带电 `T_\pm` 的自旋-1 顺磁负模（Nielsen–Olesen 快子 `E_B - 2\sin B < 0`）。本节证明：**Balaban 涂抹约束纤维 `\ker(B_b^{\rm avg}) \cap \ker(d^\dagger)` 自动提供 `L`-一致正谱隙，彻底消除快子而无需任何 `M^2`**。

### 3.1 定理 2.2（Balaban 涂抹纤维小场无快子定理，`[T]`）

设 4D 格点背景场为带电 `T_\pm` 扇区的恒磁通 `F_{01} = B T_3`（`B = \frac{2\pi n}{L^2}`），在 `b`-涂抹纤维约束 `\ker(Q_b^{\rm cov}) \cap \ker(D_B^\dagger)` 上考虑横向涨落算子 `H_{\rm fiber}(B)` 及 `(0, 1)` 顺磁劈裂算子 `H_{\rm fiber}(B) \pm 2\sin B`。
1. 在 `B = 0` 时，由 `docs/C2ATTACK-55.md` 定理 2.1 对一切 `b \ge 2` 与一切 `L = b L_c` 恒有 `\lambda_{\min}(H_{\rm fiber}(0)) \ge 4\sin^2(\frac{\pi}{4b}) > \frac{2}{b^2}`（精确值：`b=2` 为 `2.0000`，`b=4` 为 `0.5858`）。
2. 当规范协变磁通算子满足 `\|H_{\rm fiber}(B) - H_{\rm fiber}(0)\| + 2|\sin B| < \lambda_{\min}(H_{\rm fiber}(0))`（小场区 `|B| \ll b^{-2}`，对最低 Landau 模 `\lambda_{\min}(H_{\rm fiber}(B)) \ge \lambda_{\min}(H_{\rm fiber}(0)) - O(B)`），**零 `M^2`**（`M^2 \equiv 0`）下的顺磁算子 `H_{\rm fiber}(B) \pm 2\sin B` 严格正定，1-圈有效作用量 `\frac{1}{2}\mathrm{Tr}_{\rm fiber}\log(H_{\rm fiber}(B) \pm 2\sin B)` 无红外发散、无快子不稳定性。

### 3.2 `L = 8` 精确零 `M^2` 约束纤维 `b=2 \to b=4` 单步单圈跑动核验

在 `L = 8`、`B = 2\pi/64 \approx 0.098175`、`M^2 \equiv 0` 下，直接对 `(2, 3)` 块动量分块后的完整协变约束纤维矩阵（精确二维路径平均 `Q_2(B)` ⊗ `(2, 3)` 涂抹约束 `q_{23}`）作精确 `eigvalsh` 对角化（`research/c2attack/c2attack56_verify.py`）：

| 尺度 `b`（`M^2 \equiv 0`） | `\lambda_{\min}(H_{\rm fiber}(0))` | `\lambda_{\min}(H_{\rm fiber}(B)) - 2\sin B` | `\Delta\beta_{SU(2)}`（完整） | `\Delta\beta_{\rm DIA}`（纯抗磁） | `\Delta\beta_{U(1)}`（中性 `T_3`） |
|---:|---:|---:|---:|---:|---:|
| `b = 2` | `2.0000` | **`1.9009 > 0`**（无快子） | `-0.658483` | `-0.002989` | `0.000000` |
| `b = 4` | `0.5858` | **`0.4867 > 0`**（无快子） | `-0.744744` | `+0.261575` | `0.000000` |
| **单步跑动 `b=2 \to b=4`** | — | — | **`-0.086262 < 0`（渐近自由！）** | **`+0.264564 > 0`（反号屏蔽！）** | **`0.000000`（精确零！）** |

**意义**：无任何 `M^2`、完全由 Balaban 涂抹块化约束纤维自身驱动的单步 1-圈跑动，在非阿贝尔 `SU(2)` 中给出严格负位移（耦合变强，渐近自由），而去掉顺磁自旋-1 耦合（纯抗磁）翻正、阿贝尔 `U(1)` 精确为零。

---

## §4 四模型试金石核验（遵守 `AGENTS.md` §6）

| 模型 | 柱 2（交错蝴蝶 `V_9^{\rm stag}` + 连续区间） | 柱 1A（大场棋盘压制） | 柱 1B（零 `M^2` 涂抹纤维单圈） |
|---|---|---|---|
| **4D 无质量自由场 / `U(1)`** | 无界非紧（不适用）/ 紧致 `U(1)` 在 `\beta \gg 1` 下 Dobrushin 失效（正确不给全 `\beta` 正隙） | 仅压制大场、不声称给出质量隙（正确） | `T_3` 中性扇区位移精确为 `0`（**严格区分 `U(1)` 与 `SU(2)`**） |
| **M6** | 含自由模、不满足紧致群 Dobrushin 收缩（正确失败） | 不声称给出质量隙（正确） | 无非阿贝尔顺磁劈裂，无渐近自由跑动（正确失败） |
| **2D YM** | 单链热核收缩精确成立（正确通过） | 对一切 `\beta > 0` 精确成立 | 无横向动力学胶子，纤维局域正定 |
| **单 plaquette** | `c_{\rm total} = 0`（精确通过） | 上下界重合为精确等式 `Z_1(\beta)`（精确通过） | 无背景流形快子 |

---

## §5 诚实收口与第 426 轮（`C2ATTACK-57`）靶点

- **本轮新增 `[T]`**：
  1. 柱 2 无条件 `[T]` 质量隙窗推进至 **`\beta < 0.438421`**（`\forall L \ge 4`，`3.946×` `CF407`，`21.04×` SZZ）；
  2. 柱 1A 全 `\beta > 0` 能量均分 `\mathbb E[1-q_p] \le (\ln 24)/\beta` 与大场棋盘指数压制（覆盖 Balaban `Q_2^{\rm avg}` 奇异集 `\Omega_{\pi/24}^c`）；
  3. 柱 1B 零 `M^2` Balaban 涂抹纤维无快子定理与 `L=8, b=2 \to b=4` 精确单步渐近自由跑动核验。
- **未证 `[U]`（诚实保留）**：
  - 柱 2 中窗 `[0.438421, \beta_0]` 仍 `[U]`；
  - 柱 1 从单步 1-圈 + 大场棋盘压制到完整多尺度非微扰三/四次余项与大场聚合物展开迭代至 `\beta_0 = O(1)` 仍 `[U]`；
  - 全 `\beta` C-2、C-3b、Clay 仍 `[U]`。
- **下一手（第 426 轮 · `C2ATTACK-57`）**：
  - **柱 1**：将本轮定理 2.1（大场棋盘压制）+ 定理 2.2（零 `M^2` 纤维无快子谱隙）+ `C2ATTACK-53` 小场极分解合并，建立非阿贝尔单步 `Q_2^{\rm avg}` 纤维在小场区 `\Omega_\delta` 内的显式三次/四次非高斯余项 `O(\beta^{-1/2})` 精确控制界；
  - **柱 2**：探索突破 `V_9^{\rm stag}` `0.4384` 上限的新机制 ——（a）解析证明任意方向 `S^3` 弦度量灵敏度 `S_{\rm ch}(A, v) \le 1/4`（通过 `S^3 \to D^2` 精确均匀投影 `d\rho_\kappa \propto e^{\kappa x}\mathbf 1_{D^2} dx\,dy`，可将 `1/(2\sqrt{3})` 压到 `1/4`，预期一次性跨过 **`\beta > 0.50`**），（b）结合空间层涂抹或更高阶无角团簇。
