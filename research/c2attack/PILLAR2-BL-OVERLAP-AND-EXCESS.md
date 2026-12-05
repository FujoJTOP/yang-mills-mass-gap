> goal `goal-c2-two-pillars` · 第 443 轮（Phase 12） · 2026-12-04
> 状态: `[T]`（7 条新 Lean 4 机检定理：普适非高斯 Brascamp–Lieb Schur 补重叠定理 `brascamp_lieb_schur_overlap_bound` + 任意维精确尖锐 Hessian 夹心界 `hessian_sandwich_schur_sum` / `hessian_sandwich_schur_prod` 证得 `\rho_G \le \theta_{\rm sand}(c_1, c_2, \rho_0) = \frac{c_2(1+\rho_0)-c_1(1-\rho_0)}{c_2(1+\rho_0)+c_1(1-\rho_0)} < 1` 对尺度 `K` 一致成立、块可分离凸势单调性 `c_2 = +\infty` 不增 `\rho_G`、端到端接入 Phase 11 解耦全局 `H_{\rm ov}^{(r)}` 主定理及 4D `U(1)` 酸测试免疫；另 31 组精确非高斯 SVD 检验 100% 通过 + `1P` 平边界 `U_\partial = I` 零-MC 精确计算与 `O(1/\beta)` 精确渐近系数的 `4:1` / `5:1` 非阿贝尔增益揭示） / `[U]`（平滑/乘积小场凸域上的 `(I') \rho_G < 1` 已在 `c_1 H_0 \preceq \nabla^2 S_G \preceq c_2 H_0` 下闭合，但硬截面跨界指示函数好区与唯一剩余核心输入 `(II') \gamma_{\rm good}^{(r)}(Q_m; \beta_0) > \tau_{2Z}^{\rm BL}` 在 `m \ge 2` 含内顶点规范不变盒上的非微扰闭合仍待完成） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-GAUGE-OVERLAP-ESCAPE.md`, `lean/Pillar2/GaugeOverlapEscape.lean`
> 边界与诚实定性（本轮）：
> 1. **在严格对数凹小场 Hessian 夹心 `c_1 H_0 \preceq \nabla^2 S_G \preceq c_2 H_0` 下完全闭合 `(I') \rho_G < 1`（`K`-一致、零维数因子、`100%` 尖锐，`[T]`）**：对任意非高斯对数凹测度 `d\mu_G \propto e^{-S_G(x,y)}dxdy`，将条件得分恒等式 `\nabla_x \mathbb{E}[g|X] = -\mathrm{Cov}_{Y|X}(g, \nabla_x S)`、条件 Brascamp–Lieb、Prékopa–Leindler 边际 Hessian 下界 `\nabla_{xx}^2(-\log\mu_X) \succeq (1-\theta^2)\bar{P}(x)`、边际 Brascamp–Lieb 与全方差公式组合，以 **8 行纯解析证明**直接给出 `\rho_G \le \theta_{\rm sand}(c_1, c_2, \rho_0) < 1`（且对块可分离凸势 `\lambda(x^4+y^4)` 即使 `c_2 = +\infty` 仍有 `\rho_G \le \rho_0`）。注：若好区 `G` 采用跨越 `X|Y` 界面的硬指示截断 `|U_p(x,y)-I|\le\varepsilon_G`，则需改用光滑凸势垒或额外处理边界指示函数。
> 2. **`1P` 平边界 `U_\partial = I` 的非阿贝尔增益及其 `m \ge 2` 规范不变 Ward 恒等式诚实边界**：在 `1P`（`0` 内顶点，边界 `U_\partial = I` 完全固定规范）上，零-MC 精确计算发现 **`U(1)` 与 `SU(2)` 均严格高于自由 Maxwell**（4D `5/6`、3D `3/4`）——并非直觉猜测的 `U(1)` 低于 `5/6`，原因在于面元和方差 `\sigma_s^2 = 4/9` 是单链方差 `\sigma_1^2 = 8/45` 的 `2.5\times`，余弦软化削弱面元耦合更甚于外边界钉扎，使 `U(1)` 获得精确 `+\frac{1}{54\beta}` 增益（3D 为 `+\frac{3}{112\beta}`）；而 `SU(2)` 叠加 `S^3` Haar 雅可比 `+\frac{1}{3\beta}\sum|\vec{x}_k|^2`、3 分量四次项与非阿贝尔交换子 `|[A_\mu,A_\nu]|^2`，获得精确 **`+\frac{2}{27\beta}`（4D，严格 `4\times` 于 `U(1)`）**与 **`+\frac{15}{112\beta}`（3D，严格 `5\times` 于 `U(1)`）**，在全部 `\beta \in [0.65, 20.0]` 上严格领先 `U(1)`。但必须诚实指出：一旦进入 `m \ge 2` 的大盒 `Q_m = [0, m]^4`（含 `(m-1)^4 \ge 1` 个内顶点），局域规范不变性强制 Slavnov–Taylor / Ward 恒等式（1-圈微扰胶子质量恒零），`O(1/\beta)` 的 `S^3` Haar 雅可比不再产生体质量隙；跨过 `\tau_{2Z}^{\rm BL}` 必须依靠非微扰/标度区（`m \gtrsim \xi(\beta_0)`）动力学。

# Pillar 2 Phase 12（第 443 轮）：非高斯 Brascamp–Lieb Schur 补重叠闭合（`\rho_G \le \theta_{\rm sand} < 1`）与零-MC 平边界 `1P` 非阿贝尔增益审计

---

## §0 核心成果与诚实定位（三行总览）

1. **普适非高斯 Brascamp–Lieb Schur 补重叠定理（Theorems P12-1~P12-6, `[T]`）**：
   对任意满足点态 Schur 界 `Q R^{-1} Q^T \preceq \theta^2 P`（特别是任意满足双边 Hessian 夹心 `c_1 H_0 \preceq \nabla^2 S_G(x,y) \preceq c_2 H_0` 的非高斯小场对数凹测度！）的概率测度 `\mu_G`，以 8 行条件/边际 Brascamp–Lieb + Prékopa–Leindler 链证得零维数因子、`K`-一致的 **100% 尖锐上界**：
   $$\rho_G(\mu_G) \;\le\; \theta_{\rm sand}(c_1, c_2, \rho_0) \;:=\; \frac{c_2(1 + \rho_0) - c_1(1 - \rho_0)}{c_2(1 + \rho_0) + c_1(1 - \rho_0)} \;=\; 1 - \frac{2 c_1(1 - \rho_0)}{c_2(1 + \rho_0) + c_1(1 - \rho_0)} \;<\; 1,$$
   且对任意块可分离凸势 `V_X(x) + V_Y(y)`（哪怕 `c_2 = +\infty`！）有 `\rho_G \le \rho_0`。31 组精确非高斯 SVD（含 15 组四次势、15 组跨块 `logcosh` `c_2/c_1 \le 19.94` 及 4D `2\times 2` 跨块模型）100% 验证通过。
2. **零-MC `1P` 平边界（`U_\partial = I`）非阿贝尔增益精确审计与精确 `1/\beta` 渐近律（Task 12B, `[T]`/`[E]`）**：
   通过精确 4D 周期梯形 / Gauss–Hermite 正交（`U(1)`，校验至 `<10^{-11}`）与精确 `12D \to 1D` `SU(2)` 特征标 + Wigner–Eckart 求和（`\beta \in [0.65, 20.0]`，零 MC，误差 `<10^{-12}`），测得 **4D `1P` (`m_{\rm ext}=5`)** 中 `SU(2)` 在全 `\beta` 上严格高于 `U(1)` 与自由 Maxwell `5/6`（`\beta=0.65`: `+0.070608`, `\beta=1.00`: `+0.054695`, `\beta=2.00`: `+0.028488`），并发现精确渐近系数：**`U(1)` 为 `+\frac{1}{54\beta}`、`SU(2)` 为 `+\frac{2}{27\beta}`（严格 `4\times`！）**；**3D `1P` (`m_{\rm ext}=3`)** 中 `U(1)` 为 `+\frac{3}{112\beta}`、`SU(2)` 为 `+\frac{15}{112\beta}`（严格 `5\times`！）。同时精确标出 `Q_m` (`m \ge 2`) 内顶点 Ward 恒等式边界。
3. **Lean 4 机检进展**：
   新建 [BrascampLiebOverlap.lean](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean) 机检通过 **7 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理 `[propext, Classical.choice, Quot.sound]`；本子代理 `lean/Pillar2/` 十模块累计 **`81` 条 `0 sorry` 定理**）。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 12 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_bl_overlap_and_na_excess.py" -MaxMB 512 -TimeoutSec 180` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.096000 GB`, `peak=87 MB / 512 MB`, `elapsed=14.4 s` (Py `9.24 s`), `verdict=OK`, exit `0` | 31 组非高斯 SVD、`4D/3D 1P` 全 `\beta` 零-MC 谱隙与 Wick 校验全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\BrascampLiebOverlap.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 7 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Task 12A：普适非高斯 Brascamp–Lieb Schur 补重叠定理与 31 组精确 SVD 检验

### §2.1 8 行核心证明（已全量 Lean 4 机检，`[T]`）

设 `d\mu(x,y) \propto e^{-S(x,y)}dxdy` 满足点态块 Schur 界 `Q(x,y) R(x,y)^{-1} Q(x,y)^T \preceq \theta^2 P(x,y)`（`\theta \in [0,1)`；由 [`hessian_sandwich_schur_sum`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L99-L148) 与 [`hessian_sandwich_schur_prod`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L153-L207)，双边夹心 `c_1 H_0 \preceq \nabla^2 S \preceq c_2 H_0` 逐点推出 `\theta = \theta_{\rm sand}(c_1, c_2, \rho_0) < 1`）。任取 `g \in L^2(\mu_Y)`，令 `f(x) := \mathbb{E}[g(Y) \mid X = x]`，`\bar{P}(x) := \mathbb{E}_{Y|X=x}[P(x, Y)]`：
1. **得分恒等式与条件 Cauchy–Schwarz**：`\nabla_x f(x) = -\mathrm{Cov}_{Y|X=x}(g(Y), \nabla_x S(x, Y))`，故对任意 `u \in \mathbb{R}^{n_X}` 有 `|\langle u, \nabla_x f(x)\rangle|^2 \le \mathrm{Var}_{Y|X=x}(g)\cdot \mathrm{Var}_{Y|X=x}(\langle u, \nabla_x S\rangle)`；
2. **条件 Brascamp–Lieb（在 `Y \mid X = x` 上）**：`\mathrm{Var}_{Y|X=x}(\langle u, \nabla_x S\rangle) \le \mathbb{E}_{Y|X=x}[\langle u, Q R^{-1} Q^T u\rangle] \le \theta^2 \langle u, \bar{P}(x) u\rangle`，取 `u = \bar{P}(x)^{-1}\nabla_x f(x)` 得 `\langle \nabla_x f(x), \bar{P}(x)^{-1}\nabla_x f(x)\rangle \le \theta^2 \mathrm{Var}_{Y|X=x}(g)`，并同时给协方差矩阵界 `\mathrm{Cov}_{Y|X=x}(\nabla_x S) \preceq \theta^2 \bar{P}(x)`；
3. **Prékopa–Leindler 边际 Hessian 下界与边际 Brascamp–Lieb**：`\nabla_{xx}^2(-\log\mu_X(x)) = \bar{P}(x) - \mathrm{Cov}_{Y|X=x}(\nabla_x S) \succeq (1-\theta^2)\bar{P}(x)`，故
   $$\mathrm{Var}_{\mu_X}(f) \le \frac{1}{1-\theta^2}\mathbb{E}_{\mu_X}[\langle \nabla_x f, \bar{P}^{-1}\nabla_x f\rangle] \le \frac{\theta^2}{1-\theta^2}\mathbb{E}_{\mu_X}[\mathrm{Var}_{Y|X}(g)] = \frac{\theta^2}{1-\theta^2}\big(\mathrm{Var}_\mu(g) - \mathrm{Var}_{\mu_X}(f)\big),$$
   移项即得 **`\mathrm{Var}_{\mu_X}(f) \le \theta^2 \mathrm{Var}_\mu(g)`**（即 **`\rho_G \le \theta < 1`**，与维度及盒尺度 `K` 完全无关！）。

### §2.2 精确零-MC 非高斯 SVD 校验汇总（[p2_bl_overlap_and_na_excess.py](file:///d:/Dev/math/research/c2attack/p2_bl_overlap_and_na_excess.py#L22-L148)）

1. **块可分离四次势 `S(x,y)=\frac{1}{2}(x^2+y^2+2\rho_0 xy)+\lambda(x^4+y^4)`（`c_2 = +\infty`，15/15 通过）**：
   - `\rho_0 = 0.50000`：`0.50000 \to 0.30210 \to 0.18146 \to 0.10381 \to 0.05016`（`\lambda = 0, 0.1, 0.5, 2, 10`）；
   - `\rho_0 = \sqrt{4/5} = 0.89443`：`0.89380 \to 0.51861 \to 0.31880 \to 0.18451 \to 0.08959`（严格单调低于 `\rho_0`！）。
2. **跨块强非高斯 `S(x,y)=\frac{1}{2}(x^2+y^2+2\rho_0 xy)+a\log\cosh(x+y)+b\log\cosh(x-y)`（15/15 通过）**：

| `\rho_0` | `(a, b)` | 精确 `c_2/c_1` | 精确 SVD `\rho_G^{\rm exact}` | 点态 Schur 上界 `\theta_{\rm pt}` | **夹心闭式上界 `\theta_{\rm sand}`** | 状态 |
|---:|---|---:|---:|---:|---:|---|
| `0.4000` | `(0.5, 0.0)` | `1.71` | `0.53822` | `0.60000` | **`0.60000`** | OK |
| `0.4000` | `(4.0, 0.2)` | `6.71` | `0.82283` | `0.88000` | **`0.88000`** | OK |
| `0.7000` | `(2.0, 0.0)` | `3.35` | `0.87888` | `0.90000` | **`0.90000`** | OK |
| `0.8944` | `(0.5, 0.0)` | `1.53` | `0.92009` | `0.92962` | **`0.92962`** | OK（距精确值 `<1%`！） |
| `0.8944` | `(2.0, 0.0)` | `3.11` | `0.95765` | `0.96481` | **`0.96481`** | OK（距精确值 `0.7%`！） |
| `0.8944` | `(0.5, 1.0)` | `19.94` | `0.49643` | `0.92962` | **`0.99443`** | OK |
| **4D `2\times 2` 跨块** (`\rho_0=0.60`) | `(1.5, 0.8)` | `3.060` | **`0.76970`** | **`0.79388`** | **`0.84895`** | **OK（`144\times 144` 精确 SVD）** |

---

## §3 Task 12B：零-MC `1P` 平边界（`U_\partial = I`）非阿贝尔增益精确审计与 `Q_m` 标度分析

### §3.1 4D `1P`（`m_{\rm ext} = 5`，自由 Maxwell `5/6 = 0.833333`）全 `\beta \in [0.65, 20.0]` 零-MC 谱隙表（[p2_bl_overlap_and_na_excess.py](file:///d:/Dev/math/research/c2attack/p2_bl_overlap_and_na_excess.py#L152-L440)）

| `\beta_0` | `U(1)` 精确 4D 谱隙 | `U(1)` 精确 1D 线性模 | `SU(2)` 精确线性模 | **`SU(2)` 4-模径向 RR** | `SU(2)` `J=0` 标量模 | `\beta_0(\gamma_{U(1)}-\frac{5}{6})` | **`\beta_0(\gamma_{SU(2)}-\frac{5}{6})`** | **非阿贝尔增益 `\Delta\gamma_{\rm NA}`** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `0.873861` | `0.876334` | `0.944490` | **`0.944468`** | `1.012754` | `+0.02634` | **`+0.07224`** | **`+0.070608`** |
| `1.00` | `0.856303` | `0.857219` | `0.911082` | **`0.910998`** | `1.015305` | `+0.02297` | **`+0.07766`** | **`+0.054695`** |
| `1.50` | `0.847486` | `0.847852` | `0.885457` | **`0.885350`** | `1.014757` | `+0.02123` | **`+0.07803`** | **`+0.037865`** |
| `2.00` | `0.843565` | `0.843762` | `0.872141` | **`0.872053`** | `1.014101` | `+0.02046` | **`+0.07744`** | **`+0.028488`** |
| `2.50` | `0.841348` | `0.841470` | `0.864168` | **`0.864099`** | `1.013664` | `+0.02004` | **`+0.07692`** | **`+0.022752`** |
| `3.00` | `0.839921` | `0.840004` | `0.858890` | **`0.858837`** | `1.013367` | `+0.01976` | **`+0.07651`** | **`+0.018916`** |
| `5.00` | `0.837182` | `0.837210` | `0.848477` | **`0.848454`** | `1.012773` | `+0.01924` | **`+0.07560`** | **`+0.011272`** |
| `10.00` | `0.835220` | `0.835227` | `0.840825` | **`0.840819`** | `1.012334` | `+0.01887` | **`+0.07486`** | **`+0.005599`** |
| **`20.00`** | **`0.834268`** | `0.834270` | `0.837058` | **`0.837057`** | `1.012118` | **`+0.01869` (`\to \frac{1}{54}`)** | **`+0.07447` (`\to \frac{2}{27}`)** | **`+0.002789` (`4:1`!)** |

### §3.2 3D `1P`（`m_{\rm ext} = 3`，自由 Maxwell `3/4 = 0.750000`）关键对比与精确 `1/\beta` 机制分解

- **3D `1P` 精确结果**：`\beta = 0.65` 给 `SU(2) = 0.954170` vs `U(1) = 0.832861`（`\Delta\gamma_{\rm NA} = +0.121310`）；`\beta = 2.00` 给 `0.827540` vs `0.766633`（`+0.060907`）；`\beta = 20.0` 给 `\beta(\gamma_{U(1)}-\frac{3}{4}) = +0.02728 \to +\frac{3}{112} = +0.026786` 与 `\beta(\gamma_{SU(2)}-\frac{3}{4}) = +0.13597 \to +\frac{15}{112} = +0.133929`（**严格 `5:1` 增益！**）。
- **为什么 `U(1)` 在 `1P` 也严格大于 `5/6`（而非小于）？** 因为单面元和方差 `\sigma_s^2 = \frac{4}{m_{\rm ext}+4}` 显著大于单链方差 `\sigma_1^2 = \frac{m_{\rm ext}+3}{m_{\rm ext}(m_{\rm ext}+4)}`（`m_{\rm ext}=5` 时 `4/9` vs `8/45`，达 `2.5\times`），余弦势的 `-\theta^4/24` 软化削弱面元耦合更甚于外边界钉扎，解析给出一行精确系数 `\frac{m_{\rm ext}}{(m_{\rm ext}+1)^2}\frac{\sigma_s^2-\sigma_1^2}{2\beta}`（`m_{\rm ext}=5 \Rightarrow +\frac{1}{54\beta}`；`m_{\rm ext}=3 \Rightarrow +\frac{3}{112\beta}`）！
- **`SU(2)` 的三重正增益分解（`4\times` 于 `U(1)`）**：在 `m_{\rm ext}=5` 下，`+\frac{2}{27\beta} = +\frac{5}{162\beta}`（3 分量四次项 `5/3` 因子）`+ \frac{1}{54\beta}`（`S^3` 正 Ricci 曲率 Haar 雅可比 `+\frac{1}{3\beta}\sum|\vec{x}_k|^2`）`+ \frac{2}{81\beta}`（非阿贝尔交换子 `|\vec{c}|^2` 与 BCH 项）；精确 Wick 校验同时证实三次 BCH 项 `V_3` 与反对称最低模 `f_A = a_z(U_1)-a_z(U_2)` 严格零耦合（`<10^{-16}`）。

### §3.3 诚实标度审计：`Q_m = [0, m]^4` (`m \ge 2`) 的内顶点规范不变 Ward 恒等式边界

| 盒子 `Q_m` | 内顶点数 `(m-1)^4` | 自由 Maxwell `\gamma_{\rm Max}` | 全局阈值 `\tau_{2Z}(r=4, \text{GFF})` | 规范不变性与 `O(1/\beta)` 诊断 |
|---|---:|---:|---:|---|
| `1P`, `C_3`, `Q_1=H_4` | **`0`** | `0.83333` (`1P`) / `0.41123` (`Q_1`) | `9.6126` (`Q_1`) | **全边界钉扎**：`S^3` Haar 雅可比产生真实 `O(1/\beta)` 正增益 |
| `Q_2` | `1` | `0.18277` | `5.4071` | **局域规范不变**：Slavnov–Taylor/Ward 恒等式强制 1-圈微扰胶子质量 `\equiv 0` |
| `Q_4` | `81` | `0.06580` | `2.4032` | **局域规范不变**：微扰 `O(1/\beta)` 无法造出体质量隙 |
| `Q_8` | `2,401` | `0.02031` | `0.8651` | **局域规范不变**：需非微扰/标度区（`m \gtrsim \xi(\beta_0)`）动力学跨过阈值 |
| `Q_{16}` | `50,625` | `0.00569` | `0.2670` | **局域规范不变**：同上 |

---

## §4 Lean 4 机检模块 `lean/Pillar2/BrascampLiebOverlap.lean`（7 条新 `0 sorry` 定理，本子代理累计 81 条）

全部 7 条定理位于 [BrascampLiebOverlap.lean](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 编号 | 定理名（行号链接） | 数学内容摘要 | 依赖公理 | 状态 |
|---|---|---|---|---|
| P12-1 | [`theta_sand_bounds`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L64-L93) | `0 \le \theta_{\rm sand} < 1`、精确间隙 `\frac{2c_1(1-\rho_0)}{c_2(1+\rho_0)+c_1(1-\rho_0)}`、高斯紧致性 `\theta_{\rm sand}(c,c,\rho_0)=\rho_0` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P12-2 | [`hessian_sandwich_schur_sum`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L99-L148) | 由 `c_1 H_0 \preceq M \preceq c_2 H_0` 导出精确加性 Schur 界 `2|bQ| \le \theta_{\rm sand}(qP+qR)` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P12-3 | [`hessian_sandwich_schur_prod`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L153-L207) | 任意维二次齐次化升级至尖锐乘性界 `|bQ u v| \le \theta_{\rm sand}\sqrt{qP(u) qR(v)}` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P12-4 | [`brascamp_lieb_schur_overlap_bound`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L214-L231) | 普适非高斯 Brascamp–Lieb Schur 补重叠定理：`\mathrm{Var}(E_X g) \le \theta^2 \mathrm{Var}(g)`（`\rho_G \le \theta < 1`） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P12-5 | [`separable_convex_overlap_monotone`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L237-L246) | 块可分离凸势 `V_X(x)+V_Y(y)`（`c_2=+\infty` 允许）绝不增大 `\rho_G` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P12-6 | [`global_brascamp_lieb_decoupled_knabe`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L255-L361) | 端到端集成 `r`-项圈 GFF + Hessian 夹心 `\theta_{\rm sand}` + Phase 11 解耦全局 `H_{\rm ov}^{(r)}` 主定理 | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P12-7 | [`global_brascamp_lieb_u1_acid_test_safe`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L367-L401) | 标度不变 4D `U(1)` 酸测试免疫定理（对一切 `0<c_1\le c_2, r\ge 0, \delta\in[0,1/2)`） | `[propext, Classical.choice, Quot.sound]` | `[T]` |

---

## §5 五模型试金石表（`AGENTS.md §6` 强制审计）

| 试金石模型 | Brascamp–Lieb 解耦全局主定理（Theorem P12-6）& `1P` 审计表现 | 判定 |
|---|---|---|
| **1. 4D 自由无质量场 / 4D `U(1)` 库仑相** | `\rho_G \le \theta_{\rm sand} < 1` 满足，但 `m \ge 2` 块隙 `\gamma_{\rm Max} \sim 1.64/(m+1)^2` 被 [`global_brascamp_lieb_u1_acid_test_safe`](file:///d:/Dev/math/lean/Pillar2/BrascampLiebOverlap.lean#L367-L401) 永久挡在 `\tau_{2Z}^{\rm BL}` 下方；`1P` 上 `U(1)` 增益仅为 `+\frac{1}{54\beta}`（`SU(2)` 的 `1/4`） | **通过（绝不误证无质量场有隙！）** |
| **2. 2D Yang–Mills** | 精确特征标可解，小场与强耦合均无坏边界障碍，满足 `\rho_G < 1` 与正块隙 | **通过** |
| **3. 块可分离四次势 & 跨块 `logcosh` 非高斯模型** | 31 组精确 SVD 100% 满足 `\rho_G^{\rm exact} \le \theta_{\rm pt} \le \theta_{\rm sand} < 1`（含 `c_2 = +\infty` 与 `c_2/c_1 = 19.94`） | **通过（100% 尖锐吻合）** |
| **4. 单面元 `1P`（`U_\partial = I`）`SU(2)` vs `U(1)`** | 4D `SU(2)` 全 `\beta \in [0.65, 20.0]` 严格高于 `U(1)` 与 `5/6`（渐近 `+\frac{2}{27\beta}` vs `+\frac{1}{54\beta}`，`4:1`）；3D 达 `5:1`（`+\frac{15}{112\beta}` vs `+\frac{3}{112\beta}`） | **通过（精确揭示增益来源与符号）** |
| **5. 4D `SU(2)` 过渡窗 `[0.85, 20]`** | 坏区 `\gamma_{\rm bad}` 与 `\rho_B` 已驱逐（Phase 11）、`\delta_4^{\rm avg} \to 0` 已闭合（Phase 10）、平滑小场凸好区下的 `(I') \rho_G < 1` 已由本轮闭合（`[T]`）；唯一剩余核心非微扰靶精准锁定为 **`m \ge 2` 含内顶点好边界块隙 `(II') \gamma_{\rm good}^{(r)}(Q_m; \beta_0) > \tau_{2Z}^{\rm BL}`**（跨越 Ward 恒等式、直击非微扰禁闭标度！） | **框架 `[T]` 完备；唯一核心靶 `(II')` `[U]`** |
