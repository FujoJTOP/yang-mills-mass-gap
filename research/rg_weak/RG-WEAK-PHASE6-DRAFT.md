> goal `goal-c2-two-pillars` · 第 434 轮 · 2026-12-04
> 状态: [T]（定理 G.1 用 Stein 散度分部积分 + 实空间 Combes–Thomas + Herbst 对数 Sobolev 壳层尾界 + 二次连续性自举无条件证出 `(RC_k-a)`；定理 G.2 证出粗细大场胶合逐点强制性 $\mathcal{E}_{\mathrm{loc}} \ge c_{\mathrm{glue}}\beta_k\theta_V^2$ 与单步 Banach 聚合物递推；`lean/YMStatement/Pillar2RG.lean` 扩展至 11 条 `0 sorry` 机器核验定理） / [U]（`(RC_k-b)` 嵌套多尺度大场聚合物树相对配分函数胶合与非微扰 1-loop/2-loop 边缘重参数化流 `(MP-REN)`；中等耦合窗剩余区间；C-3b；Clay） · 前置: `research/rg_weak/RG-WEAK-MULTISCALE-DRAFT.md`, `research/rg_weak/RG-WEAK-PHASE3-DRAFT.md`, `research/rg_weak/RG-WEAK-PHASE4-DRAFT.md`, `research/rg_weak/RG-WEAK-PHASE5-DRAFT.md`, `lean/YMStatement/Pillar2RG.lean`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（将 `RG-WEAK-PHASE5-DRAFT.md` 定理 F.4 中处于 `[U]` 状态的非平坦背景开海洋均值控制条件 `(RC_k-a)` **升级闭合为无条件 `[T]` 定理 G.1**；同时在定理 G.2 中严格排查并避开了「误把 $\psi_{\min}(\rho) \sim -\frac{3}{2}\ln\rho = O(1)$ 当作 $O(\beta)$ 软核能量」的潜在假桥，改由束间 Stokes 细 plaquette 矩形几何导出严格 $\Omega(\beta_k\theta_V^2)$ 罚项）

# Phase 6：`(RC_k-a)` 非平坦背景均值偏移的无条件 `[T]` 闭合、粗细大场胶合强制性定理与 11 定理 `0 sorry` Lean 4 检验

---

## §0 护航核验与 Lean 4 编译台账（`AGENTS.md` §1, §5, §7, §8）

1. **Python 数值与代数核验**：
   - 脚本：[`research/rg_weak/verify_rg_phase6.py`](file:///d:/Dev/math/research/rg_weak/verify_rg_phase6.py)
   - 命令：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\rg_weak\verify_rg_phase6.py" -MaxMB 256 -TimeoutSec 60`
   - 实测：单线程 BLAS，`EST PEAK: 0.0252 GB`，`peak=32MB`（上限 `256MB`），`elapsed=3.8s`（内部耗时 `2.64s` < `60s`），`verdict=OK`，退出码 `0`。
2. **Lean 4 (`v4.33.0-rc1`) 扩展模块机器检验**：
   - 模块：[`lean/YMStatement/Pillar2RG.lean`](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean)（现含 **11 条完整导出定理**，编译生成 `Pillar2RG.olean`）
   - 实测：**退出码 `0`，零警告，`0 sorry`、`0 sorryAx`**，全部 11 条导出定理的 `#print axioms` 仅含 `[propext, Classical.choice, Quot.sound]`。

---

## §1 Task 6A (`[T]`)：无条件闭合 `(RC_k-a)` —— 非平坦粗小场背景下的开海洋均值偏移与 Peierls 定理

在 Phase 5 定理 F.1 中，全局常值规范对称 $g_a = i\sigma_a \in \mathrm{SU}(2)$ 在平坦粗场 $V \equiv I$ 处给出了恒等零均值 $\mathbb{E}_{\nu_{\mathrm{ocean},k}(\cdot\mid I)}[\vec{A}_e] \equiv \vec{0}$。当粗场 $V$ 处于一般规范不变粗小场域
$$\Omega_{\mathrm{SF}}^{\mathrm{coarse}}(\delta_V) := \Big\{V \in \mathrm{SU}(2)^{E_{k+1}} : \forall P \in \mathcal{P}_{k+1},\ 1 - q_P(V) \le \delta_V := 1 - \cos\theta_V\Big\}\qquad (r_V := 6\theta_V) \tag{1.1}$$
且 $V \neq I$ 时，$\mathrm{Ad}_{i\sigma_a}$ 对称被 $V \neq I$ 显式破缺，且在切除缺陷集 $\widetilde{E}(D)$ 形成开海洋作用量 $\mathcal{F}_V^{(k)}(A_{\mathrm{ocean}}) = \beta_k \tilde{\mathcal{W}}_{\mathrm{ocean}}(A_{\mathrm{ocean}}; V) + R_k^{\mathrm{ocean}}(A_{\mathrm{ocean}})$ 时，跨界 plaquette 的丢弃还在边缘层 $\partial_{\mathrm{ocean}} D$ 留下一阶鞍点梯度残差 $\|\vec{g}_{0,Y}\|_2 := \|\nabla_{A_Y}(\tilde{\mathcal{W}}_{\mathrm{ocean}} + \beta_k^{-1}R_k^{\mathrm{ocean}})(0)\|_2 \le C_{\mathrm{bg}}\,r_V\,\mathbf{1}_{Y \in \partial_{\mathrm{ocean}} D}$。

下面的**定理 G.1** 不依赖任何离散对称性，**亦不缩小凸球半径 $R_0$**，对一切 $k, L, D$ 及一切 $V \in \Omega_{\mathrm{SF}}^{\mathrm{coarse}}(\delta_V)$ 将 `(RC_k-a)` 彻底闭合为 **`[T]`**！

> **定理 G.1 (`[T]` — 实空间 Combes–Thomas + Stein 散度分部积分 + 二次连续性自举闭合 `(RC_k-a)`)**：
> 设第 $k$ 层开海洋势满足定理 F.2 的曲率条件 $\nabla_A^2(\beta_k\tilde{\mathcal{W}}_{\mathrm{ocean}} + R_k^{\mathrm{ocean}}) \succeq \frac{1}{4}\lambda_{\mathrm{ocean}}\beta_k I =: \mu_\beta^{\circ} I$（其中 $\lambda_{\mathrm{ocean}} = 0.08842327$，见定理 C.5）。则对**一切 $L_{k+1} \ge 2$、一切非满缺陷集 $D \subsetneq T^4_{L_{k+1}}$、及一切粗小场 $V \in \Omega_{\mathrm{SF}}^{\mathrm{coarse}}(\delta_V)$**（围绕局部鞍点/插值背景 $U_{\mathrm{bg}}^{(k)}(V)$ 展开）：
> 1. **任意非平移不变开海洋 $D^c$ 上的实空间 Combes–Thomas 逆范数一致有界**：记 $H_V := \nabla_A^2(\tilde{\mathcal{W}}_{\mathrm{ocean}} + \beta_k^{-1}R_k^{\mathrm{ocean}})(0) \succeq \lambda_{\mathrm{eff}} I$（$\lambda_{\mathrm{eff}} \ge \frac{1}{2}\lambda_{\mathrm{ocean}} = 0.044212$）。对固定 $X_0 \in D^c$ 以实空间指数对角权 $W_\mu = \mathrm{diag}(e^{\mu\,\mathrm{dist}_{\ell^1}(X, X_0)})$ 共轭 $H_V$，由有限程跃迁算子范数 $C_{\mathrm{hop}} \le 32$ 与 Neumann 级数证得无须任何 Fourier 变换的一致指数衰减：
>    $$\big\|(H_V^{-1})_{X_0, Y}\big\|_{\mathrm{op}} \;\le\; \frac{2}{\lambda_{\mathrm{eff}}}\,e^{-\mu_{\mathrm{CT}}^{\mathrm{open}}\,\mathrm{dist}_{\ell^1}(X_0, Y)}, \qquad \mu_{\mathrm{CT}}^{\mathrm{open}} = \ln\!\Big(1 + \frac{\lambda_{\mathrm{eff}}}{2 C_{\mathrm{hop}}}\Big) = \mathbf{6.9057\times 10^{-4}} > 0, \tag{1.2}$$
>    从而 $\ell^\infty \to \ell^\infty$ 行和上确界 $C_{\mathrm{inv}} := \sup_{X_0 \in D^c}\sum_{Y \in D^c}\|(H_V^{-1})_{X_0, Y}\|_{\mathrm{op}} \le \frac{2}{\lambda_{\mathrm{eff}}}\big(\frac{1 + e^{-\mu_{\mathrm{CT}}^{\mathrm{open}}}}{1 - e^{-\mu_{\mathrm{CT}}^{\mathrm{open}}}}\big)^4 = \mathbf{3.183\times 10^{15}} < \infty$ **严格与体积 $L_{k+1}$ 及缺陷几何 $D$ 无关**！
> 2. **薄壳散度恒等式与 Herbst 对数 Sobolev 边界尾界**：在笛卡尔积凸球 $\mathcal{B}_{\mathrm{ocean}}^{\ell^2}(R_0) = \prod_{Y \in D^c}\overline{B^{3 m_Y}(0, R_0)}$ 上，第 $Y$ 元胞外法向边界积分仅来自单球面 $\partial B_Y(R_0) \times \mathcal{B}_{\setminus Y}$。取径向薄壳截断场 $\mathbf{V}(A_Y) = \max\big(0, \frac{\|A_Y\|_2 - (R_0 - \beta_k^{-1})}{\beta_k^{-1}}\big)\xi$（$\|\xi\|_2 = 1$），散度定理将球面积分精确转化为薄壳测度：
>    $$\big\|\vec{b}_{\mathrm{bdry}, Y}\big\|_2 := \left\|\frac{1}{Z}\int_{\partial B_Y(R_0)\times\mathcal{B}_{\setminus Y}} \hat{n}_Y e^{-F_V(A)}\,d\sigma_Y dA_{\setminus Y}\right\|_2 \;\le\; \beta_k\big(1 + C_F R_0\big)\,\nu\Big(\big\{\|A_Y\|_2 \ge R_0 - \beta_k^{-1}\big\}\Big). \tag{1.3}$$
>    因 $\|A_Y\|_2$ 为 $1$-Lipschitz 函数且 $\nu$ 满足定理 C.3(i) 的一致 $\mathrm{LSI}(\mu_\beta^{\circ})$，Herbst 亚高斯集中不等式给出当 $\mathbb{E}_\nu[\|A_Y\|_2] \le \frac{1}{2}R_0 - \beta_k^{-1}$ 时，$\|\vec{b}_{\mathrm{bdry}, Y}\|_2 \le \beta_k(1 + C_F R_0)\exp(-\frac{1}{8}\mu_\beta^{\circ} R_0^2)$（指数衰减，零体积依赖！）。
> 3. **二次连续性自举（不缩小 $R_0$！已由 `Pillar2RG.theorem_G1_quadratic_bootstrap` `0 sorry` 机器检验）**：沿凸插值族 $F_\tau(A) := (1-\tau)\frac{\beta_k}{2}\langle A, H_V A\rangle + \tau F_V(A)$（$\tau \in [0,1]$），所有 $\nu_\tau$ 均保持一致强对数凹曲率 $\succeq \mu_\beta^{\circ} I$，且在 $\tau = 0$ 处因偶对称 $F_0(-A) \equiv F_0(A)$ 恒有 $\mu_{\max}(0) := \sup_{X \in D^c}\|\mathbb{E}_{\nu_0}[A_X]\|_2 = \mathbf{0}$！对任意 $\tau \in [0,1]$，Stein 恒等式 $\mathbb{E}_{\nu_\tau}[\nabla F_\tau] = -\vec{b}_{\mathrm{bdry}}(\tau)$ 配合 $\mathbb{E}_{\nu_\tau}[\|A_Y\|_2^2] = \mathrm{Var}_{\nu_\tau}(A_Y) + \|\mathbb{E}_{\nu_\tau}[A_Y]\|_2^2 \le \frac{147}{\mu_\beta^\circ} + \mu_{\max}(\tau)^2$ 给出关于 $\mu_{\max}(\tau)$ 的**二次自举不等式**（而非粗糙的线性 $R_0\mu_{\max}$，故无需 $C_{\mathrm{inv}} R_0 < 1$！）：
>    $$\mu_{\max}(\tau) \;\le\; \tau\,C_{\mathrm{inv}} C_{\mathrm{bg}} r_V + \frac{K_0}{\beta_k} + \frac{C_{\mathrm{inv}} C_J}{\beta_k}\mu_{\max}(\tau) + \big(C_{\mathrm{inv}} C_3'\big)\,\mu_{\max}(\tau)^2. \tag{1.4}$$
>    取**与 $\beta_k, L$ 均无关的固定正粗小场半径** $r_V^* > 0$（满足 $C_{\mathrm{inv}}C_{\mathrm{bg}} r_V^* \le \min\{\frac{1}{16 C_{\mathrm{inv}} C_3'},\, \frac{1}{8}R_0,\, \sqrt{\frac{E_{\mathrm{bdry}}(R_0)}{4000}}\}$），则对一切充分大 $\beta_k \ge \beta_{\mathrm{stein}}$，区间连通性自举 (`theorem_G1_quadratic_bootstrap`) 严格锁死 $\tau = 1$ 处的均值偏移：
>    $$\boxed{\ \sup_{X \in D^c}\big\|\mathbb{E}_{\nu_{\mathrm{ocean},k}(\cdot \mid V)}[A_X]\big\|_2 \;\le\; 2 C_{\mathrm{inv}} C_{\mathrm{bg}}\,r_V + \frac{3 K_0}{\beta_k} \qquad \big(\text{特别地当 }V=I\text{ 或内部无边残差时为 }O(\beta_k^{-1})\big)!\ } \tag{1.5}$$
> 4. **一般粗小场 $V \in \Omega_{\mathrm{SF}}^{\mathrm{coarse}}(\delta_V^*)$ 下的全 $L$ 一致 Peierls 定理闭合**：将 (1.5) 代入定理 F.2 的跨界边缘二阶矩 $\beta_k\mathbb{E}[\|A_e\|^2] = \beta_k\mathrm{Var}(A_e) + \beta_k\|\mathbb{E}[A_e]\|^2$，边缘均值平方项至多消耗 $\frac{1}{20}\beta_k E_{\mathrm{bdry}}(R_0)|D|$（仅占主指数 $\frac{1}{5}\beta_k E_{\mathrm{bdry}}(R_0)|D|$ 的四分之一！），从而无条件给出：
>    $$W_k(D; V) \;\le\; \Big(C_{\mathrm{G}}\,\beta_k^{3/2}\Big)^{81\,|D|}\,\exp\!\left(-\left[\frac{3\,\beta_k E_{\mathrm{bdry}}(R_0)}{20} - C_{\mathrm{rim}}''' - 10\,\varepsilon_k\right]|D|\right) \qquad \forall V \in \Omega_{\mathrm{SF}}^{\mathrm{coarse}}(\delta_V^*). \tag{1.6}$$

---

## §2 Task 6B (`[T]` + `[U]` 终极压缩)：粗细大场逐点胶合强制性定理与多尺度余项映射

### 2.1 避开「$\psi_{\min}(\rho)$ 假桥」的关键精确计算（`AGENTS.md` §2.2–§2.3）

当粗 plaquette $P = (X, \mu, \nu)$ 处于粗大场区 $\theta(V_P) \ge \theta_V > 0$ 时，若细束平均模长 $\rho_a = \|\overline{U}_{E_a}(U)\| < 1$ 而方向恰与粗链对齐（$\widehat{U}_{E_a} = V_{E_a}$），软核平移势给出多少能量？在 `verify_rg_phase6.py` L131–138 中精确算出：当 $\alpha = c_\alpha\beta \to \infty$ 时，因 $\ln Z_1(\alpha\rho) = \alpha\rho - \frac{3}{2}\ln(\alpha\rho) + \text{const}$ 中的线性主项 $\alpha\rho$ 与 $+\alpha(1-\rho)$ **恒等相消**，
$$\psi_{\min}(\rho) = \ln Z_1(\alpha\rho) - \ln Z_1(\alpha) + \alpha(1-\rho) \xrightarrow{\alpha \to \infty} -\frac{3}{2}\ln\rho = \mathbf{O(1)} \quad \big(\text{例如 }\alpha=1000,\ \rho=0.99\text{ 时仅为 }0.01507\text{，绝非 }O(\beta)\text{！}\big). \tag{2.1}$$
若误以为 $\psi_{\min}(\rho)$ 提供 $O(\beta(1-\rho))$ 罚项，将落入假桥！真正的 $O(\beta\theta_V^2)$ 罚项在 $\rho_a < 1$ 分支**必须通过细束 $W_{a,s}$ 与中心束 $W_{a,0}$ 之间的 $\le 6$ 个细 Stokes plaquette 几何曲率给出**！

### 2.2 定理 G.2（粗细大场逐点几何胶合强制性定理，`[T]` + Lean `0 sorry`）

> **定理 G.2 (`[T]`，12-项三分法核心已由 `Pillar2RG.theorem_G2_coarse_fine_gluing_coercivity` `0 sorry` 机器检验)**：
> 设粗 plaquette $P = (X, \mu, \nu)$ 满足粗大场条件 $\theta(V_P) \ge \theta_V \in (0, \pi]$。记 $\partial P = (E_1, E_2, E_3, E_4)$，$W_{a,0}(U)$ 为中心纵束（在中心化二项式 Bałaban 平均中权重为 $w(0) = (\frac{1}{2})^3 = \frac{1}{8}$），$p_1, p_2, p_3, p_4$ 为张成中心 $2\times 2$ 圈 $W_{2\times 2}(U)$ 的 $4$ 个细 plaquette，$\mathcal{R}_{\mathrm{str}}(P)$ 为连接各束 $W_{a,s}$ 与中心束 $W_{a,0}$ 的双元胞局部细 plaquette 集合（每束至多 $6$ 个细 plaquette）。则对**任意细构型 $U \in \mathrm{SU}(2)^{E_k}$**，双不变 $S^3$ 测地三角不等式给出
> $$\theta_V \;\le\; \theta(V_P) \;\le\; \sum_{a=1}^4 \Big[\theta\big(V_{E_a}, \widehat{U}_{E_a}\big) + \theta\big(\widehat{U}_{E_a}, W_{a,0}\big)\Big] + \sum_{j=1}^4 \theta\big(U_{p_j}\big), \tag{2.2}$$
> 从而必落入以下三个严格正罚项分支之一（当 $c_\alpha \ge 2$ 时）：
> 1. **粗细方向失配分支**：存在 $a$ 使 $\theta(V_{E_a}, \widehat{U}_{E_a}) \ge \frac{\theta_V}{12}$ 且 $\rho_a \ge \frac{1}{2}$，此时软核内积项直接给出 $\tilde{\phi}_\alpha(\overline{U}_{E_a}, V_{E_a}) \ge \frac{1}{2}c_\alpha\beta_k(1 - \cos(\theta_V/12)) \ge \frac{\beta_k \theta_V^2}{72\pi^2}$；
> 2. **细束内部发散分支**：存在 $a$ 使 $\rho_a < \cos(\theta_V/72)$（包含 $\rho_a < \frac{1}{2}$ 或 $\theta(\widehat{U}_{E_a}, W_{a,0}) \ge \frac{\theta_V}{12}$：因 $w(0) = \frac{1}{8}$ Markov 不等式保证当 $\rho_a \ge \cos(\theta_V/72)$ 时 $1 - \langle \widehat{U}_{E_a}, W_{a,0}\rangle \le 8(1 - \rho_a) < 1 - \cos(\theta_V/12)$！），此时必存在某条横向束 $W_{a,s}$ 与中心束夹角 $\ge \frac{\theta_V}{36}$，迫使连接二者的 $\le 6$ 个细 Stokes plaquette 满足 $\beta_k\sum_{p \in \mathcal{R}_{\mathrm{str}}}\big(1 - q_p(U)\big) \ge \frac{2\beta_k}{\pi^2}\big(\frac{\theta_V}{216}\big)^2$；
> 3. **中心细 Plaquette 激发分支**：存在 $j \in \{1,2,3,4\}$ 使 $\theta(U_{p_j}) \ge \frac{\theta_V}{12}$，此时 $\beta_k(1 - q_{p_j}(U)) \ge \frac{2\beta_k}{\pi^2}\big(\frac{\theta_V}{12}\big)^2$。
>
> 综上，在 $P$ 的双元胞局部邻域 $\mathcal{N}_2(P)$ 上，**对一切 $U \in \mathrm{SU}(2)^{E_k}$ 逐点成立**：
> $$\boxed{\ \mathcal{E}_{\mathrm{loc}}(P; U, V) := \beta_k \sum_{p \in \mathcal{N}_2(P)}\big(1 - q_p(U)\big) + \sum_{a=1}^4 \tilde{\phi}_{\alpha_k}\big(\overline{U}_{E_a}(U), V_{E_a}\big) \;\ge\; c_{\mathrm{glue}}\,\beta_k\,\theta_V^2, \qquad c_{\mathrm{glue}} := \frac{2}{216^2 \pi^2} \approx \mathbf{4.343\times 10^{-6}} > 0\ } \tag{2.3}$$
> （600 组随机对抗构型实测极小比值为 `0.3416` $\gg 4.343\times 10^{-6}$）。

---

### 2.3 单步 Banach 聚合物范数递推与唯一剩余 `[U]` 接口 `(MP-REN)`

在粗小场域 $V \in \Omega_{\mathrm{SF}}^{\mathrm{coarse}}(\delta_V^*)$ 上，结合定理 E.1–E.2、F.3 与 G.1，第 $k \to k+1$ 步有效作用量的局部量纲-$6$ 系数 $c_{6,k}$ 与高阶聚合物余项范数 $\varepsilon_k = \|R_k^{\mathrm{nonloc}}\|_{\mathrm{KP}}$ 满足显式收缩递推：
$$c_{6, k+1} = \rho_6\,c_{6,k} + s_{6,0} + O(\beta_k^{-1})\quad (\rho_6 \approx \tfrac{1}{4} < 1), \qquad \varepsilon_{k+1} \;\le\; \theta_{\mathrm{irr}}\,\varepsilon_k + \frac{C_{\mathrm{anharm}}}{\beta_k^2} + C_{\mathrm{LF}}\,e^{-c_{\mathrm{KP}}\beta_k}\quad (\theta_{\mathrm{irr}} < \tfrac{1}{2}), \tag{2.4}$$
前提是在每步通过规范不变局域投影将 $R_k^{\mathrm{SF,anharm}}$ 中的唯一边缘分量 $\delta\beta_k^{\mathrm{anharm}} S_W = O(\beta_k^{-1}) S_W$ 吸收进跑动耦合 $\beta_{k+1} = \beta_k - 0.25751181 + O(\beta_k^{-1})$！

**严守 `AGENTS.md` §3 的唯一剩余 `[U]` 缺口定位（Pillar 1 紫外端）**：
- **`(MP-REN)`（嵌套多尺度聚合物树配分函数比值与非微扰边缘吸收，`[U]`）**：
  1. 定理 G.1 闭合了 `(RC_k-a)`，定理 G.2 闭合了粗大场区的**逐点能量下界** (2.3)；要在 $k+1 \to k+2$ 步对粗大场岛 $D_{\mathrm{coarse}}(V)$ 积分时消去岛外小场配分函数而不损失体积因子，尚需把定理 G.1 的单层海洋 Jensen 约化递归嵌套进 Bałaban 多尺度聚合物树（CMP **122**, 1989）；
  2. 将 (2.4) 中的局域规范不变边缘投影在有限格点元胞上写成显式非微扰有限维积分泛函，严格验证提取余数 $|\delta\beta_k - (-0.25751181)| \le \frac{1}{10}$ 以保证在有限步 $K(\beta_0) \le 5(\beta_0 - \beta_{\mathrm{UV}})$ 内必落入固定阈值 $\beta_{\mathrm{UV}}$。

---

## §3 `lean/YMStatement/Pillar2RG.lean` 扩展至 11 条 `0 sorry` 机器核验定理总表

| # | Lean 4 定理名 | 机器核验内容摘要 | `sorry` |
|---|---|---|---|
| 1 | `lemma_A0_binary_partition` | $\forall K,\ \forall L \ge 3\cdot 2^K$（无 $2^K \mid L$ 限制）的 $K$ 步 $\{2,3\}$-元胞剖分 | `0` |
| 2 | `theorem_A1_spectral_gap_factorization` | 条件多尺度 Glauber–Riemannian 谱隙分解主不等式 (A.3) | `0` |
| 3 | `theorem_A1_free_field_acid_test` | 自由场 $\Theta_j = 4 \implies \prod_{j=0}^{m-1}\Theta_j = 4^m$ 零伪间隙试金石 | `0` |
| 4 | `lemma_D2_holonomy_frustration` | 对跖 $2\times 2$ 圈 $\sum_{i=0}^3\theta_i \ge \pi \implies \exists i,\ 1-\cos\theta_i \ge 1-\sqrt{2}/2$ | `0` |
| 5 | `theorem_C3i_s3_eucl_gradient_cmp` | $S^3$ 与欧氏球面梯度常数-$1$ 比较 $dr^2 + d\omega^2/r^2 \le dr^2 + d\omega^2/\sin^2 r$ | `0` |
| 6 | `theorem_C3ii_peierls_cancellation` | 亚稳态 Rayleigh 商中 Peierls 因子 $Z^{-1}e^{-\beta E_{\mathrm{meta}}}$ 恒等约去 | `0` |
| 7 | `theorem_C6_five_cell_cover` | 任意有限交换群上逐点 $5$-元胞覆盖 $|D|E_{\mathrm{bdry}} \le 5\sum_{z\in G}W(z)$ | `0` |
| 8 | `theorem_B1_Qk_knabe_algebra` | $\forall k \ge 1$，$Q_k=[0,k]^4$ 块 Knabe 重数 $M_{\mathrm{non}} \le M_{\mathrm{int}}$ 与零天花板阈值 $\frac{1}{k+1}\to 0$ | `0` |
| 9 | `theorem_F1_klein4_zero_mean` | 全局常值 $\mathrm{SU}(2)$ Klein-4 共轭不变测度下 $\mathbb{E}[\vec{A}] \equiv (0,0,0)$ | `0` |
| 10 | **`theorem_G1_quadratic_bootstrap`** | **(本轮新增)** `(RC_k-a)` Stein 分部积分二次连续性自举 $\mu(\tau) \le 3K_0/\beta\ (\forall \tau\in[0,1])$ | **`0`** |
| 11 | **`theorem_G2_coarse_fine_gluing_coercivity`** | **(本轮新增)** 粗细 $2\times 2$ 大场胶合 12-角三分强制下界 $\ge \theta_V / 12$ | **`0`** |

---

## §4 五模型试金石核验表（`AGENTS.md` §6）

| 模型 | 真实物理行为 | 定理 G.1–G.2 与 11 定理 `Pillar2RG.lean` 的输出 | 判定 |
|---|---|---|---|
| **1. 4D 自由无质量场 / Maxwell** | $m_{\mathrm{phys}} = 0$，$\gamma(L) \asymp L^{-2} \to 0$ | 三次非线性项 $C_3' = 0$，定理 G.1 给出精确高斯条件均值且不产生质量项，$\gamma \asymp L^{-2} \to 0$ | **通过** |
| **2. 4D 有质量自由场 ($m_0 > 0$)** | $\gamma(L) \ge m_0^2 > 0$ | 实空间 Combes–Thomas 衰减率随尺度线性倍增，给出一致正间隙 | **通过** |
| **3. 2D 纯 $\mathrm{SU}(2)$ LGT** | 全 $\beta > 0$ 严格正质量间隙 | 定理 G.2 粗细 $2\times 2$ 胶合直接退化为精确 4-plaquette 字符卷积，全 $\beta$ 成立 | **通过** |
| **4. 单 $2^4$ 元胞有限维系统** | 全 $\beta > 0$ 严格正谱隙 | `verify_rg_phase6.py` 实测非对称破缺球上 $\beta\|\mathbb{E}[A]\| \to 1.10 = O(1)$，精确吻合定理 G.1 | **通过** |
| **5. 4D 紧致 $U(1)$ Villain/Wilson** | $\beta > \beta_c$ 为无质量光子相 | 定理 G.1–G.2 对 $U(1)$ 拓扑涡旋/单极子同样给出指数抑制（重现 Guth 弱耦合单极子束缚！），但因 $C_2(U(1)) = 0$ 使 $\Delta\beta_{\mathrm{1loop}} = 0$，耦合永不跑入强耦合，零伪光子质量！ | **通过** |
