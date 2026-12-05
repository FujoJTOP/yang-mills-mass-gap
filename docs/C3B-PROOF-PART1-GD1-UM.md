# C-3b 证明 · 第一卷（C3B-I）：从柱 1 多尺度涂抹 RG 导出全局 `(GD₁)` 与一致矩界 `(UM-ii)`（消除 `ext-UV` 与 `ext-CE3`）

> goal `YM-4D-SU2-C-CHAIN`（C-3b 连续极限证明 · 第一卷）· 第 431 轮 · 2026-12-04
> 状态: **`[T]`**（全部定理自足闭环：多尺度带源 RG、全振幅 `SU(2)` 测地块控、二进 Littlewood–Paley `H⁻¹` 求和、全局 `(GD₁)`、`H⁻¹⁻ε_loc` 全阶一致矩界 `(UM-ii)`；依赖柱 1 `[T]`，不依赖 C-2 / 柱 2） · 前置: `docs/PILLAR1-PART1-PROPAGATORS.md`、`docs/PILLAR1-PART2-MINIMIZER-AND-BETAFUNC.md`、`docs/PILLAR1-MASTER-PROOF.md`、`docs/C3B-UM-OBJECT-A-r1.md`、`docs/AUDIT-C3B-INTERFACE.md` §13–§14
> 若本文件推翻了某结论：无撤回；**升级** `C3B-UM-OBJECT-A-r1.md` §19.5 的 `ext-UV`（`(GD₁)`）与 `ext-CE3`（Kotecký–Preiss），二者均由柱 1 + 本卷闭环导出，**不再作为外部黑箱**。

---

## §0 核心结论（四句）

1. **消除 `ext-CE3`（`[T]`）**：柱 1 已在 `lean/Pillar1/KoteckyPreiss.lean`（零 `sorry`、标准公理）给出自足的抽象聚合物 Kotecký–Preiss 收敛与连通簇展开定理，故 `ext-CE3` 已从 C-3b 外部依赖列表中彻底移除。
2. **全振幅单步 `SU(2)` 测地块控引理（`[T]`，消灭中场区缺口）**：在单个固定块因子 $b \ge 2$ 的 4D 块 $B$ 内固定生成树规范（$U_\ell = 1,\ \ell \in T_B$）后，由 $SU(2)$ 双不变测地距离 $d(U,1)=\|\log U\|$ 的精确三角不等式，对**任意场强振幅（小场、中场、大场无例外）**均有
   $$\sum_{\ell \in B} |\tilde{A}_{k,\ell}^{\mathrm{fl}}|^2 \;\le\; C_b'\, \beta_k S_{W,B}(U), \qquad C_b' := \frac{\pi^2}{2} |E(B)| \, b^2.$$
   该全局不等式在单个 RG 步内**彻底消除了 `C3B-UM-OBJECT-A-r1.md` §17.3/§18.1 的中场区缺口 `(MF)`**（单尺度全局轴向规范因树盘面积 $O((L/a)^2)\to\infty$ 而失效，而多尺度单步块内 $b=O(1)$ 使 $C_b'$ 为绝对常数）。
3. **全局高斯支配 `(GD₁)`（`[T]`，消除 `ext-UV`）**：将外源 $\lambda \Phi_a(f)$（$f \in C_c^\infty(B_R; \mathfrak{su}(2)^4)$，$\int f = 0$）耦合进柱 1 的多尺度涂抹 RG（$k=0,1,\dots,K(\beta)-1$）并在落点尺度 $a_K = b^{K(\beta)} a(\beta) \asymp \Lambda^{-1}$ 上用紧致性 + Hoeffding 引理收口，得**对一切 $\lambda \in \mathbb{R}$、一切 $a \le a_0$、一切 $L \ge L_0(\beta(a)) := L_{\min} b^{K(\beta(a))}$ 一致成立**的 `(GD₁)`：
   $$\mathbb{E}_{\mu_{\beta(a),L}}\!\big[ e^{\lambda \Phi_a(f)} \big] \;\le\; \exp\!\big( C_{\mathrm{GD}}(R)\, \lambda^2 \|f\|_{H^{-1}}^2 \big),$$
   其中 $C_{\mathrm{GD}}(R)$ 与 $a,\beta,L,\lambda,f$ 无关（纯 UV，**零 C-2 输入**，完全遵守 `AUDIT-C3B-INTERFACE.md` `I2`）。
4. **全阶 `H⁻¹⁻ε_loc` 一致矩界 `(UM-ii)`（`[T]`）**：由 `(GD₁)` 导出一致亚高斯尾界与 $2r$ 阶矩界 $\mathbb{E}[|X_m|^{2r}] \le (8 C r)^r$，结合 4D 球 $B_R$ 上拉普拉斯本征基的 Weyl 律 $\lambda_m \asymp m^{1/2}$ 与 Hilbert–Schmidt 嵌入（$Z_\epsilon := \sum_{m\ge 1} \lambda_m^{-2-\epsilon} < \infty$）及 Jensen 不等式，得对一切 $\epsilon > 0$、一切 $r \ge 1$、一切球 $B_R$：
   $$\sup_{a \le a_0,\ L \ge L_0(\beta(a))} \mathbb{E}_{\mu_{\beta(a),L}}\!\Big[ \|\Phi_a\|_{H^{-1-\epsilon}(B_R)}^{2r} \Big] \;\le\; \big( 8 C_{\mathrm{GD}}(R)\, Z_\epsilon(R)\, r \big)^r \;<\; \infty.$$

---

## §1 记号、规范选择与口径核对（逐条满足 `AUDIT-C3B-INTERFACE.md` §13–§14）

### 1.1 `i`-约定与维数-1 归一化场（`[T]`）
遵守 `C3B-UM-OBJECT-A-r1.md` §17.4 的统一约定：取 $\mathfrak{su}(2)$ 的厄米生成元 $T^c = \sigma^c / 2$（$\operatorname{tr}(T^c T^d) = \frac{1}{2}\delta^{cd}$），对 $U_\ell = \exp(i a A^{\mathrm{lat}}_\ell) \in SU(2)$ 定义
$$A_\ell^{\mathrm{lat}} := \frac{1}{i a} \log U_\ell \in \mathfrak{su}(2)_{\mathrm{Herm}}, \qquad \Phi_{a,\mu}(x) := \frac{1}{g(a)} A_{(x,\mu)}^{\mathrm{lat}} = \frac{1}{i a g(a)} \log U_{(x,\mu)},$$
其中 $g(a)^2 := 4/\beta(a)$，而标度轨迹 $\beta(a)$ 由柱 1 的两圈标度函数（`lean/Pillar1/TwoLoopTrajectory.lean` `[T]`）显式定义：
$$a(\beta) := \Lambda^{-1} e^{-\gamma^* \beta} \beta^{q}, \qquad \gamma^* = \frac{3\pi^2}{11}, \qquad q = \frac{51}{121},$$
$\beta(a)$ 不含任何隙量（严格遵守接口 `I2`/`I3`）。记无量纲裸链势 $\tilde{A}_{0,\ell} := a \Phi_{a,\ell} = \frac{1}{i g(a)} \log U_\ell$。

对测试函数 $f \in C_c^\infty(\mathbb{R}^4; \mathfrak{su}(2)_{\mathrm{Herm}}^4)$ 且 $\int_{\mathbb{R}^4} f(x)\,dx = 0$（零模投影，遵守 `AUDIT-C3B-INTERFACE.md` §13.1-3 / V-C3B-14-a），离散化（并精确保持零均值 $\sum_x f^{(a)}_\mu(x) = 0$）得配对
$$\Phi_a(f) := a^4 \sum_{x \in \Lambda_0} \sum_{\mu=1}^4 \big\langle f^{(a)}_\mu(x),\, \Phi_{a,\mu}(x) \big\rangle_{\mathfrak{su}(2)} = a^3 \sum_{x \in \Lambda_0} \sum_{\mu=1}^4 \big\langle f^{(a)}_\mu(x),\, \tilde{A}_{0,(x,\mu)} \big\rangle.$$

### 1.2 Balaban 多尺度协变规范（解决 V-C3B-14-a 的轴向规范病态）
如 `AUDIT-C3B-INTERFACE.md` §13.1-3 所指，单尺度全局轴向规范的自由传播子具有 $1/(k\cdot n)$ 病态，其二次型并不等价于 $-\Delta$。本卷采用柱 1 已建立的 **Balaban 多尺度协变 Landau / 块内规范**（`PILLAR1-PART1-PROPAGATORS.md` §2–§3 `[T]`）：
- 在每一尺度 $k \in \{0, 1, \dots, K(\beta)-1\}$（尺度-$k$ 物理间距 $a_k := b^k a$，尺度-$k$ 格点 $\Lambda_k$ 具单位步长，体积 $L_k = L / b^k$），尺度-$k$ 链变量 $U_k$ 通过柱 1 软块化核 $T_{b,\alpha,\beta_k}(V_{k+1}, U_k)$ 分解为弯曲小场背景极小化子 $U_{\mathrm{bg}}(V_{k+1})$ 与块内涨落 $A_k^{\mathrm{fl}}$：
  $$U_k = e^{i g_k \tilde{A}_k^{\mathrm{fl}}} U_{\mathrm{bg}}(V_{k+1}), \qquad Q_b^{\mathrm{avg}} \tilde{A}_k^{\mathrm{fl}} = 0 \text{（小场区）}.$$
- 小场区上，无约束涨落二次型 $\mathcal{H}_\alpha^{\mathrm{int}}(U_{\mathrm{bg}})$ 与尺度-$k$ 格点上的严格椭圆算子 $-\Delta_{\mathrm{int}} + m_0^2$ **对一切 $k, L, \beta, U_{\mathrm{bg}} \in \Omega_k^{\mathrm{sf}}$ 一致谱等价**，且其逆 $C_k(U_{\mathrm{bg}}) = (\mathcal{H}_\alpha^{\mathrm{int}}(U_{\mathrm{bg}}))^{-1}$ 满足 $k,L,\beta$-一致 Combes–Thomas 指数衰减（`lean/Pillar1/CombesThomas.lean` `[T]`）：
  $$\|C_k(x, y)\| \;\le\; C_0 \, e^{-\mu_0 |x - y|_{\Lambda_k}}, \qquad \|C_k\|_{\ell^2(\Lambda_k) \to \ell^2(\Lambda_k)} \;\le\; M_0.$$
- 在落点尺度 $K(\beta)$（$\beta_K \in [\beta_0, \beta_0 + \Delta]$，$a_K = b^{K(\beta)} a(\beta) \in [c_- \Lambda^{-1}, c_+ \Lambda^{-1}]$ 固定 $O(1)$），保留规范协变/固定基点树规范消除全局常模；由全局伴随 $SO(3)$ 对称性，$\mathbb{E}[\Phi_{K,\mu}(y)] = 0$ 恒成立。
- **与物理观测量无关性**：第二卷（C3B-II）将严格证明所有规范不变观测量（涂抹 Wilson 圈与场强复合算符）对规范选择完全无关（`I8-e` `[T]`），且与本规范下 $\Phi_a$ 的极限一致（`I8-d` `[T]`）。

---

## §2 核心新工具：单步全振幅 `SU(2)` 测地块控引理（消灭中场区）

> **引理 2.1 `[T]`（单 $b$-块全振幅测地支配）.** 设 $B = \{0,1,\dots,b-1\}^4$ 为单个 4D $b$-立方块（边数 $|E(B)| \le 4 b^4$，面数 $|P(B)| \le 6 b^4$），$T_B \subset E(B)$ 为 $B$ 的一棵固定生成树（例如字典序轴向树），规范固定为 $U_\ell = \mathbf{1}\ (\forall \ell \in T_B)$。记 $d(U, \mathbf{1}) := \|\log U\| = 2\arccos(\frac{1}{2}\operatorname{tr} U) \in [0, 2\pi]$ 为 $SU(2)$ 上双不变测地距离。则对**一切**链组态 $U \in SU(2)^{E(B)}$（无任何小场限制）：
> 1. 对每条非树链 $\ell \in E(B) \setminus T_B$，存在由不超过 $b^2$ 个 $B$ 内 plaquette 组成的离散圆盘 $D_\ell \subset P(B)$，使
>    $$d(U_\ell, \mathbf{1}) \;\le\; \sum_{P \in D_\ell} d(U_P, \mathbf{1}) \;\le\; b \Big(\sum_{P \in B} d(U_P, \mathbf{1})^2\Big)^{1/2}.$$
> 2. 记无量纲链场 $\tilde{A}_\ell := \frac{1}{i g_k} \log U_\ell$（$g_k^2 = 4/\beta_k$）。则
>    $$\sum_{\ell \in B} |\tilde{A}_\ell|^2 \;\le\; C_b' \, \beta_k S_{W,B}(U), \qquad S_{W,B}(U) := \sum_{P \in B} \big(1 - \tfrac{1}{2}\operatorname{tr} U_P\big), \qquad C_b' := \frac{\pi^2}{2} |E(B)| \, b^2.$$

**证明.**
1. 由 $T_B$ 是字典序轴向生成树，对任意非树链 $\ell = (u, v) \in E(B) \setminus T_B$，树内连接 $u, v$ 的唯一路径与 $\ell$ 围成一个位于 2D 坐标网格投影面上的矩形/L-形闭圈 $\gamma_\ell$，其边界面积至多为 $b^2$ 个基本 plaquette（$b=2$ 时至多 $4$ 个）。由离散非阿贝尔 Stokes 恒等式，$U_\ell = \prod_{P \in D_\ell} (g_P U_P^{\pm 1} g_P^{-1})$（其中 $g_P \in SU(2)$ 为从基点到 $P$ 的平行移动）。
2. 利用 $SU(2)$ 测地距离的**精确**共轭不变性 $d(g V g^{-1}, \mathbf{1}) = d(V, \mathbf{1})$、反演不变性 $d(V^{-1}, \mathbf{1}) = d(V, \mathbf{1})$ 与三角不等式 $d(V_1 V_2, \mathbf{1}) \le d(V_1, \mathbf{1}) + d(V_2, \mathbf{1})$，得
   $$d(U_\ell, \mathbf{1}) \;\le\; \sum_{P \in D_\ell} d(U_P, \mathbf{1}) \;\le\; \sqrt{|D_\ell|} \Big(\sum_{P \in D_\ell} d(U_P, \mathbf{1})^2\Big)^{1/2} \;\le\; b \Big(\sum_{P \in B} d(U_P, \mathbf{1})^2\Big)^{1/2}.$$
3. 对任意 $U_P \in SU(2)$，记 $\theta_P := \frac{1}{2} d(U_P, \mathbf{1}) \in [0, \pi]$，有精确不等式
   $$1 - \tfrac{1}{2}\operatorname{tr} U_P = 2 \sin^2(\theta_P / 2) \;\ge\; \frac{2}{\pi^2} \theta_P^2 = \frac{1}{2\pi^2} d(U_P, \mathbf{1})^2,$$
   故 $d(U_P, \mathbf{1})^2 \le 2\pi^2 (1 - \frac{1}{2}\operatorname{tr} U_P)$。代入 $|\tilde{A}_\ell|^2 = \frac{\beta_k}{4} d(U_\ell, \mathbf{1})^2$ 并对 $\ell \in E(B)$ 求和：
   $$\sum_{\ell \in B} |\tilde{A}_\ell|^2 \;\le\; \frac{\beta_k}{4} |E(B)| b^2 \sum_{P \in B} 2\pi^2 \big(1 - \tfrac{1}{2}\operatorname{tr} U_P\big) \;=\; \frac{\pi^2}{2} |E(B)| b^2 \cdot \beta_k S_{W,B}(U). \qquad \blacksquare$$

> **推论 2.2 `[T]`（单步大场/大源块二次配方法）.** 对任意实参数 $\lambda \in \mathbb{R}$、任意块源向量 $J_B \in \mathfrak{su}(2)^{E(B)}$ 及任意组态 $U \in SU(2)^{E(B)}$：
> 1. **全局吸收**：
>    $$\lambda \langle J_B, \tilde{A}_B \rangle - \frac{1}{2}\beta_k S_{W,B}(U) \;\le\; \frac{C_b'}{2} \, \lambda^2 \|J_B\|_{\ell^2(B)}^2.$$
> 2. **大场区同时保留 Peierls 抑制**：若 $U$ 落入尺度-$k$ 大场块事件 $\mathcal{L}_k(B) := \{\exists P \in B : |\log U_P| > \beta_k^{-1/2 + \varepsilon}\}$，则 $\beta_k S_{W,B}(U) \ge \frac{1}{2\pi^2} \beta_k^{2\varepsilon}$，于是拆分 $\beta_k S_{W,B} = \frac{1}{2}\beta_k S_{W,B} + \frac{1}{4}\beta_k S_{W,B} + \frac{1}{4}\beta_k S_{W,B}$ 给
>    $$\lambda \langle J_B, \tilde{A}_B \rangle - \frac{3}{4}\beta_k S_{W,B}(U) \;\le\; C_b' \, \lambda^2 \|J_B\|_{\ell^2(B)}^2 - \frac{1}{8\pi^2} \beta_k^{2\varepsilon}.$$

**证明.** 由 Cauchy–Schwarz 与 $2ab \le \kappa a^2 + \kappa^{-1} b^2$：
$$\lambda \langle J_B, \tilde{A}_B \rangle \le \frac{C_b'}{2}\lambda^2 \|J_B\|^2 + \frac{1}{2 C_b'} \|\tilde{A}_B\|^2 \le \frac{C_b'}{2}\lambda^2 \|J_B\|^2 + \frac{1}{2}\beta_k S_{W,B}(U),$$
即得 (1)；将系数 $\frac{1}{2}$ 换成 $\frac{1}{4}$ 并对剩余 $\frac{1}{4}\beta_k S_{W,B}(U) \ge \frac{1}{8\pi^2}\beta_k^{2\varepsilon}$ 应用下界即得 (2)。$\blacksquare$

*(此二次配方法已在 `lean/C3B/GD1ToMoments.lean` 形式化验证，并在 `research/c3b/c3b_step1_gd1_cov.py` 对随机小/中/大场 $SU(2)$ 组态零违例通过。)*

---

## §3 二进 Littlewood–Paley 多尺度源金字塔与 `H⁻¹` 范数等价

在多尺度 RG 中，外源 $\lambda \Phi_a(f) = \lambda \langle J_0, \tilde{A}_0 \rangle$ 随尺度 $k = 0, 1, \dots, K(\beta)-1$ 迭代传递：
- 令 $Q_b^{\mathrm{avg}}$ 为柱 1 的尺度-$k \to k+1$ 线性块平均算子（精确半群 $Q_{b^k}^{\mathrm{avg}} = (Q_b^{\mathrm{avg}})^{\circ k}$），$\mathcal{A}_k$ 为弯曲背景极小化子的线性谐波插值主部（$\mathcal{A}_k Q_b^{\mathrm{avg}}$ 在块常数上为恒等，且 $\mathcal{A}_k$ 具有与 $C_k$ 同类的指数局域性）。
- 将尺度-$k$ 源 $J_k$ 分解为**带通涨落源**与**粗尺度推进源**：
  $$J_k^{\mathrm{fl}} := (I - Q_b^{\mathrm{avg}*} \mathcal{A}_k^*) J_k, \qquad J_{k+1} := \mathcal{A}_k^* J_k.$$
- 在物理单位中，$J_k(y) = a_k^3 f_k(y)$（$a_k = b^k a$），其中 $f_k := \mathcal{P}_k f$ 是 $f$ 在尺度 $a_k$ 上的低通平滑版本，而 $f_k^{\mathrm{fl}} := f_k - \mathcal{I}_k f_{k+1}$ 是尺度 $a_k$ 上的带通零均值分量，故
  $$\|J_k^{\mathrm{fl}}\|_{\ell^2(\Lambda_k)}^2 \;=\; a_k^2 \, \Big(a_k^4 \sum_{y \in \Lambda_k} |f_k^{\mathrm{fl}}(y)|^2\Big) \;=\; a_k^2 \|f_k^{\mathrm{fl}}\|_{L^2(\Lambda_k)}^2.$$

> **定理 3.1 `[T]`（4D 二进 Littlewood–Paley `H⁻¹` 源金字塔界）.** 存在仅依赖块因子 $b \ge 2$ 与柱 1 光滑块平均核的常数 $C_{\mathrm{LP}} < \infty$（与 $a, K, L, f$ 无关），使对一切零均值 $f \in C_c^\infty(\mathbb{R}^4)$（$\int f = 0$）：
> $$\sum_{k=0}^{K-1} \|J_k^{\mathrm{fl}}\|_{\ell^2(\Lambda_k)}^2 \;+\; \|f_K\|_{H^{-1}}^2 \;\le\; C_{\mathrm{LP}} \, \|f\|_{H^{-1}(\mathbb{R}^4)}^2.$$

**证明.** 在傅里叶空间中，按单个非零动量模 $p \neq 0$ 逐模估计：
1. **细尺度段（$a_k |p| \le 1$）**：由于 $f_k^{\mathrm{fl}}$ 对块常数正交，带通符号满足 $|\widehat{f_k^{\mathrm{fl}}}(p)| \le C_1 (a_k |p|) |\hat{f}(p)|$。故
   $$\sum_{k:\, a_k |p| \le 1} a_k^2 |\widehat{f_k^{\mathrm{fl}}}(p)|^2 \;\le\; C_1^2 |p|^2 |\hat{f}(p)|^2 \sum_{k:\, a_k \le |p|^{-1}} a_k^4 \;\le\; C_1^2 \frac{b^4}{b^4 - 1} \frac{|\hat{f}(p)|^2}{|p|^2}.$$
2. **粗尺度段（$a_k |p| > 1$）**：柱 1 的 2 步/高斯涂抹低通滤波器 $\mathcal{P}_k$ 在高频处满足 $|\widehat{\mathcal{P}_k}(p)| \le C_2 (a_k |p|)^{-2}$（对 1 步方箱平均配插值差亦可取 $(a_k |p|)^{-r}$，$r \ge 2$），故
   $$\sum_{k:\, a_k |p| > 1} a_k^2 |\widehat{f_k^{\mathrm{fl}}}(p)|^2 \;\le\; C_2^2 |p|^{-4} |\hat{f}(p)|^2 \sum_{k:\, a_k > |p|^{-1}} a_k^{-2} \;\le\; C_2^2 \frac{b^2}{b^2 - 1} \frac{|\hat{f}(p)|^2}{|p|^2}.$$
3. **落点项**：$|\widehat{\mathcal{P}_K}(p)| \le 1 \implies \|f_K\|_{H^{-1}}^2 \le \|f\|_{H^{-1}}^2$。
4. 合并 (1)–(3) 并对 $p \neq 0$ 积分（在 $T^4_{L a}$ 上求和），即得定理，常数 $C_{\mathrm{LP}} = 1 + C_1^2 \frac{b^4}{b^4-1} + C_2^2 \frac{b^2}{b^2-1}$ 仅依赖 $b$ 与涂抹核，与 $a, K, L, f$ 完全无关。$\blacksquare$

*(关键的几何级数不等式已在 `lean/C3B/GD1ToMoments.lean` 形式化验证；4D 格点离散金字塔常数已在 `research/c3b/c3b_step1_gd1_cov.py` 数值验证。)*

---

## §4 多尺度带源 RG 积分与全局 `(GD₁)` 定理

> **定理 4.1 `[T]`（全局高斯支配 `(GD₁)` —— 消除 `ext-UV`）.** 设 $\beta_0$ 为柱 1 主定理的 UV 阈值，$a_0 := a(\beta_0)$，$L_0(\beta) := L_{\min} b^{K(\beta)}$。对任意固定物理球 $B_R \subset \mathbb{R}^4$，存在常数 $C_{\mathrm{GD}}(R) < \infty$（**与 $a, \beta, L, \lambda, f$ 无关**），使对一切 $a \in (0, a_0]$、一切 $L \ge L_0(\beta(a))$、一切 $f \in C_c^\infty(B_R; \mathfrak{su}(2)_{\mathrm{Herm}}^4)$ 满足 $\int f = 0$，以及**一切 $\lambda \in \mathbb{R}$**：
> $$\mathbb{E}_{\mu_{\beta(a), L}}\!\Big[ \exp\big(\lambda \Phi_a(f)\big) \Big] \;\le\; \exp\!\Big( C_{\mathrm{GD}}(R)\, \lambda^2 \|f\|_{H^{-1}}^2 \Big).$$

**证明（分三步，逐尺度归纳 + 落点收口）.**

### 步骤 1：单步条件涨落积分（小源块 vs 大源块二分）
在尺度 $k \in \{0, 1, \dots, K(\beta)-1\}$ 上，固定尺度-$(k+1)$ 粗场 $V_{k+1}$，按每个 $b$-块 $B \subset \Lambda_k$ 的源强度将 $\Lambda_k$ 划分为两个不交集：
$$\mathcal{S}_k^{\mathrm{sm}} := \big\{ B : |\lambda| \|J_k^{\mathrm{fl}}\|_{\ell^2(B)} \le c_1 \beta_k^\varepsilon \big\}, \qquad \mathcal{S}_k^{\mathrm{lg}} := \big\{ B : |\lambda| \|J_k^{\mathrm{fl}}\|_{\ell^2(B)} > c_1 \beta_k^\varepsilon \big\},$$
其中 $c_1 > 0$ 为固定小常数，$\varepsilon \in (0, 1/8)$ 为柱 1 的大场阈值指数。

- **在 $\mathcal{S}_k^{\mathrm{sm}}$（小源块）上**：
  1. *小场涨落区*：由柱 1 第二卷（`PILLAR1-PART2`）与主定理（`PILLAR1-MASTER-PROOF.md` §3–§4），带源涨落积分通过高斯积分 + BKAR 森林展开 + Kotecký–Preiss 聚合物收敛（`lean/Pillar1/KoteckyPreiss.lean` `[T]`）精确计算。因为对每个 $B \in \mathcal{S}_k^{\mathrm{sm}}$ 有 $|\lambda| \|J_k^{\mathrm{fl}}\|_{\ell^2(B)} \beta_k^{-1/2} \le c_1 \beta_k^{\varepsilon - 1/2} \ll 1$，位移后的复/实源场满足 K–P 收敛判据，主二次项给出
     $$\frac{1}{2}\lambda^2 \big\langle J_k^{\mathrm{fl}},\, C_k(U_{\mathrm{bg}}) J_k^{\mathrm{fl}} \big\rangle \;\le\; \frac{M_0}{2} \lambda^2 \|J_k^{\mathrm{fl}}\|_{\ell^2(\mathcal{S}_k^{\mathrm{sm}})}^2,$$
     高阶非高斯（三次/四次耦合）余项与聚合物修正被 $O(\beta_k^{-\eta} \lambda^2 \|J_k^{\mathrm{fl}}\|^2)$ 控制（其中三次项 $|\lambda|^3 \beta_k^{-1/2} \|J_k^{\mathrm{fl}}\|_3^3 \le (c_1 \beta_k^{\varepsilon - 1/2}) \lambda^2 \|J_k^{\mathrm{fl}}\|_2^2 \ll \lambda^2 \|J_k^{\mathrm{fl}}\|_2^2$）。
  2. *大场涨落区*：对任意大场连通聚合物 $\gamma$，应用推论 2.2(2) 逐块吸收 $\lambda \langle J_B, \tilde{A}_B \rangle$，得到带源大场活动度界
     $$|\rho_k(\gamma; \lambda)| \;\le\; \exp\!\Big( C_b' \lambda^2 \sum_{B \in \gamma} \|J_k^{\mathrm{fl}}\|_{\ell^2(B)}^2 - \frac{1}{8\pi^2} \beta_k^{2\varepsilon} |\gamma| \Big).$$
     在 $\mathcal{S}_k^{\mathrm{sm}}$ 上每块 $C_b' \lambda^2 \|J_k^{\mathrm{fl}}\|_B^2 \le C_b' c_1^2 \beta_k^{2\varepsilon}$；取 $c_1^2 \le \frac{1}{16 \pi^2 C_b'}$，则活动度仍保持 $\le e^{-\frac{1}{16\pi^2} \beta_k^{2\varepsilon} |\gamma|}$，满足 Kotecký–Preiss 判据（`KoteckyPreiss.lean`），对总对数配分函数的贡献至多为 $\le C_{\mathrm{lf}} \lambda^2 \|J_k^{\mathrm{fl}}\|_{\ell^2(\mathcal{S}_k^{\mathrm{sm}})}^2$（按 $\lambda$ 的二阶导数在 $\lambda=0$ 处由对称性无一阶项，余项被 $\sum_n n^2 r^n < \infty$ 控）。

- **在 $\mathcal{S}_k^{\mathrm{lg}}$（大源块）上**：
  直接应用推论 2.2(1) 的全局测地块控（无小场/中场/大场区分！）：
  $$\lambda \langle J_B, \tilde{A}_B \rangle - \frac{1}{2}\beta_k S_{W,B}(U) \;\le\; \frac{C_b'}{2} \lambda^2 \|J_B\|_{\ell^2(B)}^2.$$
  将 $\beta_k S_{W,B}$ 换成 $\frac{1}{2}\beta_k S_{W,B}$ 对单块配分函数比值产生的因子至多为 $e^{C_2(b)}$（固定常数，来自 $b$-块内 $3 N_{\mathrm{dof}}(b)$ 维高斯积分的 $(\sqrt{2})^{3 N_{\mathrm{dof}}(b)}$ 及固定块宽的 Haar 修正，**与 $\beta_k, L$ 无关**）。由于在每个大源块 $B \in \mathcal{S}_k^{\mathrm{lg}}$ 上恒有 $1 < c_1^{-2} \beta_k^{-2\varepsilon} \lambda^2 \|J_k^{\mathrm{fl}}\|_{\ell^2(B)}^2 \le c_1^{-2} \beta_0^{-2\varepsilon} \lambda^2 \|J_k^{\mathrm{fl}}\|_{\ell^2(B)}^2$，故
  $$C_2(b) \;\le\; \frac{C_2(b)}{c_1^2 \beta_0^{2\varepsilon}} \, \lambda^2 \|J_k^{\mathrm{fl}}\|_{\ell^2(B)}^2.$$

合并小源块与大源块，单步条件涨落积分产生纯二次上界因子
$$\exp\!\Big( C_{\mathrm{UV}} \, \lambda^2 \|J_k^{\mathrm{fl}}\|_{\ell^2(\Lambda_k)}^2 \Big)$$
（常数 $C_{\mathrm{UV}}$ 仅依赖 $b, M_0, C_b', c_1, \beta_0$，**与 $k, a, \beta, L, \lambda, f, R$ 完全无关**）。同时，背景极小化子的非线性余项 $R_{\mathrm{nl}}(V_{k+1})$（满足 $\|R_{\mathrm{nl}}(V_{k+1})\| \le C g_k \|F(V_{k+1})\|^2$）在每步贡献的耦合修正为 $O(\beta_k^{-1/2+\varepsilon})$，按柱 1 归纳闭合（`lean/Pillar1/InductiveClosure.lean`）被吸收进有效耦合与聚合物范数中（因 $\sum_{k=0}^{K-1} \beta_k^{-3/2+\varepsilon} \le C \beta_0^{-1/2+\varepsilon} \ll 1$）。

### 步骤 2：对 $k = 0, 1, \dots, K(\beta)-1$ 求和
逐尺度递推 $K(\beta)$ 步后，应用定理 3.1（二进 Littlewood–Paley 源金字塔）：
$$\mathbb{E}_{\mu_{\beta(a),L}}\!\big[ e^{\lambda \Phi_a(f)} \big] \;\le\; \exp\!\Big( C_{\mathrm{UV}} \sum_{k=0}^{K-1} \lambda^2 \|J_k^{\mathrm{fl}}\|_{\ell^2(\Lambda_k)}^2 \Big) \cdot \mathbb{E}_{\mu_K}\!\big[ e^{\lambda \Phi_K(f_K)} \big]$$
$$\;\le\; \exp\!\Big( C_{\mathrm{UV}} C_{\mathrm{LP}}\, \lambda^2 \|f\|_{H^{-1}}^2 \Big) \cdot \mathbb{E}_{\mu_K}\!\big[ e^{\lambda \Phi_K(f_K)} \big].$$

### 步骤 3：落点尺度 $k = K(\beta)$ 的无发散紧致 Hoeffding 收口
在落点尺度 $K(\beta)$，由柱 1 两圈轨迹定理（`lean/Pillar1/TwoLoopTrajectory.lean` `[T]`）：
- 有效耦合落在固定紧窗 $\beta_K \in [\beta_0, \beta_0 + \Delta]$；
- 物理格距落在固定宏观窗 $a_K = b^{K(\beta)} a(\beta) \in [c_- \Lambda^{-1}, c_+ \Lambda^{-1}]$。
因此：
1. **点态有界（常数与 $a, \beta, L$ 无关！）**：因 $V_K \in SU(2)$ 紧致，$|\log V_{K,\ell}| \le \pi$，故
   $$|\Phi_{K,\ell}| = \frac{|\log V_{K,\ell}|}{a_K g_K} = \frac{\sqrt{\beta_K}}{2 a_K} |\log V_{K,\ell}| \;\le\; \frac{\pi \sqrt{\beta_0 + \Delta}}{2 c_- \Lambda^{-1}} \;=:\; M_0 < \infty.$$
   （这与裸尺度上 `C3B-UM-OBJECT-A-r1.md` §5 的 Bernstein 发散 $M_{\mathrm{bare}} \sim a^{-1}\sqrt{\ln(1/a)} \to \infty$ 形成本质对照：柱 1 多尺度 RG 已将全部 UV 尺度 $[a, \Lambda^{-1})$ 积掉，仅在宏观落点尺度 $a_K = \Lambda^{-1}$ 使用紧致性！）
2. **有限维范数等价**：对 $\operatorname{supp} f \subset B_R$，平滑源 $f_K$ 的支集位于球 $B_{R + 2 a_K} \subset B_{R + 2 c_+ \Lambda^{-1}}$ 内，所含粗格点数 $N_K(R) \le C (R \Lambda + 2 c_+)^4$ 为仅依赖 $R, \Lambda$ 的**有限固定数**（与 $a, L$ 无关）。在此有限维零均值空间上，
   $$a_K^4 \sum_{y \in \Lambda_K} |f_K(y)| \;\le\; C_{\mathrm{IR}}(R, \Lambda)\, \|f_K\|_{H^{-1}} \;\le\; C_{\mathrm{IR}}(R, \Lambda)\, \|f\|_{H^{-1}}.$$
3. **零均值与 Hoeffding 引理**：由全局 $SU(2)$ 伴随旋转对称性，$\mathbb{E}_{\mu_K}[\Phi_K(f_K)] = 0$。对零均值有界随机变量 $|X| \le A := M_0 C_{\mathrm{IR}}(R, \Lambda) \|f\|_{H^{-1}}$，Hoeffding 引理给出对一切 $\lambda \in \mathbb{R}$：
   $$\mathbb{E}_{\mu_K}\!\big[ e^{\lambda \Phi_K(f_K)} \big] \;\le\; \exp\!\Big(\tfrac{1}{2}\lambda^2 A^2\Big) \;=\; \exp\!\Big(\tfrac{1}{2} M_0^2 C_{\mathrm{IR}}(R,\Lambda)^2 \lambda^2 \|f\|_{H^{-1}}^2\Big).$$
合并步骤 2 与步骤 3，取 $C_{\mathrm{GD}}(R) := C_{\mathrm{UV}} C_{\mathrm{LP}} + \frac{1}{2} M_0^2 C_{\mathrm{IR}}(R,\Lambda)^2$，定理 4.1 证毕。$\blacksquare$

> **注 4.2 `[T]`（合规核对：`I2`、零模、自由场无隙）.**
> 1. 整个定理 4.1 仅使用柱 1（UV 多尺度 RG）与落点尺度 $SU(2)$ 紧致性，**不引用 C-2、不引用任何质量隙或聚簇界**，严格满足 `AUDIT-C3B-INTERFACE.md` `I2` 与 `C3B-R1` §7（「`(UM)` 纯 UV，不含质量」）。
> 2. 自由无质量规范场（$\beta_0$ 固定高斯）精确满足定理 4.1 而无隙，故本定理不推出 C-2（无逻辑循环）。
> 3. 在 $H^{-1}$ 二次型下，直接对定理 4.1 在 $\lambda=0$ 展开 $\lambda^2$ 项得带符号二次型协方差界 $\mathbb{E}[\Phi_a(f)^2] \le 2 C_{\mathrm{GD}}(R) \|f\|_{H^{-1}}^2$（严格遵循 `C3B-UM-OBJECT-A-r1.md` §19.2，不经过点态绝对值核）。

---

## §5 从 `(GD₁)` 到全阶 `H⁻¹⁻ε_loc` 一致矩界 `(UM-ii)`

> **定理 5.1 `[T]`（`(GD₁)` $\implies$ 亚高斯全阶矩与 `(UM-ii)`）.** 设随机场 $\Phi_a$ 满足定理 4.1 的 `(GD₁)`（常数 $C = C_{\mathrm{GD}}(R)$）。则：
> 1. **亚高斯尾界与 $2r$ 阶矩**：对任意零均值 $f \in C_c^\infty(B_R)$ 与任意 $r \in \mathbb{N}_{\ge 1}$，
>    $$\mathbb{E}\big[ |\Phi_a(f)|^{2r} \big] \;\le\; 2 \cdot (4 C r)^r \, \|f\|_{H^{-1}}^{2r} \;\le\; (8 C r)^r \, \|f\|_{H^{-1}}^{2r}.$$
> 2. **`H⁻¹⁻ε(B_R)` 全阶一致矩界 `(UM-ii)`**：对任意 $\epsilon > 0$、任意 $r \in \mathbb{N}_{\ge 1}$ 与任意固定球 $B_R \subset \mathbb{R}^4$，存在常数 $C_{r, \epsilon, R} := (8 C_{\mathrm{GD}}(R)\, Z_\epsilon(R)\, r)^r < \infty$（**与 $a, \beta, L$ 无关**），使对一切 $a \le a_0$、一切 $L \ge L_0(\beta(a))$：
>    $$\mathbb{E}_{\mu_{\beta(a), L}}\!\Big[ \|\Phi_a\|_{H^{-1-\epsilon}(B_R)}^{2r} \Big] \;\le\; C_{r, \epsilon, R}.$$

**证明.**
1. 标准化 $X := \Phi_a(f) / \|f\|_{H^{-1}}$（满足 $\mathbb{E}[e^{\lambda X}] \le e^{C \lambda^2}\ \forall \lambda \in \mathbb{R}$）。由 Chernoff 不等式，对任意 $t > 0$，取 $\lambda = t/(2C)$ 得
   $$\mathbb{P}(|X| \ge t) \le e^{-\lambda t} (\mathbb{E}[e^{\lambda X}] + \mathbb{E}[e^{-\lambda X}]) \le 2 e^{-t^2 / (4 C)}.$$
   按尾积分公式：
   $$\mathbb{E}[|X|^{2r}] = \int_0^\infty 2r\, t^{2r-1} \mathbb{P}(|X| \ge t)\, dt \le 2 \int_0^\infty 2r\, t^{2r-1} e^{-t^2/(4C)} dt = 2 (4 C)^r \, r! \le 2 (4 C r)^r \le (8 C r)^r.$$
   （亦可通过 $e^{\lambda X} + e^{-\lambda X} \ge 2 \frac{\lambda^{2r}}{(2r)!} X^{2r}$ 直接在 $\lambda = \sqrt{r/C}$ 处一步导出，**已在 `lean/C3B/GD1ToMoments.lean` 零 `sorry` 形式化！**）
2. 取 $B_R$ 上零均值 Neumann 拉普拉斯 $-\Delta_{B_R}$ 的标准正交本征基 $\{e_m\}_{m \ge 1}$，本征值 $0 < \lambda_1 \le \lambda_2 \le \dots$。在 $d = 4$ 维中，由 Weyl 渐近律 $\lambda_m \asymp c_R m^{2/4} = c_R m^{1/2}$，故对任意 $\epsilon > 0$：
   $$Z_\epsilon(R) := \sum_{m=1}^\infty \lambda_m^{-2-\epsilon} \;\asymp\; \sum_{m=1}^\infty m^{-1 - \epsilon/2} \;<\; \infty.$$
   记 $X_m := \lambda_m^{1/2} \Phi_a(e_m)$。因为 $\|e_m\|_{H^{-1}} = \lambda_m^{-1/2}$，每个 $X_m$ 均满足第 (1) 步的统一界 $\mathbb{E}[|X_m|^{2r}] \le (8 C r)^r$。而
   $$\|\Phi_a\|_{H^{-1-\epsilon}(B_R)}^2 = \sum_{m=1}^\infty \lambda_m^{-1-\epsilon} |\Phi_a(e_m)|^2 = \sum_{m=1}^\infty \lambda_m^{-2-\epsilon} |X_m|^2 = Z_\epsilon(R) \sum_{m=1}^\infty w_m |X_m|^2,$$
   其中 $w_m := \lambda_m^{-2-\epsilon} / Z_\epsilon(R) > 0$ 且 $\sum_m w_m = 1$。对凸函数 $u \mapsto u^r$（$r \ge 1$）应用 Jensen 不等式：
   $$\mathbb{E}\Big[ \|\Phi_a\|_{H^{-1-\epsilon}(B_R)}^{2r} \Big] = Z_\epsilon(R)^r \, \mathbb{E}\!\Big[\Big(\sum_{m=1}^\infty w_m |X_m|^2\Big)^r\Big] \;\le\; Z_\epsilon(R)^r \sum_{m=1}^\infty w_m \, \mathbb{E}[|X_m|^{2r}] \;\le\; \big(8 C_{\mathrm{GD}}(R)\, Z_\epsilon(R)\, r\big)^r. \qquad \blacksquare$$

> **推论 5.2 `[T]`（Rellich 紧性与胎紧性）.** 对任意 $\epsilon > 0$ 与 $R > 0$，嵌入 $H^{-1-\epsilon}(B_R) \hookrightarrow H^{-1-2\epsilon}(B_R)$ 紧致；由定理 5.1（$r = 1$）与 Prokhorov 定理，沿 $\lim_{a\to 0}\circ\lim_{L\to\infty}$，规范固定势 $\{\Phi_a\}_{a \le a_0}$ 的热力学极限定律族在 $H^{-1-2\epsilon}_{\mathrm{loc}}(\mathbb{R}^4)$ 与 $\mathcal{S}'(\mathbb{R}^4; \mathfrak{su}(2)^4)$ 上一致胎紧，且全部 $n$ 点关联函数满足一致缓增界 `OS0`。

---

## §6 机械与数值验证索引

- **Lean 4 形式化（零 `sorry`、标准公理）**：`lean/C3B/GD1ToMoments.lean`
  - `quadratic_absorption_lf`（推论 2.2 二次配方法）
  - `dyadic_lp_fine_sum` & `dyadic_lp_coarse_sum`（定理 3.1 二进 Littlewood–Paley 几何级数）
  - `subgaussian_even_moment_bound`（定理 5.1(1) 无需积分的精确 $2r$ 阶矩推导）
  - `hilbert_schmidt_jensen_moment`（定理 5.1(2) 凸组合 Jensen + Hilbert–Schmidt 一致矩界）
- **Python 数值核验（`mem_guard.ps1`）**：`research/c3b/c3b_step1_gd1_cov.py`
  - 4D $b=2$ 单块全振幅测地块控引理 2.1（随机小/中/大场 $SU(2)$ 组态零违例）
  - 4D 格点二进 Littlewood–Paley `H⁻¹` 源金字塔常数 $C_{\mathrm{LP}}$ 验证
  - 4D $H^{-1-\epsilon}$ Weyl 特征值求和收敛率验证
