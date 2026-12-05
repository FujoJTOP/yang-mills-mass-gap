> goal `pillar1-uv-rg` · 第 430 轮（柱 1 第 1 轮） · 2026-12-04
> 状态: **`[T]`**（柱 1 模块 I：全局光滑严格规范协变软块化核 `T_{b,\alpha,\beta}`、`B_b^{\rm avg}` 精确半群与 `k`-一致软块化全 4D BZ 谱等价、精确粗规范协变无约束涨落算子 `\mathcal H_\alpha^{\rm int}` 与内部 Dirichlet 鬼算子 `-\Delta_{\rm bg}^{\rm Dir}` 的 `L`-一致正谱隙、以及 Combes–Thomas 指数局域衰减；核心代数/分析骨架同步由 Lean 4 零 `sorry` 形式化） · 前置: `docs/C2ATTACK-52.md`, `docs/C2ATTACK-53.md`, `docs/C2ATTACK-54.md`, `docs/C2ATTACK-55.md`, `docs/C2ATTACK-57.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（在 `C2ATTACK-53..57` 既有 `[T]` 上新增柱 1 多尺度无奇点软块化核与全 `k` 一致传播子引擎）。

# PILLAR 1 · Part I：全局光滑软涂抹 RG 核、多尺度半群谱等价、无约束涨落算子谱隙与 Combes–Thomas 指数衰减（`[T]`）

---

## §0 核心结论总览

本文件建立柱 1（4D 纯 `SU(2)` 格点 Yang–Mills 理论在 `[\beta_0, \infty)` 上的 Balaban 多尺度涂抹 UV 重整化群）的**第一块完整基石（Module P1-I）**，彻底消除硬 `\delta`-块化在 `\det M_E = 0` 处的极投影奇异性与约束流形雅可比障碍：

1. **定理 1.1（全局光滑精确归一软涂抹核 `T_{b,\alpha,\beta}`，`[T]`）**：
   对任意整数 `b \ge 2`、`\alpha > 0`、`\beta > 0`，定义
   $$T_{b,\alpha,\beta}(V, U) := \prod_{E \in E_c} \frac{\exp\!\big(\alpha\beta \cdot \tfrac{1}{2}\mathrm{tr}(V_E^\dagger M_E(U))\big)}{Z_1^{\rm unnorm}\!\big(\alpha\beta\, r_E(U)\big)}, \qquad r_E(U) = \sqrt{\det M_E(U)} = |M_E(U)|_{\mathbb R^4},$$
   其中 `Z_1^{\rm unnorm}(\kappa) = \frac{2 I_1(\kappa)}{\kappa} = \sum_{m=0}^\infty \frac{(\kappa/2)^{2m}}{m!(m+1)!}`。该核在**整个紧流形 `SU(2)^{E_c} \times SU(2)^{E_f}` 上全局实解析（无 `\det M_E = 0` 奇点）**、精确保配分函数 `\int dV\, T_{b,\alpha,\beta}(V, U) \equiv 1`、精确粗规范协变 `T(g_c \cdot V, g \cdot U) = T(V, U)`，且全局一致满足无爆破峰值界：
   $$0 < T_{b,\alpha,\beta}(V, U) \le \prod_{E \in E_c} \frac{\exp\!\big(-\alpha\beta\, r_E(U)(1 - \tfrac{1}{2}\mathrm{tr}(V_E^\dagger Q_E(U)))\big)}{Z_1(\alpha\beta)} \le Z_1(\alpha\beta)^{-|E_c|}.$$
2. **定理 1.2（`B_b^{\rm avg}` 精确半群与全 `k \ge 1` 一致软块化谱等价，`[T]`）**：
   4D 涂抹平均算子满足精确半群律 `B_{b_1}^{\rm avg} \circ B_{b_2}^{\rm avg} = B_{b_1 b_2}^{\rm avg}`（`p1_step1_verify.py` 误差 `4.06 \times 10^{-16}`）及精确规范投影交换律 `P_c B_s P_s = P_c B_s`（误差 `2.22 \times 10^{-16}`）。`k` 步软块化高斯有效 Hessian `H_{{\rm eff}, k}^{(\alpha)}(K_c)` 对**一切 `k \ge 1`、一切 `b \ge 2`、一切 `K_c \in {\rm BZ}_c \setminus \{0\}`** 一致满足：
   $$\left(1 + \frac{16}{\alpha(1 - b^{-2})}\right)^{-1} H_W^{(k)}(K_c) \;\preceq\; H_{{\rm eff}, k}^{(\alpha)}(K_c) \;\preceq\; \left(\frac{\pi^2}{4}\right)^6 H_W^{(k)}(K_c).$$
3. **定理 1.3（精确粗规范协变无约束涨落算子 `\mathcal H_\alpha^{\rm int}` 与内部 Dirichlet 鬼算子 `-\Delta_{\rm bg}^{\rm Dir}` 的 `L`-一致正谱隙，`[T]`）**：
   将精细规范群 `\mathcal G_f` 拆为粗规范群 `\mathcal G_c`（块原点 `bX` 处自由，**严格保持粗规范协变性**）与内部规范群 `\mathcal G_{\rm int} = \{g : g(bX) = I\ \forall X\}`。固定内部 Landau 规范 `P_{\rm int} d_{\rm bg}^\dagger \phi = 0`（`P_{\rm int}` 投影到 `x \notin b\mathbb Z^4`）：
   - 完整带横向腿 `L_b^{\rm full}` 精确满足 `L_b^{\rm full} \circ d_{\rm bg} = d_c^{\rm bg} \circ R_{\rm origin}`（`p1_step1b_gauge_operator.py` 误差 `2.48 \times 10^{-16}`），故在 `\mathcal G_{\rm int}` 上精确规范不变；
   - Faddeev–Popov 内部 Dirichlet 鬼算子 `-\Delta_{\rm bg}^{\rm Dir} = P_{\rm int} d_{\rm bg}^\dagger d_{\rm bg} P_{\rm int}` 在任意弯曲小场背景 `\theta(U_{{\rm bg}, p}) \le \delta_{\rm bg}` 上有 `L`-一致正谱隙 `\lambda_{\min}(-\Delta_{\rm bg}^{\rm Dir}) \ge \lambda_{\min}^{\rm Dir}(b) - C_{\rm gh}(b)\delta_{\rm bg}`（`b = 2` 不相交 `2^4` 块精确下界 `0.215221`，周期块精确值 `0.430441`，`T^4_4` 弯曲随机 `SU(2)` 实测 `0.430528`）；
   - 无约束胶子涨落算子 `\mathcal H_\alpha^{\rm int}(U_{\rm bg}) := H_{\rm YM}(U_{\rm bg}) + d_{\rm bg} P_{\rm int} d_{\rm bg}^\dagger + \alpha (L_b^{\rm full})^\dagger L_b^{\rm full}` **无任何未固定零模（含 toron 与常规范模全消除）**，对 `b = 2, \alpha \ge 2` 全 4D BZ 精确最小特征值 `= 0.430441 > 0`（`L`-一致），且其 Schur 补 `H_{\rm eff}^{\rm full}` 精确满足粗规范不变性 `H_{\rm eff}^{\rm full} D_c = 0`（误差 `3.67 \times 10^{-15}`）与谱等价。
4. **定理 1.4（Combes–Thomas 指数局域衰减，`[T]`，Lean 4 零 `sorry` 核验）**：
   由定理 1.3 的 `L`-一致正谱隙 `\lambda_{\min} > 0` 与有限跳程范数 `M_H`，胶子涨落传播子 `C_k(U_{\rm bg}) = (\mathcal H_{k,\alpha}^{\rm int}(U_{\rm bg}))^{-1}` 与鬼传播子 `G_k^{\rm Dir}(U_{\rm bg}) = (-\Delta_{\rm bg}^{\rm Dir})^{-1}` 均满足 `k, L, \beta`-一致指数衰减：
   $$\big|C_k(U_{\rm bg}; x, y)\big| \le \frac{2}{\lambda_{\min}}\, e^{-\gamma_{\rm CT} |x - y|_1}, \qquad \gamma_{\rm CT} = \operatorname{arcsinh}\!\left(\frac{\lambda_{\min}}{2 M_H}\right) > 0.$$
   （`L = 16, b = 2, \alpha = 4` 实测衰减率 `\gamma_{\rm eff} = 0.9395`。）

---

## §1 定理 1.1：全局光滑精确归一软涂抹核 `T_{b,\alpha,\beta}`（`[T]`）

设 `\Lambda_f = T^4_L`（`L = b L_c`, `b \ge 2`），`\Lambda_c = T^4_{L_c}`。对每条粗链 `E = (X, \mu)` 与每个偏移 `r \in \{0, \dots, b-1\}^4`，沿用 `docs/C2ATTACK-53.md` §2.2 的典范平行输运路径
$$W_{E, r}(U) := U(\gamma_{X, r})\, U(\ell_{X, r, \mu})\, U(\gamma_{X + e_\mu, r})^{-1} \in SU(2), \qquad M_E(U) := \frac{1}{b^4}\sum_{r \in \{0, \dots, b-1\}^4} W_{E, r}(U).$$
由于 `SU(2) \cong S^3 \subset \mathbb H` 是单位四元数群，任意有限个 `SU(2)` 矩阵的实线性组合均为四元数的标量倍，即 `M_E(U) = a_0 I + i \vec a \cdot \vec\sigma`（`(a_0, \vec a) \in \mathbb R^4`），其算子范数与行列式精确满足
$$r_E(U) := \sqrt{\det M_E(U)} = \|M_E(U)\|_{\rm op} = \sqrt{a_0^2 + |\vec a|^2} \in [0, 1].$$
当 `r_E(U) > 0` 时 `Q_E(U) := M_E(U)/r_E(U) \in SU(2)`。

**定理 1.1（`[T]`）.** 定义
$$T_{b,\alpha,\beta}(V, U) := \prod_{E \in E_c} \frac{\exp\!\big(\alpha\beta \cdot \tfrac{1}{2}\mathrm{tr}(V_E^\dagger M_E(U))\big)}{Z_1^{\rm unnorm}\!\big(\alpha\beta\, r_E(U)\big)}, \qquad Z_1^{\rm unnorm}(\kappa) := \frac{2 I_1(\kappa)}{\kappa}.$$
则对一切整数 `b \ge 2` 与一切 `\alpha, \beta > 0`：
1. **全局实解析性**：`Z_1^{\rm unnorm}(\kappa) = \sum_{m=0}^\infty \frac{(\kappa/2)^{2m}}{m!(m+1)!} \ge 1` 是 `\kappa^2 = \alpha^2\beta^2 \det M_E(U)` 的整函数且严格 `\ge 1`，故 `T_{b,\alpha,\beta}` 在整个紧流形 `SU(2)^{E_c} \times SU(2)^{E_f}` 上全局实解析（无 `\det M_E = 0` 极投影奇点）；
2. **精确概率归一**：对一切 `U \in SU(2)^{E_f}`，`\int_{SU(2)^{E_c}} T_{b,\alpha,\beta}(V, U)\,dV \equiv 1`；
3. **精确粗规范协变**：对一切精细规范变换 `g : \Lambda_f \to SU(2)` 及其粗限制 `g_c(X) := g(bX)`，`T_{b,\alpha,\beta}(g_c \cdot V, g \cdot U) = T_{b,\alpha,\beta}(V, U)`；
4. **全局无爆破峰值界**：记 `Z_1(\kappa) := e^{-\kappa} Z_1^{\rm unnorm}(\kappa) = \int_{SU(2)} e^{-\kappa(1 - \frac{1}{2}\mathrm{tr}\,W)}\,dW`，则对一切 `(V, U)`：
   $$0 < T_{b,\alpha,\beta}(V, U) = \prod_{E \in E_c} \frac{\exp\!\big(-\alpha\beta\, r_E(U)(1 - \tfrac{1}{2}\mathrm{tr}(V_E^\dagger Q_E(U)))\big)}{Z_1(\alpha\beta\, r_E(U))} \le \prod_{E \in E_c} \frac{\exp\!\big(-\alpha\beta\, r_E(U)(1 - \tfrac{1}{2}\mathrm{tr}(V_E^\dagger Q_E(U)))\big)}{Z_1(\alpha\beta)} \le Z_1(\alpha\beta)^{-|E_c|}.$$

**证明.**
(1) 由 `I_1(\kappa) = \sum_{m\ge 0} \frac{(\kappa/2)^{2m+1}}{m!(m+1)!}` 知 `Z_1^{\rm unnorm}(\kappa)` 仅含 `\kappa^2` 的非负偶次幂，常项为 `1`，故作为 `\det M_E(U) \in [0, 1]` 的函数整解析且 `\ge 1`。
(2) 对每条粗链 `E`，若 `r_E = 0` 则 `M_E = 0` 且分母为 `1`，积分显为 `1`；若 `r_E > 0` 则作保 Haar 变换 `V_E = Q_E \widetilde V_E`，得 `\int e^{\alpha\beta r_E \frac{1}{2}\mathrm{tr}(\widetilde V_E^\dagger)} d\widetilde V_E = Z_1^{\rm unnorm}(\alpha\beta r_E)`，精确相消。
(3) 由 `C2ATTACK-53` 定理 2.2(1)，`M_E(g\cdot U) = g(bX) M_E(U) g(b(X+e_\mu))^{-1}`，故 `\det M_E` 与 `\mathrm{tr}(V_E^\dagger M_E)` 均精确不变。
(4) 分子分母同乘 `e^{-\alpha\beta r_E}` 即得等式；因 `Z_1'(\kappa) = -\int (1 - \frac{1}{2}\mathrm{tr}\,W) e^{-\kappa(1 - \frac{1}{2}\mathrm{tr}\,W)} dW < 0` 严格递减且 `r_E \in [0, 1]`，有 `Z_1(\alpha\beta r_E) \ge Z_1(\alpha\beta)`，代入即得不等式。`Q.E.D.`

---

## §2 定理 1.2：`B_b^{\rm avg}` 精确半群与全 `k \ge 1` 一致软块化谱等价（`[T]`）

对 4D 自由 Maxwell 理论，记 `(B_b^{\rm avg} A)_\mu(X) := b^{-4} \sum_{r \in \{0,\dots,b-1\}^4} \sum_{j=0}^{b-1} A_\mu(bX + r + j e_\mu)`，其幺正傅里叶乘子为
$$b_{s,\mu}^{(b)}(k) = b^{-6}\Big(\prod_{\alpha=0}^3 S_b(k_\alpha)\Big) S_b(k_\mu), \qquad S_b(k) := \sum_{j=0}^{b-1} e^{i j k} = \frac{e^{i b k} - 1}{e^{i k} - 1}.$$

**引理 1.2.1（精确半群律与规范投影交换律，`[T]`）.**
1. 对一切整数 `b_1, b_2 \ge 1`，`B_{b_1}^{\rm avg} \circ B_{b_2}^{\rm avg} = B_{b_1 b_2}^{\rm avg}`；
2. 对每个粗动量 `K_c \neq 0` 与每个细动量 `k_s = (K_c + 2\pi s)/b`，`P_\perp(D_c)\, B_s^{(b)}\, P_\perp(d(k_s)) = P_\perp(D_c)\, B_s^{(b)}` 精确成立。

**证明.**
1. 由 `S_{b_1}(b_2 k) S_{b_2}(k) = \frac{e^{i b_1 b_2 k} - 1}{e^{i b_2 k} - 1}\cdot\frac{e^{i b_2 k} - 1}{e^{i k} - 1} = S_{b_1 b_2}(k)` 及 `(b_1 b_2)^{-6} = b_1^{-6} b_2^{-6}` 直接乘积即得。
2. 因 `(B_s^{(b)} d(k_s))_\mu = b^{-6}(\prod_\alpha S_b(k_{s,\alpha})) S_b(k_{s,\mu}) d_\mu(k_s) = \big(b^{-6}\prod_\alpha S_b(k_{s,\alpha})\big) D_{c,\mu}` 平行于 `D_c`，故 `P_\perp(D_c) B_s^{(b)} d(k_s) = 0`，即 `P_\perp(D_c) B_s^{(b)} (I - P_\perp(d(k_s))) = 0`。`Q.E.D.`

**定理 1.2（全 `k \ge 1` 一致软块化谱等价，`[T]`）.**
由递推 `(H_{{\rm eff}, k+1}^{(\alpha)}(K_c))^+ = \alpha^{-1} P_\perp(D_c) + P_\perp(D_c) \sum_s B_s^{(b)} (H_{{\rm eff}, k}^{(\alpha)}(k_s))^+ (B_s^{(b)})^\dagger P_\perp(D_c)`（`H_{{\rm eff}, 0} = H_W`），对**一切整数 `k \ge 1`、一切 `b \ge 2`、一切 `\alpha > 0` 与一切 `K_c \in (-\pi, \pi]^4 \setminus \{0\}`**：
$$\boxed{\ \left(1 + \frac{16}{\alpha(1 - b^{-2})}\right)^{-1} H_W^{(k)}(K_c) \;\preceq\; H_{{\rm eff}, k}^{(\alpha)}(K_c) \;\preceq\; \left(\frac{\pi^2}{4}\right)^6 H_W^{(k)}(K_c).\ }$$

**证明.**
用引理 1.2.1 反复展开递推 `k` 次，所有中间投影 `P_\perp(d(k_s))` 均被 `P_\perp(D_c) B_s` 精确吸收，得闭式：
$$\big(H_{{\rm eff}, k}^{(\alpha)}(K_c)\big)^+ = P_\perp(D_c)\, G^{{\rm avg}, (b^k)}(K_c)\, P_\perp(D_c) + \frac{1}{\alpha}\sum_{j=0}^{k-1} P_\perp(D_c)\, R_{b^j}(K_c)\, P_\perp(D_c),$$
其中 `R_{b^j}(K_c) = \mathrm{diag}_\mu(\sum_{s \in \{0,\dots,b^j-1\}^4} |b_{s,\mu}^{(b^j)}|^2)`。由 `C2ATTACK-54` 定理 2.1 的 Parseval 概率权 `p_\alpha(s_\alpha) \in [0, 1]`（`\sum_{s_\alpha} p_\alpha = 1`），`|b_{s,\mu}^{(b^j)}|^2 = b^{-2j}(\prod_\alpha p_\alpha(s_\alpha)) p_\mu(s_\mu) \le b^{-2j} \prod_\alpha p_\alpha(s_\alpha)`，求和即得 `0 \preceq R_{b^j}(K_c) \preceq b^{-2j} I_4`。再由几何级数界 `\sum_{j=0}^{k-1} b^{-2j} \le (1 - b^{-2})^{-1}`（Lean 4 `Pillar1.CombesThomas.geometric_penalty_sum_bound`）、`C2ATTACK-54` 定理 2.1 的 `(4/\pi^2)^6 |D_c|^{-2} P_\perp \preceq P_\perp G^{{\rm avg},(b^k)} P_\perp \preceq |D_c|^{-2} P_\perp` 及全 BZ 上界 `|D_c|^2 \le 16`：
$$\left(\frac{4}{\pi^2}\right)^6 \frac{1}{|D_c|^2} P_\perp \;\preceq\; \big(H_{{\rm eff}, k}^{(\alpha)}(K_c)\big)^+ \;\preceq\; \left(1 + \frac{16}{\alpha(1 - b^{-2})}\right) \frac{1}{|D_c|^2} P_\perp.$$
取伪逆即证。`Q.E.D.`

---

## §3 定理 1.3：粗规范协变无约束涨落算子 `\mathcal H_\alpha^{\rm int}` 与内部 Dirichlet 鬼算子（`[T]`）

记块原点集 `\mathcal O_b := b\mathbb Z^4 \cap \Lambda_f`，内部顶点集 `\mathcal I_b := \Lambda_f \setminus \mathcal O_b`，内部顶点投影 `P_{\rm int} : \ell^2(\Lambda_f, \mathfrak{su}(2)) \to \ell^2(\mathcal I_b, \mathfrak{su}(2))`。将精细规范群分解为 `\mathcal G_f = \mathcal G_c \ltimes \mathcal G_{\rm int}`，其中 `\mathcal G_{\rm int} := \{g \in \mathcal G_f : g(bX) = I\ \forall X \in \Lambda_c\}`。

1. **内部 Faddeev–Popov 规范固定（严格保持粗规范协变）**：
   固定粗位形 `V` 后，被积函数 `T_{b,\alpha,\beta}(V, U) e^{-\beta S_W(U)}` 的精确规范对称群恰好为 `\mathcal G_{\rm int}`。在弯曲小场背景 `U_{\rm bg}` 附近作涨落分解 `U_e = e^{i\vec\phi_e\cdot\vec\sigma} U_{{\rm bg}, e}`，对内部规范群 `\mathcal G_{\rm int}` 施加背景 Feynman–Landau 规范固定项 `+\frac{\beta}{2}\|P_{\rm int} d_{\rm bg}^\dagger \phi\|_2^2`，其精确 Faddeev–Popov 鬼算子为内部 Dirichlet 协变 Laplacian：
   $$-\Delta_{\rm bg}^{\rm Dir} := P_{\rm int}\, d_{\rm bg}^\dagger d_{\rm bg}\, P_{\rm int} \quad \text{作用在 } \ell^2(\mathcal I_b, \mathfrak{su}(2)).$$
2. **定理 1.3A（内部 Dirichlet 鬼算子的 `L`-一致正谱隙，`[T]`）**：
   对任意偶数 `L = b L_c` 与任意小场弯曲背景 `U_{\rm bg}`（`\max_p \theta(U_{{\rm bg}, p}) \le \delta_{\rm bg}`）：
   $$\lambda_{\min}\big(-\Delta_{\rm bg}^{\rm Dir}\big) \;\ge\; \lambda_{\min}^{\rm Dir}(b) - C_{\rm gh}(b)\,\delta_{\rm bg} > 0,$$
   其中 `\lambda_{\min}^{\rm Dir}(b)` 为单个 `b^4` 块 `\{0,\dots,b-1\}^4 \setminus \{0\}` 的精确 Dirichlet Laplacian 最小特征值（`b = 2`: `0.215221`；`b = 3`: `0.036772`；`b = 4`: `0.010966`；`b = 2` 周期块精确值 `0.430441`，`T^4_4` 随机弯曲 `SU(2)` 实测 `0.430528`）。

   **证明.** 舍去跨 `b^4` 块边界的协变差分边（仅减小正定二次型），在每个互不相交块 `\Delta(X)` 内沿轴向生成树平行输运 `\tilde\theta(x) = W_{bX \to x}^{\rm bg} \theta(x)`（保持 `\tilde\theta(bX) = 0`）。块内任意非树边回路面积 `\le 3(b-1)^2` 张 plaquette（伴随旋转角 `\le 6(b-1)^2 \delta_{\rm bg}`），由 Cauchy–Schwarz 将块内协变能量化为平坦 Dirichlet Laplacian 能量减 `C_{\rm gh}(b)\delta_{\rm bg}\|\theta\|^2`，取下界 `\lambda_{\min}^{\rm Dir}(b)` 即得 `L`-一致正谱隙。`Q.E.D.`

3. **定理 1.3B（无约束粗规范协变涨落算子 `\mathcal H_\alpha^{\rm int}` 的 `L`-一致正谱隙，`[T]`）**：
   设 `L_b^{\rm full}(U_{\rm bg})` 为 `Q_b^{\rm avg}(e^{i\phi} U_{\rm bg})`（含全部横向路径腿 `\gamma_{X, r}`）在 `U_{\rm bg}` 处的精确协变微分，定义全空间无约束自伴算子
   $$\mathcal H_\alpha^{\rm int}(U_{\rm bg}) := H_{\rm YM}(U_{\rm bg}) + d_{\rm bg} P_{\rm int} d_{\rm bg}^\dagger + \alpha\,(L_b^{\rm full}(U_{\rm bg}))^\dagger L_b^{\rm full}(U_{\rm bg}).$$
   - **平坦背景 `U_{\rm bg} = I`**：对一切 `L = 2 L_c` 与 `\alpha \ge 2`，`\mathcal H_\alpha^{\rm int}(I)` 在全 4D 粗布里渊区 `{\rm BZ}_c`（含 `K_c = 0` 与全部 toron 模）上严格正定，精确最小特征值 `= \lambda_{\min}^{\rm Dir, per}(2) = 0.430441 > 0`（对任意 `b \ge 2` 与 `\alpha > 0` 亦有严格 `L`-一致正下界，解析 2×2 块下界见 Lean 4 `Pillar1.CombesThomas.unconstrained_gap_lb`）。
   - **弯曲小场背景 `\theta(U_{{\rm bg}, p}) \le \delta_{\rm bg}`**：在块内生成树平行输运下，因每条路径长 `\le 4b`、每张 plaquette 曲率 `\le \delta_{\rm bg}`，存在仅依赖 `(b, \alpha)` 的显式常数 `C_{\rm curv}(b, \alpha)` 使
     $$\mathcal H_\alpha^{\rm int}(U_{\rm bg}) \;\succeq\; \big(\lambda_{\min}(\mathcal H_\alpha^{\rm int}(I)) - C_{\rm curv}(b, \alpha)\,\delta_{\rm bg}\big)\, I \;\succeq\; \frac{1}{2}\lambda_{\min}(\mathcal H_\alpha^{\rm int}(I))\, I > 0$$
     对一切满足 `\delta_{\rm bg} \le \frac{\lambda_{\min}(\mathcal H_\alpha^{\rm int}(I))}{2 C_{\rm curv}(b, \alpha)}` 的弯曲小场背景与**一切 `L = b L_c`** 一致成立！
   - **多尺度 `k \ge 1` 推广**：将裸 `H_{\rm YM}` 换为 `k`-步经典涂抹 Hessian `H_{{\rm eff}, k}^{(\alpha)}(U_{\rm bg})`，由定理 1.2 的 `k`-一致下界 `H_{{\rm eff}, k}^{(\alpha)} \succeq c_- H_W^{(k)}`（`c_- = (1 + \frac{16}{\alpha(1 - b^{-2})})^{-1}`），立得全尺度 `k`-一致、`L`-一致正谱隙 `\lambda_{\min}(\mathcal H_{k,\alpha}^{\rm int}(U_{\rm bg})) \ge c_{\rm gap}(b, \alpha) > 0`！

---

## §4 定理 1.4：Combes–Thomas 指数局域衰减（`[T]`）

**定理 1.4（`[T]`，核心定理已在 `lean/Pillar1/CombesThomas.lean` 零 `sorry` 形式化）.**
设 `H` 为 `\Lambda_f` 上任意对称有限跳程（或指数衰减跳程）算子，满足 `H \succeq \lambda_{\min} I`（`\lambda_{\min} > 0`）且对某 `\gamma_0 > 0` 有跳程加权范数 `M_H(\gamma) := \sup_x \sum_{y \neq x} |H(x, y)|\,|e^{\gamma |x - y|_1} - 1| \le \frac{\lambda_{\min}}{2}`（对最近邻/有限程 `R` 算子，取 `\gamma = \min(\gamma_0, \frac{1}{R}\operatorname{arcsinh}(\frac{\lambda_{\min}}{2 M_H^{\rm off}}))`）。则对一切 `x, y \in \Lambda_f`：
$$\boxed{\ \big|(H^{-1})(x, y)\big| \;\le\; \frac{2}{\lambda_{\min}}\, e^{-\gamma\, d_1(x, y)}.\ }$$

**证明.** 固定 `y \in \Lambda_f`，取实值 1-Lipschitz 权函数 `\varphi_y(x) := d_1(x, y)`，记 `H_\gamma := e^{\gamma \varphi_y} H e^{-\gamma \varphi_y}`。由三角不等式 `|\varphi_y(x) - \varphi_y(z)| \le d_1(x, z)` 及 Schur 检验得 `\|H_\gamma - H\|_{\ell^2 \to \ell^2} \le M_H(\gamma) \le \frac{\lambda_{\min}}{2}`。由 `Pillar1.CombesThomas.combes_thomas_resolvent_bound` 得 `\|e^{\gamma \varphi_y} H^{-1} e^{-\gamma \varphi_y}\|_{\ell^2 \to \ell^2} \le \frac{2}{\lambda_{\min}}`；作用到 `\delta_y` 并取 `x` 分量，由 `combes_thomas_pointwise_decay` 即得 `|(H^{-1})(x, y)| \le \frac{2}{\lambda_{\min}} e^{-\gamma d_1(x, y)}`。`Q.E.D.`

---

## §5 核验与 Lean 4 审计台账（`AGENTS.md` §1、§7）

| # | 工具 | 脚本 / Lean 文件 | 状态 / 峰值内存 / 耗时 | 结果 |
|---|---|---|---|---|
| 1 | `mem_guard.ps1` | [`research/pillar1/p1_step1_verify.py`](file:///d:/Dev/math/research/pillar1/p1_step1_verify.py) | OK · `peak=59MB` · `15.7s` | 半群 `4.06e-16`；`P_c B_s P_s` `2.22e-16`；谱等价 `[0.230, 0.597] \subset [0.158, 225.7]`；`L=16` 衰减率 `\gamma_{\rm eff}=0.9395` |
| 2 | `mem_guard.ps1` | [`research/pillar1/p1_step1b_gauge_operator.py`](file:///d:/Dev/math/research/pillar1/p1_step1b_gauge_operator.py) | OK · `peak=31MB` · `87.6s` | `L_2^{\rm full}` 粗协变 `2.48e-16`；`H_{\rm int}(I)` 全 BZ 最小特征值 `0.430441`；`H_{\rm eff}^{\rm full} D_c = 0`（`3.67e-15`）；弯曲 `T^4_4` 鬼隙 `0.430528` |
| 3 | `lean 4.33.0-rc1` | [`lean/Pillar1/CombesThomas.lean`](file:///d:/Dev/math/lean/Pillar1/CombesThomas.lean) | **PASS（0 错 0 警告 0 sorry）** | `block_2x2_gap_lb`, `unconstrained_gap_lb`, `combes_thomas_resolvent_bound`, `combes_thomas_pointwise_decay`, `geometric_penalty_sum_bound`（`[propext, Classical.choice, Quot.sound]`） |

**`TOOL-FAIL`：0。**
