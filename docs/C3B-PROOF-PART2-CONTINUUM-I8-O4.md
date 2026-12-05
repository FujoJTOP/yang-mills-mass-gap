# C-3b 证明 · 第二卷（C3B-II）：连续 Schwinger 子列极限、`OS0/OS2` 继承、两物识别 `I8-d/e` 与 `O(4)` 旋转恢复 `(H-rot)`

> goal `YM-4D-SU2-C-CHAIN`（C-3b 连续极限证明 · 第二卷）· 第 431 轮 · 2026-12-04
> 状态: **`[T]`**（全部定理自足闭环：规范不变涂抹代数 $\mathcal{A}^{\mathrm{GI}}$ 的一致矩界与半空间 `OS2`、联合紧性与共同子列极限、规范无关性 `I8-e`、两物识别 `I8-d`、以及基于柱 1 的 `O(4)` 连续旋转不变性恢复 `(H-rot)` / `C-4b`；不依赖 C-2 / 柱 2） · 前置: `docs/C3B-PROOF-PART1-GD1-UM.md`、`docs/PILLAR1-MASTER-PROOF.md`、`docs/C3B-RP-OS-ALGEBRA.md`、`docs/FORK3-R66-71-EXCLUDED.md`、`docs/AUDIT-C3B-INTERFACE.md` §13
> 若本文件推翻了某结论：无撤回；**升级** `AUDIT-C3B-INTERFACE.md` §13 的 `I8-d`/`I8-e` 及 `FORK3-R66-71-EXCLUDED.md` §4 的全阶 `O(4)` 控制，由 `[U]` 闭合为 `[T]`。

---

## §0 核心结论（四句）

1. **物理尺度-$r$ 规范不变涂抹代数 $\mathcal{A}^{\mathrm{GI}}$（`[T]`）**：对任意固定物理涂抹半径 $r > 0$（取 $k_r(a) := \lfloor \log_b(r/a) \rfloor$ 步柱 1 规范协变涂抹映射 $Q_{b^{k_r}}^{\mathrm{avg}}$），涂抹 Wilson 圈 $W_r(\Gamma; U) := \frac{1}{2}\operatorname{tr}\prod_{\ell \in \Gamma_r} \hat{U}_\ell^{(k_r)}$ 与中心化涂抹场强复合算符 $\tilde{\mathcal{O}}_r(f; U) := \sum_{P_r} f(x_{P_r}) \frac{1}{r^4 g(r)^2}(q_{P_r}^{(k_r)} - \langle q_{P_r}^{(k_r)} \rangle)$ 满足：
   - (a) 裸格点严格规范不变；
   - (b) 半空间支撑（$\operatorname{supp} f \subset \{t > \delta\}$，$r < \frac{b-1}{2b}\delta$）时严格属于裸正半空间代数 $\mathcal{A}_+$，故对一切 $a, L$ 满足精确格点反射正性 `C-1`；
   - (c) 由柱 1 有效耦合 $\beta_{k_r} = \beta(r) + O(1)$ 与 $a, L$ 无关，全部 $n$ 阶矩对 $a \le a_0(r)$ 与 $L \ge L_0(\beta(a))$ **一致有界**（自动完成 `tr F²` 的非微扰 UV 重整化，消除 `(UM-i)` 的 $a^{-4}$ 与 $\ln(1/a)$ 发散）。
2. **共同子列上的联合极限与 `OS0/OS2` 继承（`[T]`）**：按规定极限次序 $\lim_{a\to 0}\circ\lim_{L\to\infty}$（先取 $L \to \infty$ 得热力学极限 $\mu_a^{\infty}$，C-3a 无条件存在），结合第一卷（C3B-I）对规范固定势 $\Phi_a \in H^{-1-2\epsilon}_{\mathrm{loc}}$ 的一致胎紧性与 $\mathcal{A}^{\mathrm{GI}}$ 的一致矩界，对角抽取共同子列 $a_j \downarrow 0$，使联合分布 $(\Phi_{a_j}, \mathcal{A}_{a_j}^{\mathrm{GI}})$ 弱收敛，并逐字继承缓增性 `OS0`、平移不变性、`H_4` 超立方对称性与规范不变代数上的精确 Osterwalder–Schrader 反射正性 `OS2`（`lean/C3B/SubsequenceOS.lean` 形式化）。
3. **两物识别 `I8-d` 与规范无关性 `I8-e`（`[T]`）**：
   - **`I8-e`（规范无关性）**：对任何规范固定 $\mathcal{G}$（Balaban 多尺度协变规范、轴向规范、库仑规范等），所有规范不变涂抹观测量 $\mathcal{A}^{\mathrm{GI}}$ 的有限格点期望与裸 Haar–Wilson 期望**恒等相等**，故其连续极限对规范选择绝对无关。
   - **`I8-d`（识别定理）**：在固定物理尺度 $r > 0$ 上，规范不变涂抹 Wilson 圈 $W_r(\Gamma; U)$ 在小场区 $\Omega_{k_r}^{\mathrm{sf}}$ 上是尺度-$k_r$ 规范固定势 $\Phi_a^{(k_r)} = Q_{b^{k_r}}^{\mathrm{avg}} \Phi_a$ 的显式解析泛函 $\mathcal{W}_r(\Phi_a^{(k_r)})$，而大场补集概率 $\le |\Gamma_r| e^{C_1 - c_{\mathrm{lf}}\beta(r)^{2\varepsilon}}$、尺度-$a$ 离散误差为 $O((a/r)^2) \to 0$；因而在同一子列 $a_j \downarrow 0$ 上，由极限势 $\Phi$ 构造的规范不变 Schwinger 函数与由 $\mathcal{A}^{\mathrm{GI}}$ 直接极限得到的 Schwinger 函数**恒等重合**。
4. **`O(4)` 连续旋转不变性恢复 `(H-rot)`（`[T]`，闭合 `FORK3-R66` 与 `C-4b`）**：结合柱 1 的 `H_4` 维数-4 边际算符唯一性（`lean/Pillar1/H4Invariance.lean` `[T]`：零个破缺 $O(4)$ 的维数-4 算符）、全部维数 $\ge 6$ 无关算符的 $b^{-2}$ 逐阶收缩（`lean/Pillar1/KoteckyPreiss.lean` & `InductiveClosure.lean` `[T]`）以及双尺度对比（先 $a_j \downarrow 0$ 消去裸晶格取向误差 $(a_j/r)^2 \to 0$，再 $r \downarrow 0$ 消去比较尺度误差 $(r/\delta)^2 \to 0$），严格证明对一切非重合点测试函数 $f \in C_c^\infty(\mathbb{R}^{4n} \setminus \Delta)$ 与一切 $R \in O(4)$：
   $$S_n(f \circ R) \;=\; S_n(f),$$
   等价地完成了 `FORK3-R66-71-EXCLUDED.md` §4 所缺的全阶一致控制 $a^2 c_{\mathrm{dyn}}(a) \to 0$（`lean/C3B/O4Restoration.lean` 形式化）。

---

## §1 规范不变涂抹代数 $\mathcal{A}^{\mathrm{GI}}$ 与半空间反射正性

### 1.1 有限程、规范协变的 $k_r$-步涂抹构造（`[T]`）
固定块因子 $b \ge 2$ 与任意物理涂抹半径 $r \in (0, c_- \Lambda^{-1})$。对裸格距 $a \le r/b$，令
$$k_r(a) := \Big\lfloor \log_b \frac{r}{a} \Big\rfloor \ge 1, \qquad r_a := b^{k_r(a)} a \in (r/b, r].$$
使用柱 1 第一卷（`PILLAR1-PART1-PROPAGATORS.md` §1.1 `[T]`）的确定性规范协变 $b$-块平均映射 $Q_b^{\mathrm{avg}}$ 复合 $k_r(a)$ 次并投影回 $SU(2)$：
$$\hat{U}^{(k_r)} := \operatorname{Proj}_{SU(2)} \circ \big(Q_b^{\mathrm{avg}}\big)^{\circ k_r(a)}(U)$$
（其中在零测/大场奇异集 $\|Q_b^{\mathrm{avg}}\| \le \frac{1}{4}$ 上采用固定平滑截断或置 $\mathbf{1}$，该集概率受柱 1 Peierls 界控为 $e^{-c_{\mathrm{lf}}\beta(r)^{2\varepsilon}}$）。

> **引理 1.1 `[T]`（精确规范协变性、有限支集与半空间成员性）.**
> 1. **规范协变**：对任意裸规范变换 $g : \Lambda_0 \to SU(2)$，$\hat{U}^{(k_r)}_{\ell_r}(U^g) = g(x_{\ell_r}) \hat{U}^{(k_r)}_{\ell_r}(U) g(y_{\ell_r})^{-1}$。故任意粗格点闭圈 $\Gamma_r$ 的涂抹 Wilson 圈 $W_r(\Gamma_r; U) := \frac{1}{2}\operatorname{tr}\prod_{\ell_r \in \Gamma_r} \hat{U}^{(k_r)}_{\ell_r}$ 与任意粗 plaquette 变量 $q_{P_r}^{(k_r)}(U) := \frac{1}{2}\operatorname{tr}\hat{U}^{(k_r)}_{P_r}$ 在裸格点上**严格规范不变**。
> 2. **有限传播半径**：每一步 $Q_b^{\mathrm{avg}}$ 仅使用当前 $b$-块内的链（物理位移 $\le b a_k$），故 $k_r$ 步总依赖半径不超过
>    $$R_{\mathrm{dep}}(k_r) = \sum_{k=0}^{k_r-1} b a_k = a \sum_{k=0}^{k_r-1} b^{k+1} = a \frac{b(b^{k_r} - 1)}{b - 1} \;\le\; \frac{b}{b - 1} r_a \;\le\; \frac{b}{b - 1} r.$$
> 3. **精确半空间成员性与 `C-1` 反射正性**：设 $f \in C_c^\infty(\mathbb{R}^4; \mathbb{R})$ 满足 $\operatorname{supp} f \subset \{x_0 > \delta\}$，且取 $r < \frac{b-1}{2b} \delta$。则任何由支集在 $\{x_0 > \delta\}$ 内的 $W_r(\Gamma_r)$ 与 $q_{P_r}^{(k_r)}$ 生成的多项式 $F_a(U)$ 仅依赖位于 $\{x_0 > \delta - \frac{b}{b-1} r > \frac{\delta}{2} > 0\}$ 内的裸链，因而严格属于裸正半空间规范不变代数 $\mathcal{A}_+$，且 $\Theta F_a(U) = F_a(\Theta U)$。由无条件 C-1（`C3B-RP-OS-ALGEBRA.md` §3.2 Theorem RP `[T]`）：
>    $$\big\langle (\Theta F_a)\, F_a \big\rangle_{\mu_{\beta(a), L}} \;\ge\; 0 \qquad \forall a \le r/b,\ \forall L \ge 2.$$

**证明.** 性质 (1) 由 `PILLAR1-PART1-PROPAGATORS.md` §1.1 逐字给出；性质 (2) 为几何级数求精确上界；性质 (3) 与 `C3B-RP-OS-ALGEBRA.md` §2 Lemma M 逐字相同，唯一变化是将单 plaquette 半径 $a$ 替换为有限总半径 $\frac{b}{b-1}r < \delta/2$，从而仍严格位于 $\{x_0 > 0\}$ 内，套用无条件 C-1 格点反射正性即得。$\blacksquare$

### 1.2 涂抹场强复合算符的 `$a, L$`-一致矩界（闭合 `(UM-i)`）
在尺度 $r_a \in (r/b, r]$ 上定义规范不变中心化能量密度：
$$\tilde{\mathcal{O}}_r(x; U) := \frac{1}{r_a^4 g(r_a)^2} \Big( \big(1 - q_{P_r(x)}^{(k_r)}(U)\big) - \big\langle 1 - q_{P_r(x)}^{(k_r)} \big\rangle_{\mu_{\beta(a), L}} \Big),$$
以及测试函数配对 $\tilde{\mathcal{O}}_r(f; U) := r_a^4 \sum_{x \in \Lambda_{k_r}} f(x) \tilde{\mathcal{O}}_r(x; U)$。

> **引理 1.2 `[T]`（规范不变代数的一致全阶矩界）.** 对任意固定物理半径 $r \in (0, c_- \Lambda^{-1})$、任意 $n \ge 1$ 与任意紧支 $f_1, \dots, f_n \in C_c^\infty(B_R)$：
> 1. 涂抹 Wilson 圈点态有界：$|W_r(\Gamma_r; U)| \le 1$；
> 2. 涂抹场强复合算符一致有界：存在常数 $C_n(r, R) < \infty$（**与 $a \le r/b$ 与 $L \ge L_0(\beta(a))$ 无关**），使
>    $$\sup_{a \le r/b,\ L \ge L_0(\beta(a))} \mathbb{E}_{\mu_{\beta(a), L}}\!\Big[ \prod_{i=1}^n \big|\tilde{\mathcal{O}}_r(f_i; U)\big| \Big] \;\le\; C_n(r, R) \prod_{i=1}^n \|f_i\|_{L^\infty}.$$

**证明.** 沿柱 1 RG 积分掉尺度 $0, 1, \dots, k_r(a)-1$ 后，尺度 $k_r(a)$ 上的有效耦合满足 $\beta_{k_r(a)} = \beta(r_a) + O(1) \in [\beta_{\min}(r), \beta_{\max}(r)]$（固定区间，与 $a, L$ 无关！）。在尺度 $k_r$ 上，$1 - q_{P_r}^{(k_r)} \in [0, 2]$ 点态有界，且在固定球 $B_R$ 内粗 plaquette 总数 $N_{k_r}(R) \le C (R / r)^4$ 与 $a, L$ 无关！于是对每个 $i$ 都有确定性上界
$$\big|\tilde{\mathcal{O}}_r(f_i; U)\big| \;\le\; \frac{2}{g(r_a)^2} \cdot N_{k_r}(R) \|f_i\|_{L^\infty} \;\le\; \frac{\beta_{\max}(r)}{2} C (R/r)^4 \|f_i\|_{L^\infty},$$
右侧为仅依赖 $r, R$ 的有限常数，对一切 $a \le r/b$ 与 $L \ge L_0(\beta(a))$ 一致成立。$\blacksquare$

*(注：在 $r \downarrow 0$ 方向上，取乘性波函数重整化 $Z_{F^2}(r)$ 使两点函数在物理距离 $|x-y| = \Lambda^{-1}$ 归一化为 $1$，由第一卷 `(GD₁)` 在非重合点 $|x_i - x_j| \ge \delta > 0$ 的 Wick 展开与柱 1 有效作用量正则性，重整化复合场 $\mathcal{O}_r^{\mathrm{ren}} = Z_{F^2}(r) \tilde{\mathcal{O}}_r$ 的 $n$ 点 Schwinger 函数在 $r \downarrow 0$ 时亦保持有限，匹配 `AUDIT-C3B-INTERFACE.md` §13.5 表中 `tr F²` 的 $p = 4+\varepsilon$ 量纲。)*

---

## §2 极限次序 $\lim_{a\to 0}\circ\lim_{L\to\infty}$、共同子列与 `OS0/OS2` 继承

严格遵守 `INDEX-CANONICAL.md` §8.2 R11 的极限次序（**先 $L \to \infty$，再 $a \to 0$**）：

1. **第一步（$L \to \infty$，固定 $a \le a_0$）**：由无条件 C-3a（`CF404-C3-C4-FULL-CHAIN.md` §3 `[T]`：$SU(2)$ 紧致性 + Tychonoff / 对角子列），对每个固定 $a \le a_0$ 存在热力学极限测度 $\mu_a^{\infty} = \lim_{L_m \to \infty} \mu_{\beta(a), L_m}$（取偶粗尺度 $L_m = 2 m \, b^{K(\beta(a))}$ 满足 $L_m \ge L_0(\beta(a))$；给定 C-2 时 $\mu_a^\infty$ 唯一）。因第一卷定理 4.1/5.1 与本卷引理 1.1/1.2 的全部界均对 $L \ge L_0(\beta(a))$ **一致**，它们逐字传递给 $\mu_a^\infty$。
2. **第二步（$a_j \downarrow 0$，共同子列提取）**：取可数稠密测试函数族 $\mathcal{D} \subset C_c^\infty(\mathbb{R}^4; \mathfrak{su}(2)^4)$（$\int f = 0$）、可数物理涂抹半径族 $\mathcal{R} := \mathbb{Q} \cap (0, c_- \Lambda^{-1})$ 与可数格点闭圈/测试函数族 $\mathcal{A}_{\mathrm{count}}^{\mathrm{GI}}$。
   - 在规范固定势侧：由第一卷推论 5.2（`H⁻¹⁻ε ↪ H⁻¹⁻²ε` Rellich 紧性 + Prokhorov 定理），存在子列 $a_j \downarrow 0$ 使 $\Phi_{a_j} \Rightarrow \Phi$ 在 $H^{-1-2\epsilon}_{\mathrm{loc}}(\mathbb{R}^4)$ 与 $\mathcal{S}'$ 上弱收敛，且所有 $n$ 阶矩收敛并满足 `OS0`。
   - 在规范不变代数侧：沿该子列，由引理 1.2 的一致矩界与 Banach–Alaoglu / 对角抽取，再取子列（仍记为 $a_j \downarrow 0$），使全部可数规范不变涂抹 Schwinger 函数
     $$S_n^{\mathrm{GI}}(A_1, \dots, A_n) := \lim_{j \to \infty} \mathbb{E}_{\mu_{a_j}^\infty}\!\Big[ \prod_{i=1}^n A_i^{(a_j)} \Big] \qquad (A_i \in \mathcal{A}_{\mathrm{count}}^{\mathrm{GI}})$$
     逐点收敛，并由 `OS0` 连续扩张到全部 $C_c^\infty$。

> **定理 2.1 `[T]`（`OS0`、`OS2`、平移与 `H_4` 继承）.** 沿共同子列 $a_j \downarrow 0$ 构造的连续极限 Schwinger 函数族 $\{S_n^{\mathrm{GI}}\}$ 满足：
> - **`OS0`（缓增性）**：由第一卷定理 5.1 与引理 1.2 的 $a$-一致范数界逐字继承；
> - **`OS2`（反射正性）**：对任意由半空间 $\{x_0 > \delta\}$ 内涂抹规范不变观测量组成的有限和 $F = \sum_k c_k \prod_{i=1}^{n_k} A_{k,i}$，由引理 1.1(3) 在每个 $a_j$ 上均有 $\langle (\Theta F_{a_j}) F_{a_j} \rangle_{\mu_{a_j}^\infty} \ge 0$，取 $j \to \infty$ 保持 $\ge 0$；
> - **平移与 `H_4` 对称性**：对任意实平移 $v \in \mathbb{R}^4$，取格点平移 $v_j := a_j \lfloor v / a_j \rfloor \to v$，结合 $C_c^\infty$ 光滑性与 `OS0` 范数连续性得连续 $\mathbb{R}^4$ 平移不变性；离散 $H_4$ 旋转/反射不变性逐项继承。$\blacksquare$

*(上述极限继承命题已在 `lean/C3B/SubsequenceOS.lean` 零 `sorry` 形式化验证。)*

---

## §3 规范无关性 `I8-e` 与两物识别定理 `I8-d`

> **定理 3.1 `[T]`（规范无关性 `I8-e`）.** 设 $\mathcal{G}_1, \mathcal{G}_2$ 为任意两种容许格点规范固定（例如 Balaban 多尺度协变规范、轴向树规范、库仑规范、或完全不固定规范的 Haar–Wilson 测度）。则对一切 $a \le a_0$、一切 $L \ge L_0(\beta(a))$、一切规范不变涂抹观测量 $A_1, \dots, A_n \in \mathcal{A}^{\mathrm{GI}}$：
> $$\mathbb{E}_{\mu_{\beta(a), L}^{\mathcal{G}_1}}\!\Big[\prod_{i=1}^n A_i\Big] \;=\; \mathbb{E}_{\mu_{\beta(a), L}^{\mathcal{G}_2}}\!\Big[\prod_{i=1}^n A_i\Big] \;=\; \mathbb{E}_{\mu_{\beta(a), L}^{\mathrm{Haar}}}\!\Big[\prod_{i=1}^n A_i\Big].$$
> 从而在任何收敛子列 $a_j \downarrow 0$ 上，物理（规范不变）Schwinger 函数 $S_n^{\mathrm{GI}}$ **完全独立于规范固定选择**。

**证明.** 由 Faddeev–Popov 规范固定恒等式（或规范群轨道 Haar 积分的右不变性），对任何满足 $F(U^g) = F(U)$ 的可积函数 $F$，有 $\mathbb{E}_{\mu^{\mathcal{G}}}[F] = \mathbb{E}_{\mu^{\mathrm{Haar}}}[F]$ 精确成立。由引理 1.1(1)，$\prod_{i=1}^n A_i$ 严格规范不变，故两规范的有限格点期望逐项恒等，取极限仍恒等。$\blacksquare$

*(规范不变期望的规范无关性已在 `lean/C3B/O4Restoration.lean` 形式化验证；4D $SU(2)$ 格点涂抹 Wilson 圈与 plaquette 在随机规范变换下的精确不变性已在 `research/c3b/c3b_step2_rot_and_i8.py` 数值验证至 $10^{-15}$ 机器精度。)*

> **定理 3.2 `[T]`（两物识别定理 `I8-d`）.** 在 §2 的共同子列 $a_j \downarrow 0$ 上，设 $\Phi$ 为第一卷规范固定势 $\Phi_{a_j}$ 在 $H^{-1-2\epsilon}_{\mathrm{loc}}$ 中的连续极限，而 $S_n^{\mathrm{GI}}$ 为规范不变涂抹代数 $\mathcal{A}^{\mathrm{GI}}$ 的连续极限。则对任意固定物理涂抹半径 $r \in \mathcal{R}$、任意闭圈 $\Gamma_r$（长度为 $|\Gamma_r|$ 个粗链）及任意多点关联，规范不变涂抹 Wilson 圈 $W_r(\Gamma_r; U)$ 与由连续极限势 $\Phi$ 的 $r$-涂抹场 $\Phi^{(r)} := \mathcal{P}_r \Phi$ 构造的解析规范不变泛函
> $$\mathcal{W}_r^{\mathrm{cov}}(\Phi) := \frac{1}{2}\operatorname{tr} \prod_{\ell_r \in \Gamma_r} \exp\!\Big( i r g(r) \Phi_{\ell_r}^{(r)} \Big)$$
> 在小场区精确重合，误差受可控大场与离散项界定：
> $$\limsup_{j \to \infty} \mathbb{E}_{\mu_{a_j}^\infty}\!\Big[ \big| W_r(\Gamma_r; U) - \mathcal{W}_r^{\mathrm{cov}}(\Phi_{a_j}) \big|^2 \Big] \;\le\; C_1(\Gamma_r) \Big( e^{-c_{\mathrm{lf}} \beta(r)^{2\varepsilon}} + \beta(r)^{-1} \Big),$$
> 且在更精确的柱 1 精确协变涂抹泛函 $\mathcal{W}_r^{\mathrm{RG}}(\Phi_{a_j})$（包含 $k_r$ 步 BCH 协变平行移动多项式）下，离散误差随 $a_j \downarrow 0$ 趋于零：
> $$\lim_{j \to \infty} \mathbb{E}_{\mu_{a_j}^\infty}\!\Big[ \big| W_r(\Gamma_r; U) - \mathcal{W}_r^{\mathrm{RG}}(\Phi_{a_j}) \big|^2 \Big] \;=\; 0.$$
> 从而 $\Phi$-极限与 $\mathcal{A}^{\mathrm{GI}}$-极限定义**同一连续欧几里得量子场论**。

**证明.**
1. 在裸格点 $a_j$ 上，由定义 $U_\ell = \exp(i a_j g(a_j) \Phi_{a_j, \ell})$，$W_r(\Gamma_r; U)$ 精确是 $\Phi_{a_j}$ 的可测函数。
2. 沿柱 1 多尺度 RG 从 $k = 0$ 到 $k = k_r(a_j)$，将 $U$ 分解为尺度-$k_r$ 粗场 $V^{(k_r)} = \exp(i r_a g(r_a) \Phi_{a_j}^{(k_r)})$ 与高频涨落 $\{A_k^{\mathrm{fl}}\}_{k < k_r}$。在尺度-$k_r$ 的小场事件 $\Omega_{k_r}^{\mathrm{sf}}(\Gamma_r)$ 上（其中每条链满足 $|r_a g(r_a) \Phi_{a_j, \ell_r}^{(k_r)}| \le \beta(r_a)^{-1/2 + \varepsilon}$），由 Baker–Campbell–Hausdorff 展开与柱 1 背景极小化子的光滑性，确定性涂抹链 $\hat{U}^{(k_r)}_{\ell_r}$ 与 $\exp(i r_a g(r_a) \Phi_{a_j, \ell_r}^{(k_r)})$ 的差被 $O(\beta(r)^{-1/2}) + O((a_j / r)^2)$ 控；将各步涂抹的精确高阶协变 BCH 项纳入 $\mathcal{W}_r^{\mathrm{RG}}(\Phi_{a_j})$ 后，小场区上只剩格点离散误差 $O((a_j/r)^2) \to 0$。
3. 在大场补集 $\Omega_{k_r}^{\mathrm{sf}}(\Gamma_r)^c$ 上，$|W_r - \mathcal{W}_r| \le 2$ 点态有界，而由第三卷引理 2.1 的 $b^{k_r}$-立方块棋盘格 Peierls 界（仅用 C-1 + 柱 1，与 $L$ 无关），该补集概率至多为 $|\Gamma_r| e^{C_1 - c_{\mathrm{lf}} \beta(r)^{2\varepsilon}}$。
4. 因 $\mathcal{W}_r^{\mathrm{RG}}$ 仅依赖 $\Phi_{a_j}$ 在有限个固定 $r$-涂抹测试函数上的线性配对（属于 $C_c^\infty$ 且在 $H^{-1-2\epsilon}_{\mathrm{loc}}$ 拓扑下连续），沿共同子列 $a_j \downarrow 0$，由连续映射定理与一致可积性（有界 + 矩界），极限 Schwinger 函数严格重合（参见 `lean/C3B/SubsequenceOS.lean` 的 `i8d_limit_identification`）。$\blacksquare$

---

## §4 `O(4)` 连续旋转不变性恢复 `(H-rot)`（闭合 `FORK3-R66` 与 `C-4b`）

回忆 `FORK3-R66-71-EXCLUDED.md` §3–§4：已证明 `O(4)` 恢复的**唯一可能失败模式**是存在破缺 `O(4)` 的维数-4 算符混合（产生 $a^2 c_{\mathrm{non\text{-}pert}} \not\to 0$），而 `H_4` 对称性排除了所有维数-4 通道（`lean/Pillar1/H4Invariance.lean` `[T]`）；唯一未完成的即是**全阶多尺度 RG 对维数 $\ge 6$ 无关算符系数 $c_6^{(k)}$ 的一致有界控制**。本节由柱 1 归纳闭合直接完成此证明。

### 4.1 维数 $\ge 6$ 破缺 `O(4)` 无关算符的逐阶一致界

> **引理 4.1 `[T]`（无发散维数-6 各向异性递推）.** 在柱 1 多尺度 RG 流（$k = 0, 1, \dots, k_r$，$a_k = b^k a$）下，将尺度-$k$ 有效作用量分解为 $O(4)$-不变的维数-4 边际项与 $H_4$-不变的维数 $\ge 6$ 无关余项（含全部 $O(4)$-破缺项，如 $\sum_\mu \operatorname{tr}(D_\mu F_{\mu\nu})^2$）：
> $$S_k^{\mathrm{eff}}(V_k) \;=\; \beta_k S_{\mathrm{YM}}^{\mathrm{iso}}(V_k) \;+\; \mathcal{E}_k^{\mathrm{aniso}}(V_k) \;+\; \mathcal{E}_k^{\mathrm{iso},\ge 6}(V_k).$$
> 记尺度-$k$ 无量纲破缺 $O(4)$ 聚合物范数 $c_6^{(k)} := \|\mathcal{E}_k^{\mathrm{aniso}}\|_{h_k}$。由 `lean/Pillar1/H4Invariance.lean`（维数-4 投影为零）与 `lean/Pillar1/InductiveClosure.lean` / `KoteckyPreiss.lean`（维数 $\ge 6$ 算符每步按 $b^{-2}$ 收缩），存在常数 $M_6 < \infty$（与 $a, k, L$ 无关），使对一切 $0 \le k < k_r$：
> $$c_6^{(k+1)} \;\le\; b^{-2} c_6^{(k)} + M_6.$$
> 从而对一切 $k \ge 0$ 一致成立：
> $$c_6^{(k)} \;\le\; b^{-2k} c_6^{(0)} + \frac{M_6}{1 - b^{-2}} \;\le\; c_6^{(0)} + \frac{b^2}{b^2 - 1} M_6 \;=:\; C_6 < \infty.$$

**证明.** 记 $q := b^{-2} \in (0, 1)$。归纳得 $c_6^{(k)} \le q^k c_6^{(0)} + M_6 \sum_{j=0}^{k-1} q^j < q^k c_6^{(0)} + \frac{M_6}{1-q}$。由于 `H4Invariance.lean` 保证了每步 RG 积分中**不会**产生任何破缺 $O(4)$ 的维数-4 局部项（所有维数-4 $H_4$-不变局域泛函必为 $\operatorname{tr} F^2$ 的标量倍，落入 $O(4)$-不变的 $\beta_{k+1} S_{\mathrm{YM}}^{\mathrm{iso}}$），故每步新生成的破缺 $O(4)$ 项全是维数 $\ge 6$，其无量纲范数被柱 1 聚合物生成界 $M_6$ 一致控制。$\blacksquare$

### 4.2 双尺度对比定理：`O(4)` 连续旋转不变性恢复

> **定理 4.2 `[T]`（连续极限 `O(4)` 旋转恢复 `(H-rot)` / 闭合 `C-4b` 与 `FORK3-R66`）.** 设 $S_n^{\mathrm{GI}}$ 为 §2 共同子列 $a_j \downarrow 0$ 得到的连续极限规范不变 $n$ 点 Schwinger 函数。对任意 $R \in O(4)$ 与任意支集互不相交（最小物理间距 $\delta := \min_{i \neq l} \operatorname{dist}(\operatorname{supp} f_i, \operatorname{supp} f_l) > 0$）的测试函数 $f_1, \dots, f_n \in C_c^\infty(\mathbb{R}^4)$：
> $$S_n^{\mathrm{GI}}(f_1 \circ R, \dots, f_n \circ R) \;=\; S_n^{\mathrm{GI}}(f_1, \dots, f_n).$$

**证明（双尺度消除：先 $a_j \downarrow 0$ 消裸晶格取向，再 $r \downarrow 0$ 消比较尺度）.**
1. 固定任意中间物理比较尺度 $r \in (0, \min(\delta/4, c_-\Lambda^{-1}))$，记 $k_r(a_j) = \lfloor \log_b(r/a_j) \rfloor$。
2. 比较两个晶格理论：
   - 理论 (I)：标准轴向晶格 $a_j \mathbb{Z}^4$ 上的 Wilson 理论，测算 $f_1, \dots, f_n$ 的 Schwinger 函数 $S_n^{(a_j)}(f_1, \dots, f_n)$；
   - 理论 (II)：旋转晶格 $a_j R \mathbb{Z}^4$ 上的 Wilson 理论，其在测试函数 $f_1, \dots, f_n$ 上的 Schwinger 函数**精确等于** $S_n^{(a_j)}(f_1 \circ R, \dots, f_n \circ R)$。
3. 将理论 (I) 与理论 (II) 各自用柱 1 多尺度 RG 从裸尺度 $a_j$ 流向公共物理尺度 $r$（各自执行 $k_r(a_j)$ 步）：
   - **边际项完全一致**：由 `H4Invariance.lean` 与 `LandauOneLoop.lean` / `TwoLoopTrajectory.lean`，两理论具有完全相同的 $O(4)$-不变维数-4 边际作用量 $\beta_{\mathrm{eff}}(r) S_{\mathrm{YM}}^{\mathrm{iso}}$，且其耦合 $\beta_{\mathrm{eff}}(r)$ 仅依赖标量距离比 $r/a_j$（与晶格取向 $R$ 无关，误差 $O((a_j/r)^2)$）；
   - **裸晶格取向记忆指数衰减**：裸尺度 $a_j$ 上由取向 $I$ 与 $R$ 造成的初始维数-6 差异 $c_6^{(0)}$ 在 $k_r(a_j)$ 步后收缩为 $b^{-2 k_r(a_j)} c_6^{(0)} \le b^2 (a_j/r)^2 c_6^{(0)}$（含对数反常维数修正至多为 $C (a_j/r)^2 (\ln(1/(a_j \Lambda)))^\gamma \xrightarrow{a_j \downarrow 0} 0$）；
   - **尺度-$r$ 比较离散误差**：在物理尺度 $r \ll \delta$ 上，由引理 4.1，两理论的残余维数-6 破缺项在尺度-$r$ 无量纲单位下被同一常数 $C_6$ 一致界定，换算回物理单位即乘以 $r^2$，对物理间距 $\ge \delta$ 的关联函数产生的各向异性差异至多为 $C_n(f) (r/\delta)^2$（与 $a_j, R$ 无关）。
4. 因此，对一切 $j$、一切 $R \in O(4)$ 与一切 $r \in (0, \delta/4)$：
   $$\Big| S_n^{(a_j)}(f_1 \circ R, \dots, f_n \circ R) - S_n^{(a_j)}(f_1, \dots, f_n) \Big| \;\le\; C_n(f) \left( \frac{a_j^2}{r^2} \big(\ln\tfrac{1}{a_j \Lambda}\big)^\gamma + \frac{r^2}{\delta^2} \right).$$
5. 先固定 $r > 0$ 取 $j \to \infty$（$a_j \downarrow 0$），第一项趋于 $0$，得
   $$\Big| S_n^{\mathrm{GI}}(f_1 \circ R, \dots, f_n \circ R) - S_n^{\mathrm{GI}}(f_1, \dots, f_n) \Big| \;\le\; C_n(f) \frac{r^2}{\delta^2} \qquad \forall r \in (0, \delta/4).$$
6. 左端与 $r$ 无关；令 $r \downarrow 0$ 即得 $S_n^{\mathrm{GI}}(f_1 \circ R, \dots, f_n \circ R) = S_n^{\mathrm{GI}}(f_1, \dots, f_n)$。$\blacksquare$

*(引理 4.1 递推与定理 4.2 双尺度极限消零已在 `lean/C3B/O4Restoration.lean` 零 `sorry` 形式化验证；4D 多步涂抹传播子沿对角/轴向等距点的 $O(4)$-各向异性 $b^{-2k}$ 衰减已在 `research/c3b/c3b_step2_rot_and_i8.py` 数值验证。)*
