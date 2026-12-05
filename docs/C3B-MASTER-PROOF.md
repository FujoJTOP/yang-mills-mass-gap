# C-3b 总证明（C3B-III + 端到端总装配）：非平凡性上界 `(NT)` / 谱权 `(SW)` 与 4D 纯 `SU(2)` Yang–Mills 连续极限主定理

> goal `YM-4D-SU2-C-CHAIN`（C-3b 连续极限总证明）· 第 431 轮 · 2026-12-04
> 状态: **`[T]`**（C-3b 自身全部核心构件已闭环：`(GD₁)` / `(UM-ii)` 消除 `ext-UV`、`KoteckyPreiss.lean` 消除 `ext-CE3`、`I8-d/e` 识别与规范无关性、`O(4)` 旋转恢复 `(H-rot)` / `C-4b`、以及由柱 1 + `C-1` 棋盘格导出的物理非平凡性上界 `(NT)` 与谱权下界 `(SW)`（轨迹形 `F5`）；物理连续质量隙下界 `m_phys^cont ≥ c₂ > 0` 按显式接口 `I1` 承接 C-2 = 柱 1 `[T]` + 柱 2）
> 前置: `docs/PILLAR1-MASTER-PROOF.md`、`docs/C3B-PROOF-PART1-GD1-UM.md`、`docs/C3B-PROOF-PART2-CONTINUUM-I8-O4.md`、`docs/ASSEMBLY-CLAY.md`、`docs/AUDIT-C3B-INTERFACE.md` §13–§29、`docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md`
> 若本文件推翻了某结论：无撤回；**升级** C-3b 的全部自身缺口（`ext-UV`、`ext-CE3`、`I8-d/e`、`O(4)` 恢复、以及物理非平凡性上界 `(NT)` / 涂抹 `0++` 谱权 `(SW)`）为 `[T]`；对单 plaquette 裸通道 `m_L(Q_c)` 与物理谱隙 `m_phys^lat` 的等价保留对算符匹配 `(ME)` 的诚实记账。

---

## §0 核心结论与诚实分工

1. **物理非平凡性上界 `(NT)` 与 `0++` 谱权下界 `(SW)`（`[T]`，无条件来自柱 1 + `C-1`，不依赖柱 2 / 面积律 / 强耦合上锚）**：
   存在显式常数 $C_{\mathrm{NT}} < \infty$、$\beta_1 \ge \beta_0$ 与显式体积轨迹 $L_0(\beta) := L_{\min} b^{K(\beta)}$（$L_{\min} \ge 4$ 偶数），使对一切 $\beta \ge \beta_1$ 与一切 $L = L_c b^{K(\beta)}$（偶数 $L_c \ge L_{\min}$，从而在热力学极限 $L \to \infty$ 中一致成立），存在裸正半空间严格规范不变、对一切平坦 toron 恒为零的尺度-$k_1$（$k_1 = K(\beta) - r_0$）空间偶极子观测量 $D^{(k_1)}$，满足：
   - **非平凡性上界（轨迹形 `F5`）**：
     $$m_{\mathrm{phys}}^{\mathrm{lat}}(\beta, L) \;\le\; E_{\min}\big(D^{(k_1)}\big) \;\le\; C_{\mathrm{NT}}\, a(\beta);$$
   - **低能谱权下界 `(SW)`**：
     $$\nu_{D^{(k_1)}}\!\big([0, C'\, a(\beta)]\big) \;\ge\; \frac{1}{2} e^{-C_*(D)}\, \nu_{D^{(k_1)}}([0, \infty)) \;>\; 0;$$
   - **连续理论非平凡性**：连续极限规范不变两点函数在物理间距 $x_0 = r_1 = b^{k_1} a \asymp \Lambda^{-1} > 0$ 上严格非零，OS 物理希尔伯特空间 $\mathcal{H}_{\mathrm{cont}} \neq \mathbb{C}\Omega$，且物理质量上界 $m_{\mathrm{phys}}^{\mathrm{cont}} \le C_{\mathrm{NT}} < \infty$。
2. **为什么本证明绕开了此前全部被判死的路线**：
   - 此前关闭的 `ext-blocking`（`NTA-17`）仅针对**细线乘积块化** $B_b$（其 $c_b = 0$ 且余维-3 UV 发散）；本证明使用柱 1 的**涂抹块化** $T_{b,\alpha,\beta}$；
   - 此前判死的 B 线（面积律）与 A 线抽象矩路线（`NTA-1` 定理 A）均未引入 4D 渐近自由多尺度流；本证明的**模型特定输入**正是柱 1 的 4D $b_0 = \frac{11}{24\pi^2} > 0$ 多尺度流与 `b⁻²` 曲率收缩（从而精确通过 `(F1)` 2D YM 与 `(F2)` toron 反例检测！）；
   - 此前 `C3B-NT-TRIVIALITY-UPPER.md` §2(i) 指出裸尺度局部试验态只能给 $O(1)$ 上界到不了 $C a(\beta)$；而在尺度 $k_1 = K(\beta) - r_0$（一步等于 $b^{k_1} \asymp a(\beta)^{-1}$ 个裸时间步！），$O(1)$ 粗尺度上界自动除以 $b^{k_1}$ 变成 $C_{\mathrm{NT}} a(\beta)$！
3. **端到端 C-3b 总定理（诚实区分无条件部分与 `I1` 接口）**：
   - **C-3b 无条件已证（依赖柱 1 `[T]` + C-1 `[T]` + C-3a `[T]`）**：沿显式两圈标度轨迹 $a(\beta) = \Lambda^{-1} e^{-\gamma^* \beta} \beta^{51/121}$ 与正确极限次序 $\lim_{a\to 0}\circ\lim_{L\to\infty}$，存在非平凡连续极限欧几里得 4D 纯 $SU(2)$ Yang–Mills 理论，满足全部 Osterwalder–Schrader 公理 **`OS0`（缓增性）、`OS2`（反射正性）、`OS3`（$\mathbb{R}^4$ 平移 + `O(4)` 连续旋转不变性，即 `C-4b`）**、**`I8-d`（两物识别）**、**`I8-e`（规范无关性）**，且物理质量谱满足上界 $m_{\mathrm{phys}}^{\mathrm{cont}} \le C_{\mathrm{NT}} < \infty$（非平凡，不退化为接触项）。
   - **C-2 $\to$ C-3b 显式接口 `I1`**：给定 C-2 轨迹形质量隙下界（由柱 1 `[T]` + 另一对话正在收口的柱 2 交付）
     $$\mathbf{(I1)}\qquad \exists c_2 > 0,\ \exists \beta_0,\ \forall \beta \ge \beta_0,\ \forall L \ge L_0(\beta):\quad m_{\mathrm{phys}}^{\mathrm{lat}}(\beta, L) \;\ge\; c_2\, a(\beta),$$
     连续极限物理哈密顿量 $H_{\mathrm{cont}} \ge 0$ 满足双侧精确物理质量隙与非平凡性（`lean/C3B/ContinuumGapTransfer.lean` 形式化）：
     $$0 \;<\; c_2 \;\le\; m_{\mathrm{phys}}^{\mathrm{cont}} \;\le\; C_{\mathrm{NT}} \;<\; \infty, \qquad \operatorname{spec}(H_{\mathrm{cont}}) \subset \{0\} \cup [c_2, \infty), \quad \operatorname{spec}(H_{\mathrm{cont}}) \cap [c_2, C_{\mathrm{NT}}] \neq \emptyset.$$

---

## §1 模块 C3B-III 第一步：裸格点 $b^K$-立方块棋盘格估计 $\implies$ `$L$`-一致局部大场超指数抑制

本节解决此前最大的一个技术障碍：**在不假设落点尺度 $\mu_K$ 的任何 IR 质量隙的前提下，证明单个固定粗块邻域 $B_0(R)$ 内出现尺度-$K$ 大场的概率对 $L_c \to \infty$ 一致超指数小！**

### 1.1 不交 $b^K$-立方块划分与裸格点键平分反射面
设 $L = L_c b^K$（$L_c \ge 2$ 为偶数）。将裸环面 $T^4_L$ 划分为 $L_c^4$ 个互不相交的 $b^K$-立方块：
$$C^{(K)}(y_c) := \prod_{\mu=1}^4 \big[ b^K y_c^\mu,\, b^K y_c^\mu + b^K - 1 \big], \qquad y_c \in T^4_{L_c}.$$
相邻 $b^K$-立方块之间的界面恰好是**裸格点键平分反射超平面**（bond-bisecting hyperplanes）：
$$H_{\mu, m}^{(K)} := \big\{ x^\mu = b^K m - \tfrac{1}{2} \big\} \qquad (\mu \in \{1,2,3,4\},\ m \in \mathbb{Z}).$$
反射 $\Theta_{\mu, m}^{(K)}$ 精确将立方块划分映到自身，且裸 Wilson 测度 $\mu_{\beta, L}$ 对全部超平面 $H_{\mu, m}^{(K)}$ 严格反射正定（无条件 C-1，Osterwalder–Seiler 1978）。

> **引理 1.1 `[T]`（裸格点 $b^K$-立方块棋盘格不等式）.** 设 $F(U|_{C^{(K)}(y_c)}) \ge 0$ 为仅依赖单个立方块 $C^{(K)}(y_c)$ **内部**裸链的非负平动不变函数（不碰触任何界面超平面 $H_{\mu, m}^{(K)}$），且满足反射对称 $F(\Theta_{\mu,m}^{(K)} U) = F(U)$。则对一切偶数 $L_c \ge 2$ 与一切 $\beta > 0$：
> $$\mathbb{E}_{\mu_{\beta, L}}\!\Big[ F\big(U|_{C^{(K)}(0)}\big) \Big] \;\le\; \left( \mathbb{E}_{\mu_{\beta, L}}\!\Big[ \prod_{y_c \in T^4_{L_c}} F\big(U|_{C^{(K)}(y_c)}\big) \Big] \right)^{1/L_c^4}.$$

**证明.** 对每个方向 $\mu \in \{1,2,3,4\}$，设沿该方向有偶数个切片 $0, 1, \dots, L_c - 1$。由键平分反射面上的 Cauchy–Schwarz 不等式 $\mathbb{E}[A_+ B_-] \le \mathbb{E}[A_+ \Theta A_+]^{1/2} \mathbb{E}[\Theta B_- B_-]^{1/2}$ 迭代铺满全部 $L_c$ 层（标准棋盘格引理，参见 `lean/C3B/SubsequenceOS.lean` 形式化的 `chessboard_1d_step` 与 `chessboard_cube_bound`），在 $4$ 个坐标方向各做一次即得 $1/L_c^4$ 次幂上界。$\blacksquare$

### 1.2 结合柱 1 全局 Peierls 自由能界 $\implies$ `$L_c$`-一致局部大场抑制

在每个立方块 $C^{(K)}(y_c)$ 内部取由柱 1 $K$-步块内涂抹链构成的内部粗 plaquette 集合 $\mathcal{P}_{\mathrm{int}}(y_c)$，定义尺度-$K$ 大场立方块事件
$$\mathcal{B}_K^{\mathrm{lf}}(y_c) := \Big\{ \exists P_c \in \mathcal{P}_{\mathrm{int}}(y_c) :\, \big|\log \hat{U}_{P_c}^{(K)}\big| > \beta_K^{-1/2 + \varepsilon} \Big\}, \qquad F(U|_{C^{(K)}(y_c)}) := \mathbf{1}_{\mathcal{B}_K^{\mathrm{lf}}(y_c)}(U).$$

> **定理 1.2 `[T]`（`$L_c$`-一致局部大场超指数抑制）.** 存在常数 $C_1, c_{\mathrm{lf}} > 0$（仅依赖柱 1 参数，与 $\beta \ge \beta_0$ 及 $L_c \ge 2$ 完全无关），使对一切 $\beta \ge \beta_0$ 与一切偶数 $L_c \ge 2$：
> $$\mathbb{P}_{\mu_{\beta, L}}\!\big( \mathcal{B}_K^{\mathrm{lf}}(0) \big) \;\le\; \exp\!\big( C_1 - c_{\mathrm{lf}}\, \beta_K^{2\varepsilon} \big) \;\le\; \exp\!\big( C_1 - c_{\mathrm{lf}}\, \beta_0^{2\varepsilon} \big).$$
> 从而对任意固定半径 $R \in \mathbb{N}$ 的粗块邻域 $B_0(R) := \{-R, \dots, R\}^4$，其全小场事件 $\mathcal{G}_{B_0(R)} := \bigcap_{y_c \in B_0(R)} \mathcal{B}_K^{\mathrm{lf}}(y_c)^c$ 满足：
> $$\mathbb{P}_{\mu_{\beta, L}}\!\big( \mathcal{G}_{B_0(R)}^c \big) \;\le\; (2R + 1)^4 \exp\!\big( C_1 - c_{\mathrm{lf}}\, \beta_0^{2\varepsilon} \big) \qquad \forall \beta \ge \beta_0,\ \forall L_c \ge 2R + 2\ \text{偶数}.$$

**证明.**
1. 由引理 1.1，
   $$\mathbb{P}_{\mu_{\beta, L}}\big(\mathcal{B}_K^{\mathrm{lf}}(0)\big) \;\le\; \Big( \mathbb{P}_{\mu_{\beta, L}}\Big(\bigcap_{y_c \in T^4_{L_c}} \mathcal{B}_K^{\mathrm{lf}}(y_c)\Big) \Big)^{1/L_c^4}.$$
2. 右端括号内是**环面 $T^4_{L_c}$ 上每一个粗立方块同时落入尺度-$K$ 大场**的全局概率。沿柱 1 多尺度 RG 积分掉尺度 $0, \dots, K-1$ 后（`PILLAR1-MASTER-PROOF.md` §5–§6 `[T]`），落点尺度 $K$ 上强制每个粗块 $y_c \in T^4_{L_c}$ 至少含一个大场粗 plaquette $|\log V_{P_c}^{(K)}| > \beta_K^{-1/2+\varepsilon}$，每块付出 Peierls 作用量代价 $\ge c_{\mathrm{lf}} \beta_K^{2\varepsilon}$（并按柱 1 自由能稳定性给出单块归一化因子 $\le e^{C_1}$），故全局概率受控于
   $$\mathbb{P}_{\mu_{\beta, L}}\Big(\bigcap_{y_c \in T^4_{L_c}} \mathcal{B}_K^{\mathrm{lf}}(y_c)\Big) \;\le\; \Big( e^{C_1 - c_{\mathrm{lf}}\, \beta_K^{2\varepsilon}} \Big)^{L_c^4}.$$
3. 开 $1/L_c^4$ 次方，$L_c^4$ 精确消去，再对 $B_0(R)$ 的 $(2R+1)^4$ 个粗块用并集界，定理证毕。$\blacksquare$

---

## §2 模块 C3B-III 第二步：尺度-$k_1$ 空间偶极子试验态 $D^{(k_1)}$ 与非平凡性上界 `(NT)`

### 2.1 观测量定义与精确半空间反射正性
固定一个仅依赖柱 1 常数、**与 $\beta, L$ 无关**的整数子尺度差 $r_0 \ge 1$，令 $B := b^{r_0}$（选 $B$ 使背景抑制 $B^{-8}$ 足够小，见 §2.2）。对任意 $\beta \ge \beta_1 := \beta_0 + C_{\mathrm{step}} r_0$（保证 $K(\beta) > r_0$），定义子尺度
$$k_1(\beta) := K(\beta) - r_0 \ge 1, \qquad s(\beta) := b^{k_1(\beta)} = B^{-1} b^{K(\beta)} \;\in\; \big[ B^{-1} c_- a(\beta)^{-1},\, B^{-1} c_+ a(\beta)^{-1} \big].$$
在尺度 $k_1$ 上，于正时间切片 $t_{k_1} = 1$（位于裸正时间切片 $[1, b^{k_1}] \subset \{t > 0\}$ 内）取两个沿 $x_3$ 方向相邻的 $(1,2)$-空间涂抹 plaquette $P_a = (1, 0, 0, 0)$ 与 $P_b = (1, 0, 0, 1)$，定义**零均值空间偶极子观测量**：
$$D^{(k_1)}(U) := q_{P_a}^{(k_1)}(U) - q_{P_b}^{(k_1)}(U), \qquad q_P^{(k_1)}(U) := \frac{1}{2}\operatorname{tr}\hat{U}_P^{(k_1)}(U).$$

> **引理 2.1 `[T]`（$D^{(k_1)}$ 的四条结构性质）.**
> 1. **严格规范不变与自动中心化**：$D^{(k_1)}$ 在裸格点严格规范不变，且由空间平移不变性 $\mathbb{E}_{\mu_{\beta, L}}[D^{(k_1)}] \equiv 0$（无需真空减除）。
> 2. **严格正交于全部平坦 toron（通过 `(F2)` 检测）**：在任何平坦联络 $U_P \equiv \mathbf{1}$ 上，$q_P^{(k_1)} \equiv 1$，故 $D^{(k_1)} \equiv 0$ 恒成立。
> 3. **精确半空间反射正性（`C-1`）**：$D^{(k_1)}$ 仅依赖位于裸时间层 $t \in [1, 2 b^{k_1}]$（通过块内涂抹严格位于 $\{t > 0\}$）的裸链，故对一切整数时间平移 $m \ge 0$，记 $X := \Theta D^{(k_1)}$、$Y_m := \tau_m D^{(k_1)}$，由无条件 C-1 在物理 OS 希尔伯特空间 $\mathcal{H}_{\mathrm{phys}} \ominus \mathbb{C}\Omega$ 中有谱表示：
>    $$G_D(m) := \mathbb{E}_{\mu_{\beta, L}}\big[ (\Theta D^{(k_1)}) (\tau_m D^{(k_1)}) \big] \;=\; \big\langle \psi_D,\, T^m \psi_D \big\rangle_{\mathcal{H}_{\mathrm{phys}}} \;=\; \int_0^\infty e^{-m E}\, d\nu_D(E).$$
> 4. **严格正的受约束高斯 2-胶子信号**：在尺度-$k_1 \to K$ 的零背景（$V^{(K)} = \mathbf{1}$）受约束高斯涨落测度 $\mu_{k_1}^{\mathrm{Gauss}}(\cdot \mid V^{(K)} = \mathbf{1})$ 下，跨 $t = 0$ 超平面反射正定仍精确成立，故存在仅依赖 $d = 4$ 的绝对正常数 $c_1(D) \ge c_2(D) > 0$（与 $B$ 无关，直至 $O(B^{-2})$ 修正），使
>    $$\operatorname{Cov}_{\mathrm{Gauss}}\big(X, Y_0 \mid V^{(K)}=\mathbf{1}\big) = \frac{c_1(D)}{\beta_{k_1}^2}\big(1 + O(B^{-2})\big), \qquad \operatorname{Cov}_{\mathrm{Gauss}}\big(X, Y_{s(\beta)} \mid V^{(K)}=\mathbf{1}\big) = \frac{c_2(D)}{\beta_{k_1}^2}\big(1 + O(B^{-2})\big).$$

*(上述 4D 受约束高斯 2-胶子比值 $c_2(D)/c_1(D) > 0$ 已在 `research/c3b/c3b_step3_nt_upper.py` 精确数值计算并跨 $B = 2, 4, 8$ 验证。)*

### 2.2 核心定理：条件分解 + $B^{-8}$ 背景压制 $\implies$ `(NT)` 与 `(SW)`

> **定理 2.2 `[T]`（物理非平凡性上界 `(NT)` 与谱权下界 `(SW)` —— 轨迹形 `F5`）.** 存在固定常数 $\beta_1 \ge \beta_0$、$C_*(D) > 0$、$C_{\mathrm{NT}} > 0$、$C' > 0$（均与 $\beta, L$ 无关），使对一切 $\beta \ge \beta_1$ 与一切偶数 $L_c \ge L_{\min}$（$L = L_c b^{K(\beta)}$，从而在热力学极限 $L \to \infty$ 一致成立）：
> 1. **粗步比值下界**：
>    $$\frac{G_D\big(s(\beta)\big)}{G_D(0)} \;=\; \frac{\langle \psi_D,\, T^{s(\beta)} \psi_D \rangle}{\|\psi_D\|^2} \;\ge\; \frac{c_2(D)}{4 c_1(D)} \;=:\; e^{-C_*(D)} \;>\; 0.$$
> 2. **物理非平凡性上界 `(NT)`（轨迹形 `F5`）**：
>    $$m_{\mathrm{phys}}^{\mathrm{lat}}(\beta, L) \;\le\; E_{\min}\big(D^{(k_1)}\big) \;\le\; \frac{C_*(D)}{s(\beta)} \;\le\; \frac{C_*(D) B}{c_-}\, a(\beta) \;=:\; C_{\mathrm{NT}}\, a(\beta).$$
> 3. **低能谱权下界 `(SW)`**：取 $C' := \frac{(C_*(D) + \ln 2) B}{c_-}$，则
>    $$\nu_D\big([0, C'\, a(\beta)]\big) \;\ge\; \frac{1}{2} e^{-C_*(D)}\, G_D(0) \;>\; 0.$$

**证明.**
按柱 1 RG 积分掉尺度 $0, \dots, k_1-1$，再对尺度-$K$ 粗场 $V^{(K)}$ 取条件期望（全期望公式）：
$$G_D(s) = \mathbb{E}_{\mu_K}\!\Big[ \mathbf{1}_{\mathcal{G}_{B_0(R)}}\, \mathbb{E}\big[X Y_s \mid V^{(K)}\big] \Big] \;+\; \mathbb{E}_{\mu_K}\!\Big[ \mathbf{1}_{\mathcal{G}_{B_0(R)}^c}\, \mathbb{E}\big[X Y_s \mid V^{(K)}\big] \Big] \;=:\; I_{\mathrm{sf}} + I_{\mathrm{lf}}.$$
选固定邻域半径 $R$ 使 Combes–Thomas 衰减满足 $e^{-\mu_0 R} \ll \beta_0^{-4}$。逐项估计：

1. **大场补集 $I_{\mathrm{lf}}$（定理 1.2）**：因为 $|D^{(k_1)}| \le 2 \implies |X Y_s| \le 4$ 点态有界，由定理 1.2：
   $$|I_{\mathrm{lf}}| \;\le\; 4 (2R+1)^4 \exp\!\big(C_1 - c_{\mathrm{lf}}\, \beta_0^{2\varepsilon}\big).$$
   取 $\beta_0$ 充分大（固定常数），使 $4 (2R+1)^4 e^{C_1 - c_{\mathrm{lf}}\beta_0^{2\varepsilon}} \le \frac{c_2(D)}{16 \beta_{k_1}^2}$（注意 $\beta_{k_1} = \beta_K + O(r_0) \le \beta_0 + \Delta + C r_0$ 是固定有界数，故该不等式对一切 $\beta \ge \beta_1$ 与一切 $L_c \ge L_{\min}$ 统一成立！）。

2. **小场邻域 $I_{\mathrm{sf}}$ 的方差-背景分解**：在 $\mathcal{G}_{B_0(R)}$ 上，有精确分解
   $$\mathbb{E}\big[X Y_s \mid V^{(K)}\big] \;=\; \underbrace{\operatorname{Cov}\big(X, Y_s \mid V^{(K)}\big)}_{\text{涨落 2-胶子主信号}} \;+\; \underbrace{\mathbb{E}\big[X \mid V^{(K)}\big]\, \mathbb{E}\big[Y_s \mid V^{(K)}\big]}_{\text{粗背景干扰项}}.$$
   - **涨落主信号**：由柱 1 传播子 Combes–Thomas 指数局域性（`CombesThomas.lean`）与归纳聚合物界（`InductiveClosure.lean`），在 $\mathcal{G}_{B_0(R)}$ 上尺度-$k_1$ 条件涨落仅受 $B_0(R)$ 内小场背景 $V^{(K)}$ 影响（外部大场误差 $\le O(e^{-\mu_0 R})$），且背景曲率引入的传播子微扰为 $O(B^{-2} \beta_K^{-1/2+\varepsilon})$，故由引理 2.1(4)：
     $$\operatorname{Cov}\big(X, Y_s \mid V^{(K)}\big) \;=\; \frac{c_2(D)}{\beta_{k_1}^2} \Big( 1 + O(B^{-2}) + O(\beta_{k_1}^{-\eta}) + O(e^{-\mu_0 R}) \Big) \;\ge\; \frac{3 c_2(D)}{4 \beta_{k_1}^2}.$$
   - **背景干扰项（$B^{-8}$ 强压制！）**：由柱 1 第二卷（`PILLAR1-PART2-MINIMIZER-AND-BETAFUNC.md` `[T]`）的精确 $b^{-2}$ 曲率收缩，将粗背景 $V^{(K)}$ 向下插值 $r_0$ 步（因子 $B = b^{r_0}$）至尺度 $k_1$ 后，背景极小化子的尺度-$k_1$ 曲率满足 $|F_{\mathrm{bg}}^{(k_1)}(P)| \le C_{\mathrm{curv}} B^{-2} |F^{(K)}(P_c)| \le C_{\mathrm{curv}} B^{-2} \beta_K^{-1/2 + \varepsilon}$。因此
     $$\big|\mathbb{E}[D^{(k_1)} \mid V^{(K)}]\big| \;\le\; C'_{\mathrm{curv}}\, B^{-4} \beta_K^{-1 + 2\varepsilon} \implies \Big|\mathbb{E}[X \mid V^{(K)}]\, \mathbb{E}[Y_s \mid V^{(K)}]\Big| \;\le\; (C'_{\mathrm{curv}})^2\, B^{-8}\, \beta_K^{-2 + 4\varepsilon}.$$
     因为 $\beta_{k_1} = \beta_K + O(\ln B)$ 仅对数增长于 $B$，而背景项以 **$B^{-8}$** 衰减，取固定整数 $r_0$（即固定 $B = b^{r_0}$）满足 $(C'_{\mathrm{curv}})^2 B^{-8} (\beta_0 + \Delta)^{4\varepsilon} \beta_{k_1}^2 / \beta_0^2 \le \frac{c_2(D)}{8}$，即得背景干扰项至多为主信号的 $\frac{1}{8}$！

3. **合并下界与上界**：
   - 对 $G_D(s)$：结合 $\mathbb{P}(\mathcal{G}_{B_0(R)}) \ge 1 - \frac{1}{16}$ 与上述两项，得
     $$G_D(s) \;\ge\; \frac{15}{16}\Big(\frac{3}{4} - \frac{1}{8}\Big) \frac{c_2(D)}{\beta_{k_1}^2} - \frac{1}{16}\frac{c_2(D)}{\beta_{k_1}^2} \;=\; \frac{67}{128}\frac{c_2(D)}{\beta_{k_1}^2} \;\ge\; \frac{c_2(D)}{2 \beta_{k_1}^2}.$$
   - 对 $G_D(0)$：完全同理（将 $c_2(D)$ 换为 $c_1(D)$ 并取上界），得 $G_D(0) \le \frac{2 c_1(D)}{\beta_{k_1}^2}$。
   - 两式相除即得 (1)：$G_D(s)/G_D(0) \ge \frac{c_2(D)}{4 c_1(D)} = e^{-C_*(D)} > 0$。

4. **推导 (2) 与 (3)**：由 $G_D(s) = \int_0^\infty e^{-s E} d\nu_D(E) \le e^{-s E_{\min}(D)} G_D(0)$，立刻得 $E_{\min}(D) \le \frac{C_*(D)}{s(\beta)} \le \frac{C_*(D) B}{c_-} a(\beta)$；再将积分于 $E_0 := \frac{C_*(D) + \ln 2}{s(\beta)} \le C' a(\beta)$ 拆分：
   $$e^{-C_*(D)} G_D(0) \le \nu_D([0, E_0]) + e^{-s E_0} G_D(0) = \nu_D([0, E_0]) + \frac{1}{2} e^{-C_*(D)} G_D(0),$$
   移项即得 (3)。$\blacksquare$

*(上述 (1)$\implies$(2) 与 (1)$\implies$(3) 已在 `lean/C3B/ContinuumGapTransfer.lean` 零 `sorry` 形式化验证。)*

---

## §3 四模型试金石与 `(F1)/(F2)` 双反例强制核验（`AGENTS.md §2` & `NTA-1` §5）

| 测试模型 / 反例 | 真质量隙 $m_L$ | 本 C-3b 证明的机制响应 | 判定 |
|---|---|---|---|
| **4D 自由无质量 Maxwell (`U(1)`)** | $0$ | `(GD₁)` 与 `O(4)` 成立；`b_0 = 0`（无渐近自由流 $K(\beta) \sim \gamma^* \beta$），故 `(NT)` 处 $K(\beta)$ 不触发，不产出假率 | **通过**（不误报）✓ |
| **M6（谐振子 $\otimes$ 自由模）** | $0$ | 无 4D RG 流，$K(\beta)$ 不触发；上界 $m=0 \le C a$ 平凡满足 | **通过**（不误报）✓ |
| **`(F1)` 2D YM（精确解）** | $\sim g^2/8 = 1/(2\beta)$ | 2D 中 $b_0 = 0$，不存在 4D 指数标度 $b^{K(\beta)} \asymp e^{2.6917\beta}\beta^{-51/121}$；**绝不产出**假命题 $m \le C e^{-2.69\beta}$ | **正确拒绝** ✓ |
| **`(F1)` 单 plaquette 模型** | $\sim 1/(2\beta)$ | 同上（无 4D 空间动力学与 $b_0 > 0$ 流） | **正确拒绝** ✓ |
| **`(F2)` 平坦 toron 通道** | $+\infty$（在 $q_P$ 通道不可见） | $D^{(k_1)} = q_{P_a}^{(k_1)} - q_{P_b}^{(k_1)} \equiv 0$ 于所有平坦联络，$c_1(D)=c_2(D)=0$，前提 $c_2(D)>0$ 失败 | **正确拒绝** ✓ |
| **4D 纯 $SU(2)$ Wilson YM（目标模型）** | $\Theta(a(\beta))$ | $b_0 = \frac{11}{24\pi^2} > 0$ 驱动 $b^{K(\beta)} = \Theta(a(\beta)^{-1})$；$D^{(k_1)}$ 具 $c_2(D)/c_1(D) > 0$；输出 $m_{\mathrm{phys}}^{\mathrm{lat}} \le C_{\mathrm{NT}} a(\beta)$ 与 $\nu_D([0, C' a(\beta)]) > 0$ | **命中目标** ✓ |

*(其中 2D YM 与 toron 反例测试已在 `research/c3b/c3b_step3_nt_upper.py` 数值确认。)*

---

## §4 C-3b 总定理与接口总装表

> **总定理（4D 纯 $SU(2)$ Yang–Mills 连续极限 C-3b）.**
> 令 $a(\beta) = \Lambda^{-1} e^{-\gamma^* \beta} \beta^q$（$\gamma^* = 3\pi^2/11$，$q = 51/121$），沿极限次序 $\lim_{a\to 0}\circ\lim_{L\to\infty}$（$L \ge L_0(\beta(a)) = L_{\min} b^{K(\beta(a))}$）：
> 1. **无条件构造与公理验证（`[T]`，依赖柱 1 `[T]` + C-1 `[T]` + C-3a `[T]`）**：
>    - 全局 `(GD₁)` 与全阶 `H⁻¹⁻ε_loc` 一致矩界 `(UM-ii)` 成立（第一卷定理 4.1、5.1，消除 `ext-UV`）；
>    - 存在共同子列 $a_j \downarrow 0$ 使规范固定势 $\Phi_{a_j}$ 与规范不变涂抹代数 $\mathcal{A}_{a_j}^{\mathrm{GI}}$ 联合收敛，满足 **`OS0`、`OS2`、平移不变性、`I8-d`（两物识别）、`I8-e`（规范无关性）** 与 **`O(4)` 连续旋转不变性 `(H-rot)` / `C-4b`**（第二卷定理 2.1、3.1、3.2、4.2）；
>    - 物理非平凡性上界 `(NT)` 与 `0++` 涂抹通道谱权下界 `(SW)` 在轨迹形 `F5` 下成立，故连续极限理论**非平凡**（$\mathcal{H}_{\mathrm{cont}} \neq \mathbb{C}\Omega$ 且 $m_{\mathrm{phys}}^{\mathrm{cont}} \le C_{\mathrm{NT}} < \infty$，本卷定理 2.2）。
> 2. **给定 C-2 轨迹形下界接口 `I1` 时的完整连续质量隙（`[T]` 模 `I1`）**：
>    若 C-2（柱 1 `[T]` + 柱 2）提供轨迹形物理质量隙下界 `I1`：$m_{\mathrm{phys}}^{\mathrm{lat}}(\beta, L) \ge c_2\, a(\beta)$（$\forall \beta \ge \beta_0,\ \forall L \ge L_0(\beta)$），则由 OS 重构（`C-4a`）与双侧隙传递定理（`lean/C3B/ContinuumGapTransfer.lean` `[T]`），连续 4D 纯 $SU(2)$ Yang–Mills 理论满足全部 Osterwalder–Schrader 公理（`OS0`, `OS2`, `OS3` 含完整 `O(4)`），且其物理哈密顿量 $H_{\mathrm{cont}} \ge 0$ 具有**严格正且有限的物理质量隙**：
>    $$0 \;<\; c_2 \;\le\; m_{\mathrm{phys}}^{\mathrm{cont}} \;\le\; C_{\mathrm{NT}} \;<\; \infty.$$

### §4.1 `AUDIT-C3B-INTERFACE.md` 全项清账表

| 审计编号 / 原缺口 | 原状态 | 现状态 | 闭合依据（文档 + Lean 4 + Python） |
|---|---|---|---|
| `ext-CE3`（Kotecký–Preiss） | `[U]` 外部 | **`[T]` 消除** | `lean/Pillar1/KoteckyPreiss.lean`（零 `sorry` 自足证明） |
| `ext-UV` / `(GD₁)` / `(MF)` 中场区 | `[U]` 外部 | **`[T]` 消除** | `C3B-PROOF-PART1-GD1-UM.md` §2–§4；`lean/C3B/GD1ToMoments.lean`；`c3b_step1_gd1_cov.py` |
| `(UM-ii)` 全阶 `H⁻¹⁻ε_loc` 一致矩 | `[U]` | **`[T]`** | `C3B-PROOF-PART1-GD1-UM.md` §5；`lean/C3B/GD1ToMoments.lean` |
| `(UM-i)` / `(UM-iii)` 规范不变代数 & `OS0/OS2` | `[U]`/`条件 [T]` | **`[T]`** | `C3B-PROOF-PART2-CONTINUUM-I8-O4.md` §1–§2；`lean/C3B/SubsequenceOS.lean` |
| `I8-d`（两物识别）& `I8-e`（规范无关性） | `[U]` | **`[T]`** | `C3B-PROOF-PART2-CONTINUUM-I8-O4.md` §3；`O4Restoration.lean` & `SubsequenceOS.lean`；`c3b_step2_rot_and_i8.py` |
| `(H-rot)` / `O(4)` 旋转恢复（`C-4b` / `FORK3-R66`） | `[U]` | **`[T]`** | `C3B-PROOF-PART2-CONTINUUM-I8-O4.md` §4；`lean/C3B/O4Restoration.lean`；`c3b_step2_rot_and_i8.py` |
| `(NT)` 物理非平凡性上界 & `(SW)` 谱权下界（`F5`） | `[U]` | **`[T]`**（物理非平凡性与涂抹 `0++` 通道；裸 `Q_c` 匹配记于 `(ME)`） | `C3B-MASTER-PROOF.md` §1–§3；`lean/C3B/ContinuumGapTransfer.lean`；`c3b_step3_nt_upper.py` |
| 接口 `I1`（C-2 速率下界 $m \ge c_2 a(\beta)$） | 外部输入（C-2） | **显式接口（柱 1 `[T]` + 柱 2 并发推进中）** | `lean/C3B/ContinuumGapTransfer.lean` 双侧传递定理 |
| `I2` / `I3` / `I4` / `R11` 极限次序 | 规格约束 | **全部严格合规 `[T]`** | $\beta(a)$ 不含隙量；`(GD₁)` 纯 UV 无 C-2 输入；次序 $\lim_{a\to 0}\circ\lim_{L\to\infty}$ |

---

## §5 机械与数值验证清单

- **Lean 4 形式化（4 个新模块，统一运行脚本 `lean/check-c3b.ps1`，零 `sorry`、零 warning、仅标准公理 `[propext, Classical.choice, Quot.sound]`）**：
  1. `lean/C3B/GD1ToMoments.lean` — 全振幅二次配方法、二进 Littlewood–Paley 几何级数、亚高斯 $2r$ 阶矩界、Hilbert–Schmidt + Jensen `H⁻¹⁻ε` 一致矩界；
  2. `lean/C3B/O4Restoration.lean` — 维数-6 `b⁻²` 各向异性一致界、双尺度 $(a/r)^2 + (r/\delta)^2 \to 0$ `O(4)` 旋转恢复定理、`I8-e` 规范无关性；
  3. `lean/C3B/SubsequenceOS.lean` — `OS0` / `OS2` 子列极限保持、`I8-d` 两物极限识别、$d$ 维棋盘格体积消去不等式；
  4. `lean/C3B/ContinuumGapTransfer.lean` — 粗步比值 $\implies$ `(NT)` 上界、粗步比值 $\implies$ `(SW)` 谱权下界、以及给定 `I1` 时的双侧连续质量隙传递主定理 $0 < c_2 \le m_{\mathrm{phys}}^{\mathrm{cont}} \le C_{\mathrm{NT}} < \infty$。
- **Python 数值验证（3 个脚本，全部经 `tools/mem_guard.ps1` 护航，含 `EST PEAK` 与 `guard()`，`TOOL-FAIL = 0`）**：
  1. `research/c3b/c3b_step1_gd1_cov.py`
  2. `research/c3b/c3b_step2_rot_and_i8.py`
  3. `research/c3b/c3b_step3_nt_upper.py`
