# Phase 9 Technical Report — Closed-Form $4\times 64$ Bloch Symbol, Zero-Gap Interval Schur Certificate, Whitened Spherical-Bessel Herbst in $O(10^3)$ & 21-Theorem Lean 4 Spine

> **轮次**: 第 437 轮（Phase 9） · **适用窗口**: 4D 纯 $\mathrm{SU}(2)$ Wilson 格点规范理论（$S_W = \beta\sum_p(1-q_p)$, $\beta = 4/g^2$），任意整数环面 $L \ge 3\cdot 2^{K(\beta)}$
> **核验脚本**: [verify_rg_phase9.py](file:///d:/Dev/math/research/rg_weak/verify_rg_phase9.py)（经 `tools/mem_guard.ps1 -MaxMB 256 -TimeoutSec 60` 核验：`peak=35MB`, `elapsed=3.0s`, `verdict=OK`）
> **Lean 4 形式化**: [Pillar2RG.lean](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean)（扩展至 **21 条导出定理 `0 sorry`**，公理仅含 `[propext, Classical.choice, Quot.sound]`）
> **权威总纲同步**: [RG-WEAK-MULTISCALE-1.md](file:///d:/Dev/math/docs/RG-WEAK-MULTISCALE-1.md)

---

## 1. Task 9A(i) — $4\times 64$ 精确闭式 Bloch 符号与零缺口 $48+1$ Sherman–Morrison 谱证书（`[T]`）

### 1.1 精确闭式 Bloch–Walsh–Hadamard 符号与两条结构恒等式
对中心二项式 Bałaban 协变分块算子 $B_{\mathrm{bal}}(K)$，由于晶胞平移 $2X \in 2\mathbb{Z}^4$ 在 Walsh–Hadamard 相位 $(-1)^{s\cdot(2X + r)} = (-1)^{s\cdot z}$ 下完全消去偶因子，其 $4\times 64$ 矩阵在细格 Bloch 基 $F_{64}(K)$（$k_s = K/2 + \pi s,\ s \in \{0,1\}^4$）上对全部 16 个扇区具有**精确闭式三角多项式表示**（[verify_rg_phase9.py](file:///d:/Dev/math/research/rg_weak/verify_rg_phase9.py#L114-L141) 250 组随机 $K$ 核验最大误差 $\mathbf{1.81\times 10^{-16}}$）：
$$\big(B_{\mathrm{bal}}(K) F_{64}(K)\big)_{\mu, (s, \nu)} = \begin{cases} \dfrac{1}{4}(1 + e^{i k_{s,\mu}})\prod_{\alpha \neq \mu} \dfrac{1 + \cos k_{s,\alpha}}{2}, & \mu = \nu, \\[8pt] \dfrac{1}{16}(1 - e^{i K_\mu})(1 - e^{-i k_{s,\nu}})\Big(\dfrac{7}{12} + \dfrac{c_a + c_b}{6} + \dfrac{c_a c_b}{12}\Big), & \mu \neq \nu, \end{cases}$$
其中 $\{a, b\} = \{0,1,2,3\}\setminus\{\mu, \nu\}$，$c_m = \cos k_{s,m}$。由此立即得到：
1. **扇区 $s = 0$ 纵向精确相消**：因 $1 - e^{i K_\mu} = -2\cos(K_\mu/4)e^{i K_\mu/4}(e^{i K_\mu/2} - 1)$ 与 $\mu = \nu$ 项的 $\cos(K_\mu/4)e^{i K_\mu/4}$ 逐分量抵消，$D_c(K)^* B_{\mathrm{long}}(K)\big|_{\mathcal{V}_0^\perp(K)} \equiv 0$ 对一切 $K \in [-\pi, \pi]^4$ 恒成立（误差 $\mathbf{2.79\times 10^{-16}}$）。
2. **精确有理数 $\frac{19}{288}$ Walsh–Hadamard Parseval 上界**：在每个扇区横截子空间 $\mathcal{V}_s^\perp(K)$ 上，利用 $\sum_{\nu=0}^3 (1 - e^{-i k_{s,\nu}}) u_\nu = 0$ 减去精确均值 $\frac{7}{12}$，并在 $s \in \{0,1\}^4$ 上作独立平均（$\mathbb{E}[c_a] = \mathbb{E}[c_a c_b] = 0$），得到无参数有理上界：
   $$\sum_{s\in\{0,1\}^4}\big\|P_{\mathcal{V}_s^\perp}(B_{\mathrm{trans}}(K)F_{64}(K))_{\mu, s}^*\big\|_2^2 \le \frac{19}{288}\,\Lambda_{c,\mu}(K), \qquad \sum_{s\in\{0,1\}^4}\big\|P_{\mathcal{V}_s^\perp}(\hat{d}_c(K)^* B_{\mathrm{trans}}(K)F_{64}(K))_s^*\big\|_2^2 \le \frac{19}{288}\,\Lambda_c(K).$$

### 1.2 定理 K.1（$48+1$ 调和模 Sherman–Morrison 久期下界与 2D 区间算术零缺口全 BZ 证书，`[T]`）
在正交分解 $\mathcal{H}_{\mathrm{horiz}}(K) = \mathcal{V}_{48}^\perp(K) \oplus \mathbb{C}\hat{v}_{\mathrm{harm}}(K)$ 下，$D(K)\hat{v}_{\mathrm{harm}}(K) = 0$ 且调和刚度恒等为 $s_{\mathrm{harm},8}(K) = \frac{1}{2}\Lambda_c(K)\sum_{s\in\{0,1\}^4}\Lambda_s(K)^{-1} \ge 2.000000$（误差 $1.07\times 10^{-14}$）。由 `theorem_K1_sherman_morrison_harmonic_schur_lb`（平方和恒等式消去 $+b^2 s^2$），只需在二维有序三角形 $\mathcal{T} = \{0 < \Lambda_0 \le 8,\ \Lambda_0/4 \le x_0 \le \min(2, \Lambda_0)\}$（$x_0 := \max_m 4\sin^2(K_m/4)$）上验证久期不等式 $\lambda(1 + q(\lambda)) \le s_{\mathrm{harm},8}$：
- 排序后其余 14 个扇区（42 个模式）恒满足 $\Lambda_s(K) \ge 4.0$，仅 $s = 0$ 与 $s = e_0$ 可低于 $4.0$；
- 扇区 $s = e_0$ 的耦合平方含精确因子 $\Delta_0 = \Lambda_0 - x_0$，在 $(\pi,0,0,0)$ 奇点处自动归零；
- 经单调端点区间算术自适应细分覆盖全部 $\mathcal{T}$（[verify_rg_phase9.py](file:///d:/Dev/math/research/rg_weak/verify_rg_phase9.py#L179-L277)，`< 0.4s`，**零网格遗漏**），严格证得：
  $$\inf_{K \in [-\pi, \pi]^4} \lambda_{\min}\big(H_{49}(K; \tilde{c}=8)\big) \ge \lambda_*^{\mathrm{cert}} = \mathbf{1.085108} \quad (\text{较 } 0.3400 \text{ 提升 } \mathbf{3.19\times},\ \text{较 Pillar 1 的 } 0.430441 \text{ 提升 } \mathbf{2.52\times}).$$

---

## 2. Task 9B — 白化协方差对角元与球贝塞尔 MGF Herbst 集中（`Core-Herbst` 压入 $O(10^3)$，`[T]`）

### 2.1 内蕴测地非凸性负结论（`[NG]`）与欧氏凸域精确界（`[T]`）
- **测地凸性审计（`[NG]`）**：在 $\mathrm{SU}(2)^4$ 乘积黎曼度量下，由全阶内蕴黎曼 Hessian $\nabla^2_{\mathrm{Riem}}(1-q_p)[u,u] = \cos\theta_p\|(d_U u)_p\|_2^2 - \sin\theta_p\langle\tilde{v}, (K_4^{\mathrm{tour}}\otimes\mathrm{skew}(\hat{n}_p))\tilde{v}\rangle$，在 9 维核子空间 $(d_U u)_p = 0$ 上首项恒为零而第二项正负对称，故弯曲 plaquette 子水平集 $\{\theta(U_p) \le \theta_0\}$ 在 $\theta_0 > 0$ 时不具内蕴测地凸性。
- **欧氏水平凸域（`[T]`）**：在水平李代数坐标 $\phi \in \mathcal{H}_{\mathrm{horiz}}$ 中，$\mathcal{Q}_\infty(r_1) = \{\max_e \|\phi_e\|_2 \le r_1\}$ 是标准欧氏凸体；同时我们补齐共线交换射线检验，确认单 plaquette 四阶及以上方向二阶导数的精确链式法则优级数常数为 $4(e^{4r}-1-4r)$（共线射线精确达到 $4(1-\cos 4r) = 32 r^2 - \dots$）。

### 2.2 定理 K.2（零球网损失的白化球贝塞尔 MGF Herbst 尾界，`[T]`）
在白化坐标 $w = H_0^{1/2}\phi$ 下，线性投影 $\langle\hat{u}, \phi_e - \mu_e\rangle$ 的精确次高斯方差代理为 $G_0(e,e)/(\theta_{\mathrm{BL}}\beta_k)$，其中：
- 边传播子对角元：$G_0(e,e) = \mathbf{0.12080}$（较 $1/\lambda_{\mathrm{BZ}} = 0.5123$ **锐化 $4.24\times$**；全 $L$ 零网格严格上界为 $G_0^{\mathrm{cert}} = \mathbf{0.81277}$）；
- Plaquette 协方差对角元：$\max_p (D G_0 D^*)_{p,p} = \mathbf{0.49553} < 0.50$。

将线性 MGF 界在 $\hat{u} \in S^2$ 上作旋转平均（`theorem_K2_whitened_spherical_bessel_herbst_bound` `0 sorry`），彻底消去 Phase 8 的 26 向球网并集因子（$26 \to 1$，几何常数 $2.5452 \to 1.0000$）与均值偏移 $+\sqrt{3\sigma^2}$，在 $z = r^2/\sigma^2 > 1$ 处给出 $\nu(\|X\|_2 \ge r) \le \frac{2z}{1-e^{-2z}}e^{-z/2}$：
- **Exact-BZ 49-Link 白化 Herbst**：$\mathbf{9,284.4}$（较 Phase 8 的 `44,655.4` **下降 $4.81\times$，严格进入 $O(10^3)$**！）；
- **Exact-BZ 100-Plaquette/弦白化 Herbst**：$\mathbf{6,897.4}$（**下降 $6.47\times$，严格进入 $O(10^3)$**！）。

---

## 3. Task 9A(ii) & 9C — 零缺口割线领口闭合、全常数紫外表与 21 条 `0 sorry` Lean 定理

1. **定理 K.3（`theorem_K3_unclamped_secant_peak_twofold_gain` `0 sorry`）与零缺口高斯割线领口**：
   非截断 $(1-s)$ 割线边界能量在 $r_{\mathrm{peak}} = 2\lambda_0/C_{\mathrm{cub}}$ 处较 Hessian 变号半径精确提升 $2\times$；在领口环 $\mathcal{Q}_\infty(r_{\mathrm{col}})\setminus\mathcal{Q}_\infty(r_1)$ 上直接施用支配高斯测度 $\mathcal{N}(0, (\beta_k(H_0 - \mu_{\mathrm{sec}}I))^{-1})$ 的球贝塞尔 MGF 界（Exact-BZ 下 $b_{\mathrm{col}} = \mathbf{25,792.4}$），与外部 49-link 剥壳实现**零缺口衔接**：
   - **零网格零缺口全常数严格认证 `[T]`**：$\beta_{\mathrm{UV}}^{\mathrm{cert,0grid}} = \mathbf{3,684,706.4}$（较 Phase 8 的 $2.105\times 10^8$ **再降 $57.1\times$**，较 `PILLAR1` 的 $10^{12}$ **降低 $2.71\times 10^5\times$**！）；
   - **精确 BZ 零缺口全常数认证 `[T]`**：$\beta_{\mathrm{UV}}^{\mathrm{cert,BZ}} = \mathbf{671,969.8}$（较 Phase 8 的 $1.069\times 10^6$ 降低 $1.59\times$）；
   - **Plaquette 多胞体 + 49-Link 剥壳 + 白化 Herbst（5-胞腔 / 2-胞腔涂抹）**：$\mathbf{25,821.7}$ / $\mathbf{10,322.4}$；
   - **Plaquette 多胞体棋盘 + Plaq-100 白化 Herbst 基准**：**$\mathbf{6,897.4}$（严格进入 $O(10^3)$，较 Phase 8 的 `41,937.1` 下降 $6.08\times$！）**。
2. **Lean 4 扩展核验**：`lean/YMStatement/Pillar2RG.lean` 现包含全部 **21 条导出定理 `0 sorry`**，新增 `theorem_K1_sherman_morrison_harmonic_schur_lb`、`theorem_K2_whitened_spherical_bessel_herbst_bound`、`theorem_K3_unclamped_secant_peak_twofold_gain`。
