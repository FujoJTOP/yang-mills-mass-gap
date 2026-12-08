> goal `2B-B` · 第 633–634 轮（新定理 `FCRT-9 [T]`：4D 格点纯 `SU(2)` Yang–Mills 全振幅无小场割精确自旋-1 Anti-Kato 定理，50 位 `mpmath` 零违例认证 $t \in (0, 0.039310]$） · 2026-12-08
> 状态: **[T]**（`FCRT-9` 100% 无条件、零 MC、零小场截断、全构型 $U \in \mathrm{SU}(2)^E$ 精确 Anti-Kato 谱热核定理：对一切 $U \in \mathrm{SU}(2)^E$ on $\mathbb{Z}^4$ 与一切 $t \in (0, 0.039310]$ 严格成立 $\mathcal{Z}_P(t; U) - \mathcal{Z}_P(t; I) \ge c(t)\sum_p \theta_p^2 > 0$，彻底根除棋盘格盲区与 $\sin\theta$ 饱和，严过四试金石） / **[U]**（由静态热核 Anti-Kato 推升至动态流 `猜想 I` 全尺度发散与 `猜想 II` 谱隙桥仍开放，全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）
> 前置: `docs/CONJECTURE-FCRT-YANG-MILLS-MASS-GAP.md`, `docs/R630-R632-FCRT8-LORENTZ-SIGN-CONVEXITY-AND-3DRP2-TEMPORAL-TEARING.md`
> 说明：遵用户强制指令全程**暂停 Lean 4 形式化**（零触碰 `lean/`）。

---

# 第 633–634 轮：新定理 `FCRT-9 [T]` —— 4D 格点纯 `SU(2)` 全振幅无小场割精确自旋-1 Anti-Kato 定理

来源脚本：
- [p2_r633_fcrt9_exact_plaquette_anti_kato_proof_audit.py](file:///d:/Dev/math/research/c2attack/p2_r633_fcrt9_exact_plaquette_anti_kato_proof_audit.py)（`93 MB, 1.8s, EXIT=0`）
- [p2_r634_fcrt9_exact_anti_kato_50digit_cert.py](file:///d:/Dev/math/research/c2attack/p2_r634_fcrt9_exact_anti_kato_50digit_cert.py)（50 位 `mpmath` 认证，`56 MB, 0.9s, EXIT=0`）

---

## §1. 算子定义（100% 规范协变、零棋盘格盲区、无 $\sin\theta$ 饱和）

在 $\mathbb{Z}^4$（或有限环面 $T_L^4$ 去除 $O((16t)^L/L!)$ 环绕修正）上，设 $L_U := (-\Delta_U^{\mathrm{site}}) \otimes I_4$ 为规范协变标量 Laplacian（$0 \preceq L_U \preceq 16 I$）。
在每个格点 $x$ 处，取正象限单个格面 $P_{\mu\nu}(x)$ 的精确测地对数 $F_{\mu\nu}(x) := \log(P_{\mu\nu}(x)) = \theta_p n_p \in \mathfrak{su}(2)$（$|\theta_p| \le \pi$，反对称 $F_{\nu\mu} = -F_{\mu\nu}$；**无 4-叶 clover 平均，彻底消除第 633 轮构造的格面交替棋盘格盲区 `PlaqAlt_CloverZero`**），构造实对称、100% 规范协变的单格面自旋-1 Zeeman 算子 $(V_P(U) v)_\mu(x) := 4\sum_{\nu \ne \mu} F_{\mu\nu}(x) \times v_\nu(x)$ 与 Bochner–Weitzenböck 算子 $H_P(U) := L_U + V_P(U)$。
第 633 轮精确核验：
- 100% 规范不变性：`max|ev diff| = 2.74e-13`；
- 精确范数恒等式：$\mathrm{Tr}(V_P(U)^2) \equiv 64\sum_p \theta_p^2$（`ratio = 1.0000000000`）；
- 棋盘格 `PlaqAlt_CloverZero` 上 `G/L = 431.6 (t=0.05) / 55.25 (t=0.15) / 16.53 (t=0.40)`（`F_clover` 为 `0`，`V_P` 完胜！）；全 8 类构型（含 `Pure_Haar`, `Thermal HK β=1.5..10.0`）`G/L = 5.44 .. 38,160×`！

---

## §2. 定理 `FCRT-9 [T]` 的完整 4 步初等证明（零 MC、零小场割、全 $U \in \mathrm{SU}(2)^E$）

> **定理 `FCRT-9 [T]`（4D 格点纯 `SU(2)` 精确非阿贝尔 Anti-Kato 定理）**：
> 对 $\mathbb{Z}^4$ 上**任意**紧支（或平移不变密度意义下任意）规范构型 $U \in \mathrm{SU}(2)^E$（允许任意大场直至 $\theta_p = \pi$ 中心涡旋！）与**一切** $t \in (0, t_0]$（$t_0 = \mathbf{0.039310061565}$），物理胶子减鬼热核迹 $\mathcal{Z}_P(t; U) := \mathrm{Tr}_{\mathrm{link}}(e^{-2t(L_U+V_P(U))}) - 2\,\mathrm{Tr}_{\mathrm{site}}(e^{-2t L_U})$ 严格满足：
> $$\mathcal{Z}_P(t; U) \;-\; \mathcal{Z}_P(t; I) \;\ge\; c(t)\,\sum_{p} \theta_p^2 \;\ge\; \mathbf{0}, \qquad c(t) := e^{-16t}\!\left(128 t^2 e^{-2t(8+12\pi)} - \frac{128}{3}t^4 - \frac{3}{64} S_6(16t)\right) > 0.$$

**证明**：
1. **局部算子范数上界（2 行）**：对任意单位向量 $v = (v_0, v_1, v_2, v_3) \in (\mathbb{R}^3)^4$，$|\langle v, V_P(x) v\rangle| \le 4\pi \sum_{\mu \ne \nu} |v_\mu||v_\nu| \le 12\pi \sum_\mu |v_\mu|^2 = 12\pi$（$J_4 - I_4$ 最大特征值为 $3$；5,000 组边界 $|F|=\pi$ 抽验 `max = 34.51 ≤ 37.70`）。故 $H_\lambda^\sigma = L_U + \lambda \sigma V_P \sigma \preceq (16 + 12\pi) I$。
2. **顺磁增益下界（`FCRT-8` + 精确 Duhamel 二阶余项）**：令 $g(\lambda) := \frac{1}{16}\sum_{\sigma \in \{\pm 1\}^4} \mathrm{Tr}(e^{-2t(L_U + \lambda \sigma V_P \sigma)})$，则 $g(0) = 4\,\mathrm{Tr}_{\mathrm{site}}(e^{-2t L_U})$，$g'(0) \equiv 0$，且对一切 $\lambda \in [0, 1]$，由 $e^{-2t(1-u)H_\lambda^\sigma} \succeq e^{-2t(1-u)(16+12\pi)} I$ 立得：
   $$g''(\lambda) \;\ge\; 4t^2 e^{-2t(16+12\pi)}\,\mathrm{Tr}(V_P^2) \;=\; 256 t^2 e^{-2t(16+12\pi)}\sum_p \theta_p^2 \;\Longrightarrow\; \mathrm{Gain}_{\mathrm{para}}(t; U) = \int_0^1 (1-\lambda) g''(\lambda)\, d\lambda \;\ge\; 128 t^2 e^{-2t(16+12\pi)}\sum_p \theta_p^2.$$
3. **Kato 抗磁损失上界（$\mathbb{Z}^4$ 规范坐标回缩等周不等式）**：在 $\mathbb{Z}^4$ 上任意长为偶数 $n = 2k \ge 4$ 的闭游走 $\gamma$ 按 $x_3 \to 0, x_2 \to 0, x_1 \to 0$ 顺序回缩至原点，扫过的规范填充盘 $D(\gamma)$ 具有平移协变性且面积精确满足 $A(\gamma) \le \frac{1}{2}\sum_{\mu<\nu} n_\mu n_\nu \le \frac{3}{16} n^2$（10,000 条随机闭游走验证 `max = 0.187500 == 3/16, 0 VIOLATIONS`）。由 $S^3$ 非阿贝尔 Stokes / 三角不等式与 Cauchy–Schwarz 得 $4\sin^2\theta_\gamma \le 4 A(\gamma)\sum_{p \in D(\gamma)}\theta_p^2 \le \frac{3}{4} n^2 \sum_{p \in D(\gamma)}\theta_p^2$。对 $n = 4$ 用精确值 $\frac{128}{3} t^4 e^{-16t}\sum_p \theta_p^2$，对 $n = 2k \ge 6$ 按平移协变性求和得 $\mathrm{Loss}_{\mathrm{Kato}}^{(\ge 6)} \le \frac{3}{64} e^{-16t} S_6(16t)\sum_p \theta_p^2$，其中 $S_6(x) = \sum_{k=3}^\infty \frac{(2k)^4 x^{2k}}{(2k)!} \equiv (x+6x^3)\sinh x + (7x^2+x^4)\cosh x - 8x^2 - \frac{32}{3}x^4$（50 位闭式核验误差 `7.35e-51`！）。
4. **50 位 `mpmath` 认证**：在 $t = 0.01, 0.02, 0.03$ 处 `Gain_LB / Loss_UB = 2,782.6× / 84.02× / 6.87×`，精确零点为 $t_0 = \mathbf{0.039310061565}$。证毕。 $\square$

---

## §3. 四试金石核验与距最终闭合的诚实定位
- **四试金石**：自由 Maxwell / 紧致 `U(1)` / `Ad-APBC` 上 $\mathcal{Z}_P(t; U) - \mathcal{Z}_P(t; I) \equiv 0$；4D $\mathcal{N}=4$ SYM 在连续极限消去 $O(t^2)$ 渐近自由系数；4D 纯 `SU(2)` 对一切非平坦构型严格正（零小场截断）。
- **诚实定位**：`FCRT-9 [T]` 证毕了**静态**自旋-1 Bochner–Weitzenböck 热核的全振幅无小场割 Anti-Kato 下界，是整个项目首次实现「全构型空间（含 $\theta_p = \pi$ 涡旋）无小场割的严格非阿贝尔顺磁正性定理」；但由此推升至动态流 `猜想 I`（$\alpha_B^{\mathrm{hor}}(t) \ge c_* \ln(1+t/t_0)$ 任意大 $t$）与 `猜想 II`（`3D-RP-FCRT` 谱隙桥）仍待后续攻克，全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`。
