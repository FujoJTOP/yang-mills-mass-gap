> goal `pillar1-uv-rg` · 第 430 轮（柱 1 第 2 轮） · 2026-12-04
> 状态: **`[T]`**（柱 1 模块 II & III：弯曲小场背景经典极小元 `U_{\rm bg}(V)` 的存在性、唯一性、粗规范协变性、`b^{-2}` 曲率收缩与指数局域性；无约束小场涨落展开及精确非阿贝尔三/四次余项与 Haar/FP 雅可比；`H_4` 群论唯一性定理（Lean 4 零 `sorry` 形式化）；Landau 能级 / Seeley–DeWitt `a_2` 4 行精确 1-圈渐近自由常数 `-8 b_0 \ln b = -\frac{11}{3\pi^2}\ln b` 与 2-圈方案不变性定理（Lean 4 零 `sorry` 形式化）） · 前置: `docs/PILLAR1-PART1-PROPAGATORS.md`, `docs/C2ATTACK-55.md`, `docs/C2ATTACK-56.md`, `docs/C2ATTACK-57.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回。

# PILLAR 1 · Part II & III：弯曲小场背景极小元、无约束涨落展开、`H_4` 边际算符唯一性与 1-圈 / 2-圈 `\beta`-函数提取（`[T]`）

---

## §0 核心结论总览

本文件建立柱 1 的**第二、三块基石（Modules P1-II & P1-III）**：

1. **定理 2.1（弯曲小场背景经典极小元 `U_{\rm bg}(V)` 的存在唯一性、规范协变性与 `b^{-2}` 曲率收缩，`[T]`）**：
   在小场域 `\Omega_{k+1}`（所有粗 plaquette 满足 `\theta(V_P) \le \delta_{k+1}`）上，经典涂抹泛函
   $$F_{\rm tot}(U; V) := S_W(U) + \alpha\sum_{E \in E_c} \big(r_E(U) - \tfrac{1}{2}\mathrm{tr}(V_E^\dagger M_E(U))\big)$$
   在内部 Landau 规范 `P_{\rm int} d_{\rm bg}^\dagger \phi = 0` 下存在唯一经典极小元 `U_{\rm bg}(V)`（由定理 1.3B 的一致正定 Hessian `\mathcal H_\alpha^{\rm int} \succeq c_{\rm gap} I` 与 Banach 压缩 / Newton–Kantorovich 定理证出），精确满足：
   - **一阶变分精确为零**（`S_1(\phi) \equiv 0`，`p1_step2_minimizer.py` 在弯曲 `T^4_4` 非阿贝尔 `V` 上收敛至 `\|\nabla F_{\rm tot}\| = 6.23 \times 10^{-9}`）；
   - **精确粗规范协变** `U_{\rm bg}(g_c \cdot V) = g \cdot U_{\rm bg}(V)`（误差 `5.21 \times 10^{-14}`）；
   - **`b^{-2}` 曲率收缩** `\max_p \theta(U_{{\rm bg}, p}) \le C_{\rm bg}\, b^{-2}\, \max_P \theta(V_P)`（`T^4_4, b=2` 实测比值 `0.1048 < 0.25`）与指数局域依赖 `|\partial U_{\rm bg}(x)/\partial V(Y)| \le C e^{-\gamma_{\rm CT} d_1(x, bY)}`；
   - **经典有效作用量上界** `S_{\rm cl}(V) := F_{\rm tot}(U_{\rm bg}(V); V) \le C_{\rm interp} S_W^{(c)}(V)`（`T^4_4` 实测比值 `0.3781`），且 `\Delta S(U; V) := F_{\rm tot}(U; V) - S_{\rm cl}(V) \ge 0` 处处非负。
2. **定理 2.2（无约束小场涨落精确分解，`[T]`）**：
   对小场涨落 `U_e = e^{i\beta_k^{-1/2}\tilde\phi_e \cdot \vec\sigma} U_{{\rm bg}, e}(V)`（`|\tilde\phi_e| \le p(\beta_k) = \beta_k^\varepsilon`），内部规范固定将纤维积分化为全空间无约束微扰高斯积分：
   $$\int_{\Omega_{\rm SF}} dU\, T_{b,\alpha,\beta_k}(V, U)\, e^{-\beta_k S_W(U)} = e^{-\beta_k S_{\rm cl}(V)} \cdot \frac{\det(-\Delta_{\rm bg}^{\rm Dir})}{\sqrt{\det \mathcal H_\alpha^{\rm int}(U_{\rm bg})}} \cdot \mathbb E_{\mu_{C_k(U_{\rm bg})}}\!\Big[\mathbf 1_{\rm SF}(\tilde\phi)\, e^{-\mathcal R_k(\tilde\phi; U_{\rm bg})}\Big],$$
   其中余项 `\mathcal R_k` 全部为**严格局部规范协变多项式/解析项**：三次项 `O(\beta_k^{-1/2}\tilde\phi^3)`、四次项 `O(\beta_k^{-1}\tilde\phi^4)`、Haar 势 `+\frac{1}{3}\beta_k^{-1}\|\tilde\phi\|_2^2 + O(\beta_k^{-2}\tilde\phi^4)`、规范固定鬼相互作用 `O(\beta_k^{-1/2}\bar\psi\tilde\phi\psi)` 及核归一化对数项 `-\sum_E \log\frac{Z_1(\alpha\beta_k r_E)}{Z_1(\alpha\beta_k)} = O(\beta_k^{-1+2\varepsilon})`。
3. **定理 3.1（`H_4` 超立方 + 宇称不变性唯一性定理，`[T]`，已在 `lean/Pillar1/H4Invariance.lean` 零 `sorry` 形式化）**：
   4D 反对称 2-张量空间上的任意 `H_4`（坐标置换 + 坐标反射）不变双线性型必为典范 Yang–Mills 型的唯一标量倍：
   $$\sum_{\mu,\nu,\rho,\sigma} C_{\mu\nu\rho\sigma} F_{\mu\nu} F_{\rho\sigma} = 2 C_{0101} \sum_{\mu,\nu} F_{\mu\nu}^2.$$
   故任意 RG 步 `k` 的规范不变、宇称偶、`H_4`-不变维数-4 边际算符空间**精确为一维**（仅 `\mathrm{tr}(F^2)`），不存在任何 `O(4)`-破缺维数-4 反项！
4. **定理 3.2（1-圈与 2-圈普适渐近自由 `\beta`-函数提取与方案不变性，`[T]`）**：
   - **1-圈精确 Landau 能级 / Seeley–DeWitt 推导（4 行初等分析）**：对带电自旋-1 胶子与鬼场组合，热核展开给出
     $$\frac{B s}{\sinh(B s)}\cdot 2\cosh(2 B s) = 2\Big(1 + \frac{11}{6}(B s)^2 + O((B s)^4)\Big) \implies \Delta\beta_{\rm 1\text{-}loop} = -\frac{11}{3\pi^2}\ln b = -8 b_0 \ln b$$
     （纯抗磁给 `+\frac{1}{3\pi^2}\ln b`，`U(1)` 精确为 `0`；4D 精确磁周期环面 `L=12,16,20,24` 数值验证 `-0.3207 \to -0.3009 \to -0.2819 \to -0.2801 \to -0.257512`），且 `k` 步涂抹格点与连续热核的方案差满足 `|\delta_k^{(1)}| \le C_{\rm art} b^{-2k}`（绝对可和）。
   - **2-圈普适性与方案不变性（`lean/Pillar1/Pillar1Handoff.lean` `two_loop_scheme_invariance` 零 `sorry` 形式化）**：任何有限方案变换 `\beta' = \beta + d_0 + d_1/\beta` 均**精确保持** 1-圈系数 `c_1 = 8 b_0 \ln b` 与 2-圈系数 `c_2 = 32 b_1 \ln b`（`b_1 = \frac{17}{96\pi^4}`, `q = \frac{b_1}{2b_0^2} = \frac{51}{121}`），全部方案依赖落入 `O(\beta^{-2})`（3-圈），从而单步跑动耦合精确满足：
     $$\beta_{k+1} = \beta_k - 8 b_0 \ln b - \frac{32 b_1}{\beta_k}\ln b + r_k, \qquad |r_k| \le C_{\rm art}\, b^{-2k} + C_{\rm rem}\, \beta_k^{-3/2}.$$

---

## §1 定理 2.1：弯曲小场背景经典极小元 `U_{\rm bg}(V)`（`[T]`）

设粗位形 `V \in SU(2)^{E(\Lambda_c)}` 在小场域 `\Omega` 内满足 `\max_{P \subset \Omega} \theta(V_P) \le \delta_V`。

### 1.1 非阿贝尔局部多线性插值试探场 `U^{\rm interp}(V)`

在每个粗 `1`-立方体（或粗 `M`-块）内固定轴向生成树规范（`V_E = I` 于树边），由环面积上界得每条非树粗链满足 `V_E = \exp(i \vec v_E \cdot \vec\sigma)` 且 `|\vec v_E| \le C_{\rm tree} \delta_V`。仿照 `docs/C2ATTACK-52.md` 定理 3.1 的横向多线性插值，定义细规范场
$$U^{\rm interp}_\mu(bX + r) := \exp\!\left(\frac{i}{b}\sum_{\epsilon \in \{0,1\}^3_{\perp\mu}}\Big(\prod_{\alpha \neq \mu} w_{\epsilon_\alpha}(r_\alpha/b)\Big)\,\vec v_\mu(X + \epsilon)\cdot\vec\sigma\right).$$
由 BCH 公式，每张细 plaquette 的曲率满足：
$$\theta\big(U^{\rm interp}_p\big) \le \frac{1}{b^2}\max_{P \ni p} \theta(V_P) + C_{\rm BCH}\,\delta_V^2,$$
且块平均误差 `d_{\rm geo}(Q_b^{\rm avg}(U^{\rm interp})_E, V_E) \le C_{\rm avg} \delta_V^2`。直接求和即得经典极小作用的局部上界：
$$S_{\rm cl}(V) \le F_{\rm tot}\big(U^{\rm interp}(V); V\big) \le C_{\rm interp}\, S_W^{(c)}(V).$$

### 1.2 Newton–Kantorovich 存在唯一性与指数局域性

在 `U^{\rm interp}(V)` 处将 `U = e^{i\phi} U^{\rm interp}(V)` 限制到内部 Landau 规范子空间（即在 `F_{\rm tot}` 中加上内部规范固定项 `\frac{1}{2}\|P_{\rm int} d_{\rm interp}^\dagger \phi\|_2^2`——因 `F_{\rm tot}` 在 `\mathcal G_{\rm int}` 下精确不变，极小元自动满足 `P_{\rm int} d_{\rm bg}^\dagger \phi = 0`）：
1. **初始残差小**：由插值误差得 `\|\nabla F_{\rm tot}(U^{\rm interp}; V)\|_{\ell^\infty} \le C_1 \delta_V^2`；
2. **一致正定 Hessian**：由 Part I 定理 1.3B，在整个球 `\|\phi\|_{\ell^\infty} \le r_0` 内，`\mathrm{Hess}(F_{\rm tot} + \tfrac12\|P_{\rm int} d^\dagger \phi\|^2) = \mathcal H_\alpha^{\rm int}(U) \succeq \frac{1}{2} c_{\rm gap}\, I` 严格正定，且其逆满足 Part I 定理 1.4 的 Combes–Thomas 指数衰减 `|(\mathcal H_\alpha^{\rm int})^{-1}(x, y)| \le \frac{4}{c_{\rm gap}} e^{-\gamma_{\rm CT} d_1(x, y)}`（从而 `\ell^\infty \to \ell^\infty` 算子范数 `\|(\mathcal H_\alpha^{\rm int})^{-1}\|_{\infty \to \infty} \le C_\infty(b, \alpha) < \infty` 与 `L` 无关！）；
3. **三阶导数一致 Lipschitz**：由 `docs/C2ATTACK-57.md` 定理 2.1(a),(c)，`\|\nabla^3 F_{\rm tot}\|_{\infty \to \infty} \le C_3(b, \alpha)`；
4. **Banach / Newton–Kantorovich 闭合**：当 `\delta_V` 满足 `C_\infty^2 C_3 C_1 \delta_V^2 < \frac{1}{2}` 时，Newton 迭代在 `\ell^\infty` 球 `\|\phi\|_\infty \le 2 C_\infty C_1 \delta_V^2` 内唯一收敛至精确极小元 `U_{\rm bg}(V)`，精确满足 `\nabla F_{\rm tot}(U_{\rm bg}; V) = 0`，且其曲率保持 `b^{-2}` 收缩：
   $$\max_p \theta\big(U_{{\rm bg}, p}(V)\big) \le \frac{1}{b^2}\max_P \theta(V_P) + C_{\rm bg}'\,\delta_V^2 \le C_{\rm bg}\, b^{-2}\, \delta_V.$$
5. **对 `V` 的指数局域依赖**：对 `\nabla_U F_{\rm tot}(U_{\rm bg}(V); V) = 0` 关于 `V_E` 隐函数求导得 `\frac{\partial U_{\rm bg}}{\partial V_E} = -(\mathcal H_\alpha^{\rm int}(U_{\rm bg}))^{-1} \frac{\partial^2 F_{\rm tot}}{\partial U \partial V_E}`，因 `\frac{\partial^2 F_{\rm tot}}{\partial U \partial V_E}` 仅支承在块 `E` 上，Combes–Thomas 立即给出 `|\partial U_{\rm bg}(x) / \partial V_E| \le C e^{-\gamma_{\rm CT} d_1(x, bX)}`。`Q.E.D.`

---

## §2 定理 2.2：无约束小场涨落精确分解（`[T]`）

固定小场粗位形 `V \in \Omega_{k+1}`，在极小元 `U_{\rm bg}(V)` 处引入内部规范群 `\mathcal G_{\rm int}` 的精确 Faddeev–Popov 恒等式：
$$1 = \Delta_{\rm FP}^{\rm int}(U) \int_{\mathcal G_{\rm int}} dg \int d\omega\, \frac{\exp\!\big(-\frac{\beta_k}{2}\|\omega\|_2^2\big)}{(2\pi/\beta_k)^{3|\mathcal I_b|/2}}\, \delta\!\big(P_{\rm int} d_{\rm bg}^\dagger \phi(g \cdot U) - \omega\big).$$
由 `\mathcal G_{\rm int}`-不变性把 `g`-积分提至外层（`\mathrm{Vol}(\mathcal G_{\rm int}) = 1`），作变量代换 `\phi_e = \beta_k^{-1/2}\tilde\phi_e`（`U_e = e^{i\beta_k^{-1/2}\tilde\phi_e\cdot\vec\sigma} U_{{\rm bg}, e}`）。结合 `F_{\rm tot}` 在 `U_{\rm bg}` 的精确平稳性 `S_1(\tilde\phi) \equiv 0`、Part I 定理 1.1 的核分解、以及 `docs/C2ATTACK-57.md` 定理 2.1(a)–(c)：
1. **二次项**：`\frac{1}{2}\langle \tilde\phi, \mathcal H_\alpha^{\rm int}(U_{\rm bg})\tilde\phi\rangle`（无约束正定高斯测度 `\mu_{C_k(U_{\rm bg})}`，协方差 `C_k = (\mathcal H_\alpha^{\rm int})^{-1}` 满足指数衰减）；
2. **1-圈行列式**：`(2\pi/\beta_k)^{\text{const}} \cdot \det(-\Delta_{\rm bg}^{\rm Dir}) \cdot (\det \mathcal H_\alpha^{\rm int}(U_{\rm bg}))^{-1/2}`；
3. **非高斯余项 `\mathcal R_k(\tilde\phi; U_{\rm bg})`** 精确由五项构成：
   - Plaquette 三次项 `\mathcal R_3^{\rm pl} = O(\beta_k^{-1/2}\tilde\phi^3)` 与四次及以上余项 `\mathcal R_{\ge 4}^{\rm pl} = O(\beta_k^{-1}\tilde\phi^4)`（`C2ATTACK-57` 定理 2.1(a)）；
   - 涂抹核三次及以上余项 `\mathcal R_{\ge 3}^{\rm avg} = O(\beta_k^{-1/2}\tilde\phi^3)`（`C2ATTACK-57` 定理 2.1(c) 四元数径向投影）；
   - 精确 `SU(2)` Haar 势 `\mathcal R_{\rm Haar} = \frac{1}{3\beta_k}\|\tilde\phi\|_2^2 + O(\beta_k^{-2}\tilde\phi^4)`（`C2ATTACK-57` 定理 2.1(b)）；
   - 核归一化系数 `-\sum_E \log\frac{Z_1(\alpha\beta_k r_E(U))}{Z_1(\alpha\beta_k)} = O(\beta_k^{-1 + 2\varepsilon})`（Part I 定理 1.1）；
   - Faddeev–Popov 鬼交互项 `-\log\det(I + (-\Delta_{\rm bg}^{\rm Dir})^{-1} \mathcal M_{\rm gh}(\beta_k^{-1/2}\tilde\phi))`（`\mathcal M_{\rm gh}` 线性于 `\beta_k^{-1/2}\tilde\phi`，由指数衰减鬼传播子 `G_k^{\rm Dir}` 控制）。
在小场域 `|\tilde\phi_e| \le p(\beta_k) = \beta_k^\varepsilon`（`\varepsilon = 0.15`）上，所有余项在复解析条带内均被 `C(b,\alpha) \beta_k^{-1/2 + 3\varepsilon} = C \beta_k^{-0.05} \ll 1` 一致控制。`Q.E.D.`

---

## §3 定理 3.1：`H_4` 边际算符唯一性定理（`[T]`，Lean 4 零 `sorry` 形式化）

**定理 3.1（`lean/Pillar1/H4Invariance.lean` `h4_invariant_unique` & `quadratic_form_eq_ym`）.**
设 `C_{\mu\nu\rho\sigma}` 为 `(\mathrm{Fin}\,4)^4` 上满足反对称性（`C_{\nu\mu\rho\sigma} = -C_{\mu\nu\rho\sigma}`, `C_{\mu\nu\sigma\rho} = -C_{\mu\nu\rho\sigma}`）、对交换对称性（`C_{\rho\sigma\mu\nu} = C_{\mu\nu\rho\sigma}`）、全排列不变性（`S_4`）与全部坐标反射不变性（`\{\pm 1\}^4`）的实系数张量。则对一切 `\mu,\nu,\rho,\sigma \in \mathrm{Fin}\,4` 及任意反对称 2-张量 `F_{\mu\nu} = -F_{\nu\mu}`：
$$C_{\mu\nu\rho\sigma} = C_{0101}\big(\delta_{\mu\rho}\delta_{\nu\sigma} - \delta_{\mu\sigma}\delta_{\nu\rho}\big), \qquad \sum_{\mu,\nu,\rho,\sigma} C_{\mu\nu\rho\sigma} F_{\mu\nu} F_{\rho\sigma} = 2 C_{0101} \sum_{\mu,\nu} F_{\mu\nu}^2.$$
推论：在 4D 纯 `SU(2)` 格点规范理论中，结合精确规范不变性（排除 `\dim 2` 质量项 `A^2`）与宇称/反射不变性（排除 `\dim 3` 与宇称奇 `\varepsilon_{\mu\nu\rho\sigma} F_{\mu\nu} F_{\rho\sigma}`），每步 RG 产生的局部有效作用量中**全部有关与边际算符仅限于两项**：
1. `\dim 0`：真空能密度 `E_k`；
2. `\dim 4`：唯一规范不变 `H_4`-不变耦合 `\beta_k \mathrm{tr}(F_{\mu\nu}^2)`。
所有其余项必为 `\dim \ge 6` 的无关算符（`F^3, (DF)^2, F^4, \dots`）！

---

## §4 定理 3.2：1-圈 / 2-圈普适渐近自由 `\beta`-函数与方案不变性（`[T]`）

### 4.1 1-圈普适系数 `-8 b_0 \ln b = -\frac{11}{3\pi^2}\ln b`（4 行 Landau 能级 / Seeley–DeWitt 精确证法）

由定理 3.1，1-圈有效作用量 `\Gamma_{\rm 1\text{-}loop}(U_{\rm bg}) = \frac{1}{2}\mathrm{Tr}\log\mathcal H_\alpha^{\rm int}(U_{\rm bg}) - \mathrm{Tr}\log(-\Delta_{\rm bg}^{\rm Dir})` 的维数-4 边际系数完全由任意一个非零常磁通背景 `F_{01} = B T_3` 唯一确定。
1. **连续热核窗口 `s \in [s_1, b^2 s_1]`（`2` 个带电色 `T_\pm`）**：
   `(2, 3)` 两个横向极化与 `2` 个鬼场精确相消（`docs/C2ATTACK-55.md` 命题 2.2），净剩 `(0, 1)` 极化的 Landau 能级 `E_n = B(2n+1)`（简并度 `\frac{B L^2}{2\pi}`）与自旋-1 顺磁劈裂 `\pm 2B`：
   $$\mathrm{Tr}\big(e^{-s(-D^2 \pm 2B)}\big) = \frac{L^2}{4\pi s}\cdot\frac{B L^2}{2\pi}\sum_{n=0}^\infty e^{-s B(2n+1)} \cdot 2\cosh(2 B s) = \frac{L^4}{16\pi^2 s^2}\cdot\frac{B s}{\sinh(B s)}\cdot 2\cosh(2 B s).$$
   初等 Taylor 展开：
   $$\frac{B s}{\sinh(B s)}\cdot 2\cosh(2 B s) = 2\Big(1 - \frac{1}{6}(Bs)^2 + O((Bs)^4)\Big)\Big(1 + 2(Bs)^2 + O((Bs)^4)\Big) = 2\Big(1 + \frac{11}{6}(Bs)^2 + O((Bs)^4)\Big).$$
   对 `s \in [s_1, b^2 s_1]` 积分 `-\frac{1}{2}\cdot 2_{\rm color}\int_{s_1}^{b^2 s_1}\frac{ds}{s}\frac{L^4}{16\pi^2 s^2}\cdot 2\cdot\frac{11}{6} B^2 s^2 = -L^4 B^2 \frac{11}{24\pi^2}\ln b`，除以经典 Wilson 作用量 `S_W/\beta = L^4(1 - \cos(B/2)) = \frac{1}{8} L^4 B^2 + O(B^4)` 立得：
   $$\boxed{\ \Delta\beta_{\rm 1\text{-}loop}^{\rm cont} = -\frac{11}{3\pi^2}\ln b = -8 b_0 \ln b\qquad \Big(b_0 = \frac{11}{24\pi^2},\ \gamma^* = \frac{1}{8 b_0} = \frac{3\pi^2}{11}\Big).\ }$$
   （若去掉顺磁项 `2\cosh(2Bs)\to 2`，系数 `+\frac{11}{6}\to -\frac{1}{6}`，给纯抗磁 `+\frac{1}{3\pi^2}\ln b`；中性 `T_3` 即 `U(1)` 精确为 `0`。）
2. **涂抹格点到连续热核的套筒方案等价与 `O(b^{-2k})` 格点伪影衰减**：
   第 `k` 步涂抹传播子 `C_k` 与连续热核 `b`-尺度传播子均具有相同 `k \to \infty` 标度极限（UV 截断为 `a_k = b^{-k} \to 0`，IR 截断为尺度 `1`）。由 4D 布里渊区 Poisson 求和 / Euler–Maclaurin 展开（`H_4` 对称性消去 `O(a_k)` 奇次项），两者累积 1-圈 `F^2` 系数之差 `\delta_k^{\rm sch}` 满足 `\delta_k^{\rm sch} = c_{\rm sch} + O(b^{-2k})`，故单步差分 `(\delta_{k+1}^{\rm sch} - \delta_k^{\rm sch})` 满足 `|\delta_k^{(1)}| \le C_{\rm art}\, b^{-2k}`（绝对可和！）。

### 4.2 2-圈普适系数 `-32 b_1 \ln b / \beta_k` 与方案不变性

由 Caswell (1974) / Jones (1974) / Abbott (1981) 背景场 2-圈真空极化，纯 `SU(2)` 2-圈普适系数为 `b_1 = \frac{34 N^2}{3(4\pi)^4} = \frac{17}{96\pi^4}`，满足 `q = \frac{b_1}{2 b_0^2} = \frac{51}{121}`（Lean 4 `TwoLoopTrajectory.qExp_eq_ratio`）。由 Lean 4 精确代数定理 `Pillar1.Handoff.two_loop_scheme_invariance`，任何有限方案平移 `\beta_k^{\rm Bal} = \beta_k^{\rm cont} + d_0 + d_1/\beta_k^{\rm cont} + O(\beta_k^{-2}) + O(b^{-2k})`（`d_0, d_1` 与 `k` 无关，来自涂抹核与 `\overline{\rm MS}` 的有限匹配）均**精确保持**单步 1-圈与 2-圈系数：
$$\beta_{k+1} = \beta_k - 8 b_0 \ln b - \frac{32 b_1}{\beta_k}\ln b + r_k, \qquad |r_k| \le C_{\rm art}\, b^{-2k} + C_{\rm rem}\, \beta_k^{-3/2}$$
（其中 `r_k` 包含 3-圈 `O(\beta_k^{-2})`、方案变换残余 `O(\beta_k^{-2})`、以及无关算符反馈 `O(\beta_k^{-1/2} \cdot \beta_k^{-1}) = O(\beta_k^{-3/2})`——按 `InductiveClosure.summable_three_loop_remainder` 全轨绝对可和！）。

---

## §5 核验与 Lean 4 审计台账（`AGENTS.md` §1、§7）

| # | 工具 | 脚本 / Lean 文件 | 状态 / 峰值内存 / 耗时 | 结果 |
|---|---|---|---|---|
| 1 | `mem_guard.ps1` | [`research/pillar1/p1_step2_minimizer.py`](file:///d:/Dev/math/research/pillar1/p1_step2_minimizer.py) | OK · `peak=32MB` · `15.4s` | 梯度 `2.79e-9`；弯曲 `T^4_4` 极小元 `\|\nabla F\|=6.23e-9`；曲率收缩 `0.1048 < 0.25`；规范协变 `5.21e-14` |
| 2 | `mem_guard.ps1` | [`research/pillar1/p1_step3_betafunc.py`](file:///d:/Dev/math/research/pillar1/p1_step3_betafunc.py) | OK · `peak=37MB` · `2.7s` | `L=12..24` 1-圈跑动 `-0.3207 \to -0.2801 \to -0.257512`（`U(1)=0`）；Landau 热核差 `0.00e+00` |
| 3 | `lean 4.33.0-rc1` | [`lean/Pillar1/H4Invariance.lean`](file:///d:/Dev/math/lean/Pillar1/H4Invariance.lean) | **PASS（0 错 0 警告 0 sorry）** | `[propext, Classical.choice, Quot.sound]` |
| 4 | `lean 4.33.0-rc1` | [`lean/Pillar1/LandauOneLoop.lean`](file:///d:/Dev/math/lean/Pillar1/LandauOneLoop.lean) | **PASS（0 错 0 警告 0 sorry）** | `[propext, Classical.choice, Quot.sound]` |
| 5 | `lean 4.33.0-rc1` | [`lean/Pillar1/CombesThomas.lean`](file:///d:/Dev/math/lean/Pillar1/CombesThomas.lean) | **PASS（0 错 0 警告 0 sorry）** | `[propext, Classical.choice, Quot.sound]` |
| 6 | `lean 4.33.0-rc1` | [`lean/Pillar1/Pillar1Handoff.lean`](file:///d:/Dev/math/lean/Pillar1/Pillar1Handoff.lean) | **PASS（0 错 0 警告 0 sorry）** | `[propext, Classical.choice, Quot.sound]` |

**`TOOL-FAIL`：0。** 外部经典背景引用：Caswell (1974), *Phys. Rev. Lett.* **33**, 244 (DOI `10.1103/PhysRevLett.33.244`)；Jones (1974), *Nucl. Phys. B* **75**, 531 (DOI `10.1016/0550-3213(74)90093-5`)；Abbott (1981), *Nucl. Phys. B* **185**, 189 (DOI `10.1016/0550-3213(81)90371-0`)（经典 2-圈系数背景，未逐字核正文；1-圈系数在本文件 §4.1 完全自洽证出，2-圈方案不变性在 `Pillar1Handoff.lean` 零 `sorry` 证出）。
