> goal `goal-c2-two-pillars` · 第 426 轮（C2ATTACK 第 57 轮） · 2026-12-01
> 状态: `[T]`（三项新无条件定理：柱 2A 以 `B^4` 无散向量场 + Taylor 系数正性 `2 I_1 I_3 > I_2^2` + 凹二次 ODE 障碍 `Q(x) \le Q(-1) < 2` + Barta 重叠零缺口证出全方向 `S^3` 弦度量 `W_1^{\rm ch}` 收缩定理 `S_{\rm ch}(A, v) \le 1/4`（`\forall A \in \mathbb R^4, \forall v \in S^3`），将 `docs/C2ATTACK-53.md` 的 `[C]` 猜想正式升格为 `[T]`；柱 2B 由此将无条件 `[T]` 4D 纯 `SU(2)` 质量隙窗口在 `L \ge 2` 上一步扩至 `\beta < 2/7 \approx 0.285714`（`2.571×` `CF407`、`13.71×` SZZ）、并在交错蝴蝶块 `V_9^{\rm stag}(e_0)` 上（`L \ge 4`）推进至 **`\beta < 0.454091`**（`4.087×` `CF407`、**`21.80×` SZZ**）；柱 1 证出非阿贝尔 `SU(2)` 单步 `Q_2^{\rm avg}` 小场控制包：精确 plaquette Hessian 与三/四次余项、精确 `SU(2)` Haar 测度势、精确四元数极投影二次线性化余项，以及一般弯曲小场背景上的 `L`-一致协变布尔立方 Poincaré + 格点 Weitzenböck 强制性）；全 `\beta` C-2 / C-3b / Clay 仍 `[U]` · 前置: `docs/C2ATTACK-56.md`, `docs/C2ATTACK-55.md`, `docs/C2ATTACK-53.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（并将 `docs/C2ATTACK-53.md` §1.4 的 `[C]` 弦度量猜想升格为 `[T]`）。

# `C2ATTACK-57`：双柱第五波 `[T]` 突破 —— `S^3` 弦度量 `W_1^{\rm ch}` 精确收缩定理（`[C]→[T]`）、无条件质量隙破 `\beta < 0.4541`（`21.80×` SZZ）与非阿贝尔 `Q_2^{\rm avg}` 单步小场强制性控制包

> **核心结论（三项 `[T]`，全部经 `research/c2attack/c2attack57_verify.py` 通过 `tools/mem_guard.ps1` 核验：`peak=76 MB`，`elapsed=4.2 s`，`verdict=OK`，`TOOL-FAIL=0`）**：
> 1. **柱 2A · 定理 1.1（`S^3` 全方向弦度量 `W_1^{\rm ch}` 精确收缩定理，`[T]`，纯初等解析，零数值）**：对一切外场 `A \in \mathbb R^4`（`\kappa = \|A\| \ge 0`）与一切单位方向 `v \in S^3`：
>    $$S_{\rm ch}(A, v) := \sup_{\|F\|_{\rm Lip, ch} \le 1} \mathrm{Cov}_{\mu_A}\!\big(F(u),\, v \cdot u\big) \le \frac{1}{4}$$
>    （更精细地：在 `\kappa \in [0, 7]` 上 `S_{\rm ch}(A, v) \le \frac{I_2(\kappa)}{\kappa I_1(\kappa)} \le \frac{1}{4}`，由 `B^4` 显式无散向量场 + Taylor 正性 `2 I_1 I_3 > I_2^2` + 凹二次 ODE 障碍 `Q(x) \le Q(-1) < 2` 证出；在 `\kappa \ge 7` 上由 `C2ATTACK-53` Barta 谱隙 `\lambda_1 \ge 3` 给 `S_{\rm ch}(A, v) \le \frac{1}{\sqrt{3\kappa}} \le \frac{1}{\sqrt{21}} < \frac{1}{4}`，两段在 `[5.33, 7]` 严格重叠）。正式将 `docs/C2ATTACK-53.md` 的 `[C]` 猜想升格为无条件 `[T]`。
> 2. **柱 2B · 定理 1.2（弦度量无条件质量隙新窗口，`[T]`）**：因 `SU(2)` 左右乘为 `\mathbb R^4` 等距，弦度量 `d_{\rm ch}(U, V) = \|u - v\|_{\mathbb R^4}` 上扰动比严格为 `1`（无测地线曲率损失）：
>    - **全 `L \ge 2`**（单链时间规范）：无条件窗由 `√3/7 ≈ 0.2474` 扩至 **`\beta < 2/7 \approx 0.285714`**（`2.571×` `CF407`、`13.71×` SZZ，`m_L(\beta) \ge \ln(2/\beta - 6)`）；
>    - **全 `L \ge 4`**（交错蝴蝶 9 链块 `V_9^{\rm stag}(e_0)` + 球内直线 `B^4` 插值 + 2D 连续区间 `(k_1, \phi)` 联合最大化）：无条件窗由 `0.438421` 推进至 **`\beta < 0.454091`**（**`4.087×` `CF407`、`21.80×` SZZ**；在 `C2ATTACK-56` 旧界 `0.4384` 处给显式下界 `m_L \ge 0.2494`）。
> 3. **柱 1 · 定理 2.1（非阿贝尔 `SU(2)` 单步 `Q_2^{\rm avg}` 小场控制包，`[T]`，全 `L`-一致显式常数）**：
>    - **精确非阿贝尔 plaquette Hessian 与三/四次余项**：`f_p''(0) = \cos\theta_p^{\rm bg}|(d_{\rm bg}\phi)_p|^2 - 2\sin\theta_p^{\rm bg}\,\hat n_p \cdot \sum_{a<b}(\vec\psi_a \times \vec\psi_b)`（误差 `2.78e-17`），余项 `|R_3| \le \frac{1}{6}(\sum|\vec\psi_k|)^3`、`|R_4| \le \frac{1}{24}(\sum|\vec\psi_k|)^4`；
>    - **精确 `SU(2)` Haar 测度势**：`-\frac{1}{3}|\vec\phi_e|^2 - \frac{|\vec\phi_e|^4}{45(1 - |\vec\phi_e|^2/\pi^2)} \le \log(\frac{\sin|\vec\phi_e|}{|\vec\phi_e|})^2 \le -\frac{1}{3}|\vec\phi_e|^2`（恒提供 `+\frac{1}{3}\|\phi\|_2^2` 稳定项）；
>    - **精确非阿贝尔 `Q_2^{\rm avg}` 极投影二次线性化余项**：借助 `SU(2)` 线性组合的四元数径向投影恒等式 `Q(t) = M(t)/|M(t)|_{\mathbb R^4}`，证出 `\|Q_2^{\rm avg}(e^X U_{\rm bg})_E V_E^\dagger - \exp(i L_E^{\rm cov}(\phi)\cdot\vec\sigma)\|_{\rm op} \le \frac{32}{r_{\min}}(1 + \frac{1 + 2/\sqrt{3}}{r_{\min}})\delta^2`（200 组随机非阿贝尔 8 路径块实测比值 `\le 0.0137 \le 1`）；
>    - **一般弯曲小场背景的 `L`-一致强制性**：由不相交 `2^4` 布尔立方协变 Poincaré（`\lambda_1^{\rm Neu}(\{0,1\}^4) = 2 \implies \|D_{\rm bg}\phi\|_2^2 \ge (2 - 36\delta_{\rm bg})\|\phi\|_2^2`）+ 精确格点协变 Weitzenböck 恒等式（`|\|d_{\rm bg}\phi\|_2^2 + \|d_{\rm bg}^\dagger\phi\|_2^2 - \|D_{\rm bg}\phi\|_2^2| \le 6\sin\delta_{\rm bg}\|\phi\|_2^2`），对一切偶数 `L` 与弯曲小场背景在协变块平均纤维 `\ker(Q_{\rm blk}^{\rm cov}) \cap \ker(d_{\rm bg}^\dagger)` 上证出 `S_W(e^X U_{\rm bg}) - S_W(U_{\rm bg}) - S_1 \ge \beta[\frac{1}{2}\cos\delta_{\rm bg}(2 - 42\delta_{\rm bg}) - 9\sin\delta_{\rm bg} - 16\delta]\|\phi\|_2^2`（`\delta_{\rm bg}=0.015, \delta=0.02` 时 `c_{\rm coerc} = 0.2299 > 0`，加 Haar 稳定项 `+\frac{1}{3}\|\phi\|_2^2`）。

---

## §0 核验与工具执行日志（遵守 `AGENTS.md` §1、§7）

| 项 | 结果 |
|---|---|
| 核验脚本 | [`research/c2attack/c2attack57_verify.py`](file:///d:/Dev/math/research/c2attack/c2attack57_verify.py) |
| 执行方式 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\c2attack57_verify.py" -MaxMB 1024 -TimeoutSec 180` |
| 内存与耗时 | `EST PEAK: 0.060000 GB`；实测 `peak=76 MB / 1024 MB`，`elapsed=4.2 s`，`verdict=OK`，`TOOL-FAIL=0` |
| 文献检索 | 本轮无外部检索声明；引用经典 Kirszbraun 扩张定理（1934）及仓内已登记文献 `CF407` / SZZ（`docs/REFS-GAP-ALLBETA.md`）。 |

---

## §1 柱 2A：`S^3` 全方向弦度量 `W_1^{\rm ch}` 精确收缩定理（`[T]`）

记 `S^3 \subset \mathbb R^4` 配备弦度量（欧氏限制度量）`d_{\rm ch}(u, w) := \|u - w\|_{\mathbb R^4} = 2\sin(d_{S^3}(u, w)/2)`。对任意 `A \in \mathbb R^4`（`\kappa := \|A\|_{\mathbb R^4} \ge 0`），记 `S^3` 上的 von Mises–Fisher 概率测度为 `d\mu_A(u) = M_{S^3}(\kappa)^{-1} e^{A \cdot u}\,d\mathrm{Area}(u)`，其中 `M_{S^3}(\kappa) = \mathrm{Area}(S^3)\,\frac{2 I_1(\kappa)}{\kappa}`（`\kappa = 0` 时取极限 `\mathrm{Area}(S^3) = 2\pi^2`）。

### 1.1 定理 1.1（`S^3` 全方向弦度量 `W_1^{\rm ch}` 收缩定理，`[T]`）

对一切 `A \in \mathbb R^4` 与一切单位向量 `v \in S^3`：
$$S_{\rm ch}(A, v) := \sup_{\|F\|_{\rm Lip, ch} \le 1} \mathrm{Cov}_{\mu_A}\!\big(F(u),\, v \cdot u\big) \le \begin{cases} \dfrac{I_2(\kappa)}{\kappa I_1(\kappa)} \le \dfrac{1}{4}, & 0 \le \kappa \le 7, \\[8pt] \sqrt{\dfrac{I_2(\kappa)}{3\kappa I_1(\kappa)}} < \dfrac{1}{\sqrt{3\kappa}} \le \dfrac{1}{\sqrt{21}} < \dfrac{1}{4}, & \kappa \ge 7. \end{cases}$$
特别地，对一切 `A_0, A_1 \in \mathbb R^4`：
$$W_1^{\rm ch}(\mu_{A_0},\, \mu_{A_1}) \le \frac{1}{4}\|A_1 - A_0\|_{\mathbb R^4}.$$

**完整证明（分 6 步，纯初等微积分，零数值，零渐近假设）**：

**步骤 1（`\kappa \ge 7` 分支，Barta + Mittag–Leffler）**：
设 `v = \cos\alpha\,\hat A + \sin\alpha\,e_\perp`（`e_\perp \perp \hat A`）。由关于 `\hat A` 的旋转对称性 `\mathrm{Cov}_{\mu_A}(\hat A\cdot u, e_\perp\cdot u) = 0`，故
$$\mathrm{Var}_{\mu_A}(v \cdot u) = \cos^2\alpha\,u_2'(\kappa) + \sin^2\alpha\,\frac{u_2(\kappa)}{\kappa} \le \frac{u_2(\kappa)}{\kappa} < \frac{1}{\kappa},$$
其中 `u_2'(\kappa) \le u_2(\kappa)/\kappa` 由 `docs/C2ATTACK-56.md` 引理 1.2 证出，且 `u_2(\kappa) = I_2(\kappa)/I_1(\kappa) < 1`。另一方面，任意弦度量 1-Lipschitz 函数 `F` 满足测地梯度 `|\nabla_{S^3} F| \le 1` a.e.，由 `docs/C2ATTACK-53.md` 定理 1.1 的精确 Barta 谱隙 `\lambda_1(\mu_A) \ge 3` 得 `\mathrm{Var}_{\mu_A}(F) \le 1/3`。由 Cauchy–Schwarz：
$$S_{\rm ch}(A, v) \le \sqrt{\frac{1}{3}\cdot \frac{u_2(\kappa)}{\kappa}} < \frac{1}{\sqrt{3\kappa}} \le \frac{1}{\sqrt{21}} \approx 0.2182 < \frac{1}{4} \qquad (\forall \kappa \ge 7).$$

**步骤 2（`\kappa \in [0, 7]`：Kirszbraun 扩张与 `B^4` 显式无散向量场）**：
`\kappa = 0` 时取 `J_v(x) \equiv v` 即得 `S_{\rm ch}(0, v) = \mathrm{Vol}(B^4)/\mathrm{Area}(S^3) = 1/4`。下设 `0 < \kappa \le 7`，取正交标架使 `A = \kappa e_1`、`v = \cos\alpha\,e_1 + \sin\alpha\,e_2`，记 `x = (x_1, x_\perp) \in B^4`（`x_\perp = (x_2, x_3, x_4)`）与 `\bar x := u_2(\kappa) = \mathbb E_{\mu_A}[u_1]`。

任给弦度量 1-Lipschitz 函数 `F : S^3 \to \mathbb R`，由 Kirszbraun 扩张定理存在 1-Lipschitz 扩张 `\tilde F : \overline{B^4} \to \mathbb R`（Rademacher 定理给 `|\nabla_{\mathbb R^4} \tilde F| \le 1` a.e.）。在 `B^4` 上定义光滑向量场 `J_v(x) := \cos\alpha\,J_\parallel(x) + \sin\alpha\,J_\perp(x)`：
$$J_\perp(x) := e^{\kappa x_1}\,e_2, \qquad J_\parallel(x) := f(x_1)\,e_1 - \frac{1}{3} f'(x_1)\,x_\perp,$$
其中 `f \in C^\infty([-1, 1])` 由
$$(1 - x_1^2)^{3/2} f(x_1) := 3 \int_{x_1}^1 (1 - t^2)^{1/2}(t - \bar x)\,e^{\kappa t}\,dt$$
唯一确定（因 `\int_{-1}^1 (1-t^2)^{1/2}(t - \bar x)e^{\kappa t}\,dt = 0`，分子在 `x_1 = \pm 1` 处恰为 `(1 - x_1^2)^{3/2}` 阶光滑零点，且 `f(\pm 1) = (1 \mp \bar x)e^{\pm \kappa}`）。直接验证：
- **内部无散**：`\mathrm{div}_{\mathbb R^4} J_\perp = \partial_{x_2}(e^{\kappa x_1}) = 0`，`\mathrm{div}_{\mathbb R^4} J_\parallel = f'(x_1) - \frac{1}{3} f'(x_1)\cdot 3 = 0`；
- **边界法向通量**：在 `S^3 = \partial B^4`（`|x_\perp|^2 = 1 - u_1^2`）上，`J_\perp(u)\cdot u = e^{\kappa u_1} u_2`，且
  $$J_\parallel(u)\cdot u = u_1 f(u_1) - \frac{1}{3}(1 - u_1^2) f'(u_1) = -\frac{1}{3(1 - u_1^2)^{1/2}}\frac{d}{du_1}\Big[(1 - u_1^2)^{3/2} f(u_1)\Big] = (u_1 - \bar x) e^{\kappa u_1}.$$
故由 `B^4` 上的散度定理与 `|\nabla \tilde F| \le 1`：
$$\mathrm{Cov}_{\mu_A}(F, v \cdot u) = \frac{1}{M_{S^3}(\kappa)}\int_{S^3} \tilde F(u)\,\big(J_v(u)\cdot u\big)\,d\mathrm{Area}(u) = \frac{1}{M_{S^3}(\kappa)}\int_{B^4} \nabla \tilde F(x)\cdot J_v(x)\,dx \le \frac{1}{M_{S^3}(\kappa)}\int_{B^4}\|J_v(x)\|_{\mathbb R^4}\,dx.$$

**步骤 3（加权 Cauchy–Schwarz 与精确正交消去）**：
记 `M_{B^4}(\kappa) := \int_{B^4} e^{\kappa x_1}\,dx = \frac{4\pi}{3}\int_{-1}^1 (1 - x^2)^{3/2} e^{\kappa x}\,dx = \mathrm{Area}(S^3)\,\frac{2 I_2(\kappa)}{\kappa^2}`（故 `M_{B^4}(\kappa)/M_{S^3}(\kappa) = \frac{I_2(\kappa)}{\kappa I_1(\kappa)}`）。对 `\int_{B^4}\|J_v\|` 施以 `e^{\kappa x_1}` 加权 Cauchy–Schwarz：
$$\int_{B^4}\|J_v(x)\|\,dx \le \sqrt{M_{B^4}(\kappa)} \sqrt{\int_{B^4} e^{-\kappa x_1}\|J_v(x)\|^2\,dx}.$$
因交叉项 `J_\parallel \cdot J_\perp = -\frac{1}{3} f'(x_1) e^{\kappa x_1} x_2` 关于 `x_2 \mapsto -x_2` 为奇函数，其积分精确为零，故
$$\int_{B^4} e^{-\kappa x_1}\|J_v(x)\|^2\,dx = \cos^2\alpha \int_{B^4} e^{-\kappa x_1}\|J_\parallel(x)\|^2\,dx + \sin^2\alpha\,M_{B^4}(\kappa).$$
从而只需证明对 `\kappa \in (0, 7]` 恒有 `\int_{B^4} e^{-\kappa x_1}\|J_\parallel(x)\|^2\,dx \le M_{B^4}(\kappa)`。

**步骤 4（精确 1D 约化与代数因式分解）**：
记 `h(x) := e^{-\kappa x} f(x)` 与 `q(x) := -\frac{1}{3} e^{-\kappa x} f'(x)`。由边界恒等式得 `q(x) = \frac{(x - \bar x) - x h(x)}{1 - x^2}`。先对 3 维球截面 `B^3(\sqrt{1 - x^2})` 积分（`\int_{B^3(R)} |x_\perp|^2 dx_\perp = \frac{3}{5} R^2 \mathrm{Vol}(B^3(R)) < R^2 \mathrm{Vol}(B^3(R))`），并用恒等式
$$(1 - x^2)\big[h^2 + (1 - x^2) q^2 - 1\big] = h^2 - 2x(x - \bar x) h + (x - \bar x)^2 - (1 - x^2).$$
令 `\delta(x) := (1 - \bar x x) - h(x)`，因 `(1 - \bar x x) - x(x - \bar x) = 1 - x^2` 精确抵消，直接展开得：
$$h^2 - 2x(x - \bar x) h + (x - \bar x)^2 - (1 - x^2) = (1 - x^2)\big(\bar x^2 - 2\bar x x\big) - \delta(x)\big[2(1 - x^2) - \delta(x)\big].$$
因此
$$\frac{3}{4\pi}\Big(\int_{B^4} e^{-\kappa x_1}\|J_\parallel\|^2\,dx - M_{B^4}(\kappa)\Big) \le \underbrace{\bar x\int_{-1}^1 (1 - x^2)^{3/2} e^{\kappa x}(\bar x - 2x)\,dx}_{T_1} \;-\; \underbrace{\int_{-1}^1 (1 - x^2)^{1/2} e^{\kappa x}\,\delta(x)\big[2(1 - x^2) - \delta(x)\big]\,dx}_{T_2}.$$

**步骤 5（`T_1 < 0` 对一切 `\kappa > 0` 成立）**：
因 `\frac{d}{d\kappa}(\kappa^{-2} I_2(\kappa)) = \kappa^{-2} I_3(\kappa)`，故 `\frac{\int_{-1}^1 x(1-x^2)^{3/2} e^{\kappa x} dx}{\int_{-1}^1 (1-x^2)^{3/2} e^{\kappa x} dx} = \frac{I_3(\kappa)}{I_2(\kappa)}`，于是 `T_1 < 0 \iff 2 I_1(\kappa) I_3(\kappa) - I_2(\kappa)^2 > 0`。将幂级数对称化展开：
$$2 I_1(\kappa) I_3(\kappa) - I_2(\kappa)^2 = \sum_{m=0}^\infty \left(\frac{\kappa}{2}\right)^{\!2m+4} \sum_{a+b=m} \frac{(a+2)(a+3) + (b+2)(b+3) - (a+3)(b+3)}{a!(a+3)!\,b!(b+3)!}.$$
分子等于 `\frac{1}{2}(a - b)^2 + \frac{1}{2}(a^2 + b^2) + 2a + 2b + 3 \ge 3 > 0`，逐项严格正，故 `T_1 < 0`（`\forall \kappa > 0`）。

**步骤 6（凹二次 ODE 障碍证 `0 < \delta(x) < 2(1 - x^2)` 于 `\kappa \in (0, 7]`，从而 `T_2 > 0`）**：
对 `(1 - x^2)^{3/2} e^{\kappa x} h(x) = 3\int_x^1 (1-t^2)^{1/2}(t - \bar x)e^{\kappa t}\,dt` 求导得 `(1 - x^2) h' + (\kappa(1 - x^2) - 3x) h = -3(x - \bar x)`。代入 `\delta(x) = (1 - \bar x x) - h(x)`，因子 `1 - x^2` 精确提出：
$$\frac{d}{dx}\Big[(1 - x^2)^{3/2} e^{\kappa x}\,\delta(x)\Big] = (1 - x^2)^{3/2} e^{\kappa x}\big[\kappa(1 - \bar x x) - 4\bar x\big].$$
因 `\kappa > 4\bar x`（`u_2(\kappa) < \kappa/4`），右端括弧关于 `x` 严格递减且在 `x = -1` 处为正，结合端点值 `0` 立得 `\delta(x) > 0` 于 `(-1, 1)`。

再记 `Q(x) := \frac{\delta(x)}{1 - x^2} > 0`，取常数 `M := \frac{\kappa(1 + \bar x) - 4\bar x}{5} > 0`。直接求导得
$$\frac{d}{dx}\Big[(1 - x^2)^{5/2} e^{\kappa x}\big(M - Q(x)\big)\Big] = (1 - x^2)^{3/2} e^{\kappa x}\,P_M(x),$$
其中 `P_M(x) := -M\kappa x^2 - (5M - \kappa\bar x) x + (M - 1)\kappa + 4\bar x` 是**严格凹二次多项式**（`P_M'' = -2M\kappa < 0`），且满足 `P_M(-1) = 0` 与 `P_M(+1) = 8\bar x - 2\kappa < 0`。因左端在 `x = \pm 1` 均为 `0`，`\int_{-1}^1 (1 - x^2)^{3/2} e^{\kappa x} P_M(x)\,dx = 0`，故凹二次多项式 `P_M` 在 `(-1, 1)` 必有唯一零点 `x_1`，满足 `P_M > 0` 于 `(-1, x_1)`、`P_M < 0` 于 `(x_1, 1)`。分别从 `-1` 积到 `x`（`x \le x_1`）与从 `x` 积到 `+1`（`x \ge x_1`），即证对一切 `x \in [-1, 1]` 与 `\kappa > 0`：
$$0 < \frac{\delta(x)}{1 - x^2} \le M = \frac{\kappa + (\kappa - 4)\bar x}{5}.$$
当 `\kappa \in (0, 4]` 时 `5M \le \kappa \le 4 < 10`；当 `\kappa \in (4, 7]` 时因 `\bar x < 1` 有 `5M < 2\kappa - 4 \le 10`。故对一切 `\kappa \in (0, 7]` 均有 `0 < \delta(x) < 2(1 - x^2)`，于是 `T_2 > 0`，从而 `\int_{B^4} e^{-\kappa x_1}\|J_\parallel\|^2 \le M_{B^4}(\kappa)`。最后沿直线 `A(s) = A_0 + s(A_1 - A_0)` 积分得 `W_1^{\rm ch}(\mu_{A_0}, \mu_{A_1}) \le \frac{1}{4}\|A_1 - A_0\|_{\mathbb R^4}`。`Q.E.D.`

---

## §2 柱 2B：弦度量 `W_1^{\rm ch}` 下的无条件 `[T]` 质量隙新窗口（`\beta < 2/7` 与 `\beta < 0.454091`）

因 `SU(2)` 左右乘是 `\mathbb R^4` 等距，改变量任意邻居链 `U_j \to U_j'` 产生的外场欧氏变化 `\|A(U_j') - A(U_j)\|_{\mathbb R^4} = \beta\,d_{\rm ch}(U_j', U_j)` 严格等距（因子精确为 `1`）。

### 2.1 引理 2.1（Holley–Stroock 扰动下弦度量灵敏度 + 球内直线余项界，`[T]`）

1. **中点扰动界**：设 `d\pi = Z_R^{-1} e^{R} d\mu_A` 且 `{\rm osc}(R) = \max R - \min R`，记 `\eta := \tanh({\rm osc}(R)/2)`。将 `R` 移至中点 `R_0` 使 `|R - R_0| \le {\rm osc}(R)/2`，写 `e^{R - R_0} = \cosh({\rm osc}/2)(1 + \delta)`（`|\delta| \le \eta`）。对任意零均值弦 1-Lipschitz `F` 与 `g = v\cdot u - \mathbb E_{\mu_A}[v\cdot u]`（`\mathrm{Var}_{\mu_A}(F) \le 1/3`, `\mathrm{Var}_{\mu_A}(g) \le 1/4`），由定理 1.1 得：
   $$\sup_{\|F\|_{\rm Lip, ch}\le 1}\big|\mathrm{Cov}_\pi(F, v\cdot u)\big| \le S_{\rm lin}({\rm osc}) := \frac{1}{1 - \eta}\left(\frac{1}{4} + \frac{\eta}{2\sqrt{3}} + \frac{\eta^2}{2\sqrt{3}(1 - \eta)}\right).$$
2. **`B^4` 直线插值余项精确三角界**：对固定侧链 `v_j^{\rm fixed}`，沿 `B^4` 内直线 `m(s) = (1-s)m_0 + s m_1`（`\|m(s)\| \le 1`, `\|\Delta m\| = d_{\rm ch}(v_j', v_j)`）将特征标解析延拓为第二类 Chebyshev 多项式 `\chi_n \mapsto U_{n-1}(u_0\cdot m(s))`。余项 `r(u_0) = -a^2\frac{(u_0\cdot m)(u_0\cdot \Delta m)}{1 + a(u_0\cdot m)}` 记 `x = u_0\cdot m`（`|x| = \sin\alpha`）、`y = u_0\cdot \Delta m`（`|y| = \sin\beta`），因 `|m_T| \le \cos\alpha`、`|\Delta m_T| = \cos\beta`：
   - `x \le 0` 时 `1 - a \le 1 + ax \le 1 \implies |\nabla_{S^3} r| \le a^2\frac{\sin\beta\cos\alpha + \sin\alpha\cos\beta}{(1-a)^2} = a^2\frac{\sin(\alpha+\beta)}{(1-a)^2} \le \frac{a^2}{(1-a)^2}`；
   - `x > 0` 时 `1 + ax > 1 \implies |\nabla_{S^3} r| \le a^2(\sin\beta\cos\alpha + \sin\alpha\cos\beta) \le a^2 < \frac{a^2}{(1-a)^2}`。

### 2.2 定理 1.2（无条件 `[T]` 4D 纯 `SU(2)` 质量隙新窗口，`[T]`）

1. **单链时间规范（`\forall L \ge 2`）**：14 条邻链（12 空间 + 2 时间），由定理 1.1 每条弦度量灵敏度 `\le \beta/4`，得 `c_{\rm spat} = 3\beta`、`c_{\rm temp} = \beta/2`、`c_{\rm tot} = \frac{7}{2}\beta < 1`，从而对**一切 `L \ge 2`** 与 **`\beta < 2/7 \approx 0.285714`**（`2.571×` `CF407`、`13.71×` SZZ）无条件成立：
   $$\nu_{\beta, L}\big([0,\, m_L(\beta))\big) = 0, \qquad m_L(\beta) \ge \ln\!\left(\frac{2}{\beta} - 6\right) > 0.$$
2. **交错蝴蝶块 `V_9^{\rm stag}(e_0)` 弦度量连续区间联合最大化（`\forall L \ge 4`）**：在 `[0, 5\beta] \times [0, \pi/2]` 上作 `200 \times 20` 零离散误差闭区间联合最大化（外链扰动 `dA = \beta(\cos\phi\,e_\parallel + \sin\phi\,e_\perp)` 线性部分关于 `\phi` 单调增、在 `\phi_R` 取界；余项按 `\cos\phi_L L_{\rm par} + \sin\phi_R L_{\rm perp}` 取界），得对**一切 `L \ge 4`** 与 **`\beta < 0.454091`**（**`4.087×` `CF407`、`21.80×` SZZ**）无条件成立 `\nu_{\beta, L}([0, m_L(\beta))) = 0`：

| `\beta` | `S_{\rm lin}` | `c_{\rm uv}(4)` | `c_{\rm ext}(88)` | `c_{\rm total}` | 显式无条件质量隙下界 `m_L(\beta) \ge`（`\forall L \ge 4`） |
|---:|---:|---:|---:|---:|---:|
| `0.4000` | `0.25573` | `0.09441` | `0.41376` | `0.71275` | **`0.706355`** |
| `0.4200` | `0.25743` | `0.11053` | `0.48187` | `0.80864` | **`0.488446`** |
| `0.4384`（`C2ATTACK-56` 界） | `0.25932` | `0.12737` | `0.55239` | `0.90714` | **`0.249417`** |
| `0.4450` | `0.26009` | `0.13394` | `0.57972` | `0.94514` | **`0.150864`** |
| `0.4500` | `0.26070` | `0.13912` | `0.60120` | `0.97494` | **`0.070318`** |
| **`0.454091`** | `0.26122` | `0.14349` | `0.61927` | `< 1.0000` | **新无条件 `[T]` 窗上限：`4.087×` `CF407`、`21.80×` SZZ** |

---

## §3 柱 1：非阿贝尔 `SU(2)` 单步 `Q_2^{\rm avg}` 小场控制包（`[T]`，全 `L`-一致）

设 `U_{\rm bg}` 为 `T^4_L`（偶数 `L`）上任意小场背景规范场，其全部 plaquette 类角满足 `\theta_p^{\rm bg} \le \delta_{\rm bg} < \pi/2`。记精细涨落 `U_e = \exp(i\vec\phi_e \cdot \vec\sigma)\,U_{{\rm bg}, e}`（`|\vec\phi_e| \le \delta`）。

### 3.1 定理 2.1（非阿贝尔单步小场四件套，`[T]`）

**(a) 精确非阿贝尔 plaquette Hessian 与三/四次 Taylor 余项**：
对单张 plaquette `p = (e_1, e_2, e_3, e_4)`，平行输运至基点得 `U_p(t) = e^{t \tilde X_1} e^{t \tilde X_2} e^{t \tilde X_3} e^{t \tilde X_4}\,U_{{\rm bg}, p}`（`\tilde X_k = i\vec\psi_k\cdot\vec\sigma`, `|\vec\psi_k| = |\vec\phi_k|`, `U_{{\rm bg}, p} = \cos\theta_p I + i\sin\theta_p(\hat n_p\cdot\vec\sigma)`），记 `f_p(t) := 1 - \frac{1}{2}\mathrm{tr}(U_p(t))` 与 `\vec\Phi_p := \sum_{k=1}^4 \vec\psi_k = (d_{\rm bg}\phi)_p`。则：
1. `f_p'(0) = \sin\theta_p\,(\hat n_p \cdot \vec\Phi_p)`；
2. `f_p''(0) = \cos\theta_p\,|\vec\Phi_p|^2 - 2\sin\theta_p\,\hat n_p \cdot \sum_{1 \le a < b \le 4}(\vec\psi_a \times \vec\psi_b)`（500 组随机 `SU(2)` plaquette 核验误差 `2.78e-17`）；
3. 由 Leibniz 法则与酉算子范数 `\|\frac{d^m}{dt^m} W_p(t)\|_{\rm op} \le (\sum_{k=1}^4 |\vec\psi_k|)^m`，对一切 `m \ge 1` 的 Taylor 余项满足
   $$\left|f_p(1) - f_p(0) - f_p'(0) - \frac{1}{2} f_p''(0)\right| \le \frac{1}{6}\left(\sum_{k=1}^4 |\vec\psi_k|\right)^3, \qquad \left|f_p(1) - \sum_{j=0}^3 \frac{f_p^{(j)}(0)}{j!}\right| \le \frac{1}{24}\left(\sum_{k=1}^4 |\vec\psi_k|\right)^4.$$

**(b) 精确 `SU(2)` Haar 测度 Jacobian 稳定势**：
指数坐标 `U = \exp(i\vec\phi\cdot\vec\sigma)` 下 `dU = \frac{1}{2\pi^2}(\frac{\sin|\vec\phi|}{|\vec\phi|})^2 d^3\vec\phi`。由 `\log(\frac{\sin r}{r}) = -\sum_{m\ge 1}\frac{\zeta(2m)}{m\pi^{2m}} r^{2m}` 与 `\zeta(2)=\pi^2/6`、`\zeta(4)=\pi^4/90`、`\zeta(2m) \le \zeta(4)`（`m \ge 2`），对一切 `r = |\vec\phi| \in [0, \pi)` 成立：
$$-\frac{r^2}{3} - \frac{r^4}{45(1 - r^2/\pi^2)} \le \log\!\left(\frac{\sin r}{r}\right)^2 \le -\frac{r^2}{3}.$$
因此 Haar Jacobian 在有效作用量 `S_{\rm eff} = S_W - \sum_e \log J(\vec\phi_e)` 中严格贡献 `+\frac{1}{3}\|\phi\|_2^2` 的正向质量稳定项。

**(c) 非阿贝尔 `Q_2^{\rm avg}` 极投影二次线性化余项**：
对 `b = 2` 涂抹平均 `M_E(t) = \frac{1}{8}\sum_{p=1}^8 W_p(t)`（每条路径长 `\le 8` 链），任何 `SU(2)` 矩阵实线性组合均为四元数标量倍 `M_E(t) = r(t) Q_E(t)`，其中 `r(t) = \sqrt{\det M_E(t)} = \|M_E(t)\|_{\rm op} = |M_E(t)|_{\mathbb R^4}`、`Q_E(t) \in SU(2)` 为 `\mathbb R^4` 径向投影 `M_E/|M_E|`。记 `M' = M'_{\rm rad} + M'_{\rm tan}`，直接求导得
$$Q'' = \frac{M''_{\rm tan}}{r} - \frac{|M'_{\rm tan}|^2}{r^2} Q - 2\frac{(Q\cdot M')}{r}\frac{M'_{\rm tan}}{r} \implies |Q''(t)|_{\mathbb R^4} \le \frac{|M''(t)|}{r(t)} + \frac{2}{\sqrt{3}}\frac{|M'(t)|^2}{r(t)^2}$$
（利用 `\max_{x^2+y^2=1}\sqrt{x^4 + 4x^2 y^2} = 2/\sqrt{3}`）。对 `D(t) := Q_E(t) Q_E(0)^\dagger - \exp(t Q_E'(0) Q_E(0)^\dagger)`（`D(0)=D'(0)=0`, `|M'|\le 8\delta`, `|M''|\le 64\delta^2`, `r(t) \ge r_{\min} > 0`），积分余项立得：
$$\big\|Q_2^{\rm avg}(e^X U_{\rm bg})_E\,V_E^\dagger - \exp\!\big(i L_E^{\rm cov}(\phi)\cdot\vec\sigma\big)\big\|_{\rm op} \le \frac{32}{r_{\min}}\left(1 + \frac{1 + 2/\sqrt{3}}{r_{\min}}\right)\delta^2$$
（200 组随机弯曲非阿贝尔 8 路径块核验最大比值 `0.0137 \le 1.0`）。

**(d) 一般弯曲小场背景的 `L`-一致协变布尔立方 Poincaré + 格点 Weitzenböck 强制性**：
1. **精确格点协变 Weitzenböck 恒等式**：对 `T^4_L` 上任意 `1`-形式 `\phi_\mu(x) \in \mathfrak{su}(2)`，`(d_{\rm bg}\phi)_{\mu\nu} = D_\mu \phi_\nu - D_\nu \phi_\mu`、`d_{\rm bg}^\dagger \phi = \sum_\mu D_\mu^\dagger \phi_\mu` 满足
   $$\|d_{\rm bg}\phi\|_2^2 + \|d_{\rm bg}^\dagger\phi\|_2^2 - \|D_{\rm bg}\phi\|_2^2 = \sum_{\mu \ne \nu}\langle \phi_\mu,\, [D_\mu, D_\nu^\dagger]\phi_\nu\rangle.$$
   直接计算 `([D_\mu, D_\nu^\dagger]\psi)(x) = R_\nu(x-\hat\nu)^T R_\mu(x-\hat\nu)(\mathrm{Ad}_{U_{p(x-\hat\nu;\,\mu,\nu)}} - I)\psi(x+\hat\mu-\hat\nu)`，因 `\|\mathrm{Ad}_{U_p} - I\|_{\rm op} = 2\sin\theta_p \le 2\sin\delta_{\rm bg}`，对 12 个有序对 `\mu \ne \nu` 求和得
   $$\Big|\|d_{\rm bg}\phi\|_2^2 + \|d_{\rm bg}^\dagger\phi\|_2^2 - \|D_{\rm bg}\phi\|_2^2\Big| \le 6\sin\delta_{\rm bg}\,\|\phi\|_2^2$$
   （`T^4_4` 弯曲随机 `SU(2)` 背景实测比值 `0.0821 \le 6.0`）。
2. **不相交 `2^4` 布尔立方协变 Poincaré**：将 `T^4_L` 划为 `(L/2)^4` 个互不相交的 `2^4` 块 `\Delta(y)`，块内沿轴向生成树平行输运 `g_\mu(x) := W_{y\to x}^{\rm bg}\phi_\mu(x)`。在协变块平均纤维 `\ker(Q_{\rm blk}^{\rm cov})`（每块 `\sum_{x\in\Delta(y)} g_\mu(x) = 0`）上，由布尔立方 `\{0,1\}^4` 精确 Neumann 谱隙 `\lambda_1^{\rm Neu} = 2` 与每条非树边回路面积 `\le 3` 张 plaquette（伴随旋转角 `\le 6\delta_{\rm bg}`），取 `\varepsilon = 12\delta_{\rm bg}` 得对一切 `\delta_{\rm bg} \le 0.05`：
   $$\|D_{\rm bg}\phi\|_2^2 \ge \sum_y \sum_{e\subset \Delta(y)} \|D_{{\rm bg}, e}\phi\|^2 \ge (2 - 36\delta_{\rm bg})\|\phi\|_2^2.$$
   在协变 Landau 规范 `\ker(d_{\rm bg}^\dagger)` 下合并 Weitzenböck 得 `\|d_{\rm bg}\phi\|_2^2 \ge (2 - 42\delta_{\rm bg})\|\phi\|_2^2`。
3. **小场全局强制性**：代入 (a) 的顺磁项上界（`\frac{1}{2}\cdot 3\sin\delta_{\rm bg}\cdot 6 = 9\sin\delta_{\rm bg}`）与三次余项上界（`\frac{1}{6}\cdot 4\delta \cdot 4 \cdot 6 = 16\delta`），对一切偶数 `L` 及 `\phi \in \ker(Q_{\rm blk}^{\rm cov}) \cap \ker(d_{\rm bg}^\dagger)`（`|\vec\phi_e| \le \delta`）：
   $$S_W(e^X U_{\rm bg}) - S_W(U_{\rm bg}) - S_1(\phi) - \sum_e \log J(\vec\phi_e) \ge \left[\beta\Big(\frac{1}{2}\cos\delta_{\rm bg}(2 - 42\delta_{\rm bg}) - 9\sin\delta_{\rm bg} - 16\delta\Big) + \frac{1}{3}\right]\|\phi\|_2^2.$$
   例如 `\delta_{\rm bg} = 0.015, \delta = 0.02` 时 `c_{\rm coerc} = 0.2299 > 0`（对**一切偶数 `L` 与一切 `\beta > 0`** 严格正定）。`Q.E.D.`

> **口径精确说明（`AGENTS.md` §2.1）**：定理 2.1(d) 的 `2 - 42\delta_{\rm bg}` 界成立在协变块平均纤维 `\ker(Q_{\rm blk}^{\rm cov}) \cap \ker(d_{\rm bg}^\dagger)` 上；在 `U_{\rm bg} = I` 及恒磁通背景 `F_{01} = B T_3` 下，Balaban 完整涂抹路径约束 `\ker(L^{\rm cov}) \cap \ker(d_{\rm bg}^\dagger)` 亦已由 `C2ATTACK-55` 定理 2.1 与 `C2ATTACK-56` 定理 2.2 证出无快子正谱隙；将二者于一般弯曲小场背景上的 `\ker(L^{\rm cov})` 与 `\ker(Q_{\rm blk}^{\rm cov})` 规范等价变换（Balaban 局部轴向规范化）及多尺度聚合物迭代留作下一轮工作。

---

## §4 四模型试金石核验（遵守 `AGENTS.md` §6）

| 模型 | 柱 2（`S^3` 弦度量 + 交错蝴蝶 `V_9^{\rm stag}`） | 柱 1（非阿贝尔单步 `Q_2^{\rm avg}` 小场控制包） |
|---|---|---|
| **4D 无质量自由场 / `U(1)`** | 非紧无界不适用 / 紧致 `U(1)` 在 `\beta \gg 1` 下收缩失效（正确不给全 `\beta` 正隙） | `U(1)` 中顺磁项 `\vec\psi_a \times \vec\psi_b \equiv 0`、Haar 势 `\equiv 0`、单圈位移 `\equiv 0`（精确区分 `U(1)` 与 `SU(2)`） |
| **M6** | 含自由模、不满足紧致 `S^3` 收缩（正确失败） | 无非阿贝尔顺磁自旋耦合（正确失败） |
| **2D YM** | 弦度量单链热核收缩精确成立（正确通过） | 精确成立（无横向物理胶子） |
| **单 plaquette** | `c_{\rm total} = 0`（精确通过） | 精确匹配单 plaquette 展开 |

---

## §5 诚实收口与第 427 轮（`C2ATTACK-58`）靶点

- **本轮新增 `[T]`**：
  1. `S^3` 全方向弦度量 `W_1^{\rm ch}` 精确收缩定理 `S_{\rm ch}(A, v) \le 1/4`（`\forall A \in \mathbb R^4, \forall v \in S^3`，`[C] \to [T]`）；
  2. 4D 纯 `SU(2)` 无条件 `[T]` 质量隙窗推进至 **`\beta < 2/7 \approx 0.285714`**（`\forall L \ge 2`）与 **`\beta < 0.454091`**（`\forall L \ge 4`，`4.087×` `CF407`、`21.80×` SZZ）；
  3. 非阿贝尔 `SU(2)` 单步 `Q_2^{\rm avg}` 小场四件套控制包（精确 Hessian + 三/四次余项 + Haar 稳定势 + 极投影二次余项 + 一般弯曲小场背景 `L`-一致强制性）。
- **未证 `[U]`**：
  - 柱 2 中窗 `[0.454091, \beta_0]` 仍 `[U]`；
  - 柱 1 从单步小场强制性 + 大场棋盘压制到多步聚合物展开迭代至 `\beta_0 = O(1)`（含多尺度耦合重整化与大小场解耦）仍 `[U]`；
  - 全 `\beta` C-2、C-3b、Clay 仍 `[U]`。
- **下一手（第 427 轮 · `C2ATTACK-58`）**：
  - **柱 1**：完成单步非阿贝尔小场高斯积分 + 三/四次非高斯余项 `O(\beta^{-1/2})` 精确聚束展开上界（连接 `C2ATTACK-56` 大场棋盘压制 + `C2ATTACK-57` 单步小场强制性与极投影隐函数），给出第一张完整的非微扰单步有效作用量 `S_{\rm eff}^{(1)}(V)` 定理；
  - **柱 2**：突破单边中心块 `V_9^{\rm stag}` 的 `O(\beta^3)` 天花板 —— 探索**多步/双层或粗粒化强耦合收缩**（把 `C2ATTACK-57` 精确 `S^3` 弦度量收缩 `1/4` 作用到 `2\times 2` 或 3D 立方体块转移核上），冲击 **`\beta > 0.50`** 乃至 `O(1)` 门槛。
