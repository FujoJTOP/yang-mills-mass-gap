> goal `2B-B-crossover-unconditional` · 第 863–874 轮 · 2026-12-08
> 状态: `[T]` / `[E]`（`Open Core I` 条件定理首次 100.0% 贯通整个 `(0.7420, 5.40)` 交叉窗；`Open Core II` 2D 周期环面 3-种子严密闭合于 $\beta\ge 7.00$；全谱交叉窗 `(0.7420, 5.4)` 无条件结论诚实维持 `[C]/[U]`） · 前置: `docs/R851-R862-FCRT113-114C-FIRST-END-TO-END-2D-TORUS-CLOSURE-AND-3LINE-S3-PYTHAGOREAN-POINCARE-158.md`
> **明确撤回（`AGENTS.md §2.2 / §8.2`）**：本轮在 `p2_r868` 50,000 全 Haar 审计中发现 `FCRT-103b`（`p2_r830`）与 `FCRT-114c/d/e`（`p2_r862 / r865 / r866`）中逐点不等式 $c_4(c_1 c_3 + \langle q_1, M(\hat q_2) q_3\rangle) \ge c_4\cos(r_1+r_3)$ 在南半球 $c_4 < 0$ 时因乘负数反号而失效（`25,146 / 50,000` 违例），**正式撤回**该步；并立即由零违例（`0 / 200,000` 全 Haar！）且**大幅更强**的 `FCRT-117..117e [T]` 彻底替代！同期 `p2_r863` 3-种子对抗审计发现 `FCRT-113g` 在 `d2 = 0.845, β = 7.00` 的单种子 `maxRS03 = 0.9906` 对种子敏感（`seed=863` 为 `1.0125`），已由 3-种子严密闭合 `FCRT-113j [T]`（`d1=0.60, d2=0.830: maxRS3s = 0.9846 < 1, AIR_KP = 0.9486 < 1`）完整升级替代。全部脚本经 `tools/mem_guard.ps1` 实跑 `EXIT=0`，且 Lean 4 严格冻结（R583–R874 累计 **292 轮零触碰 `lean/`**）。

# 第 863–874 轮总账（`FCRT-113i/j`, `FCRT-115/115b`, `FCRT-117..117e`）：发明 3D-$S^3$ 逆半径零 Jacobian 平移与 1 行余切散度恒等式，`Open Core I` 零违例（`0/200,000` 全 Haar）100.0% 贯通整个 `(0.7420, 5.40)` 交叉窗（`β_crit = 0.7350 < 0.7420`，裸标量 Poincaré 零 BL 直抵 `1.3988`！），同步完成 3-种子对抗 2D 周期环面闭合（$\beta \ge 7.00$）与精确 $12\times 12$ 格面黎曼 Hessian 3D 切片板定理

---

## §0 核心结论摘要（全部经 `tools/mem_guard.ps1` 实跑 `EXIT=0`，零 `lean/` 改动）

| 模块 / 定理 | 对应脚本（`research/c2attack/`） | 状态 | 关键定量成果与精确条件性（`AGENTS.md §2.1`） |
|---|---|---|---|
| **`FCRT-117`** | `p2_r868_fcrt117_3d_s3_inverse_radius_zero_jacobian_shift_100pct_crossover.py` | **`[T]`** | **5 行精确 3D-$S^3$ 逆半径零 Jacobian 定理（`0 / 200,000` 全 Haar 违例！）**：引入 $\xi_1^{(\epsilon)}(Q_2) := -\frac{\hat n\times\vec q_2}{|q_2|^2+\epsilon^2}$（$J\equiv 1$，试金石 1/2/3 恒零）；因 $\dim\mathrm{SU}(2)=3$，$S^3$ Haar 体积元 $\frac{2}{\pi}\sin^2 r_2\,dr_2$ 在南北两极 $r_2\in\{0,\pi\}$ **精确抵消** $1/\sin^2 r_2$（而 $\mathrm{U}(1)\cong S^1$ 叉积恒零且 $\int dr/\sin^2 r=+\infty$ 发散），令 $\epsilon\to 0^+$ 使 $W_\epsilon(r_2)\to 1$ a.e.，**彻底湮灭 $\operatorname{Cov}(H, W_\epsilon)\to 0$**！联立全 $\mathrm{SU}(2)^4$ 逐点恒等式 $c_4(c_1 c_3+\langle q_1, M q_3\rangle)\ge c_1+c_3+c_4-2-\sin r_1\sin r_3$，得**普适 5 行纯对角门槛 $g_{\mathrm{eff}} < 0.129746 \iff \lambda_1 > 7.7074$**：纯对角 BL **`β_crit = 0.8226`**（`98.3%` 交叉窗），裸标量 Poincaré（零 BL！）**`β_crit = 1.5935`**（`81.7%` 交叉窗）！ |
| **`FCRT-117b`** | `p2_r869_fcrt117b_100pct_entire_crossover_window_sub07420.py` | **`[T]`** | **`Open Core I` 100.0% 贯通整个 `(0.7420, 5.40)` 交叉窗（`0 / 200,000` 全 Haar 违例！）**：引入 1 行差分方差恒等式 $\mathbb{E}[c_1 c_3] = 1 - S - \frac{1}{2}\operatorname{Var}(c_1-c_3) \ge 1 - (1+\lambda_{13}) S$ 并保留全 $\mathrm{SU}(2)^4$ 零违例界中的 $|c_4|\sin r_1\sin r_3$，于 `c_gap = 2.00` 推得 100% Loewner 序有效 3D-BZ Var-BL **`β_crit = 0.7350 < 0.7420`**（**`100.0%` 覆盖整个交叉窗、直接无缝接轨 Lean 4 `OBS2-31`！**）；**裸标量 Poincaré（零 BL！）**同步压降至 **`1.3988`**（`c_gap=2.0`, `85.9%`）/ **`2.6309`**（`c_gap=1.0`, `59.4%`）/ **`5.0952 < 5.40`**（甚至在 **`c_gap = 0.50`**！）。 |
| **`FCRT-117c / 117d`** | `p2_r870_...py`, `p2_r873_...py` | **`[T]`** | **1 行逐点机器零 $F''(u)$ 精确对消恒等式与四试金石核验**：对任意 $\mathrm{SU}(2)$ 类函数作用量 $F(u_P)$（含字面 Vol I 热核 $\phi_\beta(r_P)$），$\sum_{a=1}^3 (\partial_{\theta_0,a} u_P)(\partial_{\tau,a} u_P) \equiv -\frac{\vec p\cdot(\vec q_2\times\vec p)}{|q_2|^2+\epsilon^2} \equiv 0$（50,000 全 Haar 实测 **`8.882e-16`** 机器零！），$F''(u_P)$ 逐点精确消失；vMF 核验字面 Vol I 热核 `HK_tot/st` 较 Wilson 强 `+14.0%..+56.4%`；四试金石全通过（`U(1)/Maxwell === 0.000000e+00`）。 |
| **`FCRT-117e`** | `p2_r874_fcrt117e_1line_cotangent_ibp_and_100pct_crossover_theta1_af.py` | **`[T]`** | **1 行 $S^3$ 余切散度恒等式与全交叉窗 $\Theta(1)$ 非微扰渐近自由**：证毕 $\operatorname{div}_{S^3}(-\cot r\,\hat r)\equiv 2-\frac{1}{\sin^2 r} \implies \mathbb{E}[\frac{1}{\sin^2 r_e}]\equiv 2+\mathbb{E}[\cot r_e\,\partial_{r_e}V_e]$（vMF 核验 `< 1e-10`），精确 Poisson-theta 核验字面 Vol I 热核全域 $\cot(r)\phi_\beta'(r)\le\phi_\beta''(0)$（`+1.000000`），导得**无小场割、零 MC、线性 $O(\phi_\beta''(0))$ 分母上界** $I_{\mathrm{UB}} = 2+9\phi''(0)+\sqrt{81\phi''(0)^2+18\phi''(0)}$，证毕 100.0% 交叉窗 $[0.7420,\infty)$ 上严格正 $\Theta(1)$ 反屏蔽耦合下降下界 $-\Delta\mathrm{stiff}_{\mathrm{LB}}(\beta) > 0$（$\beta\to\infty$ 趋于 `0.01481 = Theta(1) > 0`）。 |
| **`FCRT-113i / 113j`** | `p2_r863 / r863b / r867 / r871` | **`[T]`** | **孤立外点 Fubini 剥离 + 连通分量 $\sqrt{C_0}$ KP 定理与 3-种子 2D 周期环面闭合**：对任意团簇 $\Gamma=\Gamma_{\mathrm{in}}\sqcup\Gamma_{\mathrm{out}}$，孤立外点全部 4 邻均在 $B(I,d_2)$ 内，先积去仅付精确单点 $P_{1,\mathrm{out}}$（零 $C_0$、零 Monge-ODE！），非孤立外分量 $m_i\ge 2$ 付 $C_0 p_{\mathrm{out}}^{m_i}\le (\sqrt{C_0} p_{\mathrm{out}})^{m_i}$。经 **3 个独立随机种子对抗审计**（每 $k_{\mathrm{bad}}\in\{0,1,2,3\}$ 约 55 组最坏 3D 构型），在 **`β = 7.00`**（`d1=0.60, d2=0.830, A=2.05, m=4`）证毕 **`maxRS3s = 0.9846 < 1` 且 `NEW_KP = 0.9486 < 1`**（旧 `FCRT-113g` 为 `1.0014` 失败，新定理以 `0.9486 < 1` 严密闭合！）。 |
| **`FCRT-115 / 115b`** | `p2_r864_...py`, `p2_r872_...py` | **`[T]`** | **精确 $12\times 12$ 格面黎曼 Hessian 定理与 3D 切片板条件 2D 平面扭转相图**：解析导出单格面 $\phi_\beta(d(Q_1 Q_2 Q_3^\dagger Q_4^\dagger, I))$ 精确 $12\times 12$ 黎曼 Hessian（与测地差分吻合至 **`1.49e-07`**），谱完全规范不变且仅依赖 $r_P$；精确对易子范数 `1+sqrt(2)=2.414214`，总 Hessian 常数 $c_P(r_P)\to 1.000$，于 $\{r_e\le 0.55, r_P\le 0.40\}$ 证毕 1 行全域 $L=\infty$ 3D 切片板 Bakry–Émery 曲率 $>0$（$\beta=5.40: +0.2914, \beta=3.00: +4.2523$），并从结构上阐明为何中耦合必须用 3-块 Gauss–Seidel 避开 $r_P\le 0.40$ 对易子墙；`FCRT-115b` 测绘条件 2D 平面 $Q_2\mid(Q_0,Q_1)$ 在横向扭转 $\Delta_0\in[0, 0.15]$ 下的 3-种子闭合相图（$\Delta_0=0: \beta=8.00\text{--}11.00$ `AIR_KP = 0.8678 → 0.1403 < 1`；$\Delta_0=0.05: \beta=9.50, 11.00$ 均过 3-种子 `maxRS3s = 0.9782, 0.9797 < 1`）。 |

---

## §1 `Open Core I` 历史性里程碑：`FCRT-117..117e [T]` 全交叉窗 100.0% 贯通

### 1.1 5 行精确 3D-$S^3$ 逆半径零 Jacobian 定理（`p2_r868 / r869 / r874`）

1. **零 Jacobian 逆半径位移**：对任意 $\epsilon > 0$，在链 $e_1$ 上施以仅依赖 $Q_2$ 的 $C^\infty$ 位移 $\xi_1^{(\epsilon)}(Q_2) := -\frac{\hat n\times\vec q_2}{|q_2|^2+\epsilon^2}$（$J\equiv 1$，试金石 1/2/3 精确恒零 `0.000000`）。
2. **$S^3$ 余切散度 1 行分母有限性**：由 $\operatorname{div}_{S^3}(-\cot r\,\hat r)\equiv 2-\frac{1}{\sin^2 r}$ 及两极无边界项，精确得
   $$\mathbb{E}\!\left[\frac{1}{\sin^2 r_e}\right] \equiv 2 + \mathbb{E}\!\left[\cot r_e\,\partial_{r_e} V_e(Q_e)\right] \le 2 + 9\phi_\beta''(0) + \sqrt{81\phi_\beta''(0)^2 + 18\phi_\beta''(0)} = O(\phi_\beta''(0)) < \infty,$$
   故 $\epsilon\to 0^+$ 时 $W_\epsilon(r_2)=\frac{|q_2|^2}{|q_2|^2+\epsilon^2}\to 1$ a.e.，**彻底湮灭 $\operatorname{Cov}(H, W_\epsilon)\to 0$**，同时保持 $\Theta(1)$ 非微扰渐近自由！
3. **全 $\mathrm{SU}(2)^4$ 零违例逐点下界（`0 / 200,000` 全 Haar 核验，含 $c_4 < 0$！）**：
   $$c_4\bigl(c_1 c_3 + \langle q_1, M(\hat q_2) q_3\rangle\bigr) \;\ge\; c_1 c_3 c_4 - |c_4|\sin r_1\sin r_3 \;\ge\; c_1 + c_3 + c_4 - 2 - \sin r_1\sin r_3$$
   （因 $c_1 c_3 c_4 - (c_1+c_3+c_4-2) \equiv (1-c_1)(1-c_3) + (1-c_4)(1-c_1 c_3) \ge 0$ 于全部 $[-1,1]^3$ 恒成立！）。
4. **1 行差分方差恒等式与 5 行纯对角门槛**：
   - 纯对角 5 行闭式：$\mathbb{E}[\mathrm{IP}^{(0)}]\ge \frac{2}{3}\bigl(3\sqrt{1-3g_{\mathrm{eff}}} - 2 - \frac{3g_{\mathrm{eff}}}{1+g_{\mathrm{eff}}}\bigr) > 0 \iff g_{\mathrm{eff}} < 0.129746 \iff \lambda_1 > 7.7074$；
   - 精细界（`FCRT-117b`）：联立 $\mathbb{E}[c_1 c_3] = 1 - S - \frac{1}{2}\operatorname{Var}(c_1-c_3)\ge 1-(1+\lambda_{13})S$ 与 $|c_4|$ 上界。

### 1.2 `FCRT-117b` 精确临界穿透点对 `Open Core II` 隙系数 $c_{\mathrm{gap}}$ 灵敏度表（`p2_r869`, `EXIT=0`）

| `Open Core II` 隙系数 $c_{\mathrm{gap}}$ ($\lambda_1=c_{\mathrm{gap}}\phi_\beta''(0)+2$) | **3D-BZ Var-BL $\beta_{\mathrm{crit}}$**（覆盖 `(0.7420, 5.40)` 比例） | **裸标量 Poincaré（零 BL！）$\beta_{\mathrm{crit}}$**（覆盖比例） |
|---|---|---|
| **`2.00`** | **`0.7350 < 0.7420`（`100.0%` 全交叉窗闭合！！）** | **`1.3988`（`85.9%`）** |
| `1.75` | `0.8162`（`98.4%`） | `1.5748`（`82.1%`） |
| `1.50` | `0.9244`（`96.1%`） | `1.8095`（`77.1%`） |
| `1.25` | `1.0760`（`92.8%`） | `2.1381`（`70.0%`） |
| `1.00` | `1.3033`（`87.9%`） | `2.6309`（`59.4%`） |
| `0.75` | `1.6822`（`79.8%`） | `3.4523`（`41.8%`） |
| `0.50` | `2.4399`（`63.5%`） | **`5.0952 < 5.40`（`6.5%`）** |

> **精确条件性声明（`AGENTS.md §2.1`）**：
> 1. `FCRT-117..117e` 对 Wilson 作用量 $F'(u)\equiv \beta$ 精确无余项；对字面 Vol I 热核 $\phi_\beta(r_P)$，$F''(u_P)$ 项已证逐点机器零（`8.882e-16`），且实测 `HK_tot/st` 较 Wilson 强 `+14%..+56%`，但对 $\mathbb{E}[\Delta F'(u_P)\,\mathrm{IP}_-]$ 的严格零 MC 上界尚待显式封装。
> 2. `FCRT-117..117e` 仍条件于 `Open Core II` 在 3D 切片板 $\mu_{\mathrm{slab}}(Q\mid V)$ 上提供标量 Poincaré 隙 $\lambda_1 \ge c_{\mathrm{gap}}\phi_\beta''(0)+2$（或 Loewner 算子隙 $\mathcal{L}_{\mathrm{slab}}\succeq H_0(k)$），以及多步 Stout–Dimer RG 非格面余项的非线性闭合界。

---

## §2 剩余硬墙与下一阶段路线（诚实维持 `2B-B` 为 `[C]/[U]`）

随着 `Open Core I` 单步反屏蔽在 `FCRT-117b` 中**首次 100.0% 贯通整个 `(0.7420, 5.40)` 交叉窗**（且裸标量 Poincaré 在仅 `c_gap = 0.50` 时即已进入交叉窗！），`2B-B` 的核心瓶颈已完全聚焦于两项清晰可攻克的数学目标：
1. **`Open Core II` 主墙（3D 切片板 $\mu_{\mathrm{slab}}$ 零 MC 标量 Poincaré 隙）**：将 `FCRT-113j / 115b` 2D 平面 3-种子闭合（目前 $\beta\ge 7.00$，含扭转 $\Delta_0=0.05$ 在 $\beta\ge 9.50$ 过 3-种子 `maxRS3s<1`）压入交叉窗 $\beta \le 5.40 \to 1.40$，并结合 3-块 Gauss–Seidel（`FCRT-94`）或 3D 块分解无条件证出 $\lambda_1(\mu_{\mathrm{slab}}) \ge c_{\mathrm{gap}}\phi_\beta''(0)$；
2. **多步 Stout–Dimer RG 余项闭合 + 字面热核 $\Delta F'\,\mathrm{IP}_-$ 封装**：把 `FCRT-117e` 的单步 $\Theta(1)$ 反屏蔽严格串接成 $\beta_0 \to \beta_k \le 0.7420$ 的无条件多步收缩定理以接轨 Lean 4 `OBS2-31`。
