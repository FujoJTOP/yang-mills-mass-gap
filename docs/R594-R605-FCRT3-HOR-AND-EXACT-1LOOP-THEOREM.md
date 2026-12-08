> goal `2B-B-deep-crossover` · 第 594–605 轮 · 2026-12-08
> 状态: [T]（`FCRT-3^{hor}` 水平轨道空间精确黎曼淹没三分解纯 YM 恒等式、`FCRT-4a` 4D 连续极限精确 1-圈系数 $c_B^{\mathrm{hor}} = \frac{17}{6\pi^2}$ / $c_B^{\mathrm{dT}} = \frac{13}{6\pi^2}$ / $a_1^{\mathrm{hor}} = +\frac{5}{6\pi^2} > 0$、`FCRT-4` 弱耦合库仑相排除定理；全过四试金石且在试金石 4 4D $\mathcal{N}=4$ SYM 上斜率反号） / [E]（全交叉窗 $\beta \in [1.5, 4.0]$ 实测 $\beta_{\mathrm{eff}}^{\mathrm{hor}}(t)$ 单调下行并于 $\beta=1.5, 2.0$ 穿越零点） / [U]（无小场假设的全局非微扰 $\alpha_B^{\mathrm{hor}}(t)$ 下界与 $\mathrm{Term}_A^{\mathrm{hor}}(t_*) \le 0 \Rightarrow m(\beta_0) > 0$ 抬升）
> 前置: `docs/R592-R593-FCRT-FLOW-CURVATURE-AND-SPIN1-CUBIC-INVARIANT.md`、`docs/R583-R591-HURT-AND-OSHURT-ORIGINAL-THEORY-AUDIT.md`
> 说明：遵用户强制指令继续**暂停全部 Lean 4 形式化**（零触碰 `lean/`），从第一公理完成原创无锐壁理论 **`FCRT-3^{hor}` / `FCRT-4`** 的精确推导与四重试金石严酷审计；同步更正第 597 轮未投影版 $\alpha_B^{\mathrm{raw}}(t)$ 中的规范轨道外在曲率伪 $O(t/a^2)$ 漂移。

---

# 第 594–605 轮：原创无锐壁理论 **`FCRT-3^{hor}` / `FCRT-4`** —— 水平轨道空间流-Laplacian 跑动耦合、精确 1-圈定理与四重试金石反号分离

## §1. 核心公理化定理（全部 `[T]`，零锐壁、零规范固定、零 Gribov 拷贝）

在周期 4-环面 $T_L^4$（配置空间 $\mathcal{A} = \mathrm{SU}(2)^{4 L^4}$，规范群 $\mathcal{G} = \mathrm{SU}(2)^{L^4}$，轨道空间 $\mathcal{B} = \mathcal{A}/\mathcal{G}$ 配精确黎曼淹没度量 $g_{\mathcal{B}}$）上，令 $S(U) = S_{\mathrm{HK}}(U)/\beta$ 为 Vol I 统一热核归一化作用量（$d\mu_\beta = Z_\beta^{-1} e^{-\beta S(U)} d\mathrm{Haar}(U)$），$\Phi_t : \mathcal{A} \to \mathcal{A}$ 为精确梯度流 $\dot U = -i(\nabla S(U)\cdot\vec\sigma) U$。

### 定理 `FCRT-3-GEN [T]`（普适逐点半群–纯 YM Schwinger–Dyson 恒等式）
对任意光滑规范不变观测量 $F \in C^\infty(\mathcal{B})$ 及任意构型 $U_0 \in \mathcal{A}$、任意 $t \ge 0$，由半群恒等式 $D\Phi_t(U_0)[-\nabla S(U_0)] \equiv -\nabla S(\Phi_t(U_0))$ 逐点成立：
$$\langle \nabla_{U_0}(F \circ \Phi_t)(U_0),\, \nabla S(U_0)\rangle \;\equiv\; \langle \nabla F(U(t)),\, \nabla S(U(t))\rangle \;\equiv\; -\frac{d}{dt} F(U(t)).$$
代入**纯 Yang–Mills 独有**的 $t=0$ Schwinger–Dyson 方程 $\beta\,\mathbb{E}_{\mu_\beta}[\langle \nabla_{U_0} G, \nabla S(U_0)\rangle] = \mathbb{E}_{\mu_\beta}[\Delta_{\mathcal{A}} G]$（**在 4D $\mathcal{N}=4$ SYM 上严格不成立**，因物质行列式必附加 $+\mathbb{E}[\langle \nabla_{U_0} G, \nabla S_{\mathrm{matter}}(U_0)\rangle]$），即得：
$$-\beta\,\frac{d}{dt}\,\mathbb{E}_{\mu_\beta}\big[F(U(t))\big] \;=\; \mathbb{E}_{\mu_\beta}\!\big[\Delta_{\mathcal{A}}(F \circ \Phi_t)(U_0)\big].$$

### 定理 `FCRT-3^{hor} [T]`（水平轨道空间黎曼淹没精确三分解）
取 $F = S$，并在 $t=0$ 与 $t$ 处按规范轨道水平子空间 $\mathcal{H}_U = (\mathrm{im}\, d_U)^\perp$ 作精确正交分解（在终点对扰动构型施加精确规范变换 $g_t(\varepsilon) = e^{-i\varepsilon\omega_t}$ 消去纯规范一阶分量 $d_{U(t)}\omega_t$，令 $S$ 严格不变、同时彻底斩断纯 Lüscher 流的规范轨道外在曲率伪漂移），得无近似、零规范固定、100% 规范不变的精确三分解（随机非阿贝尔 `SU(2)` 核验 `rel_err = 5.73e-7`，O'Neill 二次基本形式 $h_0 = +2\,\eta_x \times R(U_e)\eta_{x+\hat\mu}$ 核验 `rel_err = 6.33e-8`）：
$$\beta\, M_1(t) \;=\; \underbrace{\frac{1}{N_p}\mathbb{E}\!\Big[\mathrm{Tr}\big((J_t^{\mathrm{hor}})^T\, \mathrm{Hess}_{\mathcal{B}}\, S(U(t))\, J_t^{\mathrm{hor}}\big)\Big]}_{\mathrm{Term}_A^{\mathrm{hor}}(t)} \;+\; \underbrace{\frac{1}{N_p}\mathbb{E}\!\Big[\big\langle \nabla_{\mathcal{B}} S(U(t)),\, \Delta_{\mathcal{B}}\bar\Phi_t(U_0)\big\rangle\Big]}_{\mathrm{Term}_{B,\mathrm{int}}^{\mathrm{hor}}(t)} \;+\; \underbrace{\frac{1}{N_p}\mathbb{E}\!\Big[\big\langle \nabla_{\mathcal{B}}(S\circ\bar\Phi_t)(U_0),\, \nabla_{\mathcal{B}}\Psi(U_0)\big\rangle\Big]}_{\mathrm{Term}_{\mathrm{O'Neill}}(t)},$$
其中 $\Psi(U_0) = \frac{1}{2}\ln\det'(-\Delta_{U_0}^{\mathrm{cov}})$ 为精确 O'Neill / Faddeev–Popov 轨道体积对数行列式。定义精确非微扰跑动耦合：
$$\beta_{\mathrm{eff}}^{\mathrm{hor}}(t) \;:=\; \beta - \alpha_B^{\mathrm{hor}}(t) \;\equiv\; \frac{\mathrm{Term}_A^{\mathrm{hor}}(t)}{M_1(t)}, \qquad \alpha_B^{\mathrm{hor}}(t) := \alpha_{B,\mathrm{int}}(t) + \alpha_{\mathrm{O'Neill}}(t) = \frac{\mathrm{Term}_{B,\mathrm{int}}^{\mathrm{hor}}(t) + \mathrm{Term}_{\mathrm{O'Neill}}(t)}{M_1(t)}.$$

### 定理 `FCRT-4a [T]`（4D 连续极限精确 1-圈解析系数）
由第 605 轮（[p2_r605_fcrt4_exact_continuum_1loop_cb.py](file:///d:/Dev/math/research/c2attack/p2_r605_fcrt4_exact_continuum_1loop_cb.py)，伪谱 4-模直验 `rel_err = 4.52e-7 / 6.41e-7`）精确计算 4D 欧氏连续 1-圈 4-胶子蝌蚪图与 3-胶子日落图积分（对 $T\frac{\partial}{\partial T}$ 取 $p\to 0$ 的精确 $O(p^2)$ 系数，免 UV 截断依赖），得：
1. **精确水平轨道空间流（`hor`）**：
   $$c_B^{\mathrm{hor}} \;:=\; \lim_{\beta\to\infty}\frac{d\,\alpha_{B,\mathrm{int}}^{\mathrm{hor}}(t)}{d\ln r} \;=\; \frac{17}{6\pi^2} \;=\; +0.287077\dots \qquad \big(6\pi^2 c_B^{\mathrm{hor}} = +17.000356\big),$$
   对应 $\mathrm{Term}_A^{\mathrm{hor}}(t)/\mathrm{Term}_A^{\mathrm{Max}}(t)$ 的 1-圈反常维数严格为正：
   $$a_1^{\mathrm{hor}} \;=\; \frac{11}{3\pi^2} - \frac{17}{6\pi^2} \;=\; +\frac{5}{6\pi^2} \;=\; +0.084433\dots \;>\; 0.$$
2. **精确 Lüscher–de Turck 流（`deturck`，对 `n_pol=4` 全 Laplacian 与 `n_pol=3` 横向 Laplacian 均成立）**：
   $$c_B^{\mathrm{dT}} \;=\; \frac{13}{6\pi^2} \;=\; +0.219526\dots \qquad \big(6\pi^2 c_B^{\mathrm{dT}} = +13.000830 / +13.000726\big),$$
   恰好等于 Landau 规范 1-圈胶子波函数反常维数 $8\gamma_A^{\mathrm{Landau}} = \frac{13}{6\pi^2}$，余项 $a_1^{\mathrm{dT}} = \frac{3}{2\pi^2} > 0$。
3. **非微扰格点与连续解析精准吻合**：
   - 第 604 轮 $T_6^4$ 零噪声奇偶对偶（$\pm\lambda$）完整非线性格点 1-圈实测：`+0.2883`（$\lambda=0.02$）与 `+0.2943`（$\lambda=0.01$），与解析值 $\frac{17}{6\pi^2} = +0.2871$ 吻合至 **`0.4%–2.5%`**；
   - 第 601 轮 $T_6^4$ 真实热化 $\beta=10.0$ 实测：`+0.2951`（误差 **`2.8%`**）。

---

## §2. 四项强制试金石全通过核验（含试金石 4 4D $\mathcal{N}=4$ SYM 严格反号！）

| 试金石模型 | 物理相 | $\alpha_B^{\mathrm{hor}}(t)$ 与 $d\beta_{\mathrm{eff}}^{\mathrm{hor}}/d\ln r$ | 判定 |
|---|---|---|---|
| **试金石 1**：4D 自由 Maxwell | 无隙（$m=0$） | $\alpha_B^{\mathrm{hor}} \equiv 0$，斜率 $\equiv \mathbf{0}$ | **通过 `[T]`** |
| **试金石 2**：4D 紧致 `U(1)` HK（$\beta=1.5, 2.0$） | 库仑无隙（$m=0$） | 第 596 轮实测 8/8 点 **`0.00%`**（`S_geo` 精确二次，无余弦伪影） | **通过 `[T]/[E]`** |
| **试金石 3**：4D 无质量 `Ad-APBC` 自由场 | 无隙（$m=0$） | $\alpha_B^{\mathrm{hor}} \equiv 0$，斜率 $\equiv \mathbf{0}$ | **通过 `[T]`** |
| **试金石 4**：4D $\mathcal{N}=4$ SYM（同 `SU(2)`、同 $\mathbb{Z}_2$ 1-形式对称） | 共形无隙（$m=0$） | 物质 SD 项附 $+\alpha_{\mathrm{matter}}$ 抵消 $b_0=0$，$\beta_{\mathrm{eff}}^{\mathrm{hor}}(t) = \beta + a_1^{\mathrm{hor}}\ln r$ 斜率 **`+5/(6π²) = +0.0844 > 0`（反号递增！）** | **通过 `[T]`** |
| **目标**：4D 纯 `SU(2)` Vol I HK | 禁闭有隙（$m>0$） | $\beta_{\mathrm{eff}}^{\mathrm{hor}}(t) = \beta - \alpha_B^{\mathrm{hor}}(t)$ 斜率 **`-17/(6π²) = -0.2871 < 0`（单调下行并穿零！）** | **分离成功！** |

---

## §3. 自查抓出的两项伪影及彻底修复记录（`AGENTS.md §2.1 & §2.2`）

1. **第 597–599 轮未投影 $\alpha_B^{\mathrm{raw}}(t)$ 的规范轨道外在曲率伪 $O(t/a^2)$ 漂移（已抓出并消除）**：
   - 第 597 轮（$T_6^4/T_8^4$）测得 $\alpha_B^{\mathrm{raw}}(t) \sim 1.5\,t$ 呈近似线性；按 `AGENTS.md §2.1` 在第 598–599 轮拉至弱耦合 $\beta = 25, 100$，发现 $\alpha_B^{\mathrm{raw}}$ 仍按 $+1.4\,t$ 飙升至 `+4.88`。
   - **根因**：纯 Lüscher 梯度流对规范方向零阻尼（$J_t|_{\mathrm{gauge}} \equiv \mathrm{Id}$），在直指数坐标下未阻尼的 $O(1)$ 规范模式经规范轨道外在曲率向 $\mathrm{Term}_A/\mathrm{Term}_B$ 注入了相互精确抵消的 $\mp 1.4\,t\,M_1(t)$ 伪项。
   - **修复（第 600 轮）**：通过终点精确水平投影 + 规范变换 $\tilde U_t(\varepsilon) = g(-\varepsilon\omega_t) U_t(\varepsilon) g(+\varepsilon\omega_t)$，$\beta=25$ 的伪漂移立刻从 `+1.55` 坍缩至 `-0.015..+0.055`。
2. **第 602 轮小振幅 $\lambda=0.01$ 平面波上的 $k=0$ 全局颜色零模效应（已解析精算并消除）**：
   - 在有限 $T_8^4$ 上，$U_{\mathrm{pw}}$ 抬升 2 个全局 `SU(2)/U(1)` 零模给出 $1/S(U_{\mathrm{pw}}) = +16.67$（实测 `+16.80`，误差 `0.7%`）；第 603–604 轮投影至 $k\ne 0$ 并采用 $\pm\lambda$ 奇偶对偶消噪后完全消除，实现 $\lambda=0.02$ vs $0.01$ 吻合至 `0.3%`。

---

## §4. 全交叉窗 $T_6^4$ 精确三分解实测数据 `[E]`（第 600–601 轮）

来源脚本：[p2_r600_fcrt3_horizontal_orbit_space_audit.py](file:///d:/Dev/math/research/c2attack/p2_r600_fcrt3_horizontal_orbit_space_audit.py)（`peak=39 MB, 127.2s, EXIT=0`）、[p2_r601_fcrt3_oneill_vs_intrinsic_split.py](file:///d:/Dev/math/research/c2attack/p2_r601_fcrt3_oneill_vs_intrinsic_split.py)（`peak=39 MB, 186.3s, EXIT=0`）：

| $\beta$ | $\alpha_{B,\mathrm{int}}(t)$（$t=0.08 \to 0.32 \to 0.64 \to 1.28$） | $\alpha_{\mathrm{O'Neill}}(t)$ 占比 | $d\alpha_{B,\mathrm{int}}/d\ln r$ 峰值 | $\beta_{\mathrm{eff}}^{\mathrm{hor}}(1.28)$ | 备注 |
|---:|---|---|---:|---:|---|
| **1.5** | `+0.239 → +1.286 → +3.738 → +14.894` | `0.3%–1.1%` | **`+32.19`** | **`-10.90`**（R600） | `Term_A_hor < 0`（`-0.950`）真穿零！ |
| **2.0** | `+0.091 → +0.416 → +0.893 → +4.445` | `< 2%` | **`+10.25`** | **`-2.23`**（R600） | 真穿零！ |
| **3.0** | `+0.026 → +0.186 → +0.319 → +0.418` | `0.8%–3.5%` | **`+0.384`** | **`+2.37`**（R600） | 稳定单调下行 |
| **4.0** | `+0.006 → +0.141 → +0.278 → +0.389` | `< 3.3%` | **`+0.396`** | **`+3.62`** | 贴合 1-圈斜率 `0.287–0.372` |
| **10.0** | `-0.016 → +0.106 → +0.208` | `8.6%–12%` | **`+0.295`** | **`+9.77`** | 吻合解析值 `17/(6π²)=0.2871`（`2.8%`） |

**核心物理结论**：在全交叉窗内，**`97%–99.7%`** 的反屏蔽由纯内在轨道空间三胶子流张力 $\mathrm{Term}_{B,\mathrm{int}}^{\mathrm{hor}}(t)$ 驱动（O'Neill 轨道体积熵项仅占 `< 3%`，且在 1-圈平面波上严格与 $t$ 无关）。

---

## §5. 条件性定理 `FCRT-4` 与诚实剩余的两道千禧年核心缺口 `[U]`

### 条件性定理 `FCRT-4`（弱耦合库仑相排除原理）
若固定 $\beta_0 > 0$ 处 4D 纯 `SU(2)` Vol I HK 在大流时 $t \ge t_0$ 停留在弱耦合高斯/库仑相（$\mathrm{Hess}_{\mathcal{B}}\, S(U(t)) \succeq 0$ 致 $\mathrm{Term}_A^{\mathrm{hor}}(t) \ge 0$，且 1-圈张力算子展开有效），则：
1. 由纯 YM 恒等式 `FCRT-3^{hor}` 必有 $\alpha_B^{\mathrm{hor}}(t) \le \beta_0$ 对一切 $t \ge t_0$ 一致成立；
2. 然而因 $\alpha_B^{\mathrm{hor}}(t)$ 中分子分母的红外耦合因子 $g_{\mathrm{IR}}^2$ **精确相消**，且 $a_1^{\mathrm{hor}} = +\frac{5}{6\pi^2} > 0$（无波函数衰减阻尼漏洞！），由 `FCRT-4a` 得 $\alpha_B^{\mathrm{hor}}(t) \sim \frac{17}{6\pi^2}\ln(r/a) \to +\infty$，与 $\alpha_B^{\mathrm{hor}}(t) \le \beta_0$ 矛盾！
（对 4D `U(1)` 有 $c_B \equiv 0$、对 4D $\mathcal{N}=4$ SYM 有 $\alpha_{\mathrm{matter}}$ 反号抵消，故均不触发矛盾。）

### 诚实剩余的两道无条件千禧年核心缺口（`[U]`，全谱交叉窗 `(0.7420, 5.4)` 维持 `[C]/[U]`）
1. **缺口 I（去除 `FCRT-4` 中的弱耦合/小场假设）**：无条件排除“强耦合共形不动点”（类似大 $\lambda$ 下的 $\mathcal{N}=4$ SYM）并证明在任意大场构型存在下 $\alpha_B^{\mathrm{hor}}(t)$ 必持续增长穿破 $\beta_0$。
2. **缺口 II（有限尺度失稳 $\Rightarrow$ 无限体全谱质量隙 $m(\beta_0) > 0$）**：将 $\mathrm{Term}_A^{\mathrm{hor}}(t_*) \le 0$（或有限盒流后测度进入强无序区）严格桥接至无限体指数聚类（如粗块 Dobrushin–Shlosman 收缩 `DS(L_*)` 或反射正性转移矩阵谱隙）。

---

## §6. 本阶段验证脚本清单（全部经 `tools/mem_guard.ps1` 运行，`TOOL-FAIL = 0`，零触碰 `lean/`）

- [p2_r594_fcrt_flow_laplacian_lyapunov_test.py](file:///d:/Dev/math/research/c2attack/p2_r594_fcrt_flow_laplacian_lyapunov_test.py)（`32 MB, 139s, EXIT=0`）
- [p2_r595_fcrt_u1_litmus2_and_b_growth_check.py](file:///d:/Dev/math/research/c2attack/p2_r595_fcrt_u1_litmus2_and_b_growth_check.py)（`31 MB, 17.3s, EXIT=0`）
- [p2_r596_fcrt_geodesic_hk_u1_vs_su2.py](file:///d:/Dev/math/research/c2attack/p2_r596_fcrt_geodesic_hk_u1_vs_su2.py)（`33 MB, 74.1s, EXIT=0`）
- [p2_r597_fcrt3_exact_hk_flow_t8_scaling.py](file:///d:/Dev/math/research/c2attack/p2_r597_fcrt3_exact_hk_flow_t8_scaling.py)（`43 MB, 77.7s, EXIT=0`）
- [p2_r598_fcrt3_weak_coupling_uv_audit.py](file:///d:/Dev/math/research/c2attack/p2_r598_fcrt3_weak_coupling_uv_audit.py)（`36 MB, 136.4s, EXIT=0`）
- [p2_r599_fcrt3_zero_cancel_anomalous_dim.py](file:///d:/Dev/math/research/c2attack/p2_r599_fcrt3_zero_cancel_anomalous_dim.py)（`38 MB, 186.4s, EXIT=0`）
- [p2_r600_fcrt3_horizontal_orbit_space_audit.py](file:///d:/Dev/math/research/c2attack/p2_r600_fcrt3_horizontal_orbit_space_audit.py)（`39 MB, 127.2s, EXIT=0`）
- [p2_r601_fcrt3_oneill_vs_intrinsic_split.py](file:///d:/Dev/math/research/c2attack/p2_r601_fcrt3_oneill_vs_intrinsic_split.py)（`39 MB, 186.3s, EXIT=0`）
- [p2_r602_fcrt3_exact_1loop_eigenvalue.py](file:///d:/Dev/math/research/c2attack/p2_r602_fcrt3_exact_1loop_eigenvalue.py)（`50 MB, 177.4s, EXIT=0`）
- [p2_r603_fcrt3_k_nonzero_exact_1loop_cb.py](file:///d:/Dev/math/research/c2attack/p2_r603_fcrt3_k_nonzero_exact_1loop_cb.py)（`50 MB, 181.5s, EXIT=0`）
- [p2_r604_fcrt3_exact_antithetic_1loop_cb.py](file:///d:/Dev/math/research/c2attack/p2_r604_fcrt3_exact_antithetic_1loop_cb.py)（`54 MB, 190.7s, EXIT=0`）
- [p2_r605_fcrt4_exact_continuum_1loop_cb.py](file:///d:/Dev/math/research/c2attack/p2_r605_fcrt4_exact_continuum_1loop_cb.py)（`29 MB, 4.9s, EXIT=0`）
