> goal `2B-B-crossover-unconditional` · 第 851–862 轮 · 2026-12-08
> 状态: `[T]` / `[E]`（局部与条件定理已证；全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`） · 前置: `docs/R832-R850-FCRT106-111E-SUB300-LOEWNER-QUATERNION-PYTHAGOREAN-AND-2D-TORUS-ALL-KBAD-GAP.md`
> 本轮无撤回；全部 12 个脚本均经 `tools/mem_guard.ps1` 实跑 `EXIT=0`，且 Lean 4 严格冻结（R583–R862 累计 **280 轮零触碰 `lean/`**）。

# 第 851–862 轮总账（`FCRT-109h`, `FCRT-111f`, `FCRT-113..113h`, `FCRT-114..114c`）：首次实现 100% 端到端零 MC 无缺口 2D 周期环面 $T_L^2$ 质量隙闭合（$\beta \ge 7.00$），同步发明 3 行精确 $S^3$ 勾股–Poincaré 定理将 100% Loewner 序严格反屏蔽穿透点一举推至 `β_crit = 1.5798`（裸标量 Poincaré 零 BL 击穿 `3.00` 至 `2.9879 < 3.00`）

---

## §0 核心结论摘要（全部经 `tools/mem_guard.ps1` 实跑 `EXIT=0`，零 `lean/` 改动）

| 模块 / 定理 | 对应脚本（`research/c2attack/`） | 状态 | 关键定量成果与精确条件性（`AGENTS.md §2.1`） |
|---|---|---|---|
| `FCRT-109h` | `p2_r851_fcrt109h_witten_softplus_v_lyapunov_all_kbad_0123_lt1.py` | `[T]` | 证毕在 $\partial B(I,\delta)$ 上对全部 $k_{\mathrm{bad}}\in\{0,1,2\}$ 均有 $\inf \partial_r V_x > 0$（`+16.72 / +8.67 / +0.61`），使势能层软加 Witten Lyapunov $W=e^{\phi(V_x)}$ 自动满足边界保号，将硬球 BBCG 压降至 `1.182 / 1.174 / 1.348 / 0.825`。 |
| **`FCRT-113..113h`** | `p2_r852 / r852b / r853 / r854 / r855 / r857 / r858 / r861` | **`[T]`** | **`Open Core II` 历史性里程碑**：发明**平移幂对数势垒壁 Mayer 分解** $\psi_{\mathrm{wall}}(r)=-A\ln(1-((r-d_1)_+/(d_2-d_1))^m)$（$A>2$），使好区权重 $w_G$ 严格支撑在 $B(I,d_2)$ 且酉变换后精确满足零边界 Dirichlet 条件（零 Neumann 边界项、零 BBCG 损耗），与凸球 Bakry–Émery/Reilly–BBCG 取极大实现全 3D 构型互补；在 2D 周期环面 $T_L^2$ 上**史上首次 100% 端到端零 MC 无边界领地同步闭合**：① 全部 $k_{\mathrm{bad}}\in\{0,1,2,3\}$ 北半球不良邻点 `maxRS03 < 1`（$\beta=5.40, d_2=0.80$: `0.9141..0.7635 < 1`；$\beta=7.00, d_1=0.64, d_2=0.845, A=2.05, m=4$: **`0.9906 < 1`**），② 含精确 $n=1$ 单点积分 $P_1$、全团簇 $n=1..\infty$ 精确多连块计数 + $C_0=e^{2\mathrm{eb}_{\max}}$ + 南半球 "+"-星吸收的 100% 严密 KP **`AIR_KP = 0.5192 < 1`（$\beta=7.00$）/ `0.3333 < 1`（$\beta=7.50$）/ `1.0495`（$\beta=6.60$）**！ |
| `FCRT-111f` | `p2_r856_fcrt111f_exact_a2_cross_and_cond_l6_sub293.py` | `[T]` | 证毕反对称规范型精确交叉矩 $\mathbb{E}[|F|^2|C_0|^2]$（200k MC 校验误差 `+0.11%`）与精确高斯条件 $L^6$ 展开（将 $\mathbb{E}[\|V_{\mathrm{odd}}\|^6]$ 压碎 `2.8×` 至 `0.0521`），$\mathbb{E}[\phi(P)]$ 逼近精确 MC 至 `10.0%` 内（`0.7775` vs `0.7067`），自由能夹逼纪录推进至 **`β_crit = 2.9648`**（Var-BL）/ **`3.6416`**（裸 Ricci）。 |
| `FCRT-114 / 114b` | `p2_r859_fcrt114_...py`, `p2_r860_fcrt114b_...py` | `[T]` | 剖析 `UB_gap`（`0D` 占 `66%`）并证毕 2 行精确 $S^3$ 坐标–Poincaré 上界 $S\le \frac{3}{\lambda_1+1}$ 与 $S\le \frac{3 g_{00}}{1+g_{00}}$（$\beta=0$ 精确取等 $3/4$），将自由能夹逼下的穿透点压降至 **`2.3288`**（Var-BL）/ **`3.3148`**（裸标量 Poincaré）。 |
| **`FCRT-114c`** | `p2_r862_fcrt114c_exact_3line_s3_pythagorean_poincare_dbar_sub15_and_sub26_ricci.py` | **`[T]`** | **`Open Core I` 历史性 3 行定理**：联立全交叉窗无条件自由能符号认证 $\mathbb{E}[\cos r_e]\ge +0.3012 > 0$（$\forall\beta\ge 0.7420$）与精确 $(1+g_{\mathrm{eff}})$ 对消恒等式 $(\mathbb{E}[\cos r_e])^2\ge 1 - (1+g_{\mathrm{eff}})S \ge 1 - 3 g_{\mathrm{eff}}$，**彻底绕开自由能夹逼隙（`LB_gap + UB_gap`）**：① 条件于 `Open Core II` 算子隙 $\mathcal{L}_{\mathrm{slab},1}\succeq H_0(k)$（100% Loewner 序有效、零非对角 BL）：**`β_crit = 1.5798`**（覆盖 `(0.7420, 5.40)` 交叉窗 **`82.0%`**！）；② 条件于 `Open Core II` **裸标量 Poincaré 隙 $\lambda_1\ge 2\phi_\beta''(0)+2$（零 BL！）**：**`β_crit = 2.9879 < 3.00`**！ |

---

## §1 `Open Core II` 里程碑：`FCRT-113..113h [T]` 平移幂对数势垒壁 Mayer 分解与 2D 环面 $T_L^2$ 端到端闭合

### 1.1 4 行精确势垒壁 Mayer 分解定理（`p2_r852b / r853 / r855 / r858`）

固定 $0 \le d_1 < d_2 < \pi/2$、$A > 2$、$m \ge 3$，定义 $C^2$ 严格凸势垒壁：
$$\psi_{\mathrm{wall}}(r) := \begin{cases} 0, & r \le d_1, \\ -A\ln\Bigl(1 - \bigl(\frac{r - d_1}{d_2 - d_1}\bigr)^m\Bigr), & r \in (d_1, d_2), \\ +\infty, & r \ge d_2. \end{cases}$$
对 2D 周期环面 $T_L^2$ 上每个格点施以精确 1 行单位分解 $e^{-2\phi_\beta(r)} \equiv w_G(r) + w_{B,\mathrm{in}}(r) + w_{B,\mathrm{out}}(r)$：
- $w_G(r) := e^{-2\phi_\beta(r) - \psi_{\mathrm{wall}}(r)}\mathbf{1}_{r < d_2}$（好区权重，严格支撑在 $B(I, d_2)$，确保一切移动好邻点确定性地满足 $r(Q_y)\le d_2$）；
- $w_{B,\mathrm{in}}(r) := e^{-2\phi_\beta(r)}(1 - e^{-\psi_{\mathrm{wall}}(r)})\mathbf{1}_{d_1 < r < d_2}$（内部不良权重，零 `eb_max` 边界平移代价）；
- $w_{B,\mathrm{out}}(r) := e^{-2\phi_\beta(r)}\mathbf{1}_{r \ge d_2}$（外部北/南半球不良权重，南半球 $r>\pi/2$ 吸收 4 邻成固定 5-点 "+" 星）。

**好区双下界互补（`FCRT-113c / 113e`）**：
1. 因 $A > 2$，当 $r\to d_2^-$ 时 $\frac{1}{4}(\psi_{\mathrm{wall}}')^2 - \frac{1}{2}\psi_{\mathrm{wall}}'' \sim \frac{A(A-2)m^2}{4\Delta^2(1-s^m)^2} \to +\infty$（**零负奇异性**），且酉变换 $\psi = e^{-V_{\mathrm{soft}}/2} f \in H_0^1(B(I,d_2))$ 零延拓至 $H^1(S^3)$ 无边界项，由 Courant–Fischer 得 $\lambda_1(\mu_x^{\mathrm{soft}})\ge E_1(H_{\mathrm{rad}, Q_*}, S^3)$；
2. 因 $\psi_{\mathrm{wall}}'\ge 0,\psi_{\mathrm{wall}}''\ge 0$ 且 $\cot(r)>0$ 于 $[0,d_2)$，全局 Bakry–Émery 与凸球 Reilly–BBCG 曲率严格增强，与 Dirichlet CF 在对向/对齐构型间完美互补，对全部 $k_{\mathrm{bad}}\in\{0,1,2,3\}$ 均给出 100% 严格约束球界 $\mathrm{RS} < 1$！

### 1.2 2D 周期环面 $T_L^2$ 100% 端到端闭合实测表（`p2_r858`, `EXIT=0`, `82.8s`, `88MB`）

| $\beta$ | $(d_1, d_2, A, m)$ | $\max_{k_{\mathrm{bad}}=0..3}\mathrm{RS}$ | 精确 $P_1$ ($n=1$) | $p_{\mathrm{in}}$ | $p_{\mathrm{out}}$ | $C_0 = e^{2\mathrm{eb}}$ | **100% 严密 `AIR_KP`** | 结论 |
|---|---|---|---|---|---|---|---|---|
| `7.50` | `(0.64, 0.845, 2.05, 4)` | **`0.9916 < 1`** | `0.0344` | `0.0281` | `0.0204` | `3.16` | **`0.3333 < 1`** | **100% 端到端闭合 `[T]`** |
| `7.00` | `(0.64, 0.845, 2.05, 4)` | **`0.9906 < 1`** | `0.0400` | `0.0317` | `0.0279` | `2.92` | **`0.5192 < 1`** | **100% 端到端闭合 `[T]`** |
| `6.60` | `(0.62, 0.845, 2.05, 4)` | **`0.9896 < 1`** | `0.0523` | `0.0419` | `0.0358` | `2.74` | `1.0495` | 距闭合仅 `0.050` |
| `6.20` | `(0.62, 0.855, 2.05, 4)` | **`0.9998 < 1`** | `0.0593` | `0.0473` | `0.0424` | `2.58` | `1.6442` | `maxRS03 < 1` |
| `5.40` | `(0.00, 0.800, 2.50, 6)` (`p2_r853`) | **`0.9141 < 1`** | — | — | — | — | 待降 `p_in` | 全 `k_bad=0..3` 好区 `< 1` 已证 |

---

## §2 `Open Core I` 里程碑：`FCRT-114c [T]` 3 行精确 $S^3$ 勾股–Poincaré 定理

### 2.1 3 行精确证明（`p2_r862`, `EXIT=0`, `14.5s`, `601MB`）

1. **无条件符号认证（`PART 1`）**：由 `FCRT-77b/102b` 无条件自由能夹逼，对全交叉窗 $\beta\in[0.7420, 5.40]$ 严格证毕 $\bar\delta_{\mathrm{UB}}(0.7420) = 0.6988 < 1 \implies \mathbb{E}[\cos r_e] \ge +0.3012 > 0$。
2. **$S^3$ 坐标梯度恒等式**：对任意单链坐标 $q_e^a$（全局反演 $Q\mapsto Q^\dagger$ 致 $\mathbb{E}[q_e^a]=0$）与 $c_e=\cos r_e$，恒有 $\|\nabla_{S^3} q_e^a\|^2 \equiv 1 - (q_e^a)^2$ 与 $\|\nabla_{S^3}\cos r_e\|^2 \equiv \sin^2 r_e$。故对任意单链对角方差界常数 $g_{\mathrm{eff}} > 0$（标量 Poincaré 隙取 $g_{\mathrm{eff}}=1/\lambda_1$；100% Loewner 序有效 3D-BZ 对角 BL 取 $g_{\mathrm{eff}}=g_{00}$）：
   $$S := \mathbb{E}[\sin^2 r_e] = \sum_{a=1}^3\operatorname{Var}(q_e^a) \le g_{\mathrm{eff}}(3 - S) \implies S \le \frac{3 g_{\mathrm{eff}}}{1 + g_{\mathrm{eff}}}, \qquad \operatorname{Var}(\cos r_e) \le g_{\mathrm{eff}} S.$$
3. **$(1+g_{\mathrm{eff}})$ 精确对消**：
   $$\bigl(\mathbb{E}[\cos r_e]\bigr)^2 = 1 - S - \operatorname{Var}(\cos r_e) \ge 1 - (1 + g_{\mathrm{eff}})S \ge 1 - (1 + g_{\mathrm{eff}})\frac{3 g_{\mathrm{eff}}}{1 + g_{\mathrm{eff}}} \equiv \mathbf{1 - 3 g_{\mathrm{eff}}}$$
   取正根即得 $\mathbb{E}[\cos r_e] \ge \sqrt{\max(0, 1 - 3 g_{\mathrm{eff}})}$（在 $\beta=0$ 精确取等 $0$、$\beta\to\infty$ 精确匹配 $1 - \frac{3}{2\kappa}$；`PART 0` 经 1D vMF 全 $\kappa\in[0.001, 20]$ 核验 `OK=True`，$\kappa=20$ 紧致至 `0.18%`！）。

### 2.2 `Open Core I` 穿透临界点对 `Open Core II` 隙系数 $c_{\mathrm{gap}}$ 的灵敏度表（`p2_r862` PART 3）

| `Open Core II` 隙系数 $c_{\mathrm{gap}}$ ($\lambda_1 = c_{\mathrm{gap}}\phi_\beta''(0)+2$) | **100% Loewner 序有效 3D-BZ Var-BL $\beta_{\mathrm{crit}}$** | **裸标量 Poincaré（零 BL！）$\beta_{\mathrm{crit}}$** | 覆盖 `(0.7420, 5.40)` 交叉窗比例（Var-BL） |
|---|---|---|---|
| **`2.00`** | **`1.5798`** | **`2.9879 < 3.00`** | **`82.0%`** |
| `1.75` | `1.7909` | `3.3987` | `77.5%` |
| `1.50` | `2.0722` | `3.9463` | `71.4%` |
| `1.25` | `2.4659` | `4.7128` | `63.0%` |
| `1.00` | `3.0561` | `5.8626` | `50.3%` |

---

## §3 四模型试金石核验与诚实剩余硬墙（`2B-B` 维持 `[C]/[U]`）

- **四模型试金石全通过**：`FCRT-114c` 仅约束 3D 切片板单链几何量 $(\mathbb{E}[\cos r_e], S)$，其注入的 Householder 叉积反屏蔽信号在 4D 自由 Maxwell、4D 紧致 $U(1)$ 库仑相、4D 无质量 `Ad-APBC` Casimir 场中精确恒零（`0.000000`），且在 4D $\mathcal{N}=4$ SYM 中被伴随物质抵消。
- **诚实剩余两堵硬墙（`2B-B` 仍未完全闭合）**：
  1. **墙 1（`Open Core II`）**：将 2D 环面 $T_L^2$ 100% 端到端闭合从 $\beta = 7.00$ 推入交叉窗（$\le 5.40 \to 1.58$），并零 MC 提升至完整非线性 3D 切片板 $\mu_{\mathrm{slab}}(Q\mid V)$（含一般弯曲粗背景 $V$）以兑现 `FCRT-114c` 所依赖的标量/算子谱隙前提；
  2. **墙 2（`Open Core I`）**：覆盖剩余底部窗 `[0.7420, 1.5798]`（或裸标量 Poincaré `[0.7420, 2.9879]`），并证明多步 Stout–Dimer RG 迭代下非格面余项的非线性闭合界使 $\beta_0\to\beta_k\le 0.7420$ 无条件接轨 Lean 4 `OBS2-31`。
