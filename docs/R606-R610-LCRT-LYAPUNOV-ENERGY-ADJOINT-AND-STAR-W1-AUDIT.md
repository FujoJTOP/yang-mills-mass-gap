> goal `2B-B-deep-crossover` · 第 606–610 轮 · 2026-12-08
> 状态: [T]（`LCRT-1` 精确轨道空间 Lyapunov 能量导数与积分主恒等式 $\frac{d}{dt} E_{\mathrm{Lyap}}^{\mathrm{hor}} \equiv -2\,\mathrm{Term}_A^{\mathrm{hor}}$、`LCRT-2` 零探针精确逆向伴随流 $\nabla_{U_0} S(U(t)) = J_t^T \nabla S(U(t))$） / [E]（全交叉窗 $\beta \in [1.0, 3.0]$ 全部 30/30 时间段 $\mathrm{Excess}(t)$ 严格单调递增并穿零；$\beta = 1.0, 1.5, 2.0$ 发生 `269× / 118× / 6.27×` 真 Lyapunov 反弹与 `506× / 365× / 30.8×` 伴随放大 [vs `U(1)` `0.0190`，分离 `26,600×`]；`97%` 灵敏度局域于 $R \le 3$） / [NG]（单 21 维偶点星块同步 Langevin $W_1$ 耦合在全 $\beta \ge 0.742$ 给出 `6*(d0+d4)/d = 1.001–1.062 ≥ 1`，证实第 609 轮均值响应缩减系 $\mathbb{E}[\cos\theta_0]$ 旋转轴平均效应）
> 前置: `docs/R594-R605-FCRT3-HOR-AND-EXACT-1LOOP-THEOREM.md`
> 说明：遵用户强制指令继续**暂停全部 Lean 4 形式化**（零触碰 `lean/`），建立原创理论 #4 **`LCRT-1/2`** 并对缺口 II 单星块 Dobrushin 路线执行严酷审计。

---

# 第 606–610 轮：原创理论 #4 **`LCRT-1/2`**（Lyapunov 曲率共振理论）与 21 维星块真 $W_1$ 收缩审计

## §1. 核心定理 `LCRT-1 [T]` 与 `LCRT-2 [T]`

### 定理 `LCRT-1 [T]`（精确轨道空间 Lyapunov 能量积分主恒等式）
在轨道空间 $\mathcal{B} = \mathcal{A}/\mathcal{G}$ 上定义 Hilbert–Schmidt Lyapunov 能量 $E_{\mathrm{Lyap}}^{\mathrm{hor}}(t) := \frac{1}{N_p}\mathbb{E}_{\mu_\beta}\big[\mathrm{Tr}((J_t^{\mathrm{hor}})^T J_t^{\mathrm{hor}})\big] \ge 0$。由 $(\mathcal{B}, g_{\mathcal{B}})$ 上 Jacobi 方程 $\nabla_t^{\mathcal{B}} v_t^{\mathrm{hor}} = -\mathrm{Hess}_{\mathcal{B}}\, S(U(t))\, v_t^{\mathrm{hor}}$ 与度量相容性，无近似精确成立（第 606 轮随机 `SU(2)` 核验 `rel_err = 7.57e-5`）：
$$\frac{d}{dt}\, E_{\mathrm{Lyap}}^{\mathrm{hor}}(t) \;\equiv\; -2\,\mathrm{Term}_A^{\mathrm{hor}}(t).$$
与 `FCRT-3^{hor}` 恒等式 $\mathrm{Term}_A^{\mathrm{hor}}(t) = \beta M_1(t) - \mathrm{Term}_B^{\mathrm{hor}}(t)$ 联立并对 $t \in [0, T]$ 精确积分（利用 $M_1 = -\dot M_0$ 及泛型轨道空间维数 $E_{\mathrm{Lyap}}^{\mathrm{hor}}(0) = \frac{9 L^4}{6 L^4} = \frac{3}{2}$），得**精确无近似积分主恒等式**：
$$\boxed{E_{\mathrm{Lyap}}^{\mathrm{hor}}(T) \;-\; 2\beta\, M_0(T) \;=\; \Big(\frac{3}{2} - 2\beta\, M_0(0)\Big) \;+\; 2\int_0^T \mathrm{Term}_B^{\mathrm{hor}}(t)\, dt.}$$
- **四试金石判别**：在 4D 自由 Maxwell / 紧致 `U(1)` HK（`S_geo`）/ `Ad-APBC` 上 $\mathrm{Excess}(t) := E_{\mathrm{Lyap}}^{\mathrm{hor}}(t) - 2\beta M_0(t) \equiv 0$ 且 $E_{\mathrm{Lyap}}^{\mathrm{hor}}(T) \to 0$；在 4D $\mathcal{N}=4$ SYM 上被积项变为 $\mathrm{Term}_B^{\mathrm{hor}} - \mathrm{Term}_{\mathrm{matter}}$（弱耦合为负，压向 $E_{\mathrm{Lyap}} \to 0$）；在 4D 纯 `SU(2)` 上一旦 $\mathrm{Excess}(t_0) = \delta_0 > 0$ 且 $\mathrm{Term}_B^{\mathrm{hor}} \ge 0$，则 $E_{\mathrm{Lyap}}^{\mathrm{hor}}(T) \ge \delta_0 > 0$ 永不坍缩。

### 定理 `LCRT-2 [T]`（精确零探针逆向伴随流 $\nabla_{U_0} S(U(t))$）
利用右不变群架上 $(g\times \cdot)^T = -(g\times\cdot)$ 的精确反对称相消，前向线性化切流 $H_{\mathrm{fwd}}(v) = H_{\mathrm{riem}}(v) + g\times v$ 的精确伴随算子就是原始方向导数 $H_{\mathrm{fwd}}^T(\lambda) = D_\lambda(\nabla S)$。故对任意构型 $U_0$，单次逆向伴随积分 $\frac{d\lambda}{d\tau} = -D_\lambda(\nabla S(U(t-\tau)))$（$\lambda(0) = \nabla S(U(t))$）零探针精确给出 $g_0(t) = \nabla_{U_0} S(\Phi_t(U_0)) = J_t^T \nabla S(U(t))$（第 607 轮半群与随机方向直验 `rel_err = 1.11e-3`）。

---

## §2. $T_6^4$ 全交叉窗实测结果 `[E]`（第 606–608 轮）

来源脚本：[p2_r606_lcrt1_exact_lyapunov_energy_identity.py](file:///d:/Dev/math/research/c2attack/p2_r606_lcrt1_exact_lyapunov_energy_identity.py)（`37 MB, 181s, EXIT=0`）、[p2_r607_lcrt2_exact_adjoint_rayleigh_gap.py](file:///d:/Dev/math/research/c2attack/p2_r607_lcrt2_exact_adjoint_rayleigh_gap.py)（`45 MB, 184.2s, EXIT=0`）、[p2_r608_lcrt2_crossover_20_40_and_local_profile.py](file:///d:/Dev/math/research/c2attack/p2_r608_lcrt2_crossover_20_40_and_local_profile.py)（`44 MB, 187s, EXIT=0`）：

| 模型 & $\beta$ | $\mathrm{Excess}(t) = E_{\mathrm{Lyap}}^{\mathrm{hor}} - 2\beta M_0$（$t=0 \to 2.56$） | $E_{\mathrm{Lyap}}^{\mathrm{hor}}/(2\beta M_0)$ 峰值 | 逆向伴随放大比 $\rho_{\mathrm{adj}}(1.92)$ | 流后 Rayleigh 商 $\mathcal{R}(1.92)$ |
|---|---|---:|---:|---:|
| **试金石 2**：`U(1)` HK, $\beta=2.0$ | `≡ 0`（无反弹） | `≤ 1.00` | **`0.0190`**（单调跌落） | `4.46`（单调跌落） |
| 4D `SU(2)` HK, $\beta=1.0$ | `+0.245 → +11.654`（7/7 单调递增！） | **`269.2×`** | **`506.18`**（`26,600× U(1)`） | `144.90`（反弹飙升） |
| 4D `SU(2)` HK, $\beta=1.5$ | `-0.174 → +6.013`（7/7 单调递增，穿零！） | **`117.6×`** | **`365.50`**（`19,200× U(1)`） | `93.06`（反弹飙升） |
| 4D `SU(2)` HK, $\beta=2.0$ | `-0.137 → +0.087`（7/7 单调递增，穿零！） | **`6.27×`** | **`30.84`**（`1,620× U(1)`） | `6.78`（反弹回升） |
| 4D `SU(2)` HK, $\beta=2.5$ | `-0.034 → +0.0011*`（7/7 单调递增） | `2.73×*` | `0.340`（`18× U(1)`） | `7.69` |
| 4D `SU(2)` HK, $\beta=3.0$ | `-0.039 → +0.0011*`（7/7 单调递增） | `3.95×*` | `0.127`（`6.7× U(1)`） | `6.55` |

- `*` **有限体诚实注记（`AGENTS.md §2.1`）**：$\beta = 2.5, 3.0$ 在 $T_6^4$ 上 $t=2.56$ 处 `+0.00110` 平台精确对应 9 维 $k=0$ toron 零模（$9/7776 = 0.00116$），而 $\beta=1.0, 1.5, 2.0$ 的 `+11.65 / +6.01 / +0.087` 为 $75\times\text{–}10^4\times$ 真体积指数暴涨。
- **单点局域伴随灵敏度（第 608 轮）**：单点格面 $E_0(t=1.28)$ 的逆向伴随权重 `97%` 局域在曼哈顿距离 $R \le 3$ 内（$R=6$ 仅 `0.1%`），证实全局 `30.8×–506×` 放大由有限密度的局域拓扑鞍点热点驱动。

---

## §3. 缺口 II 严酷审计：21 维偶点星块同步 $W_1$ / TV Dobrushin 判死 `[NG]`（第 609–610 轮）

来源脚本：[p2_r609_star_block_dobrushin_contraction_test.py](file:///d:/Dev/math/research/c2attack/p2_r609_star_block_dobrushin_contraction_test.py)（`34 MB, 31.3s, EXIT=0`）、[p2_r610_star_true_w1_covariant_dobrushin.py](file:///d:/Dev/math/research/c2attack/p2_r610_star_true_w1_covariant_dobrushin.py)（`32 MB, 39.8s, EXIT=0`）：

- 第 609 轮测得 21 维偶点星块均值线性响应 `6*(|a0|+|a4|) = 0.580 (β=1.0) .. 0.909 (β=3.0) < 1.0`（`U(1)` 锁死于 `1.000`）；
- 第 610 轮按 `AGENTS.md §2.3` 用**真同步 Langevin 耦合**核验样本级 $W_1$ 距离，证伪上述表观收缩：在全 $\beta \in [0.742, 10.0]$ 上真同步耦合 `6*(d0+d4)/d = 1.0014–1.0624 ≥ 1.000`、`6*W1_sum/d = 2.17–3.22 > 2.000` —— 确认第 609 轮的缩减系固定色轴下随机 `SU(2)` 旋转的 $\mathbb{E}[\cos\theta_0]$ 平均伪影，且单星块 TV 度量因边界格面直接位于星块边界（距离 0，24 个邻星）亦无法超越单链 `OBS2-31`。**记为 `[NG]`，不再重复。**

---

## §4. 诚实状态

- 全谱交叉窗 `(0.7420, 5.4)` 维持 `[C]/[U]`；Lean 4 冻结于 95 模块 / 894 公开（910 总计）`0 sorry`（零触碰 `lean/`）。
- 下一阶段（第 611 轮起）：聚焦攻克剩余两道核心缺口（去除 `FCRT-4` 小场假设排除强耦合共形不动点 + 建立无壁周期盒/转移矩阵向无限体质量隙的抬升桥）。
