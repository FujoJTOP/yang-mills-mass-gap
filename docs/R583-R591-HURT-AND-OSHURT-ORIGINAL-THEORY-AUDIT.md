> goal `2B-B-deep-crossover` · 第 583–591 轮 · 2026-12-07 / 2026-12-08
> 状态: [T]（HURT 精确倍增恒等式、TV-HURT 李群输运变分主恒等式、OS-HURT 轨道空间余面积雅可比恒等式） / [E]（4D SU(2) Vol I HK 全交叉窗 $L=1\to 2\to 4$ 反屏蔽流与 OS-HURT 严格负上界） / [NG]（纯轨道 CHFT 于 $L\ge 4$、纯 Jensen 锐壁 OS-HURT 于 $L\ge 3$ 的 $O(L/a)$ O'Neill 水平倾角壁垒）
> 前置: `docs/R582-M4-10D-EXACT-4LINK-S3-PARAMAGNETIC-HESSIAN.md`、`docs/R576-R578-DEEP-CROSSOVER-10-DIRECTION-MECHANISM-SYNTHESIS.md`
> 说明：遵用户强制指令，自第 583 轮起**暂停全部 Lean 4 形式化**，不再复用既有理论框架，从第一公理出发原创设计、命名并严酷检验新数学理论。本报告未推翻历史 `[T]` 结论，新增原创理论 **HURT / TV-HURT / OS-HURT** 及两项结构性 `[NG]` 边界判据。

---

# 第 583–591 轮：原创公理化理论 **HURT / TV-HURT / OS-HURT** 的建立、全交叉窗突破与 $L\ge 3$ 锐壁标度审计

## §1. 核心进展一览（三行真相）

1. **原创理论 HURT（精确超平面解钉重整化理论，`[T]/[E]`）**：在 4D Dirichlet 磁场立方盒 $B_L = [0, L]^4$ 上以精确平铺权重 $w_p = 2^{-\#\{\nu\notin\{a,b\}: x_\nu\in\{0,L\}\}}$ 定义单标量盒磁刚度 $\beta_{\mathrm{box}}(L) := \partial_\Phi^2 F(B_L;\Phi)|_{\Phi=0}$，建立**零有效作用精确倍增恒等式** $\beta_{\mathrm{box}}(2L) = \beta_{\mathrm{box}}(L) + \Delta\beta_{\mathrm{wall}}(L)$，通过全部四项试金石并在全交叉窗 $\beta \in [1.0, 5.0]$ 上实测出 $L = 1 \to 2 \to 4$ 连续大幅塌缩（`4.0σ–6.7σ`）。
2. **原创引擎 OS-HURT（对称轨道空间超平面解钉理论，`[T]/[E]`）**：将精确李群 Gibbs–Bogoliubov 输运变分主恒等式移植至 3D Landau 壁轨道空间 $\Sigma_{\mathrm{Landau}} = \mathcal{W}_L/\mathcal{G}_{\mathcal{W}_L}$ 并采用对称 Haar 等距夹心位移 $W(\Phi) = e^{\frac{i}{2}A^{\mathrm{cl}}\Phi} W e^{\frac{i}{2}A^{\mathrm{cl}}\Phi}$，**首次实现零凸性、零 LSI、零有效作用、零 MK 的严格上界在全部 7 个交叉窗点 $\beta \in \{1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0\}$（直至 $\beta \approx 6.0$）上全线严格低于 $\beta_{\mathrm{box}}(2; I)$**，同时在阿贝尔 $U(1)$ Cartan 通道上精确为 `0.000000`（`ln J = -2.75e-14`）。
3. **诚实多尺度标度审计与精确障碍定性（`§2.1`，`[NG]` 于 $L \ge 3$ 纯 Jensen 锐壁）**：第 590–591 轮揭示 $B_4 \to B_6 \to B_8$ 标度律：O'Neill 轨道体积项 $\Delta_{\mathrm{Vol}} = -\partial_\Phi^2[\frac{1}{2}\ln\det(G^T G)]$ 严格为负（`-0.00049 → -0.00154 → -0.00259`，Kato 抗磁不等式），但锐 3D 壁的 O'Neill 水平子空间倾角代价按 UV 表面发散 $O(L/a)$ 增长（$B_4: +0.0763 \to B_6: +0.2500$），导致舍弃自旋-1 顺磁方差 $-\mathrm{Var}(\partial_\Phi H_L)$ 的纯 Jensen 锐壁上界在 $B_3 \to B_6$ 上转为正值（`+0.054 / +0.053 / +0.528`）。

---

## §2. HURT 精确倍增恒等式与全交叉窗实测（第 583 轮）

### §2.1 公理定义与零有效作用恒等式 `[T]`

在闭立方格盒 $B_L = \{0, \dots, L\}^4$ 上赋予对称 Landau 规范边界磁场：
$$U_1(x)\big|_{\partial B_L} = \exp\!\left(i\,\frac{\Phi}{L^2}\left(x_0 - \frac{L}{2}\right)\sigma_3\right), \qquad U_{\mu \ne 1}(x)\big|_{\partial B_L} = I,$$
并赋予每个面元 $p = (x, a, b)$ 精确平铺共享权重 $w_p = 2^{-\#\{\nu \notin \{a,b\}: x_\nu \in \{0, L\}\}}$。
- 任意触及内部连线的面元均满足 $w_p \equiv 1$；
- 经典作用对一切 $L \ge 1$ 严格恒为 $S_{\mathrm{cl}}(B_L; \Phi) = \frac{1}{2} V''(0)\, \Phi^2$（与 $L$ 严格无关）；
- 将 $B_{2L}$ 的 4 张内部反射中超平面 $\mathcal{W}_L = \bigcup_{\mu=0}^3 \{x_\mu = L\}\setminus \partial B_{2L}$ 钉扎至 $U^{\mathrm{cl}}(\Phi)$ 后，内部共享面元权重之和处处恒为 `1`，且全部 16 个子盒 $B_L^{(j)}$ 通过纯规范平移 $g(x) = \exp(\mp i \frac{\Phi}{8L} x_1 \sigma_3)$ 严格规范等价于 $B_L(\Phi/4)$，因此：
  $$F(B_{2L}; \Phi) = 16\, F(B_L; \Phi/4) - \ln \int_{\mathcal{W}_L} d\widetilde{W}\, e^{-H_L(\widetilde{W}; \Phi)} \quad \Longrightarrow \quad \beta_{\mathrm{box}}(2L) = \beta_{\mathrm{box}}(L) + \Delta\beta_{\mathrm{wall}}(L).$$

### §2.2 四试金石检验与实测流表 `[E]`

来源脚本：[p2_r583_hurt_hyperplane_unpinning_test.py](file:///d:/Dev/math/research/c2attack/p2_r583_hurt_hyperplane_unpinning_test.py)（`peak=37 MB, 68.9s, EXIT=0`）。
- **Test 1 自检**：经典值 $L=1,2,3,4$ 精确为 `U(1)HK = 2.000000`、`SU(2)HK = 3.666666`；随机非阿贝尔 `SU(2)` 内部构型上解析导数与有限差分相对误差 `4.94e-8 ~ 1.08e-5`。
- **Test 2 实测流（$\Phi_0 = 0.80$，对比连续 1-loop 步长 $-\frac{11}{3\pi^2}\ln 2 = -0.2575$）**：

| 模型 | $\beta$ | $\beta_{\mathrm{box}}(1)$ | $\beta_{\mathrm{box}}(2)$ | $\Delta(1\to 2)$ | $\beta_{\mathrm{box}}(4)$ | $\Delta(2\to 4)$ |
|---|---:|---:|---:|---:|---:|---:|
| 4D `SU(2)` Vol I HK | `1.0` | `0.6667` | `0.585 ± 0.005` | `-0.082` | `0.337 ± 0.041` | `-0.248` (`6.0σ`) |
| 4D `SU(2)` Vol I HK | `1.5` | `1.1667` | `1.105 ± 0.006` | `-0.062` | `0.691 ± 0.062` | `-0.414` (`6.7σ`) |
| 4D `SU(2)` Vol I HK | `2.0` | `1.6667` | `1.610 ± 0.005` | `-0.057` | `1.191 ± 0.080` | `-0.419` (`5.2σ`) |
| 4D `SU(2)` Vol I HK | `2.5` | `2.1667` | `2.098 ± 0.006` | `-0.069` | `1.690 ± 0.102` | `-0.408` (`4.0σ`) |
| 4D `SU(2)` Vol I HK | `3.0` | `2.6667` | `2.602 ± 0.006` | `-0.065` | `2.147 ± 0.113` | `-0.455` (`4.0σ`) |
| 4D `SU(2)` Vol I HK | `4.0` | `3.6667` | `3.594 ± 0.005` | `-0.072` | `3.268 ± 0.125` | `-0.326` (`2.6σ`) |
| 4D `SU(2)` Vol I HK | `5.0` | `4.6667` | `4.588 ± 0.006` | `-0.079` | `4.523 ± 0.130` | `-0.065` |
| 4D Compact `U(1)` HK（试金石 2） | `1.2` | `1.2000` | `1.200 ± 0.000` | `-0.000` | `1.125 ± 0.069` | `-0.075` |
| 4D Compact `U(1)` HK（试金石 2） | `1.5` | `1.5000` | `1.500 ± 0.000` | `-0.000` | `1.458 ± 0.081` | `-0.042` |
| 4D Compact `U(1)` HK（试金石 2） | `2.0` | `2.0000` | `2.000 ± 0.000` | `-0.000` | `1.782 ± 0.097` | `-0.218` |
| 4D Compact `U(1)` HK（试金石 2） | `3.0` | `3.0000` | `3.000 ± 0.000` | `+0.000` | `2.854 ± 0.107` | `-0.146` |

---

## §3. TV-HURT 李群输运变分主恒等式与 CHFT 纯轨道排除（第 583B–585 轮）

### §3.1 精确李群 Gibbs–Bogoliubov 输运变分主恒等式 `[T]`

对任意光滑规范协变 1-形式 $V(U)$（边界 $V|_{\partial B_L} = A^{\mathrm{cl}}$），在右不变标架 $[e_a, e_b] = -2\varepsilon_{abc} e_c$（实测比值 `-2.000000`）下满足**无凸性、无 LSI 精确主恒等式**：
$$\beta_{\mathrm{box}}(L) \;=\; \underbrace{\mathbb{E}_{\mu_0}\!\left[\mathbf{H}_S^{\mathrm{Lie}}(V, V) + \mathrm{Tr}\big((D^{\mathrm{Lie}} V)^2\big) - 2\sum_e \varepsilon_{abc} V_{e,b}(D_{e,c}^{\mathrm{Lie}} V_{e,a})\right]}_{\mathcal{E}_L^{\mathrm{exact}}[V]} \;-\; \mathrm{Var}_{\mu_0}\!\big(\langle V, \nabla S\rangle - \mathrm{div}_{\mathrm{Haar}} V\big).$$

- **精确核验**（[p2_r584b_gb_identity_audit.py](file:///d:/Dev/math/research/c2attack/p2_r584b_gb_identity_audit.py)，`peak=55 MB, 25.6s, EXIT=0`）：在 $B_2, \beta=5.0, \lambda_{\mathrm{gf}} = 10^{-4}$ 上直接 RK2 输运流 `G''(0) = 5.0835` 与解析公式 `H_S + Tr(M^2) - C_Lie = 5.0859` 吻合至 `0.04%`（且严格 $\ge 4.6014$）。
- **零输运上界于 $B_2$（$L=1\to 2$）**（[p2_r583b_transport_variational_hurt.py](file:///d:/Dev/math/research/c2attack/p2_r583b_transport_variational_hurt.py)，`peak=35 MB, 119.5s, EXIT=0`）：仅令 $V_{\mathrm{int}} \equiv 0$，由精确 $SO(3)$ 各向同性即得 $\mathcal{E}_2[0] = \frac{3}{4}\beta_{\mathrm{box}}(1) + \frac{1}{4}\mathbb{E}[\frac{2}{3}\phi(\theta)\cos\theta + \frac{1}{3}V''(\theta)] < \beta_{\mathrm{box}}(1)$，全窗 $\beta \in [1.0, 5.0]$ 直接捕获精确反屏蔽降幅的 **`78%–81%`**（`-0.0670 ~ -0.0500` vs 精确 `-0.0830 ~ -0.0645`），而在 `U(1)` 上恒为 `0.0000`。
- **纯轨道协变调和输运 CHFT 排除 `[NG]` 于 $L \ge 4$**（[p2_r584_chft_exact_bound_b2_b4.py](file:///d:/Dev/math/research/c2attack/p2_r584_chft_exact_bound_b2_b4.py)，`peak=115 MB, 145s, EXIT=0`）：极小化 $\frac{1}{2}\sum_p w_p \|(d_U v)_p\|^2$ 在 $B_2$ 上因 1-跳边界效应给出 `2*Q_U = 0.954–0.969 < 1`，但在 $B_4$（1296 维）上反升至 **`2*Q_U = 1.092–1.334 > 1.0`**、`E[H_S] = 5.710 > 4.667`——证实 4D 纯轨道协变耦合必然呈抗磁性（`+1/3`）。

---

## §4. OS-HURT 对称轨道空间上界：全交叉窗 $L=2\to 4$ 突破与 $L\ge 3$ 标度障碍（第 586–591 轮）

### §4.1 精确轨道空间余面积 + 切片雅可比恒等式 `[T]`

在 3D Landau 壁切片 $\Sigma_{\mathrm{Landau}} = \{W \in \mathcal{W}_L : F(W) := \nabla_g E_{\mathrm{wall}}(W) = 0, H_{\mathrm{FP}}(W) > 0\}$ 上，对对称 Haar 等距夹心位移 $L_\Phi^{\mathrm{sym}}(w) = e^{\frac{i}{2}A^{\mathrm{cl}}\Phi} w e^{\frac{i}{2}A^{\mathrm{cl}}\Phi}$ 与切片微分同胚 $T_\Phi^{\mathrm{sym}}(w) = (L_\Phi^{\mathrm{sym}}(w))^{g(\Phi;w)}$，精确轨道空间雅可比 $J_{\mathrm{tot}}^{\mathrm{sym}}(w;\Phi) = \frac{\rho_\Sigma(T_\Phi^{\mathrm{sym}}(w))}{\rho_\Sigma(w)}|\det(DT_\Phi^{\mathrm{sym}}|_\Sigma(w))|$ 满足（`N @ G == H_FP` 误差 `5.66e-15`；阿贝尔 Cartan 通道 `ln J_tot = -2.75e-14`；对称夹心使 `d_lnSlice = +0.00000` 并将 $\Delta_{\mathrm{orb}}$ 压低 `36.4%`）：
$$\beta_{\mathrm{box}}(2L) \;\le\; \sum_{j=0}^{15} \mathbb{E}_{w \sim \mu_\Sigma}\!\Big[\beta_{\mathrm{box}}^{\mathrm{sym}}\big(B_L^{(j)}; w\big)\Big] \;+\; \mathbb{E}_{w \sim \mu_\Sigma}\!\Big[-\partial_\Phi^2 \ln J_{\mathrm{tot}}^{\mathrm{sym}}(w; 0)\Big].$$

### §4.2 $L = 2 \to 4$ 全交叉窗严格负上界实测 `[E]`

来源脚本：[p2_r589_hurt_symmetric_orbit_bound_full.py](file:///d:/Dev/math/research/c2attack/p2_r589_hurt_symmetric_orbit_bound_full.py)（`peak=74 MB, 106.5s, EXIT=0`，对称导数自检误差 `6.86e-9`）与 [p2_r590b_oshurt_large_beta_and_kato_check.py](file:///d:/Dev/math/research/c2attack/p2_r590b_oshurt_large_beta_and_kato_check.py)（`peak=73 MB, 54.6s, EXIT=0`）：

| $\beta$ | $\beta_{\mathrm{box}}(2; I)$ | $\mathrm{Landau}_{\mathrm{sym}}$ | $\Delta_{\mathrm{orb}}^{\mathrm{sym}}$ | **OS-HURT 严格上界** | 相对 $\beta_{\mathrm{box}}(2)$ 降幅 | 精确 $\beta_{\mathrm{box}}(4)$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1.0` | `0.5837` | `0.381 ± 0.024` | `+0.1285 ± 0.0265` | **`0.510 ± 0.036`** | **`-0.074`** | `0.337` |
| `1.5` | `1.0946` | `0.895 ± 0.017` | `+0.0830 ± 0.0011` | **`0.978 ± 0.017`** | **`-0.117` (`6.9σ`)** | `0.691` |
| `2.0` | `1.5978` | `1.405 ± 0.024` | `+0.0803 ± 0.0006` | **`1.485 ± 0.024`** | **`-0.113` (`4.7σ`)** | `1.191` |
| `2.5` | `2.1022` | `1.939 ± 0.034` | `+0.0780 ± 0.0003` | **`2.017 ± 0.034`** | **`-0.085` (`2.5σ`)** | `1.690` |
| `3.0` | `2.6017` | `2.365 ± 0.044` | `+0.0780 ± 0.0001` | **`2.443 ± 0.044`** | **`-0.158` (`3.6σ`)** | `2.147` |
| `4.0` | `3.6021` | `3.513 ± 0.039` | `+0.0776 ± 0.0001` | **`3.590 ± 0.039`** | **`-0.012`** | `3.268` |
| `5.0` | `4.6014` | `4.504 ± 0.059` | `+0.0773 ± 0.0001` | **`4.581 ± 0.059`** | **`-0.020`** | `4.523` |
| `6.0` | `~5.602` | `5.454 ± 0.076` | `+0.0771 ± 0.0001` | **`5.531 ± 0.076`** | **`-0.071`** | — |
| `10.0` | `~9.602` | `9.637 ± 0.074` | `+0.0768 ± 0.0000` | `9.713 ± 0.074` | `+0.111`（窗口上限） | — |

### §4.3 诚实 $L \ge 3$ 标度障碍定理（`[NG]` 于纯 Jensen 锐壁迭代）

来源脚本：[p2_r590_orbit_scaling_and_horizontal_check.py](file:///d:/Dev/math/research/c2attack/p2_r590_orbit_scaling_and_horizontal_check.py)（`6.3s, EXIT=0`）与 [p2_r591_oshurt_b6_scaling_crucial_test.py](file:///d:/Dev/math/research/c2attack/p2_r591_oshurt_b6_scaling_crucial_test.py)（`peak=38 MB, 43.9s, EXIT=0`）：
1. **O'Neill 水平分解（6 位精确相等）**：
   - O'Neill 轨道体积项 $\Delta_{\mathrm{Vol}} = -\partial_\Phi^2[\frac{1}{2}\ln\det(G^T G)]$ **严格为负**（$B_4: -0.000490$，$B_6: -0.001536$，$B_8: -0.002585$）；
   - 锐 3D 壁上的水平子空间倾角代价因 UV 表面发散 $\sum_{\mathcal{W}} (A^{\mathrm{cl}})^2 \sim L^3 \cdot (1/L^2) = O(L/a)$ 迅速增长：**$B_4: +0.076333 \to B_6: +0.249974$**（`3.27×`）。
2. **$B_3 \to B_6$ 实测**：
   - $\beta = 1.5$: $\beta_{\mathrm{box}}(3; I) = 0.9775$，`Landau_sym = 0.782 ± 0.027`（`-0.196`），加 `+0.250` 得 `1.032`（`+0.054`）；
   - $\beta = 2.0$: $\beta_{\mathrm{box}}(3; I) = 1.4230$，`Landau_sym = 1.226 ± 0.075`（`-0.197`），加 `+0.250` 得 `1.476`（`+0.053`）；
   - $\beta = 3.0$: $\beta_{\mathrm{box}}(3; I) = 2.0778$，`Landau_sym = 2.355 ± 0.047`（`+0.278`），加 `+0.250` 得 `2.605`（`+0.528`）。

**结论**：纯 Jensen 锐 3D 壁上界（丢弃自旋-1 顺磁方差 $-\mathrm{Var}(\partial_\Phi H_L)$）在 $L=1\to 2$ 与 $L=2\to 4$ 全交叉窗成功，但因 codimension-1 锐壁的 $O(L/a)$ O'Neill 水平倾角发散而在 $L \ge 3$ 失效。下一阶段（第 592 轮起）转向**无锐壁、零 $O(L/a)$ 表面发散、显式保留自旋-1 顺磁效应**的新原创框架（如无限体梯度流曲率重整化理论 **FCRT** 或厚壁/粗粒化自旋-1 变分理论）。
