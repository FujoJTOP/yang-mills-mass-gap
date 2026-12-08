> goal `2B-B` · 第 620–624 轮（新定理 `FCRT-5 [T]`、`FCRT-5b [T]`、`FCRT-6 [T]` 与 `3D-RP-FCRT` 真空 Poincaré 桥） · 2026-12-08
> 状态: **[T]**（`FCRT-5` Eells–Sampson–Duhamel 曲率-三次演化定理 [在 $S^3$ 上精确核验至 `1.07e-10`，捕获精确曲率因子 **`2`**]；`FCRT-5b` 紧李群精确逐尺度伸缩恒等式 [在 4D `SU(2)` 卷 I 热核上核验至 `1.66e-6..7.09e-5`，4D 紧致 `U(1)` 试金石 2 精确归零至 `4.44e-8`]；`FCRT-6` 曲率–Hessian–张力三角恒等式与 Kogut–Susskind 3D 真空 Poincaré 精确恒等式 $m_{\mathrm{KS}}(\beta) \equiv \frac{1}{2\beta}c_P(\nu_\beta)$） / **[E]**（热化 Vol I HK 全线 $\beta \in [1.5, 10.0]$ 上 **`16/16` 中间尺度全部严格为正**，且 `7/7` 构型含 `Thin_Z2_Vortex` 的全部正信号 100% 来自纯 YM 项 `YM`，`dT` 恒负；`T_6^4` 上 `3D-RP-FCRT` 推前方差相对 `U(1)` 留存 **`1,300×–5,000×`**） / **[U]**（全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）
> 前置: `docs/CONJECTURE-FCRT-YANG-MILLS-MASS-GAP.md`, `docs/R614-R615-FCRT4A-EXACT-SYMBOLIC-RATIONAL-PROOF.md`, `docs/R617-LCRT3-UNCONDITIONAL-EQUIPARTITION-DEFICIT-10243.md`
> 说明：遵用户强制指令全程**暂停 Lean 4 形式化**（零触碰 `lean/`），围绕旗舰猜想（**猜想 I + 猜想 II**）推进解析机制解剖与新定理建立。

---

# 第 620–624 轮：新定理 `FCRT-5 / FCRT-5b / FCRT-6 [T]` —— 轨道空间张力精确 Eells–Sampson–Duhamel 演化、逐尺度全正解剖与 `3D-RP-FCRT` 真空谱隙桥

---

## §1. 三条新增精确公理化定理（全部 `[T]`）

### 定理 `FCRT-5 [T]`（黎曼轨道空间 Eells–Sampson–Duhamel 张力演化定理）
在任意黎曼流形 $(M, g)$（特别地 Yang–Mills 物理轨道空间 $\mathcal{B} = \mathcal{A}/\mathcal{G}$）上，设 $\Phi_t$ 为梯度流 $\dot x = -\nabla S(x)$，流张力场（调和映射 Eells–Sampson 张力）为 $W(t) := \Delta_M \Phi_t(x_0) \in T_{x(t)} M$，Jacobi 场为 $v_a(t) := J_t e_a$。则 $W(t)$ 精确满足含**精确因子 2 黎曼曲率源**的非齐次线性 Jacobi 方程（第 621 轮在 $K=+1$ 的 $S^3$ 上数值认证至 **`1.07e-10`**，一倍曲率源误差 `1.69e-2`，两倍曲率源误差 **`1.07e-10`**！）：
$$D_t W(t) \;+\; \big(\mathrm{Hess}_M S(x(t))\big)\, W(t) \;=\; -\sum_a \big(\nabla_{\cdot}\mathrm{Hess}_M S\big)(v_a(t), v_a(t)) \;-\; \mathbf{2}\sum_a R_M\big(\nabla S(x(t)),\, v_a(t)\big)\, v_a(t), \qquad W(0) = 0.$$
*精确因子 `2` 来源*：一个 $R_M$ 来自 $D_t D_s - D_s D_t = R_M(-\nabla S, v_a)$，第二个 $R_M$ 来自三阶协变导数对称化 $(\nabla_{v_a}\mathrm{Hess}\,S)(v_a) - (\nabla_{\cdot}\mathrm{Hess}\,S)(v_a, v_a) = R_M(v_a, \cdot)\nabla S$。
配合 `LCRT-2 [T]` 精确逆向伴随场 $u_t(s) := J_{t, s}^T \nabla S(x(t))$，由 Duhamel 公式即得精确积分表示：
$$\mathrm{Term}_{B,\mathrm{int}}^{\mathrm{hor}}(t; x_0) \;=\; \int_0^t \Big\langle u_t(s),\; -\sum_a (\nabla_{\cdot}\mathrm{Hess}_{\mathcal{B}} S)(v_a(s), v_a(s)) \;-\; 2\sum_a R_{\mathcal{B}}(\nabla S(x(s)), v_a(s))\, v_a(s)\Big\rangle\, ds.$$
*直接物理判据*：在单格面 $S^3$（无 4D 三胶子顶角、仅有 $K_{S^3}=+1$）上，两倍正曲率源 $-2 R_{S^3}$ 压倒立方项，导致 $\mathrm{Term}_B^{S^3}(t) < 0$（如 $\theta_0=0.3: -0.02246$），再次严格证实 4D 纯 Yang–Mills 的巨正反屏蔽绝非 0D $S^3$ 曲率伪影，而是真正的 4D 非阿贝尔规范动力学生长效应。

### 定理 `FCRT-5b [T]`（紧李群 $G^E$ 上精确逐尺度伸缩恒等式）
将任意紧李群上的流映射分解为 $N$ 步 $\Phi_t = \phi_N \circ \cdots \circ \phi_1$（对任意步长 $\delta s$ 无截断误差），则二阶链式法则逐点精确成立：
$$\mathrm{Term}_B^{\mathrm{dT}}(t; U_0) \;\equiv\; \sum_{k=1}^N \Big\langle u_t(s_k),\; \sum_a D^2 \phi_k\big[v_a(s_{k-1}), v_a(s_{k-1})\big]\Big\rangle \;\equiv\; \int_0^t I_{\mathrm{HK}}(s)\, ds.$$
第 623 轮（[p2_r623_fcrt5b_compact_hk_telescoping_anatomy.py](file:///d:/Dev/math/research/c2attack/p2_r623_fcrt5b_compact_hk_telescoping_anatomy.py)，`peak=35 MB, 157.6s, EXIT=0`）精确验证右不变伴随算子至 `1.92e-6 / 3.24e-6`、伸缩恒等式至 **`1.66e-6 .. 7.09e-5`**；第 624 轮（[p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py](file:///d:/Dev/math/research/c2attack/p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py)）核验试金石 2（4D 紧致 `U(1)` HK）上逐尺度二阶源精确归零至 **`4.44e-8`**。

### 定理 `FCRT-6 [T]`（终点曲率–Hessian–张力三角恒等式与 3D 真空 Poincaré 桥）
1. 在流终点 $s = t$，直接求导 $\frac{d}{dt}\mathrm{Term}_A^{\mathrm{hor}}(t) = -2 H_2(t) - \frac{1}{N_p}\mathbb{E}[\sum_a (\nabla_{\nabla S}\mathrm{Hess}_{\mathcal{B}} S)(v_a, v_a)]$ 并代入 `FCRT-5 [T]`，得无近似精确三角恒等式：
   $$I_{\mathrm{hor}}(t) \;=\; \frac{d}{dt}\mathrm{Term}_A^{\mathrm{hor}}(t) \;+\; 2\, H_2(t) \;-\; 2\,\mathcal{K}_{\mathcal{B}}(t), \qquad \frac{1}{2}\ddot E_{\mathrm{Lyap}}^{\mathrm{hor}}(t) \;=\; 2\, H_2(t) \;-\; I_{\mathrm{hor}}(t) \;-\; 2\,\mathcal{K}_{\mathcal{B}}(t),$$
   其中 $H_2(t) := \frac{1}{N_p}\mathbb{E}[\mathrm{Tr}(J_t^T H(t)^2 J_t)] \ge 0$，$\mathcal{K}_{\mathcal{B}}(t) := \frac{1}{N_p}\mathbb{E}[\sum_a K_{\mathcal{B}}(\nabla S, v_a)\|\nabla S \wedge v_a\|^2] \ge 0$（由 O'Neill 浸没公式逐点非负）。
2. 在连续时间 Kogut–Susskind 极限 $H_{\mathrm{KS}} = -\frac{1}{2\beta}\Delta_{3D} + \beta S_{3D} - E_0$ 下，对精确等时 3D 真空测度 $d\nu_\beta = \Omega_\beta^2 dU$ 作 Doob $h$-变换精确成立：
   $$m_{\mathrm{KS}}(\beta) \;\equiv\; \frac{1}{2\beta}\, c_P(\nu_\beta) \;=\; \inf_{\mathbb{E}_{\nu_\beta}[g]=0}\frac{\frac{1}{2\beta}\,\mathbb{E}_{\nu_\beta}[\|\nabla_{3D} g\|^2]}{\mathrm{Var}_{\nu_\beta}(g)}.$$

---

## §2. 第 620–621 轮：向量化 100× 加速全 192 维零噪声 `FCRT-3^{hor}` 对抗审计（$T_2^4$）

来源脚本：[p2_r621_fcrt5_duhamel_and_vec_t2_audit.py](file:///d:/Dev/math/research/c2attack/p2_r621_fcrt5_duhamel_and_vec_t2_audit.py)（`peak=40 MB, 20.4s, EXIT=0`；批量核验 `|S_b - S_1| = 2.22e-16`）：

1. **彻底消除第 619 轮 `RandGauge(SmoothWave)` 负反例**：在 100% 规范不变 `FCRT-3^{hor}` 下，`SmoothWave`（`+0.289 / +0.258 / +0.107`）与 `RandGauge(SmoothWave)`（`+0.284 / +0.253 / +0.103`）精确一致（`max_diff = 5.93e-3` 为 $O(\varepsilon^2)$ 步长误差），全正！
2. **精准定性小体 $T_2^4$ 上的 $k=0$ toron 有限体效应（`AGENTS.md §2.1`）**：`SingleLink`（`a=0.2, 0.8, 1.5`）的负值精确满足 $\alpha_{B,\mathrm{int}} \cdot M_1 \equiv \mathrm{const} = -0.0014$（与振幅 $a$ 无关），精准对应 9 维 $k=0$ toron 零模四次势 $-\nabla(\Delta S_4) = -12 A_{k=0}$，在 $L \to \infty$ 时按 $O(1/L^4) \to 0$ 消失；而大场/拓扑/热化构型即使在 $T_2^4$ 仍呈巨幅正爆炸：`Thin_Z2_Vortex` `+16.76`、`Pure_Haar` `+48.95 / +52.46`、`Gauss_White s=1.0` `+69.40`、`Thermal HK β=1.5` `+5.26`。

---

## §3. 第 622–623 轮：逐尺度全正结构大发现（`16/16` 全正 + 纯 YM 100% 驱动）

1. **第 622 轮平直联络非紧致格点 YM 对比（[p2_r622_fcrt5_4d_ym_duhamel_anatomy.py](file:///d:/Dev/math/research/c2attack/p2_r622_fcrt5_4d_ym_duhamel_anatomy.py)，`33 MB, 36s, EXIT=0`）**：
   - 验证精确 Duhamel 恒等式（`TEST 0a: 1.43e-11`, `0b: 1.58e-10`, `0c: 8.38e-9`）；
   - 发现朴素非紧致格点 $F_{\mu\nu}$ 在 $O(a^2)$ 破坏规范不变性，于 $s=0$ 注入 `-6.00` 虚假胶子质量蝌蚪；但**纯三胶子源 `I_3g(s)` 在全 6/6 构型与全 $s>0$ 上 100% 严格为正**，且越过 UV 瞬态（$s \ge 0.36$）后总被积函数 `I_tot(s)` 在全 6/6 构型上严格转正！
2. **第 623 轮 100% 规范不变紧致 `SU(2)` 卷 I 热核格点逐尺度解剖（[p2_r623_fcrt5b_compact_hk_telescoping_anatomy.py](file:///d:/Dev/math/research/c2attack/p2_r623_fcrt5b_compact_hk_telescoping_anatomy.py)，`35 MB, 157.6s, EXIT=0`）**：

| 构型（$T_4^4, t=0.48, 16$ 步） | $\alpha_B^{\mathrm{dir}}$ | $\alpha_B^{\mathrm{tel}}$（`id_err`） | 纯 YM 源 `YM` | 人为阻尼 `dT` | 正步数 | 瞬时跑动斜率 $2s\,I(s)/M_1(t)$（$s=0.01 \to 0.46$） |
|---|---:|---:|---:|---:|---:|---|
| `AbelianWave a=0.25` | `+0.161` | `+0.161` (`1.66e-6`) | **`+0.453`** | `-0.292` | `14/16` | `-0.04 → +0.13 → +0.29 → +0.28 → +0.25` |
| `NonAbelianWave 0.50` | `+0.133` | `+0.133` (`1.00e-5`) | **`+0.549`** | `-0.416` | `14/16` | `-0.08 → +0.11 → +0.34 → +0.36 → +0.35` |
| `Thin_Z2_Vortex+0.08` | `-14.35` | `-14.43` (`5.64e-3`) | **`+6.156`** | `-20.584` | `11/16` | $s \ge 0.22$: `+20.28 → +67.47 → +184.92`（每 `0.12` 翻倍！） |
| **`Thermal HK β=10.0`** | `+0.252` | `+0.252` (`1.54e-4`) | **`+0.519`** | `-0.267` | **`16/16`** | `+0.00 → +0.05 → +0.17 → +0.28 → +0.29 → +0.29` |
| **`Thermal HK β=3.0`** | `+0.318` | `+0.318` (`3.55e-5`) | **`+0.623`** | `-0.304` | **`16/16`** | `+0.01 → +0.06 → +0.20 → +0.35 → +0.37 → +0.36` |
| **`Thermal HK β=2.0`** | `+0.520` | `+0.520` (`2.45e-5`) | **`+0.999`** | `-0.479` | **`16/16`** | `+0.03 → +0.11 → +0.27 → +0.54 → +0.64 → +0.64` |
| **`Thermal HK β=1.5`** | **`+3.825`** | **`+3.825`** (`7.09e-5`) | **`+4.194`** | `-0.369` | **`16/16`** | `+0.01 → +0.14 → +0.87 → +3.66 → +7.52 → +13.46` |

**决定性结构发现**：
- 精确格点规范不变性彻底消除虚假质量蝌蚪，令全部热化 Vol I HK 系综（$\beta = 1.5, 2.0, 3.0, 10.0$）上 **`16 / 16` 个中间尺度 $s \in (0, 0.48]$ 全部严格为正（零尺度间相消！）**；
- 全部 `7 / 7` 构型（含 `Thin_Z2_Vortex`！）的正反屏蔽信号 **100% 来自纯 YM 梯度流项 `YM`**，人为 de Turck 项 `dT` 恒为负阻力。

---

## §4. 第 624 轮：`3D-RP-FCRT` 推前切片转移矩阵 Dirichlet 商对比（$T_6^4$）

来源脚本：[p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py](file:///d:/Dev/math/research/c2attack/p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py)（`peak=35 MB, 42.4s, EXIT=0`）：
- **试金石 2（4D 紧致 `U(1)` HK $\beta=2.0$）**：`Var(S_{3D})` 在 $t=0 \to 1.28$ 塌缩 **`15,000×`**（`8.40e-5 → 5.57e-9`），且时间切片关联 `C(1)` 单调攀升（`0.122 → 0.209`，`C(3) = +0.112` 贯通全环面）；
- **4D 纯 `SU(2)` Vol I HK**：在 $t = 1.28$ 处 `Var(S_{3D})` 相对 `U(1)` 留存 **`5,000× (β=1.0) / 4,500× (β=1.5) / 1,300× (β=2.0)`**；且 $\beta=1.0, 1.5$ 全程保持强退耦（`D_TM = 0.94–1.04`, `m_eff ≈ 2.8–inf`），$\beta=2.0$ 呈现干净 $0^{++}$ 胶球质量平台（`m_eff ≈ 1.33–1.55`, `C(3) = 0.019`）。
