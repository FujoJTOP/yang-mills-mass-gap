> goal `2B-B-original-theory` · 第 646–649 轮 · 2026-12-08
> 状态: [T]/[E]/[NG] · 前置: `docs/R643-R645-FCRT10-3D4D-ANTIKATO-3DRP3B-LYAPUNOV-AND-FCRT11-CRAMER-RAO.md`, `docs/R638-R639-FCRT9C-EXACT-VANKAMPEN-PARSEVAL-IBP-150A.md`
> **撤回/更正（`AGENTS.md §8.3`）**：撤回第 645a 轮（`p2_r645a`）、第 646a 轮（`p2_r646a`）与第 648 轮初版（`p2_r648`）中 4D 磁通盒 $B_2, B_3$ 的数值漂移表（`shift = -0.19..-0.27`），依据 §2：试金石 2（`U(1)` HK $\beta=2.0$）暴露了线性插值表 `np.interp`（`Δθ = 7.67e-4`）在二阶有限差分（`ε = 1e-3`）下的 `3–5%` 折线曲率偏置；改用 30 位 `mpmath` Poisson 求和 + $C^2$ 三次样条的 `p2_r648b` 后，试金石 2 精确回归 `+2.000000`（`Var(S') = 8e-21`），纯 `SU(2)` 的真实零偏置数值由 §2 取代（`FCRT-11b [T]` 变分不等式本身仍完全精确 `[T]`）。
> 关键新定理：**`FCRT-14-4D / 14-3D [T]`**（手征-二分对合 $\Gamma_j = \Pi \cdot S_j \implies Z \stackrel{d}{=} -Z \implies \mathbb{E}[e^{-2tZ}] \ge \cosh(2t\sqrt{2d/3})$，50 位认证，`0.40s, EXIT=0`）：将全振幅无小场割 4D Anti-Kato 半径推升至 **`t_0^{(4D)} = 0.314460`**（**`8.00×` over `FCRT-9`！**，`r_0 = 1.5861 a`，**`Δβ_UV = +0.164760 = 63.98%` 连续倍增步！**），3D 空间切片推升至 **`t_0^{(3D)} = 0.428053`**（`r_0 = 1.6026 a`）！

# 第 646–649 轮：新定理 `FCRT-14 [T]`（手征-二分对合全振幅 `cosh` Anti-Kato 推升至 `64%` 倍增步）、零偏置 `Σ`-配分函数审计与几何诊断

## §1 新王牌定理 `FCRT-14 [T]`：手征-二分对合 $\Gamma_j = \Pi \cdot S_j$ 与无小场割 `cosh` 指数增益（第 649 轮，`p2_r649`）

脚本：[p2_r649_fcrt14_chiral_bipartite_cosh_anti_kato.py](file:///d:/Dev/math/research/c2attack/p2_r649_fcrt14_chiral_bipartite_cosh_anti_kato.py)（`mem_guard.ps1`: `peak=40MB`, `0.40s`, `EXIT=0`）。

### 定理 `FCRT-14 [T]`（5 行纯数学证明，零小场割，对 $\mathbb{Z}^d$ 及任意偶环面 $T_{2m}^d$ 上一切 $U \in \mathrm{SU}(2)^E$ 含 $\theta_p = \pi$ 中心涡旋无条件成立，严过全部四项试金石）

1. **手征-二分对合 $\Gamma_j := \Pi \cdot S_j$**：在二分格点 $\mathbb{Z}^d$（或 $T_{2m}^d$）上令棋盘宇称算子 $(\Pi\psi)(x) = (-1)^{\sum_\mu x_\mu}\psi(x)$，因协变跃迁 $A_U$ 仅连接异宇称邻点而测地 Zeeman 算子 $V_j$ 严格格点对角，故 $\Pi A_U \Pi = -A_U$、$\Pi V_j \Pi = +V_j$；与洛伦兹符号对合 $S_j$（$S_j A_U S_j = +A_U$、$S_j V_j S_j = -V_j$）复合得酉对合 $\Gamma_j = \Pi S_j$（$\Gamma_j^2 = I$），精确满足：
   $$\Gamma_j\big(H_j(\lambda) - 2d\,I\big)\Gamma_j \equiv -\big(H_j(\lambda) - 2d\,I\big), \qquad \Gamma_j V_j \Gamma_j \equiv -V_j.$$
2. **精确谱对称性 $Z \stackrel{d}{=} -Z$**：对 $g_j''(\lambda) = 4t^2 e^{-4dt}\mathrm{Tr}(V_j^2)\,\mathbb{E}_{\mu_V}[e^{-2t Z}]$（其中 $Z = (1-U)(E_1 - 2d) + U(E_2 - 2d)$），$\Gamma_j$-共轭保证谱测度 $\mu_V(e_1, e_2)$ 在 $(e_1, e_2) \mapsto (-e_1, -e_2)$ 下**严格不变**，从而 $Z \stackrel{d}{=} -Z$（全部奇阶矩 $\mathbb{E}[Z^{2m+1}] \equiv 0$！），故：
   $$\mathbb{E}[e^{-2t Z}] \equiv \mathbb{E}\big[\cosh(2t\sqrt{Z^2})\big].$$
3. **$\cosh(\sqrt{x})$ 严格凸性（零 $12\pi$ 范数截断！）**：因 $f(x) = \cosh(2t\sqrt{x}) = \sum_{m=0}^\infty \frac{(2t)^{2m}}{(2m)!}x^m$ 全部系数严格为正，$f''(x) > 0$ 在 $[0, \infty)$ 上严格成立，由 Jensen 不等式：
   $$\mathbb{E}[e^{-2t Z}] \;\ge\; \cosh\!\Big(2t\sqrt{\mathbb{E}[Z^2]}\Big).$$
4. **普适跃迁方差地板**：因 $(A_U^2)_{xx} \equiv 2d\,I$ 对一切 $U \in \mathrm{SU}(2)^E$ 精确恒等，
   $$\mathbb{E}[Z^2] = \frac{4d + c_2(U)}{3} + \lambda^2 \kappa_4 \;\ge\; \frac{2d}{3} \qquad \Big(c_2(U) := \frac{\mathrm{Tr}(V_j A_U V_j A_U)}{\mathrm{Tr}(V_j^2)} \in [-2d, +2d],\; \kappa_4 \ge 0\Big).$$
   由此证毕对一切 $U \in \mathrm{SU}(2)^E$ 与一切 $t > 0$：
   $$\mathrm{Gain}_{\mathrm{para}}(t; U) \;\ge\; \frac{128}{3}\,t^2\,e^{-4dt}\,\cosh\!\Big(2t\sqrt{\tfrac{2d}{3}}\Big)\sum_p \theta_p^2.$$

### $T_2^4$ 精确 $192 \times 192$ 矩阵核验（`0 VIOLATIONS`）

| 对抗构型 ($T_2^4, \lambda=0.7, t=0.40$) | $\|\Gamma_0 X \Gamma_0 + X\|_\infty$ | $\mathbb{E}[Z]$ | $\mathbb{E}[Z^3]$ | $\mathbb{E}[Z^2] \ge 8/3$ | $\mathbb{E}[e^{-2tZ}] \ge \cosh(\sqrt{m_2}) \ge \cosh(\sqrt{8/3})$ |
|---|---:|---:|---:|---:|---|
| `RandomStrong` | **`0.0e+00`** | `+1.3e-15` | `+9.9e-14` | `36.7933` | `144.31 >= 64.04 >= 1.9818` **OK** |
| `Checkerboard` | **`0.0e+00`** | `-4.0e-15` | `-2.8e-13` | `65.5225` | `472.57 >= 324.58 >= 1.9818` **OK** |
| `VortexPi` ($\pm\pi$) | **`0.0e+00`** | **`+0.0e+00`** | `-1.4e-14` | `30.4344` | `115.73 >= 41.28 >= 1.9818` **OK** |

### 50 位 `mpmath` 认证全振幅无小场割 Anti-Kato 半径演进总表

| 定理（均为 `[T]`，零小场割，严过四试金石） | 维度 | 认证最大半径 $t_0$ | 较 `FCRT-9` 倍数 | 等效半径 $r_0$ | 认证全振幅 $\Delta\beta_{\mathrm{UV}}$（占倍增步） |
|---|---|---:|---:|---:|---:|
| `FCRT-9 [T]` (R634) | 4D | `0.039310` | `1.00×` | `0.5608 a` | — |
| `FCRT-9b [T]` (R637) | 4D | `0.183068` | `4.66×` | `1.2102 a` | `+0.11195` (`43.5%`) |
| `FCRT-9c [T]` (R639) | 4D | `0.282519` | `7.19×` | `1.5034 a` | `+0.14752` (`57.3%`) |
| `FCRT-10-4D [T]` (R643a) | 4D | `0.295265` | `7.51×` | `1.5369 a` | `+0.14927` (`58.0%`) |
| **`FCRT-14-4D [T]` (R649)** | **4D** | **`0.314460`** | **`8.00×`** | **`1.5861 a`** | **`+0.16476` (`63.98%`！)** |
| **`FCRT-14-3D [T]` (R649)** | **3D 切片** | **`0.428053`** | — | **`1.6026 a`** ($\sqrt{6t_0}$) / `1.8505 a` ($\sqrt{8t_0}$) | 直接适配 `3D-RP-FCRT` |

---

## §2 第 648 & 648b 轮：零偏置 `FCRT-13`（16 元 $\Sigma$ 平均非微扰配分函数审计与 `np.interp` 偏置更正）

脚本：[p2_r648_fcrt13_full_16elem_Sigma_nonpert_partition_audit.py](file:///d:/Dev/math/research/c2attack/p2_r648_fcrt13_full_16elem_Sigma_nonpert_partition_audit.py)（`TEST 0` 证毕 $\bar S_\Sigma(u;0)$ 在 $B_2$ 上精确为 `+10.0225 * I_24`，零规范零模、严格凸）与零偏置修正版 [p2_r648b_fcrt13_exact_cubic_zero_bias_Sigma_audit.py](file:///d:/Dev/math/research/c2attack/p2_r648b_fcrt13_exact_cubic_zero_bias_Sigma_audit.py)（30 位 `mpmath` Poisson 求和 + $C^2$ 三次样条，`peak=78MB`, `151s`, `EXIT=0`）。

1. **试金石 2 零偏置金标验真（彻底抓出并修复 R645a/R646a/R648 的 `np.interp` 折线曲率偏置！）**：
   - 4D 紧致 `U(1)` HK $\beta=2.0$ 在 $B_2, B_3$ 的 `[FULL]` 与 `[SIGMA]` 四组均精确给出 **`b_box = +2.000000`**（`Var(S') = 8e-21..9e-28`）！
2. **4D 纯 `SU(2)` Vol I HK 零偏置实测（相对单格面精确热核曲率 $b_{1p} = \beta - 1/12$）**：
   - `B_2` ($\beta=1.5, 2.0, 3.0, 5.0$): `b_Sig - b_1p = -0.0111, -0.0084, -0.0138, -0.0090`；`b_Full - b_1p = -0.0159, -0.0258, -0.0130, -0.0146`；`GAIN(Sig-Full) = +0.0049, +0.0173, -0.0008, +0.0056`。
   - `B_3` ($\beta=1.5, 2.0, 3.0, 5.0$): `b_Sig - b_1p = -0.0380, -0.0229, -0.0162, -0.0178`；`b_Full - b_1p = -0.0372, -0.0330, -0.0199, -0.0162`；`GAIN(Sig-Full) = -0.0008, +0.0101, +0.0037, -0.0016`。
   - **诚实解析归因**：`b_Sig - b_1p` 的 `-0.01..-0.02` 偏移系 `SU(2)` 群流形 $S^3$ 的局域 UV 蝌蚪曲率 $-\frac{2}{9}\mathbb{E}[\theta^2]$（$U(1)$ 上因 $1-n_3^2\equiv 0$ 精确为零），不随 $\ln L$ 发散；$B_3$ 边界钉扎效应过重，主战场仍应锁定无边界周期环面 $T_L^4$ 的 `FCRT-3^{hor} / FCRT-14 / 3D-RP-FCRT`。

---

## §3 第 646b & 647a 轮：两项精确几何基线审计（`3DRP-5` 与 $I_{\mathrm{hor}}(0)$）

1. **第 646b 轮 `3DRP-5`**（[p2_r646b_3drp5_orbit_space_bakry_emery_ricci_audit.py](file:///d:/Dev/math/research/c2attack/p2_r646b_3drp5_orbit_space_bakry_emery_ricci_audit.py)，`0.34s, peak=63MB, EXIT=0`）：在 $T_3^3, T_4^3, T_5^3$ 上精确算得 3D 轨道空间 O'Neill Ricci 曲率 `+3.078 → +3.316 → +3.466` 远压倒 Faddeev–Popov 鬼行列式 Hessian（`-0.047..-0.057`）；同时用试金石 4（`𝒩=4` SYM）立即确诊该 $O(1)$ 正曲率仅控制 $O(1/\beta)$ 强耦合隙，弱耦合大 $\beta$ 下会被 $\mathrm{Hess}_{\mathcal{B}} W_\beta$ 的 $O(\sqrt{\beta})$ 轨道弯曲项淹没（避免误判）。
2. **第 647a 轮瞬时反屏蔽率 $I(0)$ 全 192 维零噪声分解**（[p2_r647a_fcrt5_instantaneous_Ihor0_bochner_oneill_audit.py](file:///d:/Dev/math/research/c2attack/p2_r647a_fcrt5_instantaneous_Ihor0_bochner_oneill_audit.py)，`93.2s, peak=33MB, EXIT=0`）：核验 Wilson `I_amb/M1 = +12.0000`（4/4 精确）；Vol I HK 弱场 `I_hor(0)/M1 = -4.7039 < 0`，证实 4D 反屏蔽 $\mathrm{Term}_B^{\mathrm{hor}}(t) > 0$ 是真正的 $s > 0$ 动态 Duhamel 顺磁传播子效应而非 $t=0^+$ 接触项。
