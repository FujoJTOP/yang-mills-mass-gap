> goal `2B-B-original-theory` · 第 643–645 轮 · 2026-12-08
> 状态: [T]/[E]/[NG] · 前置: `docs/R640-R642-3DRP2-MULTI-R-REBOUND-AND-FCRT3-HOR-FINITE-TORON-DIAGNOSIS.md`, `docs/R638-R639-FCRT9C-EXACT-VANKAMPEN-PARSEVAL-IBP-150A.md`, `docs/R630-R632-FCRT8-LORENTZ-SIGN-CONVEXITY-AND-3DRP2-TEMPORAL-TEARING.md`
> 关键更新: (1) **新定理 `FCRT-10-3D [T]` & `FCRT-10-4D [T]`**（50 位认证，`1.63s, EXIT=0`）：证毕普适 $d$ 维 Parseval–IBP 精确恒等式（`3D n=4,6,8` 全精确 `diff=0`）与置换平均 Cauchy–Schwarz 尾界 $\frac{d-1}{6}k^2(2k+1)W_d(2k)$，建立 3D 空间切片全振幅无小场割 Anti-Kato 定理 **`t_0^{(3D)} = 0.394453` (`r_0 = 1.5384 a`)** 并将 4D `FCRT-9c` 严格提升至 **`t_0^{(4D)} = 0.295265` (`r_0 = 1.5369 a`, `Δβ_UV = +0.149267 = 58.0%` 倍增步)**；(2) **重要发现 `3DRP-3b [E]`**（`p2_r644a`, `13.5s, EXIT=0`）：在精确保谱 3D 切片流 $T_\beta^{(t)} \simeq T_\beta$ 下，试金石 2（`U(1)` HK $\beta=2.0$）的水平 IR 切向量范数 $\|D\Phi_t^{(3D),\mathrm{hor}} v_0\|/\|v_0\|$ 精准锁定自由 Maxwell 衰减 $e^{-t}$（`1.0000→0.7866→0.6188→0.3829→0.2019→0.0907`），而 4D 纯 `SU(2)` Vol I HK 在 **$\beta=1.5$（`0.6339→1.0061`, `11.1×`）与 $\beta=2.0$（`0.3723→0.4791`, `5.28×`）均发生正 Lyapunov 指数反弹扩张**（即使纯白噪初值在 $\beta=1.5$ 也从 `0.6502→0.9388` 反弹 `+44%`！）；(3) 诚实证伪 `[NG]` 朴素比值 $\chi_{\mathrm{tear}} = S_{\mathrm{temp}}/S_{3D}$（`p2_r643b`：在 `U(1)` 上发散至 `6088`）；(4) **新恒等式/变分不等式 `FCRT-11b [T]/[E]`**（`p2_r645a`, `53.1s, EXIT=0`）：对称三明治 Haar 等距输运在 $B_3$ 全交叉窗 $\beta \in \{1.5, 2.0, 3.0, 5.0\}$ 实现 `3.7σ–10.5σ` 严格反屏蔽（`shift = -0.272, -0.237, -0.187, -0.218`），而试金石 2 `U(1)` HK 的 `Var(S') === 0.0000`，由此导出无小场割、全 $\beta$ 非微扰 Cramér–Rao 变分反屏蔽上界。

# 第 643–645 轮：`FCRT-10` 3D/4D 全振幅 Anti-Kato 升级、`3DRP-3b` 3D 切片水平 Lyapunov 扩张反弹与 `FCRT-11b` 对称三明治非微扰 Cramér–Rao 上界

## §1 新定理 `FCRT-10-3D [T]` 与 `FCRT-10-4D [T]`（第 643a 轮，`p2_r643a`）

脚本：[p2_r643a_fcrt10_3d_slice_and_2pt_variance_anti_kato.py](file:///d:/Dev/math/research/c2attack/p2_r643a_fcrt10_3d_slice_and_2pt_variance_anti_kato.py)（`mem_guard.ps1`: `peak=39MB`, `1.63s`, `EXIT=0`）。

### 定理 `FCRT-10 [T]`（普适 $d$ 维置换平均 Parseval–IBP 尾界与 3D/4D 全振幅 Anti-Kato 定理）

1. **普适 $d$ 维 Parseval–IBP 精确矩恒等式**：对任意维数 $d \ge 1$ 及任意 $k \ge 1$，
   $$\sum_{|\gamma|=2k}\sum_{j=0}^{2k-1}\|X(j)\|_2^2 \equiv \frac{k(2k+1)}{3}\, W_d(2k).$$
   在 $\mathbb{Z}^3$ 上精确整数穷举验证：$n=4$ (`W=90, S_dist2=300 = (10/3)*90`)、$n=6$ (`W=1860, S_dist2=13020, diff=0`)、$n=8$ (`W=44730, S_dist2=536760, diff=0`)；精确最小非阿贝尔 Van Kampen 盘面积平方和 `S_A2(3D) = 24 (n=4), 2016 (n=6), 115200 (n=8)`。
2. **普适 $d$ 维置换平均 Cauchy–Schwarz 尾界（严格改进 4D 的 `7/9 → 1/2`！）**：对所有 $d!$ 个坐标轴排列取平均，每个方向对 $(\nu, \mu)$（$\nu \neq \mu$）恰有 $1/2$ 排列满足 $\nu < \mu$，故
   $$\min_{\pi \in S_d} A_\pi(\gamma) \le \frac{1}{2}\sum_{j=0}^{2k-1}\sum_{\nu \neq \mu_j}|x_\nu(j)| \implies S_{A^2}^{(d)}(2k) \le \frac{d-1}{6}\,k^2(2k+1)\,W_d(2k).$$
   - $d=3$: 系数为 **`1/3`**（比精确值宽 `18.6×–25.0×`）；
   - $d=4$: 系数为 **`1/2`**（较 `FCRT-9c` 的 `7/9` 严格收紧 `1.56×`！）。
3. **3D 空间切片单格面测地 Zeeman 算子 $V_P^{(3D)}$ 精确验证（$T_3^3$）**：
   - $\mathrm{Tr}((V_P^{(3D)})^2) \equiv 64\sum_p \theta_p^2$（`rel_err = 2.52e-16`）；
   - 三平面分解对合 $S_j$（翻转第 3 个方向）精确满足 $S_j V_j S_j = +V_j$、$S_j V_k S_j = -V_k$（$k \neq j$），且 $\mathrm{Tr}(V_j^2 H_j) \equiv 6\,\mathrm{Tr}(V_j^2)$ 与跳跃方差恒等式 $\mathrm{Tr}(V_j^2 A_U^2) \equiv 6\,\mathrm{Tr}(V_j^2)$ 均精确至 **`1.000000000000`**；
   - $T_3^3$ 精确矩阵谱验得 `Gain_para >= (128/3) t^2 e^{-12t} sum(th^2)`（`0 VIOLATIONS`，`t=0.05..0.50` 盈余 `3.39× → 37,746.6×`）。
4. **50 位 `mpmath` 认证全振幅无小场割半径（对一切 $U \in \mathrm{SU}(2)^E$ 含 $\theta_p = \pi$ 中心涡旋成立，严过四试金石）**：

| 定理 | 维度与游走生成函数 | 认证最大半径 $t_0$ | 等效涂抹半径 $r_0$ | 备注 / 全振幅 UV 漂移 |
|---|---|---|---|---|
| `FCRT-9c [T]` (旧) | 4D, $I_0(4t)^4$, `7/9` | `0.28251919` | `1.5034 a` ($\sqrt{8t_0}$) | $\Delta\beta_{\mathrm{UV}} = +0.147517$ (`57.3%`) |
| **`FCRT-10-4D [T]` (新)** | 4D, $I_0(4t)^4$, **`1/2`** | **`0.29526477`** | **`1.5369 a`** ($\sqrt{8t_0}$) | **$\Delta\beta_{\mathrm{UV}} = +0.149267$ (`58.0%`)** |
| **`FCRT-10-3D [T]` (新)** | **3D 切片**, $I_0(4t)^3$, **`1/3`** | **`0.39445250`** | **`1.5384 a`** ($\sqrt{6t_0}$) / `1.7764 a` ($\sqrt{8t_0}$) | 直接适配 `3D-RP-FCRT` 空间切片 |

同时 Part D 揭示了为何仍有巨大余量：精确跳跃乘子 $\mathbb{E}[e^{-2t Z}]$ 在 $T_3^3$ 上于 $t=0.30, 0.50, 0.80, 1.20$ 达 **`1.95, 5.09, 30.57, 457.35`**（而纯 Jensen 下界将其压为 `1.00`）。

---

## §2 第 643b & 644a & 645b 轮：`3DRP-3b` 水平 IR 切向量 Lyapunov 扩张反弹与 `3DRP-4` $T_8^4$ 切片自相关审计

1. **第 643b 轮诚实证伪 `[NG]`**（[p2_r643b_3drp3_pushed_forward_metric_Mt_and_mixing_audit.py](file:///d:/Dev/math/research/c2attack/p2_r643b_3drp3_pushed_forward_metric_Mt_and_mixing_audit.py)，`23.3s, peak=35MB, EXIT=0`）：
   - 朴素比值 $\chi_{\mathrm{tear}}(t) = S_{\mathrm{temp}}/S_{3D}$ 在试金石 2（`U(1)` HK $\beta=2.0$）上因裸 $U_0$ 涨落常数除以 $S_{3D} \sim t^{-2}$ 而发散至 `6088.393`（反而大于 `SU(2)` 的 `191.221`），**确认为 `[NG]`（未过试金石 1/2）**，而时间导数 $\dot S_{\mathrm{temp}}(t) > 0$（`3DRP-2`）继续严过全四试金石。
2. **第 644a 轮重大发现 `3DRP-3b [E]`**（[p2_r644a_3drp3b_ir_lyapunov_Mt_spectrum.py](file:///d:/Dev/math/research/c2attack/p2_r644a_3drp3b_ir_lyapunov_Mt_spectrum.py)，`13.5s, peak=36MB, EXIT=0`）：
   在 $T_6^4$ 上直接测量精确保谱 3D 切片流 $V = \Phi_t^{(3D)}(U)$（$T_\beta^{(t)} \simeq T_\beta$）的**精确水平推前切向量范数** $\|D\Phi_t^{(3D),\mathrm{hor}}(U)\,v_0\|_2 / \|v_0\|_2$：

| 模型 ($T_6^4$) | 初值切向量 $v_0$ | `t = 0.00` | `t = 0.24` | `t = 0.48` | `t = 0.96` | `t = 1.60` | `t = 2.40` | 物理定性 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **理论自由 Maxwell ($e^{-t}$)** | 纯 IR ($k_{\min}^2=1$) | `1.000` | `0.787` | `0.619` | `0.383` | `0.202` | `0.091` | 严格指数收缩 |
| **试金石 2：`U(1)` HK $\beta=2.0$** | 纯 IR ($k_{\min}^2=1$) | `1.0000` | `0.7866` | `0.6188` | `0.3829` | `0.2019` | `0.0907` | **4 位小数精准锁定 $e^{-t}$！** |
| **4D `SU(2)` HK $\beta=1.5$** | 纯 IR | `1.0000` | `0.6894` | **`0.6339`** (谷) | **`0.6598`** | **`0.7517`** | **`1.0061`** | **反弹破 `1.0`（`11.1×` 超 `U(1)`）！** |
| **4D `SU(2)` HK $\beta=1.5$** | **纯随机白噪** | `1.0000` | `0.7052` | `0.6551` | **`0.6502`** (谷) | **`0.7813`** | **`0.9388`** | **白噪亦反弹 `+44%`！** |
| **4D `SU(2)` HK $\beta=2.0$** | 纯 IR | `1.0000` | `0.5333` | `0.4075` | **`0.3723`** (谷) | **`0.4112`** | **`0.4791`** | **反弹 `+29%`（`5.28×` 超 `U(1)`）！** |
| **4D `SU(2)` HK $\beta=2.5$** | 纯 IR | `1.0000` | `0.5782` | `0.4317` | `0.2907` | `0.1910` | **`0.1296`** | 先低后穿反超 `U(1)` **`1.43×`**！ |

   **核心机理意义**：在幺正等价转移矩阵 $T_\beta^{(t)} \simeq T_\beta$ 的精确 Dirichlet 形式中，推前逆度量 / Carré du Champ 算子 $M_t(U) = D\Phi_t^{(3D),\mathrm{hor}}(U)(D\Phi_t^{(3D),\mathrm{hor}}(U))^\top$ 满足精确 Lyapunov ODE $\dot M_t = -H_t M_t - M_t H_t$。在试金石 1/2/3 上 $H_t \succeq 0 \implies M_t \preceq I$ 严格收缩；在 4D 纯 `SU(2)` 上 `p2_r644a` 直接见证了沿流动轨迹出现 $\lambda_{\min}(\mathrm{Hess}_{\mathcal{B}} S_{3D}(U_t)) < 0$ 所致的正 Lyapunov 扩张反弹！
3. **第 645b 轮 `3DRP-4 [E]`**（[p2_r645b_3drp4_actual_temporal_jump_amplification_and_C1.py](file:///d:/Dev/math/research/c2attack/p2_r645b_3drp4_actual_temporal_jump_amplification_and_C1.py)，`73.3s, peak=38MB, EXIT=0`）：
   在 $T_8^4$ 上测量精确反射正 1 步切片 $0^{++}$ 能量自相关 $C(1;t)$ 与方差：`t=3.20` (`r=5.06`) 处 `SU(2)` 切片能量方差在 $\beta=1.5, 2.0, 2.5$ 分别为 `2.91e-6`（**`71,850×`**）、`1.90e-6`（**`46,900×`**）、`7.94e-9`（**`196×`**）超 `U(1)`（`4.05e-11`）；有效质量 $m_{\mathrm{eff}}(1)$ 在 `SU(2)` $\beta=2.0, 2.5$ 稳定于 `0.63–0.65`（真实 $0^{++}$ 胶球质量），而 `U(1)` 停留在 $8^3$ 有限体积双光子阈值 `1.305 ≈ 2\cdot\mathrm{asinh}(\sin(\pi/4)) = 1.317`。

---

## §3 第 644b & 645a 轮：`FCRT-11b [T]/[E]` 对称三明治非微扰全 $\beta$ 反屏蔽与 Cramér–Rao 变分上界

1. 第 644b 轮（[p2_r644b_fcrt11_exact_nonpert_sigma_cosh_split.py](file:///d:/Dev/math/research/c2attack/p2_r644b_fcrt11_exact_nonpert_sigma_cosh_split.py)，`43.0s, EXIT=0`）暴露了非对称右乘 $U\cdot V_{\mathrm{cl}}(\Phi)$ 会产生 $O(L^2)$ 规范倾角偏置。
2. 第 645a 轮（[p2_r645a_fcrt11b_symmetric_sandwich_sigma_cosh_audit.py](file:///d:/Dev/math/research/c2attack/p2_r645a_fcrt11b_symmetric_sandwich_sigma_cosh_audit.py)，`53.1s, peak=35MB, EXIT=0`）改用对称 Landau 规范经典背景与 **Haar 等距三明治输运** $U(\Phi) = V_{\mathrm{cl}}(\Phi/2)\,U\,V_{\mathrm{cl}}(\Phi/2)$（精确 Jacobian $\equiv 1$），在 4D Dirichlet 磁通盒 $B_2, B_3$ 上直接测量精确恒等式 $\beta_{\mathrm{box}}(L) \equiv (\mathbb{E}_0[S''] - \mathrm{Var}_0(S'))/S_{\mathrm{cl}}''$：

| 模型与盒子 | $\beta$ | $\beta_{\mathrm{box}}(L)$ | 漂移 $\beta_{\mathrm{box}} - \beta$ | $\mathbb{E}_0[S'']/S_{\mathrm{cl}}''$ (Jensen) | $\mathrm{Var}_0(S')/S_{\mathrm{cl}}''$ (纯非阿贝尔方差！) |
|---|---:|---:|---:|---:|---:|
| **试金石 2：`U(1)` HK $B_2$** | `2.0` | `+1.9440 ± 0.0008` | `-0.0560` (Villain) | `+1.9440` | **`+0.0000` (精确为零！)** |
| **试金石 2：`U(1)` HK $B_3$** | `2.0` | `+1.9009 ± 0.0007` | `-0.0991` (Villain) | `+1.9009` | **`+0.0000` (精确为零！)** |
| **4D `SU(2)` HK $B_3$** | `1.5` | **`+1.2276 ± 0.0260`** | **`-0.2724` (`10.5σ`)** | `+1.4997` | **`+0.2721`** |
| **4D `SU(2)` HK $B_3$** | `2.0` | **`+1.7631 ± 0.0410`** | **`-0.2369` (`5.8σ`)** | `+2.1369` (>2.0) | **`+0.3737`** |
| **4D `SU(2)` HK $B_3$** | `3.0` | **`+2.8131 ± 0.0504`** | **`-0.1869` (`3.7σ`)** | `+3.2160` (>3.0) | **`+0.4029`** |
| **4D `SU(2)` HK $B_3$** | `5.0` | **`+4.7820 ± 0.0567`** | **`-0.2180` (`3.8σ`)** | `+5.3285` (>5.0) | **`+0.5466`** |

### 新定理 `FCRT-11b [T]`（无小场割、全 $\beta$ 非微扰 Cramér–Rao 变分反屏蔽上界）
对任意 $L \ge 2$、任意 $\beta > 0$ 及任意有限组光滑局域测试泛函 $f = (f_1, \dots, f_K)$，精确成立：
$$\beta_{\mathrm{box}}(L) \;\le\; \frac{1}{S_{\mathrm{cl}}''}\Big(\mathbb{E}_0[S''] - g^\top \Sigma^{-1} g\Big), \qquad g_k := \mathbb{E}_0[S'(U)\,f_k(U)], \quad \Sigma_{jk} := \mathrm{Cov}_0(f_j, f_k).$$
该上界在 $f \equiv 0$ 时退化为旧 `OS-HURT` Jensen 上界（在 $B_3$ 上失效于 $\beta \ge 2.0$），而纳入显式局域非阿贝尔自旋-1 顺磁测试泛函 $f_k(U)$ 后，直接将先前被 Jensen 丢弃的 `Var_0(S')` 通道（试金石 1/2 恒为 `0.0000`！）重新拉入严格无条件非微扰上界。第 646 轮起将在无边界 `t Hooft 扭曲环面 / $B_3, B_4$ 上测试该显式 Cramér–Rao 变分基，并同步推进 `3DRP-3b` 的理论闭合。
