> goal `2B-B` · 第 557 轮 · 2026-12-07
> 状态: [T]（全三部 Lean 4 第一性原理证明 `0 sorry` + `p2_r557_m47m` `VIOLATIONS=0`；`M4-6-Bridge` 仍为 `[C]`）· 前置: `docs/R556-M4-7L-STIEFEL-WHITNEY-64SECTOR-TWIST-CANCELLATION.md`, `docs/R539-M4-6U-Z2-POLYAKOV-CORRELATOR-DUALITY-BOUND.md`
> 撤回声明: 无撤回

# 第 557 轮 · `M4-7m [T]`：各向异性电磁转移矩阵对偶、精确 `tanh(F_tw/2)` 双曲恒等式、PSD `2k`-倍增对数凸性、无维数谱隙指数衰减与横向磁挟逼

## 1. 定理主干（`anisotropic_em_transfer_duality_tanh_identity_and_vortex_string_tension_m4_7m`）

在 `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` 中从第一性原理（仅 `[propext, Classical.choice, Quot.sound]`，零 `sorry`，适用全部 $\beta > 0$ 与全部有限各向异性 4-环面 $T_{L_0,L_1,L_2,L_3}^4$）证明：

1. **精确电通量–扭转双曲恒等式与紧致有理双侧挟逼**：设 $Z_0 = Z_+ + Z_-$、$Z_{\mathrm{tw}} = Z_+ - Z_- > 0$、电通量比 $r = Z_- / Z_+ \in [0, 1)$、扭转自由能 $F_{\mathrm{tw}} = -\ln(Z_{\mathrm{tw}}/Z_0)$，则精确成立
   $$r = \frac{1 - e^{-F_{\mathrm{tw}}}}{1 + e^{-F_{\mathrm{tw}}}} = \tanh\!\Big(\frac{F_{\mathrm{tw}}}{2}\Big), \qquad 2r \;\le\; F_{\mathrm{tw}} \;\le\; \frac{2r}{1 - r}.$$
2. **PSD 转移矩阵 `2k`-倍增对数凸性与无维数谱隙指数衰减**：对任意有限非负转移矩阵谱 $\mu_i \ge 0$（顶本征值 $\lambda_+ = \mu_{i_0} > 0$）与 $\nu_j \ge 0$（$\nu_j \le \lambda_- \le \lambda_+$，电通量谱隙 $m_{\mathrm{el}} = -\ln(\lambda_-/\lambda_+)$）：
   - **精确对数凸性**：$\forall m, n \in \mathbb{N},\; (\sum_i \mu_i^{m+n})^2 \le (\sum_i \mu_i^{2m})(\sum_i \mu_i^{2n})$；
   - **无 Hilbert 空间维数因子的指数衰减界**：
     $$\forall L_0, k \in \mathbb{N}, \qquad \frac{Z_-(L_0 + k)}{Z_+(L_0 + k)} \;\le\; \frac{Z_-(L_0)}{\lambda_+^{L_0}}\, e^{-m_{\mathrm{el}} k}.$$
     由此在任意有限空间环面 $T_L^3$ 与任意 $\beta > 0$ 下，只要由 Perron–Frobenius 有 $\lambda_- < \lambda_+$，即得沿时间轴 $L_0 \to \infty$ 时 $F_{\mathrm{tw}}(L_0, L_1, L_2, L_3; \beta) \to 0$ 指数衰减。
3. **横向 $x_2$-磁转移矩阵双侧挟逼与电磁二象性推论**：沿垂直于扭转面 $(0, 1)$ 的 $x_2$ 轴审视同一配分函数（$Z_0 = \sum_k \alpha_k^{L_2}$、$Z_{\mathrm{tw}} = \sum_l \beta_l^{L_2}$、磁涡旋单位长度能量 $m_{\mathrm{mag}} = -\ln(b_{\max}/a_{\max})$），严格成立
   $$m_{\mathrm{mag}} L_2 - \ln\frac{Z_{\mathrm{tw}}(L_2)}{b_{\max}^{L_2}} \;\le\; F_{\mathrm{tw}}(L_2) \;\le\; m_{\mathrm{mag}} L_2 + \ln\frac{Z_0(L_2)}{a_{\max}^{L_2}}.$$
   - **双试金石分离**：在 4D 自由 Maxwell 与紧致 $U(1)$ 库仑相（$F_{\mathrm{tw}} \ge 2\beta$），$r_{\mathrm{el}} = \tanh(F_{\mathrm{tw}}/2) \ge \tanh(\beta)$ 跨体积钉死（例如 $\beta=1.50$ 处 $\ge 0.9051$，$\beta=2.00$ 处 $\ge 0.9640$，零弦张力）；而在 4D `SU(2)` Vol I HK 实测 $T_2^4 \to T_3^4$ 中，$\beta=1.50$ 处 $r_{\mathrm{el}}$ 骤降 **`6.11×`**（`0.5718 → 0.0936`），$\beta=2.00$ 处骤降 **`1.94×`**（`0.8873 → 0.4584`）。

## 2. 数值核验（`p2_r557_m47m_anisotropic_em_transfer_duality_and_string_tension_cert.py`）

经 `tools/mem_guard.ps1` 运行（`peak=0MB`, `elapsed=0.2s`, `EXIT=0`, `VIOLATIONS=0`）：
- **Part 1**：`500` 组随机 $(Z_+, Z_-)$，`tanh` 恒等式误差 `1.128e-16`，双侧挟逼零违例；
- **Part 2**：`300` 组随机 PSD 谱，`2k`-倍增对数凸性与无维数指数衰减界零违例；
- **Part 3**：`300` 组随机横向磁谱双侧挟逼零违例；
- **Part 4**：实测 Vol I HK `SU(2)` vs 紧致 `U(1)` $r_{\mathrm{el}}$ 严格分离零违例。

## 3. 诚实边界（`§2.1`）

本轮无条件闭合了各向异性 4-环面上的电磁转移矩阵精确双曲对偶与无维数指数衰减链；证明固定 $\beta_0 \in (0.7218, 7)$ 下各向同性体 $T_L^4$ 的 $m_{\mathrm{el}}(L) \cdot L \to \infty$（即弦张力 $\sigma(\beta_0) > 0$）仍属 `M4-6-Bridge [C]`。
