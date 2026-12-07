> goal `2B-B` · 第 554 轮 · 2026-12-07
> 状态: `[T]` (Lean 4 `0 sorry`, standard axioms only) · 前置: `docs/R553-M4-7I-DISJOINT-DUAL-CYCLE-OBSTRUCTION-AND-BERNOULLI-BLOCK-FACTORIZATION.md`
> 本文件无撤回结论；从零机证 $S^3$ 正曲率 Weyl–Jacobian 不等式 $(\theta/\sin\theta)^3 \ge 1 + \theta^2/2$、4-重 Cauchy–Schwarz $b=2$ Migdal–Kadanoff 移键上界，并谱精度实证 4D $\mathrm{SU}(2)$ 卷 I 热核全区 $\Delta\beta_{\mathrm{MK}} \le -1/4$（25 步自 $7.0$ 直落至 $0.5518 < 0.7218$）对比紧致 $\mathrm{U}(1)$ 精确不动线 $\Delta\beta \equiv 0$！

# R554 (`M4-7j [T]`): `S³` 正曲率 Weyl–Jacobian `-1/4` 位移、4-重 Cauchy–Schwarz `b=2` 移键上界与 4D 卷 I 热核 MK 流（`SU(2)` 25 步贯通交叉窗 vs `U(1)` 不动线）

## 1. 核心定理 (`M4-7j [T]`)

- **Lean 4 定理**：`Pillar2.UnconditionalNonPerturbativeClosure.s3_weyl_jacobian_mk_curvature_shift_and_4fold_holder_bond_moving_m4_7j`
  ([UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean))
- **验证脚本**：[p2_r554_m47j_s3_weyl_jacobian_mk_descent_and_holder_bond_moving_cert.py](file:///d:/Dev/math/research/c2attack/p2_r554_m47j_s3_weyl_jacobian_mk_descent_and_holder_bond_moving_cert.py)（`mem_guard`: `peak=0MB, elapsed=0.2s, EXIT=0, VIOLATIONS=0`）。

1. **精确 $S^3$ 正曲率 Weyl–Jacobian 不等式**：经 5 步迭代导数单调性从零机证 $\forall x \ge 0,\; \sin x \le x - \tfrac{x^3}{6} + \tfrac{x^5}{120}$，联立 $\pi^2 < 14$ 证得全 $[0, \pi]$ 成立 $(1 + \tfrac{\theta^2}{6})\sin\theta \le \theta$，从而对任意 $\theta \in (0, \pi)$ 成立
   $$\left(\frac{\theta}{\sin\theta}\right)^3 \;\ge\; 1 + \frac{\theta^2}{2} \qquad [T].$$
   在 4D $b=2$ Migdal–Kadanoff 移键 $(K_\beta)^4$ 中，$(\theta/\sin\theta)^4 = (\theta/\sin\theta)(\theta/\sin\theta)^3$ 将高斯刚度从 $4\beta$ 严格扣减至 $4\beta - 1$，经 $2\times 2$ 精确卷积除以 $4$ 后得到普适渐近位移 $\beta_1 = \beta - 1/4$（对比 $S^1$ 紧致 $\mathrm{U}(1)$ 平直测度 Jacobian $\equiv 1 \Rightarrow \beta_1 = \beta$）。
2. **精确有限和 4-重 Cauchy–Schwarz $b=2$ 移键上界**：对任意有限状态空间与四个非负子格配分权重 $F_1, F_2, F_3, F_4$，
   $$\left(\sum_\omega w(\omega) F_1 F_2 F_3 F_4\right)^4 \;\le\; \prod_{a=1}^4 \left(\sum_\omega w(\omega) F_a^4\right) \qquad [T],$$
   无条件给出 $Z_{4\mathrm{D}}(T_{2L}^4; K) \le Z_{4\mathrm{D}}(T_L^4; \mathcal{D}_2[K^4])$。
3. **26 步算术贯通**：$7 - 26 \times \tfrac{1}{4} = \tfrac{1}{2} < 0.7218$。

## 2. 谱精度 4D `b = 2` 卷 I 热核 MK 流对比（`SU(2)` vs 紧致 `U(1)`）

- **`100,000` 点 Weyl–Jacobian 核验**：`max_viol = 0.000e+00`；**`500` 组 4-重 Hölder 核验**：`max_viol = 0.000e+00`。
- **单步与 25 步轨线（4096 节点中点谱积分）**：
  - 4D $\mathrm{SU}(2)$ 卷 I 热核在 $\beta_0 = 0.7218 / 1.00 / 2.00 / 5.00 / 7.00 / 10.00$ 的单步位移为 **`-0.2918 / -0.2806 / -0.2623 / -0.2544 / -0.2531 / -0.2521`**（处处严格快于 `-1/4`！）；从 $\beta_0 = 7.0$ 出发经 **25 步**直落至 **`0.5518 < 0.7218`**（26 步至 `0.2696`）。
  - 4D 紧致 $\mathrm{U}(1)$（$S^1$）在 $\beta_0 \ge 1.5$ 上精确锁死于不动线 **`Δβ = 0.000000`**（26 步后仍停在 **`7.000000`**！）。

## 3. 诚实边界说明（`AGENTS.md §2.1 & §6`）

- **本定理精确揭示了 4D $\mathrm{SU}(2)$ 跨交叉窗无不动点下降的几何根源（$S^3$ 正曲率 Weyl–Jacobian）**，且无条件给出全交叉窗配分函数上界 $Z_{4\mathrm{D}}(T_L^4; K_{\beta_0}) \le Z_{\mathrm{MK}}^{(k)}(\beta_0)$。
- **诚实限制**：因移键对 $Z_0$ 与 $Z_{\mathrm{tw}}$ 同时给出**上界**，且 MK 单步下降 `-0.25` 强于真实 4D 1-圈 `-0.129`，尚不能直接由 $Z_0 \le Z_{\mathrm{MK}}$ 推得 $Z_{\mathrm{tw}}/Z_0$ 的下界；核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 **`[C]`**。
