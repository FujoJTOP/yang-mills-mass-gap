> goal `2B-B` · 第 559 轮 · 2026-12-07
> 状态: [T]（全三部 Lean 4 第一性原理证明 `0 sorry` + `p2_r559_m47o` `VIOLATIONS=0`；`M4-6-Bridge` 仍为 `[C]`）· 前置: `docs/R558-M4-7N-ADJOINT-APBC-ISOMORPHISM-AND-4D-CASIMIR.md`, `docs/R557-M4-7M-ANISOTROPIC-EM-TRANSFER-DUALITY-AND-STRING-TENSION.md`
> 撤回声明: 无撤回

# 第 559 轮 · `M4-7o [T]`（`880` 公开定理里程碑）：二进 Chebyshev–双曲格点行列式精确因式分解、`coth²(Lμ/2)` 指数 Casimir 挟逼与 4D 有质量 Ad-APBC 指数坍缩

## 1. 定理主干（`chebyshev_hyperbolic_det_ratio_and_massive_4d_casimir_collapse_m4_7o`）

在 `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` 中从第一性原理（仅 `[propext, Classical.choice, Quot.sound]`，零 `sorry`，零 `Polynomial` 导入，适用全部二进体积 $L = 2^m$ 与全部 $\mu > 0$）证明：

1. **精确二进复因式分解与 1D 格点行列式**：对一切 $m \in \mathbb{N}$、$z \in \mathbb{C}$、$\theta \in \mathbb{R}$ 以 12 行归纳法证毕
   $$\prod_{k=0}^{2^m - 1} \Big(z - e^{i(\theta + 2\pi k)/2^m}\Big) = z^{2^m} - e^{i\theta},$$
   取 $\theta = 0, \pi$ 与 $z = e^\mu$ 并结合单模恒等式 $4\sin^2(\phi/2) + 4\sinh^2(\mu/2) = e^{-\mu}|e^\mu - e^{i\phi}|^2$，精确导出 PBC 与 APBC 格点行列式：
   $$\prod_{k=0}^{L-1}\Big(4\sin^2\!\frac{\pi k}{L} + 4\sinh^2\!\frac{\mu}{2}\Big) = 4\sinh^2\!\frac{L\mu}{2}, \qquad \prod_{k=0}^{L-1}\Big(4\sin^2\!\frac{\pi(k+\tfrac{1}{2})}{L} + 4\sinh^2\!\frac{\mu}{2}\Big) = 4\cosh^2\!\frac{L\mu}{2}.$$
2. **精确指数 Casimir 双侧挟逼（联立 `M4-7m`）**：对一切 $L = 2^m$ 与 $\mu > 0$，
   $$4 e^{-L\mu} \;\le\; \ln\frac{\cosh^2(L\mu/2)}{\sinh^2(L\mu/2)} \;\le\; \frac{4 e^{-L\mu}}{1 - e^{-L\mu}}.$$
   由此从解析上严格解释了 `M4-7n` 中 4D 格点全部 $O(L^4), O(L^3), O(L^2), O(L)$ 体发散的精确相消。
3. **4D 有质量 Ad-APBC 指数坍缩**：对任意具有一致质量隙 $\mu_T(t) \ge \mu_0 > 0$ 的有限 3D 横向动量格点 $T$（$|T| = L^3$），
   $$0 \;\le\; \frac{1}{2}\sum_{t \in T} \ln\frac{\cosh^2(L\mu_T(t)/2)}{\sinh^2(L\mu_T(t)/2)} \;\le\; \frac{2 |T|\, e^{-L\mu_0}}{1 - e^{-L\mu_0}} \;\xrightarrow{L \to \infty}\; 0.$$
   - **双试金石分离**：4D 自由 Maxwell 与紧致 $U(1)$ 库仑相（$m = 0$）的 Casimir 和维持有限 $O(1)$ 常数（`≈ +2.35`）；而一旦产生正质量隙 $m > 0$（禁闭相 `SU(2)`），Ad-APBC 与 PBC 对数行列式差按 $O(L^3 e^{-\mu_0 L})$ 指数坍缩为零。

## 2. 数值核验（`p2_r559_m47o_chebyshev_hyperbolic_det_ratio_and_massive_casimir_cert.py`）

经 `tools/mem_guard.ps1` 运行（`peak=0MB`, `elapsed=0.2s`, `EXIT=0`, `VIOLATIONS=0`）：
- **Part 1**：`L ∈ {2, 3, 4, 6, 8, 12, 16}`、`μ ∈ {0.05, 0.2, 0.5, 1.0, 2.0}`：`pbc_err = 5.11e-15`，`apbc_err = 5.12e-15`，`ratio_err = 6.22e-15`，`0` 违例；
- **Part 2**：4D 有质量 Ad-APBC 在 `m = 0.50` 下 `d_tot` 由 `1.258 (L=4)` 指数坍缩至 `3.411e-2 (L=12)`；在 `m = 1.00` 下由 `3.360e-1 (L=4)` 坍缩至 `3.170e-4 (L=12)`（`1060×` 衰减），全满足解析包络 `ub_tot`，`0` 违例。

## 3. 诚实边界（`§2.1`）

本轮无条件证毕二进格点 Chebyshev–双曲行列式精确因式分解及有质量 Ad-APBC 指数坍缩；证明 4D 非微扰交互 `SU(2)` 在交叉窗 `(0.7218, 7)` 内自发产生一致正质量隙 $m(\beta) > 0$ 仍属 `M4-6-Bridge [C]`。
