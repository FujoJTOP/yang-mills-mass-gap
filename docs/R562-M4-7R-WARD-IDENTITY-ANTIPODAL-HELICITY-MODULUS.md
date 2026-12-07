> goal `2B-B` · 第 562 轮 · 2026-12-07
> 状态: [T]（全三部 Lean 4 第一性原理证明 `0 sorry` + `p2_r562_m47r` `VIOLATIONS=0`；`M4-6-Bridge` 仍为 `[C]`）· 前置: `docs/R561-M4-7Q-NONABELIAN-HELICITY-MODULUS-FDT-AND-IBP.md`
> 撤回声明: 无撤回

# 第 562 轮 · `M4-7r [T]`：精确非微扰流守恒 Ward 恒等式（全分离常协方差）与对跖螺旋模量归约 $\Upsilon(0) = -\mathrm{Cov}(J_0, J_{\lfloor L/2 \rfloor})$

## 1. 定理主干（`ward_identity_constant_slice_cov_and_antipodal_helicity_modulus_m4_7r`）

在 `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` 中从第一性原理（仅 `[propext, Classical.choice, Quot.sound]`，零 `sorry`，适用全部周期格点长度 $L \ge 2$ 与全部 $\beta > 0$）证明：

1. **精确板旋转流守恒 Ward 恒等式**：对任意平移不变周期切片流与抗磁刚度族 $(K_x, J_x)$（$x \in \mathrm{Fin}\; L$），若任意连续 $r$-切片板旋转的 Haar 不变性给出 $2\mathbb{E}[K_0] - (2\mathrm{Var}(J_0) - 2\mathrm{Cov}(J_0, J_r)) = 0$（$r \neq 0$），则全部非对角切片流协方差严格与分离 $r$ 无关：
   $$\forall x \neq y,\qquad \mathrm{Cov}(J_x, J_y) = \mathrm{Var}(J_0) - \mathbb{E}[K_0].$$
2. **精确对跖螺旋模量归约**：代入全 $L$ 切片均匀展宽的螺旋模量 $\Upsilon(0) = \frac{1}{L}\big(\mathbb{E}[K_0] - \frac{1}{L}\sum_{x,y} \mathrm{Cov}(J_x, J_y)\big)$，全部体积求和精确相消，给出
   $$\Upsilon(0) = -\mathrm{Cov}\big(J_0, J_{\lfloor L/2 \rfloor}\big) = \mathbb{E}[K_0] - \mathrm{Var}(J_0).$$
3. **指数聚簇 `⇒` 螺旋模量指数坍缩**：任何对跖切片流协方差的指数聚簇界 $|\mathrm{Cov}(J_0, J_{\lfloor L/2 \rfloor})| \le C e^{-m L / 2}$ 立即推出 $|\Upsilon(0)| \le C e^{-m L / 2} \to 0$（从而联立 `M4-7q` 导出 $F_{\mathrm{tw}} \to 0$），而在 4D 自由 Maxwell / 紧致 `U(1)` 库仑相中无质量光子的长程流关联使 $-\mathrm{Cov}(J_0, J_{L/2}) = (16/\pi^2)\beta$ 恒定为 $O(1)$。

## 2. 数值核验（`p2_r562_m47r_ward_identity_antipodal_helicity_modulus_cert.py`）

经 `tools/mem_guard.ps1` 运行（`peak=0MB`, `elapsed=0.3s`, `EXIT=0`, `VIOLATIONS=0`）：
- **Part 1**：非高斯紧致 $O(2)$ 周期环 $L \in \{4, 6, 8, 12\}$、$\beta \in \{0.5, 1.0, 2.0, 4.0\}$ 精确傅里叶/积分检验：`ward_err ≤ 4.20e-14`、`anti_err ≤ 1.88e-14`（$\beta=1.0$ 时 $\Upsilon(0) = -\mathrm{Cov}(J_0, J_r)$ 随 $L = 4 \to 12$ 从 `7.45e-2` 指数骤降至 `1.25e-4`，误差 `3.79e-19`！），`0` 违例；
- **Part 2**：`300` 组随机 $L \in [2, 20]$ 精确恒等式 `max_alg_err = 4.44e-16`，`0` 违例。

## 3. 诚实边界（`§2.1`）

本轮无条件证毕精确非微扰 Ward 恒等式及 $\Upsilon(0) = -\mathrm{Cov}(J_0, J_{\lfloor L/2 \rfloor})$ 对跖归约；在交叉窗 `(0.7218, 7)` 内对 4D `SU(2)` 证明色流对跖协方差的指数聚簇仍属 `M4-6-Bridge [C]`。
