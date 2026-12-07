> goal `2B-B` · 第 561 轮 · 2026-12-07
> 状态: [T]（全四部 Lean 4 第一性原理证明 `0 sorry` + `p2_r561_m47q` `VIOLATIONS=0`；`M4-6-Bridge` 仍为 `[C]`）· 前置: `docs/R560-M4-7P-CONTINUOUS-COMMUTATOR-HOMOTOPY-AND-U1-BARRIER.md`
> 撤回声明: 无撤回

# 第 561 轮 · `M4-7q [T]`：非阿贝尔螺旋模量（Helicity Modulus）涨落–耗散恒等式、偶/$\pi$-对称驻点、Jensen 变分界与 Taylor 积分上界

## 1. 定理主干（`nonabelian_helicity_modulus_fdt_jensen_and_taylor_ibp_m4_7q`）

在 `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` 中从第一性原理（仅 `[propext, Classical.choice, Quot.sound]`，零 `sorry`，适用全部有限构型空间 $\Omega$、全部正权 $w_x > 0$ 与全部二次可微族 $S(\alpha, x)$）证明：

1. **精确一阶力期望与二阶螺旋模量（抗磁–顺磁涨落–耗散恒等式）**：设 $Z(\alpha) = \sum_x w_x e^{-S(\alpha, x)}$、$F(\alpha) = -\ln(Z(\alpha)/Z(0))$、Gibbs 概率 $p_\alpha(x) = w_x e^{-S(\alpha, x)} / Z(\alpha)$，则
   $$F'(\alpha) = \mathbb{E}_\alpha[S'(\alpha)], \qquad \Upsilon(\alpha) := F''(\alpha) = \mathbb{E}_\alpha[S''(\alpha)] - \mathrm{Var}_\alpha\!\big(S'(\alpha)\big).$$
2. **偶性与 $\pi$-对称驻点**：若 $F(-\alpha) = F(\alpha)$ 与 $F(\pi - \alpha) = F(\alpha)$（正是 `M4-7p` 连续 `SO(3)` 伴随旋转 $\mathrm{Ad}_{g_1(\alpha)}$ 的精确对称性），则 $F'(0) = 0$ 且 $F'(\pi/2) = 0$。
3. **无条件 Jensen 变分上界**：对一切 $\alpha \in \mathbb{R}$，
   $$F(\alpha) - F(0) \;\le\; \mathbb{E}_0\big[S(\alpha) - S(0)\big].$$
4. **螺旋模量二次上界与 4D 自由 Maxwell / 紧致 `U(1)` 精确饱和**：若 $F(0) = 0$、$F'(0) = 0$ 且在 $[0, \pi/2]$ 上处处满足 $F''(\alpha) \le \Upsilon_{\max}$，则由二阶导数比较直接得
   $$F_{\mathrm{tw}} = F\!\Big(\frac{\pi}{2}\Big) \;\le\; \frac{\pi^2}{8}\,\Upsilon_{\max}.$$
   - **双试金石分离**：在 4D 自由 Maxwell / 紧致 $U(1)$ 库仑相（`M4-7p` $S(\alpha) = (8/\pi^2)\beta\alpha^2$），$\Upsilon(\alpha) \equiv (16/\pi^2)\beta$，代入精确饱和 $F_{\mathrm{tw}} = (\pi^2/8)(16/\pi^2)\beta = 2\beta$；而在 4D `SU(2)` 质量隙禁闭相中，色流顺磁方差与抗磁项指数抵消（$\Upsilon_{\max} = O(e^{-m L})$），从而 $F_{\mathrm{tw}} \le (\pi^2/8)\Upsilon_{\max} \to 0$。

## 2. 数值核验（`p2_r561_m47q_nonabelian_helicity_modulus_fdt_and_ibp_cert.py`）

经 `tools/mem_guard.ps1` 运行（`peak=31MB`, `elapsed=0.5s`, `EXIT=0`, `VIOLATIONS=0`）：
- **Part 1**：`200` 组随机偶/$\pi$-对称族：$F'(0) = F'(\pi/2) = 0$、`d1_err = 1.07e-9`、`d2_err = 1.28e-5`、`ibp_err = 4.46e-14`、`j_slack = +5.39e-4`，`0` 违例；
- **Part 2**：4D 自由 Maxwell / 紧致 `U(1)` $\Upsilon = (16/\pi^2)\beta \Rightarrow F_{\mathrm{tw}} = 2\beta$ 全交叉窗精确饱和，`0` 违例。

## 3. 诚实边界（`§2.1`）

本轮无条件证毕连续同伦族上的非阿贝尔螺旋模量涨落–耗散恒等式、Jensen 变分界与 $(\pi^2/8)\Upsilon_{\max}$ 扭转自由能上界；在交叉窗 `(0.7218, 7)` 内对 4D `SU(2)` 证明大体积抗磁–顺磁指数抵消 $\Upsilon_{\max}(L) \to 0$ 仍属 `M4-6-Bridge [C]`。
