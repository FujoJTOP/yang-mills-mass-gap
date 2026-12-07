> goal `2B-B` · 第 558 轮 · 2026-12-07
> 状态: [T]（全三部 Lean 4 第一性原理证明 `0 sorry` + `p2_r558_m47n` `VIOLATIONS=0`；`M4-6-Bridge` 仍为 `[C]`）· 前置: `docs/R556-M4-7L-STIEFEL-WHITNEY-64SECTOR-TWIST-CANCELLATION.md`, `docs/R557-M4-7M-ANISOTROPIC-EM-TRANSFER-DUALITY-AND-STRING-TENSION.md`
> 撤回声明: 无撤回

# 第 558 轮 · `M4-7n [T]`：全 $\beta > 0$ 非微扰 `S³` 四元数伴随反周期边界（Ad-APBC）精确同构、Abelian `U(1)` 伴随平凡障碍与 4D 格点 Casimir 对数行列式相消

## 1. 定理主干（`adjoint_apbc_quaternion_isomorphism_u1_obstruction_and_4d_casimir_m4_7n`）

在 `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` 中从第一性原理（仅 `[propext, Classical.choice, Quot.sound]`，零 `sorry`，零微扰近似，适用全部 $\beta > 0$ 与全部 $L \ge 2$）证明：

1. **全 $\beta > 0$ 非微扰 `S³` 四元数伴随反周期边界（Ad-APBC）精确同构**：
   设四元数 $q = (q_0, q_1, q_2, q_3) \in \mathbb{H}$，Pauli 扭转吞噬子基 $Q_1 = (0,1,0,0)$、$Q_2 = (0,0,1,0)$、$Q_3 = (0,0,0,1)$，伴随 $180^\circ$ 对合 $\mathrm{Ad}_1(q) = (q_0, q_1, -q_2, -q_3)$、$\mathrm{Ad}_2(q) = (q_0, -q_1, q_2, -q_3)$、$\mathrm{Ad}_3(q) = (q_0, -q_1, -q_2, q_3)$：
   - **共轭自同构与保范/保迹性**：对 $a \in \{1, 2, 3\}$，$Q_a q Q_a^{-1} = \mathrm{Ad}_a(q)$，$\mathrm{Ad}_a(pq) = \mathrm{Ad}_a(p)\mathrm{Ad}_a(q)$，且 $\|\mathrm{Ad}_a(q)\|^2 = \|q\|^2$、$(\mathrm{Ad}_a q)_0 = q_0$；
   - **扭转格面精确同构**：在保 Haar 测度双射 $U_e = U_{*,e} V_e$ 下，$(0,1)$-扭转格面满足
     $$-(Q_1 V_0)(Q_2 V_1)(Q_1 V_2)^{-1}(Q_2 V_3)^{-1} = \mathrm{Ad}_1(V_0)\,\mathrm{Ad}_3(V_1)\,\mathrm{Ad}_3(V_2)^{-1}\,\mathrm{Ad}_2(V_3)^{-1},$$
     其标量迹精确等于 $\big(V_0\,\mathrm{Ad}_2(V_1)\,\mathrm{Ad}_2(V_2)^{-1}\,\mathrm{Ad}_3(V_3)^{-1}\big)_0$，且在 $V_0 = V_1 = V_2 = V_3 = I$ 处严格取 $+1$（零作用量！）；
   - **横向接缝格面精确同构**：$(0,2)$ 与 $(0,3)$ 接缝格面精确化为 $\big(V_0 V_1 V_2^{-1} \mathrm{Ad}_1(V_3)^{-1}\big)_0$。
   由此对**一切 $\beta > 0$ 与一切 $L \ge 2$**，4D `SU(2)` 扭转配分函数 $Z_{\mathrm{tw}}^{(01)}(T_L^4; \beta)$ 精确同构于无扭转作用量但三色虚部 $(V^1, V^2, V^3)$ 分别满足 $((+,-), (-,+), (-,-))$ 反周期边界条件的 `Ad-APBC` 配分函数！
2. **Abelian 伴随平凡障碍（双试金石分离）**：在任意交换群 $G$ 中，对一切 $g, h, v \in G$ 有 $g v g^{-1} = v$ 与 $[g, h] = 1$（从而在 $\mathbb{R}$ 自由 Maxwell 与紧致 $U(1)$ 中 $[g_0, g_1] = 1 \neq -1$，绝不能以零作用量平坦联络实现中心扭转）。
3. **三色扭转动量谱全零模消除**：对任意 $L \ge 2$ 与三色通道 $a \in \{1, 2, 3\}$，半整数动量偏移强制全模式严格正谱隙：
   $$\lambda_1(n),\, \lambda_2(n) \;\ge\; 4 \sin^2\!\Big(\frac{\pi}{2 L}\Big) \;\ge\; \frac{4}{L^2} > 0, \qquad \lambda_3(n) \;\ge\; 8 \sin^2\!\Big(\frac{\pi}{2 L}\Big) \;\ge\; \frac{8}{L^2} > 0.$$

## 2. 数值核验（`p2_r558_m47n_adjoint_apbc_isomorphism_and_4d_casimir_cert.py`）

经 `tools/mem_guard.ps1` 运行（`peak=54MB`, `elapsed=0.9s`, `EXIT=0`, `VIOLATIONS=0`）：
- **Part 1**：`50,000` 组随机 `S³` 四元数格面：`err_ad = 0.00e+00`，`err_tw = 4.44e-16`，`err_tr = 4.44e-16`，`err_02 = 4.44e-16`，`0` 违例；
- **Part 2**：`T_2^4` 全 `96` 格面 `100` 组随机 `S³` 构型逐格面核验 `S_{tw}(U_* V) == S_{Ad-APBC}(V)`：`max_err = 3.33e-16`，`0` 违例；
- **Part 3**：`L = 2, 4, 6, 8, 10, 12` 精确 4D 格点 Casimir 对数行列式相消：`0.5 * dLogDet + 3 ln(L)` 光滑收敛于有限常数 `C_4D ≈ +2.35`（`L=6: +2.45309`, `L=8: +2.39862`, `L=10: +2.37811`, `L=12: +2.36796`），全部 $O(L^4), O(L^3), O(L^2), O(L)$ 体发散精确相消，`0` 违例。

## 3. 诚实边界（`§2.1`）

本轮无条件证明了全 $\beta > 0$ 的扭转–伴随反周期边界精确同构与全部 1-loop 体发散精确相消；将非微扰质量生成导致的 `Ad-APBC` 与 `PBC` 自由能差在交叉窗 `(0.7218, 7)` 内按 $e^{-m L} \to 0$ 严格闭合仍属 `M4-6-Bridge [C]`。
