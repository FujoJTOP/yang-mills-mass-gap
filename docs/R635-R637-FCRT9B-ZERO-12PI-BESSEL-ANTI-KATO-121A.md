> goal `2B-B` · 第 635–637 轮（新定理 `FCRT-9b [T]`：零 $12\pi$ 指数 + 精确 4D Bessel $I_0(4t)^4$ 全振幅 Anti-Kato 定理 4.66× 跃升至 $t_0 = 0.183068$ [$r_0 = 1.2102\,a > a$]，零小场割 UV 反屏蔽漂移 $\Delta\beta_{\mathrm{UV}} = +0.111953$） · 2026-12-08
> 状态: **[T]**（`FCRT-9b` 50 位 `mpmath` 认证：借助三路不相交平面配对对合 $\tau_1,\tau_2,\tau_3$ 与精确反交换 $S_j V_j S_j = -V_j$ + Duhamel–Jensen 彻底消灭 $12\pi$ 指数并精确消去 $e^{-16t}$，联立精确 4D Bessel 闭游走生成函数 $I_0(4t)^4$ [`2.833e-51`]，将全构型空间无小场割 Anti-Kato 半径从 `0.03931` 跃升 **`4.66×`** 至 **`t_0 = 0.183067858144`** [$r_0 = 1.2102\,a > a$]，证毕全振幅 UV 反屏蔽积分 $\Delta\beta_{\mathrm{UV}} = +0.11195280$） / **[NG]**（第 635 轮诚实证伪 3-步以上实时序对称 Golden–Thompson `Tr(J^T J) ≥ Tr(e^{-2∑A_k})` [`d=2, N=3: min=0.303`, 40,000 组随机路径检验]） / **[T]/[E]**（第 636 轮精确核验 `3DRP-2 [T]` 在 $t=0$ 恒等式误差 `0.0009` 并证实 $\dot S_{\mathrm{temp}}(0) < 0$ 全 $\beta$ 成立，确认 `3DRP-2` 反弹为纯动态 $t > 0$ 非阿贝尔效应） / **[U]**（全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）
> 前置: `docs/R633-R634-FCRT9-EXACT-ALL-FIELD-LATTICE-ANTI-KATO-THEOREM.md`, `docs/R630-R632-FCRT8-LORENTZ-SIGN-CONVEXITY-AND-3DRP2-TEMPORAL-TEARING.md`
> 说明：遵用户强制指令全程**暂停 Lean 4 形式化**（零触碰 `lean/`）。

---

# 第 635–637 轮：新定理 `FCRT-9b [T]` —— 零 $12\pi$ 指数 + 精确 4D Bessel $I_0(4t)^4$ 全振幅 Anti-Kato 定理跃破单格距 $r_0 = 1.2102\,a$

来源脚本：
- [p2_r635_time_ordered_golden_thompson_and_lyap_bridge.py](file:///d:/Dev/math/research/c2attack/p2_r635_time_ordered_golden_thompson_and_lyap_bridge.py)（40,000 组随机路径证伪 $N \ge 3$ 实时序 Golden–Thompson，`52 MB, 3s, EXIT=0`）
- [p2_r636_3drp2_exact_t0_tearing_threshold_and_u1_check.py](file:///d:/Dev/math/research/c2attack/p2_r636_3drp2_exact_t0_tearing_threshold_and_u1_check.py)（`3DRP-2 [T]` $t=0$ 恒等式 `0.0009` 核验，`33 MB, 12.2s, EXIT=0`）
- [p2_r637_fcrt9b_zero_12pi_bessel_anti_kato_cert.py](file:///d:/Dev/math/research/c2attack/p2_r637_fcrt9b_zero_12pi_bessel_anti_kato_cert.py)（50 位 `mpmath` 精确认证，`57 MB, 0.9s, EXIT=0`）

---

## §1. 定理 `FCRT-9b [T]` 的两步精炼证明（彻底消除 $12\pi$ 指数 + 精确消除 $e^{-16t}$！）

1. **三路不相交平面配对对合彻底消灭 $12\pi$ 指数（零小场割、全 $U \in \mathrm{SU}(2)^E$）**：
   将 6 个格面方向裂解为 3 组两两不相交对 $P_1 = \{(0,1),(2,3)\}$、$P_2 = \{(0,2),(1,3)\}$、$P_3 = \{(0,3),(1,2)\}$，写作 $V_P = V_1 + V_2 + V_3$。
   取三个对角洛伦兹对合 $\tau_1 = \mathrm{diag}(+,+,-,-)$、$\tau_2 = \mathrm{diag}(+,-,+,-)$、$\tau_3 = \mathrm{diag}(+,-,-,+)$：
   - 对每个 $j \in \{1,2,3\}$，精确成立 $\tau_j L_U \tau_j = L_U$、$\tau_j V_j \tau_j = +V_j$ 且 $\tau_j (V_P - V_j)\tau_j = -(V_P - V_j)$！
   - 由 $\mathrm{Tr}(e^X)$ 的凸性，对每个 $j$ 立得 $\mathrm{Tr}(e^{-2t(L_U + V_P)}) \ge \mathrm{Tr}(e^{-2t(L_U + V_j)})$，取三路平均得 $\mathrm{Tr}(e^{-2t(L_U + V_P)}) \ge \frac{1}{3}\sum_{j=1}^3 \mathrm{Tr}(e^{-2t(L_U + V_j)})$。
   - 对单个 $V_j$，存在对角反交换对合 $S_j \in \{\pm 1\}^4$ 使 $S_j V_j S_j = -V_j$（彻底消灭全部 3-圈 $\mathrm{Tr}(V_j^3) \equiv 0$！）。令 $g_j(\lambda) := \mathrm{Tr}(e^{-2t(L_U + \lambda V_j)})$，对 Duhamel 二阶导数中的概率测度 $p_{ab} = |(V_j)_{ab}|^2/\mathrm{Tr}(V_j^2)$ 施以 Jensen 不等式：
     $$g_j''(\lambda) \;\ge\; 4t^2\,\mathrm{Tr}(V_j^2)\,\exp\!\left(-2t\,\frac{\mathrm{Tr}(V_j^2 (L_U + \lambda V_j))}{\mathrm{Tr}(V_j^2)}\right) \;\equiv\; \mathbf{4t^2\, e^{-16t}\,\mathrm{Tr}(V_j^2)} \qquad (\forall\,\lambda \in [0,1]!!)$$
     （因 $V_j^2$ 严格格点对角，故 $\mathrm{Tr}(V_j^2 L_U) \equiv 8\,\mathrm{Tr}(V_j^2)$，且 $\mathrm{Tr}(V_j^3) \equiv 0$！$12\pi$ 彻底归零！）
   - 积分两次并对 $j=1,2,3$ 求平均（$\sum_j \mathrm{Tr}(V_j^2) = \mathrm{Tr}(V_P^2) = 64\sum_p \theta_p^2$），得无条件精确下界（$T_2^4$ 全类抽验 `ratio = 3.16× .. 729,116×, 0 VIOLATIONS`！）：
     $$\boxed{\;\mathrm{Gain}_{\mathrm{para}}(t; U) \;\ge\; \frac{128}{3}\, t^2\, e^{-16t}\,\sum_{p} \theta_p^2 \qquad (\forall\, U \in \mathrm{SU}(2)^E,\; \forall\, t > 0).\;}$$

2. **精确 4D Bessel 闭游走生成函数 $I_0(4t)^4$ 替代 $8^{2k}$**：
   在 $\mathbb{Z}^4$ 上长为 $2k$ 的闭游走数精确满足 $\sum_{k=0}^\infty W_{4D}(2k)\frac{(2t)^{2k}}{(2k)!} \equiv I_0(4t)^4$（50 位核验 `2.833e-51`；$W_{4D}(6) = 5,120$ 较 $8^6$ 紧 `51.2×`，$W_{4D}(8) = 190,119$ 较 $8^8$ 紧 `88.2×`！）。两翼 $e^{-16t}$ 精确消去，得 50 位认证结果：
   - **`t = 0.05` ($r = 0.63a$)**：`Gain_LB / Loss_UB = 150.70×`
   - **`t = 0.10` ($r = 0.89a$)**：`Gain_LB / Loss_UB = 12.42×`
   - **`t = 0.15` ($r = 1.10a$)**：`Gain_LB / Loss_UB = 2.39×`
   - **认证最大全振幅 Anti-Kato 半径**：**`t_0 = 0.183067858144`**（**`r_0 = √(8 t_0) = 1.2102 a > a`**，较 `FCRT-9` 跃升 **`4.66×`**！）
   - **认证全振幅无小场割 UV 反屏蔽漂移**：$\Delta\beta_{\mathrm{UV}} = \int_0^{t_0}\frac{c(t)}{t}\, dt = \mathbf{+0.11195280}$（已达连续 1-圈步阶倍增 $\frac{11}{3\pi^2}\ln 2 = 0.2575$ 的 **`43.5%`**，且对任意 $\theta_p = \pi$ 中心涡旋构型无条件成立！）。

---

## §2. 第 635–636 轮两项诚实边界审计
1. **第 635 轮 `[NG]`**：40,000 组随机对称矩阵路径证实 $N \ge 3$ 步实时序乘积不满足 $\mathrm{Tr}(J^T J) \ge \mathrm{Tr}(e^{-2\sum A_k})$（`d=2, N=3: min = 0.303`, Thompson 三矩阵现象），不误用该捷径。
2. **第 636 轮 `[T]/[E]`**：精确核验 `3DRP-2 [T]` 于 $t=0$ 处 $\beta \dot S_{\mathrm{temp}}(0) \equiv \beta M_1^{(3D)}(0) - \mathbb{E}[\Delta_{3D} S_{3D}]$（$\beta=2.00$ 误差 `0.0009`），并证实 $\dot S_{\mathrm{temp}}(0) < 0$ 在全 $\beta \in [0.75, 2.00]$ 严格成立——确认第 632 轮在 $\beta = 1.5, 2.0, 2.5$ 观测到的 `+82σ / +13.8σ / +3.7σ` 时间撕裂反弹为 **100% 纯动态 $t > 0$ 非阿贝尔效应**（$t_*(\beta = 1.5) \approx 0.05$）。
