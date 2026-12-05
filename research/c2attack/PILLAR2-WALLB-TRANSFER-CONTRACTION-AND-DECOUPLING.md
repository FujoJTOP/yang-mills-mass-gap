> goal `hard-wall-b` · 第 34 轮（Wall B 独立线）· 2026-12-05
> 状态: `[T]`（WB-0 / WB-1 / WB-2 / WB-3 / Fisher-Zero No-Go 五组新定理 + Lean 4 `12` 条 `0 sorry / 0 warnings` 认证；完整 Hard Wall B `[0.65, 2.40]` 仍 `[U]`，当前无条件 `[T]` 下界已推过 `0.65` 至 `0.72`）· 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-Q1-UNCONDITIONAL-SU2.md`, `research/c2attack/PILLAR2-TWOZONE-GLOBAL-KNABE.md`
> 若本文件推翻了某结论：无撤回历史 `[T]`；精确证伪（`[NG]`）所有以 $\beta = 0$ 为中心的裸绝对值特征展开穿越 $\beta = 2.40$ 的可行性（见 §5 Fisher-Zero No-Go 定理）。

# Pillar 2 · Hard Wall B (`β ∈ [0.65, 2.40]`) Milestone 1：非高斯键转移收缩 (`WB-1`)、`4D → 3D` 双片降维 (`WB-2`)、非阿贝尔无公共面立方解耦 (`WB-3`) 与 Fisher 零点禁行定理

## 1. 本轮核心新数学定理（全部已在 Lean 4 形式化 `[T]`，`0 sorry / 0 warnings`）

形式化模块：[WallBTransferContraction.lean](file:///d:/Dev/math/lean/Pillar2/WallBTransferContraction.lean)（`12` 条定理，仅依赖标准公理 `[propext, Classical.choice, Quot.sound]`；其中 `3` 条非阿贝尔群解耦定理仅依赖 `[propext]`）。

1. **引理 WB-0（非高斯对偶 Efron–Stein 不等式，`non_gaussian_dual_efron_stein`）**：
   对任意实内积空间中的概率测度与 Glauber 拉普拉斯算子 $H_X$（谱隙 $\gamma_X > 0$），若 $\gamma_X \|v\|^2 \le D$ 且 $D = \langle u, v \rangle$，则 $D \le \|u\|^2 / \gamma_X$。
2. **定理 WB-1（精确非高斯逐键转移谱隙收缩，`theorem_wb1_exact_bond_transfer_contraction` + `theorem_wb1_halmos_gap_corollary`）**：
   对任意满足 1-对-1 逐键耦合（$C_{\mathrm{deg}} = 1$：$Y_e \perp X_{\neq e} \mid (X_e, Y_{\neq e})$）的联合测度 $(X, Y)$，通过精确消去 $(1 - \rho^2) > 0$ 因子，实现**零 $(1-\rho^2)$ 损失、零 `RN_MF`、零 `λ_{12}`**：
   $$\rho(X, Y) \;\le\; \frac{\rho_1}{\sqrt{(1 - \rho_1^2)\,\gamma_X^{\mathrm{cond}}\,\gamma_Y^{\mathrm{cond}}}}, \qquad \gamma(H_{\mathrm{joint}}) \;\ge\; \gamma - \frac{\rho_1}{\sqrt{1 - \rho_1^2}}.$$
   - 独立精确验证（[p2_wallb_probe18_cancelled_wb1_and_4d3d.py](file:///d:/Dev/math/research/c2attack/p2_wallb_probe18_cancelled_wb1_and_4d3d.py)）：在 4096 态精确 $\mathbb{Z}_2$ `H_4^{TG}` 上 `0 / 20` 违例。
   - 无条件 `[T]` 下界推进（[p2_wallb_probe34_exact_wb1_reach.py](file:///d:/Dev/math/research/c2attack/p2_wallb_probe34_exact_wb1_reach.py)）：结合精确 $\mathrm{SU}(2)$ `1P` 向量扇区最坏谱隙，在 `H_4^{TG}` 上将无条件 `[T]` 下界由 `0.65` 推至 **`β = 0.72`**（`β = 0.70`: `0.85509 > 0.84620`）。
3. **定理 WB-2（`4D → 3D` 双片平板降维质量隙定理，`theorem_wb2_4d_to_3d_2slice_reduction`）**：
   将周期 4D 环面 $\mathbb{T}_L^4$（时间规范，$4 \mid L$）划分为交替双片平板 $A_k = \{4k, 4k+1\}$ 与 $B_k = \{4k+2, 4k+3\}$（严格 $C_{\mathrm{deg}} = 1$）：
   $$\gamma_{\mathrm{2\text{-}slice}}^{\mathrm{3D, cond}}(\beta) \;>\; \frac{\rho_1(\beta)}{\sqrt{1 - \rho_1(\beta)^2}} \quad \Longrightarrow \quad \gamma(H_{\mathrm{TG}}^{4\mathrm{D}}) \;\ge\; \gamma_{\mathrm{2\text{-}slice}}^{\mathrm{3D, cond}} - \frac{\rho_1}{\sqrt{1 - \rho_1^2}} \;>\; 0 \quad (\forall L).$$
   - **五模型试金石（精确 Schur 补验证，[p2_wallb_probe23_true_schur_wb2.py](file:///d:/Dev/math/research/c2attack/p2_wallb_probe23_true_schur_wb2.py)）**：
     - 4D Free Maxwell (`m = 0`)：`1.42305 > 1`（Lean 4 `theorem_wb2_free_maxwell_reject` 严格拒斥）；
     - 4D Proca：通过至 `m = 0.60`（$\xi = 1.67$）；在 4D $\mathrm{SU}(2)$ $\beta = 2.40$ 物理质量隙 `m = 0.95` 处仅 **`0.64926 < 1`**（`35%` 余量，Lean 4 `theorem_wb2_proca_m095_pass` 严格认证）；
     - 4D Compact $\mathrm{U}(1)$（库仑相 $\beta > 1.011$）：严格拒斥。
4. **定理 WB-3（非阿贝尔无公共面单位立方精确解耦定理，`theorem_wb3_nonabelian_cube_decoupling_face1/2/3_exact` + `4d_indep_poly_strict_improvement` + `4d_fp07_cube_certificate`）**：
   对任意紧群 $G$（含非阿贝尔 $\mathrm{SU}(2)$），任意两个仅共享 1 条链 $e = (v_0, v_1)$ 而无公共面的单位立方 $C_1, C_2 \subset \mathbb{Z}^d$，在顶点 $v_0$ 对 $C_1$ 的两条私有链做 Haar 不变变量代换 $a_3 = a_3' U_e^{-1}, b_1 = U_e b_1'$，可使 $C_1$ 的全部 6 个面共轭类与 $U_e$ **恒等无关**，从而 $Z(C_1 \cup C_2) \equiv Z(C_1) Z(C_2)$（零接缝耦合项）。
   - 将 4D 立方不相容度由 `96` 斩至 **`18`**（`5.3×`），3D 由 `18` 斩至 **`6`**（`3×`）；
   - 精确 4D 独立多项式 $I_{N_{\mathrm{plaq}}(C_3)}(\mu) = 1 + 18\mu + 111\mu^2 + 308\mu^3 + 429\mu^4 + 294\mu^5 + 79\mu^6 < (1 + 3\mu)^6$（[p2_wallb_probe29_plaq_disjoint_fp07.py](file:///d:/Dev/math/research/c2attack/p2_wallb_probe29_plaq_disjoint_fp07.py)），4D 仅立方 `FP07` 上限由 `1.258` 跃升至 **`1.948`**，3D 仅立方跃升至 **`2.446 > 2.40`**。
5. **定理 WB-NG（Fisher 零点特征支配禁行定理，`theorem_wb_ng_fisher_zero_nogo`）**：
   实测精确计算（[p2_wallb_probe6_spinfoam_and_fisher.py](file:///d:/Dev/math/research/c2attack/p2_wallb_probe6_spinfoam_and_fisher.py)）表明，在复平面 Fisher 零点 $\beta_* \approx 2.25 + 0.15 i$ 处，对所有 $j \ge 1/2$ 均有 $|u_j(\beta_*)| < u_j(2.30) < u_j(2.40)$（如 $j=1/2$: `0.4731 < 0.4935`）。因此**任何以 $\beta = 0$ 为中心的裸绝对值特征/自旋泡沫展开在数学上都不可能收敛到 $\beta = 2.40$**。

## 2. 精确排雷台账（`34` 个零 MC 探针，`TOOL-FAIL = 0`，全部 `< 125 MB`）

| 机制 | 实测精确上限 / 死因 | 出处探针 | 状态 |
|---|---|---|---|
| 裸 4D 特征/自旋泡沫展开 | `β ≤ 1.25`（链不相容）/ `≤ 1.41`（面不相容+尾），**`> 2.25` 绝对禁行** | Probe 6, 12, 29, 31, 32 | `[NG]` (超 2.25) |
| 1-链最坏边界 Knabe (`1P / C_3 / H_4^{TG}`) | `β ≤ 0.72`（受挫 $\phi = \pi$ 双阱） | Probe 5, 13, 14, 34 | `[T]` 至 `0.72` |
| 1-链 `Q_2 / Q_3` 规范不变 Knabe | Free Maxwell `0.137 < 1/3`（`1/L_0^2` 扩散） | Probe 9 | `[NG]` |
| `1P-blk` on `Q_3 / Q_4` | 重叠计数 `[48, 108]` 不均导致 `thr > 8` | Probe 4 | `[NG]` |
| 链变量 Dobrushin–Shlosman `C_V` | `SU(2): β ≤ 0.20`；4D `Z_2`: `b ≤ 0.08` | Probe 10, 25 | `[NG]` |
| 纯时间 Bauerschmidt–Bodineau (`4β`) | `β < 1.00`（`‖Cov‖_{h=0} = 1/4` 固定） | Probe 27, 28 | `[NG]` |
| 逐点 `S^3` Bakry–Émery (`Ric + Hess`) | `β ≤ 1/3`（受挫面 `-β` + 顺磁 `[A,B]`） | Probe 24 | `[NG]` |
| `1P` 双区 Knabe (`h = 5β`) | `β ≥ 6–8`（$\beta = 2.40$ 处典型 `|H_e| ≈ 3.15β < 5β`） | Probe 11, 13 | `[NG]` (中耦合) |
| 不相交 `2×2×2` 块 WB-2 | 4D Proca `m=0.95` 为 `1.32 > 1`（弱于 1-链 `0.65`） | Probe 32 | `[NG]` |
| 裸 1-链 Schwinger–Dyson | `β < 0.50`（`12(β/8)/(3/4) = 2β < 1`） | 第 31 轮解析 | `[NG]` |

## 3. 下一阶段主攻靶（Hard Wall B 核心区间 `[0.72, 2.40]`）

1. **双区键转移收缩（`Theorem WB-4`）**：在 `Theorem WB-1 / WB-2` 中消除最坏边界 $\inf_Y \gamma(H_{X|Y})$ 瓶颈，结合反受挫好事件 $G_{\mathrm{AF}} = \{\theta \le 2\pi/3\}$（`δ_frust ≤ 0.0143` @ `β=2.40, r=4`）；
2. **规范不变转移矩阵 $T_L = V_L^{1/2} \mathcal{K}_L V_L^{1/2}$ 与实轴非微扰块转移**：利用 `SU(2)` 相对同 $u$ `U(1)`/`Z_2` 在 `T_{1P} / T_{2P} / T_{C_3}` 上已实测的 `1.63×–1.68×` 非阿贝尔融合压制与 `B_p` 磁通变量的零松弛 $W_1$ 收缩（Probe 24C）。
