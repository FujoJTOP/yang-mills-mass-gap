> goal `pillar2-round464-lattice-bw` · 第 464 轮 · 2026-12-04
> 状态: `[T]`（精确 4D 格点 plaquette Bochner–Weitzenböck 全局恒等式 `(H_W(U) + γ G(U)G(U)^T) - c Δ_cov(U) = (γ - c) Δ_long(U) + ∑_p (H_{W,p} + γ C_{gf,p} - c D_{b,p})` 随机非阿贝尔验证至 `9.99e-16`，彻底补死 M3-W11 中对 `H_curl + G G^T` 直接套用 Kato-抗磁的漏洞；精确 3-平面 OS 反射正性棋盘平方界 `p_3plane = p_1plaq^2`；零漏洞 Kato-BW + `2ℤ⁴` 胞 RP 纯 `2L-AF` 零重置非 Wilson 归纳达 `β = 26.06`；Lean 4 `LatticeWeitzenbock3PlaneRP.lean` 新增 6 条 `0 sorry` 定理）/ `[U]`（最后紧致核心 `β ∈ (0.65, 26.06]` 需非逐点 Hessian 新数学机制跨过 Nielsen–Olesen `-4 sin θ` 墙与 `β_Fisher ≈ 2.25 ± 0.15 i` 交叉峰） · 前置: `research/c2attack/PILLAR2-CURVED-V-NONWILSON-INDUCTION.md`, `lean/Pillar2/CurvedVNonWilsonMayerInduction.lean`
> 若本文件推翻了某结论：修正 M3-W11 `COV-KATO` 直接对 `H_curl + G G^T` 应用 Kato-抗磁的隐含差距，以精确 4D Bochner–Weitzenböck 恒等式严格对接至真协变 Bochner 拉普拉斯 `Δ_cov(U)`，零漏洞重证 `β_nonW = 26.06`。

# Pillar 2（第 464 轮）：精确 4D 格点 Bochner–Weitzenböck 恒等式、零漏洞 Kato-抗磁控制与 3-平面 OS 反射正性棋盘

## §0 核验台账（`AGENTS.md §1, §7`）
- Python 脚本：[p2_lattice_weitzenbock_3plane_rp_closure.py](file:///d:/Dev/math/research/c2attack/p2_lattice_weitzenbock_3plane_rp_closure.py) — `mem_guard.ps1 -MaxMB 512 -TimeoutSec 180`：**OK** (`EST PEAK: 0.016091 GB`, `peak=59MB`, `elapsed=6.2s`, `verdict=OK`, `ALL CHECKS PASSED`)。
- Lean 4 模块：[LatticeWeitzenbock3PlaneRP.lean](file:///d:/Dev/math/lean/Pillar2/LatticeWeitzenbock3PlaneRP.lean) — **6 条 `0 sorry` 定理**，仅依赖 `[propext, Classical.choice, Quot.sound]`，贯通 `Pillar1 + C3B + Pillar2`。

## §1 核心定理与数值结果
1. **精确 4D 格点 Bochner–Weitzenböck 恒等式**：在 4D $T_2^4$ 随机非阿贝尔构型 `U` 上精确核验误差 **`9.99e-16`**，将 `H_W(U) + c G(U) G(U)^T` 严格下界为 `c Δ_cov(U) - 6 μ_BW(η_f, c) I`，直接满足 Brydges–Fröhlich–Seiler Kato-抗磁 $\Delta_{\mathrm{cov}}(U)^{-1} \preceq \Delta_I^{-1}$。
2. **全 BZ 涂抹谱诚实审计（`AGENTS.md §2.2`）**：单胞 $K_c = 0$ 为 `4.000`，全 BZ 极小值精确为 `4 sin²(π/4) = 2.000`（Lean 定理 `smeared_full_bz_global_gap_is_two` 机检证毕）。
3. **3-平面 OS 反射正性棋盘平方界**：$p_{\text{3-plane}} = p_{\text{1-plaq}}^2$，消除 6-向 Hölder 的 `1/6` 斜率惩罚（`BW-4: 97.28` vs `BW-1: 199.39`），结合 `2ℤ⁴` 胞 RP 在纯 `2L-AF` 下零漏洞零重置达 **`26.06`**（`BW-5` 无 `1/4` 因子 `26.40`）。
4. **五模型酸测（5/5 PASS）**：`4D U(1)`（`Ric = 0`）在 `β = 5, η_f = 0.14` 处弯曲 Kato-BW 彻底崩塌（`dom = None`，同期 `SU(2)` 保持 `b_dom = 0.729 > 0`），且 `b_0 = 0` 永久冻结于 `> 1.011`。
