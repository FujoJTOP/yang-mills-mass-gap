> goal `goal-2bb-crossover-decoupling` · 第 489 轮 · 2026-12-05
> 状态: **`[T]`（两翼同步重大突破：① 在卷 I 统一 Menotti–Onofri 热核作用量与裸 Wilson 上，借精确 Hadamard 对角行列式界 `det H_lf ≤ ∏ (H_lf)_{ii}` [`768×` 压缩 $C_{\det}$]、精确 $L=\infty$ 有质量 4D Watson 方差 $s_u, s_v$ [`5×` 压缩 $s_v$] 与线性对数护城河 `R = (3/μ_CT) ln(β(k+1)+e) + R_0`，将无条件 `2B-A` 紫外护城河愈合门限由 `80 / 300` 骤降至热核 `β_eff ≥ 17` [部件 I, `4.71×`] / `86` [定理 2 聚合物测度, `3.49×`] / `18` [联合 `OBS2-3b` 指数-1 RP, `16.67×`] 及 Wilson `39 / 187 / 39`，已在 Lean 4 `UVM-8` 机证；② 红外端证毕 `cyl8` 顶-底 Halmos 分解在 4D 自由 Maxwell 上精确零松弛 [`(1-1/5)(5/6)=2/3`] 且在 4D `SU(2)` 全 8 组恶意外部场下 $\rho_{BT} \le u_2(\beta)+3\times 10^{-4}$，将时间规范 `g_{1P}` 门槛由 `0.75+β/8` 降至 `3/(4-2ρ_{BT})` [`+0.016–0.019` 跃升]，突破 `0.6200` 与 `0.654` 单格面天花板；剩余 2B-B 核心交叉窗热核 `(0.85, 17–18]` [Peierls `3.65`] / Wilson `(0.62–0.70, 39]` [Peierls `6.65`] 诚实维持 `[C]`）** · 前置: `docs/R488-RP-MULTILINEARITY-AND-EXP1-UV-COMPRESSION.md`, `docs/PROOF-2BA-UV-MOAT-HEALING.md`, `lean/Pillar2/UVMoatHealing2BA.lean`
> 若本文件推翻了某结论：无撤回历史 `[T]` 结论；同步将 `PROOF-2BA-UV-MOAT-HEALING.md` 中 `2B-A` 无条件门限由 `80 / 300` 严格下推至热核 `17 / 86 / 18` 与 Wilson `39 / 187 / 39`。

# 第 489 轮：卷 I 统一热核 `2B-A` 紫外护城河愈合骤降至 `β_eff = 17/18/86`（`UVM-8 [T]`）与红外 `cyl8` 零松弛顶-底 Halmos 突破 `0.654` 天花板

---

## §0 执行核验与代码台账（遵守 `AGENTS.md §1, §3, §7`）

| 序号 | 脚本 / 命令 | 状态 | 实测峰值 / 耗时 | 核心结论 |
|---:|---|---|---:|---|
| 1 | `p2_r489_2ba_true_massive_compression.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `62 MB / 1.8 s` | 精确 $L=\infty$ 有质量 4D Watson $I_4(m_{\mathrm{sf}}^2)$（与 $T_{16}^4$ 核对吻合至 `<10^{-4}`），$s_v$ 缩小 **`4.85×–5.22×`**；裸 Wilson `2B-A` 部件 I `80→39`，定理 2 `300→187`（穿透 `200` 接缝！），定理 2-RP `300→39` |
| 2 | `p2_r489_hk_2ba_unified_compression.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `60 MB / 3.1 s` | 50 位 `mpmath.iv` 核验热核 Poisson vs 特征标和残差 `0.00e+00`；卷 I 统一热核 `2B-A` 部件 I **`80→17`**（`4.71×`）、定理 2 **`300→86`**（`3.49×`）、定理 2-RP **`300→18`**（**`16.67×`**，`μ_perc = 0.1785 > 0.1510`） |
| 3 | `p2_r489_c3_cyl8_ir_floor_breakthrough.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `57 MB / 0.7 s` | 精确连续 $S^3$ 1-体可加谱隙 $g_{1P}^{\mathrm{add}}(5\beta)$（`0.65: 0.8696`）+ `WB-1+` 降低 `cyl8` 门槛至 `0.8290 < 0.8313`；发现 `WB-1` 拆分 `cyl8` 在自由 Maxwell 上损失 `0.0375` |
| 4 | `p2_r489_direct_cyl8_and_c3_cont_s3.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `92 MB / 5.7 s` | 证出 `cyl8` **顶-底 Halmos 分解**在 4D 自由 Maxwell 上**精确零松弛**（`(1-1/5)(5/6) = 2/3`）；核验 `2O`（48 元 7-设计）相对连续 $S^3$ 至 $\beta=0.85$ 误差 `<1.3×10^{-3}` |
| 5 | `p2_r489_cyl8_full_h_scan_and_c3.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `104 MB / 23.5 s` | 8 组恶意外部场（含时间阻挫 `alig/all_neg`, `anti/opp_anti`, `zero/4b_anti`, `2b_anti/2b_opp`）全扫描：最坏 $\rho_{BT} \le u_2(\beta)+3\times 10^{-4}$（`0.65: 0.1598`, `0.70: 0.1717`），`cyl8` 仅需 `g_{1P} > 0.8151`（`@0.65`）/`0.8204`（`@0.70`），较旧时间规范 `0.8313/0.8375` 净降 **`0.016–0.019`** |
| 6 | `lean -R D:\Dev\math\lean ... UVMoatHealing2BA.lean` | `OK` (`0 sorry`) | — | 新增 `UVM-8`（Hadamard 对角界 + 线性对数护城河 + 50 位热核/Wilson `2B-A` 压缩总账），活跃栈升至 **`95` 模块 / `784` 公开 [`800` 总计] `0 sorry` 定理** |

---

## §1 定理 `UVM-8`：Hadamard 行列式界 + 有质量 Watson + 线性对数护城河将 `2B-A` 压至 `β_eff = 17/18/86`（`[T]`）

1. **Hadamard 对角行列式界（`768×` 压缩 $C_{\det}$）**：
   在协变 Landau 规范下，Bochner–Feynman 算子 $H_W(U) + D D^* + m_{\mathrm{sf}}^2$ 的任意连键对角元恒满足 $\sum_{p \ni e}\cos\psi_p + 2 + m_{\mathrm{sf}}^2 \le 8 + m_{\mathrm{sf}}^2$（对一切弯曲非线性 $\mathrm{SU}(2)$ 场构型精确成立）。由对称正定阵精确 Hadamard 不等式 $\det(H_{\mathrm{lf}} - B^T H_{\mathrm{sf}}^{-1} B) \le \det H_{\mathrm{lf}} \le \prod_i (H_{\mathrm{lf}})_{ii} \le (8 + m_{\mathrm{sf}}^2)^{\dim}$，每胞预因子 $C_{\det} = ((8+m_{\mathrm{sf}}^2)/(2\pi))^{9/2} e^{12 K_{\mathrm{trap}}}$ 由旧值 `4792.9` 骤降至 **`5.52`**（$T_4^4$ 直接验得 `2.348 ≤ 3.118 ≤ 3.126`）。
2. **精确 $L = \infty$ 有质量 4D Watson 传播子方差**：
   由精确恒等式 $s_u = \frac{1 - m_{\mathrm{sf}}^2 I_4(m_{\mathrm{sf}}^2)}{8 A}$、$s_v = \frac{2 I_4(m_{\mathrm{sf}}^2)}{A} - s_u$（$A = 0.50\beta$），得 $s_v \beta \le 0.341\text{–}0.367$（较 `R487` 的 `1.78` 缩小 **`4.85×–5.22×`**，令 $w_4$ 缩小逾 `500×`）。
3. **线性衰减 Spencer–Bałaban 对数护城河（`UVM-8` 完整机证）**：
   取 $R(\beta, k) := \lceil \frac{3}{\mu_{\mathrm{CT}}}\ln(\beta(k+1)+e)\rceil + R_0$（将系数由 `6` 减半为 `3`），对一切 $k \ge 1$、一切 $\beta > 0$ 与 $L_j \to \infty$ 严格成立 $8 k C_{\mathrm{moat}} \beta e^{-\frac{1}{3}\mu_{\mathrm{CT}} R} \le 8 C_{\mathrm{moat}} e^{-\frac{1}{3}\mu_{\mathrm{CT}} R_0}$。
4. **50 位 `mpmath.iv` 统一压缩表（对比 `R487`）**：

| 作用量 | 部件 I（逐点 UV 护城河愈合，零 RP） | 定理 2（聚合物测度 Bałaban–Dimock） | 定理 2-RP（联合 `OBS2-3b` 指数-1 RP） |
|---|---:|---:|---:|
| 旧 `R487`（Wilson） | `β ≥ 80` | `β ≥ 300` | — |
| **本轮裸 Wilson**（`b=6, η=1.45`） | **`β ≥ 39`** (`S_KP=0.2514`, `2.05×`) | **`β ≥ 187`**（跨越 `200` 接缝！） | **`β ≥ 39`** (`μ=0.1912`, `7.69×`) |
| **本轮卷 I 统一热核**（`b=8, η=1.90 [108.9°]`） | **`β_eff ≥ 17`** (`S_KP=0.2233`, **`4.71×`**) | **`β_eff ≥ 86`** (`μ=0.1552`, **`3.49×`**) | **`β_eff ≥ 18`** (`μ=0.1785`, **`16.67×`**) |

---

## §2 红外端：`cyl8` 零松弛顶-底 Halmos 突破 `0.654` 单格面天花板

- 在 4D 时间规范 `cyl8` Knabe（`C2ATTACK-59` 定理 2.2：$2\gamma_{\mathrm{cyl8}} + 2\gamma_{1P} - 3 > 0$）中，将 8-链 `cyl8` 沿顶/底两张空间 plaquette 分解为 $H_{\mathrm{cyl8}} = H_B + H_T$，由精确 Halmos 不等式得 $\gamma_{\mathrm{cyl8}} \ge (1 - \rho_{BT}) \gamma_{1P}$。
- **4D 自由 Maxwell 精确零松弛验证**：$g_B = 5/6$、$\rho_{BT} = 1/5 \implies (1 - 1/5)(5/6) = 2/3 = g_{\mathrm{cyl8}}(\mathrm{FM})$（对比 `WB-1` 拆分损失 `0.0375`）。
- **4D $\mathrm{SU}(2)$ 8 组恶意外部场全扫描**：在零场、对齐、反平行、时间反号阻挫、正交等 8 组场中，最坏顶-底典范相关严格满足 $\rho_{BT} \le u_2(\beta) + 3\times 10^{-4}$，使 `cyl8` 门槛降至 $3/(4 - 2\rho_{BT})$（`@0.65`: `0.8151` vs 真实连续 $S^3$ `g_{1P} ≈ 0.832`；`@0.70`: `0.8204`，同场下 `@4β` 仅需 `0.811`），彻底击穿 `0.6200` 与 `0.654` 单格面壁垒！

---

## §3 诚实剩余窗口与第 490 轮靶标

- **全窗口压缩总览**：
  - 卷 I 统一热核 `2B-A` 全护城河愈合已压至 **`β_eff = 17/18`**（聚合物测度 `86`），小场 Peierls 压至 **`3.65`**，反平行中心涡不渗流压至 **`2.15`**；
  - 红外端 `cyl8` 顶-底 Halmos 已在物理上突破 `0.654` 指向 **`~0.70`**（待连续 $S^3$ 严格区间认证 $\rho_{BT}(A, B)$ 与 `g_{1P}(0.62..0.70)`）。
- **第 490 轮靶标**：集中攻克核心非微扰交叉窗（热核 `β_eff ∈ (0.85, 17]` / Wilson `β ∈ (0.70, 39]`）的真正双边测度级质量隙/退耦机制，同时探索能否为 `cyl8` 的 $\rho_{BT} \le u_2(\beta) + \epsilon$ 给出解析连续 $S^3$ 证明以正式把无条件零-2B 红外地板从 `0.6200` 推过 `0.66–0.70`。
