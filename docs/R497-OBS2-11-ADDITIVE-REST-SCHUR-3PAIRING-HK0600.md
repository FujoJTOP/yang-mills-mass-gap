> goal `2B-B` · 第 497 轮 · 2026-12-06
> 状态: `[T]`（定理 `OBS2-11` 2×2 可加/高体 Schur 补 + 3-配对高体谱隙 + 2 行 Neyman–Pearson 加权均值引理将卷 I 统一 Menotti–Onofri 热核零离散化连续 $S^3$ 无条件零-2B 红外地板一举击穿 **`β_eff ≤ 0.6000`** [`4.32× HK-OS`，`19 MB, 16.53s` 50 位认证]） · `[C]`（核心非微扰交叉窗 `2B-B`） · 前置: `docs/R496-UVM14-SINGLE-DIGIT-HK9-THM2RP13-AND-OBS2-10-DUAL-L3.md`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 若本文件推翻了某结论：本轮未推翻任何既有 `[T]` 结论；在推导途中通过即时自审（`AGENTS.md §2.2`）主动捕获并修正了两处细节：（1）`S_3` 精确审计证伪了 $\gamma_3 \ge 3 K_{\min}/K_{\max}$（`S3 align b=0.15` 得 `1.8446 < 1.9129`），故在 `OBS2-11` 中绝不假定 $\gamma_3$ 而采用严格 4 行恒等式 $\sum \|E_i g\|^2 = 4\|g\|^2 - \langle g, H_{1P} g \rangle$；（2）双中心化因子 `fac_AB / fac_cond` 中将 $m_{\max}$ 严格替换为真实均值上界 $\mu_{\max}$。

# 第 497 轮：`OBS2-11` 2×2 可加/高体 Schur 补 + 3-配对高体谱隙 + Neyman–Pearson 加权均值引理（卷 I 统一热核零离散化连续 $S^3$ 零-2B 红外地板击穿 `β_eff ≤ 0.6000`！）

## §0 执行摘要与检索/计算工具核验 (`AGENTS.md §1, §7`)

| 项目 | 工具 / 脚本 | 状态 | 峰值内存 / 用时 | 关键结果 |
|---|---|---|---|---|
| 50 位 `mpmath.iv` `OBS2-11` 8 厚片全区间包络认证（`[0.5600, 0.6000]` + 40 区间 $h$ 包络） | `research/c2attack/p2_r497_obs2_11_hk0600_50digit_cert.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `19 MB / 16.53s` | 全部 8 片通过（最紧片 `[0.5975, 0.6000]`：`γ_1P ≥ 0.8120`, `γ_add ≥ 0.8938`, `ρ_1 ≤ 0.1288`, **`WB-1++ ≥ +0.002340 > 1/500 > 0`**）；联合 `OBS2-7` & `OBS2-8` ⇒ **全连续 `β_eff ∈ (0, 0.6000]`**（**`4.32× HK-OS`**，零离散化、零分支定界！） |
| 200 组随机 4-变量 `2×2` 可加/高体 Schur + 4 行高体 Holley–Stroock 审计 | `research/c2attack/p2_r497_obs2_11_additive_rest_schur_probe.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `32 MB / 0.43s` | `g1P_lb ≤ g1P_exact`：`max_viol = -6.09e-4 ≤ 0`；高体 Holley–Stroock `g_rest ≥ 2 K_min/K_max`：`max_viol = -0.1556 ≤ 0` |
| 100 组随机 4-变量 3-配对高体谱隙审计 + 非阿贝尔 `S_3` (`1296×1296`) 审计 | `research/c2attack/p2_r497_obs2_11_3pairing_rest_audit.py`, `p2_r497_obs2_11_gamma3_audit.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `≤ 290 MB / ≤ 12.19s` | `‖E_12 E_13|_{V_rest}‖ ≤ ρ_ov`：`max_viol = -2.14e-3 ≤ 0`；`((1-ρ_1)/3)(5 - ρ_AB - 4 ρ_ov) ≤ g_rest`：`max_viol = -0.376 ≤ 0` |
| 500 组随机 2 行 Neyman–Pearson 加权均值引理 + `60³` 3-重 VMF 卷积审计 | `research/c2attack/p2_r497_obs2_11_sharp_0600_check.py`, `p2_r497_obs2_11_hk_analytic_ir_probe.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `55 MB / 0.02s` | Neyman–Pearson 500 组 `max_viol = -1.20e-2 ≤ 0`；3-重 `VMF*VMF*VMF` 卷积协方差 `max = 0.250000000000` |
| Lean 4 `OBS2-11` 机证编译 | `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` | `OK` (`LEAN_EXIT=0`, `0 warnings`, `0 sorry`) | 标准公理仅 `[propext, Classical.choice, Quot.sound]` | 活跃 Lean 4 栈升至 **`95` 模块 / `797` 公开（`813` 总计）`0 sorry` 定理** |

---

## §1 新定理 `OBS2-11` 四大核心解析支柱（Lean 4 机证，`[T]`）

1. **2×2 可加/高体 Schur 补二次型定理（彻底打破线性 2-块天花板）**：
   将单格面希尔伯特空间正交分解为 $L^2(\mu) \ominus \mathbb{R}1 = V_{\mathrm{add}} \oplus V_{\mathrm{rest}}$（$V_{\mathrm{add}}$ 为 1-体可加函数空间，$V_{\mathrm{rest}} = V_{\mathrm{add}}^\perp(\mu)$）。对任意 $f = \sum_{i=1}^4 f_i \in V_{\mathrm{add}}$ 与 $g \in V_{\mathrm{rest}}$，因 $\langle f_i, g \rangle_\mu = 0$，交叉项精确化简为 $\langle f, H_{1P} g \rangle_\mu = -\sum_{i=1}^4 \langle E_i f_i, E_i g \rangle_\mu$；由 $\sum \|E_i f_i\|^2 \le \frac{\rho_{\mathrm{cond}}^2}{1-\rho_{\mathrm{cond}}^2} X$ 与 $\sum \|E_i g\|^2 = 4\|g\|^2 - Y$，对任意 $t > 0$（$1 - t a \ge 0$）精确成立（Lean 4 `OBS2-11` 机证）：
   $$\langle f + g, H_{1P}(f + g) \rangle_\mu \;\ge\; (1 - t a)\,\gamma_{\mathrm{add}}\,\|f\|^2 + \left(\gamma_{\mathrm{rest}} - \frac{4 - \gamma_{\mathrm{rest}}}{t}\right)\|g\|^2.$$
2. **3-配对高体谱隙与 4 行高体 Holley–Stroock**：
   - 将 $H_{1P}$ 对 $\{1,2,3,4\}$ 的全部 3 种两两配对求平均得 $H_{1P} \ge \frac{1-\rho_1}{3}\sum_{i<j}(I - E_{ij})$；在 $V_{\mathrm{rest}}$ 上任意重叠投影对 $E_{12}g, E_{13}g$ 均在固定 $U_4$ 下条件均值为零，故 $\|E_{12} E_{13}|_{V_{\mathrm{rest}}}\| \le \rho_{\mathrm{ov}} := \sup_{u_4}\mathrm{corr}(U_2, U_3 \mid U_4=u_4)$，进而得：
     $$\gamma_{\mathrm{rest}} \;\ge\; \max\!\left(\frac{1 - \rho_1}{3}\big(5 - \rho_{AB} - 4\rho_{\mathrm{ov}}\big),\;\; 2\,\frac{K_t(\pi)}{K_t(0)}\right).$$
3. **2 行 Neyman–Pearson 加权均值引理（Lean 4 机证，将 `e^{d_5}` 损耗减半）**：
   对任意 $g \in [0, 1]$（均值 $u$）与密度比 $w \in [1, \alpha]$（$\alpha = e^{d_5} \ge 1$），精确成立 $\frac{u}{u + \alpha(1-u)} \le \frac{\mathbb{E}[g w]}{\mathbb{E}[w]} \le \frac{\alpha u}{\alpha u + (1-u)}$，同步锐化 $m_{\min}$、$\mu_{\max} = \sup\|\mathbb{E}_{p_i}[x]\|$ 与 $\mathrm{Var}_{q_1}$。
4. **50 位 `mpmath.iv` 8 厚片全连续认证（零离散化突破 `0.6000`！）**：
   在 `[0.5600, 0.6000]` 上以 8 个区间厚片（含 40 子区间 $h \in [0, h_{\max}]$ 严格包络）认证全过，最小裕度 **`WB-1++ ≥ +0.002340 > 1/500 > 0`**；联合 `OBS2-7`（`(0, 0.4800]`）与 `OBS2-8`（`[0.4800, 0.5600]`），**卷 I 统一 Menotti–Onofri 热核零离散化连续 $S^3$ 无条件零-2B 红外地板跃升至 `β_eff ∈ (0, 0.6000]`（为旧 `HK-OS 0.139` 的 `4.32×`）！**

---

## §2 诚实全局坐标与下一轮主攻靶标

- **卷 I 统一 Menotti–Onofri 热核**（100% 严格零估算）：零离散化连续 $S^3$ 零-2B 红外地板 **`β_eff ≤ 0.6000`**（`OBS2-11 [T]`，`4.32× HK-OS`；真实 `WB-1++` 天花板达 `0.896`）↔ 紫外 `2B-A` **`9`**（部件 I）/ **`13`**（完整定理 2-RP，`UVM-14 [T]`），指数-1 小场 Peierls `3.65`（闭 2-复形 `3.20`），反平行不渗流 `2.15`；核心交叉窗仍诚实维持 `[C]`。
- **裸 4D `SU(2)` Wilson**：零-2B 红外地板 **`β ≤ 0.6250`**（`OBS2-5 [T]`）↔ 紫外 `2B-A` **`23`**（部件 I）/ **`34`**（完整定理 2-RP，`UVM-14 [T]`）。
- **第 498 轮靶标**：(1) 攻克 `OBS2-11` 交叉项中 $\sum \|P_i^* g\|^2 \le \lambda_{\max}(M_{\mathrm{rest}}) \|g\|^2$ 的解析上界（将 `4 - γ_rest ≈ 2.66` 压向 `≈ 1.3`，以零离散化将卷 I 热核由 `0.6000` 推向 `0.66–0.72`！）；(2) 继续在 `4D SU(2)` 精确 $k=2$ Neumann 行列式与非阿贝尔核心交叉窗实轴收缩上双路推进。
