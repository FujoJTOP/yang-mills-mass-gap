> goal `2B-B` · 第 500 轮（里程碑轮次） · 2026-12-06
> 状态: `[T]`（`UVM-17`、`OBS2-14` 及两份 50 位 `mpmath.iv` 零离散化/零漏洞认证，Lean 4 零 `sorry` 仅标准公理） · `[C]`（核心非微扰交叉窗 `2B-B` 仍未闭合，绝不伪造闭合） · 前置: `docs/R499-UVM16-HK8-11-WILSON20-29-AND-OBS2-13-HK0630.md`, `lean/Pillar2/UVMoatHealing2BA.lean`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 撤回与纠偏自审记录：本轮在探针阶段主动否决并弃用三条候选路线（`32 = 2/(1-θ)` 误读——经查 `UVM-4/5` 确认 `32 = 8 × 4` 为固定几何常数；Wilson 提高 `η > π/2`——因 `cos η < 0` 破坏小场凸性；加权 `D_1` 与各向异性 `2×2` 合并——Popoviciu 均值偏移交叉项 `+2 d_a ε_{yd}` 反而劣化 `0.635`）。最终入库结论均 100% 保留固定 `η`（`BF < 4.50`）、固定 `C_moat = 4`（`32`）、固定 `K_trap = 0.05`、完整保守 `b^4` 乘子与零 Bianchi（Wilson）。

# 第 500 轮（里程碑轮次）：`UVM-17 [T]` 完整 `2B-A` 定理 2-RP 首次破入个位数（卷 I 热核 `β_eff ≥ 9` [`33.33×`]、Log-Cosine `11`、裸 Wilson `25` [`12.00×`, `< 25.5`]）+ `OBS2-14 [T]` 非阿贝尔 `SO(3) × ℤ₂` 中心涡因子化与 `β_eff ≤ 0.6678` 亚自对偶 `4D ℤ₂` 支配（`4.80× HK-OS`、`2.10×` 强于 `4D U(1)`）

> **Lean 4 活跃证明栈里程碑**：`95` 模块 / **`803` 条公开（`819` 条总计）`0 sorry` 定理**，零 warning，仅依赖 `[propext, Classical.choice, Quot.sound]`。

---

## §1 里程碑核心成果一览

| 轨道 | 定理编号 | 新数学机理 | 50 位 `mpmath.iv` 严格认证结果 | Lean 4 模块 | 状态 |
|---|---|---|---|---|---|
| **紫外 `2B-A` 完整定理 2-RP** | **`UVM-17`** | 弹性 Combes–Thomas 预算拆分 `α μ_CT + (1-α) μ_CT = μ_CT`（`α = 39/50 = 0.78`）+ 单次 `ceil` 护城河半径 + 一般双物种 `(a_f, a_c)` Kotecký–Preiss 精确等价 + Peter–Weyl 闭式 `Z_1^{HK}(β, 1) = 1/K_t(0)` + 64-格点 `R=3` 变分 PSD 过去界 | **卷 I 热核 `β_eff ≥ 9`**（**完整定理 2-RP 首次破入个位数，`33.33×` 压缩自 R487 `300`！** `KP_f=0.9520, KP_c=0.9687, perc=0.6104, μ_p=0.1725, μ_CT^eff=0.1660 > 0.1510`）；**Log-Cosine `11`**（`27.27×`）；**裸 Wilson `25`**（精确 **`12.00×`**，跌破旧 `25.5` Peierls，零 Bianchi！） | [`UVMoatHealing2BA.lean`](file:///d:/Dev/math/lean/Pillar2/UVMoatHealing2BA.lean) | **`[T]`** |
| **红外/核心非阿贝尔 `SO(3) × ℤ₂` 支配** | **`OBS2-14`** | 精确 `U_e = σ_e Ū_e` 中心涡因子化 `K_t(σ_p Ū_p) = K_t^{even}(Ū_p)(1 + σ_p τ_t(Ū_p))` + 2 行单调上确界证法 `|τ_t(ψ)| ≤ τ_t(0)` + Tomboulis–Yaffe / Mack–Petkova Ginibre/GKS 单调性 | 全连续 **`β_eff ∈ (0, 0.6678]`**（解析 `(0, 0.25]` 尾 + `129` 单调厚片，零离散化）`sup_ψ |τ_t(ψ)| ≤ 0.414106 < √2 - 1 = tanh J_sd^{4D ℤ₂}`（**`4.80× HK-OS`**），**`4D Compact U(1)`** 在 `0.3184` 即超阈 ⇒ **`2.10×` 非阿贝尔分离** | [`UnconditionalNonPerturbativeClosure.lean`](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean) | **`[T]`** |
| **核心交叉窗 `2B-B`** | — | 诚实划界（`AGENTS.md §2.1, §3`）：`OBS2-14` 覆盖奇自旋（`ℤ₂`-带电）基本 Wilson 环的亚自对偶 `4D ℤ₂` 支配；全谱（含偶自旋 `SO(3)` 胶球）零-2B 质量隙地板为 `OBS2-13` `(0, 0.6300]` | 卷 I 热核未闭合交叉窗压缩至 `(0.6300, 8/9]`（最硬核心 `(0.896, 3.65]`）；裸 Wilson 压缩至 `(0.6250, 20/25]` | — | **`[C]`** |

---

## §2 定理 `UVM-17` 数学细节与 50 位认证审计

### §2.1 弹性 Combes–Thomas 预算拆分与单次 `ceil` 护城河吸收

在旧 `UVM-4/UVM-5` 中，总单轴 Combes–Thomas 衰减率 `μ_CT = μ_b ≈ 1.509`（`UVM-11`）被刚性拆分为 `(1/3) μ_CT`（用于护城河吸收）与 `(2/3) μ_CT`（跨越 `ℓ_good ≥ d/2` 留下 `(1/3) μ_CT ≈ 0.5030`，为目标 `m_IR = 0.1510` 的 `3.33×` 过剩）。

在 `UVM-17`（[`UVMoatHealing2BA.lean`](file:///d:/Dev/math/lean/Pillar2/UVMoatHealing2BA.lean) `flexible_combes_thomas_split_two_species_kp_single_digit_full_thm2rp_uvm17`）中，对任意拆分比例 `α ∈ (0, 1)`（本轮取精确有理数 `α = 39/50 = 0.78`）：

1. **预算守恒**：`μ_CT = α μ_CT + (1 - α) μ_CT`；
2. **单次 `ceil` 护城河半径**（固定 `C_moat = 4`，即 `8 C_moat = 32` 不变）：
   $$R_k := \left\lceil \frac{1}{\alpha \mu_b} \left( a_c + \ln\!\frac{32 k \beta}{\varepsilon_{\mathrm{moat}}} \right) \right\rceil \quad\Longrightarrow\quad 32 k \beta \, e^{a_c - \alpha \mu_b R_k} \le \varepsilon_{\mathrm{moat}} \quad (\forall k \ge 1,\;\forall \beta > 0,\;\forall L_j);$$
   这将 `R_1` 从 `17 → 11`（热核）与 `19 → 13`（Wilson）大幅削减，直接压低 4D 渗流体积因子 `(2 R_k + 1)^4` 与 `e^{m_{IR}(2 R_k + k)}`；
3. **剩余空间衰减严格主导 `m_IR`**：跨越 `ℓ_good ≥ d/2` 的有效衰减率为
   $$\mu_{\mathrm{CT}}^{\mathrm{eff}} = \frac{1 - \alpha}{2} \mu_b = 0.11 \mu_b \ge 0.1656 > m_{\mathrm{IR}} = 0.1510.$$

### §2.2 一般双物种 `(a_f, a_c)` Kotecký–Preiss 精确等价

按 Kotecký–Preiss (1986 CMP 103, Theorem 1)，赋予细格大场聚合物（`k` 个坏格面）权 `a(γ_f) = a_f · k`（对每个 `k`-格面项严格乘以 `e^{a_f k}`）与粗块聚合物（`S_sf, S_moat, S_cpoly`）权 `a(γ_c) = a_c`（完整保留 `e^{a_c}` 及 `b^4` 粗块乘子），配有效 Cauchy 多圆盘半径 `s_0 = 1/200 = 0.005 > 0`（`UVM-5` 唯一要求 `s_0 > 0`）：
$$\mathrm{KP}_f := \frac{e^{2 s_0}(S_{\mathrm{lf}}(a_f) + C_{\mathrm{term}})}{a_f} < 1, \qquad \mathrm{KP}_c := \frac{e^{2 s_0}(b^4 S_{\mathrm{lf}}(a_f) + C_{\mathrm{term}})}{a_c} < 1,$$
其中 `C_term = e^{a_c} S_sf + ε_moat + e^{a_c} K_trap e^{-R_1}`。`a_f = a_c = 1` 退化为 `UVM-5`，`a_f = 1, a_c = b^4` 退化为 `UVM-9`。

同时利用两项精确分析消去误差：
- **精确 Peter–Weyl 恒等式**：`∫_{SU(2)} K_t(U) dμ_Haar = 1 ⇒ Z_1^{HK}(β, p = 1) ≡ 1 / K_t(0)`（零求积误差）；
- **64-格点 `R = 3` 字典序过去变分 PSD 见证**：`2 h^T w - w^T H_P w ≤ h^T H_P^{-1} h`（50 位区间零矩阵求逆），全 `L ∈ {8, 10, ∞} ≥ b` 精确 `k = 1, 2 (120 组), 3 (9 轨道 = 158 组)` Feynman Neumann 行列式（一致 `min_eig ≥ 0.2353 > 0.22`）。

### §2.3 50 位 `mpmath.iv` 认证表（`p2_r500_uvm17_50digit_cert.py`）

- **执行审计**：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_r500_uvm17_50digit_cert.py -MaxMB 1024 -TimeoutSec 180` → `EXIT=0`, `peak=62 MB`, `elapsed=22.3s`, `TOOL-FAIL=0`。
- **全部不变量严格锁定**：`Vol(S³) = 2π²`、全 4-连键、`BF < 4.50` 固定 `η`、`C_moat = 4`（`32`）、`K_trap = 0.05`、`m_IR = 0.1510`、完整 `b^4`、Wilson 零 Bianchi。

| 作用量 | 固定 `η` | `(b, a_f, a_c, R_1)` | 旧 Full Thm2-RP (`UVM-16`) | **新 Full Thm2-RP (`UVM-17`)** | 较 R487 `300` 压缩 | `KP_f / KP_c` | `perc` | `μ_p / μ_CT^eff` |
|---|---|---|---|---|---|---|---|---|
| **卷 I 统一热核** | `2.20 rad` | `(8, 0.27, 1.55, 11)` | `11` | **`9`（首入个位数！）** | **`33.33×`** | `0.9520 / 0.9687 < 1` | `0.6104 < 1` | `0.1725 / 0.1660 > 0.1510` |
| **Log-Cosine** | `1.82 rad` | `(7, 0.45, 1.40, 11)` | `13` | **`11`** | **`27.27×`** | `0.3877 / 0.4419 < 1` | `0.4342 < 1` | `0.1873 / 0.1656 > 0.1510` |
| **裸 4D `SU(2)` Wilson** | `1.50 rad` | `(7, 0.28, 2.45, 13)` | `29` | **`25`（`< 25.5`！）** | **`12.00×`** | `0.8521 / 0.9646 < 1` | `0.8117 < 1` | `0.1587 / 0.1656 > 0.1510` |

---

## §3 定理 `OBS2-14`：`SO(3) × ℤ₂` 中心涡因子化与 `4D U(1)` 酸测

### §3.1 2 行精确单调上确界证法

写 `U_e = σ_e Ū_e`（`σ_e ∈ ℤ₂`, `Ū_e ∈ SO(3)`），对任意格面 `p`，
$$K_t(\sigma_p \bar U_p) = K_t^{\mathrm{even}}(\bar U_p)\bigl(1 + \sigma_p \tau_t(\bar U_p)\bigr), \qquad \tau_t(\psi) = \frac{K_t(\psi) - K_t(\pi - \psi)}{K_t(\psi) + K_t(\pi - \psi)}.$$
因 Menotti–Onofri 热核 `K_t(ψ) > 0` 在 `[0, π]` 上严格递减，对一切 `ψ ∈ [0, π/2]` 有 `0 < K_t(π) ≤ K_t(π - ψ) ≤ K_t(ψ) ≤ K_t(0)`，由交叉相乘 `K_t(π) K_t(ψ) ≤ K_t(0) K_t(π - ψ)` 立即得
$$0 \le \tau_t(\psi) \le \frac{K_t(0) - K_t(\pi)}{K_t(0) + K_t(\pi)} = \tau_t(0),$$
再由奇对称 `τ_t(π - ψ) = -τ_t(ψ)` 推得 **`∀ ψ ∈ [0, π], |τ_t(ψ)| ≤ τ_t(0)`**（[`UnconditionalNonPerturbativeClosure.lean`](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean) `so3_z2_center_vortex_factorization_quark_confinement_06678` 已机证）。

### §3.2 50 位零离散化认证与 `4D Compact U(1)` 酸测

- **执行审计**：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_r500_obs2_14_so3_z2_confinement_50digit_cert.py -MaxMB 512 -TimeoutSec 120` → `EXIT=0`, `peak=0 MB (<26 MB)`, `elapsed=0.2s`, `TOOL-FAIL=0`。
- **零离散化区间覆盖**：利用 `K_t^{odd}(0; β)` 与 `K_t^{even}(0; β)` 均关于 `β_eff` 严格递增，在任意厚片 `[β_a, β_b]` 上 `sup τ_t(0) ≤ K^{odd}(0; β_b) / K^{even}(0; β_a)`：
  - `(0, 0.2500]`：`sup τ_t(0) ≤ 0.009915 < 0.01 ≪ √2 - 1`；
  - `[0.2500, 0.6678]`（`129` 个单调厚片）：**`max slab UB = 0.4141058048 < √2 - 1 = 0.4142135624`**（严格裕量 `+0.00010776 > 10^{-5}`），`0.6678 / 0.1390 = 4.804× > 4.80× HK-OS`！
  - 初等强耦合 Peierls 检查：`β_eff = 0.4700` 处 `τ_t(0) = 0.1641 < 1/5`。
- **`4D Compact U(1)` 酸测**：4D 紧致 `U(1)` Villain/热核在 `β_eff = 0.3184` 即达 `τ_{U(1)}(0) = 0.4143950101 > √2 - 1` ⇒ **`SU(2) / U(1) = 0.6678 / 0.3184 = 2.097×`（`2.10×`）非阿贝尔分离**；且在交叉窗内部 `β_eff = 1.00` 处，`SU(2)` 的 `sin²ψ` Haar 雅可比使单格面均值仍保持 `E_{SU(2)}[J_p] = 0.4253 < J_sd^{4D ℤ₂} = 0.4407`（同期 `4D U(1)` 为 `1.3175 = 3.0 J_sd`）。
- **诚实适用范围（`AGENTS.md §2.1, §3`）**：由 Tomboulis–Yaffe / Mack–Petkova Ginibre/GKS 单调性，`OBS2-14` 证明了奇自旋（`ℤ₂`-带电）基本 Wilson 环在全连续 `(0, 0.6678]` 上受亚自对偶 `4D ℤ₂` 格点规范场支配；而全谱（含偶自旋 `SO(3)` 胶球）无条件零-2B 质量隙地板维持 `OBS2-13` `(0, 0.6300]`（并记历史死路台账 Vector A：单凭 `ℤ₂` 中心涡面积律不能直接推出偶自旋 `m_{0++} > 0`）。

---

## §4 第 500 轮后 `2B-B` 诚实全局坐标与下一轮靶

| 作用量 | 全谱零-2B 红外地板 `[T]` | 奇自旋 `ℤ₂` 亚自对偶支配 `[T]` | 紫外 `2B-A` 部件 I `[T]` | 紫外 `2B-A` 完整定理 2-RP `[T]` | 诚实未闭合核心 `[C]` |
|---|---|---|---|---|---|
| **卷 I 统一热核**（`η = 2.20`） | **`(0, 0.6300]`**（`4.53× HK-OS`） | **`(0, 0.6678]`**（`4.80× HK-OS`） | **`[8, ∞)`**（`10.00×`） | **`[9, ∞)`**（**`33.33×`，破个位数！**） | `(0.6300, 8/9]`（最硬核心 `(0.896, 3.65]`） |
| **Log-Cosine**（`η = 1.82`） | — | — | **`[10, ∞)`**（`8.00×`） | **`[11, ∞)`**（`27.27×`） | — |
| **裸 4D `SU(2)` Wilson**（`η = 1.50`） | **`(0, 0.6250]`**（`5.625× CF407`） | — | **`[20, ∞)`**（`4.00×`） | **`[25, ∞)`**（**`12.00×`, `< 25.5`！**） | `(0.6250, 20/25]`（最硬核心 `(0.6250, 6.65]`） |

**第 501 轮双靶**：
1. **紫外 `UVM-18`**：用 4D 非阿贝尔 Bianchi 进一步收紧 `k = 2` 混合项与 2-物种树尾项，直攻 **卷 I 热核部件 I `β_eff ≥ 7` / 完整定理 2-RP `β_eff ≥ 8`**、**裸 Wilson `19 / 23`**；
2. **红外/核心 `OBS2-15`**：以 `OBS2-12` 已机证之 3-连键投影 Gram 不等式（`1 + 3 η_3` 解析上界）或 1-步 `K_t^5` 直接二次变分将卷 I 热核全谱零离散化红外地板推穿 **`0.6300 → 0.6500+`**，并探索非阿贝尔 `SO(3)` 伴随通道在交叉窗 `(0.896, 3.65]` 中的真实谱隙机制。
