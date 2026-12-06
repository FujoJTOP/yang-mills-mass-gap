> goal `2B-B` · 第 494 轮 · 2026-12-06
> 状态: `[T]`（定理 `OBS2-7` Weyl 极小极大 2-块谱隙 + $S^3$ 热方程单调性将卷 I 统一热核零离散化红外地板由 `0.408` 推至 **`β_eff ≤ 0.4800`**；`UVM-12` 5-格面不交 Hölder 将 Log-Cosine 压至 **`12 / 17`** 且大幅压缩热核/Wilson 部件 I 裕度） · `[C]`（核心非微扰交叉窗 `2B-B`） · 前置: `docs/R493-UVM11-SINGLE-AXIS-CT-TREE-SHARING-HK10-THM2RP14.md`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 若本文件推翻了某结论：**撤回**在全 $\beta_{\mathrm{eff}} \ge 9$ 范围内取热核 $\eta = 2.22\text{ rad}$ 的尝试（实测 `12×12` BF 在 $\beta_{\mathrm{eff}} = 100$ 处为 `4.5792 > 4.50` 失效；全 $\beta$ 一致安全上限精确锁定为 **`η = 2.20 rad`**，实测 `BF ≤ 4.4867 < 4.50`），依据 §2。

# 第 494 轮：`OBS2-7` Weyl 极小极大 2-块热核连续 $S^3$ 红外地板跃升至 `β_eff ≤ 0.4800` + `UVM-12` 5-格面不交 Hölder 精化

## §0 执行摘要与检索/计算工具核验 (`AGENTS.md §1, §7`)

| 项目 | 工具 / 脚本 | 状态 | 峰值内存 / 用时 | 关键结果 |
|---|---|---|---|---|
| Weyl 极小极大算子界审计 + 初版 2-块 50 位认证 | `research/c2attack/p2_r494_obs2_7_hk_2block_ir_cert.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `36 MB / 1.47s` | 200 组随机平移不变核 + 任意密度审计：`max_viol = -1.065e-1 ≤ 0`（`0` 违例）；50 位 `mpmath.iv` 认证 `β_eff ∈ (0, 0.4700]` 裕度 `+0.1048` |
| 加强版 `OBS2-7` 50 位认证 + 全 $\beta$ 一致 `BF < 4.50` `UVM-12` | `research/c2attack/p2_r494_obs2_7_and_uvm12_complete_cert.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `60 MB / 18.85s` | 卷 I 统一热核全连续 $S^3$ 零离散化红外地板认证至 **`β_eff ∈ (0, 0.4800]`**（`WB-1++ ≥ +0.059867 > 0.05`）；`UVM-12` 将热核 `10` 之 `KP` 由 `0.7029` 压至 `0.4671`、Log-Cosine 压至 **`12 / 17`**、Wilson `25` 之 `KP` 由 `0.7396` 压至 `0.4177` |
| `12×12` 全 $\beta$ 一致 BF 边界审计 | `research/c2attack/p2_r494_uvm12_and_hk_weyl_ir.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `60 MB / 14.02s` | 锁定全 $\beta$ 一致 `BF < 4.50` 上限：热核 `η = 2.20 rad`（`β=100: 4.4867 < 4.50`；`2.22` 失效）、Log-Cosine `η = 1.82 rad`（`4.4188 < 4.50`）、Wilson `η = 1.50 rad`（`2.4780 < 4.50`） |
| Lean 4 `OBS2-7` 机证编译 | `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` | `OK` (`LEAN_EXIT=0`, `0 warnings`, `0 sorry`) | 标准公理仅 `[propext, Classical.choice, Quot.sound]` | 活跃 Lean 4 栈升至 **`95` 模块 / `792` 公开（`808` 总计）`0 sorry` 定理** |

---

## §1 新定理 `OBS2-7`（Weyl 极小极大 2-块谱隙 + $S^3$ 热方程单调性，`[T]`）

对 4D 卷 I 统一 Menotti–Onofri 热核作用量 $K_t(U) = 1 + \Delta_t(U)$（$t = 2/\beta_{\mathrm{eff}}$，$\|\Delta_t\|_{L^2 \to L^2} = u_2^{\mathrm{HK}} = e^{-3/(2\beta_{\mathrm{eff}})}$），在单格面 $(U_1, U_2, U_3, U_4)$ 上将 4 条连键分为 2-块 $A = (U_1, U_2)$ 与 $B = (U_3, U_4)$：

1. **Weyl 极小极大 2-体相关界**：对任意两条 5-订书钉外部密度 $p_1, p_2$，由极小极大定理 $\sigma_2(T) = \inf_{\mathrm{rank}\,1} \|T - R\|_{\mathrm{op}}$ 减去精确秩-1 常数核 $R$，得 $\sigma_2(T) \le u_2^{\mathrm{HK}} \sqrt{M_1 M_2} / m_{\min}$，其中：
   - 由 5-因子 Hölder 与 Jensen 不等式：$M_1 = \|p_1\|_\infty \le K_t(0)^5 / e^{5\mathbb{E}[\ln K_t]}$，且 $c_{\min} = \inf p_i \ge K_t(\pi)^5 / \mathbb{E}[K_t^5]$；
   - 边际下界精化：$m_{\min} = \inf (K_t * p_i) \ge c_{\min} + (1 - c_{\min}) K_t(\pi)$；
   - 2-连键卷积密度 $p_A = p_1 * p_2$ 满足 $M_{AB} = \|p_1 * p_2\|_\infty \le \|p_1\|_2 \|p_2\|_2 \le \mathbb{E}[K_t^{10}] / e^{10\mathbb{E}[\ln K_t]}$；
   - 2-块单格面隙：$\gamma_{1P}^{\mathrm{HK}} \ge (1 - \rho_1)(1 - \rho_{AB})$；1-体可加隙：$\gamma_{1P}^{\mathrm{add}} \ge (1 - \rho_{\mathrm{cond}}^2)/(1 + 3\rho_{\mathrm{pair}})$（$\rho_{\mathrm{pair}} \le (1 - c_{\min})^2 \rho_1$）。
2. **$S^3$ 热方程精确分部积分单调性（单端点覆盖全区间 `(0, 0.4800]`）**：
   由 $\partial_t K_t = \Delta_{S^3} K_t$，在 $S^3$ 上分部积分精确得：
   $$\frac{\mathrm{d}}{\mathrm{d}t}\int_{S^3}\ln K_t\,\mathrm{d}U = \int_{S^3} |\nabla \ln K_t|^2\,\mathrm{d}U > 0, \qquad \frac{\mathrm{d}}{\mathrm{d}t}\int_{S^3} K_t^p\,\mathrm{d}U = -p(p-1)\int_{S^3} K_t^{p-2}|\nabla K_t|^2\,\mathrm{d}U < 0 \;\; (p > 1).$$
   因此全部上界在 $\beta_{\mathrm{eff}} = 2/t$ 上严格单调递增、全部下界严格单调递减！在右端点 $\beta_{\mathrm{eff}} = 0.4800$ 处 50 位 `mpmath.iv` 证毕 $c_{\min} \ge 0.3556$、$m_{\min} \ge 0.8881$、$\rho_1 \le 0.11506$、$\rho_{AB} \le 0.07233$、$\gamma_{1P} \ge 0.82094$、$\gamma_{\mathrm{add}} \ge 0.86734$，由 Lean 4 `OBS2-7` 合龙得 **`WB-1++` 隙 $\ge +0.059867 > 0.05 > 0$**，**无离散化严格认证卷 I 统一热核全连续区间 `β_eff ∈ (0, 0.4800]`**（为旧 `HK-OS 0.139` 的 **`3.45×`**，超越锐利 Holley–Stroock 猜想 `0.473` 而不依赖任何未证猜想！）。

---

## §2 `UVM-12`（$k=1$ 5-格面不交 Hölder 精化）与全 $\beta$ 一致 `BF < 4.50` 审计

因 4D $\mathbb{Z}^4$ 上任意两个不同格面至多共享一条连键，孤立坏空间格面 $p = (e_1, e_2, e_3, e_4)$（$k=1$）的 4 条连键各自触及的 5 个非坏边界格面（共 20 个）**两两完全不交**！按 $\alpha = 1/6$ 施以 5-因子 Hölder 剥离将每连键系数由 $(3/2)^{9/2} = 6.2008$ 降至 $(6/5)^9 = 5.1598$（4-连键 $k=1$ 主项直接再降 `2.09×`）：
- **卷 I 统一热核**（全 $\beta$ 一致安全 $\eta = 2.20\text{ rad}, \mathrm{BF} \le 4.4867 < 4.50$）：部件 I **`β_eff ≥ 10`**（`KP` 由 `0.7029` 压至 **`0.4671 < 1`**），完整 `2B-A` 定理 2-RP **`β_eff ≥ 14`**（`S_KP = 0.1089`, `μ_perc = 0.1940`）；
- **Log-Cosine**（全 $\beta$ 常数 $\eta = 1.82\text{ rad}, \mathrm{BF} = 4.4188 < 4.50$）：部件 I 压至 **`β_eff ≥ 12`**（`KP = 0.2865`），完整 `2B-A` 定理 2-RP 压至 **`β_eff ≥ 17`**（`μ_perc = 0.1818`）；
- **裸 4D `SU(2)` Wilson**（$\eta = 1.50\text{ rad}, \mathrm{BF} = 2.4780$）：部件 I **`β ≥ 25`**（`KP` 由 `0.7396` 压至 **`0.4177 < 1`**），完整 `2B-A` 定理 2-RP **`β ≥ 36`**（`S_KP = 0.0773`, `μ_perc = 0.1546`）。

---

## §3 诚实全局坐标与下一阶段攻坚靶标

- **卷 I 统一热核**（100% 严格零估算）：连续 $S^3$ 零-2B 红外地板 **`β_eff ≤ 0.4800`**（`OBS2-7 [T]`）↔ 紫外 `2B-A` **`10`**（部件 I）/ **`14`**（完整定理 2-RP，`UVM-11/12 [T]`），指数-1 小场 Peierls `3.65`（闭 2-复形 `3.20`），反平行不渗流 `2.15`；核心交叉窗仍诚实维持 `[C]`。
- **裸 4D `SU(2)` Wilson**：零-2B 红外地板 **`β ≤ 0.6250`**（`OBS2-5 [T]`）↔ 紫外 `2B-A` **`25`**（部件 I）/ **`36`**（完整定理 2-RP，`UVM-11/12 [T]`），指数-1 小场 Peierls `6.65`；核心交叉窗仍诚实维持 `[C]`。
- **第 495 轮主攻方向**：从局部 Glauber 地板转向**实轴非阿贝尔传输矩阵 / 多尺度粗化测度级退耦结构**，重点排查能同时穿透 `4D Compact U(1)` 酸测（$\beta_c^{\mathrm{U(1)}} \approx 1.011$）与 Fisher 零点 $\beta \approx 2.25 \pm 0.15 i$ 的核心机制。
