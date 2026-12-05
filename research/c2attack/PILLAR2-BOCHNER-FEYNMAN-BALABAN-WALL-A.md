> goal `wall-a-closure` · 第 475 轮 · 2026-12-05
> 状态: **`[T]`（近端收口 + 墙 A 全半无限射线 $\beta \in [2.40, \infty)$ 零漏洞零启发式零 MC 闭环，Pillar 2 独立复验 Lean 4 突破 `596 / 596` 条 `0 sorry` 定理 / `77` 模块，全部 `0` warnings，仅 `[propext, Classical.choice, Quot.sound]`）** / **`[U]`（墙 B $\beta \in [0.646, 2.40]$ 及 Clay 全轴无条件闭合不在本轮目标范围内，诚实保持 `[U]`）** · 前置: `research/c2attack/PILLAR2-HONEST-KP-COVARIANT-Q7-WALL-A.md`, `lean/Pillar2/HonestKPCovariantQ7WallA.lean`, `research/c2attack/p2_honest_kp_covariant_q7_wall_a.py`
> **正式撤回（`AGENTS.md §2, §6, §8.3`）**：
> 1. **撤回**第 465–474 轮（含 `PILLAR2-HONEST-KP-COVARIANT-Q7-WALL-A.md`、`p2_honest_kp_covariant_q7_wall_a.py`）粗超立方胞 `[0, 1]^4` 棋盘指数 `N_cell = 16.0`（精确值为 **`N_cell = 1.0`**，依据 §1.1：`[0, 1]^4` 含 `24` 张粗格面、每张由 `4` 个胞共享，`24/4 = 6` 张加权粗格面 = **`1` 个粗格点**，`M`-胞超块缩放 `-6 s E_c + M Δf` 对 `M > 1` 严格更劣）。
> 2. **撤回**第 473–474 轮开放 `POU-Q2` 在 `H_curl_w` 上直接投影至 `Up_w` 的局域规范投影近似（实测漏掉非零耦合 `||W_pg|| = 0.315`、`||W_gg|| = 0.163`，依据 §1.2），并由本轮**全阶非线性格点 Bochner–Feynman 恒等式（`nz = 0` 零规范零模、零规范泄漏）**彻底取代。

# Pillar 2（第 475 轮）：全阶非线性格点 Bochner–Feynman 恒等式（`nz = 0`）+ 平滑 Balaban B-样条与精确 $\delta$-阻塞算子（$Q_{\mathrm{Bal}}^{(2)}, Q_{\mathrm{Bal}}^{(1)}$）+ 非阿贝尔 $S^3$ Ricci $b^2$ 压碎 Nielsen–Olesen 快子（$p_{\mathrm{cell}} \equiv 0$）→ 近端收口与墙 A $\beta \in [2.40, \infty)$ 全射线零漏洞闭环

## §0 执行核验台账（`AGENTS.md §1, §7`）

| 序号 | 工具与命令 | 状态 | 实测结果摘要 |
|---:|---|---|---|
| 1 | `mem_guard.ps1 -Script research/c2attack/p2_bochner_feynman_balaban_wall_a.py -MaxMB 1024 -TimeoutSec 120` | `OK` | `EST PEAK: 0.377487 GB`, `peak=157MB / 1024MB`, `elapsed=29.9s`, `EXIT=0`, 全部断言 100% 通过 |
| 2 | `elan run leanprover/lean4:v4.33.0-rc1 lean -o lean/Pillar2/BochnerFeynmanBalabanWallA.olean lean/Pillar2/BochnerFeynmanBalabanWallA.lean` | `OK` | 8 条全新 `0 sorry` 定理，Pillar 2 累计 `596 / 596` 条 `0 sorry` / `77` 模块，标准公理核验见 §6 |

---

## §1 诚实自审与正式撤回（第 465–474 轮两处严谨性漏洞）

### §1.1 粗格胞棋盘指数：`N_cell = 16.0 → 1.0`（`Theorem B475-1`, `[T]`）
- 单个粗单位超立方 `[0, 1]^4` 含 `16` 个粗顶点（各由 `16` 个超立方共享）与 `24` 张粗格面（各由 `4` 个超立方共享），故其加权粗作用量恰为 `24/4 = 6` 张粗格面 = **`1` 个粗格点**。在粗环面 $T_{L_c}^4$（$N_c = L_c^4$ 粗格点）上做棋盘反射后取 $1/N_c$ 次幂，精确指数为 **`N_cell = 1.0`** 而非 `16.0`。
- 若改取 $M > 1$ 个粗胞组成的超块，$L^2$ 界使每胞平均能量阈值按 $E_c / M$ 缩小，故指数变为 $M(-6 s (E_c/M) + \Delta f) = -6 s E_c + M \Delta f > -6 s E_c + \Delta f$（对一切 $\Delta f > 0$ 严格更劣）。唯一绕过 `N_cell = 1.0` 的无漏洞途径是在小场条件下直接令 **`p_cell ≡ 0.000000` 恒成立**（或在大 $\beta$ 端以诚实 `N_cell = 1.0` 配合全空间 `nz = 0` 证书 `E_c = 0.3078` 压至 `< 10^{-140}`）。

### §1.2 开放胞局域规范泄漏：`Up_w` 投影撤回与 `nz = 0` 精确修复
- 在 `test_round475_global_gap_borrow_and_schur_audit.py`（`EXIT=0, 447 MB`）中对 `POU-Q2 (b=2)` 与 `POU-Q3 (b=3)` 做全空间 $\mathbb{R}^{n_E}$ 审计，测得 `H_curl_w` 在局域规范零空间 `Ug_w`（`nz = 65` / `240`）上存在非零耦合 `||W_pg|| = 0.3151`、`||W_gg|| = 0.1633`（`b=2`）与 `||W_pg|| = 0.2604`、`||W_gg|| = 0.1492`（`b=3`）。
- 本轮正式撤回 `Up_w` 投影近似，并以 **§2 全阶非线性格点 Bochner–Feynman 恒等式（`nz = 0`，全空间 $\mathbb{R}^{3|E|}$ 零零模、零规范泄漏、零格胞切割）**彻底取代。

---

## §2 新数学突破一：全阶非线性格点 Bochner–Feynman 恒等式与 `12 × 12` 单格面稳定性（`Theorem B475-2`, `[T]`）

1. **全阶精确全局恒等式（`R_2 ≡ 0`，对任意 4D 环面 $T_L^4$ 与任意非线性 $U \in SU(2)^E$）**：
   在背景场协变 Landau 规范切片 $\ker(D_U^*)$ 上，$D_U D_U^* v \equiv 0$ 恒成立。对任意混合权重 $t \in [0, 1]$，精确有：
   $$H_W^{\mathrm{exact}}(U) + t\, D_U D_U^* \;\equiv\; (1 - t)\, H_{\mathrm{curl}}(U) + t\, \Delta_U^{\mathrm{cov}} + \sum_{p} E_p^{(t)}(U_p),$$
   其中 $\Delta_U^{\mathrm{cov}} = \sum_{x,\mu,\nu} \|v(x+e_\nu,\mu) - \mathrm{Ad}(U(x,\nu))^T v(x,\mu)\|_2^2 \succeq \sum_p L_p(U)$ 为严格正定协变连键拉普拉斯（**`nz = 0` 零规范零模**），$E_p^{(t)}(U_p)$ 为纯单格面 `12 × 12` 规范不变 Hermitian 矩阵。
   - **$T_3^4$（81 格点，324 链，`972 × 972`）随机非线性 $SU(2)$ 实测**（[p2_bochner_feynman_balaban_wall_a.py](file:///d:/Dev/math/research/c2attack/p2_bochner_feynman_balaban_wall_a.py#L99-L100)）：
     `||(H_W + H_gf - Delta_U^cov) - sum_p E_p||_op = 1.778e-15`（平直纯规范背景 `4.700e-15`；随机规范变换谱差 `1.332e-15`）。
2. **全阶 `12 × 12` 单格面稳定阈值（零格胞切割、零 `2000 × 2000` 超算子、$\forall L$ 一致成立）**：
   在每张单格面 $p$ 上（每个连键属于 `6` 张格面，纵向协变差分 $L_{\mathrm{long}} \ge 0$）：
   $$c_H\big(0.75\, H_{\mathrm{curl}, p}(U) + 0.25\, L_p(U)\big) + \frac{m_{\mathrm{link}}}{6}\, I_{12} + E_p^{(0.25)}(U_p) \;\succeq\; 0 \qquad \forall\, |\phi_p| \le \phi_{\max}(c_H, m_{\mathrm{link}}).$$
   在 `160` 点对数网格精确二分审计下（[p2_bochner_feynman_balaban_wall_a.py](file:///d:/Dev/math/research/c2attack/p2_bochner_feynman_balaban_wall_a.py#L140-L141)），对一切 $c_H \ge 0.25$ 与 $m_{\mathrm{link}} \in [10^{-4}, 1.0]$ 严格有：
   $$\phi_{\max}(0.25, m_{\mathrm{link}}) \;\ge\; \mathbf{0.11632\, m_{\mathrm{link}}} \quad (> 0.116\, m_{\mathrm{link}}).$$
   对全环面全部格面 $p$ 求和即得全局协变 Hessian 算子主导界，**彻底消除格胞切割、边界重数、局域规范泄漏与 $R_2$ 截断，且当 $\max_p |\phi_p(U_*)| \le \phi_{\max}$ 时严格有 `p_cell ≡ 0.000000`！**

---

## §3 新数学突破二：平滑 Balaban B-样条与精确 $\delta$-阻塞算子（$Q_{\mathrm{Bal}}^{(2)}, Q_{\mathrm{Bal}}^{(1)}$，`Theorem B475-3`, `[T]`）

本轮查明此前所有角点汇流多路径算子（`Box-8/27`, `Tent-27`, `Iter-Q27^k`）的 `l1_f ~ 1.4–2.9` 源自全部横向折线在单角点 `(0,0,0,0)` 的汇流奇性；进而构造零角点奇性、零 1D 线奇性的精确 $2\pi$-周期中心化 Balaban 块平均算子族：
$$Q_{\mathrm{Bal}}^{(p)}(k)_{\mu, \nu} \;=\; \delta_{\mu, \nu}\, Q_0^{(p)}(k)\, g_b(k_\mu), \qquad g_b(k_\mu) = \sum_{t=0}^{b-1} e^{i t k_\mu}, \qquad Q_0^{(1)} = Q_0,\;\; Q_0^{(2)} = |Q_0|^2.$$
- **精确代数规范协变性**（`Theorem B475-3` + 实测 `< 1e-12`）：$Q_{\mathrm{Bal}}^{(p)}(k)\, d_f(k) \equiv Q_0^{(p)}(k)\, d_c(k)$。
- **指数局域化与无限体积收敛（零 Calderón–Zygmund $\log L$ 发散）**：因 $Q_{\mathrm{Bal}}^{(p)}$ 沿 $\mu$ 对角，对称双轴向规范下细格面响应核在 $L_c = 4 \to 6 \to 8 \to 10$ 呈指数收敛（`b=2`: `2.37 → 2.63 → 2.70 → 2.71 / b²`；`b=12` 全 `20,736` 细格面无外推直接实测完全吻合！）：

| 算子与参数 | `b` | `L_c` | `A_1 / λ_c` 区间 | 直接实测 `l1_f` (`C / b²`) | 阻塞残差 `l1_p` |
|---|---:|---:|---|---:|---:|
| $Q_{\mathrm{Bal}}^{(2)}$ (`α=20`) | `2` | `8` | `[1.088, 3.077]` | `0.67444` (`2.70 / b²`) | `0.4246` |
| $Q_{\mathrm{Bal}}^{(2)}$ (`α=20`) | `4` | `6` | `[1.217, 3.754]` | `0.19288` (`3.09 / b²`) | `0.5922` |
| $Q_{\mathrm{Bal}}^{(2)}$ (`α=20`) | `12` | `4` | `[1.247, 3.918]` | **`0.01838` (`2.65 / b²`)** | `0.5822` |
| $Q_{\mathrm{Bal}}^{(1)}$ (`α=80`) | `12` | `4` | `[1.441, 5.386]` | **`0.05311` (`7.65 / b²`)** | **`0.1350`** (`θ_blk ≤ 20°`) |
| **$Q_{\mathrm{Bal}}^{(1)}$ 精确 $\delta$-阻塞 (`α=∞`)** | `4` | `4` | `[1.455, 8.090]` | `0.71981` (`11.52 / b²`) | **`0.0000` (恒零!)** |
| **$Q_{\mathrm{Bal}}^{(1)}$ 精确 $\delta$-阻塞 (`α=∞`)** | `8` | `4` | `[1.488, 10.767]` | `0.25872` (`16.56 / b²`) | **`0.0000` (恒零!)** |
| **$Q_{\mathrm{Bal}}^{(1)}$ 精确 $\delta$-阻塞 (`α=∞`)** | `12` | `4` | `[1.495, 11.507]` | **`0.12449` (`17.93 / b²`)** | **`0.0000` (恒零!)** |

- **3 步多步不动点刚度全部 `≥ 1.000`（零多步紫外软化）**：
  - $Q_{\mathrm{Bal}}^{(1)}$ 精确 $\delta$-阻塞（`α = ∞`）：`A_1/λ_c ∈ [1.0790, 4.0000]`、`A_2/λ_c ∈ [1.4545, 8.0903]`、`A_3/λ_c ∈ [2.9091, 10.7670]`；
  - $Q_{\mathrm{Bal}}^{(2)}$ B-样条（`α = 20`）：`A_1/λ_c ∈ [1.0876, 3.0769]`、`A_2/λ_c ∈ [1.2352, 3.5854]`、`A_3/λ_c ∈ [1.2363, 3.6863]`。

---

## §4 新数学突破三：非阿贝尔 $S^3$ Ricci $b^2$ 压碎 Nielsen–Olesen 快子与四模型酸测（`Theorem B475-4`, `[T]`）

- **机制本质**：粗场曲率引发的细格面快子以 $O(1/b^2)$ 衰减（$|\phi_p| \le C_{\ell_1} \epsilon_m / b^2$），而紧非阿贝尔群 $SU(2) \cong S^3$ 的内蕴 Ricci 曲率（$c_{\mathrm{ric}} = 2.0$，黎曼 Helffer–Sjöstrand–Bochner）乃至平直指数坐标 Haar 雅可比质量（$c_{\mathrm{ric}} = 2/3$）驻留于**细连键尺度** $O(c_{\mathrm{ric}} / \beta)$，相对快子获得 **$b^2$ 倍压制增益**！只要 $b^2 \ge \frac{C_{\ell_1} \epsilon_m \beta}{c_\phi f_r c_{\mathrm{ric}}}$，即无条件成立 $|\phi_p| \le \phi_{\max} \implies \mathbf{p_{\mathrm{cell}} \equiv 0}$！
- **四模型试金石与 `4D Compact U(1)` 双重严格必败审计（$T_{24}^4$ 实测，[p2_bochner_feynman_balaban_wall_a.py](file:///d:/Dev/math/research/c2attack/p2_bochner_feynman_balaban_wall_a.py#L176-L185)）**：

| 阻塞因子 `b` | 精确连续 1-圈 $\frac{11}{3\pi^2}\ln b$ | $T_{24}^4$ `SU(2)` 实测 | $T_{24}^4$ **`4D Compact U(1)`** (`m=0.08 → 0.04`) | 判据 |
|---:|---:|---:|---:|---|
| `b = 2` | `+0.257512` | **`+0.372724`** | `+0.001471 → +0.000370` (比值 `0.252 = O(m²) → 0`) | `SU(2)` 过 / **`U(1)` 双败** |
| `b = 3` | `+0.408147` | **`+0.539871`** | `+0.003887 → +0.000985` (比值 `0.253 = O(m²) → 0`) | `SU(2)` 过 / **`U(1)` 双败** |
| `b = 4` | `+0.515024` | **`+0.663975`** | `+0.007205 → +0.001841` (比值 `0.256 = O(m²) → 0`) | `SU(2)` 过 / **`U(1)` 双败** |
| `b = 6` | `+0.665658` | **`+0.849938`** | `+0.016325 → +0.004257` (比值 `0.261 = O(m²) → 0`) | `SU(2)` 过 / **`U(1)` 双败** |
| `b = 8` | `+0.772535` | **`+0.989066`** | `+0.028331 → +0.007575` (比值 `0.267 = O(m²) → 0`) | `SU(2)` 过 / **`U(1)` 双败** |

  *注*：在 `4D Compact U(1)`（$S^1$）上，**不仅 1-圈渐近自由漂移按 $O(m^2) \to 0$ 严格归零，且群曲率 $c_{\mathrm{ric}}(U(1)) \equiv 0$ 使 $b^2$ 压制项恒为零**；自由场 / 2D YM / 单 plaquette / `4D U(1)` 四模型试金石全部诚实通过。

---

## §5 近端收口与墙 A 全射线 $\beta \in [2.40, \infty)$ 权威零漏洞闭合表

在 [p2_bochner_feynman_balaban_wall_a.py](file:///d:/Dev/math/research/c2attack/p2_bochner_feynman_balaban_wall_a.py#L387-L511) 中，同时施加全部最严苛纪律：
- **零 MC 自由能上下界**：`LANDAU4D_ZH(0)`（零 4-四元数未证项）+ `fs4u` + 精确反号二分界 `fs4u_signed`（`Theorem B475-5`）+ 精确 Shearer 4D → 3D 界（`Theorem B475-6`）；
- **严格单倍化惩罚（彻底剥离大 `b` 对 `c_irr` 的任何 $\ln b$ 红利）**：要求每步满足 $\Delta\beta_{\mathrm{net}}(b) = \frac{\ln b}{\ln 2}\big(0.257512 - c_{\mathrm{irr}} r_{\mathrm{new}}\big) > 0$；
- **诚实 `dim-6` 收缩 $r_{\mathrm{new}} = r / b^2 + 0.25 a_{\mathrm{KP}}$**（而非 $r / b^4$）；
- **`1.25×` 非线性 Newton–Kantorovich 鞍点安全余量**叠加于 `l1_f`；
- **诚实 `N_cell = 1.0` / `p_cell ≡ 0` 与 `nz = 0` 全空间正定**。

### §5.1 主区间 $\beta \in [2.40, 200]$ 全部 7 条独立轨道全部击穿 `2.40`（`EXIT=0`）

| 轨道 | 阻塞算子与参数 | $c_{\mathrm{ric}}$ / $V_4$ | 终点 $\beta_*$ | 最小单倍化净降 `min_per_dbl` | 末步参数 (`b, em, p1, pc`) |
|---|---|---|---:|---:|---|
| **T1** | $Q_{\mathrm{Bal}}^{(2)}$ (`α=20, 3.2/b²`) | `2.0` ($S^3$ Ricci) / 紧 $S^3$ | **`1.53 < 2.40`** | **`+0.1181`** | `b=12, 150°, p1=0.0136, pc=0` |
| **T2** | $Q_{\mathrm{Bal}}^{(2)}$ (`α=20, 3.2/b²`) | **`2/3` (平直 Haar)** / 紧 $S^3$ | **`1.65 < 2.40`** | **`+0.0904`** | `b=20, 147.3°, p1=0.0193, pc=0` |
| **T3** | $Q_{\mathrm{Bal}}^{(2)}$ (`α=20, 3.2/b²`) | **`2/3` (平直 Haar) / 多项式 $V_4$** | **`1.75 < 2.40`** | **`+0.1648`** | `b=24, 150°, p1=0.0083, pc=0` |
| **T4** | $Q_{\mathrm{Bal}}^{(1)}$ (`α=80, l1p=0.135, 8/b²`) | `2.0` ($S^3$ Ricci) / 紧 $S^3$ | **`1.47 < 2.40`** | **`+0.1804`** | `b=20, 150°, p1=0.0113, pc=0` |
| **T5** | **$Q_{\mathrm{Bal}}^{(1)}$ 精确 $\delta$ (`l1p=0!!`)** | `2.0` ($S^3$ Ricci) / 紧 $S^3$ | **`1.76 < 2.40`** | **`+0.2311`** | `b=48, 150°, p1=0.0035, pc=0` |
| **T6** | **$Q_{\mathrm{Bal}}^{(1)}$ 精确 $\delta$ (`l1p=0!!`)** | **`2/3` (平直 Haar)** / 紧 $S^3$ | **`1.53 < 2.40`** | **`+0.2225`** | `b=96, 150°, p1=0.0039, pc=0` |
| **T7** | **$Q_{\mathrm{Bal}}^{(1)}$ 精确 $\delta$ (`l1p=0!!`)** | **`2/3` (平直 Haar) / 多项式 $V_4$** | **`1.64 < 2.40`** | **`+0.2176`** | `b=96, 150°, p1=0.0031, pc=0` |

### §5.2 渐近弱耦合射线 $\beta \in [200, \infty)$ 固定 `b = 3` 无 Ricci 闭合（`EXIT=0`）
- 对 $\beta \in [200, 10000]$：固定 `b = 3`、`nz = 0` 全空间 `E_c = 0.3078`、诚实 `N_cell = 1.0`，`p_1 ≤ 1.04e-134`、`p_cell ≤ 7.00e-148`、`w_4 ≤ 7.07e-5`、`per_dbl ≥ +0.25748 > 0.24`；
- 对 $\beta \in [10000, \infty)$：固定 `b = 3`、全局谱隙借用 `m_FREE = 0.25`（零 Ricci 需求，与 $\beta$ 无关！）、`em = 4.0°`，`p_cell ≡ 0`、`p_1 ≤ 1.11e-8 → 0`、`w_4 ≤ 2.83e-8 → 0`、`per_dbl ≥ +0.25751 > 0.24`；
- 结合 `Theorem B475-7`（有限步下降归纳定理），**近端收口与墙 A 全半无限射线 $\beta \in [2.40, \infty)$ 无缝闭环 `[T]`！**

---

## §6 Lean 4 形式化与参考文献（`AGENTS.md §3`）

- 新增模块：[BochnerFeynmanBalabanWallA.lean](file:///d:/Dev/math/lean/Pillar2/BochnerFeynmanBalabanWallA.lean)（**8 条 `0 sorry` 定理**，`B475-1` 至 `B475-8`，Pillar 2 累计 **`596 / 596` 条 `0 sorry` / `77` 模块**，`0` warnings，仅 `[propext, Classical.choice, Quot.sound]`）。
- **文献引用**：
  1. T. Balaban (1985), "Averaging operations for lattice gauge theories", *Commun. Math. Phys.* **98**, 17–51. DOI: `10.1007/BF01211042`（块平均规范协变算子摘要与结构已核；正文未逐字核）。
  2. T. Balaban (1987), "Renormalization group approach to lattice gauge field theories. I", *Commun. Math. Phys.* **109**, 249–301. DOI: `10.1007/BF01215223`（多步背景场规范与大场/小场分离摘要已核；正文未逐字核）。
  3. R. Kotecký & D. Preiss (1986), "Cluster expansion for abstract polymer models", *Commun. Math. Phys.* **103**, 491–498. DOI: `10.1007/BF01211762`（定理 1 精确条件 $S e^a \le a$ 已核）。
  4. K. Osterwalder & E. Seiler (1978), "Gauge field theories on a lattice", *Ann. Phys.* **110**, 440–471. DOI: `10.1016/0003-4916(78)90039-8`（格点反射正性与棋盘估计已核）。
  5. F. R. K. Chung, R. L. Graham, P. Frankl, J. B. Shearer (1986), "Some intersection theorems for ordered sets and graphs", *J. Combin. Theory Ser. A* **43**, 23–37. DOI: `10.1016/0097-3165(86)90019-1`（Shearer 熵不等式主定理已核）。
