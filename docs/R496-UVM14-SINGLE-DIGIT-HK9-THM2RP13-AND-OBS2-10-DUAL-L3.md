> goal `2B-B` · 第 496 轮 · 2026-12-06
> 状态: `[T]`（定理 `UVM-14` 精确 $k=1$ Feynman 规范 Neumann 行列式比率 `383×–404×` + 4D 非阿贝尔 Bianchi 20-面不交超额能量将卷 I 统一热核部件 I 首次压入**个位数 `β_eff ≥ 9`** [`8.89×`]、完整 `2B-A` 定理 2-RP 压至 **`β_eff ≥ 13`** [`23.08×`]，Log-Cosine 压至 **`11 / 15`**，裸 Wilson 压至 **`23 / 34`**；定理 `OBS2-10` 4D 自对偶正交平面 3-因子 Hölder `$L^3$` 特征标界 + 闭 2-复形去重熵 `9^9/8^8 = 23.09 < 25.81` + 3D 立方体 `SU(2)` vs `U(1)` Casimir 3 倍分离） · `[C]`（核心非微扰交叉窗 `2B-B`） · 前置: `docs/R495-OBS2-8-VMF-DOUBLE-CENTERING-HK0560-AND-UVM13.md`, `lean/Pillar2/UVMoatHealing2BA.lean`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 若本文件推翻了某结论：本轮未推翻任何既有 `[T]` 结论；在 Wilson 分支中主动剔除了对 $[\pi/2, \pi]$ 非凸区之 Bianchi 凸性假设（仅在严格全区间凸的热核与 Log-Cosine 上使用 Bianchi，Wilson 分支以纯 `α = 0` 零 Bianchi 严格认证 `23 / 34`），并如实核验 `OBS2-10` 全局熵界目前弱于 `OBS2-8`（`0.38 < 0.5600`），避免夸大。

# 第 496 轮：`UVM-14` 精确 $k=1$ Neumann 行列式 + 4D Bianchi 超额（热核部件 I 破个位数 `β_eff ≥ 9`、完整定理 2-RP 破 `13`，Log-Cosine `11/15`，Wilson `23/34`）+ `OBS2-10` 4D 对偶平面 3-因子 Hölder `$L^3$` 定理

## §0 执行摘要与检索/计算工具核验 (`AGENTS.md §1, §7`)

| 项目 | 工具 / 脚本 | 状态 | 峰值内存 / 用时 | 关键结果 |
|---|---|---|---|---|
| 50 位 `mpmath.iv` `UVM-14` 完整认证（`L=6,8,10,12,∞` Neumann `k=1` + 4D Bianchi + `R_0=10..11`） | `research/c2attack/p2_r496_uvm14_50digit_cert.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `62 MB / 33.58s` | 100% 诚实 `2π²` + 4-连键 + 全 $\beta$ 一致 `BF < 4.50`：**热核 `9 / 13`**（`KP=0.5887`, `μ_p=0.1947`）、**Log-Cosine `11 / 15`**、**Wilson `23 / 34`**（零 Bianchi 假设） |
| 精确 $L = \infty$ Feynman 规范 `k=1` Neumann 行列式比率审计 | `research/c2attack/p2_r496_uvm14_exact_k1_neumann_feynman.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `56 MB / 0.30s` | `min_eig(I - M_20) = 0.39968`（`b=10`）/ `0.40170`（`b=7`），单 `k=1` 空间主项即获 **`383.4×–403.7×`** 纯增益，时间 `k=1` 获 `7.9×–8.1×` |
| 3D 立方体 `C_3` 6-面 `SU(2)` vs `U(1)` 磁通自由能酸测 | `research/c2attack/p2_r496_core_3d_cube_os_transfer_su2_vs_u1.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `0 MB / 0.00s` | `β_eff = 1.00`: `F_vort(SU(2)) = 0.00099` vs `F_vort(U(1)) = 0.19981`（**`202×` 非阿贝尔中心涡旋无序分离**），源出精确 Casimir 比 $C_2(\mathrm{SU(2)})/C_2(\mathrm{U(1)}) = 3$ |
| `ℤ⁴` 闭 $\mathbb{Z}_2$ 2-曲面精确计数（`A=6,8,10`）与 `SU(2)` `$L^p$` 特征标消去审计 | `research/c2attack/p2_r496_spinfoam_cluster_su2_vs_u1_audit.py`, `p2_r496_spinfoam_amplitude_audit.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `0 MB / 0.05s` | 根固定闭 2-曲面精确计为 `A=6: 4`、`A=8: 0`、`A=10: 60`；`‖χ_2‖_{L^3} = (64/(15π))^{1/3} = 1.1074`（4D 对偶平面 3-因子 Hölder） |
| Lean 4 `UVM-14` & `OBS2-10` 双模块机证编译 | `lean/Pillar2/UVMoatHealing2BA.lean`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` | `OK` (`LEAN_EXIT=0`, `0 warnings`, `0 sorry`) | 标准公理仅 `[propext, Classical.choice, Quot.sound]` | 活跃 Lean 4 栈升至 **`95` 模块 / `796` 公开（`812` 总计）`0 sorry` 定理** |

---

## §1 新定理 `UVM-14`（精确 $k=1$ Feynman Neumann 行列式 + 4D 非阿贝尔 Bianchi 超额，`[T]`）

1. **孤立 $k=1$ 坏格面的精确 Feynman 规范 Neumann 行列式比率（`383×–404×` 纯压缩，零双计数）**：
   对孤立坏空间格面 $p = (e_1, e_2, e_3, e_4)$（无空心壳拓扑），将 $p$ 的 4 条连键与触及它们的全部 20 个外部非坏格面一并从 $H_{\mathrm{ref}} = -\Delta_{4D} + m_{\mathrm{sf}}^2 I$ 中完整剥离，所得精确有限秩 Schur/Neumann 比值 $\det(H_{\mathrm{ref}})/\det(H_{\mathrm{Neu}}) = \det(S_{\mathrm{lf}})\det(I_{20} - M_{20})^{-1}$ 在全部 $L \in \{6, 8, 10, 12, \infty\}$ 上一致良态（$\lambda_{\min}(I_{20} - M_{20}) \ge 0.3996 > 0$，加 2% 安全包络得 $C_{\mathrm{Neu}}^{\mathrm{sp}} \le 7.87 \times 10^9$），直接允许在 4 条连键上零行列式代价施以完整 5-因子 Hölder $Z_1(5\beta)^4$（`383×–404×` 压缩），彻底击碎 $k=1$ 瓶颈。
2. **4D 非阿贝尔 Bianchi 恒等式 20-面不交超额能量（Lean 4 `UVM-14` 机证）**：
   4D 格点上包含 $p$ 的 4 个初等 3-立方体 $c_1, c_2, c_3, c_4$ 的其余 $4 \times 5 = 20$ 个面**两两不交且恰好与上述 20 个外部格面重合**！在每个 3-立方体上由非阿贝尔 Bianchi 恒等式 $\prod_{q \in \partial c_a} \widetilde{U}_q = I$ 与双不变测地三角不等式得 $\sum_{j=1}^5 \theta_{a,j} \ge \eta$，从而 $\sum_{a=1}^4 \sum_{j=1}^5 \theta_{a,j}^2 \ge \frac{4}{5}\eta^2$（对全区间严格凸之热核与 Log-Cosine 作用量得 $\sum S(\theta_{a,j}) \ge 20 S(\eta/5)$）。
3. **50 位 `mpmath.iv` 认证总表（100% 诚实 `2π²` + 4-连键 + 保守对角 `8 + m_sf²` + 全 $\beta$ 一致 `BF < 4.50`）**：

| 作用量 | $\eta$ (`BF < 4.50`) | 第 487 轮 | 第 493–495 轮 (`UVM-11..13`) | **第 496 轮 `UVM-14` 部件 I (`b=10`)** | **第 496 轮 `UVM-14` 完整 `2B-A` 定理 2-RP (`b=7, R_0=11`)** | 较第 487 轮总压缩 |
|---|---|---:|---:|---|---|---:|
| **卷 I 统一 Menotti–Onofri 热核** | `2.20 rad` (`4.49`) | `80 / 300` | `10 / 14` | **首次破个位数 `β_eff ≥ 9`** (`KP=0.5887`) | **`β_eff ≥ 13`** (`S_KP=0.1795, perc=0.1987, μ_p=0.1947`) | **`8.89× / 23.08×`** |
| **Log-Cosine 严格凸作用量** | `1.82 rad` (`4.42`) | — | `12 / 17` | **`β_eff ≥ 11`** (`KP=0.1658`) | **`β_eff ≥ 15`** (`S_KP=0.1743, perc=0.8299, μ_p=0.1560`) | — |
| **裸 4D `SU(2)` Wilson**（零 Bianchi） | `1.50 rad` (`2.48`) | `80 / 300` | `24 / 36` | **`β ≥ 23`** (`KP=0.1778`) | **`β ≥ 34`** (`S_KP=0.1613, perc=0.7242, μ_p=0.1589`) | **`3.48× / 8.82×`** |

---

## §2 新定理 `OBS2-10`（4D 对偶平面 3-因子 Hölder `$L^3$` 界 + 闭 2-复形去重熵 + 3D 立方体 Casimir 3 倍分离，`[T]`）

1. **4D 自对偶正交平面 3-因子 Hölder（全 9 族紧单李群通用）**：将 $\mathbb{Z}^4$ 的 6 个格面方向划分为 3 个两两不共享任何连键的对偶正交平面组 $\{(0,1)\cup(2,3),\; (0,2)\cup(1,3),\; (0,3)\cup(1,2)\}$，每组内由 2D 轴规范精确 Haar 独立，3 行 Hölder 即证 $|\int \prod_{p \in \Gamma} f_p(U_p)\,\mathrm{d}U| \le \prod_{p \in \Gamma} \|f_p\|_{L^3(G)}$（在 `SU(2)` 上 $\|\chi_2\|_{L^3} = (64/(15\pi))^{1/3} = 1.1074 < 1.11$，严格击败 `$L^6$`、`$L^{12}$` 与 `$L^\infty$`）。
2. **闭 2-复形去重探索熵精化**：每条边 $\deg \ge 2 \Rightarrow E \le 2A$，去重探索位总数 $(A-1)+(6E-4A) \le 9A - 1$，将 `OBS2-2b` 之 $10^{10}/9^9 = 25.8117$ 严格压至 $9^9/8^8 = 23.0900$（Lean 4 `OBS2-10` 机证）。
3. **3D 立方体 `C_3` `SU(2)` vs `U(1)` 磁通自由能 3 倍 Casimir 分离**：在匹配二次作用量下，$u_2^{\mathrm{SU(2)}}(\beta_{\mathrm{eff}})^6 = e^{-9/\beta_{\mathrm{eff}}} = (u_1^{\mathrm{U(1)}}(\beta_{\mathrm{eff}})^6)^3$；在 `4D Compact U(1)` 退禁闭点 $\beta_{\mathrm{eff}} = 1.00$ 处，`SU(2)` 的 `Z_2` 磁通自由能仅 `0.00099`（`99.90%` 涡旋凝聚），而 `U(1)` 已升至 `0.19981`（**`202×` 分离**）。

---

## §3 诚实全局坐标与下一阶段攻坚靶标

- **卷 I 统一 Menotti–Onofri 热核**（100% 严格零估算）：零离散化连续 $S^3$ 零-2B 红外地板 **`β_eff ≤ 0.5600`**（`OBS2-8 [T]`，`4.03× HK-OS`；连续 $S^3$ `WB-1++` 真实天花板达 `0.896`）↔ 紫外 `2B-A` **个位数 `9`**（部件 I）/ **`13`**（完整定理 2-RP，`UVM-14 [T]`），指数-1 小场 Peierls `3.65`（闭 2-复形 `3.20`），反平行不渗流 `2.15`；核心交叉窗仍诚实维持 `[C]`。
- **裸 4D `SU(2)` Wilson**：零-2B 红外地板 **`β ≤ 0.6250`**（`OBS2-5 [T]`）↔ 紫外 `2B-A` **`23`**（部件 I）/ **`34`**（完整定理 2-RP，`UVM-14 [T]`），指数-1 小场 Peierls `6.65`；核心交叉窗仍诚实维持 `[C]`。
- **第 497 轮主攻方向**：(1) 攻克卷 I 统一热核连续 4D 零-MC 红外地板由 `0.5600` 向 `0.75–0.85` 跨越（结合 `OBS2-9` 或连续 4D 认证器）；(2) 探索以 `4D SU(2)` 精确 $k=2$ Neumann 行列式压低热核部件 I 向 `7–8`、及探索 4D 闭 2-曲面锐利对偶链熵界（将 `23.09` 压向 `< 6`，配合 `OBS2-10` `$L^3$` 界试图构建独立穿透 `4D Compact U(1)` 酸测的强耦合/交叉窗聚类展开）。
