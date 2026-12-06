> goal `2B-B` · 第 495 轮 · 2026-12-06
> 状态: `[T]`（定理 `OBS2-8` VMF 扰动 + 精确 4D 秩-1 双中心化恒等式 + 精确 `VMF * VMF` 卷积方差收缩 $\le 1/4$ 将卷 I 统一热核零离散化连续 $S^3$ 零-2B 红外地板由 `0.4800` 推至 **`β_eff ≤ 0.5600`** [`4.03× HK-OS`]；定理 `OBS2-9` Neumann 级数 Schur-乘积抬升 $\gamma_{AX} \ge \frac{2(1-\rho_1)}{1-\rho_1+2\tau^2}$ 精确匹配 `576×576` 谱至 `0.0001`；定理 `UVM-13` 精确 $\alpha=1/2$ Schur 剥离 `3^{3/2}=5.1962` + `ℤ⁴` 精确 $k=2$ 格面物种计数 `(36,48,6)` 将裸 Wilson 部件 I 压至 **`β ≥ 24`** 并彻底压零热核 $k \ge 2$ 尾项） · `[C]`（核心非微扰交叉窗 `2B-B`） · 前置: `docs/R494-OBS2-7-WEYL-MINMAX-HK0480-AND-UVM12.md`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`, `lean/Pillar2/UVMoatHealing2BA.lean`
> 若本文件推翻了某结论：本轮未推翻任何既有 `[T]` 结论；在推导途中通过即时自审（`AGENTS.md §2.2`）主动捕获并修正了三处中间试探误差：（1）粗略三角上界 $\lambda_\perp(h_1) + \frac{1}{4} m_1(h_1)^2$ 峰值 `0.2733 > 0.25`（已代以精确闭式 `VMF * VMF` 卷积方差 $\lambda_1+\lambda_2-4\lambda_1\lambda_2 \le 1/4$）；（2）单边 $(I-E_1)$ 不可单独下界 $\|P_X u\|^2$（已代以精确 4 行 Neumann 级数双边恒等式 `OBS2-9`）；（3）孤立 $k=1$ 不可在复用 $H_{\mathrm{dir}}$ 时免费剥离 20 个边界格面（已以 $T_L^4$ 精确 Neumann 行列式比率 `348×` 诚实计量，并于 50 位 `UVM-13` 中保留保守 `UVM-12` $k=1$ 项）。

# 第 495 轮：`OBS2-8/9` VMF 秩-1 双中心化 + Neumann 级数 Schur 抬升（卷 I 统一热核零离散化红外地板跃升至 `β_eff ≤ 0.5600`）+ `UVM-13` 精确 $\alpha=1/2$ Schur 剥离与 $k=2$ 物种枚举（Wilson 部件 I 破 `24`！）

## §0 执行摘要与检索/计算工具核验 (`AGENTS.md §1, §7`)

| 项目 | 工具 / 脚本 | 状态 | 峰值内存 / 用时 | 关键结果 |
|---|---|---|---|---|
| 50 位 `mpmath.iv` `OBS2-8`（9 区间厚片覆盖 `[0.4800, 0.5600]`）+ `UVM-13` 完整认证 | `research/c2attack/p2_r495_obs2_8_and_uvm13_50digit_cert.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `60 MB / 38.41s` | 全部 9 片 `[0.4800, 0.5600]` `min WB-1++ = +0.021585 > 0.02 > 0`（联合 `OBS2-7` ⇒ 全连续 `(0, 0.5600]`，`4.03× HK-OS`）；`UVM-13` 将裸 Wilson 部件 I 压至 **`24`**（`KP=0.8544`）、热核 `10` `KP=0.4297`（`t2=0.000, t3+=0.000`）、Log-Cosine `12/17` |
| 精确 `2T` 4-连键单格面 `γ_1P` 天花板审计（`331,776` 态 Lanczos） | `research/c2attack/p2_r495_hk_true_g1p_and_cov_bound.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `135 MB / 19.92s` | 测得卷 I 热核真实连续 $S^3$ `WB-1++` 天花板直达 **`β_eff ≈ 0.896`**（`0.70: +0.4602`, `0.80: +0.2175`, `0.90: -0.0074`），揭示 `0.56 → 0.88` 巨大后续压缩空间 |
| `OBS2-9` `γ_AX` 精确 `576×576` 审计 + `T_L^4` `k=1` 精确 Neumann 行列式比率 | `research/c2attack/p2_r495_gammaAX_and_uvm13_neumann_audit.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `88 MB / 1.02s` | `OBS2-9` 闭式 $\frac{2(1-\rho_1)}{1-\rho_1+2\tau^2}$ 匹配精确 `576×576` 谱至 `0.0001`（`0.50: 1.7946 vs 1.7947`, `0.60: 1.5767 vs 1.5769`, `0.70: 1.3787 vs 1.3788`）；`T_{10}^4` 精确 `k=1` Neumann 行列式比 `UVM-12` 优 `347.7×` |
| 4D 秩-1 双中心化 + `VMF*VMF` 卷积方差 + `2×2` 算子范数审计 | `research/c2attack/p2_r495_obs2_8_vmf_rank4_probe.py`, `p2_r495_obs2_8_exact_2x2_and_uvm13_test.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `≤ 57 MB / ≤ 1.90s` | 500 组随机秩-1 双中心化恒等式 `max_err = 9.99e-16`；`200×200` `VMF*VMF` 卷积方差 `max = 0.250000000000`；精确 `2×2` 范数 `4·op2x2 = 1.00000` |
| 单格面 OS 转移矩阵 `SU(2)` vs `U(1)` 酸测对比 | `research/c2attack/p2_r495_core_crossover_os_transfer_su2_vs_u1.py` | `OK` (`EXIT=0`, `TOOL-FAIL=0`) | `0 MB / 0.01s` | 匹配二次作用量下，`SU(2)` 仅含偶径向类函数（$0^{++}$ 胶球渐近隙 `4.0`），而 `U(1)` 含奇宇称光子扇区（渐近隙 `2.0`，宏观无限体积下塌缩至 `0`） |
| Lean 4 `OBS2-8/9` & `UVM-13` 双模块机证编译 | `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`, `lean/Pillar2/UVMoatHealing2BA.lean` | `OK` (`LEAN_EXIT=0`, `0 warnings`, `0 sorry`) | 标准公理仅 `[propext, Classical.choice, Quot.sound]` | 活跃 Lean 4 栈升至 **`95` 模块 / `794` 公开（`810` 总计）`0 sorry` 定理** |

---

## §1 新定理 `OBS2-8` 与 `OBS2-9`（VMF 秩-1 双中心化 + `VMF*VMF` 卷积收缩 + Neumann 级数 Schur 抬升，`[T]`）

1. **热核的 5-订书钉 VMF 线性化表示**：在 $S^3 \subset \mathbb{R}^4$ 上写 $\ln K_t(\psi) = c_0 + c_1 \cos\psi + r_t(\psi)$，则任意 5-订书钉外部密度 $q_1(x) \propto \prod_{k=1}^5 K_t(x W_k)$ 精确等价于单向量 von Mises–Fisher 分布 $p_{\vec{h}}(x) \propto e^{\langle x, \vec{h} \rangle}$（$\|\vec{h}\| \le 5 c_1$）乘以微小余项 $e^{R(x)}$（$\mathrm{osc}(R) \le \delta_5 := 5\,\mathrm{osc}(r_t) \approx 0.147$ at $\beta_{\mathrm{eff}} = 0.56$），彻底消去 `OBS2-7` 中随 $k_0^5$ 指数爆炸的 $L^\infty$ 因子。
2. **精确 4D 秩-1 双中心化恒等式（`OBS2-8a`，Lean 4 机证）**：对任意 $x, y, a, b \in \mathbb{R}^4$ 与 $\mathrm{den} = 1 + 4 u_2 \langle a, b \rangle \neq 0$，减去精确**秩-1** 核 $R_{a,b}(x,y) = D_1(x) \frac{(1 + 4 u_2 \langle x, b \rangle)(1 + 4 u_2 \langle a, y \rangle)}{\mathrm{den}} D_2(y)$ 精确得：
   $$(1 + 4 u_2 \langle x, y \rangle) - \frac{(1 + 4 u_2 \langle x, b \rangle)(1 + 4 u_2 \langle a, y \rangle)}{\mathrm{den}} \;=\; 4 u_2 \left\langle x - a,\; \left(I_4 - \frac{4 u_2}{\mathrm{den}} b a^T\right)(y - b)\right\rangle,$$
   同步将 $x$ 与 $y$ 中心化至 VMF 协方差 $\mathrm{Cov}_{p_{\vec{h}}}(x) \preceq \frac{1}{4} I_4$。
3. **精确 `VMF * VMF` 卷积方差收缩（`OBS2-8b`，Lean 4 机证）**：对任意两个独立 VMF 随机元 $X \sim p_{\vec{h}_1}, Y \sim p_{\vec{h}_2}$ 在 $S^3$ 上的群卷积 $Z = X Y$，其横纵协方差特征值精确满足 $\lambda_1 + \lambda_2 - 4\lambda_1\lambda_2 = \frac{1}{4} - 4(\frac{1}{4}-\lambda_1)(\frac{1}{4}-\lambda_2) \le \frac{1}{4}$ 且纵向方差亦恒 $\le \frac{1}{4}$。
4. **50 位 `mpmath.iv` 9 厚片全区间包络认证（零离散化、无单调性假设）**：在 `[0.4800, 0.5600]` 上分 9 个区间厚片进行严格 50 位区间包络认证，全部 9 片一致通过（最小裕度 **`WB-1++ ≥ +0.021585 > 1/50 > 0`**）；联合第 494 轮 `OBS2-7`（`(0, 0.4800]`），**卷 I 统一 Menotti–Onofri 热核零离散化连续 $S^3$ 无条件零-2B 红外地板正式推至 `β_eff ∈ (0, 0.5600]`（为旧 `HK-OS 0.139` 的 `4.03×`）！**
5. **精确 Neumann 级数 Schur-乘积抬升（`OBS2-9`，Lean 4 机证）**：对 $H_A = (I - E_1) + (I - E_2) = 2(I - T)$，由 $H_A^{-1} = \frac{1}{2} I + \frac{1}{2} T^{1/2}(I - T)^{-1} T^{1/2}$ 4 行证毕 $\gamma_{AX} \ge \frac{2(1-\rho_1)}{1-\rho_1+2\tau^2}$（匹配精确 `576×576` 谱至 `0.0001`），并由 Halmos 块对角化证毕 $\gamma_{1P} \ge \frac{\gamma_A \gamma_{AX}(1-\rho_{AB})}{(1-\rho_{AB})\gamma_{AX}+\rho_{AB}\gamma_A} \ge (1-\rho_1)(1-\rho_{AB})$。

---

## §2 新定理 `UVM-13`（精确 $\alpha = 1/2$ Schur 剥离 `3^{3/2} = 5.1962` + `ℤ⁴` 精确 $k=2$ 物种枚举，`[T]`）

1. **精确 $\alpha = 1/2$ Schur 剥离最优性（Lean 4 机证）**：将每条被剥离 1D 时间柱连键的 Dirichlet Schur 补拆为秩-3 差分项 $C_{\mathrm{diff}}$（缩以 $1-\alpha$，代价 $(1-\alpha)^{-3/2}$）与秩-3 质量项 $m_{\mathrm{sf}}^2 \|\frac{A_++A_-}{2}\|^2 \le \frac{1}{2} H_{\mathrm{Neu}}$（代价 $(3/2)^{3/2}$），联合 Haar Cauchy–Schwarz $Z_1(2\alpha\beta)$ 得每连键因子 $(3/4)^{3/2}[\alpha(1-\alpha)]^{-3/2}$，于 $\alpha = 1/2$ 达唯一极小值 **`3^{3/2} = 5.1962`**（严格优于 `UVM-11` 的 `(3/2)^{9/2} = 6.2008`）。
2. **`ℤ⁴` 时间规范 $k = 2$ 精确格面物种计数（Lean 4 机证）**：每个细格元胞含 3 空间根格面 + 3 时间根格面，连键相邻 $k=2$ 有序对精确计为 `36`（空间-空间 `m=7`）+ `48`（混合 `m=5`）+ `6`（时间-时间 `m=3`）= **`90 < 330 = 6 × 55`**，且 Klarner 几何尾项推迟至 $k \ge 3$（`q^3/(1-q)`）。
3. **50 位 `mpmath.iv` 认证总表（100% 诚实 `2π²` + 4-连键 + 保守对角 `8 + m_sf²` + 全 $\beta$ 一致 `BF < 4.50`）**：
   - **裸 4D `SU(2)` Wilson**（$\eta = 1.50\text{ rad}$）：部件 I 压至 **`β ≥ 24`**（`KP = 0.8544 < 1`，较 R487 `80` 降 **`3.33×`**），完整 `2B-A` 定理 2-RP **`β ≥ 36`**（`S_KP = 0.0773`）；
   - **卷 I 统一热核**（$\eta = 2.20\text{ rad}$）：部件 I **`β_eff ≥ 10`**（`KP = 0.4297`，且 **`t2 = 0.000, t3+ = 0.000`** 彻底清零！），完整定理 2-RP **`β_eff ≥ 14`**（`S_KP = 0.1060`）；
   - **Log-Cosine**（$\eta = 1.82\text{ rad}$）：部件 I **`β_eff ≥ 12`**（`KP = 0.2788`），完整定理 2-RP **`β_eff ≥ 17`**（`S_KP = 0.0711`）。

---

## §3 诚实全局坐标与第 496 轮主攻靶标

- **卷 I 统一热核**（100% 严格零估算）：零离散化连续 $S^3$ 零-2B 红外地板 **`β_eff ≤ 0.5600`**（`OBS2-8 [T]`，`4.03× HK-OS`；连续 $S^3$ `WB-1++` 真实天花板已测达 `0.896`）↔ 紫外 `2B-A` **`10`**（部件 I，`t2=t3+=0`）/ **`14`**（完整定理 2-RP，`UVM-13 [T]`），指数-1 小场 Peierls `3.65`（闭 2-复形 `3.20`），反平行不渗流 `2.15`；核心交叉窗仍诚实维持 `[C]`。
- **裸 4D `SU(2)` Wilson**：零-2B 红外地板 **`β ≤ 0.6250`**（`OBS2-5 [T]`）↔ 紫外 `2B-A` **`24`**（部件 I）/ **`36`**（完整定理 2-RP，`UVM-13 [T]`），指数-1 小场 Peierls `6.65`；核心交叉窗仍诚实维持 `[C]`。
- **第 496 轮三路并行攻坚**：(1) 将 `T_L^4` 精确 `k=1` Neumann 行列式比率（`348×` 压缩）引入 50 位 `UVM-14`，把热核部件 I 直接打入**个位数 `β_eff ≤ 9`**；(2) 利用 `c2attack60_core` / 连续 4D 引擎或 `OBS2-9` 精化将热核零-2B 红外地板由 `0.5600` 推向 `0.75–0.85`；(3) 深入 `4D SU(2)` vs `4D U(1)` 3D 空间立方体多格面 OS 转移矩阵非阿贝尔轨道空间曲率 / Bianchi 收缩，持续攻坚核心交叉窗 `2B-B`。
