> goal `2B-B-nonperturbative-crossover` · 第 544 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-6z` 经 Lean 4 机证 + 数值核验全零违例；核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`）· 前置: `docs/R542-M4-6X-Z2-MONOPOLE-BARRIER-AND-36-TWISTEATERS.md`, `docs/R543-M4-6Y-Z2-DUALITY-MASTER-CONSOLIDATION-AND-MONOPOLE-DENSITY.md`
> 无撤回项。

# 第 544 轮：`M4-6z [T]` — 卷 I 统一热核精确 `SO(3) \times \mathbb{Z}_2` 分解、全偶 `T_L^4` 精确 `Z_{\mathrm{SO(3)}} \le Z_0`、3-重 Hölder `L^3` 棋盘收缩与 3D 测地磁单极势垒

## 1. 核心数学结论（全部 `[T]`）

将 R538–R543 的 Wilson `ℤ₂` 对偶与 Twist-Eater 结构完整提升至本项目**卷 I 统一热核作用量** `K_\beta(U) = \sum_{d \ge 1} d e^{-(d^2 - 1)/(2\beta)} \chi_d(U)`，并发现一条极强的新无条件不等式链：

1. **卷 I 热核精确 `SO(3) \times \mathbb{Z}_2` 偶奇分解与全偶 `T_L^4` 全格面 `-1` 双射（`[T]`，Lean 4 `decide` 机证）**：
   分解 `K_\beta(U) = K_\beta^+(\bar{U}) + K_\beta^-(U) = K_\beta^+(\bar{U})(1 + \sigma_P r_\beta(\bar{U}))`，其中 `K_\beta^+(\bar{U}) = \frac{1}{2}(K_\beta(U) + K_\beta(-U)) > 0` 为精确 `SO(3)` 热核（反跖对称性实测 `err = 7.87 \times 10^{-13}`）。
   在任意偶数 4D 环面 `T_L^4` 上，显式构造连键翻转双射：`U_1(x_0\text{ 偶})`、`U_2(x_0+x_1\text{ 偶})`、`U_3(x_0+x_1+x_2\text{ 偶})` 乘 `-1`，精确将全部 `6` 种取向、全部 `6L^4` 个格面同时乘以 `-1`（Lean 4 `decide` 完备核验 `16 \times 6 = 96` 项，脚本 `0` 失败），故 `Z_{\mathrm{SU(2)}}(\text{全 }-1) \equiv Z_{\mathrm{SU(2)}}(\text{全 }+1) = Z_0`！

2. **全 `\beta_0 > 0`、全偶 `L` 精确配分比上界 `Z_{\mathrm{SO(3)}}(\beta_0) \le Z_0(\beta_0)`（`[T]`，Lean 4 机证）**：
   展开 `Z_{\mathrm{SO(3)}} = 2^{-|\mathcal{P}|}\sum_{\tau \in \{\pm 1\}^{|\mathcal{P}|}} Z_{\mathrm{SU(2)}}(\tau)`，由反射正性反磁极大性（`Z(\tau) \le Z_0`）立得对**一切 `\beta_0 > 0` 与一切偶 `L`** 有 `Z_{\mathrm{SO(3)}}(\beta_0) \le Z_0(\beta_0)`！

3. **3-重 Hölder 不相交 2D 平面配对 `L^3(\mathrm{Haar})` 棋盘范数（较 `OBS2-14` `L^\infty` 紧 `1.63\times`–`1.75\times`！`[T]` + `[E]`）**：
   将 4D 格点的 6 种格面取向划分为 3 组连键完全不相交的 2D 平面偶 `\{(0,1),(2,3)\}`, `\{(0,2),(1,3)\}`, `\{(0,3),(1,2)\}`，对 `Z_{|K^-|} = \int d\bar{U}\prod_P |K_\beta^-(\bar{U}_P)|` 施 3-重 Hölder 即得 `Z_{|K^-|}^{1/|\mathcal{P}|} \le \|K_\beta^-\|_{L^3(\mathrm{Haar})}`：
   - `\beta = 0.6678`（`OBS2-14` 旧上限）：`\rho_{\mathrm{chess}} = \|K_\beta^-\|_{L^3}/K_\beta^+(\pi/2) = 0.23612` vs `r_\beta(0) = 0.41409`（紧 **`1.754\times`**）；
   - `\beta = 0.7218`：`0.28055` vs `0.48407`（紧 **`1.725\times`**）；
   - `\beta = 0.8500`：`0.39001 < 0.41421`（紧 **`1.630\times`**），且纯 `SO(3)` 振荡 `\|K_\beta^+ - 1\|_\infty` 在 `\beta = 0.80 / 1.00` 仅 `0.0606 / 0.1650`！

4. **卷 I 热核 3D 立方格 `ℤ₂` 磁单极测地势垒与紧致 `U(1)` Villain/HK 拓扑势垒（`[T]`，Lean 4 机证）**：
   - 3D 立方格 `ℤ₂` 磁单极（`\theta_0 \ge \pi/2`, `\theta_0 \le \sum_{i=1}^5 \theta_i`）：精确有 `\sum_{i=0}^5 \theta_i^2 \ge \frac{3\pi^2}{10} = 2.96088`（`10,000` 组样本 `min = 4.1324`），故二次测地势垒 `S_{\mathrm{cube}}^{\mathrm{HK, quad}} \ge \frac{3\pi^2}{20}\beta_0 \approx 1.4804\,\beta_0`；
   - 4D 紧致 `U(1)` Villain/HK 扭转势垒 `S_{\mathrm{tw}}^{\mathrm{HK, cU(1)}} \ge \frac{\pi^2}{2}\beta_0 \frac{L_2 L_3}{L_0 L_1}`（`T_L^4` 上 `\ge 4.9348\,\beta_0`），对比 4D `SU(2)` 卷 I 热核全部 36 扇区 Twist-Eater `S_{\mathrm{tw}}^{\mathrm{HK, SU(2)}}(U_*) \equiv 0`！

## 2. 认证与机证索引

- **Python 认证脚本**：`research/c2attack/p2_r544_m46z_vol1_hk_so3_z2_factorization_and_monopole_cert.py`（`tools/mem_guard.ps1`：`peak=32MB`, `elapsed=1.3s`, `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`）。
- **Lean 4 机证定理**：`Pillar2.UnconditionalNonPerturbativeClosure.vol1_hk_so3_z2_factorization_zso3_le_z0_and_3d_geodesic_monopole_m4_6z`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`，仅标准公理 `[propext, Classical.choice, Quot.sound]`，`0 sorry`）。

## 3. 诚实边界与下一轮靶标

- 本轮同步审计了 `K_{2,2,2,2}` 上 `R_3`（`d \ge 3`）精确 Peter–Weyl 算子范数 `\|R_3\|_{\mathrm{op}} = u_3(\beta)` 伸缩界：虽将 `dS_{R3}` 压缩 `12.2\times`（`0.808 \to 0.066`），但在 `\beta = 0.7218` 处加回 `dZ_{R3}` 与 2-对共胞腔 `g_{1P}` 扰动后仍在临界边沿，故**红外地板诚实维持 `(0, 0.7218]`**，**核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`**。
- **第 545 轮靶标（`M4-7a`）**：利用本轮 `M4-6z` 的 `Z_{\mathrm{SO(3)}} \le Z_0` + 3-重 Hölder `L^3` 棋盘范数 `0.2805`（`\beta = 0.7218`）与 `0.3468`（`\beta = 0.80`），精确检验 4D 连通 2-曲面计数熵常数 `\mu_{\mathrm{conn}}(\mathbb{Z}^4)` 与 **4D 卷 I 热核夸克禁闭（Wilson 环面积律 `\sigma(\beta) > 0`）无条件上界能否直接从 `OBS2-14` 的 `0.6678` 正式推进至 `0.72+` 乃至更高**，并探索将 `SO(3)` 强耦合集群展开（`u_3 \le 0.0183` 直至 `\beta = 1.0`！）与 `ℤ₂` 中心涡旋耦合提升至全可观测量质量隙！
