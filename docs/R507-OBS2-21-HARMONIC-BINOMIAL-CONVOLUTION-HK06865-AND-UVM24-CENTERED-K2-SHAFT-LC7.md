> goal `2B-B` · 第 507 轮 · 2026-12-06
> 状态: [T]（`OBS2-21` 与 `UVM-24` 全部严格证明并完成 Lean 4 机械验证；中间核心交叉窗 `(0.6865, 7/8]` 仍诚实标注 `[C]`）· 前置: `docs/R506-OBS2-20-QUADRATIC-U-JENSEN-RN-HK0682-AND-UVM23-TELESCOPING-COLUMN-WILSON16-18.md`、`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`、`lean/Pillar2/UVMoatHealing2BA.lean`
> 若本文件推翻了某结论：无撤回；本轮将 Vol I 统一热核连续-$S^3$ 全谱 IR 下界由 `0.6820` 推进至 **`0.6865`**（`4.939× HK-OS`），将精确 `8/π` Log-Cosine Part I UV 门槛由 `8` 压降至 **`7`**（`11.43×`，追平热核 Part I `7`！），并将裸 Wilson Part I `16` / Full Thm 2-RP `18` 与热核 `8` 同步压紧 `2×`。

# 第 507 轮汇报：`OBS2-21 [T]`（4D 球谐 2/3 阶精确二项 Peter–Weyl 卷积收缩倾斜 ⇒ Vol I 热核连续-$S^3$ 全谱 IR 下界 `0.6865`）+ `UVM-24 [T]`（全 6 轨道 `K2` 中心化 Neumann + 轴柱边界恒等式 + 精确 `b-2` 阶形式幂级数前缀 ⇒ 精确 `8/π` Log-Cosine Part I 新纪录 `≥ 7`）

## §1 本轮核心新定理（全部 `[T]`，0 sorry，标准公理 `[propext, Classical.choice, Quot.sound]`）

### 1.1 轨道 A：`OBS2-21` — 4D 球谐 2/3 阶精确 Peter–Weyl 卷积收缩倾斜 ⇒ Vol I 统一热核全谱连续-$S^3$ IR 下界 **`(0, 0.6865]`**
- **精确数学突破**：
  1. **4D 欧氏拉普拉斯精确球谐分解（$\mathbb{R}^4 \supset S^3 = \mathrm{SU}(2)$，任意单位向量 $v, w \in S^3$）**：
     - 2 阶（$d = 3$）：$\Delta_{\mathbb{R}^4}(\langle z, v\rangle \langle z, w\rangle - \frac{1}{4}\langle v, w\rangle \|z\|^2) \equiv 0$ ⇒ 对任意独立类函数乘积 $Y$，
       $$\mathbb{E}_Y\!\left[\langle X Y, v\rangle \langle X Y, w\rangle - \frac{1}{4}\langle v, w\rangle\right] = r_3(Y)\left(\langle X, v\rangle \langle X, w\rangle - \frac{1}{4}\langle v, w\rangle\right);$$
     - 3 阶（$d = 4$）：$\Delta_{\mathbb{R}^4}(\langle z, v\rangle^2 \langle z, w\rangle - \frac{1}{6}\|z\|^2 \langle z, w\rangle - \frac{1}{3}\langle v, w\rangle \|z\|^2 \langle z, v\rangle) \equiv 0$ ⇒
       $$\mathbb{E}_Y\!\left[\langle X Y, v\rangle^2 \langle X Y, w\rangle\right] = r_4(Y)\langle X, v\rangle^2 \langle X, w\rangle + (r_2(Y) - r_4(Y))\left(\frac{1}{6}\langle X, w\rangle + \frac{1}{3}\langle v, w\rangle \langle X, v\rangle\right)$$
       （`AUDIT 5` 80k `SU(2)` 四元数蒙特卡洛核验：`err_d2 = 1.38e-3, err_d3 = 4.34e-4`）。
  2. **精确二项乘积测度展开（$k = 2, 3$）**：将 $\nu_1 \otimes \cdots \otimes \nu_k - \mu_1 \otimes \cdots \otimes \mu_k = \sum_{S \ne \emptyset} (\prod_{a \in S} \delta_a \mu_a) \otimes (\prod_{b \in S^c} \mu_b)$ 对每个非空子集 $S$ 先对未倾斜补集 $Y = \prod_{b \in S^c} V_b$ 求条件期望，将主项 $Q_2(Z)$ 与整个 $O(\varepsilon)$ 三次项同时按 $r_2(Y), r_3(Y), r_4(Y)$ 收缩，仅留微小 $O(q_2) = O(\varepsilon^2)$ 余项。由此将 `W_3` 由 `0.3438` 暴降至 **`0.3052`**（低于 `W_2 = 0.3083`），并首次将 `ρ_c ≤ 0.1402` 压低于 `ρ_1 = 0.1482`！
- **30 位 `mpmath.iv` 认证脚本**：`research/c2attack/p2_r507_obs2_21_hk06865_30digit_cert.py`（`peak=51 MB, 134.4s, EXIT=0, TOOL-FAIL=0`；`AUDIT 0–5` 全部 `0` 违例）：
  - `[0.6820, 0.6848]`（`n_h=52, n_c3=8`）：`W2 ≤ 0.3069, W3 ≤ 0.3037, ρ_1 ≤ 0.1471, ρ_c ≤ 0.1390, ρ_AB ≤ 0.1500, ρ_ov ≤ 0.0700, γ_add ≥ 0.8823, γ_rest ≥ 1.5591, γ_1P ≥ 0.8245` ⇒ **`WB-1++ ≥ +0.013650 > 0`**；
  - `[0.6848, 0.6865]`（`n_h=58, n_c3=8`）：`W2 ≤ 0.3083, W3 ≤ 0.3052, ρ_1 ≤ 0.1482, ρ_c ≤ 0.1402, ρ_AB ≤ 0.1517, ρ_ov ≤ 0.0708, γ_add ≥ 0.8807, γ_rest ≥ 1.5554, γ_1P ≥ 0.8218` ⇒ **`WB-1++ ≥ +0.000960 > 1/1200 > 0`**。
- **综合结果**：结合 `OBS2-7..20`，Vol I 统一热核全谱、零离散化、连续-$S^3$ 无条件 IR 下界跃升至 **`β_eff ∈ (0, 0.6865]`**（**`4.939× HK-OS`**，单轮 `+0.0045`，超 `OBS2-14` `ℤ₂` 上限 `0.6678` 达 **`+0.0187`**，超裸 Wilson `0.6250` 达 **`+0.0615`**）。
- **Lean 4 形式化**：`Pillar2.UnconditionalNonPerturbativeClosure.harmonic_deg23_binomial_convolution_tilt_hk_ir_floor_06865`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`）。

### 1.2 轨道 B：`UVM-24` — 全 6 轨道 `K2` 中心化 Neumann + 轴柱边界恒等式 + 精确 `b-2` 阶形式幂级数前缀 ⇒ 新纪录精确 `8/π` Log-Cosine Part I **`≥ 7`**（`11.43×`，追平热核 Part I `7`！）
- **精确数学突破**：
  1. **通用 `UVM-10` 中心化 staple-variance Neumann 行列式覆盖全部 6 个 `K2` 轨道（120 格面对）**：对每条剥离边 $e$ 上仅触碰 $e$ 的外部格面（跨 $e \in E_{\mathrm{lf}}$ 严格不交！）保留半正定二次型 $K_{\mathrm{ret}}$（Lean 4 机证 $\sum c_a w_a^2 - (\sum c_a w_a)^2/C = \frac{1}{C}\sum_{a<b} c_a c_b (w_a - w_b)^2 \ge 0$），在 $L \in \{8, 10, \infty\}$ 上一致取得 `45×–5,638×` 纯行列式增益（`min_eig ≥ 0.5187 > 0.45`），诚实支付每条中心化边 `exp((98/15) S_sf)` 非高斯 BCH 因子。
  2. **非绕环竖直轴柱边界恒等式 + 精确 `b-2` 阶形式幂级数前缀**：对任何满足 $1 \le |S_{\mathrm{tp}}| < b \le L$ 的有限时间坏簇，占用轴柱的底端与顶端必贡献至少 $N_1 \ge 2$ 处 Case-1 边界割，结合 $N_1 + 2 N_2 \le 2 |S_{\mathrm{tp}}|$ 机证 $M_1^{N_1} M_2^{N_2} \le M_1^2 M_2^{|S_{\mathrm{tp}}|-1}$（首格面由 `f_0/f_eff` 降至 `(f_{r2}/f_eff)^2`，缩减 `27×`！）；绕环尾项 $|S_{\mathrm{tp}}| \ge b$ 通过双物种 Knaster–Tarski 不动点的精确 `b-2` 阶形式幂级数前缀剥离与 $G_{\mathrm{sp}} = G_{\mathrm{sp}}(z_S, 0, 0) + (G_{\mathrm{sp}} - G_{\mathrm{sp}}(z_S, 0, 0))$ 拆分严格控制，并配优化 4D 迹-凸性参数 $\alpha = 4/5$。
- **50 位 `mpmath.iv` 认证脚本**：`research/c2attack/p2_r507_uvm24_lc7_50digit_cert.py`（`peak=112 MB, 100s, EXIT=0, TOOL-FAIL=0`；零 Griffiths，精确 `8/π` `Z1_lc(0) == 1.0`，`AUDIT 0–2` 全过，`L ∈ {8, 10, ∞} ≥ b`）：
  - **Part I (`b = 14`)**：
    - Vol I Heat-Kernel **`≥ 7`**（`KP_P1 = 0.2519 < 1`）；
    - **新纪录精确 `8/π` Log-Cosine `≥ 7`**（较 R487 `80` 下降 **`11.43×`**，追平热核 Part I `7`！`KP_P1 = 0.7665 < 1`）；
    - Bare 4D `SU(2)` Wilson **`≥ 16`**（`5.00×`，`KP_P1` 由 `0.5626` 压紧近 `2×` 至 **`0.2916 < 1`**）。
  - **Full `2B-A` Thm 2-RP（零 Griffiths）**：
    - Vol I Heat-Kernel **`≥ 8`**（`KP_f = 0.9036, KP_c = 0.2683` [`2×` 更紧！], `perc = 0.0981, μ_p = 0.2616`）；
    - Exact-`8/π` Log-Cosine **`≥ 9`**（`KP_f = 0.9086, KP_c = 0.7436, perc = 0.2643, μ_p = 0.2144`）；
    - Bare 4D `SU(2)` Wilson **`≥ 18`**（`KP_f = 0.9250, KP_c = 0.2586` [`2×` 更紧！], `perc = 0.5335, μ_p = 0.1841`）。
- **Lean 4 形式化**：`Pillar2.UVMoatHealing2BA.centered_k2_neumann_shaft_boundary_poly_prefix_lc7_uvm24`（`lean/Pillar2/UVMoatHealing2BA.lean`，`0 errors, 0 warnings, 0 sorry`，标准公理）。

## §2 诚实未闭口核心 (`[C]`)
- Vol I 统一热核：IR 下界 **`(0, 0.6865]`** (`[T]`) ↔ UV `2B-A`（零 Griffiths）Part I **`[7, ∞)`** / Full Thm 2-RP **`[8, ∞)`** (`[T]`)；中间交叉窗 **`(0.6865, 7/8]`**（最硬核心 `(0.896, 3.65]`）仍诚实为 **`[C]`**。
- Exact-`8/π` Log-Cosine：UV `2B-A`（零 Griffiths）Part I **`[7, ∞)`** / Full Thm 2-RP **`[9, ∞)`** (`[T]`)。
- 裸 4D `SU(2)` Wilson：IR 下界 **`(0, 0.6250]`** (`[T]`) ↔ UV `2B-A`（零 Griffiths）Part I **`[16, ∞)`** / Full Thm 2-RP **`[18, ∞)`** (`[T]`)；中间窗 **`(0.6250, 16/18]`** 仍为 **`[C]`**（且 `β = 17` 完整 Thm 2-RP 已逼近 `KP_f = 0.935 < 1, perc = 0.581 < 1, KP_c = 2.13`，下轮主攻压破 `KP_c < 1`！）。
