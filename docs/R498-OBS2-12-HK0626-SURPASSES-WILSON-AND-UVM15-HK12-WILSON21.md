> goal `2B-B` · 第 498 轮 · 2026-12-06
> 状态: `[T]`（`OBS2-12` + `UVM-15` 完整 Lean 4 机证 + 50 位 `mpmath.iv` 认证）；核心非微扰交叉窗 `2B-B` 诚实维持 `[C]` · 前置: `docs/R497-OBS2-11-ADDITIVE-REST-SCHUR-3PAIRING-HK0600.md`, `docs/R496-UVM14-SINGLE-DIGIT-HK9-THM2RP13-AND-OBS2-10-DUAL-L3.md`
> 无撤回结论。

# 第 498 轮：`OBS2-12 [T]`（卷 I 统一热核零离散化连续 `S³` 红外地板 `β_eff ≤ 0.6260` 首次严格超越裸 Wilson `0.6250`）与 `UVM-15 [T]`（精确 `k=2` Feynman Neumann + 1 行字典序过去行列式 + 二分树 `39.41` 将热核完整 `2B-A` 定理 2-RP 压至 `12` [`25.0×`]、Log-Cosine 部件 I 压至 `10`、裸 Wilson 压至 `21 / 33`）

---

## §1 本轮两项主定理总览

本轮在 **红外端（零离散化连续 `S³` 零-2B 地板）** 与 **紫外端（100% 诚实 `Vol(S³) = 2π²`、全 4-连键剥离、全 `β` 一致 `BF < 4.50` 之 `2B-A` 护城河愈合）** 双向同步推进，新增两条 Lean 4 机证（`0 errors, 0 warnings, 0 sorry`，仅标准三公理 `[propext, Classical.choice, Quot.sound]`）+ 50 位 `mpmath.iv` 严格认证定理：

| 维度 | 动作 / 规范模型 | 第 497 轮状态 | **第 498 轮新状态（50 位 `mpmath.iv` + Lean 4 `[T]`）** | 核心杠杆 |
|---|---|---|---|---|
| **红外零-2B 地板（零离散化连续 `S³`）** | 卷 I 统一 Menotti–Onofri 热核 | `β_eff ≤ 0.6000` (`4.32× HK-OS`) | **`β_eff ≤ 0.6260` (`4.50× HK-OS`) — 首次严格超越裸 Wilson `OBS2-5` (`0.6250`)！** | Popoviciu–CS 加权倾斜引理 + Euler 四平方多卷积分母 `m_2, m_3` + 耦合 `(h_1, h_2)` 上确界 + 闭式 Bessel `E_0[K_anti]` |
| **紫外 `2B-A` 部件 I / 完整定理 2-RP** | 卷 I 统一热核（`η = 2.20 rad`） | `9` (`KP=0.5887`) / **`13`** (`23.08×`) | `9` (`KP=0.1922`) / **`12` (`25.00×` 较 R487 `300`)** | 1 行字典序过去对角 Schur 界 `8+m²-4/(8+m²)` + 二分格面-连键树 `15^{15}/14^{14}=39.41 < 40` + 全 `120` 组 `k=2` Feynman Neumann 行列式 |
| **紫外 `2B-A` 部件 I / 完整定理 2-RP** | Log-Cosine（`η = 1.82 rad`） | **`11`** / `15` | **`10`** (`KP=0.3918`, `8.00×`) / `15` (`μ_p=0.1808`) | 同上 |
| **紫外 `2B-A` 部件 I / 完整定理 2-RP** | 裸 4D `SU(2)` Wilson（`η = 1.50 rad`，零 Bianchi） | **`23`** / **`34`** (`8.82×`) | **`21`** (`KP=0.7776`, `3.81×`) / **`33`** (`9.09×`) | 同上（无 Bianchi 假设） |

- **活跃 Lean 4 证明栈**：**`95` 模块 / `799` 公开（`815` 总计）`0 sorry` 定理**（本轮新增 `OBS2-12` 与 `UVM-15`）。
- **核心非微扰交叉窗 `2B-B` 诚实状态**：卷 I 统一热核 `(0.6260, 9/12]`（最硬核心 `(0.896, 3.65]`）与裸 Wilson `(0.6250, 21/33]` 仍严格标为 **`[C]`**（绝不伪造闭合）。

---

## §2 红外端定理 `OBS2-12 [T]`（`popoviciu_variance_tilt_coupled_multiconv_hk_ir_floor_0626`）

### §2.1 四条精确解析核心（Lean 4 完整机证，文件：[UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean)）

1. **Popoviciu–Cauchy–Schwarz 加权倾斜引理（3 行初等证明）**：
   对任意参考测度 $p_0$ 与满足 $1 \le w \le \alpha$（$\alpha \ge 1$）、均值 $\bar{w} = \mathbb{E}_0[w] \in [1, \alpha]$ 的倾斜测度 $dp = \frac{w}{\bar{w}} dp_0$，由 $(w-1)(\alpha-w) \ge 0$ 得 $\mathrm{Var}_0(w) \le (\bar{w}-1)(\alpha-\bar{w})$，且精确配方恒等式（Lean 4 机证）：
   $$\frac{(\bar{w}-1)(\alpha-\bar{w})}{\bar{w}^2} = \frac{(\alpha-1)^2}{4\alpha} - \frac{((\alpha+1)\bar{w} - 2\alpha)^2}{4\alpha \bar{w}^2} \le \frac{(\alpha-1)^2}{4\alpha},$$
   故对任意 $Y \in L^2(p_0)$，
   $$\left|\mathbb{E}_p[Y] - \mathbb{E}_0[Y]\right| \le \frac{\alpha - 1}{2\sqrt{\alpha}} \sqrt{\mathrm{Var}_0(Y)}.$$
   （500 组随机对抗分布审计 [p2_r498_obs2_12_weighted_exact_probe.py](file:///d:/Dev/math/research/c2attack/p2_r498_obs2_12_weighted_exact_probe.py) 得 `max_viol = -1.337e-2 ≤ 0`。）此引理同步紧化 `m_min(h)`、`μ_max(h)` 与方向方差 `var_1(h)`（将 `var_1` 由 `0.300` 压至 `0.281`、`μ_max` 由 `0.508` 压至 `0.462`）。

2. **Euler 四平方四元数范数乘法性 & 精确多卷积边际下界 `m_min_2, m_min_3`**：
   对任意 $x, y \in \mathbb{H} \cong \mathbb{R}^4$ 机证 $\|x y\|^2 = \|x\|^2 \|y\|^2$，立得独立连键卷积均值满足 $\|\mathbb{E}[U_2 U_3]\| \le \mu_{\max}^2$、$\|\mathbb{E}[U_2 U_3 U_4]\| \le \mu_{\max}^3$。结合逐点下界 $K_t(\psi) \ge 1 + 4 u_2 \cos\psi - R_{3,\mathrm{neg}}$，证毕 `ρ_ov`, `ρ_pair`, `ρ_AB`, `ρ_c` 的真实多卷积边际分母：
   $$m_{\min,2} \ge 1 - 4 u_2 \mu_{\max}^2 - R_{3,\mathrm{neg}} \approx 0.912, \qquad m_{\min,3} \ge 1 - 4 u_2 \mu_{\max}^3 - R_{3,\mathrm{neg}} \approx 0.954,$$
   彻底消除 `OBS2-11` 将多卷积边际误压至单连键 `m_1 ≈ 0.831` 的损耗。

3. **耦合 `(h_1, h_2)` 上确界 + 闭式 Bessel 恒等式（零求积包裹误差）**：
   - 在 `ρ_1` 双中心化界中，$D_1(x) \ge m_{\min}(h_2)$ 与 $D_2(y) \ge m_{\min}(h_1)$ 在平方根下精确配对为 $\sqrt{\frac{\mathrm{var}_1(h_1)}{m_{\min}(h_1)} \cdot \frac{\mathrm{var}_1(h_2)}{m_{\min}(h_2)}}$，将 `var_1(0)` 与 `m_min(h_max)` 彻底解耦；
   - 由精确 $S^3$ Bessel 恒等式 $\mathbb{E}_{\mathrm{VMF}(h)}\!\left[\frac{\sin(d\psi)}{\sin\psi}\right] = \frac{d I_d(h)}{I_1(h)}$ 得零求积误差闭式 $\mathbb{E}_{\mathrm{VMF}(h)}[K_t(\pi-\psi)] = \sum_{d\ge 1} (-1)^{d-1} d^2 e^{-t(d^2-1)/4} I_d(h)/I_1(h)$，且 $\lambda_\perp(h) = I_2(h)/(h I_1(h))$ 幂级数系数比 $\frac{1}{k+2}$ 严格递减保证精确单调端点包络。

4. **4 行 Hilbert 空间 3-连键投影 Gram 不等式（为下轮 `η_3` 冲刺 `0.65+` 奠基）**：
   对任意非负范数 $a_0, \dots, a_3$ 与成对交叠 $\eta_3 \ge 0$ 机证 $\sum a_i^2 + \eta_3 \sum_{i \neq j} a_i a_j \le (1 + 3\eta_3) \sum a_i^2$，从而 $\sum_{i=1}^4 \|(P_i^* - P_0) g\|^2 \le (1 + 3\eta_3) \|g\|^2$（在 $S_3$ `1296×1296` 与 `2T` 精确审计中 `0` 违例，见 [p2_r498_obs2_12_eta3_probe.py](file:///d:/Dev/math/research/c2attack/p2_r498_obs2_12_eta3_probe.py)）。

### §2.2 50 位 `mpmath.iv` 认证记录（[p2_r498_obs2_12_hk0626_50digit_cert.py](file:///d:/Dev/math/research/c2attack/p2_r498_obs2_12_hk0626_50digit_cert.py)）

全 9 区间厚片覆盖 `[0.6000, 0.6260]` 全过（零离散化、零分支定界），最紧片 `[0.6250, 0.6260]`：`m_1 ≥ 0.8314`, `m_2 ≥ 0.9116`, `m_3 ≥ 0.9543`, `ρ_1 ≤ 0.1343`, `ρ_c ≤ 0.1301`, `γ_add ≥ 0.8964`, `γ_rest ≥ 1.3299`, `γ_1P ≥ 0.8162`, **`WB-1++ ≥ +0.008343 > 1/125 > 0`**。联合 `OBS2-7 / 8 / 11` 无条件认证全连续区间 **`β_eff ∈ (0, 0.6260]`（`4.50× HK-OS`，首次严格超越裸 Wilson `0.6250`！）**。

---

## §3 紫外端定理 `UVM-15 [T]`（`exact_k2_neumann_lex_past_bipartite_tree_uvm15`）

### §3.1 三条精确机制（Lean 4 完整机证，文件：[UVMoatHealing2BA.lean](file:///d:/Dev/math/lean/Pillar2/UVMoatHealing2BA.lean)）

1. **1 行字典序过去对角 Schur 行列式界（对任意有限子集 $E_{\mathrm{lf}} \subset \mathbb{Z}^4$ 一致成立）**：
   按字典序逐点剥离 $E_{\mathrm{lf}} = \{e_1 <_{\mathrm{lex}} \dots <_{\mathrm{lex}} e_m\}$ 时，每一步 $r$ 的全部 4 个负方向近邻 $P_1(e_r) = \{e_r - \hat{\mu}\}_{\mu=0}^3$ 必然全部落在 $V_{r-1}$ 中且彼此 $L^1$ 距离为 $2$（两两不相邻），故限制算子精确对角 $H_{P_1} = (8 + m_{\mathrm{sf}}^2) I_4$。由 5-格点二次型精确配方（Lean 4 机证）与 Rayleigh 单调性：
   $$\det(S_{\mathrm{lf}}) \le \left( 8 + m_{\mathrm{sf}}^2 - \frac{4}{8 + m_{\mathrm{sf}}^2} \right)^{|E_{\mathrm{lf}}|} \approx (7.526)^{|E_{\mathrm{lf}}|},$$
   无需矩阵求逆或 Fourier 积分即对一切 $k \ge 3$ 簇每连键压低 `(7.526/8.025)^{3/2} = 0.908`（在 `q` 中立方压低 `0.749`）。

2. **二分格面–连键树精确 Lagrange 反演（`B_tree = 15^{15}/14^{14} = 39.4073 < 40 < 55`）**：
   在 $\mathbb{Z}^4$ 格面–连键二分关联树中，根格面有 4 条连键（20 槽位），每个非根格面跨父连键进入后仅余 **3 条新连键 × 5 邻格面 = 15 槽位**（$w = z(1+w)^{15}$），由 Lagrange 反演得精确 rooted 计数上界：
   $$N_k(p_0) \le \frac{20}{15(k-1)+20} \binom{15(k-1)+20}{k-1},$$
   特化给出 $N_2 = 20$（精确）、$N_3 = 490 < 55^2 = 3025$（**`6.17×` 压缩**）、渐近分支常数 $B_{\mathrm{tree}} = 15^{15}/14^{14} = 39.4073 < 40$（取代 `55`）。

3. **全 `120` 组 4D-连键相邻 `k=2` 格面对之精确有限秩 Feynman Neumann 行列式**：
   覆盖全部 `6` 类几何物种（`24 + 12 + 48 + 24 + 6 + 6 = 120 = 6 × 20`，包含全部 30 组共享时间连键的对子以消除任何邻接定义歧义），在 $b \in \{6, 10, 12\}$ 与 $L \in \{6, 8, 10, \infty\}$ 上一致满足 $\lambda_{\min}(I - M) \ge 0.3146 > 0$，将 `t_k2` 压缩 `400×–50,000×` 至 `10^{-6}` 量级。

### §3.2 50 位 `mpmath.iv` 认证记录（[p2_r498_uvm15_50digit_cert.py](file:///d:/Dev/math/research/c2attack/p2_r498_uvm15_50digit_cert.py)，`61 MB, 13.2s, EXIT=0, TOOL-FAIL=0`）

100% 诚实 `Vol(S³) = 2π²`、全 4-连键剥离、全 `β` 一致 `BF < 4.50`、Wilson 零 Bianchi 假设：
- **卷 I 统一热核（`η = 2.20 rad`）**：部件 I `β_eff ≥ 9`（`b=10, KP = 0.1922 < 1, t1=7.61e-5, t2=1.57e-6, t3+=0.0052`）；**完整 `2B-A` 定理 2-RP `β_eff ≥ 12`**（`b=6, R_0=10, R_1=17, S_KP = 0.2809 < 1/e, perc = 2.139e-2, μ_p = 0.1559 > 0.1510`，较 R487 `300` 压缩 **`25.00×`**）；
- **Log-Cosine（`η = 1.82 rad`）**：**部件 I `β_eff ≥ 10`**（`KP = 0.3918 < 1`，较 R487 `80` 压缩 `8.00×`）；完整定理 2-RP `β_eff ≥ 15`（`S_KP = 0.2723, μ_p = 0.1808 > 0.1510`）；
- **裸 4D `SU(2)` Wilson（`η = 1.50 rad`）**：**部件 I `β ≥ 21`**（`b=12, KP = 0.7776 < 1`，较 R487 `80` 压缩 `3.81×`）；**完整定理 2-RP `β ≥ 33`**（`b=6, R_0=10, R_1=19, S_KP = 0.2617 < 1/e, μ_p = 0.1580 > 0.1510`，较 R487 `300` 压缩 **`9.09×`**）。

---

## §4 下一轮（第 499 轮）靶点

1. **红外端（`OBS2-13`）**：将本轮已机证的 `1 + 3 η_3` 投影 Gram 定理配合连续 $S^3$ 解析 $\eta_3 = \rho_\mu(W_{-1}, W_{-2})$ 上界（利用类函数精确因子分解 $d\mu(u_2, z, w_2) \propto [K(u_2 w_2)\pi_2(u_2)][\pi_1(z^{-1} w_2)\pi_Z(z)] dw_2$）+ 精确加权-$D_1$ 协方差积分，将零离散化卷 I 热核进一步推进至 **`β_eff ≥ 0.65–0.68+`**；
2. **紫外端（`UVM-16`）**：利用时间规范下时间格面仅含 2 条空间连键（每新增时间格面仅增 1 条空间连键而非 3 条）的双物种二分树生成函数（替代全按空间格面 `c_1^3` 计价的 `q`），直攻卷 I 热核部件 I **`β_eff = 8`**（`10.0×` 压缩）与裸 Wilson 部件 I **`β = 19–20`**；
3. **核心非微扰交叉窗 `2B-B`**：在通过 `4D U(1)` 试金石（$\beta_c^{\mathrm{U(1)}} \approx 1.011$）前提下，推进 `(0.896, 3.65]` 区间非阿贝尔多尺度块转移收缩机制研究。
