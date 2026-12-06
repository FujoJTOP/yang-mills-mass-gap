> goal `2B-B` · 第 513 轮 · 2026-12-06
> 状态: [T]（`OBS2-27` 与 `UVM-30` 全定理机证 + 30/50 位认证完成；核心交叉窗 `2B-B` 诚实维持 `[C]`）· 前置: `docs/R512-OBS2-26-TOWER-SCHUR-HK07090-AND-UVM29-3D-SCHUR-TOPONOGOV-ZDP.md`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`, `lean/Pillar2/UVMoatHealing2BA.lean`
> 若本文件推翻了某结论：无撤回；本轮将 Vol I Heat-Kernel 无条件全谱 IR 地板正式击穿 `0.7100` 推至 `(0, 0.7100]`（`5.108× HK-OS`），并刷新裸 4D $\mathrm{SU}(2)$ Wilson Part I UV 门槛历史新纪录 `β ≥ 15 → β ≥ 14`（较原始 `80` 压缩 `5.71×`！）。

# 第 513 轮双突破：`OBS2-27 [T]`（Vol I Heat-Kernel IR 地板击穿 `0.7100`）与 `UVM-30 [T]`（裸 Wilson Part I 历史新纪录 `β ≥ 14`）

---

## §1 本轮核心成果总览

| 轨道 | 定理编号 | 精确机制 | 认证范围与核心数值 | 状态 | 源文件 / 认证脚本 |
|---|---|---|---|---|---|
| **Track A (IR)** | **`OBS2-27`** | Exact $\mathrm{Cov}_{\nu_3\times\nu_4}(M_2, Q)/Z_2$ + 四元数乘性范数 $W_2$ 界 + $\mathrm{Var}_\nu(Q)$ 扣减 + $Z_2 \ge 1 - 4u_2\mu_g^4 - R_{3,\mathrm{neg}}$ + $P_{\mathrm{add},-i}$ 正交投影与 Tower 交叉项 | **`[0.7090, 0.7100]`** 30 位通过：`W_2 ≤ 0.2776`, `r_AB ≤ 0.1478`, `γ_rest ≥ 1.5522`, `γ_1P ≥ 0.8243`, **`WB-1++ ≥ +0.002107 > 1/500 > 0`**；累计 IR 地板 **`(0, 0.7100]` (`5.108× HK-OS`)**，完整 `2B-A` 窗比 **`9.859× < 10×`**，Part I 窗比 **`8.451×`** | **`[T]`** | `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` (`cov_m2q_quaternion_norm_padd_proj_hk_ir_floor_07100`), `research/c2attack/p2_r513_obs2_27_hk07100_30digit_cert.py` (`91 MB, 127.26s, EXIT=0, TOOL-FAIL=0`) |
| **Track B (UV)** | **`UVM-30`** | $\mathrm{SU}(2)$ **Schur-Test Vertical-Run 定理** + **$y=1$ 双切片外立方 & 竖直堆叠对偶定理** + **3D 切片纯空间变分 PSD 见证 $P_{\mathrm{pure},R=3}$** (`97` 点) + 4D $R=4$ (`160` 点) | **新历史纪录 Bare 4D $\mathrm{SU}(2)$ Wilson Part I `β ≥ 14`**（`5.71×` 压缩，`b=18: KP_P1=0.8900 < 1`, **`b=22: KP_P1=0.8408 < 1`**）；同步压紧 **HK Part I `β ≥ 6`**（`KP_P1: 0.7754 → 0.5233 < 1`）与 **LC Part I `β ≥ 7`**（`KP_P1: 0.4953 → 0.4827 < 1`） | **`[T]`** | `lean/Pillar2/UVMoatHealing2BA.lean` (`schur_test_vertical_run_y1_twoslice_3d_psd_wilson14_p1_uvm30`), `research/c2attack/p2_r513_uvm30_wilson14_p1_50digit_cert.py` (`258 MB, 91.09s, EXIT=0, TOOL-FAIL=0`) |

- **Lean 4 活跃证明栈**：累计达 **`95` 模块 / `829` 公开（`845` 总计）`0 sorry` 定理**，全部零错误、零告警，公理脚印严格限于 `[propext, Classical.choice, Quot.sound]`。
- **诚实边界声明（`[C]`）**：核心非微扰交叉窗 `2B-B`（Vol I Heat-Kernel `(0.7100, 7)` [Part I `(0.7100, 6)`，最硬中核 `(0.896, 3.65]`]；Bare Wilson `(0.6250, 14/17)`）尚未全局闭合，诚实维持 **`[C]`**。

---

## §2 Track A：`OBS2-27 [T]`（Vol I Heat-Kernel IR 地板击穿 `0.7100`）

### 2.1 两条精确解析新定理

1. **Exact $\mathrm{Cov}_{\nu_3 \times \nu_4}(M_2, Q)/Z_2$ + 四元数乘性范数纯相互作用 $W_2$ 界**：
   - 在 $L^2(\mu_{34})$ 上，正交投影 $P_{34}^{\mathrm{rest}}$ 恒等零化线性项 $d_3 \mu_4 + \mu_3 d_4$，仅剩纯相互作用二次型 $Q(U_3, U_4) = \langle v, d_3 d_4 \rangle^2$（$d_i = U_i - \mu_i$）。
   - 由精确协方差倾斜恒等式（消去旧 `1.44×` Radon–Nikodym `m_max_2 / m_min_2` 放大）：
     $$\mathbb{E}_{\mu_{34}}[Q] = \mathbb{E}_{\nu}[Q] + \frac{\mathrm{Cov}_{\nu}(M_2, Q)}{Z_2}, \qquad Z_2 = \mathbb{E}_{\nu}[M_2] \ge 1 - 4 u_2 \mu_g^4 - R_{3,\mathrm{neg}}.$$
   - 由四元数乘性范数 $\langle v, d_3 d_4 \rangle = \|d_4\| \langle w, d_3 \rangle$（$w = v \overline{d_4}/\|d_4\| \in S^3$）及单位四元数精确四阶矩恒等式 $\mathbb{E}_{\nu_4}[\|d_4\|^4] = (1 - \|\mu_4\|^2)^2 + 4\|\mu_4\|^2 \mathrm{Var}_{\nu_4}(\langle U_4, \hat{\mu}_4 \rangle)$：
     $$\mathbb{E}_{\nu}[Q] \le W_{1,0}(3)(1 - \|\mu_4\|^2), \qquad \mathrm{Var}_{\nu}(Q) \le e_{4,\nu}(3)\,\mathbb{E}_{\nu_4}[\|d_4\|^4] - \big(\lambda_{\min}(3)(1 - \mu_{\max}(4)^2)\big)^2.$$
   - 其中 $e_{4,\nu}(3)$ 经 Minkowski $L^4$ 界严格计入 5-staple 倾斜漂移与 $h$-box 中心偏移 $|\mu_0(h) - m_{\mathrm{mid}}|$。
2. **$P_{\mathrm{add},-i}$ 正交投影与 Tower-Property Schur 交叉项**：
   - 令 $g_i^{\mathrm{opt}} = (I - P_{\mathrm{add},-i}) E_i f_i$（满足 $P_{\mathrm{rest}} g_i^{\mathrm{opt}} = P_{\mathrm{rest}} E_i f_i$ 恒等式），则 $\|g_i^{\mathrm{opt}}\| \le \rho_{cr} \|f_i\|$（使用消去后的 $W_{3r}$）。
   - 对 $P_{\mathrm{add},-i} E_i f_i = \sum_{j \ne i} h_j$ 解 $3 \times 3$ 法方程得 $h_{\max} \le \frac{\rho_{\mathrm{ov}}}{1 - 2 \rho_{\mathrm{ov}}} \|f_i\|$（$\rho_{\mathrm{ov}} < 1/2$），导出 $\|\Pi_{(k,l)} g_i^{\mathrm{opt}}\| \le \rho_{1\to 2}^{\mathrm{rest}} \left(1 + \frac{\rho_{\mathrm{ov}}}{1 - 2\rho_{\mathrm{ov}}}\right) \|f_i\|$（使用消去 + 四元数界的 $W_2$）。

### 2.2 审计与 30 位认证记录（`p2_r513_obs2_27_hk07100_30digit_cert.py`）

- **`AUDIT 12a`**（10 组精确 4-连键 Gibbs 矩阵）：`max(rest_emp - sum_ub) = -0.02536`（`0` 违例，PASS）。
- **`AUDIT 12b`**（60k $\mathrm{SU}(2)$ VMF MC）：`max(emp - ub) = -0.01707`（`0` 违例，PASS）。
- **30 位 `mpmath.iv` 认证**：`[0.7090, 0.7100]`（`n_h=60, n_c3=10`）：
  `W_2 ≤ 0.2776`, `W_3 ≤ 0.3182`, `W_{3r} ≤ 0.3114`, `ρ_1 ≤ 0.1528`, `ρ_c ≤ 0.1530`, `ρ_{cr} ≤ 0.1515`, `ρ_{1→2}^r ≤ 0.0714`, `ρ_{1→2}^{opt} ≤ 0.0762`, `ρ_AB ≤ 0.1478`, `ρ_ov ≤ 0.0704`, `γ_add ≥ 0.8843`, `γ_rest ≥ 1.5522`, `γ_1P ≥ 0.8243`, **`WB-1++ ≥ +0.002107 > 1/500 > 0`**（`91 MB, 127.26s, EXIT=0, TOOL-FAIL=0`）。

---

## §3 Track B：`UVM-30 [T]`（裸 4D $\mathrm{SU}(2)$ Wilson Part I 历史新纪录 `β ≥ 14`）

### 3.1 三条精确解析新定理

1. **$\mathrm{SU}(2)$ Schur-Test Vertical-Run 定理**：
   - 对任意 Case-1 长度为 $m \ge 1$ 的竖直堆叠空间连键链（两端外时间格面均自由），由 Haar 不变性每个转移核 $K_j$ 的行和与列和均为 $Z_1(\beta)$，故由 Schur 检验 $\|T_{K_j}\|_{L^2 \to L^2} \le Z_1(\beta)$，Cauchy–Schwarz 一步给出：
     $$\langle w_1, T_{K_1}\cdots T_{K_{m-1}} w_m \rangle_{L^2(\mathrm{SU}(2))} \le Z_1(2\alpha\beta)\, Z_1(\beta)^{m-1}.$$
   - 乘以两端外时间格面高斯预因子 $d_3 = (1-\alpha)^{-3 G_{00}}$ 即得整条竖直链贡献 $\le f_{r1} f_{\mathrm{mid}}^{m-1}$，**彻底从 Case-1 中消去 $\sqrt{f_{\mathrm{end}} f_{r2}}$**（$f_{\mathrm{sp}} = \max(f_{r1}, f_{\mathrm{mid}})$），且每个内部堆叠时空立方拥有 $4 \times \frac{1}{4} = 1$ 整份非顶连键红利 $f_{\mathrm{mid}}/f_{r1}$，对称拆分给上下格面各得 $\sqrt{f_{\mathrm{mid}}/f_{r1}}$。
2. **精确 $y = 1$ 双切片外立方与竖直堆叠对偶定理**：
   - 对任意 $|S_{\mathrm{tp}}| = 1$ 的连通团簇，唯一坏时间格面 $q$ 仅连接两个相邻时间切片 $\{t_0, t_0+1\}$，故 $S_{\mathrm{sp}} \subset \{t_0, t_0+1\}$。
   - 每个 $p \in S_{\mathrm{sp}}$ 的**外侧**时空立方 $100\%$ 自由（顶面权 `1`，四侧面权 `(1-\alpha)/4`），贡献 $\exp(-E_w(1, (1-\alpha)/4))$ 且对 $q$ 零补偿；**内侧**时空立方或自由、或堆叠（$\sqrt{f_{\mathrm{mid}}/f_{r1}}$）、或被 $q$ 阻挡（每 $q$ 至多阻挡 `8` 个内立方，由 $\gamma_{\mathrm{in},y1}^{-8}$ 补偿）。
   - Lean 4 机检同步验证精确度-2 提取恒等式 $c_1 = 4 f(1/2) - f(1)$ 与 $c_2 = 2 f(1) - 4 f(1/2)$。
3. **精确 3D 切片纯空间变分 PSD 见证 $P_{\mathrm{pure},R=3}$（`97` 点）+ 4D $R=4$（`160` 点）**：
   - 纯空间团簇 $E$ 全部连键位于单一时间片 $t_0$，故 $E_{\le e}^c$ 同时包含**所有 $y_0 \ne 0$ 格点（含 $+e_0$ 与 $-e_0$ 双向近邻！）**及 $y_0 = 0$ 的 3D 字典序未来，$P_{\mathrm{pure},R=3}$ 将条件精度上界从 `7.405` 压至 **`7.227`**，使纯空间尾项 `t_sp_pure` 直接腰斩（`4.6e-2 → 2.4e-2`）。

### 3.2 审计与 50 位认证记录（`p2_r513_uvm30_wilson14_p1_50digit_cert.py`）

- **`AUDIT A`**（120k $\mathrm{SU}(2)$ MC）：`max_ratio m=2: 0.3382 ≤ 1, m=3: 0.3476 ≤ 1`（PASS）。
- **`AUDIT B`**（$T_8^4$ 精确 Schur 补矩阵）：`max(diag - lex_pure_R3) = -0.70743 ≤ 0`, `max(diag - lex_4d_R4) = -0.92966 ≤ 0`（PASS）。
- **`AUDIT C`**（$T_{36}^4$ vs $\mathbb{Z}^4$, $b=18$）：`G_0(L=36) = 0.15449826`, `G_0(∞) = 0.15446557`, `rel_diff = 2.12e-4 ≪ 0.04`（PASS）。
- **50 位 `mpmath.iv` Part I 认证（`258 MB, 91.09s, EXIT=0, TOOL-FAIL=0`，零 Griffiths，零 BCH，精确 `8/π`）**：
  - **Vol I Heat-Kernel `β_eff ≥ 6`**（`13.33×` 压缩，`b=14`）：**`KP_P1 = 0.5233 < 1`**（较 `UVM-29` `0.7754` 再降 `32.5%`！）；
  - **Exact-`8/π` Log-Cosine `β_eff ≥ 7`**（`11.43×` 压缩，`b=14`）：**`KP_P1 = 0.4827 < 1`**；
  - **【新历史纪录】Bare 4D $\mathrm{SU}(2)$ Wilson `β ≥ 14`**（**`5.71×` 压缩，较 `UVM-28/29` 的 `15` 再降 1 单位！**）：`b = 18: KP_P1 = 0.8900 < 1`，**`b = 22: KP_P1 = 0.8408 < 1`**（`15.9%` 余量！）。
- 联合 `UVM-29`（`p2_r512_uvm29_3d_schur_toponogov_zdp_50digit_cert.py`）的 Full `2B-A` Thm 2-RP 全部三项（`HK ≥ 7`, `LC ≥ 8`, `Wilson ≥ 17`），全部 6 项 UV 门槛与 IR 地板同时锁定为 `[T]`。

---

## §4 下一轮（第 514 轮）靶标

1. **Track B (`UVM-31`)**：本轮探测已显示 **Bare Wilson Full `2B-A` Thm 2-RP `β = 16`** 在 `b = 8` 下 `KP_f = 0.9814 < 1, KP_c = 1.3415, perc = 1.2529`（已极接近 `< 1` 临界线！）。第 514 轮引入 **4D 耦合高斯覆盖拉回 $Z_{4D}$**（含时间方向自由度）与 $y=2$ 三切片外立方分解，直击 **Bare Wilson Full `2B-A` Thm 2-RP `β ≥ 16`**（`18.75×`）与 **Exact-`8/π` Log-Cosine `Z_3D`**！
2. **Track A (`OBS2-28`)**：将 `OBS2-27` 的精确 $\mathrm{Cov}_\nu(M_3, Q)/Z_3$ + 四元数乘性范数推广至 **3-连键纯相互作用 $W_{3r}$**（当前 `W_{3r} = 0.3114` 仍使用 `1.44×` 以上旧 RN/Loewner 界），向 `β_eff = 0.713+` 推进！
3. **Track C（交叉窗中核 `(0.896, 3.65]` 直接构造）**：结合 `2T ⊂ SU(2)` 与连续 `SU(2)` 3-cube 中心涡旋正谱隙增强机制（本轮已测 `β=0.8..2.0` 处中心涡旋将谱隙提升 `1.21×–1.98×`），设计无微扰多块粗粒化传输算子直接收缩方案。
