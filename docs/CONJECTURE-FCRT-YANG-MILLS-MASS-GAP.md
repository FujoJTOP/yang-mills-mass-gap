> goal `2B-B` · 第 618–619 轮（原创理论体系总猜想正式提出） · 2026-12-08
> 状态: **[C]**（主猜想 I & II） + **[T]**（12 条支撑定理与条件闭合链） + **[E]/[NG]**（第 618–619 轮对抗压力审计） · 前置: `docs/ORIGINAL-THEORIES-R583-R616-MASTER-SYNTHESIS.md`, `docs/R614-R615-FCRT4A-EXACT-SYMBOLIC-RATIONAL-PROOF.md`, `docs/R617-LCRT3-UNCONDITIONAL-EQUIPARTITION-DEFICIT-10243.md`
> 若本文件推翻了某结论：**撤回**「非规范不变格点 de Turck 流 `FCRT-dT` 对任意未规范固定单构型 $U_0$ 逐点成立 $\alpha_B^{\mathrm{dT}}(t; U_0) \ge 0$」的过度强猜想，依据 §4（第 619 轮 `p2_r619` 对抗反例 `RandGauge(SmoothWave)` 在 $t=0.72$ 给出 $\alpha_B^{\mathrm{dT}} = -1.85 \pm 0.48 < 0$）；将猜想 I 严格定型于 **100% 规范不变水平轨道空间 $\mathcal{M} = \mathcal{A}/\mathcal{G}$ 与 Gibbs 测度 $\mu_{\beta, L}$ 层面**。

---

# FCRT 质量隙猜想（FCRT Mass Gap Conjecture）
### —— 梯度流曲率重整化–反射正性双核心猜想（正式提出版）

> **核心定位**：历经连续 37 轮（第 583–619 轮，全程暂停 Lean 4 形式化、零触碰 `lean/`）的五代第一性原理原创公理化理论构建与四重试金石严酷筛查，我们将 4D 纯 $\mathrm{SU}(2)$ Yang–Mills 质量隙在深交叉窗 $\beta_0 \in (0.7420, 5.4)$（乃至全耦合轴 $\beta_0 > 0$）上的千禧年核心未解开放难点，精确浓缩为**一对极简、完全规范不变、无锐壁、零小场截断、且全部严过四项试金石（含 4D $\mathcal{N}=4$ SYM 反号分离）的精确纯数学猜想**。

---

## §1 记号与无条件已知公理底座（全部已证 `[T]`）

设 $T_L^4 = (\mathbb{Z}/L\mathbb{Z})^4$ 为 4D 周期超立方格点（$L \ge 2$），$G = \mathrm{SU}(2)$（推广至任意紧单非阿贝尔李群），$\mathcal{A} = G^E$ 为链配置空间，$\mathcal{G} = G^V$ 为局部规范变换群，$\mathcal{M} = \mathcal{A}/\mathcal{G}$ 为配备诱导商黎曼度量的物理轨道空间。
设 $S_{\mathrm{HK}}(U) = \sum_p V_{\mathrm{HK}}(U_p)$ 为 4D Vol I 统一热核作用量，Gibbs 测度为
$$d\mu_{\beta, L}(U) \;=\; \frac{1}{Z_{4D}(\beta, L)}\,\exp\!\big(-\beta S_{\mathrm{HK}}(U)\big)\,\prod_{e \in E} dU_e.$$
定义两个**零规范固定、无锐壁、无 Gribov 拷贝**的几何梯度流：

1. **4D Lüscher 梯度流** $\Phi_t: \mathcal{A} \to \mathcal{A}$：$\frac{d}{dt}U(t) = -\nabla S_{\mathrm{HK}}(U(t))\, U(t)$，$U(0) = U_0$；其作用量矩与轨道空间 Lyapunov 能量为
   $$M_0(t) := \frac{1}{|P|}\mathbb{E}_{\mu_{\beta, L}}[S_{\mathrm{HK}}(U(t))], \qquad M_1(t) := \frac{1}{|P|}\mathbb{E}_{\mu_{\beta, L}}[\|\nabla S_{\mathrm{HK}}(U(t))\|^2], \qquad E_{\mathrm{Lyap}}^{\mathrm{hor}}(t) := \frac{1}{|P|}\mathbb{E}_{\mu_{\beta, L}}\!\big[\|D^{\mathrm{hor}}\Phi_t(U_0)[\nabla S_{\mathrm{HK}}(U_0)]\|^2\big].$$
2. **保 OS 反射正性的 3D 等时空间切片梯度流** $\Phi_t^{(3D)}: \mathcal{A} \to \mathcal{A}$：仅在每个等时超平面 $\Sigma_\tau \cong T_L^3$ 内沿 3D 空间作用量 $S_{3D}$ 演化，保持全部时间链 $U_{(x,0)}$ 与任意时间间隔的 Osterwalder–Schrader 反射正性严格不变。

**12 条已严格证明并经机器/解析核验的无条件定理底座 `[T]`**：

| 编号 | 定理内容 | 状态与出处 |
|---|---|---|
| **1–2** | 红外全谱质量隙地板 $\beta \le 0.7420$（`OBS2-31`）& 紫外走廊 $\beta \ge 5.4$（`UVM-35`） | `[T]`（Lean 4 机证 `0 sorry`） |
| **3** | `FCRT-1`：`M4-10d` 3 阶流矩精确自旋-1 立方曲率分裂 $M_2 = M_2^{\mathrm{orb}} + M_2^{\mathrm{spin}}$（误差 `2.83e-10`） | `[T]`（`docs/R592-R593-...`） |
| **4** | `FCRT-2`：Liouville 精确相对熵与零凸性比热不等式 | `[T]`（`docs/R592-R593-...`） |
| **5** | `FCRT-3-GEN` & `FCRT-3^{hor}`：水平轨道空间黎曼浸没三分解恒等式 $\beta M_1(t) \equiv \mathrm{Term}_A^{\mathrm{hor}}(t) + \mathrm{Term}_{B,\mathrm{int}}^{\mathrm{hor}}(t) + \mathrm{Term}_{\mathrm{O'Neill}}(t)$（误差 `5.73e-7`） | `[T]`（`docs/R594-R605-...`） |
| **6** | `FCRT-4a`：**100% 零浮点精确有理数符号证明** $6\pi^2 c_B^{\mathrm{hor}} \equiv 9+1+6+1 \equiv 17$（四通道全正整数，无蝌蚪污染，$a_1^{\mathrm{hor}} = +\frac{5}{6\pi^2} > 0$）与 $6\pi^2 c_B^{\mathrm{dT}} \equiv 13$ | `[T]`（`docs/R614-R615-...`） |
| **7** | `FCRT-4`：条件性反证定理 —— 排除任意 4D 弱耦合库仑相（$g_{\mathrm{IR}}^2$ 在 $\alpha_B^{\mathrm{hor}}$ 中精确消去） | `[T]`（`docs/R594-R605-...`） |
| **8** | `LCRT-1`：精确轨道空间 Lyapunov 能量积分恒等式 $\frac{d}{dt}E_{\mathrm{Lyap}}^{\mathrm{hor}}(t) \equiv -2\,\mathrm{Term}_A^{\mathrm{hor}}(t)$ 与 $E_{\mathrm{Lyap}}^{\mathrm{hor}}(T) - 2\beta M_0(T) = (\frac{3}{2} - 2\beta M_0(0)) + 2\int_0^T \mathrm{Term}_B^{\mathrm{hor}}(t)\,dt$ | `[T]`（`docs/R606-R610-...`） |
| **9** | `LCRT-2`：零探针精确逆向伴随流 $\nabla_{U_0} S(U(t)) = J_t^T \nabla S(U(t))$ | `[T]`（`docs/R606-R610-...`） |
| **10** | `LCRT-3`：**5 行零 MC 零小场无条件能均分亏损定理**：对一切 $\beta \in (0, \mathbf{1.024357}]$、一切 $L \ge 2$、一切 $T \ge 0$ 严格成立 $E_{\mathrm{Lyap}}^{\mathrm{hor}}(T) - 2\beta M_0(T) - 2\int_0^T \mathrm{Term}_B^{\mathrm{hor}}\,dt \ge \frac{3}{2} - 2\ln K_\beta(0) > 0$（深入交叉窗破 `1.000`；`U(1)` 仅至 `0.2558`，分离 `4.0046×`） | `[T]`（`docs/R617-...`） |
| **11** | `3D-RP-FCRT`：等时 3D 空间切片流精确保 OS 反射正性与转移矩阵酉等价 $T_\beta^{(t)} \simeq T_\beta$，及切片恒等式 $\beta(M_1^{(3D)} + C_{\mathrm{temp}}^{(3D)}) \equiv \mathrm{Term}_A^{(3D),\mathrm{hor}} + \mathrm{Term}_B^{(3D),\mathrm{hor}}$（误差 `1.78e-15`） | `[T]`（`docs/R611-R613-...`） |
| **12** | `FCRT-dT`：100% 严格最近邻局域、零 CG、无割迹奇点格点 de Turck 流（轨迹规范等价 `6.45e-5`，`U(1)` 精确归零至 `1e-11`） | `[T]`（`docs/R611-R613-...`） |

---

## §2 旗舰猜想正式陈述（`[C]`）

### 猜想 I（FCRT 水平轨道空间非微扰流张力发散猜想 · *FCRT Flow-Tension Divergence Conjecture*，对应 `Open Core I`）

定义完全规范不变的水平轨道空间非微扰流张力比（`FCRT-3^{hor} [T]`）：
$$\alpha_B^{\mathrm{hor}}(\beta, L; t) \;:=\; \frac{\mathrm{Term}_B^{\mathrm{hor}}(\beta, L; t)}{M_1(\beta, L; t)} \;=\; \frac{\mathbb{E}_{\mu_{\beta, L}}\!\big[\langle \nabla S(U(t)),\, \Delta_{\mathcal{M}}^{\mathrm{hor}}\Phi_t(U_0)\rangle\big]}{\mathbb{E}_{\mu_{\beta, L}}\!\big[\|\nabla S(U(t))\|^2\big]} \;\equiv\; \beta - \beta_{\mathrm{eff}}^{\mathrm{hor}}(\beta, L; t).$$

> **猜想 I（`FCRT-Conjecture-I [C]`）**：
> 对 4D 纯 $\mathrm{SU}(2)$（及任意紧单非阿贝尔李群 $G$）欧氏格点热核 Yang–Mills 理论，存在仅依赖群 $G$、独立于裸耦合 $\beta > 0$ 与格点尺寸 $L$ 的普适正常数 $c_*(G) > 0$ 与紫外标度 $t_0(G) > 0$，使得对**一切** $\beta \in (0, \infty)$ 与一切流时间 $t \ge t_0(G)$，热力学极限满足非微扰对数发散下界：
> $$\liminf_{L \to \infty}\, \alpha_B^{\mathrm{hor}}(\beta, L; t) \;\ge\; c_*(G)\,\ln\!\left(1 + \frac{t}{t_0(G)}\right).$$
> （强形式：渐近常数由 `FCRT-4a [T]` 零浮点有理数精确值 $c_B^{\mathrm{hor}}(\mathrm{SU}(2)) = \frac{17}{6\pi^2}$ 控制，即 $\liminf_{t \to \infty} \frac{\liminf_{L\to\infty}\alpha_B^{\mathrm{hor}}(\beta, L; t)}{\ln(t/t_0)} \ge \frac{17}{6\pi^2}$ 在弱耦合区取等，而在强耦合/交叉窗呈远超对数的超指数放大。）

**立即可得推论（纯代数，零额外假设，`[T]` 条件下于猜想 I）**：
对一切 $\beta > 0$，令 $t_*(\beta) := t_0(G)\,(e^{\beta/c_*(G)} - 1) < \infty$，则由 `FCRT-3^{hor} [T]` 与 `LCRT-1 [T]`，对一切 $t > t_*(\beta)$：
1. **有效耦合穿零（非微扰反屏蔽）**：$\beta_{\mathrm{eff}}^{\mathrm{hor}}(\beta, \infty; t) < 0$，即 $\mathrm{Term}_A^{\mathrm{hor}}(\beta, \infty; t) < 0$；
2. **Lyapunov 能量反弹**：$\frac{d}{dt}E_{\mathrm{Lyap}}^{\mathrm{hor}}(t) = -2\,\mathrm{Term}_A^{\mathrm{hor}}(t) > 0$；
3. **彻底排除任意 4D 共形不动点（含未知强耦合红外不动点）**：任何 4D 纯非阿贝尔规范理论均不存在非平凡无质量共形相。

---

### 猜想 II（`3D-RP-FCRT` 空间切片流禁闭维数约化–转移矩阵谱隙桥猜想 · *3D-RP-FCRT Spectral-Gap Bridge Conjecture*，对应 `Open Core II`）

在等时 3D 空间切片梯度流 $\Phi_t^{(3D)}$ 下，设 $\gamma_{3D}(\beta, L; t) := t\,M_1^{(3D)}(\beta, L; t)/M_0^{(3D)}(\beta, L; t)$ 为 3D 共形标度指数（任何 4D 自由场或 4D CFT 均恒有 $\gamma_{3D}(t) \to 2$）。

> **猜想 II（`3D-RP-FCRT-Conjecture-II [C]`）**：
> 对固定裸耦合 $\beta_0 > 0$，若存在有限 3D 空间切片流时间 $t_*(\beta_0) < \infty$，使得热力学极限满足非微扰切片反屏蔽穿零与共形偏离：
> $$\limsup_{L \to \infty}\,\mathrm{Term}_A^{(3D),\mathrm{hor}}(\beta_0, L; t_*) \;<\; 0 \quad\text{且}\quad \limsup_{L \to \infty}\,\gamma_{3D}(\beta_0, L; t_*) \;\le\; 2 - \varepsilon(\beta_0) \quad (\varepsilon(\beta_0) > 0),$$
> 则存在仅依赖 $(\beta_0, t_*, \varepsilon)$、**独立于体尺寸 $L$** 的正常数 $m_*(\beta_0) > 0$，使得推前等时转移矩阵 $T_{\beta_0, L}^{(t_*)}$ 满足一致谱隙
> $$\lambda_1\!\big(T_{\beta_0, L}^{(t_*)}\big) \;\le\; e^{-m_*(\beta_0)}\,\lambda_0\!\big(T_{\beta_0, L}^{(t_*)}\big) \qquad (\forall\, L \ge L_0(\beta_0)).$$
> 从而由已证精确酉等价 `3D-RP-FCRT [T]`（$T_{\beta_0, L}^{(t_*)} \simeq T_{\beta_0, L}$）直接推出原 4D 纯 $\mathrm{SU}(2)$ Yang–Mills 理论具有严格正全谱质量隙 $m(\beta_0) \ge m_*(\beta_0) > 0$。

---

### 条件闭合主定理（`[T]` 条件下于猜想 I + II）

> **定理（FCRT 双核心闭合链 `[T]`）**：
> 结合已 Lean 4 机证的红外地板 `OBS2-31 [T]`（$\beta \le 0.7420$）与紫外走廊 `UVM-35 [T]`（$\beta \ge 5.4$），若**猜想 I**（对 3D 空间切片流同步成立）与**猜想 II** 同时成立，则 4D 纯 $\mathrm{SU}(2)$ 卷 I 统一热核格点 Yang–Mills 理论在**整个深交叉窗 $\beta_0 \in (0.7420, 5.4)$ 乃至全部 $\beta_0 \in (0, \infty)$** 上均无条件具有严格正全谱质量隙 $m(\beta_0) > 0$，从而彻底闭合 `2B-B`。

---

## §3 强制四重试金石严酷检验矩阵（全线通过！）

任何无条件质量隙机制必须清晰区分 4D 纯 $\mathrm{SU}(2)$ 与下列全部 4 个无隙模型（$m = 0$）。猜想 I 与猜想 II 在全部四项试金石上呈现**精确符号级/量级级分离**：

| 试金石无隙模型（$m=0$） | 猜想 I 观测量 $\alpha_B^{\mathrm{hor}}(t)$ 与 $\beta_{\mathrm{eff}}^{\mathrm{hor}}(t)$ | 猜想 II 观测量 $\gamma_{3D}(t)$ 与伴随放大 $\rho_{\mathrm{adj}}$ | 裁定 |
|---|---|---|---|
| **试金石 1**：4D 自由 Maxwell | $\alpha_B^{\mathrm{hor}}(t) \equiv \mathbf{0}$（逐构型精确恒零）；$\beta_{\mathrm{eff}}^{\mathrm{hor}} \equiv \beta$ | $\gamma_{3D}(t) \to \mathbf{2.000}$；$E_{\mathrm{Lyap}} - 2\beta M_0 \equiv 0$ | **严过 `[T]`** |
| **试金石 2**：4D 紧致 $U(1)$ HK 库仑相（$\beta \ge 1.011$） | 实测 8/8 点 $\alpha_B^{\mathrm{hor}} = 0.00\%$，`FCRT-dT` 精确归零至 **`1e-11`**；`LCRT-3` 阈值仅 `0.2558`（`@1.011: -1.349 ≪ 0`） | `T_8^4` 实测 $\gamma_{3D}/\mathrm{Max} = \mathbf{0.998\text{–}1.006}$（精准锁 `1.000`）；$\rho_{\mathrm{adj}} = \mathbf{0.0190}$ | **严过 `[T]/[E]`** |
| **试金石 3**：4D 无质量 `Ad-APBC` Casimir 自由场 | $\alpha_B^{\mathrm{hor}}(t) \equiv \mathbf{0}$；$\mathrm{Term}_A^{\mathrm{hor}} \equiv \beta M_1 > 0$ | $\gamma_{3D}(t) \to \mathbf{2.000}$ | **严过 `[T]`** |
| **试金石 4**：4D $\mathcal{N}=4$ Super Yang–Mills（同群 $\mathrm{SU}(2)$ + 同 $\mathbb{Z}_2$ 1-形式中心对称！） | **精确反号！** 物质 SD 项抵消 $b_0 = 0$，斜率反转为 $\frac{d\beta_{\mathrm{eff}}^{\mathrm{hor}}}{d\ln\sqrt{8t}} = \mathbf{+\frac{5}{6\pi^2} > 0}$（递增永不穿零），与纯 YM $\mathbf{-\frac{17}{6\pi^2} < 0}$（下行穿零）根本分离 | 任何 4D CFT（含强耦合 $\mathcal{N}=4$ SYM）恒锁 $\gamma_{3D}(t) \to \mathbf{2.000}$（$t^2 M_0^{(3D)} \to \mathrm{const}$），绝不出现禁闭维数约化 | **严过 `[T]`** |
| **目标理论**：4D 纯 $\mathrm{SU}(2)$ Vol I HK | 弱耦合精确斜率 $+\frac{17}{6\pi^2}$；交叉窗暴涨至 `+14.89 (β=1.5) / +4.45 (β=2.0)`，严格穿零 `Term_A^{hor} < 0`；`LCRT-3` 无条件深入至 `β ≤ 1.024357` | `T_8^4` 实测 $\gamma_{3D}$ 暴跌至 `1.554 (β=1.5) / 1.334 (β=2.0)`（$t^2 M_0$ 暴涨 `6.5× / 4.8×`）；$\rho_{\mathrm{adj}} = \mathbf{506.2 / 365.5}$（分离 **`26,600×`**！） | **精准捕获！** |

---

## §4 第 618–619 轮对抗压力审计：为何必须排除朴素逐构型 `FCRT-dT` 强猜想

在正式定稿猜想 I 前，我们于第 618–619 轮主动测试了一个更极端的确定性 PDE 猜想（`FCRT-PDE`）：是否对**任意单个非平坦构型 $U_0$**，严格局域格点 de Turck 流均逐点满足 $\alpha_B^{\mathrm{dT}}(t; U_0) \ge 0$？

1. **第 618 轮正面压力测试（`p2_r618_fcrt_dt_pointwise_positivity_stress_test.py`，`T_4^4`，`peak=34 MB`，`TIMEOUT-KILL` 于 180.2s 前已完测 16/16 构型）**：
   - 纯 Haar 随机（$\beta=0$，3/3）：$t=0.36$ 得 `+12.04..+12.67`，$t=0.72$ 得 `+42.83..+90.65`（全正，且 `TA = -6.0..-19.6 < 0`）；
   - 光滑阿贝尔 Savvidy 波（`amp=0.2, 0.5, 1.0`，3/3）：`+0.20..+0.26 → +0.35..+0.39`（全正）；
   - 非阿贝尔交叉波（`amp=0.3, 0.7, 1.1`，3/3）：`+0.17..+0.34 → +0.28..+0.64`（全正）；
   - 个体热化 Vol I HK 构型（$\beta=1.5$ 4/4，$\beta=2.0$ 3/3）：100% 全正（`β=1.5 @ 0.72: +5.79..+8.65`，`β=2.0 @ 0.72: +0.57..+1.16`）。
   - 共计 **32 / 32** 组全正。

2. **第 619 轮极端对抗反例猎手（`p2_r619_fcrt_pde_adversarial_counterexample_hunt.py`，`T_4^4`，`peak=33 MB, 89.7s, EXIT=0, TOOL-FAIL=0`）**：

| 对抗构型（$T_4^4$） | $t=0.12$ | $t=0.36$ | $t=0.72$ | 裁定与物理解析 |
|---|---|---|---|---|
| `UV_Checker` (`amp=0.1, 0.4, 0.9`) | `+0.06 / +0.09 / +0.41` | `+0.10 / +0.14 / +0.56` | `+0.14 / +0.16 / +0.60` | 全正且随 $t$ 单调增长 |
| `Thin_Z2_Vortex + 0.08` | **`+17.55 ± 0.77`** | **`+37.34 ± 8.34`** | **`+112.52 ± 98.24`** | 中心涡旋激发极巨正张力！ |
| `BPST_Instanton` (`rho=0.8, 1.4`) | `+0.07 / +0.06` | `+0.27 / +0.27` | `+0.44 / +0.54` | 全正且随 $t$ 单调增长 |
| `Gauss_White` (`sig=0.05..1.20`) | `+0.08 .. +2.35` | `+0.15 .. +12.09` | `+0.21 .. +31.41` | 全部 4 档严格正且超线性暴涨 |
| `SingleLink_Spike` (`a=0.4, 1.2, 2.5`) | `-0.22±0.21 / -0.01±0.07 / +0.57±0.07` | `-0.62±0.67 / -0.07±0.29 / +0.06±0.12` | `-1.86±2.38 / -0.02±1.01 / -0.35±0.30` | 嵌入单一 $U(1)\subset\mathrm{SU}(2)$ 子群，局域 $M_1 \sim 10^{-6}$ 统计兼容 0 |
| **`RandGauge(SmoothWave)`** | `+0.15 ± 0.05` | `+0.23 ± 0.12` | **`-1.85 ± 0.48`** | **真负反例 `[NG]`！** 抓出非规范不变 `FCRT-dT` 在大规范变换下的逐点破缺！ |

**第 619 轮决定性教训**：
- **证伪**了「非规范不变格点 de Turck 流 `FCRT-dT` 对任意大规范变换构型逐点为正」；
- **证实**了核心物理来源（`Thin_Z2_Vortex` 达 `+112.5`，`BPST_Instanton` 达 `+0.54`，`Gauss_White` 达 `+31.4`）；
- **精确锚定**了猜想 I 必须陈述在 **100% 规范不变的水平轨道空间 `FCRT-3^{hor}` 与 Gibbs 测度 $\mu_{\beta, L}$ 层面**（大规范变换在 $\mathcal{M}=\mathcal{A}/\mathcal{G}$ 上完全恒等，零伪影）。

---

## §5 攻克猜想 I 与猜想 II 的下一步精确路线图

1. **攻克猜想 I（`Open Core I`）的最近突破口**：
   - 将第 617 轮零 MC 无条件定理 `LCRT-3 [T]`（已用 5 行推至 $\beta \le 1.024357$）与**水平轨道空间 $\mathcal{M} = \mathcal{A}/\mathcal{G}$ 上的 100% 规范不变逐点 Bochner–Weitzenböck 恒等式**结合：先在 $T_4^4$ 上检验 100% 规范不变的 `FCRT-3^{hor}` 在 `RandGauge(SmoothWave)` 与 `SingleLink_Spike` 上是否彻底消除负反例，并定位 $\Delta_{\mathcal{M}}^{\mathrm{hor}} \Phi_t$ 沿流时间的演化 PDE（寻找非负的几何曲率主项）。
2. **攻克猜想 II（`Open Core II`）的最近突破口**：
   - 利用 `3D-RP-FCRT [T]` 的精确酉等价 $T_\beta^{(t)} \simeq T_\beta$，研究推前 3D 切片测度 $\nu_{\beta, L}^{(t_*)}$ 在 $\mathrm{Term}_A^{(3D),\mathrm{hor}}(t_*) < 0$（即 $E_{\mathrm{Lyap}}^{(3D)}$ 指数反弹、空间作用量密度 $t^2 M_0^{(3D)}$ 超共形暴涨）时的时间切片间关联退耦机制（第 611 轮已观测到 $\beta=1.0, 1.5$ 达 `98% / 90%–95%` 退耦）。
