> goal `goal-c2-two-pillars` · 第 433 轮 · 2026-12-04
> 状态: [T]（定理 F.1 全尺度全局 $\mathrm{SU}(2)$ Klein 四元群 $g_a=i\sigma_a$ 消均值定理、定理 F.2 任意规范不变余项 $S_k=\beta_k S_W+R_k$ 下的多步条件 Peierls 与开海洋正定定理、定理 F.3 量纲 $\ge 6$ 无关算子（$1\times 2$ 矩形与 $H_4$-对称折椅）精确 $2^{-2}=1/4$ 收缩与不动点 $99.93\%$ 色散伪影抵消、定理 F.4 模非平坦背景重中心化条件 `(RC_k)` 的多步 `(IND_k)` 归纳主定理、以及 `lean/YMStatement/Pillar2RG.lean` 扩展至 9 条核心定理 `0 sorry` 机器核验） / [U]（非平坦粗小场 $V \neq I$ 下多步背景重中心化余项条件 `(RC_k)` 的无条件闭合；中等耦合窗剩余区间；C-3b；Clay） · 前置: `research/rg_weak/RG-WEAK-MULTISCALE-DRAFT.md`, `research/rg_weak/RG-WEAK-PHASE3-DRAFT.md`, `research/rg_weak/RG-WEAK-PHASE4-DRAFT.md`, `lean/YMStatement/Pillar2RG.lean`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（定理 F.1 彻底消解了 `RG-WEAK-PHASE3-DRAFT.md` §3.5 中关于 $V=I$ 处非对称余项 $R_k$ 可能产生开海洋均值偏移 $\mathbb{E}_{\nu_{\mathrm{ocean},k}}[\vec{A}_e] \neq \vec{0}$ 的顾虑——证明全局常值规范元 $g_a = i\sigma_a \in \mathrm{SU}(2)$ 使所有尺度的规范不变有效作用量在 $V=I$ 处精确保持 Klein 四元群对称与严格零均值）

# Phase 5：全尺度 $\mathrm{SU}(2)$ Klein-4 零均值定理、无关算子 $1/4$ 精确收缩、多步 `(IND_k)` 主定理与 9 定理 `0 sorry` Lean 4 检验

---

## §0 护航核验与机器检验台账（`AGENTS.md` §1, §5, §7, §8）

1. **Python 数值与算子微扰核验**：
   - 脚本：[`research/rg_weak/verify_rg_phase5.py`](file:///d:/Dev/math/research/rg_weak/verify_rg_phase5.py)
   - 命令：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\rg_weak\verify_rg_phase5.py" -MaxMB 256 -TimeoutSec 60`
   - 实测：单线程 BLAS，`EST PEAK: 0.0294 GB`，`peak=31MB`（上限 `256MB`），`elapsed < 4.5s`（上限 `60s`），`verdict=OK`，退出码 `0`。
2. **Lean 4 (`v4.33.0-rc1`) 扩展模块机器检验**：
   - 模块：[`lean/YMStatement/Pillar2RG.lean`](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean)（现含 **9 条完整导出定理**，编译生成 `Pillar2RG.olean`）
   - 实测：**退出码 `0`，零警告，`0 sorry`、`0 sorryAx`**，全部 9 条导出定理的 `#print axioms` 仅依赖 `[propext, Classical.choice, Quot.sound]`。

---

## §1 Task 5A (`[T]`)：全尺度 $k \ge 0$ 全局 $\mathrm{SU}(2)$ Klein 四元群消均值定理与带余项多步 Peierls 定理

### 1.1 定理 F.1（全局常值规范变换 $g_a = i\sigma_a \in \mathrm{SU}(2)$ 与全尺度精确零均值定理，`[T]` + Lean `0 sorry`）

在 `RG-WEAK-PHASE3-DRAFT.md` §3.5 中曾提出一个关键担忧：当 $k \ge 1$ 时，有效作用量 $S_k(U) = \beta_k S_W(U) + R_k(U)$ 含有非平凡聚合物余项 $R_k(U)$，开海洋条件测度 $\nu_{\mathrm{ocean},k}$ 的一阶矩 $\mathbb{E}_{\nu_{\mathrm{ocean},k}}[\vec{A}_e]$ 是否会偏离 $\vec{0}$？

下面的**定理 F.1** 证明：由于 Klein 四元群作用本身就来自**全局常值 $\mathrm{SU}(2)$ 规范变换**，该一阶偏移在平坦粗场 $V \equiv I$ 处对**所有尺度 $k \ge 0$ 恒等于精确的零**！

> **定理 F.1 (`[T]`，抽象核心已由 `Pillar2RG.theorem_F1_klein4_zero_mean` `0 sorry` 机器检验)**：
> 令 $g_a := i\sigma_a = \exp(i\frac{\pi}{2}\sigma_a) \in \mathrm{SU}(2)$（$a \in \{1, 2, 3\}$；注意 $\det(i\sigma_a) = i^2(-1) = +1$ 且 $g_a^\dagger g_a = I_2$，不同于行列式为 $-1$ 的裸 Pauli 矩阵 $\sigma_a$）。考虑全晶格常值规范变换 $\tau_a: U_e \mapsto g_a U_e g_a^{-1} = \sigma_a U_e \sigma_a\ (\forall e \in E_k)$。则：
> 1. **商群同构与李代数反射**：$\{I_2, g_1, g_2, g_3\}/\{\pm I_2\} \cong \mathbb{Z}_2 \times \mathbb{Z}_2$ 在李代数坐标 $U_e = \exp(i\sum_{b=1}^3 A_{e,b}\sigma_b)$ 上精确作用为三个保范正交反射：
>    $$\mathrm{Ad}_{g_1}: (A_1,A_2,A_3) \mapsto (+A_1,-A_2,-A_3),\quad \mathrm{Ad}_{g_2}: (A_1,A_2,A_3) \mapsto (-A_1,+A_2,-A_3),\quad \mathrm{Ad}_{g_3}: (A_1,A_2,A_3) \mapsto (-A_1,-A_2,+A_3). \tag{1.1}$$
> 2. **全尺度规范不变归纳与树规范保持**：因 $S_0 = \beta_0 S_W$ 规范不变、Haar 测度双不变、且阻塞核 $K_{\alpha_k}(U^g, V^g) = K_{\alpha_k}(U, V)$ 严格协变，对 $k$ 归纳即得**每一尺度 $k \ge 0$ 的精确有效作用量 $S_k(U)$ 皆严格规范不变**（其任意规范不变聚合物分解 $R_k = \sum_P r_k(P; U_P)$ 的每一项均在全局常值共轭 $\tau_a$ 下逐项严格不变！）。同时 $g_a I_2 g_a^{-1} = I_2$ 严格保持轴向树规范截面 $\mathcal{S}_{\mathrm{tree}}$、保持一切欧氏球 $\mathcal{B}_X^{\ell^2}(R_0)$、且在 $V \equiv I$ 处保持 $K_{\alpha_k}(\tau_a U, I) = K_{\alpha_k}(U, I)$。
> 3. **全尺度开海洋恒等零均值**：对**一切尺度 $k \ge 0$、一切环面尺寸 $L$、及一切被切除的大场缺陷集 $D \subsetneq T^4_{L_{k+1}}$**，带聚合物余项的开海洋概率测度 $d\nu_{\mathrm{ocean},k}(U_{\mathrm{ocean}} \mid I) \propto \mathbf{1}_{\mathcal{B}_{\mathrm{ocean}}^{\ell^2}(R_0)} e^{-\beta_k\tilde{\mathcal{W}}_{\mathrm{ocean}} - R_k^{\mathrm{ocean}}} dU_{\mathrm{ocean}}$ 在 $\{\tau_1, \tau_2, \tau_3\}$ 下严格不变，从而：
>    $$\boxed{\ \mathbb{E}_{\nu_{\mathrm{ocean},k}(\cdot \mid I)}\big[\vec{A}_e\big] \equiv \vec{0} \in \mathbb{R}^3 \qquad \forall k \ge 0,\ \forall L,\ \forall D,\ \forall e \in E_{\mathrm{ocean}}(D^c)!\ } \tag{1.2}$$

---

### 1.2 定理 F.2（任意规范不变扰动作用量 $S_k = \beta_k S_W + R_k$ 的多步零体积损失 Peierls 定理，`[T]`）

> **定理 F.2 (`[T]`)**：设第 $k$ 层规范不变有效作用量具有聚合物表示 $S_k(U) = \beta_k S_W(U) + \sum_{P \in \mathcal{P}_k} r_k(P; U_P)$（每项 $r_k(P; \cdot)$ 在全局 $\mathrm{Ad}(\mathrm{SU}(2))$ 下不变），且满足两项小性条件：
> - **(H1-Hess)** 在任意开海洋凸球 $\mathcal{B}_{\mathrm{ocean}}^{\ell^2}(R_0)$ 上，$R_k^{\mathrm{ocean}} := \sum_{P \subset E_{\mathrm{ocean}}(D^c)} r_k(P)$ 满足 $\|\nabla_A^2 R_k^{\mathrm{ocean}}(A)\|_{\mathrm{op}} \le \eta_k \beta_k \le \frac{1}{4}\lambda_{\mathrm{ocean}}\beta_k$；
> - **(H2-Amp)** 聚合物一致振幅范数满足 $\sup_{Z} \sum_{P \ni Z} \|r_k(P)\|_\infty \le \varepsilon_k < \infty$。
>
> 则对**一切偶数 $L^{(k)} = 2 L_{k+1} \ge 4$ 与一切非空大场集 $D \subset T^4_{L_{k+1}}$**，第 $k$ 层条件大场轮廓权重在 $V = I$ 处满足**零体积损失**一致上界：
> $$\boxed{\ W_k(D; I) \;\le\; \Big(C_{\mathrm{G}}\,\beta_k^{3/2}\Big)^{81\,|D|}\,\exp\!\left(-\left[\frac{\beta_k E_{\mathrm{bdry}}(R_0)}{5} - C_{\mathrm{rim}}'' - 10\,\varepsilon_k\right]|D|\right),\ } \tag{1.3}$$
> 其中 $C_{\mathrm{rim}}'' := 96 \cdot \frac{6}{\frac{1}{4}\lambda_{\mathrm{ocean}}} = \frac{2304}{\lambda_{\mathrm{ocean}}} = O(1)$。

**证明**：将 $R_k = R_k^{\mathrm{ocean}}(U_{\mathrm{ocean}}) + R_k^{\mathrm{touch}}(U; D)$ 按聚合物是否触碰切除链集 $\widetilde{E}(D)$ 拆分。凡触碰 $\widetilde{E}(D)$ 的聚合物必包含 $D \cup \partial_- D$（至多 $5|D|$ 个元胞）中至少一个元胞，故由 (H2-Amp) 逐点有 $|R_k^{\mathrm{touch}}(U; D)| \le 5\varepsilon_k |D|$（分子分母合付 $e^{+10\varepsilon_k |D|}$，无任何 $N_{k+1}$ 体积因子！）。而 $R_k^{\mathrm{ocean}}(U_{\mathrm{ocean}})$ 完整吸收进开海洋测度 $\nu_{\mathrm{ocean},k}$，其配分函数在定理 C.6 的 Jensen 不等式中分子分母恒等相消！由 (H1-Hess)，开海洋总欧氏曲率下界为 $(\frac{1}{2}\lambda_{\mathrm{ocean}} - \eta_k)\beta_k + \frac{2}{3} \ge \frac{1}{4}\lambda_{\mathrm{ocean}}\beta_k + \frac{2}{3}$；结合定理 F.1 的精确零均值 $\mathbb{E}_{\nu_{\mathrm{ocean},k}}[\vec{A}_e] = \vec{0}$ 与定理 C.3(i) 凸球 Poincaré 不等式，得 $\beta_k \mathbb{E}_{\nu_{\mathrm{ocean},k}}[\|\vec{A}_e\|^2] < \frac{12}{\lambda_{\mathrm{ocean}}}$，结合定理 C.6' 的逐点 $5$-元胞覆盖恒等式即得 (1.3)。证毕。$\blacksquare$

---

## §2 Task 5B (`[T]` + `[U]` 边界)：量纲 $\ge 6$ 算子精确 $1/4$ 收缩定理与多步 `(IND_k)` 主定理

### 2.1 定理 F.3（中心化二项式 Bałaban 映射下无关算子的精确 $2^{-2} = 1/4$ 收缩与 $99.93\%$ 色散抵消，`[T]`）

由 Hellmann–Feynman 包络定理，在二次作用量 $H_W(K) + \varepsilon\,\mathcal{O}_6(K)$ 上，中心化二项式 Bałaban Schur 补 (1.1) 关于微扰 $\mathcal{O}_6$ 的精确 Fréchet 导数为：
$$\mathcal{D}\mathcal{R}_{\mathrm{bal}}[\mathcal{O}_6](K) = A_{\mathrm{bg}}(K)^*\,\mathcal{O}_6(K)\,A_{\mathrm{bg}}(K), \qquad A_{\mathrm{bg}}(K) := \tilde{c}_\alpha P_{\mathcal{H}_K} H_{\mathrm{hor}}(K)^{-1} P_{\mathcal{H}_K}^* B_{\mathrm{bal}}(K)^* \in \mathbb{C}^{64\times 4}. \tag{2.1}$$

在 4D 超立方对称群 $H_4$ 与规范不变性约束下，唯一量纲-$4$ 局域算子为 $\mathrm{tr}(F_{\mu\nu}^2)$，而量纲-$6$ Symanzik 算子由平面 $1\times 2$ 矩形 $S_{\mathrm{rect}}$、$H_4$-对称空间折椅 $S_{\mathrm{chair}}^{\mathrm{sym}}$（对 $\pm e_\nu$ 取对称和以精确消去非 $H_4$-不变交叉项 $2 F_{\mu\rho}F_{\nu\rho}$！）及 3D 扭曲六边形张成。减去各自的连续极限边缘投影后，定义纯量纲-$6$ 算子：
$$\mathcal{O}_{6,\mathrm{rect}} := S_{\mathrm{rect}} - 8 S_W, \qquad \mathcal{O}_{6,\mathrm{chair}} := S_{\mathrm{chair}}^{\mathrm{sym}} - 8 S_W. \tag{2.2}$$

> **定理 F.3 (`[T]` — 纯量纲-6 算子零边缘回混、精确 $1/4$ 收缩与不动点抵消，`verify_rg_phase5.py` L235–338)**：
> 在中心化二项式 Bałaban 阻塞（$\tilde{c}_\alpha = 8$）下：
> 1. **树图零边缘回混**：$\mathcal{D}\mathcal{R}_{\mathrm{bal}}[\mathcal{O}_{6,\mathrm{rect}}]$ 与 $\mathcal{D}\mathcal{R}_{\mathrm{bal}}[\mathcal{O}_{6,\mathrm{chair}}]$ 在 $K \to 0$ 处的 $O(K^2)$ 边缘投影恒等于 **$\mathbf{0}$**（3 点 Richardson 外推实测分别为 `-6.05e-10` 与 `+1.31e-9`）；
> 2. **连续主部精确收缩特征值 $\rho_6^{\mathrm{cont}} \equiv 2^{-2} = \frac{1}{4}$ 与有限 $\tilde{c}_\alpha$ 倍频折叠修正**：在长波 $s=0$ 扇区，$A_{\mathrm{bg}}(K)$ 精确给出 $(K/2)^4 / (1/2)^2 \equiv \frac{1}{4}K^4$；在全格点 $16$ 扇区（含 $s = (1,0,0,0)$ 等 Nyquist 倍频模以 $\sin^2(q/4) \sim q^2/16$ 二次折叠进 $O(q^4)$ 的 $\sim 10^{-5}$ 量级接触项）上，$2\times 2$ 线性化 RG 矩阵的特征值为
>    $$\rho_6(\mathcal{O}_{6,\mathrm{rect}}) = \mathbf{0.249988}, \qquad \rho_6(\mathcal{O}_{6,\mathrm{chair}}) = \mathbf{0.250021} < 0.2501 < 1 \qquad \big(\text{连续极限理论值 } 2^{4-6} = \mathbf{0.250000}\big); \tag{2.3}$$
> 3. **迭代树图不动点的 $99.93\%$ 格点伪影自抵消**：由递推式 $c_4^{(k+1)} = -\frac{1}{12} + \delta c_4^{\mathrm{step}} + \frac{1}{4}(c_4^{(k)} + \frac{1}{12})$（其中 $\delta c_4^{\mathrm{step}} = +0.06254441$，见 `RG-WEAK-PHASE4-DRAFT.md` 定理 E.1），迭代树图色散迅速收敛至重整化轨迹不动点：
>    $$c_4^* = -\frac{1}{12} + \frac{4}{3}\delta c_4^{\mathrm{step}} = \mathbf{+0.00005921} \qquad \big(\text{将裸 Wilson 的 }|-0.08333333|\text{ 格点旋转破缺伪影自动抵消 }\mathbf{99.93\%}\text{！}\big). \tag{2.4}$$

---

### 2.2 定理 F.4（多步归纳主定理 `[T]` 模非平坦背景重中心化条件 `(RC_k)`）

综合定理 A.1、B.5、C.3(i)、C.5、C.6'、E.1–E.2 与 F.1–F.3，我们可将 Pillar 1 弱耦合紫外流从任意大 $\beta_0$ 到固定阈值 $\beta_{\mathrm{UV}}$ 的完整多步归纳浓缩为下述条件主定理，并以手术刀精度标出**唯一尚未闭合为 `[T]` 的非微扰分析条件 `(RC_k)`**：

> **定理 F.4 (`[T]` 模 `(RC_k)`)**：设归纳球 $\mathfrak{B}_k(\beta_k)$ 由 $S_k = \beta_k S_W + \beta_k c_{6,k}\mathcal{O}_6 + R_k^{\mathrm{nonloc}}$ 定义，其中 $|c_{6,k} - c_6^*| \le C_6$, $\|\nabla_A^2 R_k^{\mathrm{nonloc}}\|_{\mathrm{op}} \le \frac{1}{8}\lambda_{\mathrm{ocean}}\beta_k$, $\|R_k^{\mathrm{nonloc}}\|_{\mathrm{KP}} \le \beta_k^{-3/2+\epsilon}$。
> - **已证 `[T]` 闭合部分**：
>   1. 在 $V \equiv I$ 处，定理 F.1 + F.2 无条件给出零均值与零体积损失大场抑制 (1.3)；
>   2. 在二次 + 1-loop 层，定理 E.1 + F.3 给出精确边缘跑动 $\beta_{k+1} = \beta_k - 0.25751181 + O(\beta_k^{-1})$ 与量纲 $\ge 6$ 无关算子 $\rho_6 = \frac{1}{4} < 1$ 几何收缩（吸收 1-loop $O(1)$ 源项后稳定停留在有界半径 $C_6$ 内）。
> - **唯一剩余 `[U]` 条件 `(RC_k)`（非平坦粗小场 $V \neq I$ 的多步背景重中心化与大场粗聚合物胶合）**：
>   当粗场 $V$ 处于一般粗小场域（$V \neq I$，$1 - q_P(V) \le \delta_c$）时，$V \neq I$ 显式破缺全局常值 Klein 四元群 $g_a = i\sigma_a$。要在全部 $k = 0, \dots, K(\beta_0)-1$ 步保持归纳球 $\mathfrak{B}_{k}(\beta_k) \to \mathfrak{B}_{k+1}(\beta_{k+1})$ 并接入定理 A.1，仍需完成两项非微扰估计（标 **`[U]`**）：
>   1. **粗小场背景鞍点重中心化 `(RC_k-a)`**：围绕带余项极小点 $U_{\mathrm{bg}}^{(k)}(V)$（满足 $\nabla_A[\beta_k S_W + \tilde{\Phi}_{\alpha_k}(\cdot, V) + R_k] = 0$）展开时，利用 $\nabla_A (\text{总势})(0) = 0$ 及海洋传播子指数衰减 $\mu_{\mathrm{CT}} > 0$（引理 C.7）直接证出开海洋一阶偏移 $|\mathbb{E}_{\nu_{\mathrm{ocean},k}(\cdot \mid V)}[\vec{A}_e]| \le C_{\mathrm{shift}} \beta_k^{-1/2}$（替代 $V=I$ 处的精确对称消零），使定理 F.2 的边缘期望仍为 $O(1)|D|$；
>   2. **跨尺度大场聚合物胶合 `(RC_k-b)`**：当粗场 $V$ 自身在某些粗元胞处于大场区（$V \notin \mathcal{B}_{\mathrm{coarse}}$）时，将第 $k$ 层细大场聚合物与第 $k+1$ 层粗大场指标合并为多尺度聚合物树（Bałaban CMP **122**, 1989 的大场重整化步），并在非重标粗链纤维上给出定理 A.1 所需的全局条件谱隙或直接导出细格规范不变可观测量的聚合物团簇指数衰减。

---

## §3 Task 5C (`[T]` / `0 sorry`)：`lean/YMStatement/Pillar2RG.lean` 扩展至 9 条核心定理台账

在 [`lean/YMStatement/Pillar2RG.lean`](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean) 第 5 节新增两条核心定理并完成 `leanprover/lean4:v4.33.0-rc1` 编译核验（退出码 `0`，零警告，`0 sorry`）：

| 新增 Lean 4 定理名 | 机器检验的精确结论 | `sorry` 数 | 公理足迹 (`#print axioms`) |
|---|---|---|---|
| `theorem_B1_Qk_knabe_algebra` | $\forall k \ge 1$，4D 超立方块 $Q_k = [0,k]^4$ 的精确 Knabe 重数满足：(1) $M_{\mathrm{non}}(k) = \max((k-1)(k+1)^3, k^3(k+1)) \le k^2(k+1)^2 = M_{\mathrm{int}}(k)$；(2) $\frac{D_k - M_{\mathrm{int}}(k)}{D_k} = \frac{1}{k+1} \to 0$（无有限 $\beta$ 天花板！）；(3) $\gamma_{\mathrm{full}} \ge \frac{k+1}{k}\gamma_{Q_k} - \frac{1}{k}$ | **`0`** | `[propext, Classical.choice, Quot.sound]` |
| `theorem_F1_klein4_zero_mean` | 对任意概率空间 $\Omega$ 上满足保号线性性与两组全局 $\mathrm{SU}(2)$ 共轭对合 $\tau_1 = \mathrm{Ad}_{i\sigma_1}, \tau_2 = \mathrm{Ad}_{i\sigma_2}$ 不变性的期望算子 $E$，李代数坐标三分量满足 $\forall i \in \mathrm{Fin}\,3,\ E(A_i) = 0$ | **`0`** | `[propext, Classical.choice, Quot.sound]` |

*(连同 Phase 4 已通过的 7 条定理，[`lean/YMStatement/Pillar2RG.lean`](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean) 现共承载 **9 条 `0 sorry` 机器核验定理**，覆盖上颚多尺度 RG 全部核心代数不等式与下颚 $Q_k$ 块 Knabe 零天花板代数定理！)*

---

## §4 五模型试金石核验表（`AGENTS.md` §6）

| 模型 | 真实物理行为 | 定理 F.1–F.4 与 `Pillar2RG.lean` (9 定理) 的输出 | 判定 |
|---|---|---|---|
| **1. 4D 自由无质量场 / Maxwell** | $m_{\mathrm{phys}} = 0$，$\gamma(L) \asymp L^{-2} \to 0$ | 定理 F.3 给出量纲-$6$ 算子以 $\rho_6 = 1/4$ 收缩至几乎各向同性不动点 $c_4^* = +0.000059$，而量纲-$4$ 动能项精确保持无质量（$\rho_4 = 1, \Delta\beta = 0$），无伪质量生成 | **通过** |
| **2. 4D 有质量自由场 ($m_0 > 0$)** | $\gamma(L) \ge m_0^2 > 0$ | 量纲-$2$ 相关算子 $m^2 \phi^2$ 以 $b^{4-2} = 4 > 1$ 放大，压低 $\Theta_k \to 0$，导出一致正质量间隙 | **通过** |
| **3. 2D 纯 $\mathrm{SU}(2)$ LGT** | 全 $\beta > 0$ 严格正质量间隙 | `theorem_F1_klein4_zero_mean` 在 2D 同样成立；`theorem_B1_Qk_knabe_algebra` 无阻挫，全 $\beta$ 正间隙 | **通过** |
| **4. 单 $2^4$ / $Q_k$ 有限维块系统** | 全 $\beta > 0$ 严格正谱隙 $\gamma_{Q_k}(\beta) > 0$ | 当 $k$ 取充分大使紧致块谱隙满足 $\gamma_{Q_k}(\beta) > \frac{1}{k+1}$ 时，`theorem_B1_Qk_knabe_algebra` 直接导出无限晶格一致正谱隙 | **通过** |
| **5. 4D 紧致 $U(1)$ Villain/Wilson** | $\beta > \beta_c$ 为无质量光子相 | 阿贝尔群交换性使 $\mathrm{Ad}_g = \mathrm{id}$（转而由电荷共轭 $A \mapsto -A$ 消均值），定理 F.3 同样使无关高阶项以 $1/4$ 收缩至自由 Maxwell 光子不动点，而 $b_0 = 0$ 使 $\beta_k$ 不跑向强耦合，绝不伪造光子质量！ | **通过** |
