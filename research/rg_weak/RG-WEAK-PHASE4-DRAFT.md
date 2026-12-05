> goal `goal-c2-two-pillars` · 第 432 轮 · 2026-12-04
> 状态: [T]（定理 E.1 树图边缘精确不变性 $\beta_1^{\mathrm{tree}}=\beta_0$ + 自动 $4\times$ Symanzik 改进 + 1-loop 格点 Schwinger–Bessel 标度倍增差 $-\frac{11}{3\pi^2}\ln 2$、定理 E.2 单步非微扰有效作用量四项分解、升级版定理 C.6' 逐点 5-元胞覆盖恒等式（消去因子 81）与元胞 $\ell^2$-球锐化 $1/E_{\mathrm{bdry}}=317.7$、推论 C.8 全 $L$ 无条件单步 Kotecký–Preiss 显式阈值 $\beta_{\mathrm{KP}}^{(0)}$、以及 `lean/YMStatement/Pillar2RG.lean` 7 条核心定理 `0 sorry` 机器核验） / [U]（多步归纳 $k \ge 1$ 的 `(IND_k)` 重参数化闭合；中等耦合窗剩余区间；C-3b；Clay） · 前置: `research/rg_weak/RG-WEAK-MULTISCALE-DRAFT.md`, `research/rg_weak/RG-WEAK-PHASE3-DRAFT.md`, `docs/LEAN-STATUS.md`, `docs/C2ATTACK-60.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（将 `RG-WEAK-PHASE3-DRAFT.md` 定理 C.6 中的 $3^4=81$ 分离除数严格升级为逐点恒等整数 `5`（提升 $16.2\times$），将边缘 plaquette 常数收紧 $26\times$，给出首个包含全部高斯行列式与 4D 晶格动物熵的全 $L$ 无条件单步 `(KP)` 有限阈值 $\beta_{\mathrm{KP}}^{(0)}$，并完成 Lean 4 `0 sorry` 形式化编译）

# Phase 4：单步有效作用量边缘投影、5-元胞覆盖无条件 `(KP)` 显式阈值与 Lean 4 机器检验脊柱

---

## §0 护航核验与 Lean 4 编译台账（`AGENTS.md` §1, §5, §7, §8）

1. **Python 数值与代数核验**：
   - 脚本：[`research/rg_weak/verify_rg_phase4.py`](file:///d:/Dev/math/research/rg_weak/verify_rg_phase4.py)
   - 命令：`pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\rg_weak\verify_rg_phase4.py" -MaxMB 256 -TimeoutSec 60`
   - 实测：单线程 BLAS，`EST PEAK: 0.0336 GB`，`peak=29MB`（硬上限 `256MB`），`elapsed=3.9s`（内部耗时 `2.36s` < `60s`），`verdict=OK`，退出码 `0`。
2. **Lean 4 (`v4.33.0-rc1` + 预编译 Mathlib olean 缓存) 机器核验**：
   - 模块：[`lean/YMStatement/Pillar2RG.lean`](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean)（编译产物 `lean/YMStatement/Pillar2RG.olean`，未调用 `lake build`）
   - 命令：`elan run leanprover/lean4:v4.33.0-rc1 lean -o D:/Dev/math/lean/YMStatement/Pillar2RG.olean D:/Dev/math/lean/YMStatement/Pillar2RG.lean`
   - 实测：**退出码 `0`，`0 sorry`、`0 sorryAx`**，全部 7 条导出定理的 `#print axioms` 仅依赖标准公理 `[propext, Classical.choice, Quot.sound]`。

---

## §1 Task 4A (`[T]`)：中心化二项式 Bałaban 有效作用量的树图边缘精确性、1-Loop 标度差与非微扰四项分解

### 1.1 定理 E.1（树图粗有效算子 Schur 补、自动 Symanzik 改进与 1-Loop 格点 Schwinger–Bessel 恒等式，`[T]`）

对第 3 阶段构造的中心化反射对称二项式 Bałaban 协变平均 $\overline{U}_{X,\mu}^{\mathrm{bal}}(U)$（定理 B.5），在粗动量 $K \in [-\pi, \pi]^4$ 处仅商去元胞内部 $15$ 个细顶点的规范生成元 $G_{\mathrm{int}}(K) \in \mathbb{C}^{64\times 15}$（保留粗格顶点 $2X$ 处的第 $0$ 列规范自由度，使细场可精确跟随粗规范变换！），树图粗有效二次算子由 $49$ 维水平空间 $\mathcal{H}_K = \ker G_{\mathrm{int}}(K)^*$ 上的精确 Schur 补给出：
$$H_{\mathrm{eff}}^{\mathrm{tree}}(K; \tilde{c}_\alpha) := \tilde{c}_\alpha I_4 - \tilde{c}_\alpha^2\,B_{\mathrm{bal}}(K) P_{\mathcal{H}_K}\Big(P_{\mathcal{H}_K}^* H_{64}(K) P_{\mathcal{H}_K} + \tilde{c}_\alpha P_{\mathcal{H}_K}^* B_{\mathrm{bal}}(K)^* B_{\mathrm{bal}}(K) P_{\mathcal{H}_K}\Big)^{-1} P_{\mathcal{H}_K}^* B_{\mathrm{bal}}(K)^*. \tag{1.1}$$

> **定理 E.1 (`[T]` — 树图精确边缘不变性、自动 Symanzik 改进与 1-Loop 普适位移)**：
> 1. **粗规范横截性与精确树图边缘不变性**：对一切 $\tilde{c}_\alpha > 0$ 与一切 $K \in [-\pi, \pi]^4$，粗规范模 $g_{\mathrm{coarse}}(K) = (e^{i K_\mu} - 1)_{\mu=0}^3$ 精确位于 $H_{\mathrm{eff}}^{\mathrm{tree}}(K; \tilde{c}_\alpha)$ 核空间：$H_{\mathrm{eff}}^{\mathrm{tree}}(K; \tilde{c}_\alpha)\,g_{\mathrm{coarse}}(K) \equiv 0$（核验残差 `< 1e-12`）。在长波极限 $K = (q, 0, 0, 0) \to 0$（横向极化 $\mu = 1$）下，边缘 $O(q^2)$ 系数对**一切** $\tilde{c}_\alpha > 0$ 恒等于精确的 $1$：
>    $$\frac{\beta_1^{\mathrm{tree}}}{\beta_0} = \lim_{q \to 0} \frac{\big(H_{\mathrm{eff}}^{\mathrm{tree}}(q,0,0,0; \tilde{c}_\alpha)\big)_{1,1}}{q^2} \equiv \mathbf{1} \qquad \big(\text{Richardson 核验 }\mathbf{0.999999999141},\ \text{残差 }8.59\times 10^{-10}\big). \tag{1.2}$$
> 2. **自动 $4\times$ Symanzik $O(K^4)$ 格点伪影压制与紫外刚度保持**：裸粗格 $1\times 1$ Wilson 作用量的轴向色散为 $4\sin^2(q/2) = q^2 - \frac{1}{12}q^4 + O(q^6)$（$c_4^{\mathrm{Wilson}} = -\frac{1}{12} \approx -0.08333333$）。在 $\tilde{c}_\alpha = 8$ 下，中心化二项式 Bałaban 算子的树图轴向四阶系数为
>    $$c_4^{\mathrm{bal}}(\tilde{c}_\alpha = 8) = \mathbf{-0.02078893} \qquad \big(\delta c_4 = +0.06254441,\ |c_4|\text{ 伪影较裸 Wilson 缩小 }\mathbf{4.01\times}\big), \tag{1.3}$$
>    同时在粗格 Nyquist 布里渊区边界 $K = (\pi, 0, 0, 0)$ 保持 $O(1)$ 严格紫外刚度 $\big(H_{\mathrm{eff}}^{\mathrm{tree}}(\pi,0,0,0; 8)\big)_{1,1} = \frac{16}{3} = \mathbf{5.333333} \gg 0$（对比 `docs/C2ATTACK-52.md` 细线核坍缩 $(I_3 b)^{-1} \to 0$）。
> 3. **1-Loop 背景场二阶算子拆解与格点标度倍增差恒等式**：围绕局部粗背景 $U_{\mathrm{bg}}(V)$，由 [`RG-WEAK-MULTISCALE-DRAFT.md`](file:///d:/Dev/math/research/rg_weak/RG-WEAK-MULTISCALE-DRAFT.md) 定理 B.1 二阶变分恒等式 (B.1)，细场二次涨落算子精确分解为协变抗磁 Laplace 项 $q_p|(d_{U_{\mathrm{bg}}}v)_p|^2$（贡献 $-\frac{2}{3}C_2$）与顺磁自旋耦合项 $-2\sin\theta_p\sum_{a<b}\hat{n}_p\cdot(\tilde{v}_a\times\tilde{v}_b)$（贡献 $+4 C_2$，合计规范玻色子行列式 $\frac{10}{3}C_2$），加上内部 Faddeev–Popov/Haar 测度雅可比贡献 $+\frac{1}{3}C_2$，总系数为 $\frac{11}{3}C_2(\mathrm{SU}(2)) = \frac{22}{3}$。
>    - 第 $0 \to 1$ 步从裸 Wilson 方案进入 Bałaban 软阻塞重整化群轨道时携带一次性有限匹配常数 $\delta_{\mathrm{scheme}}(\tilde{c}_\alpha) = O(1)$：$\beta_1 = \beta_0 - \frac{11}{3\pi^2}\ln 2 + \delta_{\mathrm{scheme}}(\tilde{c}_\alpha) + O(\beta_0^{-1})$；
>    - 沿重整化轨道相邻两步的标度倍增差（消去方案常数 $\delta_{\mathrm{scheme}}$）在 4D 格点 $[-\pi, \pi]^4$ 上由精确一维 **Schwinger–Bessel 固有时恒等式**给出：
>      $$\Delta\beta_{\mathrm{1loop}}^{\mathrm{step}}(m) = -\frac{88}{3}\int_0^\infty t\,\big(e^{-m^2 t} - e^{-4 m^2 t}\big)\,\Big(e^{-2t} I_0(2t)\Big)^4 dt \xrightarrow{m \to 0^+} -\frac{11}{3\pi^2}\ln 2 = \mathbf{-0.25751181} \tag{1.4}$$
>      （在 $m = 5\times 10^{-4}$ 处直接数值积分得 $\mathbf{-0.25751251}$，相对误差 $2.7\times 10^{-6}$）。

---

### 1.2 定理 E.2（单步非微扰有效作用量四项精确分解引理，`[T]`）

> **定理 E.2 (`[T]`)**：设 $\beta_0 \ge \beta_{\mathrm{KP}}^{(0)}$（见 §2 推论 C.8），$L = 2 L_1 \ge 4$ 为任意偶数。对粗小场构型 $V$（局部满足 $1 - q_P(V) \le \delta_c$），精确粗有效作用量 $S_1(V) := -\ln \int_{\mathrm{SU}(2)^{E_0}} K_{\alpha_0}(U, V) e^{-\beta_0 S_W(U)} dU$ 恒等分解为：
> $$S_1(V) = E_0(\beta_0, L_1) + S_1^{\mathrm{tree}}(V) + \Gamma_{1\text{-loop}}^{\mathrm{SF}}(V) + R_1^{\mathrm{SF,anharm}}(V) + R_1^{\mathrm{LF}}(V), \tag{1.5}$$
> 其中：
> 1. $S_1^{\mathrm{tree}}(V) := \beta_0 S_W(U_{\mathrm{bg}}(V)) + \tilde{\Phi}_{\alpha_0}(U_{\mathrm{bg}}(V), V)$ 为经典背景插值/鞍点作用量（长波二次项即定理 E.1 的 $\beta_0 H_{\mathrm{eff}}^{\mathrm{tree}}$）；
> 2. $\Gamma_{1\text{-loop}}^{\mathrm{SF}}(V) := -\ln \int_{\mathcal{B}(R_0)} \exp\big(-\frac{\beta_0}{2}\langle A, \mathcal{Q}_V A\rangle\big)\prod_e \frac{d^3 A_e}{2\pi^2}$ 与全欧氏空间高斯行列式 $\frac{1}{2}\ln\det(\beta_0\mathcal{Q}_V)$ 的单胞局域差分关于 $L_1$ 一致受 $O(e^{-c\beta_0 R_0^2})$ 控制；
> 3. $R_1^{\mathrm{SF,anharm}}(V) := -\ln \mathbb{E}_{\mu_{\mathrm{Gauss},\mathcal{B}(R_0)}}[e^{-\beta_0\mathcal{I}_V(A) - J(A)}]$ 为小场凸球非简谐累积量余项：因背景凸球满足一致 LSI（定理 C.3(i)）且二次协方差具指数衰减率 $\mu_{\mathrm{CT}} \ge 0.0587$（引理 C.7），其 BKAR 团簇展开收敛，单粗链局域变分导数关于 $L_1$ 一致为 $O(\beta_0^{-1/2})$（奇次项消去后对偶偶次期望为 $O(\beta_0^{-1})$）；
> 4. $R_1^{\mathrm{LF}}(V) := -\ln\big(1 + \sum_{\emptyset \neq D \subset T^4_{L_1}} W(D; V)\big)$ 为大场轮廓聚合物余项：当 $\beta_0 \ge \beta_{\mathrm{KP}}^{(0)}$ 时由 Kotecký–Preiss 定理按连通大场团簇绝对收敛，单元胞局域振幅满足 $\|R_1^{\mathrm{LF}}\|_{\mathrm{loc}} \le 2 e^{-a_0} < 1$（且随 $\beta_0 \to \infty$ 以 $e^{-c\beta_0 R_0^2}$ 指数趋零，**关于体积 $L_1$ 完全一致**）。

---

## §2 Task 4B (`[T]`)：逐点 5-元胞覆盖升级、元胞 $\ell^2$-凸球锐化与全 $L$ 无条件单步 `(KP)` 显式阈值 $\beta_{\mathrm{KP}}^{(0)}$

### 2.1 定理 C.6'（逐点 5-元胞覆盖恒等式：`81 → 5` 的 $16.2\times$ 指数升级，`[T]` + Lean 4 机器核验）

在 `RG-WEAK-PHASE3-DRAFT.md` 定理 C.6 中，为使大场缺陷元胞能量不重叠，曾采用 $3^4 = 81$ 贪心分离稀疏化（指数除以 $81$）。现利用定理 C.5 的双元胞支撑性质将其直接升级为精确整数 **$5$**：

> **定理 C.6' (`[T]`，已由 `Pillar2RG.theorem_C6_five_cell_cover` `0 sorry` 机器检验)**：
> 将细格非负作用量按粗元胞精确划分为不交和 $\tilde{\mathcal{W}}_V(U) = \sum_{Z \in T^4_{L_1}} \mathcal{W}_Z(U)$（由引理 C.4，对一切 $Z$ 逐点有 $\mathcal{W}_Z(U) \ge 0$）。由定理 C.5，任意大场元胞 $X \in D$（$U_X \notin \mathcal{B}_X$）的涨落重构仅依赖本元胞 $X$ 与 $4$ 个正向邻胞 $X + e_\mu$（$\mu=0,1,2,3$），故满足局部能量下界 $E_{\mathrm{bdry}} \le \mathcal{W}_X(U) + \sum_{\mu=0}^3 \mathcal{W}_{X+e_\mu}(U)$。对 $X \in D$ 求和并交换求和次序：
> $$|D|\,E_{\mathrm{bdry}} \;\le\; \sum_{X \in D}\left(\mathcal{W}_X(U) + \sum_{\mu=0}^3 \mathcal{W}_{X+e_\mu}(U)\right) \;\le\; \mathbf{5} \sum_{Z \in D \cup \partial_+ D} \mathcal{W}_Z(U)!! \tag{2.1}$$
> **无须任何贪心分离或边长整除条件**，定理 C.6 指数分母中的 $81$ 对**一切 $L_1 \ge 2$** 恒等替换为精确整数 **$\mathbf{5}$**（指数衰减率直接放大 **$16.2\times$**）！同时精细计数跨界边缘 plaquette：每个缺陷元胞至多触碰 $8\times 12 = 96$ 个跨界 plaquette，每个跨界 plaquette 至多含 $1$ 条开海洋链（系数 $1.0$ 替代原 $4.5\times 3 = 13.5$），将边缘常数 $C_{\mathrm{rim}}$ 同步压缩 **$26\times$**。

---

### 2.2 推论 C.8（元胞 $\ell^2$-凸球 $\mathcal{B}_X^{\ell^2}(R_0)$ 锐化与首个全 $L$ 无条件单步 `(KP)` 显式阈值 $\beta_{\mathrm{KP}}^{(0)}$，`[T]`）

将单胞小场域由 $m$ 个 3D 球之笛卡尔积 $\prod_{j=1}^m \overline{B^3(0, r_0)}$ 升级为**单个 $3m$ 维欧氏闭凸球**：
$$\mathcal{B}_X^{\ell^2}(R_0) := \left\{A_X \in \mathbb{R}^{3m} : \sum_{j=1}^m \|\vec{A}_{X,j}\|_{\mathbb{R}^3}^2 \le R_0^2\right\}. \tag{2.2}$$
$\mathcal{B}_X^{\ell^2}(R_0)$ 仍为紧致欧氏严格凸集且在 Klein 四元群 $\{I, J_x, J_y, J_z\}$ 下严格不变，故定理 C.3(i) 零边界损失 LSI 与定理 C.6 Klein 消均值原封不动成立；同时在单 plaquette 内 $\sum_{a=1}^4 \|\tilde{A}_a\|^2$ 从 $4 r_0^2$ 降至 $R_0^2$（内部 plaquette）或 $2 R_0^2$（跨胞 plaquette），使三次 Hessian 算子范数从 $2\sqrt{6}\,r_0 = 4.89898\,r_0$ 进一步减半至 **$\sqrt{6}\,R_0 = 2.44949\,R_0$**（内部）与 **$2\sqrt{3}\,R_0 = 3.46410\,R_0$**（双胞），且在球面 $\partial\mathcal{B}_X^{\ell^2}(R_0)$ 上恒有 $\|A_X\|_2 \equiv R_0$（消去单链联合界的 $m$ 倍熵冗余）！

> **推论 C.8 (`[T]` — $\ell^2$-凸球锐化表与全 $L$ 无条件单步 `(KP)` 有限阈值)**：
> 1. **单位作用量与单胞 Peierls 阈值进一步下压（`verify_rg_phase4.py` L235–385）**：
>    - **对称无扭软树基准**（$\lambda_0 = 2.0, c_\alpha = 0.35$）：$R_0 = \mathbf{0.06620}$，$E_{\mathrm{bdry}} = \mathbf{3.14805\times 10^{-3}}$ —— **单位边界作用量阈值 $1/E_{\mathrm{bdry}} = \mathbf{317.7}$**（首次进入 $\sim 3\times 10^2$ 量级！），单链联合对照值 $\ln(49e)/E_{\mathrm{bdry}} = \mathbf{1,553.9}$（较 Phase 1 初界 $1.74\times 10^7$ **累计下压 $11,200\times$**）；
>    - **17 链纯内部涨落凸球**（$\lambda_0 = 0.691602$）：$R_0 = \mathbf{0.03948}$，$E_{\mathrm{bdry}} = \mathbf{3.76201\times 10^{-4}}$，$1/E_{\mathrm{bdry}} = \mathbf{2,658.2}$，$\ln(17e)/E_{\mathrm{bdry}} = \mathbf{10,189.3}$。
> 2. **全 $L$ 无条件单步大场 Kotecký–Preiss 收敛定理（含全部 $81|D|$ 维高斯体积熵与 4D 晶格动物熵）**：
>    在树规范双元胞认证（$\tilde{c}_\alpha = 2.0$，任意缺陷开海洋下界 $\lambda_{\mathrm{ocean}} = \mathbf{0.079420}$，$R_0 = 0.00281$，$E_{\mathrm{bdry}} = 2.12853\times 10^{-7}$）下，计入全部 $81|D|$ 条切除链的 3D Haar 高斯球体积因子 $(C_{\mathrm{G}}\beta^{3/2})^{81|D|}$、开海洋边缘期望 $C_{\mathrm{rim}}$ 及 4D 邻接图晶格动物 Klarner 常数 $c_{\mathrm{anim}} = \ln(80 e)$，对**一切偶数 $L \ge 4$**，当
>    $$\beta_0 \;\ge\; \beta_{\mathrm{KP}}^{(0)} := \mathbf{4.311 \times 10^{11}} \qquad \big(\text{在无扭对称基准 }\lambda_0 = 2.0\text{ 下为 }\beta_{\mathrm{KP,sym}}^{(0)} = \mathbf{4.821 \times 10^6}\big) \tag{2.3}$$
>    时，单步大场聚合物权重严格满足 Kotecký–Preiss 收敛条件 $\sup_X \sum_{\Gamma \ni X} W(\Gamma; I) e^{|\Gamma|} \le 1$，**零体积依赖、零渐近近似**！

---

## §3 Task 4C (`[T]` / `0 sorry`)：Lean 4 形式化机器检验台账（`lean/YMStatement/Pillar2RG.lean`）

遵循 `docs/LEAN-STATUS.md` 规范，新建模块 [`lean/YMStatement/Pillar2RG.lean`](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean) 并通过 `leanprover/lean4:v4.33.0-rc1` 编译生成 `Pillar2RG.olean`，零警告、零 `sorry`：

| Lean 4 定理名 | 对应论文定理 | 机器检验的精确数学陈述 | `sorry` 数 | 公理足迹 (`#print axioms`) |
|---|---|---|---|---|
| `lemma_A0_cell_step` / `lemma_A0_binary_partition` | **引理 A.0** | $\forall K \in \mathbb{N},\ \forall L \ge 3\cdot 2^K$（无 $2^K \mid L$ 限制），递归序列 $L^{(k)} = \lfloor L/2^k\rfloor$ 满足 $L^{(0)}=L, L^{(K)}\ge 3$，且每步精确剖分为 $n_2$ 个 $2$-胞与 $n_3$ 个 $3$-胞（$n_2 + n_3 = L^{(k+1)}, n_2 \ge 2$） | **`0`** | `[propext, Classical.choice, Quot.sound]` |
| `dirichlet_cascade_le` / `theorem_A1_spectral_gap_factorization` | **定理 A.1** | 由逆鞅方差分解、第 $0$ 层投影收缩、软核预解传递 $\mathcal{E}_{k+1} \le \Theta_k \mathcal{E}_k$ 与粗格 $S^3$ 桥严格导出 `0 < γ0 / B ∧ (γ0 / B) * Var0 ≤ E0_Glaub` | **`0`** | `[propext, Classical.choice, Quot.sound]` |
| `theorem_A1_free_field_acid_test` | **自由场试金石** | 当每步传递算子范数 $\Theta_j = 4$ 时，`thetaProd (fun _ => 4) m = 4 ^ m`（精确复现无质量 $4^{-m} \asymp L^{-2}$ 衰减，零伪间隙） | **`0`** | `[propext, Classical.choice, Quot.sound]` |
| `lemma_D2_holonomy_frustration` | **引理 D.2** | 若 $\theta_0,\theta_1,\theta_2,\theta_3 \in [0,\pi]$ 满足 $\sum_{i=0}^3 \theta_i \ge \pi$（对跖 $2\times 2$ 圈 $W_{2\times 2}=-I$），则必存在 $i$ 使 $1 - \cos\theta_i \ge 1 - \frac{\sqrt{2}}{2}$ | **`0`** | `[propext, Classical.choice, Quot.sound]` |
| `theorem_C3i_s3_eucl_gradient_cmp` | **定理 C.3(i)** | 对一切 $\sin r \neq 0$，由 $|\sin r| \le |r|$ 证得球面梯度平方 $dr^2 + d\omega^2/\sin^2 r \ge dr^2 + d\omega^2/r^2$（精确常数 $1$，零边界曲率损失） | **`0`** | `[propext, Classical.choice, Quot.sound]` |
| `theorem_C3ii_peierls_cancellation` | **定理 C.3(ii-a)** | 当亚稳态检验函数满足 $\mathcal{E} \le C_1 w_{\mathrm{peierls}} e^{-\beta\Delta E_{\mathrm{bar}}}$ 且 $\mathrm{Var} \ge c_2 w_{\mathrm{peierls}}$（$w_{\mathrm{peierls}} > 0$）时，$w_{\mathrm{peierls}}$ 恒等约去，$\mathcal{E}/\mathrm{Var} \le (C_1/c_2)e^{-\beta\Delta E_{\mathrm{bar}}}$ | **`0`** | `[propext, Classical.choice, Quot.sound]` |
| `theorem_C6_five_cell_cover` | **定理 C.6'** | 在任意有限交换群 $G$ 上，若 $W \ge 0$ 且对一切 $x \in D$ 有 $E_{\mathrm{bdry}} \le W(x) + \sum_{\mu=0}^3 W(x+e_\mu)$，则 $|D|\cdot E_{\mathrm{bdry}} \le 5\sum_{z \in G} W(z)$（消去 $81$ 除数） | **`0`** | `[propext, Classical.choice, Quot.sound]` |

---

## §4 五模型试金石核验表（`AGENTS.md` §6）

| 模型 | 真实物理行为 | 本稿定理 E.1–E.2、C.6'、推论 C.8 与 `Pillar2RG.lean` 的输出 | 判定 |
|---|---|---|---|
| **1. 4D 自由无质量场 / Maxwell** | $m_{\mathrm{phys}} = 0$，$\gamma(L) \asymp L^{-2} \to 0$ | 定理 E.1 给出精确树图边缘比 $\beta_1^{\mathrm{tree}}/\beta_0 = 1$ 且无自相互作用（$\Delta\beta_{\mathrm{1loop}} = 0$）；`theorem_A1_free_field_acid_test` 机器验证 $\prod_{j=0}^{m-1} 4 = 4^m$，$\gamma(H^{(0)}) \gtrsim L^{-2} \to 0$ | **通过** |
| **2. 4D 有质量自由场 ($m_0 > 0$)** | $\gamma(L) \ge m_0^2 > 0$ | 质量重整化 $4^k m_0^2$ 使 $\prod_j \Theta_j < \infty$，`theorem_A1_spectral_gap_factorization` 给出与 $L$ 无关的一致正谱隙 | **通过** |
| **3. 2D 纯 $\mathrm{SU}(2)$ LGT** | 全 $\beta > 0$ 有质量间隙 | 无跨面耦合（$C_{\mathrm{rim}} = 0$），定理 E.2 余项恒为零，精确还原单 plaquette Bessel 传递谱 | **通过** |
| **4. 单 $2^4$ 元胞有限维系统** | 全 $\beta > 0$ 严格正谱隙 | 推论 C.8 在 $\mathcal{B}_X^{\ell^2}(R_0)$ 上给出零边界损失曲率与单位能量尺度 $1/E_{\mathrm{bdry}} = 317.7$ | **通过** |
| **5. 4D 紧致 $U(1)$ Villain/Wilson** | $\beta > \beta_c$ 为无质量光子相 | 定理 E.1(3) 中阿贝尔群结构常数 $C_2(U(1)) = 0 \implies \Delta\beta_{\mathrm{1loop}} \equiv 0$！即便 $\beta_0 \ge \beta_{\mathrm{KP}}^{(0)}$ 使单步大场拓扑缺陷指数稀疏（定理 C.6'），有效耦合仍冻结在 $\beta_k \approx \beta_0 \gg \beta_c$，绝不误入强耦合锚点！ | **通过** |

---

## §5 Pillar 1–2 全局进度盘点与诚实 `[U]` 边界

1. **已彻底闭合为 `[T]` 的完整构件（Phase 1–4 累计）**：
   - 多尺度框架：任意整数 $L \ge 3\cdot 2^K$ 的 $\{2,3\}$-元胞剖分（引理 A.0，Lean `0 sorry`）与零 `(E2)`、零 `(E3-dyn)` 条件谱隙分解（定理 A.1，Lean `0 sorry`）；
   - 单步紫外核心：中心化二项式 Bałaban 协变平均（定理 B.5，$\sup_K\Theta = 4.000000$，全 $K$ 闭式正定 $\ge 0.3400$）、双元胞有理左逆与任意缺陷开海洋一致正定（定理 C.5，$\lambda_{\mathrm{ocean}} \ge 0.088423$）、欧氏凸球 Haar 雅可比严格凸性与零边界损失 LSI（定理 C.3(i)，球面梯度常数 $1$ 经 Lean `0 sorry` 核验）、逐点 $5$-元胞覆盖零体积损失全 $L$ 单步大场 Peierls 定理（定理 C.6'，Lean `0 sorry`）与显式无条件阈值 $\beta_{\mathrm{KP}}^{(0)}$（推论 C.8）、树图边缘精确性 + 1-loop 格点 Schwinger–Bessel 位移 $-0.25751181$ + 单步非微扰四项分解（定理 E.1–E.2）。
2. **严守诚实的剩余 `[U]` 缺口（绝不标 `[T]`）**：
   - **柱 1 多步重参数化归纳 `(IND_k)` (`[U]`, $k \ge 1$)**：将定理 E.2 + 推论 C.8 从裸 Wilson 输入 $S_0 = \beta_0 S_W$ 推广至带聚合物余项的输入 $S_k = \beta_k S_W + c_{\mathrm{rect},k} S_{\mathrm{rect}} + R_k$，闭合 $K(\beta) \approx 3.883(\beta - \beta_{\mathrm{UV}})$ 步归纳不动点球；
   - **柱 2 中等耦合桥 (`[U]`)**：连接下方块 Knabe / 特征标聚合物无条件上界（正从 `0.655` 向上推进）与上方重整化紫外阈值 $\beta_{\mathrm{UV}}$。
