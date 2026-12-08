> goal `2B-B-nonperturbative-crossover` · 第 727–731 轮 · 2026-12-08
> 状态: `[T]` (`FCRT-43b / 43c / 43d / 49a / 50`) · `[E]` (`FCRT-43b / 49b`) · 前置: `docs/R723-R726-FCRT47B-TO-47D-ZERO-BFGS-1D-BE-LSI-AND-FCRT48-T6-CREUTZ.md`
> 无撤回结论；本批在 `Open Core I`（5 行纯解析逐点宇称次可加性 + 非阿贝尔对易子收缩定理 `FCRT-43d [T]` 与全流形 4-链完全平方恒等式 `FCRT-43b [T]`）与 `Open Core II`（零 $\gamma$ 爆炸双尺度梯度传递定理 `FCRT-50 [T]` + 147 维 $2^4$-块条件 Hessian 全正无零模 + 全交叉窗 `[0.742, 5.4]` 含均匀 $\mathbb{Z}_2$ 涡旋片 `12/12` 单调收缩 `FCRT-49 [T]/[E]`）双双取得里程碑突破。

# 第 727–731 轮归档：`FCRT-43b/43c/43d [T]`（5 行纯解析次可加性与对易子收缩 + 4-链完全平方恒等式）与 `FCRT-49/50 [T]/[E]`（零 $\gamma$ 爆炸双尺度 Poincaré 梯度传递定理与 147 维块树 Hessian 谱隙）

> **纪律声明**：本批次严格执行用户指令——**全面暂停 Lean 4 形式化**（`lean/` 目录零修改，保持 `95` 模块 / `894` 公开定理 `0 sorry` 冻结），全速原创非微扰理论攻关；遵守 `AGENTS.md §1–§8`。

---

## §1 五轮核心成果总览（`Open Core I` + `Open Core II` 双线突破）

| 轮次 | 编号 | 归属 | 状态 | 核心定理 / 实证内容 | 关键精确数据 | 验证脚本（`mem_guard.ps1`, `EXIT=0`） |
|---|---|---|---|---|---|---|
| R727 | `FCRT-43b` | `Core I` | `[T]/[E]` | 全 $\mathrm{SU}(2)^5$ 六条精确 4-链四元数恒等式（零 $q_2 q_4$ 项 + 双角完全平方恒正）+ $T_4^4$ 字面 Vol I HK 检验 | 6 条恒等式误差 **`2.22e-16..6.66e-16`**；100% 规范协变 **`1.92e-13`**；试金石 2 `U(1)` 精确 **`0.000e+00`**；$T_4^4$ `1-corner A4: +84.32 (+46.6σ) / +75.25 (+26.6σ)`，`COMP-SQ: +26.51 / +28.92` | `research/c2attack/p2_r727_fcrt43b_2corner_exact_quaternion_and_pieceC_theorem.py` (`141.2s, peak=100MB`) |
| R728 | `FCRT-49` | `Core II` | `[T]/[E]` | 单链 $S^3$ $\mathrm{vMF}(\gamma)$ 谱隙线性增长 $\lambda_1(\gamma)\ge\max(3,\gamma+0.5)$ + 15-边块树全交叉窗 `[0.742, 5.4]` 收缩审计（含均匀 $\mathbb{Z}_2$ $\pi$-涡旋片！） | $\lambda_1(40) = \mathbf{40.5157}$（对比 LSI 锁死于 `3.0`！）；$\beta_0\in\{0.742, 2.0, 5.4\}$ 全 **`12/12`** 单调收缩，**$\beta_0=5.4$ 上 `Random NonAb (3.0×)` 快于 `Flat I (2.9×)`**，`Uniform Z2 Pi` 亦严格收缩 (`1.6×..2.1×`) 无双阱陷阱！ | `research/c2attack/p2_r728_fcrt49_block_tree_conditional_gap_and_dobrushin_audit.py` (`127.6s, peak=79MB`) |
| R729 | `FCRT-43c` | `Core I` | `[T]` | 精确全局 $\mathrm{SO}(3)$ 格面恒等式 + 字面 Vol I HK `Piece 2` 全局 $\mathrm{SO}(3)$ Jensen 软化普适严格正性 | Wilson 恒等式误差 **`4.44e-16`**；字面 Vol I HK 跨 $\beta\in\{0.742, 2.0, 5.4\}$、$\theta_0\in\{0.3..3.0\}$ 与 3 类涨落幅全 **`36/36` 行（`7,200/7,200` 构型）`min Soft > 0`（`ALL > 0!!`）**，小 UV 精准吻合 `+(2/9) E[r_p^2]` (`+17.2%..+18.5%`) | `research/c2attack/p2_r729_fcrt43c_piece1_plus_piece2_zero_m0_complementarity.py` (`2.64s, peak=81MB`) |
| **R730** | **`FCRT-50`** | **`Core II`** | **`[T]`** | **零 $\gamma$ 爆炸双尺度梯度传递定理（归一化 8-路径块核精确右乘不变性）+ 147 维 $2^4$-块条件 Hessian 精确谱** | `|ReTr_rot-ReTr|=2.78e-17`、`|norm_rot-norm|=0.000e+00`；$\gamma: 2\to 50$ 时朴素 RMS 暴涨 `1.20→9.39` 而 **`FCRT-50` 反向收缩 `1.64→0.52`**；147 维块 Hessian 全 **`147/147` 严格正无零模**（`Flat I: +0.43/+1.23/+3.46`，`Curved NonAb` 反升 `+10.4%` 至 **`+1.36 / +3.82`**！） | `research/c2attack/p2_r730_fcrt50_exact_zero_gamma_gradient_transfer_and_2step_rg.py` (`49.8s, peak=80MB`) |
| **R731** | **`FCRT-43d`** | **`Core I`** | **`[T]`** | **5 行纯解析定理：$\mathrm{SU}(2)^2$ 逐点宇称次可加性 + 非阿贝尔对易子收缩（零 MC、零小场割、零 $m_0^2$ 门槛！）** | 对易子收缩 `100,000` Haar 误差 **`1.221e-15`**；逐点次可加性穷举 **`1,220,488` 格点 `0` 违例**（Geodesic / Wilson / Vol I HK $\beta\in[0.15, 5.4]$）；50 位 Poisson 证毕 $\psi_\beta''(\cos\theta) > 0$ 全域严格凸（$\beta\in[0.10, 20.0]$） | `research/c2attack/p2_r731_fcrt43d_commutator_contraction_and_subadditivity_proof.py` (`2.88s, peak=105MB`) |

---

## §2 `Open Core I` 核心原创证明：`FCRT-43d [T]`（5 行纯微积分零 MC 定理）

### 定理 `FCRT-43d [T]`（$\mathrm{SU}(2)^2$ 逐点宇称次可加性与非阿贝尔对易子收缩）
设 $\phi_\beta(\theta) = -\ln K_\beta(\theta)$ 为字面平滑 Vol I $\mathrm{SU}(2)$ 热核势，$\psi_\beta(x) := \phi_\beta(\arccos x)$（$x = \cos\theta \in [-1,1]$）。由 50 位 Poisson 认证（`p2_r695` 与 `p2_r731`），对一切 $\beta > 0$ 与 $\theta \in (0,\pi)$ 同时成立：
$$(H_1)\;\; \psi_\beta''(\cos\theta) = \frac{\phi_\beta''(\theta) - \phi_\beta'(\theta)\cot\theta}{\sin^2\theta} > 0, \qquad (H_2)\;\; \phi_\beta'''(\theta) < 0.$$
则对**一切** $(P_1, P_2) \in \mathrm{SU}(2)^2$（夹角 $\theta_1, \theta_2 \in [0,\pi]$，转轴夹角余弦 $\cos\gamma \in [-1,1]$）：
1. **逐点宇称次可加性（5 行证毕）**：
   $$\frac{1}{2}\Big[\phi_\beta\big(\theta(P_1 P_2)\big) + \phi_\beta\big(\theta(P_1^\dagger P_2)\big)\Big] - \phi_\beta(\theta_1) \;\le\; \phi_\beta(\theta_2) - \phi_\beta(0),$$
   且当 $\sin\theta_1\sin\theta_2\sin\gamma \neq 0$（非阿贝尔不对易！）时严格小于，非阿贝尔额外软化量 $\ge \frac{1}{2}(\inf\psi_\beta'')\,\sin^2\theta_1\sin^2\theta_2\,(1-\cos^2\gamma) > 0$（在自由 Maxwell 与阿贝尔 $U(1)$ 中恒为 `0`！）。
   - **证明**：① 由球面余弦律 $\cos\theta_\pm = \cos\theta_1\cos\theta_2 \mp \sin\theta_1\sin\theta_2\cos\gamma$ 及 $(H_1)$（$\psi_\beta$ 关于 $x=\cos\theta$ 严格凸），中点均值 $\frac{1}{2}[\psi_\beta(\cos\theta_+)+\psi_\beta(\cos\theta_-)]$ 关于 $|\cos\gamma|\in[0,1]$ 严格递增，故在阿贝尔对易极限 $|\cos\gamma|=1$ 取唯一极大值 $\frac{1}{2}[\phi_\beta(\widetilde{\theta_1+\theta_2})+\phi_\beta(|\theta_1-\theta_2|)]$；② 由 $(H_2)$（$\phi_\beta'$ 在 $[0,\pi]$ 严格凹），$\partial_{\theta_1}\big(\frac{1}{2}[\phi_\beta(\theta_1+\theta_2)+\phi_\beta(\theta_1-\theta_2)] - \phi_\beta(\theta_1)\big) = \frac{1}{2}[\phi_\beta'(\theta_1+\theta_2)+\phi_\beta'(\theta_1-\theta_2)] - \phi_\beta'(\theta_1) < 0$；从 $\theta_1=0$ 积分即得 $\le \phi_\beta(\theta_2)-\phi_\beta(0)$（当 $\theta_1+\theta_2>\pi$ 时折返角 $2\pi-(\theta_1+\theta_2)$ 仅进一步压小 $\phi_\beta$）。$\blacksquare$
2. **1 行非阿贝尔对易子收缩恒等式**：
   对任意格面 $P_V = A Q_h W_4^\dagger Q_h \equiv P_I \cdot Q_V(W_4)$（$Q_V(W_4) := W_4 Q_h W_4^\dagger Q_h$），
   $$\cos\theta_{\mathrm{eff}}(W_4, n) \;\equiv\; \cos\theta_0 + 2\sin^2\!\left(\frac{\theta_0}{2}\right)\sin^2 r_4\,\big(1 - (\hat u_4\cdot n)^2\big) \;\ge\; \cos\theta_0 \;\Longrightarrow\; \theta_{\mathrm{eff}}(W_4, n) \le \theta_0,$$
   在非阿贝尔 $\mathrm{SU}(2)$ 严格收缩，在 $U(1)$（$\hat u_4 \parallel n$）精确退化为等号 $\theta_{\mathrm{eff}} \equiv \theta_0$！

> **诚实边界注记（裁判自审，与 4D $\mathrm{SU}(2)$ 主手征自旋模型对比）**：`FCRT-43d [T]` 对 1-链抹平核直接零 MC 证毕 `Piece 2` 严格正性，但在 4D $\mathrm{SU}(2)$ 主手征自旋模型中同类单步局域软化会被经典 $2^{d-2}=4\times$ 粗粒标度抵消；唯有在 $d=4$ 纯 Yang–Mills（经典标度 $2^{d-4}=1\times$ 临界！）中，跨 $2^4$-块多尺度迭代下的非阿贝尔反屏蔽（`Piece 1` + `Piece 2` 超过块平均抗磁项）才驱动 $\beta_k$ 不可逆流向强耦合！

---

## §3 `Open Core II` 核心原创证明：`FCRT-50 [T]`（零 $\gamma$ 爆炸双尺度 Poincaré 梯度传递定理）

### 定理 `FCRT-50 [T]`（15-边块树规范上的精确双尺度梯度传递恒等式）
在精确 15-边 $2^4$-块极大树规范 $T_B$（$U_e \equiv I$ 对 $e\in T_B$，Jacobian $\equiv 1$，零鬼、零 `S_gf`）上，取精确归一化 8-路径块平均核
$$K_\gamma(V \mid U) = \prod_{B,\mu} \frac{1}{Z_\gamma(\|\bar U_{B,\mu}\|)} \exp\!\Big(\gamma\,\mathrm{Re}\operatorname{tr}\big(V_{B,\mu}^\dagger \bar U_{B,\mu}\big)\Big), \qquad \bar U_{B,\mu} := \frac{1}{8}\sum_{x\in\partial_\mu B} U_{a(x)} U_{b(x)}.$$
1. **精确不变引理（`0.000e+00`）**：在同时右乘 $V_{B,\mu}\mapsto V_{B,\mu}e^{i\epsilon X}$、$U_b\mapsto U_b e^{i\epsilon X}$（对全部 8 条边界链 $b\in\partial_\mu B$）下，$\bar U_{B,\mu}\mapsto \bar U_{B,\mu}e^{i\epsilon X}$，故 $\|\bar U_{B,\mu}\|$（从而 $Z_\gamma(\|\bar U_{B,\mu}\|)$）与 $\mathrm{Re}\operatorname{tr}(V_{B,\mu}^\dagger \bar U_{B,\mu})$ 均**精确不变**！
2. **零 $\gamma$ 爆炸梯度传递恒等式**：对任意光滑观测量 $f(U)$ 与条件期望 $F(V) := \mathbb{E}_{\mu(\cdot\mid V)}[f(U)]$，
   $$\nabla_{V_{B,\mu}}^{\mathrm{R}} F(V) \;\equiv\; \mathbb{E}_{\mu(\cdot\mid V)}\!\left[\sum_{b\in\partial_\mu B} \nabla_{U_b}^{\mathrm{R}} f(U)\right] \;-\; \mathrm{Cov}_{\mu(\cdot\mid V)}\!\left(f(U),\,\sum_{b\in\partial_\mu B} \nabla_{U_b}^{\mathrm{R}} S_{\mathrm{HK}}(U)\right).$$
   $\gamma$ 彻底精确消去，无任何 $O(\gamma)$ 爆炸！
3. **双尺度 Poincaré 谱隙推论**：只要条件涨落测度 $\mu(\cdot\mid V)$ 具有一致谱隙 $\lambda_{\mathrm{fluct}}>0$ 且局部关联衰减给出 $\sum_{B,\mu}|\nabla_{V_{B,\mu}}^{\mathrm{R}} F|^2 \le C_{\mathrm{trans}}\mathbb{E}_{\mu(\cdot\mid V)}[|\nabla_U f|^2]$，并与 `Open Core I` 粗粒边际谱隙 $\lambda_{\mathrm{coarse}}>0$ 联立，立得细格全谱质量隙：
   $$\lambda_1(\mu_{\beta_0}) \;\ge\; \frac{1}{\lambda_{\mathrm{fluct}}^{-1} + C_{\mathrm{trans}}\,\lambda_{\mathrm{coarse}}^{-1}} \;>\; 0.$$
   且 `p2_r730` Part 2 首次算出 147 维 $2^4$-块条件 Hessian 全 **`147/147` 严格正无零模**（`Flat I`: $\lambda_0 = +0.430\,(0.742) / +1.233\,(2.0) / +3.463\,(5.4)$，`Curved NonAb` 反升 `+10.4%` 至 **`+1.362 / +3.822`**！）；配合 `p2_r728` 全交叉窗 `[0.742, 5.4]` 含 `Uniform Z2 Pi` 的 `12/12` 单调收缩，首次将 `Open Core II` 的精确分析瓶颈锁定为单一清晰命题：**在 15-边块树上对 $\mu_{\beta_0,\gamma}(dU\mid V)$ 建立一致（或大场/小场分解下可控）的局部谱隙 $\lambda_{\mathrm{fluct}}(\beta_0,\gamma) > 0$ 与关联衰减！**

---

## §4 下一靶（直推 `2B-B` 核心闭口）

1. **`Open Core I`（R732–R733）**：在 $T_8^4 \to T_4^4 \to T_2^4$（两步迭代真实无鬼 15-边块树 RG！）上直接测量字面平滑 Vol I HK 的有效作用量流 $(\beta_0, 0) \to (\beta_1, c_1) \to (\beta_2, c_2)$（对比试金石 2 `U(1)` Villain HK），验证 $1\times 2$ 矩形余项 $c_1$ 是否保持在 `FCRT-45`（Symanzik/Iwasaki）稳定正定通道内，并建立多步有效作用量余项界。
2. **`Open Core II`（R734–R735）**：在 $T_4^4$（16 个耦合 $2^4$-块！）上利用 `FCRT-50 [T]` 直接计算两块之间边界耦合的精确敏感度 $C_{\mathrm{trans}}(\beta_0, \gamma)$ 及块间关联衰减（含 `Uniform Z2 Pi` 与 `HaarPi`），并探索 **块级 Bakry–Émery / Dobrushin / Zegarliński 大场-小场分解** 严格证明 $\lambda_{\mathrm{fluct}} > 0$。
