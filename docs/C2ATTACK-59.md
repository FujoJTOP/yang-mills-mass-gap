> goal `goal-c2-two-pillars` · 第 428 轮（C2ATTACK 第 59 轮） · 2026-12-01
> 状态: **`[T]`**（柱 2 中窗第二波双轨突破——**轨 A（定量无条件窗）**：发明并零缺口证出**无限维 Peter–Weyl 精确 Gram 算子降维与 4D `O(\delta^2)` 凸角矩阵不等式**（定理 1.1）+ **精确 `B`-依赖四子空间 `s`-平移解耦与零误差连续二次包络 `A_{\rm quad}`**（定理 1.2）+ **混合 `B^4 + S^3`-IBP `S_{\rm ch}` 定理与精确 `(t_-, u)` 单调夹逼**（定理 1.3），经零离散误差、零启发式常数的连续 4D 区间核验，将 4D 纯 `SU(2)` 格点 Yang–Mills 理论的无条件 `[T]` `L`-一致质量隙窗口大幅推入中窗：时间规范 **`\beta \le 0.5700`**（`\forall L \ge 3`，**`5.130×` `CF407`**、**`27.36×` SZZ**，较 `C2ATTACK-58` 再扩 `+0.0700`，统一显式下界 `m_0 \ge 5.26 \times 10^{-6}`）及**零规范固定全 `O(4)` 对称版** **`\beta \le 0.5400`**（`\forall L \ge 3`，**`4.860×` `CF407`**、**`25.92×` SZZ**、**`2.806×` `C2ATTACK-53`**，较 `C2ATTACK-58` 再扩 `+0.0755`，统一显式下界 `m_0 \ge 4.60 \times 10^{-6}`）；**轨 B（破单 plaquette `0.6793` 天花板的多 plaquette / `\mathcal H_{\rm GI}` 结构定理）**：证出 **4D `k`-超立方体 `\mathcal H_{\rm GI}` Knabe 定理**（定理 2.1）、**8-链时空圆柱块零边界补项 Knabe 定理** `\gamma(H) \ge 2\gamma_{\rm cyl8} + 2\gamma_{\rm plaq} - 3`（定理 2.2，4D `Z_2` 实测超越单 plaquette 门槛）及 **4D 8-链内顶点星 `S(v_0)` 精确 `K_{2,2,2,2}` 谱 `\{1(\times 4), 4/3(\times 3)\}` 与凸顶点星块无伪规范隧穿定理**（定理 2.3，4D `Z_2` `\beta = 0.80` 商去规范零模后谱隙恢复 `8.18 \times 10^6\times`））；全 `\beta` C-2（剩余中窗 `(0.5700, \beta_0]` + 柱 1 多尺度大场 RG）、C-3b、Clay 仍 **`[U]`** · 前置: `docs/C2ATTACK-58.md`, `docs/C2ATTACK-57.md`, `docs/C2ATTACK-56.md`, `docs/C2ATTACK-54.md`, `docs/C2ATTACK-53.md`, `docs/NOTE-gap-clustering-reduction.md`, `docs/AUDIT-NEWMECH-ACID-TEST.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回（`docs/C2ATTACK-58.md` 定理 1.1–1.2 与 2.1–2.5 全部保留有效；本文件以精确无限维 Peter–Weyl Gram 降维、精确 `B`-依赖 `s`-平移二次包络与混合 `B^4 + S^3`-IBP 取代 `C2ATTACK-58` 的 `3 \times 3` 标量 Gram 与常数 `\tau` 界，将无条件 `[T]` 窗从 `\beta \le 0.5000` / `0.4645` 推进至 **`\beta \le 0.5700`**（时间规范，`\forall L \ge 3`）与 **`\beta \le 0.5400`**（零规范固定全 `O(4)`，`\forall L \ge 3`））。

# `C2ATTACK-59`：柱 2 中窗第二波双轨突破 —— 无限维 Peter–Weyl 精确 Gram + `B`-依赖 `s`-平移 + 混合 `B^4 + S^3`-IBP 推至 `\beta \le 0.5700`（`27.36×` SZZ）与多 plaquette / `\mathcal H_{\rm GI}` 结构定理（`[T]`）

> **核心突破（四套全新自主证明工具，`[T]`）**：
> `docs/C2ATTACK-58.md` 的 `3 \times 3` 标量 Gram 矩阵 + 常数 `\tau` 解耦 + 纯 Jensen `S_{\rm lin}` 在 `\beta = 0.5000`（时间规范）与 `0.4645`（全 `O(4)`）处到达其松弛边界，距单 plaquette Knabe 真实物理阈值尚有巨大余量。本轮同步打通**轨 A（精确无限维谱降维定量推进）**与**轨 B（突破单 plaquette `0.6793` 天花板的多 plaquette / `\mathcal H_{\rm GI}` 架构）**：
> 1. **定理 1.1（无限维 Peter–Weyl 精确 Gram 算子降维 + 4D `O(\delta^2)` 凸角矩阵不等式，`[T]`）**：用无 `Z` 乘子 `\alpha_2, \alpha_1, \alpha_C` 消去全部 2-链配分函数；以 1 行 Schur 检验 `I_2(\kappa)/I_0(\kappa)` 同时封杀全部 `|m| \ge 2` 傅里叶扇区；在 `m \in \{0, 1\}` 上用精确 Wigner `D^j_{q+m, q}` 基把全部无穷维核对角化/反对角化（`T_k` 对角、`T_\beta^{\rm rot}` 反对角单一项 `(-1)^m c_d(\beta) e^{-i(2q)\theta_B}`）；以 Sylvester 惯性定理 + Weyl 单调性将 `m = 0` 的 Perron–Frobenius 基态投影转为单向量移位正定性 `H + c u_0 u_0^* \succ 0`；以全局算子不等式 `G(p)^{-1} \succeq 2 X^{-1} - X^{-1} G(p) X^{-1}`（对任意 `X \succ 0` 精确成立）和 `-(v')^\top D^2(\log Z_1) v' \le 0` 把全部 4 个连续参数 `(\beta, k_1, k_2, \theta_B)` 直接纳入零近似凸角 Cholesky 认证，并给出含导数权重的显式无启发式复 Bernstein 椭圆积分误差。
> 2. **定理 1.2（精确四子空间 `B`-依赖 `s`-平移解耦与零误差连续二次包络 `A_{\rm quad}`，`[T]`）**：将 `L^2(C, B) \ominus \mathbf 1` 上最优 `B`-依赖权 `\tau_1(\cos\theta_B)` 转化为精确二次型 `Q(u, v) = \mathbb E[\frac{b u^2 + a v^2 - 2uv}{1 - ab}] \ge 0`（对 `a, b` 逐点单调增 `\partial_a Q \ge 0`）；发明逐点 `s`-平移配方法把 `(k_1, k_2)` 与 `(k_3, k_4)` 精确解耦；以三点凹二次包络 `c_0 + c_1 x - c_2 x^2 \le f_a(x)` 将复杂阶梯函数期望精确归约为整函数 1–2 阶矩（Bernstein 椭圆积分误差 `\le 4.90 \times 10^{-7}`）与自洽 Popoviciu–Cauchy–Schwarz 盒界（`\mathrm{Var}(C\cdot w) \le 0.40`）。
> 3. **定理 1.3（混合 `B^4 + S^3`-IBP `S_{\rm ch}` 定理与精确 `(t_-, u)` 单调夹逼，`[T]`）**：保留 `C2ATTACK-57` 定理 1.1 的解析主项 `\psi(\|A\|)`（承载 `97\%` 信号，无 `1/p` 奇异分母），对 `3\%` 的凹余项 `R(u_1)` 引入负特征值消去（`w_{11} \in [-1/2, 0] \implies \|I + W\|_2 \equiv 1`）与 3 次 `S^3`-IBP 检验多项式；2 行证出 `R(t_-, u; x)` 关于 `(t_-, u) = ((k_1 - k_2)^2, k_1 k_2)` 的精确单调夹逼（`\partial_{t_-} R \le 0`, `\partial_u R \ge 0`）与 `O(h^2)` 凹性网格误差 `\frac{h^2 u_R^2}{384}`，结合 Hadamard 积无零半平面 `\mathrm{Re}(t) > -j_{1,1}^2` 与 `R_c` 对 `s` 无关的整性，零启发式（显式 `C_{\rm poly}`、`\|c\|_1 \le 1`、`\sqrt{\delta}` 传播，`\varepsilon_q = 2.38 \times 10^{-5}`）在整个连续 4D 区域 `[0.4645, 0.5700] \times [0, 2.850]^2 \times [0, \pi]` 上证得 `S_{\rm ch} \le 0.2580`。
> 4. **定理 1.4（无条件 `[T]` 质量隙新窗口）** + **定理 2.1–2.3（轨 B 多 plaquette 与 `\mathcal H_{\rm GI}` 结构定理，`[T]`）**：
>    - **时间规范（`\forall L \ge 3`）**：**`\forall \beta \in (0, 0.5700]`**（**`5.130×` `CF407`**、**`27.36×` SZZ**，统一显式下界 `m_0 \ge 5.26 \times 10^{-6}`）；
>    - **零规范固定全 `O(4)`（`\forall L \ge 3`）**：**`\forall \beta \in (0, 0.5400]`**（**`4.860×` `CF407`**、**`25.92×` SZZ**、**`2.806×` `C2ATTACK-53`**，统一显式下界 `m_0 \ge 4.60 \times 10^{-6}`）；
>    - **轨 B**：4D `k`-超立方体 `\mathcal H_{\rm GI}` Knabe（过无质量自由场 `\Theta(k^{-2}) < (k+1)^{-1}` 酸测）、8-链时空圆柱块零额外边界项 Knabe `\gamma(H_{L,T}) \ge 2\gamma_{\rm cyl8} + 2\gamma_{\rm plaq} - 3`（4D `Z_2` `\beta = 0.27`：`1\text{-plaq} = -0.0900 < 0` vs `\mathrm{cyl}_8 = +0.0481 > 0`）、4D 8-链内顶点星 `S(v_0)` 精确 `K_{2,2,2,2}` 谱 `\{1(\times 4), 4/3(\times 3)\}`（4D `Z_2` `\beta = 0.80` 商去内顶点规范零模恢复 **`8.18 \times 10^6\times`**）及凸顶点星块无伪规范隧穿定理。

---

## §0 核验与工具执行日志（遵守 `AGENTS.md` §1、§3、§7）

| 项 | 结果 |
|---|---|
| 权威核验脚本 | [`research/c2attack/c2attack59_verify.py`](file:///d:/Dev/math/research/c2attack/c2attack59_verify.py) |
| 执行命令 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\c2attack59_verify.py" -MaxMB 1024 -TimeoutSec 235` |
| 内存与耗时 | `EST PEAK: 0.293601 GB`；实测 `peak=217 MB / 1024 MB`，`elapsed=147.4 s`（脚本内 `146.88 s`），`verdict=OK / PASS`，`TOOL-FAIL=0`（全部 8 组连续 4D 认证 `assert` + Part 2A–2D 全部独立交叉核验零违例通过） |
| 独立交叉核验（脚本 Part 2） | `2A` Wigner 基正交误差 `1.84 \times 10^{-14}`、旋转核 `T_\beta^{\rm rot}` 误差 `2.44 \times 10^{-13}`、精确 Gram 矩阵元 `\|M_{\rm pw} - M_{\rm ex}\|_\infty < 10^{-9}`、`c_d, c_d', c_d''` 有限差分误差 `1.79 \times 10^{-8}`、200 组随机 Hermitian PD `G^{-1} \succeq 2 G_0^{-1} - G_0^{-1} G G_0^{-1}` 最小特征值 `+5.45 \times 10^{-7}`、5000 组随机 `s`-平移代数不等式最小值 `+7.30 \times 10^{-10}`、PW Gram 与独立 Nyström 在 `\theta_B = \pi` 与内角 `1.13\ \mathrm{rad}` 均以 `\pm 5 \times 10^{-4}` 双向吻合；`2B` 200 组随机 `(t_-, u)` 精确单调性 `\max \partial_{t_-} R = +0.00 \le 0`, `\min \partial_u R = +0.00 \ge 0`、`-L_A` 自伴性 `\max|\mathbb E_{\mu_A}[-L_A P]| = 1.20 \times 10^{-15}`；`2C` 4D `k=1` `Q_k` 于 `T^4_3`（`nE = 324, \deg = 8, \mathrm{mult} = 4`）与 8-链时空圆柱于 `T^3_3 \times \{0,1,2,3\}`（`n_{\rm cyl} = 243, \mathrm{diag} = 16, \mathrm{mult} = 4`）精确遍历 + 4D `Z_2` `\beta = 0.27`：`1\text{-plaq} = -0.0900 < 0` vs `\mathrm{cyl}_8 = +0.0481 > 0`；`2D` 顶点星 `S(v_0)` 精确 `K_{2,2,2,2}` 谱 `\{0, 1(\times 4), 4/3(\times 3)\}` 吻合至 `10^{-13}` + 4D `Z_2` `\beta = 0.80` 恢复 `8.18 \times 10^6\times`（`1.21 \times 10^{-7} \to 0.98750`）+ 无质量自由场 `Q_k`（`k \in \{1,2,4,8\}`）酸测全过。 |
| 外部文献注记（`AGENTS.md` §3） | 经典理论背景引用：L. N. Trefethen, *Approximation Theory and Approximation Practice* (SIAM, 2013, ISBN `978-1-61197-239-9`, Bernstein 椭圆切比雪夫截断误差标准定理，未逐字核原文，§1.1 给出所用截断形式)；S. Knabe, *J. Stat. Phys.* **52** (1988) 627–638（DOI: `10.1007/BF01019721`，仅作背景参考，未逐字核原文）。**本文件 §1–§2 全部核心定理（定理 1.1–1.4 与 2.1–2.3）均给出完整自洽证明，对上述文献零黑箱依赖**；全局谱隙到转移矩阵质量隙仅引用仓内已证 `[T]` 的 `docs/C2ATTACK-58.md` 定理 1.1–1.2 与 `docs/NOTE-gap-clustering-reduction.md` 定理 1。 |

---

## §1 轨 A：精确无限维谱降维与中窗定量突破（定理 1.1–1.4，`[T]`）

沿用 `docs/C2ATTACK-58.md` §1–§3 记号：对 4-链空间 plaquette `p = (e_1, e_2, e_3, e_4)`，其条件 Gibbs 测度为
$$d\pi_p(U_1, U_2, U_3, U_4) \propto \exp\!\Big(\beta\langle C, B\rangle + \sum_{r=1}^4 \langle A_r, U_r\rangle\Big)\,dU_1 dU_2 dU_3 dU_4, \qquad C := U_1 U_2,\quad B := U_4 U_3,$$
其中外场满足 `k_r := \|A_r\|_{\mathbb R^4} \in [0, 5\beta]`。固定 `B`（并按 `C2ATTACK-58` §3.3 作保 Haar 测度旋转使 `\hat A_1 = \hat A_2 = e_1`、`\tilde B = \beta(\cos\theta_B\,e_1 + \sin\theta_B\,e_2)`，`\theta_B \in [0, \pi]`），在 2-链纤维 `(U_1, U_2)` 上记条件概率测度为 `\pi = \pi_{\beta, k_1, k_2, \theta_B}(dU_1, dU_2)`，三个正交条件期望投影为 `E_1 = \mathbb E_\pi[\cdot \mid U_2]`、`E_2 = \mathbb E_\pi[\cdot \mid U_1]`、`E_C = \mathbb E_\pi[\cdot \mid C]`。记 `Z_1(r) := \frac{2 I_1(r)}{r}`、`c_d(r) := \frac{2 I_{d+1}(r)}{r}`（`d \ge 0`）、`\psi(r) := \frac{I_2(r)}{r I_1(r)}`、`g_1(r) := \frac{I_2(r)}{I_1(r)}`。

---

### 1.1 定理 1.1：无限维 Peter–Weyl 精确 Gram 算子降维与 4D `O(\delta^2)` 凸角矩阵不等式（`[T]`）

固定任意目标谱隙 `\gamma \in (0, 1)` 与目标解耦权 `a \in (0, 1)`，记 `\lambda := \gamma \frac{a}{1 - a}`、`\omega := 1 - \gamma`、`\mu := 2 - \gamma`。我们要在 2-链纤维 `(U_1, U_2)` 的零均值空间 `L^2_0(\pi) = \mathbf 1^\perp` 上证明算子不等式：
$$H_{12} = (I - E_1) + (I - E_2) \;\succeq\; \gamma\Big(I + \frac{a}{1 - a} E_C\Big) \quad\Longleftrightarrow\quad E_1 + E_2 + \lambda E_C \;\preceq\; \mu\,I \quad\text{on } L^2_0(\pi). \tag{1.1}$$

#### (A) `U(1)` 扇区分解与 1 行 `|m| \ge 2` Schur 封杀

在 `S^3 \subset \mathbb R^4` 上写 `U = (x_1, x_2, \rho\cos\phi, \rho\sin\phi)`（`\rho = \sqrt{1 - x_1^2 - x_2^2}`），则 2-链纤维作用量 `S(U_1, U_2) = k_1 x_{1,1} + k_2 x_{2,1} + \beta (U_1 U_2)\cdot B` 在 `(U_1, U_2, C) \mapsto (R_\alpha U_1, R_\alpha U_2, R_\alpha C)`（`\phi \mapsto \phi + \alpha`）下严格不变。因此 `L^2(\pi_2) \oplus L^2(\pi_1) \oplus L^2(\pi_C)` 按角动量 `m \in \mathbb Z` 正交直和分解（由共轭对称性，`-m` 与 `+m` 等谱，只需检 `m \ge 0`）。

**引理 1.1.1（1 行 `|m| \ge 2` Schur 检验，`[T]`）**：对一切 `|m| \ge 2`，三个块条件期望的扇区范数精确满足
$$\|E_1 E_2|_{m}\|_{\rm op} \le \frac{I_2(\beta)}{I_0(\beta)}, \qquad \|E_1 E_C|_{m}\|_{\rm op} \le \frac{I_2(k_1)}{I_0(k_1)}, \qquad \|E_2 E_C|_{m}\|_{\rm op} \le \frac{I_2(k_2)}{I_0(k_2)}.$$
从而只要 `\omega > r_{12}^{(2)} := I_2(\beta)/I_0(\beta)` 且
$$\lambda_{m \ge 2}(\beta, k_1, k_2; \gamma) := \frac{(2 - \gamma)(\omega^2 - (r_{12}^{(2)})^2)}{(\omega^2 - (r_{12}^{(2)})^2) + \omega((r_1^{(2)})^2 + (r_2^{(2)})^2) + 2 r_{12}^{(2)} r_1^{(2)} r_2^{(2)}} > \lambda, \tag{1.2}$$
不等式 (1.1) 自动在**全部无限多个扇区 `|m| \ge 2`** 上同时成立！

**证明**：对任意固定 `(x_1, x_2)`，积分核关于相对角 `\alpha = \phi' - \phi` 为正概率测度 `p_\kappa(\alpha) = \frac{e^{\kappa\cos\alpha}}{2\pi I_0(\kappa)}`（其中 `\kappa = \beta \rho_1 \rho_2 \le \beta`、或 `k_1 \rho_2 \rho_C \le k_1`、或 `k_2 \rho_1 \rho_C \le k_2`）。其第 `m` 傅里叶系数模长为 `I_{|m|}(\kappa)/I_0(\kappa)`，因 `I_{|m|}(r)/I_0(r)` 关于 `|m|` 递减且关于 `r \ge 0` 严格递增（正系数幂级数），对一切 `|m| \ge 2` 恒有 `I_{|m|}(\kappa)/I_0(\kappa) \le I_2(\kappa_{\max})/I_0(\kappa_{\max})`。再由广义 Schur 检验（积分核绝对值行/列和均为 1 的条件概率核）直接得三个扇区范数上界，代入 `C2ATTACK-58` 定理 2.2(2) 的 `3 \times 3` Schur 补闭式即证 (1.2)。`Q.E.D.`

#### (B) 无 `Z` 乘子、精确 Wigner 基与 Sylvester 惯性降维

对剩余的两个扇区 `m \in \{0, 1\}`，引入操作算子 `S := [E_1, E_2, \sqrt\lambda\,E_C] : \mathcal H_2 \oplus \mathcal H_1 \oplus \mathcal H_C \to L^2(\pi)`（`\mathcal H_2 = L^2(\pi_{U_2}), \mathcal H_1 = L^2(\pi_{U_1}), \mathcal H_C = L^2(\pi_C)`），则 `S S^* = E_1 + E_2 + \lambda E_C` 与 `S^* S` 具有**完全相同的非零谱与重数**。在 `m = 0` 中，常函数向量 `v_1 := S^*(\mathbf 1) = (\mathbf 1, \mathbf 1, \sqrt\lambda\,\mathbf 1)` 是 `S^* S` 的精确特征向量，特征值 `2 + \lambda > \mu`。故 (1.1) 等价于自伴算子
$$B(p) := \mu I - S^* S = \mathrm{diag}(\mu - 1,\, \mu - 1,\, \mu - \lambda) - K(p)$$
在 `m = 1` 上严格正定，且在 `m = 0` 上**至多有 1 个非正特征值**（因 `B(p) v_1 = (\mu - 2 - \lambda) v_1` 已提供唯一负特征方向，由正交不变子空间分解 `B(p)|_{v_1^\perp} \succ 0 \iff B(p)` 至多 1 个非正特征值！）。

在 Haar 空间 `L^2(SU(2))` 的第 `m` 扇区上，取标准正交 Wigner 矩阵元基 `Y_{d, n_1}^{(m)}(x_1, x_2) e^{i m \phi} := \sqrt{d+1}\, D^{d/2}_{q + m, q}(U)`（`d \ge m`, `0 \le n_1 \le d - m`, `2q = 2 n_1 - d`），满足精确球面加性卷积：
- `e^{k_1 C \cdot U_2}` 与 `e^{k_2 C \cdot U_1}` 的积分核精确为对角展开 `\sum_{d \ge m} c_d(k_r) \sum_{n_1} Y_{d, n_1}^{(m)}(u) \overline{Y_{d, n_1}^{(m)}(v)}`；
- 旋转核 `e^{\beta (U_1 U_2)\cdot B}` 在 `\phi`-积分下给出 `(-1)^m e^{+i m \theta_B} I_m(\beta \rho_1 \rho_2)`，在 Wigner 基下精确反对角化（翻转指标 `\bar n_1 = d - m - n_1`）：
  $$K_{21}^{\rm raw}(U_2, U_1) = \sum_{d \ge m} \sum_{n_1=0}^{d-m} \Big((-1)^m c_d(\beta)\,e^{-i (2q)\theta_B}\Big)\,Y_{d, n_1}^{(m)}(U_2)\,\overline{Y_{d, \bar n_1}^{(m)}(U_1)}. \tag{1.3}$$

定义精确**无 `Z` 乘子**（边际密度 `d\pi_2(U_2) = Z^{-1} e^{k_2 x_1} Z_1(r_2(U_2))\,dU_2`、`d\pi_1(U_1) = Z^{-1} e^{k_1 x_1} Z_1(r_1(U_1))\,dU_1`、`d\pi_C(C) = Z^{-1} e^{\beta B \cdot C} Z_1(r_C(C))\,dC`）：
$$w_2(U_2) := \frac{e^{k_2 x_1}}{Z_1(r_2(U_2))}, \qquad w_1(U_1) := \frac{e^{k_1 x_1}}{Z_1(r_1(U_1))}, \qquad w_C(C) := \frac{e^{\beta B \cdot C}}{Z_1(r_C(C))}, \tag{1.4}$$
其中 `r_2 = \|k_1 e_1 + \beta B U_2^\dagger\|`、`r_1 = \|k_2 e_1 + \beta U_1^\dagger B\|`、`r_C = \|k_1 e_1 + k_2 C^\dagger e_1\|`，以及缩放因子 `\alpha_r := \sqrt{Z} / Z_1(r_r)`（配分函数 `Z` 在全部内积与矩阵元中**精确相消**！）。

按角动量截断 `d \le J` 拆分非对角核 `K = K_{\le J} + K_{> J}`。因 `\|\alpha_2 \sqrt{d\pi_2/dU}\|_\infty = \|\sqrt{w_2}\|_\infty \le e^{k_2/2}`、`\|\sqrt{w_1}\|_\infty \le e^{k_1/2}`、`\|\sqrt{w_C}\|_\infty \le e^{\beta/2}` 且对一切 `d > J` 恒有 `c_d(r) \le c_{J+1}(r)`，尾算子范数满足精确显式界：
$$\|K_{> J}\|_{\rm op} \;\le\; \varepsilon_{\rm PW}(J) := e^{(k_1 + k_2)/2} c_{J+1}(\beta) + \sqrt\lambda\,\sqrt{\big(e^{(k_2 + \beta)/2} c_{J+1}(k_1)\big)^2 + \big(e^{(k_1 + \beta)/2} c_{J+1}(k_2)\big)^2}. \tag{1.5}$$
记 `\mu_{\rm allow} := \mu - \varepsilon_{\rm PW}(J) > \max(1, \lambda)`，则由 Weyl 单调性 `B(p) \succeq B_{\le J}(p) := \mathrm{diag}(\mu_{\rm allow} - 1,\, \mu_{\rm allow} - 1,\, \mu_{\rm allow} - \lambda) - K_{\le J}(p)`。进一步，在有限维子空间 `W_J := \mathrm{span}\{\alpha_2 Y_a\}_{d \le J} \oplus \mathrm{span}\{\alpha_1 Y_a\}_{d \le J} \oplus \mathrm{span}\{\alpha_C Y_a\}_{d \le J}` 的正交补上 `K_{\le J} = 0`，故 `B_{\le J}|_{W_J^\perp} \succ 0`。在基 `\{\alpha_r Y_a\}` 上，Gram 矩阵为精确 Hermitian 正定阵
$$(G_r(p))_{a,b} := \int_{S^3} \overline{Y_a(u)}\,Y_b(u)\,w_r(u; p)\,du \qquad (r \in \{2, 1, C\}), \tag{1.6}$$
而 `K_{\le J}` 的精确矩阵元为 `G_2 D_{21} G_1`、`G_2 D_{2C} G_C`、`G_1 D_{1C} G_C`（其中 `D_{21} = \mathrm{diag}((-1)^m c_d(\beta) e^{-i(2q)\theta_B}) \Pi_{\rm flip}`、`D_{2C} = \mathrm{diag}(c_d(k_1))`、`D_{1C} = \mathrm{diag}(c_d(k_2))`）。作可逆线性变换 `w_2 = \sqrt{\mu_{\rm allow} - 1}\,G_2 v_2`、`w_1 = \sqrt{\mu_{\rm allow} - 1}\,G_1 v_1`、`w_C = \sqrt{\mu_{\rm allow} - \lambda}\,G_C v_C` 后，`B_{\le J}|_{W_J}` 精确相合于：
$$\mathcal B_J(p) := \mathrm{diag}\big(G_2(p)^{-1},\, G_1(p)^{-1},\, G_C(p)^{-1}\big) - \mathcal D(p), \tag{1.7}$$
其中 `\mathcal D(p)` 为仅含精确解析 Bessel 系数 `s_{12} D_{21}, s_C D_{2C}, s_C D_{1C}` 的 `3R \times 3R` 块 Hermitian 矩阵（`s_{12} = (\mu_{\rm allow} - 1)^{-1}`、`s_C = \sqrt\lambda / \sqrt{(\mu_{\rm allow} - 1)(\mu_{\rm allow} - \lambda)}`）。

#### (C) 全局算子不等式 `G^{-1} \succeq 2 X^{-1} - X^{-1} G X^{-1}`、精确 4D `O(\delta^2)` 凸角认证与无启发式复积分误差

**定理 1.1（4D 连续盒零误差算子认证，`[T]`）**：对任意 4D 参数盒 `Q = [\beta_0, \beta_1] \times [k_{1L}, k_{1R}] \times [k_{2L}, k_{2R}] \times [\theta_L, \theta_R]`（中心 `p_0 = (\beta_c, k_{1c}, k_{2c}, \theta_c)`、半宽 `(\delta_\beta, \delta_1, \delta_2, \delta_\theta)`），任取正定 Cholesky 分解 `X_r = L_r L_r^* \succ 0`（取为数值求积中心 Gram 阵 `G_r^{\rm quad}(p_0)`）。
1. **全局矩阵不等式（1 行证明）**：对**任意**正定阵 `G, X \succ 0`，由 `(G^{-1/2} - G^{1/2} X^{-1})^*(G^{-1/2} - G^{1/2} X^{-1}) \succeq 0` 立得
   $$G^{-1} \;\succeq\; 2 X^{-1} - X^{-1} G X^{-1} \quad\Longrightarrow\quad L^* G(p)^{-1} L \;\succeq\; 2 I - L^{-1} G(p) (L^*)^{-1}. \tag{1.8}$$
2. **精确 4D 相对二阶余项（利用 `-(v')^\top D^2(\log Z_1) v' \le 0`）**：对任意点 `p \in Q` 与射线 `p(t) = p_0 + t(p - p_0)`（`t \in [0, 1]`），记 `\ell_r(u; t) := \log w_r(u; p(t))`。因 `Z_1(\|v\|)` 是对数凸函数（`(\log Z_1(\|v\|))'' = \mathrm{Var}_{\mu_v}(v'\cdot u) \ge 0`，即 `D^2(\log Z_1(\|v\|)) \succeq 0`），其负号贡献 `-(v')^\top D^2(\log Z_1) v' \le 0` 在求 `\ell_r''` 上界时严格非正而直接舍去！仅剩向量二阶导数 `\|v''\| \le v''_B := 2\delta_\beta \delta_\theta + \beta_1 \delta_\theta^2`（来自 `\beta(\cos\theta_B, \sin\theta_B)` 的弯曲），从而对一切 `u \in S^3, t \in [0, 1]` 成立逐点精确界：
   $$\frac{w_r(u; p) - w_r(u; p_0) - \nabla_p w_r(u; p_0)\cdot(p - p_0)}{w_r(u; p_0)} \;\le\; \eta_{\max}(Q) := \max_{r \in \{2,1,C\}} \frac{1}{2} e^{g'_r}\big(g''_r + (g'_r)^2\big), \tag{1.9}$$
   其中 `g'_2 = \delta_2 + g_1(k_{1R} + \beta_1)(\delta_1 + \delta_\beta + \beta_1 \delta_\theta)`、`g''_2 = g_1(k_{1R} + \beta_1) v''_B`（`g'_1, g''_1` 互换 `k_1, k_2`；`g'_C = \delta_\beta + \beta_1 \delta_\theta + g_1(k_{1R} + k_{2R})(\delta_1 + \delta_2)`、`g''_C = v''_B`）。
3. **解析 `D(p)` 精确二阶余项**：因 `c_d(r)` 幂级数全正，`c_d, c_d', c_d''` 均递增，故对 `\mathcal D(p)` 的二阶余项有精确逐模界 `r_{\beta, d} = \frac{1}{2}(c_d''(\beta_1)\delta_\beta^2 + 2 d c_d'(\beta_1)\delta_\beta\delta_\theta + d^2 c_d(\beta_1)\delta_\theta^2)`、`r_{k_r, d} = \frac{1}{2} c_d''(k_{rR})\delta_r^2`，其经 `L^*(\cdot)L` 共轭后的算子范数被显式 Frobenius 积 `\varepsilon_{D2}` 严格控制。
4. **无启发式复 Bernstein 椭圆求积误差**：在 `(x_1, s) \in [-1, 1]^2` 上取 Gauss–Chebyshev-II（`N_x` 点）`\times` Gauss–Legendre（`N_s` 点）乘积求积。对任意 `f(u) = \sum_{d \le J} v_a Y_a(u)`，`|f|^2` 关于 `(x_1, s)` 的偶/奇分解次数至多 `2J`，故以次数 `(K_x, K_s) = (2 N_x - 2J - 2,\, 2 N_s - 2J - 2)` 的切比雪夫多项式逼近光滑权 `w_r` 及 `\sum_i \delta_i \partial_i w_r` 时，多项式部分被求积**精确积分**且 `\|f\|_2^2 = \|v\|_2^2` 精确消去全部基维数 `R` 因子！在复椭圆 `E_{\rho_x} \times E_{\rho_s}`（`\rho_x = 2.30, \rho_s = 2.50`）上，利用复椭圆精确恒等式 `z = a_x\cos\phi + i b_x\sin\phi \implies \sqrt{1 - z^2} = -a_x\sin\phi + i b_x\cos\phi \implies |\mathrm{Re}(c_B z + s_B s\sqrt{1-z^2})| \le a_x` 及 Hadamard 积严格下界 `|Z_1(\sqrt{t})| = \prod_{m \ge 1}|1 + t/j_{1,m}^2| \ge 2 J_1(\sqrt{-\mathrm{Re}\,t})/\sqrt{-\mathrm{Re}\,t}`（`\mathrm{Re}\,t > -j_{1,1}^2 = -14.682`），配显式导数权倍数 `f_{Cx}, f_{Cs}, f_{Ux}, f_{Us}` 与最小权下界 `a_{\min}^2`，给出无启发式总求积误差 `\varepsilon_{\rm quad}`（满足 `\|L^{-1}((G(p_0) - X) + \sum_i (p_i - p_{0,i})(d_i G - d_i G^{\rm quad}))(L^*)^{-1}\|_{\rm op} + \eta_{\max}\|L^{-1}(G(p_0) - X)(L^*)^{-1}\|_{\rm op} \le \varepsilon_{\rm quad}`）。
5. **凸角正定充分条件**：令 `H_{\rm base} := I - L^* \mathcal D(p_0) L - (\eta_{\max} + \varepsilon_{D2} + \varepsilon_{\rm quad}) I`（在 `m = 0` 上加任意单秩正移位 `+ c_{\rm shift} u_0 u_0^*`），线性一阶项矩阵为 `M_i := -\delta_i L^{-1} d_i G^{\rm quad}(p_0)(L^*)^{-1} - \delta_i L^* d_i \mathcal D(p_0) L`（`i = 1,2,3,4`）。若在全部 `2^4 = 16` 个顶点 `s \in \{\pm 1\}^4`（或将其最小 1–4 项用严格算子范数上界 `\|M_i\|_2 \le \min(\|M_i\|_F, \|M_i\|_1)` 吸收进标量余量后的剩余顶点）处矩阵 `H_{\rm base} + \sum_{i=1}^4 s_i M_i` 均经 Cholesky 分解严格正定，则由仿射凸组合、Weyl 单调性与 Sylvester 惯性定理，不等式 (1.1) 对**一切 `p \in Q`** 严格成立！`Q.E.D.`

---

### 1.2 定理 1.2：精确 `B`-依赖四子空间 `s`-平移解耦与零误差连续二次包络 `A_{\rm quad}`（`[T]`）

记 `C = U_1 U_2` 与 `B = U_4 U_3` 夹角余弦为 `x := \cos\theta_B = \langle \hat A_1 \hat A_2, B\rangle \in [-1, 1]`（对 `B` 端对称地记 `y := \langle \hat A_4 \hat A_3, C\rangle \in [-1, 1]`）。

**定理 1.2（`B`-依赖解耦与连续二次包络 `A_{\rm quad}`，`[T]`）**：
设函数 `a_* : [-1, 1] \to (0, 1)` 为任意已知的可测下包络，满足对一切 `B \in S^3` 与一切 `(k_1, k_2) \in [0, 5\beta]^2`，在 2-链纤维 `(U_1, U_2)` 上成立 (1.1) 以 `a = a_*(x)`（对称地对 `(U_3, U_4)` 以 `b = a_*(y)`）。
1. **精确四子空间二次型与逐点单调性**：记 `u := E_B f \in L^2_0(B)`、`v := E_C f \in L^2_0(C)`（对任意 `f \in L^2_0(\pi_p)`）。则在 `H_p = H_{12} + H_{34}` 上，`\gamma(H_p) \ge \gamma` 成立的充分条件为对一切 `u \in L^2_0(B), v \in L^2_0(C)`：
   $$Q_{a_*, a_*}(u, v) := \mathbb E_{\pi_{C, B}}\!\left[\frac{a_*(y)\,u(B)^2 + a_*(x)\,v(C)^2 - 2\,u(B) v(C)}{1 - a_*(x)\,a_*(y)}\right] \;\ge\; 0. \tag{1.10}$$
   而且对任意逐点满足 `0 < \tilde a \le a < 1`、`0 < \tilde b \le b < 1` 的函数恒有 `\partial_a \big(\frac{b u^2 + a v^2 - 2 u v}{1 - a b}\big) = \frac{(v - b u)^2}{(1 - a b)^2} \ge 0`（关于 `b` 对称 `\ge 0`），故用任意分段常数严格下包络 `a_*(x)` 替换精确 `a_{\rm true}(x)` **严格保不等式方向**！
2. **逐点 `s`-平移精确解耦恒等式**：对任意标量参数 `s \in (0, 1)`，在 `(C, B)` 上逐点成立初等代数恒等式：
   $$\frac{b u^2 + a v^2 - 2 u v}{1 - a b} \;\ge\; D_u(a, b; s)\,u^2 + D_v(a, b; s)\,v^2 - \frac{2}{1 - s^2}\,u v, \tag{1.11}$$
   其中 `D_u(a, b; s) := \frac{b - \frac{|a b - s^2|}{1 - s^2}\sqrt{b/a}}{1 - a b}`、`D_v(a, b; s) := \frac{a - \frac{|a b - s^2|}{1 - s^2}\sqrt{a/b}}{1 - a b}`。由此立即把 `(k_1, k_2)` 与 `(k_3, k_4)` 精确分离：记
   $$A_*(s) := \inf_{\substack{\beta \in [\beta_L, \beta_R] \\ k_1, k_2 \in [0, 5\beta_R] \\ B \in S^3}} \mathbb E_{\pi_{C \mid B}}\!\big[f_{a_*(x)}(a_*(y); s)\big], \qquad f_{a_B}(a; s) := \frac{(1 - s^2) a - |a_B a - s^2|\sqrt{a / a_B}}{1 - a_B a}, \tag{1.12}$$
   若存在 `s \in (0, 1)` 使 **`A_*(s) > \rho_{CB}`**，则 `Q_{a_*, a_*}(u, v) \ge 0` 严格成立，从而 `\gamma_{\rm plaq}(\beta) \ge \gamma`！
3. **零误差连续二次包络 `A_{\rm quad}`**：若 `a_*(y)` 在 `K` 个角度分箱 `\{I_j\}_{j=1}^K`（`y \in [x_{{\rm lo}, j}, x_{{\rm hi}, j}]`）上取常值 `a_j`，对每个固定 `B` 所属箱 `j_B` 及任意参数 `(c_1, c_2) \in \mathbb R \times [0, \infty)`，令
   $$c_0(c_1, c_2; j_B) := \min_{1 \le j \le K}\Big(f_{a_{j_B}}(a_j; s) - \max_{y \in [x_{{\rm lo}, j}, x_{{\rm hi}, j}]}(c_1 y - c_2 y^2)\Big),$$
   则逐点恒有 `f_{a_{j_B}}(a_*(y); s) \ge c_0 + c_1 y - c_2 y^2`（`\forall y \in [-1, 1]`）！从而对任意方向 `v_2 \in S^3`（`y = v_2 \cdot C`），期望被纯 1–2 阶矩严格下界化：
   $$\mathbb E_{\pi_{C \mid B}}[f_{a_{j_B}}(a_*(y); s)] \;\ge\; c_0 - |c_1|\,\big\|\mathbb E_{\pi_{C \mid B}}[C]\big\|_{\mathbb R^4} - c_2\,\lambda_{\max}\!\big(\mathbb E_{\pi_{C \mid B}}[C C^\top]\big). \tag{1.13}$$
   将参数空间 `[\beta_L, \beta_R] \times [0, 5\beta_R]^2 \times [0, \pi]` 剖分为有限网格，在每个单元中心用 `16 \times 12` 乘积求积计算 `\mu_c = \|\mathbb E[C]\|` 与 `\lambda_c = \lambda_{\max}(\mathbb E[C C^\top])`（因被积函数 `Z_1(\sqrt{k_1^2 + k_2^2 + 2 k_1 k_2 x_1}) e^{\beta_c B\cdot C} \cdot \mathrm{poly}_{\le 2}` 为**整函数**，在 `\rho = 3.0` 上给出 `\varepsilon_{\rm mom} \le 4.90 \times 10^{-7}`），并配全变差振荡 `\mathrm{TV} \le \tanh(\frac{1}{4}\mathrm{osc}\,V)` 与自洽方差界 `\mathrm{Var}(C \cdot w) \le \lambda_{\max}(\mathbb E[C C^\top]) \le 0.40`（由 Popoviciu–Cauchy–Schwarz 给 `|\Delta \mu| \le \frac{1}{2}\sqrt{0.40}\,\mathrm{osc}\,V`），即得零离散误差连续下界 `A_{\rm quad}(s) \le A_*(s)`！

**完整证明**：
- **(1)** 记 `\alpha_1(B) := 1 + \tau_1(B) = \frac{1}{1 - a_*(x)}`、`\alpha_2(C) := 1 + \tau_2(C) = \frac{1}{1 - a_*(y)}`（`a_*(x) = \frac{\tau_1}{1+\tau_1}`）。在 `L^2(C, B)^\perp` 上与 `C2ATTACK-58` 定理 2.2(1) 相同得 `W_{12} + W_{34} \succeq I`。在 `L^2(C, B) \ominus \mathbf 1` 上，需证对任意 `f(C, B) \perp \mathbf 1` 有 `\mathbb E[\alpha_1(B)(f - E_B f)^2 + \alpha_2(C)(f - E_C f)^2] \ge \mathbb E[f^2]`。记 `u = E_B f, v = E_C f`，把 `f` 写成任意函数后对给定 `(u, v)` 逐点求二次函数 `\alpha_1(f - u)^2 + \alpha_2(f - v)^2 - f^2` 关于 `f \in \mathbb R` 的精确最小值！其二阶导数 `2(\alpha_1 + \alpha_2 - 1) > 0`，驻点 `f_* = \frac{\alpha_1 u + \alpha_2 v}{\alpha_1 + \alpha_2 - 1}`，代入驻点化简精确得最小值为：
  $$\frac{(\alpha_1 - 1) \alpha_2 v^2 + (\alpha_2 - 1) \alpha_1 u^2 - 2\alpha_1\alpha_2 u v}{\alpha_1 + \alpha_2 - 1} = \frac{b u^2 + a v^2 - 2 u v}{1 - a b}$$
  （其中 `a = (\alpha_1 - 1)/\alpha_1 = a_*(x)`、`b = (\alpha_2 - 1)/\alpha_2 = a_*(y)`）。对其关于 `a` 直接求偏导即得 `\frac{(v - b u)^2}{(1 - a b)^2} \ge 0`。
- **(2)** 直接作差：
  $$\frac{b u^2 + a v^2 - 2 u v}{1 - a b} - \Big(D_u u^2 + D_v v^2 - \frac{2}{1 - s^2} u v\Big) = \frac{|a b - s^2|}{(1 - a b)(1 - s^2)}\Big(\sqrt{\frac{b}{a}}\,u^2 + \sqrt{\frac{a}{b}}\,v^2\Big) + \frac{2(a b - s^2)}{(1 - a b)(1 - s^2)}\,u v \;\ge\; 0$$
  （由均值不等式 `\sqrt{b/a}\,u^2 + \sqrt{a/b}\,v^2 \ge 2|u v|` 逐点恒成立！）。在 `(C, B)` 上取期望并代入 `|\mathbb E[u v]| \le \rho_{CB}\|u\|_2\|v\|_2` 与 `D_u(a_B, a_C; s) = \frac{1}{1 - s^2} f_{a_B}(a_C; s)`，立得 `\mathbb E[\frac{1}{1-s^2}(A_*(s) u^2 + A_*(s) v^2 - 2\rho_{CB}\|u\|_2\|v\|_2)] \ge \frac{A_*(s) - \rho_{CB}}{1 - s^2}(\|u\|_2^2 + \|v\|_2^2) \ge 0`！
- **(3)** 凹二次函数 `c_1 y - c_2 y^2`（`c_2 \ge 0`）在闭区间 `[x_{{\rm lo}, j}, x_{{\rm hi}, j}]` 上的最大值精确在两端点与顶点的截断投影三者之一处取到，故 `c_0 + c_1 y - c_2 y^2 \le f_{a_{j_B}}(a_*(y); s)` 逐点成立；取条件期望并由 Cauchy–Schwarz `\mathbb E[v_2 \cdot C] \ge -\|\mathbb E[C]\|` 与 `\mathbb E[(v_2 \cdot C)^2] \le \lambda_{\max}(\mathbb E[C C^\top])` 得 (1.13)。对单元内势差 `\mathrm{osc}\,V \le \mathrm{osc}_k + 2(\delta_\beta + 2\beta_c\sin(\delta_\theta/2))`，全变差界 `\mathrm{TV}(\pi, \pi_0) \le \tanh(\frac{1}{4}\mathrm{osc}\,V)` 给出 `|\Delta\lambda_{\max}| \le \mathrm{TV}`（因 `0 \le (w\cdot C)^2 \le 1`），且沿线性插值测度 `\pi_t` 有 `|\frac{d}{dt}\mathbb E_{\pi_t}[w\cdot C]| = |\mathrm{Cov}_{\pi_t}(w\cdot C, \Delta V)| \le \sqrt{\mathrm{Var}_{\pi_t}(w\cdot C)}\cdot \frac{1}{2}\mathrm{osc}\,V`，自洽检查全盒 `\lambda_{\max} \le 0.40` 即得 `|\Delta \mu| \le \frac{1}{2}\sqrt{0.40}\,\mathrm{osc}\,V`！`Q.E.D.`

---

### 1.3 定理 1.3：混合 `B^4 + S^3`-IBP `S_{\rm ch}` 定理与精确 `(t_-, u)` 单调夹逼（`[T]`）

沿用 `C2ATTACK-58` §3.4 记号：在条件测度 `d\pi(u) = Z_0^{-1} e^{R(u_1)}\,d\mu_A(u)` 上（`A = \kappa_{\rm eff} e_1 + \beta B`, `R(x) = q(t_- + 2 u(1+x)) - \frac{1-x}{2} q(t_-) - \frac{1+x}{2} q(t_- + 4 u)`，其中 `t_- := (k_1 - k_2)^2`、`u := k_1 k_2`、`q(t) := \log Z_1(\sqrt t)`），我们要给出全方向弦度量敏感度 `S_{\rm ch}(\pi) := \sup_{\|F\|_{\rm Lip, ch} \le 1,\, \|v\|=1} |\mathrm{Cov}_\pi(F, v\cdot u)|` 的超紧上界（突破 `C2ATTACK-58` 纯 Jensen 界 `0.270`，压至 `\le 0.2580`！）。

**定理 1.3（混合 `B^4 + S^3`-IBP 与精确 `(t_-, u)` 单调夹逼，`[T]`）**：
1. **精确 3 行恒等式与负特征值消去**：记 `\hat w := Z_0^{-1} e^R`、`\delta := \hat w - 1`、`m_\pi := \mathbb E_\pi[u]`、`m_A := \mathbb E_{\mu_A}[u]`，以及中心化缺陷向量 `h(u) := \delta(u)(u - m_\pi) - (m_\pi - m_A) \in \mathbb R^4`（满足 `\mathbb E_{\mu_A}[h] = 0`）。对任意常数矩阵 `W = \mathrm{diag}(w_{11}, 0, 0, 0)`（`w_{11} \in [-1/2, 0]`，从而 `\|I + W\|_2 \equiv 1`！）与任意光滑向量场 `\phi : S^3 \to \mathbb R^4`（令 `r_v := v\cdot(h - W(u - m_A)) - (-L_A)(v\cdot \phi)`，其中 `L_A = \Delta_{S^3} + \nabla_{S^3}(A\cdot u)\cdot \nabla_{S^3}` 为 `\mu_A`-自伴 Langevin 生成元），对一切 `\|F\|_{\rm Lip, ch} \le 1` 与 `v \in S^3` 成立精确恒等式：
   $$\mathrm{Cov}_\pi(F, v\cdot u) = \mathrm{Cov}_{\mu_A}\big(F, (I + W) v\cdot u\big) + \mathbb E_{\mu_A}\big[\nabla_{S^3} F \cdot \nabla_{S^3}(v\cdot \phi)\big] + \mathrm{Cov}_{\mu_A}(F, r_v), \tag{1.14}$$
   由此立得（利用 `C2ATTACK-57` 定理 1.1 `|\mathrm{Cov}_{\mu_A}(F, \tilde v\cdot u)| \le \psi(\|A\|)\|\tilde v\|`、`|\nabla_{S^3} F| \le 1` 及 `C2ATTACK-58` 定理 2.4(1) 的 1 行 Barta 谱隙 `\lambda_1(\mu_A) \ge \lambda_{\rm cf}(\|A\|)`）：
   $$\boxed{\ S_{\rm ch}(\pi) \;\le\; \psi(\|A\|) + \sup_{\|v\|=1}\sqrt{\mathbb E_{\mu_A}\big[|\nabla_{S^3}(v\cdot \phi)|^2\big]} + \frac{1}{\sqrt{\lambda_{\rm cf}(\|A\|)}}\sup_{\|v\|=1}\sqrt{\mathbb E_{\mu_A}[r_v^2]}.\ } \tag{1.15}$$
2. **精确 2 行 `(t_-, u)` 单调夹逼与 `O(h^2)` 凹性网格误差**：将 `R` 视为 `(t_-, u; x)` 的函数（`t_- \ge 0, u \ge 0, x \in [-1, 1]`）。则对一切 `x \in [-1, 1]` 严格成立
   $$\frac{\partial R}{\partial t_-}(t_-, u; x) \;\le\; 0, \qquad \frac{\partial R}{\partial u}(t_-, u; x) \;\ge\; 0. \tag{1.16}$$
   故对任意参数盒 `[k_{1L}, k_{1R}] \times [k_{2L}, k_{2R}]`（诱导精确区间 `[t_{-,L}, t_{-,R}]` 与 `[u_L, u_R]`），定义单盒中心余项 `R_c(x) := \frac{1}{2}(R(t_{-,L}, u_R; x) + R(t_{-,R}, u_L; x))` 与半振荡 `\delta_R := \frac{1}{2}\sup_{x \in [-1,1]}(R(t_{-,L}, u_R; x) - R(t_{-,R}, u_L; x))`，则盒内一切点的真实余项满足 `|R(x) - R_c(x)| \le \delta_R`；而且在步长 `h` 的等距 `x`-网格上，由 `|R''(x)| = 4 u^2 |q''| \le u^2 / 48`（因 `q''(t) = -\sum_{m \ge 1}(t + j_{1,m}^2)^{-2} \in [-1/192, 0)`，精确值 `\sum j_{1,m}^{-4} = 1/192`！）立得网格离散最大误差 `\le \frac{h^2}{8}\cdot\frac{u_R^2}{48} = \frac{h^2 u_R^2}{384}`！
3. **连续 4D 盒传递与零启发式复求积误差**：在盒中心 `A_c, R_c` 上求解 3 次正交检验多项式 `\phi`（`\mathrm{span}\{x_1^a x_2^b : 1 \le a+b \le 3\}` 于 `(e_1, e_2)` 平面，`\mathrm{span}\{x_3 x_1^a x_2^b : 0 \le a+b \le 2\}` 于 `e_3, e_4` 垂直扇区，并显式断言 `\|c_1\|_1, \|c_2\|_1, \|c_3\|_1 \le 1.0`），将其固定用于整个盒 `Q`。由 `d\mu_A / d\mu_{A_c} \le e^{2\delta_A}`、`|\Delta(L_A \phi)| \le \delta_A |\nabla_{S^3}\phi|` 及 `|\hat w - \hat w_c| \le \varepsilon_\delta \hat w_c`（用精确中心振荡 `\mathrm{osc}(\hat w_c)\tanh(\delta_A/2)`），盒内全部点一致满足 (1.15) 的显式盒上界 `S_{\rm ub}(Q) + \varepsilon_q`。在 `N_x = 24, N_s = 14`（`\rho_x = 3.00, \rho_s = 7.00`）上：因 `2 k_{\max}^2(a_x - 1) = 10.83 < 14.0 < j_{1,1}^2 = 14.682`，Hadamard 积保证 `Z_1(\sqrt t)` 在 `E_{\rho_x}` 零点自由，故 `e^{R_c(z)}` 与 `e^{2 R_c(z)}` 均在 `E_{\rho_x}` 全纯；又因 `R_c(x_1)` 与 `s` 无关且 `|A_2| = \beta\sin\theta_B \le \beta_{\rm hi}`，全部被积函数关于 `s` 整；合并显式系数界 `C_{\rm poly}` 与 `\sqrt{\varepsilon_{\rm int}}` 传播得 `\varepsilon_q = 2.38 \times 10^{-5}`。

**完整证明**：
- **(1)** 展开 `\mathrm{Cov}_\pi(F, v\cdot u) = \mathbb E_{\mu_A}[F \cdot \hat w(v\cdot(u - m_\pi))]`（设 `\mathbb E_{\mu_A}[F] = 0`）。因 `\hat w(u - m_\pi) = (u - m_A) + \delta(u - m_\pi) - (m_\pi - m_A) = (u - m_A) + h(u)`，拆出 `W(u - m_A)` 并利用 `-L_A` 的 `S^3` 分部积分恒等式 `\mathbb E_{\mu_A}[F\cdot(-L_A)(v\cdot\phi)] = \mathbb E_{\mu_A}[\nabla_{S^3} F \cdot \nabla_{S^3}(v\cdot\phi)]`，立得 (1.14)。当 `w_{11} \in [-1/2, 0]` 时 `I + W = \mathrm{diag}(1 + w_{11}, 1, 1, 1)` 满足 `1 + w_{11} \in [1/2, 1]`，故 `\|I + W\|_2 \equiv 1`（负方向退化免费抵消 `u_1` 主共振而不放大 `\psi(\|A\|)`！）。由 Cauchy–Schwarz 与 Poincaré 不等式 `\|F\|_{L^2(\mu_A)} \le \lambda_{\rm cf}(\|A\|)^{-1/2}` 即证 (1.15)。
- **(2)** 直接求导：
  - `\partial_{t_-} R(t_-, u; x) = q'(t_- + 2 u(1+x)) - \frac{1-x}{2} q'(t_-) - \frac{1+x}{2} q'(t_- + 4 u)`。因 `q'''(t) = 2\sum_{m \ge 1}(t + j_{1,m}^2)^{-3} > 0`，故 `q'` 严格**凸**，由凸函数弦在弧上性质立得 `\partial_{t_-} R \le 0`！
  - `\partial_u R(t_-, u; x) = 2(1 + x)\big[q'(t_- + 2 u(1+x)) - q'(t_- + 4 u)\big]`。因 `q''(t) < 0`（`q'` 严格递减）且 `t_- + 2 u(1+x) \le t_- + 4 u`、`1 + x \ge 0`，立得 `\partial_u R \ge 0`！
  - 最后由 `q(t) = \sum_{m \ge 1} \log(1 + t/j_{1,m}^2)` 与 `Z_1(\sqrt t) = 1 + t/8 + t^2/192 + \dots \implies \log Z_1(\sqrt t) = t/8 - t^2/384 + \dots` 得 `|q''(t)| \le |q''(0)| = 1/192`，故 `0 \le -R''(x) = 4 u^2 |q''| \le u^2 / 48`；对凹函数在长度 `h` 的子区间 `[a, b]` 上，最大值超过两端点最大值不超过 `\frac{h^2}{8}\max(-R'') \le \frac{h^2 u_R^2}{384}`！`Q.E.D.`

---

### 1.4 定理 1.4：零离散误差连续 4D 区间主认证（无条件 `[T]` 窗推至 `\beta \le 0.5700` 与 `\beta \le 0.5400`）

由 [`research/c2attack/c2attack59_verify.py`](file:///d:/Dev/math/research/c2attack/c2attack59_verify.py)（`peak = 217 MB`、`146.88 s`、`verdict = OK / PASS`、`TOOL-FAIL = 0`）联合 `docs/C2ATTACK-58.md` 定理 1.1–1.2、2.1、2.5（覆盖 `(0, 0.5000]` 时间规范与 `(0, 0.4645]` 全 `O(4)`），首先经 Part 1A 认证：
$$\sup_{\substack{\beta \in [0.4645, 0.5700] \\ k_1, k_2 \in [0, 2.850],\, \theta_B \in [0, \pi]}} S_{\rm ch}(\beta; k_1, k_2, \theta_B) \;\le\; 0.2580 \qquad (\text{54,647 连续 4D 叶盒},\ \varepsilon_q = 2.38 \times 10^{-5},\ 35.59\ \mathrm{s}),$$
再由 Part 1B 与 Part 1C 在整个连续 4D 参数空间上无条件证得对**一切空间尺寸 `L \ge 3`** 与下表每一段的**一切 `\beta`**，4D 纯 `SU(2)` 转移矩阵基态谱测度严格满足 `\nu_{\beta, L}([0, m_0)) = 0`：

#### 表 1A：时间规范 Knabe–Glauber（`\forall L \ge 3`，合并 `C2ATTACK-58` 覆盖全连续窗 **`\beta \in (0, 0.5700]`**）

| 连续 `\beta` 区间 | 认证模式 | `A_{\rm quad}` vs `\beta_R \cdot 0.2580` | 全局谱隙 `\gamma_0 \ge` | 显式质量隙 `m_0 \ge` | 4D 叶盒数 / 耗时 | 相对 `CF407` / SZZ | 判 |
|---|---|---|---:|---:|---:|---:|---|
| `(0, 0.5000]` | `C2ATTACK-58` 定理 2.5 | — | `0.0040` | `1.31 \times 10^{-5}` | — | `4.500×` / `24.00×` | **`[T]` PASS** |
| `[0.5000, 0.5350]` | 1-bin 精确 PW 4D | `a_* = 0.13813 > 0.13803` | `0.0040` | **`1.31 \times 10^{-5}`** | `413` / `2.30 s` | `4.815×` / `25.68×` | **`[T]` PASS** |
| `[0.5350, 0.5500]` | 1-bin 精确 PW 4D | `a_* = 0.14200 > 0.14190` | `0.0032` | **`1.05 \times 10^{-5}`** | `821` / `6.27 s` | `4.950×` / `26.40×` | **`[T]` PASS** |
| **`[0.5500, 0.5700]`** | **10-bin `s`-平移 `A_{\rm quad}`** | **`0.14774 > 0.14706`**（`s=0.177`, `\varepsilon_{\rm mom}=4.90\times 10^{-7}`） | **`0.0016`** | **`5.26 \times 10^{-6}`** | `3,455` / `39.53 s` | **`5.130×` / `27.36×`** | **`[T]` PASS** |

#### 表 1B：零规范固定全 `O(4)` Knabe–Glauber（`\forall L \ge 3`，合并 `C2ATTACK-58` 覆盖全连续窗 **`\beta \in (0, 0.5400]`**）

| 连续 `\beta` 区间 | 认证模式 | `A_{\rm quad}` vs `\beta_R \cdot 0.2580` | 全局谱隙 `\gamma_0 \ge` | 显式质量隙 `m_0 \ge` | 4D 叶盒数 / 耗时 | 相对 `CF407` / SZZ | 判 |
|---|---|---|---:|---:|---:|---:|---|
| `(0, 0.4645]` | `C2ATTACK-58` 定理 2.5 | — | `0.0003` | `7.66 \times 10^{-7}` | — | `4.181×` / `22.30×` | **`[T]` PASS** |
| `[0.4645, 0.5000]` | 1-bin 精确 PW 4D | `a_* = 0.12910 > 0.12900` | `0.0060` | **`1.53 \times 10^{-5}`** | `463` / `2.38 s` | `4.500×` / `24.00×` | **`[T]` PASS** |
| `[0.5000, 0.5150]` | 1-bin 精确 PW 4D | `a_* = 0.13297 > 0.13287` | `0.0036` | **`9.20 \times 10^{-6}`** | `780` / `6.23 s` | `4.635×` / `24.72×` | **`[T]` PASS** |
| `[0.5150, 0.5310]` | 10-bin `s`-平移 `A_{\rm quad}` | **`0.14015 > 0.13700`**（`s=0.170`, `\varepsilon_{\rm mom}=3.32\times 10^{-7}`） | `0.0030` | **`7.66 \times 10^{-6}`** | `2,596` / `18.74 s` | `4.779×` / `25.49×` | **`[T]` PASS** |
| **`[0.5310, 0.5400]`** | **10-bin `s`-平移 `A_{\rm quad}`** | **`0.13964 > 0.13932`**（`s=0.168`, `\varepsilon_{\rm mom}=3.67\times 10^{-7}`） | **`0.0018`** | **`4.60 \times 10^{-6}`** | `3,084` / `32.37 s` | **`4.860×` / `25.92×`** | **`[T]` PASS** |

---

## §2 轨 B：突破单 plaquette `0.6793` 天花板的多 plaquette 与 `\mathcal H_{\rm GI}` 结构定理（定理 2.1–2.3，`[T]`）

单 plaquette Knabe 阈值 `6\gamma_{\rm plaq} > 5` 在 4D 纯 `SU(2)` 处受限于单张孤立 plaquette 无外场谱隙 `\gamma_{\rm plaq}(A=0) = 1 - u_2(\beta) > 5/6`（精确临界点 `\beta \approx 0.6793`）。要继续推平柱 2 剩余中窗 `(0.5700, \beta_0]` 乃至直插 `\beta > 0.80–1.0+`，必须在算子层面超越单 plaquette 块，并商去大 `\beta` 下的局部规范零模。本节证出三条严格的 `[T]` 结构定理。

### 2.1 定理 2.1：4D `k`-超立方体 `\mathcal H_{\rm GI}` Knabe 算子定理（`[T]`）

记 `\mathcal H_{\rm GI} \subset L^2(\mu)` 为全部局部规范不变函数构成的闭子空间。因全格 Glauber 投影 `P_e = I - E_e` 与全部顶点规范变换 `U_{x,\mu} \mapsto g_x U_{x,\mu} g_{x+\hat\mu}^{-1}` 对易，故全局哈密顿量 `H^{\rm full} = \sum_e P_e` 严格保持 `\mathcal H_{\rm GI}` 不变；而且 `C2ATTACK-58` 定理 1.2 中，一切规范不变观测量 `M_f \Omega, M_g \Omega \in \mathcal H_{\rm GI}`，故指数聚簇与 `\nu_{\beta, L}([0, m_0(\gamma_0))) = 0` **仅需全局谱隙在物理子空间 `\mathcal H_{\rm GI}` 上成立**：`\gamma(H^{\rm full}|_{\mathcal H_{\rm GI}}) \ge \gamma_0 > 0`！

对任意整数 `k \ge 1` 及全 `O(4)` 周期环面 `T^3_L \times S^1_{2T}`（满足 `L, 2T \ge k + 2`），记 `Q_k(x) := x + \{0, \dots, k\}^4` 上全部 `4 k (k+1)^3` 条链构成的 `k`-超立方体块，定义局域哈密顿量 `H_{Q_k(x)} := \sum_{e \in Q_k(x)} P_e`，并记 `\gamma_{\rm GI}(H_{Q_k}(\beta))` 为其在固定外部链 `U_{E \setminus Q_k}` 且商去 `Q_k` 全部 `(k-1)^4` 个内顶点规范对称性后的最坏局域谱隙（`k = 1` 时无内顶点，`\gamma_{\rm GI} = \gamma`）。

**定理 2.1（4D `k`-超立方体 `\mathcal H_{\rm GI}` Knabe 不等式，`[T]`）**：对一切 `k \ge 1`、`\beta > 0` 及 `L, 2T \ge k + 2`，在 `\mathcal H_{\rm GI}` 上算子序成立：
$$\sum_{x} H_{Q_k(x)}^2 \;\preceq\; k^2(k+1)^2 (H^{\rm full})^2 + k(k+1)^2 H^{\rm full} \quad\Longrightarrow\quad \boxed{\ \gamma\big(H^{\rm full}\big|_{\mathcal H_{\rm GI}}\big) \;\ge\; \frac{k + 1}{k}\,\gamma_{\rm GI}\big(H_{Q_k}(\beta)\big) - \frac{1}{k}.\ } \tag{2.1}$$

**证明**：每条链 `e` 恰属于 `k(k+1)^3` 个平移块 `Q_k(x)`；当 `L, 2T \ge k + 2` 时，任意两条共属同一 plaquette 的相邻链 `e \sim e'`（占据跨度至多 `1 \times 1`）恰共属于 `k^2(k+1)^2` 个块 `Q_k(x)`（方向垂直于 plaquette 的两坐标各有 `k+1` 种偏移，plaquette 平面内两坐标各有 `k` 种偏移；`c2attack59_verify.py` `2C` 在 `T^4_3, k = 1` 上遍历全 324 条链验证 `\deg = 8 = 1 \cdot 2^3`、`\mathrm{mult} = 4 = 1^2 \cdot 2^2` 精确无误）。对全部非相邻对 `e \not\sim e'`，`P_e P_{e'} \ge 0` 在 `\sum_x H_{Q_k(x)}^2` 中出现次数至多 `k^2(k+1)^2` 次，故
$$\sum_x H_{Q_k(x)}^2 \preceq k^2(k+1)^2\Big((H^{\rm full})^2 - H^{\rm full}\Big) + k(k+1)^3 H^{\rm full} = k^2(k+1)^2 (H^{\rm full})^2 + k(k+1)^2 H^{\rm full}.$$
另一方面，对每个块 `Q_k(x)`，任意 `\psi \in \mathcal H_{\rm GI}` 限制到块内链上仍满足全部内顶点规范不变性，故在固定外链的每条纤维上 `H_{Q_k(x)}^2|_{\mathcal H_{\rm GI}} \succeq \gamma_{\rm GI}(H_{Q_k}) H_{Q_k(x)}|_{\mathcal H_{\rm GI}}`。求和得 `\sum_x H_{Q_k(x)}^2|_{\mathcal H_{\rm GI}} \succeq k(k+1)^3 \gamma_{\rm GI}(H_{Q_k}) H^{\rm full}|_{\mathcal H_{\rm GI}}`，消去公因子 `k^2(k+1)^2` 即证 (2.1)。`Q.E.D.`

> **无质量自由场 `Q_k` 酸测校验（`c2attack59_verify.py` `2D`）**：对 4D 无质量自由标量场，边长 `k` 的超立方体（Dirichlet 边界）精确最低 Glauber 特征值为 `\gamma_{\rm free}(Q_k) = \frac{1}{4}\big(1 - \cos\frac{\pi}{k+1}\big) = \Theta(k^{-2})`；对一切 `k \ge 1` 严格满足 `\gamma_{\rm free}(Q_k) < \frac{1}{k+1}`（故 (2.1) 右端恒 `< 0`，绝不对无质量自由场产生假阳性！）。

---

### 2.2 定理 2.2：8-链时空圆柱块零额外边界补项 Knabe 定理（`[T]`）

在时间规范自由时间边界 `T^3_L \times \{0, \dots, T-1\}`（`L \ge 3, T \ge 2`）上，对每张空间 plaquette `p_s` 与每个时间层间隔 `[t, t+1]`（`0 \le t \le T - 2`），定义 **8-链时空圆柱块** `B_{p_s, t} := p_s(t) \cup p_s(t+1)`（恰含 8 条空间链、2 张空间 plaquette 与 4 张 2-链时间 plaquette），记其局域哈密顿量为 `H_{B_{p_s, t}} := \sum_{e \in B_{p_s, t}} P_e`，其固定外部链（`\|A_r\| \le 4\beta`，而非 `5\beta`！）下的最坏谱隙为 `\gamma_{\rm cyl8}(\beta)`。

**定理 2.2（8-链时空圆柱块精确 Knabe 不等式，`[T]`）**：对一切 `L \ge 3, T \ge 2` 与一切 `\beta > 0`，算子序下**无需任何额外边界单链 `P_e^2` 项**即精确成立：
$$4 H_{L,T}^2 \;\succeq\; \sum_{p_s, t} H_{B_{p_s, t}}^2 + 2\sum_{p_s \text{ 内部}} H_{p_s}^2 + 3\sum_{p_s \subset \partial} H_{p_s}^2 - 12 H_{L,T} \quad\Longrightarrow\quad \boxed{\ \gamma(H_{L,T}) \;\ge\; 2\,\gamma_{\rm cyl8}(\beta) + 2\,\gamma_{\rm plaq}(\beta) - 3.\ } \tag{2.2}$$

**证明**：逐类计数（已由 `c2attack59_verify.py` `2C` 在 `T^3_3 \times \{0,1,2,3\}` 全部 `243` 个圆柱上精确核验 `diag = 16, mult = 4`）：
- **每对内部空间相邻链**：属于 `2` 个时空圆柱 + 权 `2` 的所在空间 plaquette `\implies` 重数 `2 + 2 = 4`；
- **每对边界空间相邻链（`t = 0, T-1`）**：属于 `1` 个时空圆柱 + 权 `3` 的所在边界空间 plaquette `\implies` 重数 `1 + 3 = 4`；
- **每对时间相邻链 `\{e(t), e(t+1)\}`**：恰共属于 `4` 个时空圆柱（包含空间链 `e` 的 4 张空间 plaquette）`\implies` 重数 `4`；
- **每条内部链对角重数**：属 `8` 个圆柱（每张空间 plaquette 上/下各 1 个）+ 权 `2` 的 `4` 张空间 plaquette `\implies 8 + 2 \times 4 = 16`；
- **每条边界链对角重数**：属 `4` 个圆柱 + 权 `3` 的 `4` 张边界空间 plaquette `\implies 4 + 3 \times 4 = 16`（**精确等于 16，零额外边界 `P_e^2` 项！**）。
因非相邻对 `P_e P_{e'} \ge 0` 在左端重数 `\le 4`，相减即得 `4 H^2 + 12 H \succeq \sum H_{B_{p_s, t}}^2 + 2\sum_{\rm int} H_{p_s}^2 + 3\sum_{\partial} H_{p_s}^2`。再由每条内部链分摊 `8\gamma_{\rm cyl8} + 8\gamma_{\rm plaq}`、每条边界链分摊 `4\gamma_{\rm cyl8} + 12\gamma_{\rm plaq} \ge 8\gamma_{\rm cyl8} + 8\gamma_{\rm plaq}`（因 `\gamma_{\rm plaq} \ge \gamma_{\rm cyl8}`，单张空间 plaquette 为圆柱子块且含更少相互作用；或直接取 `\min(2\gamma_{\rm cyl8} + 2\gamma_{\rm plaq}, \gamma_{\rm cyl8} + 3\gamma_{\rm plaq}) = 2\gamma_{\rm cyl8} + 2\gamma_{\rm plaq}`），除以 4 即证 (2.2)！`Q.E.D.`

> **超越单 plaquette 门槛的实证（`c2attack59_verify.py` `2C`）**：(2.2) 将所需平均局域谱隙从单 plaquette 的 `5/6 = 0.8333` 压低至 **`3/4 = 0.7500`**！在 4D `Z_2` 格点规范理论 `\beta = 0.27` 上，单 plaquette Knabe 已严格失效（`2\gamma_{\rm 2link} + 4\gamma_{\rm plaq} - 5 = -0.0900 < 0`），而定理 2.2 的 8-链时空圆柱块仍给出严格正全局谱隙（`2\gamma_{\rm cyl8} + 2\gamma_{\rm plaq} - 3 = +0.0481 > 0`）！

---

### 2.3 定理 2.3：4D 8-链内顶点星 `S(v_0)` 精确 `K_{2,2,2,2}` 谱与凸顶点星块无伪规范隧穿定理（`[T]`）

对 4D 格点上任意顶点 `v_0 \in \mathbb Z^4`，记其 **8-链顶点星** `S(v_0) := \{e = (v_0, \pm\hat\mu) : \mu = 0,1,2,3\}`。固定全部外部链（外链给出每个 `(e, e')` 坐标平面 plaquette 的 staple 场，共 `\binom{8}{2} - 4 = 24` 张 plaquette，恰构成完全四部图 `K_{2,2,2,2}` 的全部 24 条边！）。记 `\mathcal H_{\rm GI}^{(v_0)}` 为在 `v_0` 处规范不变（`U_e \mapsto g U_e, \forall e \in S(v_0)`）的函数子空间。

**定理 2.3（顶点星精确高斯谱、4D `Z_2` 谱隙恢复与凸顶点星块无伪规范隧穿，`[T]`）**：
1. **弱耦合精确 `K_{2,2,2,2}` 高斯谱**：在弱耦合高斯极限（`\beta \to \infty` 围绕平坦背景，每条链向外定向为代数变量 `\phi_e \in \mathfrak{su}(2)`，每张 plaquette 给出 `(\phi_e - \phi_{e'})^2`）下，顶点星 8-链 Glauber 哈密顿量 `H_{S(v_0)}` 在单粒子线性模态空间 `\mathbb R^8` 上精确等于完全四部图 `K_{2,2,2,2}` 的归一化图拉普拉斯算子：
   $$H_{S(v_0)}^{\rm Gauss} = I_8 - \frac{1}{6}\,A(K_{2,2,2,2}), \qquad \mathrm{Spec}\big(H_{S(v_0)}^{\rm Gauss}\big) = \Big\{0\ (\times 1,\ \text{纯规范模 } \mathbf 1),\; 1\ (\times 4),\; \frac{4}{3}\ (\times 3)\Big\}. \tag{2.3}$$
   因此在商去内顶点规范零模的物理子空间 `\mathcal H_{\rm GI}^{(v_0)}` 上，**甚至在 `\beta \to \infty` 极限下，局域谱隙仍严格保持 `\gamma_{\rm GI}(H_{S(v_0)}^{\rm Gauss}) = 1`（而非 `0`！）**。
2. **4D `Z_2` 非微扰验证（`c2attack59_verify.py` `2D`）**：在 4D `Z_2` 顶点星 `S(v_0)` 上（`\beta = 0.80`），全空间谱隙因内顶点规范翻转双阱隧穿而指数坍缩至 `\gamma_{\rm full} = 1.21 \times 10^{-7}`，而限制至 `\mathcal H_{\rm GI}^{(v_0)}` 后局域谱隙跃升至 **`\gamma_{\rm GI} = 0.98750`**（恢复 **`8.18 \times 10^6\times`**！）。
3. **凸顶点星块无伪规范隧穿引理（为 `C2ATTACK-60` 铺路）**：对 `\mathbb Z^4` 上任意有限凸整数盒 `S = \prod_{\mu=0}^3 [0, k_\mu - 1]`（`k_\mu \ge 1`），定义其**凸顶点星块** `B(S) := \bigcup_{v \in S} S(v)`。则：
   - 全部内顶点 `v \in S` 均为 `B(S)` 的精确内规范对称群 `G^{|S|}`，在 `\mathcal H_{\rm GI}^{(S)}` 中被完全商去；
   - 任意外部边界顶点 `w \notin S` 至多与 `B(S)` 中**1 条链**相连（若 `w` 连向 `S` 中两个不同顶点 `v_1 \ne v_2`，则 `w` 位于 `v_1, v_2` 在某两方向的一步交角，违背轴平行盒 `S` 的凸性！）。
   故 `B(S)` 在 `\mathcal H_{\rm GI}^{(S)}` 上对一切 `k_\mu \ge 1` 与一切 `\beta > 0` **彻底消灭全部外角伪规范隧穿零模**！

**证明**：(1) 对 `K_{2,2,2,2}` 的四个对偶对 `\{2\mu, 2\mu+1\}`（`\mu = 0,1,2,3`）：① `\mathbf 1 = (1,\dots,1)` 满足 `A\mathbf 1 = 6\mathbf 1 \implies H\mathbf 1 = 0`（对应 `v_0` 处纯规范模）；② 四个反对称向量 `e_{2\mu} - e_{2\mu+1}`（`\mu = 0,1,2,3`）满足 `A(e_{2\mu} - e_{2\mu+1}) = 0 \implies H = 1`（4 重）；③ 三个轴间对比向量 `(e_0+e_1) - (e_{2\nu}+e_{2\nu+1})`（`\nu = 1,2,3`）满足 `A v = -2 v \implies H v = (1 + 2/6) v = \frac{4}{3} v`（3 重）。总维数 `1 + 4 + 3 = 8`，谱完全确定。 (3) 设 `w \notin S` 通过两条链 `(w, v_1), (w, v_2)` 均连向 `S`（`v_1 \ne v_2 \in S`）。因轴平行盒 `S` 中相邻点仅差单坐标 `\pm 1`，故 `w` 至多在唯一某坐标 `\mu_0` 落在 `[0, k_{\mu_0}-1]` 之外（若有两个坐标超出，则 `w` 距 `S` 曼哈顿距离 `\ge 2`，与任何 `v \in S` 无连边！）。既然 `w` 仅在唯一坐标 `\mu_0` 上离 `S` 差 `1`（如 `w_{\mu_0} = -1` 或 `k_{\mu_0}`），则唯一相邻的 `S` 内顶点就是将其 `\mu_0` 坐标移回 `0` 或 `k_{\mu_0}-1` 的那一个点，故 `v_1 = v_2`，矛盾！`Q.E.D.`

---

## §3 `docs/AUDIT-NEWMECH-ACID-TEST.md` 完整验收审计（§1–§5 逐条对盘）

### 3.1 七项最低规格自检（§1）
1. **量词**：`\forall \beta \in (0, 0.5700]\ \exists m_0(\beta) > 0\ \forall L \ge 3: \nu_{\beta, L}([0, m_0(\beta))) = 0`（时间规范，`m_0` 严格不依赖 `L`；零规范固定全 `O(4)` 版覆盖 `\beta \in (0, 0.5400]`、`\forall L \ge 3`）。
2. **与 C-2 的桥**：`C2ATTACK-58` 定理 1.1–1.2 + 本文件定理 1.1–1.4 + `docs/NOTE-gap-clustering-reduction.md` 定理 1 直接给 `\nu_{\beta, L}([0, m_0)) = 0`，不经 `b_0^2 < a_0 \lambda` 半证书算术（符合 §4.2 形状例外）。
3. **证明引擎命名**：定理 1.1（Peter–Weyl Gram + Sylvester 惯性 + 全局 `G^{-1} \succeq 2 X^{-1} - X^{-1} G X^{-1}` + 复 Bernstein 椭圆误差）、定理 1.2（四子空间二次型 + `s`-平移解耦 + 连续二次包络 `A_{\rm quad}`）、定理 1.3（混合 `B^4 + S^3`-IBP + `(t_-, u)` 单调夹逼）、定理 2.1–2.3（`Q_k` / `cyl8` / `S(v_0)`）全部在本文件给出完整自洽证明；仓内前置仅引用已证 `[T]` 的 `docs/C2ATTACK-58.md` 定理 1.1–1.2、2.1、2.4(1)、2.5，`docs/C2ATTACK-57.md` 定理 1.1，`docs/C2ATTACK-56.md` 引理 1.2，`docs/C2ATTACK-54.md` 引理 1.1，`docs/C2ATTACK-53.md` 定理 1.3(2) 与 `docs/NOTE-gap-clustering-reduction.md` 定理 1。
4. **禁区自检（§3）**：逐条声明未重入——非矩型/求和规则；非 FKG/单调耦合；无全局 Holley–Stroock；非区域条件 Poincaré 循环；非单点条件 Poincaré；非 `e^{24\beta}`；非 Polchinski；非一步 `W_2` 点态收缩；非乘积核/Temple–Kato；非广延杀；非筛子 D；非筛子 R 唯一幂级数截断。
5. **窗口**：`\beta \in (0, 0.5700]`（时间规范）及 `(0, 0.5400]`（零规范固定全 `O(4)`），`L \ge 3`，mod 规范等价与时间平移。
6. **四模型 + 正控 + 乘积测试 + `Q_k` 无质量自由场酸测（§2）与反例族 R1–R5（§5）**：见下表。
7. **独立验证路（§1.7 / `AGENTS.md` §2.1）**：① `c2attack59_verify.py` Part 2A–2B 对全部核心模块做独立数值验证（独立 Nyström 核求解在 `\theta_B = \pi` 与 `1.13\ \mathrm{rad}` 双向对齐 PW Gram 至 `\pm 5 \times 10^{-4}`；直接 3D 核积分验证 `M_{\rm pw} = G D G` 至 `10^{-10}`；200 组随机 PD 算子与 5000 组随机 `s`-平移与 200 组随机 `(t_-, u)` 单调性）；② 在 `(0, 0.5000]`（时间规范）与 `(0, 0.4645]`（全 `O(4)`）与 `docs/C2ATTACK-58.md` 纯闭式零求积路线完全重叠一致；③ 零规范固定全 `O(4)` 路线独立证得 `(0.5000, 0.5400]`，交叉印证时间规范路线。

### 3.2 四模型酸测 + 正控 + 乘积测试 + 轨 B `Q_k` 酸测（§2）

| 模型 | 已知物理事实 | 本机制读数（轨 A + 轨 B） | 判 |
|---|---|---|---|
| **4D 无质量自由场** | `m = 0` | 全局 `\gamma(H_L) \sim \frac{\pi^2}{2 L^2} \to 0`；轨 B `Q_k` 块 `\gamma_{\rm free}(Q_k) = \frac{1}{4}(1 - \cos\frac{\pi}{k+1}) < \frac{1}{k+1}`（`\forall k \ge 1`） | **判据失败（正确）** |
| **M6（谐振子 `\otimes` 自由模）** | `m = 0` | 自由模分支 `\gamma(H_{M6}) = 0` | **判据失败（正确）** |
| **正控：有质量自由场（`M > 0`）** | `m > 0` | `d = 4, M = 1 \implies \gamma(H_L) = 1/9` 严格 `L`-一致正 | **判据通过（正确）** |
| **2D `SU(2)` YM** | `m = -\ln u_2(\beta) > 0` | `\gamma(H_L) \ge 1 - \beta/2 > 0` 严格 `L`-一致 | **判据通过（正确）** |
| **单 plaquette** | `m > 0` | `\gamma(H_p) = 1 - u_2(\beta) > 0`（`\forall \beta > 0`） | **判据通过（正确）** |
| **乘积模型 `T = \otimes_{l=1}^L k_l`（§2.1）** | 精确 `L`-一致 | `\gamma(H_L) = 1` 严格 `L`-一致（无广延杀） | **判据通过（正确）** |

### 3.3 区域胶合闸 G1–G4（§3.5）与反例族 R1–R5（§5）
- **G1–G4 非循环闸**：本证明每步仅用 `(K)` 显式 Bessel / Peter–Weyl / 复 Bernstein 椭圆核界、`(C)` `mult = 1` / `mult = 4` 精确组合计数、`(B)` 单 plaquette 局域纤维谱隙、`(S)` Sylvester 惯性定理 / Weyl 单调性 / Cauchy–Schwarz / Popoviciu / 散度定理与 `S^3` 分部积分；依赖表严格无环，无任何隙/谱/条件 Poincaré 黑箱输入。
- **R1–R5 反例族**：R1 (`\nu^{(N)}`)、R2 (`\nu_{\rm sharp}`) 与 R3（紧 `U(1)` 库仑相 `\gamma \sim L^{-2} \to 0`）均不满足 `\gamma_0 > 0`；R4（乘积模型）精确给 `\gamma = 1`；R5（平坦 / toron 外场 `k_r = 5\beta`）已在 4D 连续盒 `[0, 5\beta_R]^2 \times [0, \pi]` 上由定理 1.1–1.3 全覆盖证毕。

---

## §4 诚实剩余 `[U]` 边界与 `C2ATTACK-60`（第 429 轮）破天花板计划

- **本轮新增 `[T]`**：
  1. 发明并完备证出 **无限维 Peter–Weyl 精确 Gram 算子降维（定理 1.1）**、**精确 `B`-依赖四子空间 `s`-平移解耦与连续二次包络 `A_{\rm quad}`（定理 1.2）**、**混合 `B^4 + S^3`-IBP `S_{\rm ch}` 与精确 `(t_-, u)` 单调夹逼（定理 1.3）**；
  2. 将 4D 纯 `SU(2)` 格点 Yang–Mills 理论的无条件 `[T]` `L`-一致质量隙窗口推进至：
     - **时间规范（`\forall L \ge 3`）**：**`\beta \in (0, 0.5700]`**（**`5.130×` `CF407`**、**`27.36×` SZZ**，较 `C2ATTACK-58` 再扩 `+0.0700`）；
     - **零规范固定全 `O(4)`（`\forall L \ge 3`）**：**`\beta \in (0, 0.5400]`**（**`4.860×` `CF407`**、**`25.92×` SZZ**、**`2.806×` `C2ATTACK-53`**，较 `C2ATTACK-58` 再扩 `+0.0755`）；
  3. 证出轨 B 三条结构定理（定理 2.1 `k`-超立方体 `\mathcal H_{\rm GI}` Knabe、定理 2.2 8-链时空圆柱零边界项 Knabe、定理 2.3 `K_{2,2,2,2}` 顶点星精确谱与凸顶点星块无伪规范隧穿）。
- **诚实未证 `[U]`（不美化）**：
  - 柱 2 剩余紧致中窗 **`(0.5700, \beta_0]`** 仍为 **`[U]`**；
  - 柱 1 单步非高斯聚束积分及多尺度大场 `R`-操作迭代直至 `\beta_0 = O(1)` 仍为 **`[U]`**；
  - 全 `\beta` C-2、C-3b、非平凡性上界 `(SW_{\rm sc})`、Clay 仍为 **`[U]`**。
- **下一手（第 429 轮 · `C2ATTACK-60`）直击单 plaquette `0.6793` 天花板之上**：
  1. **主攻路线 1（8-链时空圆柱块定理 2.2 的 4D `SU(2)` 精确局域谱隙认证）**：直接对 `B_{p_s, t}` 的 8-链时空圆柱应用精确 2-块（上下两张 4-链空间 plaquette 经 4 条时间键耦合）或 4-块解耦，突破单 plaquette `0.6793` 上限，剑指 `\beta > 0.70–0.85+`！
  2. **主攻路线 2（凸顶点星块 `B(S)` 在 `\mathcal H_{\rm GI}^{(S)}` 上的 Knabe 组合律与非阿贝尔 `SU(2)` 谱隙）**：建立覆盖全 4D 环面的凸顶点星块 `B(S)` 重叠 Knabe 恒等式，结合定理 2.3 的零伪规范隧穿性质，在 `\mathcal H_{\rm GI}` 内向大 `\beta`（`\beta \ge 1.0+`）发起真正意义上的非微扰推进！
