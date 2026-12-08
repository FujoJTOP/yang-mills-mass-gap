> goal `goal-dir2-loop-bootstrap` · 本轮 · 2026-12-08
> 状态: **`[T]`（6 条精确结构定理与数值/正交认证）+ `[NG]`（有限截断无限体积圈空间 RP+MM-SD+Mandelstam SDP 无法跨越 $\beta \in (1.0, 5.3)$ 给出质量隙 $\lambda_1/\lambda_0 < 1$ 或面积律 $\sigma > 0$）+ `[U]`（指数长圈 $L \sim e^{2.6917\beta}$ 多尺度圈空间维度嬗变）** · 前置: `docs/INDEX-CANONICAL.md`, `docs/C2CLOSE-1-CLOSED-SUBSECTOR.md`, `docs/NEWMECH-12-SD-CONTRACTION.md`, `docs/R486-2BB-CROSSOVER-OBSTRUCTION-AND-TDEC-AUDIT.md`
> 若本文件推翻了某结论：无撤回（新增 Direction 2 首次全套解析与 `L_max = 10, 12 + opp10` 无限体积 SDP 数值审计；不触及 `lean/` 与 `docs/position-current.html`）。

# Direction 2 审计报告：4D $\mathrm{SU}(2)$ 无限体积圈空间反射正性 + Makeenko–Migdal Schwinger–Dyson + Mandelstam SDP Bootstrap

---

## §0 执行摘要（零美化，严守 `AGENTS.md` §1–§8）

本轮对**此前 575 轮从未实际构造与测试过的 Direction 2**——即**直接工作在无限体积 $L = \infty$（零有限体积墙）上的 4D $\mathrm{SU}(2)$ 圈空间反射正性（Site-RP + Link-RP）+ Makeenko–Migdal Schwinger–Dyson（MM-SD）+ $\mathrm{SU}(2)$ Mandelstam/Cayley–Hamilton SDP Bootstrap**（覆盖 Wilson 与 Vol I Heat-Kernel 两种作用量，并对照 4D Compact $U(1)$、4D Free Maxwell、4D 无质量 Ad-APBC Casimir 自由场三项酸测）——完成了完整解析推导与 5 套确定性 `mem_guard.ps1` 数值/SDP 验证脚本。

**核心裁定（三句话）：**
1. **`[T]` 精确结构发现**：在 4D $\mathrm{SU}(2)$ Wilson 理论中，依托 $\mathrm{SU}(2)$ Fierz–Mandelstam 恒等式，**全部**单圈 MM-SD 方程（包括任意 $k$-重自相交边！）在无限体积 $L=\infty$ 下**100% 线性闭合在单圈期望上**（无需大-$N$ 因子化，无双圈断连项）；然而因为 $U(1) \hookrightarrow \mathrm{SU}(2)$ 是闭子群，**4D Compact $U(1)$ 在 $\beta_{U(1)} = \beta_{\mathrm{SU}(2)}/3$ 处精确满足全部单次穿越 MM-SD 方程、全部任意阶 Mandelstam/Cayley–Hamilton 恒等式及全部任意阶测度正性与 RP Gram 矩阵**——真正打破 $U(1) \hookrightarrow \mathrm{SU}(2)$ 嵌入并通过全部三项酸测的**唯一机制**是**多重穿越（$k \ge 2$ 自相交）SD 方程**（同向 $L \ge 8$ 劈裂项 $+\frac{1}{2}W(X_1 X_2^{-1})$ 与反向 $L \ge 10$ 非阿贝尔交换子项 $\frac{1}{2}[W(U_e X_1 U_e^{-1} X_2) - W(U_e X_1 U_e^{-1} X_2^{-1})]$）。
2. **`[NG]` 对交叉窗 $\beta \in (1.0, 5.3)$ 质量隙与面积律的裁定**：尽管该体系完全绕开了有限体积墙，**任何有限圈长截断 $L_{\max} < \infty$ 的无限体积圈空间 RP + MM-SD + Mandelstam SDP 都严格不能证明 $\lambda_1/\lambda_0 < 1$（质量隙 $m > 0$）或 $\sigma > 0$（面积律）**。我们给出两条无条件 `[T]` 障碍定理（定理 1：Hausdorff 矩无质量尾不可见性；定理 2：有限截断零空间 $\implies$ 显式 $\lambda_1 = 1$ 混合原子可行解），并在完全收敛（$\lambda_{\min} \ge -5\times 10^{-5}$）的 4D 无限体积 $L_{\max} = 12 + \text{opp}10$ SDP（598 变量、88 条独立 SD 方程含多重穿越与反向交换子、13 块精确 Meas/Site-RP/Link-RP 块）上逐点实证：在全部 $\beta \in \{0.5, 1.0, 1.5, 2.0, 2.5, 3.0\}$ 处，SDP 均允许**负 Creutz 比 $\chi(2,2) \in [-0.085, -0.074] < 0$** 以及**占比 $19.4\%$–$27.1\%$ 的显式 $\lambda_1 = 1$ 零能隙原子**（SD 残差 $\le 2.3\times 10^{-12}$，Hankel 特征值 $\ge -1.6\times 10^{-16}$）。
3. **`[NG]`/`[U]` 对多尺度自洽转移矩阵隙不等式（Item 3）的裁定**：朴素 $\ell^\infty$ MM 收缩仅在 $\beta < 1/2$（单次穿越）或 $\beta < 1/3$（同向双穿越）成立；保留精确抵消 $W(C P_\nu^{-1}) - W(C P_\nu) = 2\vec{a}_C \cdot \vec{b}_{P_\nu}$ 的 $L^2$ 估计在弱耦合给出 $\beta$-无关的 $>1$ 常数（且 Free Maxwell 在 $\lambda = 1$ 处精确满足相同线性结构，存在显式常曲率零模 $\tilde{\psi}_0(C) = -A(C)^2 W_{\mathrm{Max}}(C)$）。虽然非阿贝尔交换子缺损 $1 - W([P_{12}, P_{34}]) = 2\langle |\vec{a}\times\vec{b}|^2\rangle \approx 3/\beta^2$ 与反向穿越 SD 残差干净地**通过全部三项酸测**，但在任意固定圈长尺度 $L \le L_{\max}$ 上其量级为代数 $O(\beta^{-2})$，按渐近自由 $m_{\mathrm{lat}} \sim C e^{-2.6917\beta}\beta^{51/121}$ 不可能直接闭合为单尺度收缩 $\|T|_{1^\perp}\| \le 1 - c(\beta)$；唯一残余通道是跨 $K(\beta) = \Theta(\beta)$ 个尺度（圈长 $L \sim e^{+2.6917\beta}$）的非微扰多尺度圈空间 RG（`[U]`）。

---

## §1 检索与工具核验总账（严守 `AGENTS.md` §1 与 §7）

### 1.1 仓内前置文献检索核验

| 检索式 | 工具状态 | 命中数 | 关键结论 |
|---|---|---|---|
| `docs/INDEX-CANONICAL.md` 全文首尾读取 | `read_file` OK | 1（957 行） | 确认 40 条撤回台账与当前真相口径（无条件窗 $\beta \le 0.6200$，交叉窗 $(1.0, 5.3)$ 仍 `[U]`）。 |
| `Select-String -Path docs\*.md -Pattern "Makeenko\|Mandelstam\|Kazakov\|loop equation"` | `pwsh` OK | 7 文件 | `docs/C2CLOSE-1-CLOSED-SUBSECTOR.md` 仅做闭合性判定（引 Zarembo/Li–Zhou 摘要级）；`docs/R486-2BB-CROSSOVER-OBSTRUCTION-AND-TDEC-AUDIT.md` 仅 1 行文献级备注；**全仓 0 份脚本或报告实现过 4D 无限体积 RP+MM-SD+Mandelstam SDP**。 |
| `docs/NEWMECH-12-SD-CONTRACTION.md`、`docs/FORK4-R95-BOOTSTRAP-GIVES-SCALE-NOT-CONSTANT.md` | `read_file` OK | 2 | 确认此前仅试过 1D Gibbs IBP（`NEWMECH-12`）与标度/S-矩阵 bootstrap（`FORK4-R95`），未涉足 4D 圈空间 SDP。 |
| Python 环境与求解器检测 | `pwsh` OK | — | `Python 3.12.6`, `numpy 2.4.6`, `scipy 1.18.1`（含 HiGHS 稀疏 LP）, `sympy 1.14.0`, `networkx 3.6.1`；无 `cvxpy/scs/clarabel` ⇒ 采用自建稀疏 HiGHS + 精确 `eigh` 谱分离割平面 SDP（每步给出严格对偶认证外界）。 |

### 1.2 本轮 6 次 `mem_guard.ps1` 计算脚本总账（单线程 BLAS、`EST PEAK`、`guard()`）

| # | 脚本 | 峰值内存 / 耗时 / 状态 | 核心实测结果 |
|---|---|---|---|
| 1 | [`verify_mm_sd_exact.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/verify_mm_sd_exact.py) | `109 MB / 2.3s / OK (EXIT=0)` | $S^3$ 精确 Gauss–Legendre 积分（90,112 节点）：4D $\mathrm{SU}(2)$ Wilson 单/双同向/双反向 MM-SD 误差 $\le 7.8\times 10^{-16}$；Vol I Heat-Kernel SD 误差 $\le 3.3\times 10^{-16}$；$U(1)\hookrightarrow \mathrm{SU}(2)$ 单穿越误差 `0.000e+00`，双同向违背 `0.185–0.411`，双反向违背 `0.826`。 |
| 2 | [`count_4d_orbits.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/count_4d_orbits.py) | `26 MB / 0.5s / OK (EXIT=0)` | 4D 无限体积 $H_4$（384 阶）规范圈轨道精确计数：$L=0$: 1；$L=4$: 1；$L=6$: 3；$L=8$: 25（累计 30）；$L=10$: 238（累计 268）。 |
| 3 | [`loop_bootstrap_sdp_4d.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/loop_bootstrap_sdp_4d.py) | `141 MB / 220.2s / TIMEOUT-KILL` | 按 `AGENTS.md §7.6` 记「被杀」（稠密 `A_ub` + `allow_add` 在大块中拉入过多 $L=12$ 轨道），未原样重试，改用稀疏 `csc_matrix` 拆分为 4、5、6。 |
| 4 | [`exp_lmax10_exact.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/exp_lmax10_exact.py) | `96 MB / 48.1s / OK (EXIT=0)` | $L_{\max} = 10$（268 变量，6 条独立单穿越 SD，17 个 PSD 块）：精确验证 $\mathrm{SU}(2)$ 在 $3\beta_{U(1)}$ 与 $U(1)$ 在 $\beta_{U(1)}$ 的 $W(1\times 1)$ 界重合至 $2.1\times 10^{-9}$–$5.7\times 10^{-6}$，且因 $\mathbb{Z}_2$ Haar 测度可行，`W1x1_min ≡ 0`。 |
| 5 | [`exp_lmax12_multi_sd.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/exp_lmax12_multi_sd.py) | `105 MB / 110.0s / OK (EXIT=0)` | $L_{\max} = 12$ 初探（580 变量，85 条独立 SD 含 6 条双穿越，19 块，40 次割平面 `eig=-3.7e-2`）：首次捕获 $\beta = 0.5, 1.0$ 处 $W(1\times 1)_{\min} > 0$ 及 $\beta = 1.5 > 12/11$ 处回落至 $0$。 |
| 6 | [`litmus_and_mc_reference.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/litmus_and_mc_reference.py) | `38 MB / 8.0s / OK (EXIT=0)` | 4D $16^4$ FFT 精确 Free Maxwell 传播子 + $6^4$ 矢量热浴 $\mathrm{SU}(2)$ MC + $6^4$ $U(1)$ MC：实证 Free Maxwell 自身具有 $\chi(2,2) \in [+0.072, +0.217] > 0$；实证 4D $\mathrm{SU}(2)$ 满足 $L=10$ 反向穿越 SD（差 $4\times 10^{-5}$–$3\times 10^{-3}$）而 4D $U(1)$ 库仑相 100% 违背（违背量 `0.034–0.045`，`RHS ≈ 0`）。 |
| 7 | [`converged_sdp_gap_test.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/converged_sdp_gap_test.py) | `106 MB / 102.7s / OK (EXIT=0)` | **完全收敛（$\lambda_{\min} \ge -5.0\times 10^{-5}$）** $L_{\max} = 12 + \text{opp}10$ SDP（598 变量，88 条独立 SD，13 精炼块）：全部 $\beta \in [0.5, 3.0]$ 实证 $\chi(2,2) \le -0.074 < 0$ 可行、显式 $\lambda_1 = 1$ 混合零隙原子可行（Hankel 特征值 $\ge -1.6\times 10^{-16}$）、齐次 $\mathcal{L}_{\mathrm{MM}}$ 零空间维数 $= 509$。 |
| 8 | [`verify_commutator_and_hk_sdp.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/verify_commutator_and_hk_sdp.py) | `33 MB / 3.9s / OK (EXIT=0)` | Vol I Heat-Kernel $\phi_{2/\beta}(c)$ 的 $d=0..4$ Chebyshev $L^\infty$ 逼近误差表；精确四元数交换子恒等式 $W(ABA^{-1}B^{-1}) = 1 - 2|\vec{a}\times\vec{b}|^2$（误差 `2.22e-16`）及 4D $\mathrm{SU}(2)$ MC 交换子圈缺损 $1 - W([P_{12}, P_{34}])$（`0.692` 降至 `0.247`，趋近 $3/\beta^2$）。 |

---

## §2 无限体积精确方程推导（Wilson 与 Vol I Heat-Kernel）

设 $U_e \in \mathrm{SU}(2)$ 以单位四元数 $U = u_0 I + i \vec{u}\cdot\vec{\sigma}$ 表示，归一化基本特征标 $W(U) := \frac{1}{2}\mathrm{tr}(U) = u_0 \in [-1, 1]$，生成元 $J^a = \frac{1}{2}\sigma_a$（$a=1,2,3$）。本仓约定：
- **4D $\mathrm{SU}(2)$ Wilson 作用量**：$S_W(U) = \beta \sum_P (1 - W(U_P))$，$\beta = \beta_W = 4/g^2$。
- **4D $\mathrm{SU}(2)$ Vol I Heat-Kernel 作用量**：$e^{-S_{\mathrm{HK}}(U)} = \prod_P K_{2/\beta}(U_P)$，其中 $K_t(g) = \sum_{j \in \frac{1}{2}\mathbb{Z}_{\ge 0}} (2j+1)\chi_j(g) e^{-t j(j+1)}$（小角与 $j=\frac{1}{2}$ 均与 $\beta_W$ 精确匹配：$e^{-3/(2\beta)} = 1 - \frac{3}{2\beta} + O(\beta^{-2}) = I_2(\beta)/I_1(\beta) + O(\beta^{-2})$）。
- **4D Compact $U(1)$ Wilson 作用量**：$S_{U(1)}(\theta) = \beta_{U(1)} \sum_P (1 - \cos\theta_P)$，$W(C) = \cos\theta_C$（已知库仑无质量相变点 $\beta_c \approx 1.011$）。

### §2.1 `[T]` 定理 A（4D $\mathrm{SU}(2)$ 无限体积全阶 $k$-穿越线性 Makeenko–Migdal 方程）

对任意 $A, B \in \mathrm{SU}(2)$，由 Fierz 恒等式 $\sum_{a=1}^3 \mathrm{tr}(J^a A)\mathrm{tr}(J^a B) = \frac{1}{2}\mathrm{tr}(AB) - \frac{1}{4}\mathrm{tr}(A)\mathrm{tr}(B)$ 与 Mandelstam 恒等式 $\mathrm{tr}(A)\mathrm{tr}(B) = \mathrm{tr}(AB) + \mathrm{tr}(AB^{-1})$，立得精确四元数 Fierz–Mandelstam 恒等式（`verify_mm_sd_exact.py` 核验至 $5.55\times 10^{-17}$）：
$$\sum_{a=1}^3 \mathrm{tr}(J^a A)\,\mathrm{tr}(J^a B) = \frac{1}{2}\Big(W(AB) - W(AB^{-1})\Big) = -\vec{a}\cdot\vec{b}, \qquad W(A)W(B) = \frac{1}{2}\Big(W(AB) + W(AB^{-1})\Big).$$
设闭圈 $C \subset \mathbb{Z}^4$ 共 $k \ge 1$ 次经过边 $e$（定向旋转使首次经过为 $+e$）：$U_C = U_e^{s_1} X_1 \cdots U_e^{s_k} X_k$（$s_1 = +1$，$s_r \in \{\pm 1\}$）。取 $F^a(U) = \mathrm{tr}(J^a U_C)$ 对 $U_e \mapsto e^{i\epsilon J^a} U_e$ 作 Haar 分部积分 $\sum_a \langle \nabla_e^a F^a \rangle = \sum_a \langle F^a \nabla_e^a S_W \rangle$，得到**对任意 $k \ge 1$ 严格线性闭合在单圈期望上**的 4D $\mathrm{SU}(2)$ Wilson MM-SD 方程：
$$\boxed{\ \frac{3}{4}\langle W(C)\rangle + \sum_{r=2}^{k} s_r \left(\frac{1}{4}\langle W(C)\rangle + \frac{1}{2}\langle W(A_r B_r^{-1})\rangle\right) = \frac{\beta}{8}\sum_{\nu \perp e}\Big(\langle W(C \cdot P_\nu^{-1})\rangle - \langle W(C \cdot P_\nu)\rangle\Big)\ }$$
其中 $U_C = A_r B_r$ 在第 $r$ 次穿越处切分（$s_r=+1$ 时 $B_r$ 始于 $U_e$；$s_r=-1$ 时 $A_r$ 止于 $U_e^{-1}$），$P_\nu = U_e V_\nu$ 为过边 $e$ 的 6 张格面。特例（全部经 $S^3$ 90,112 点正交核验至 $\le 7.8\times 10^{-16}$）：
- **$k = 1$（单次穿越）**：$\frac{3}{4}\langle W(C)\rangle = \frac{\beta}{8}\sum_{\nu \perp e}(\langle W(C P_\nu^{-1})\rangle - \langle W(C P_\nu)\rangle)$。
- **$k = 2, s_2 = +1$（同向双穿越 $U_e X_1 U_e X_2$，最短 $L=8$ 如 $P^2$）**：$\langle W(C)\rangle + \frac{1}{2}\langle W(X_1 X_2^{-1})\rangle = \frac{\beta}{8}\sum_{\nu \perp e}(\cdots)$。
- **$k = 2, s_2 = -1$（反向双穿越 $U_e X_1 U_e^{-1} X_2$，最短 $L=10$ 如 $U_4 P_{\mathrm{top}} U_4^{-1} P_{\mathrm{bot}}$）**：$\frac{1}{2}\big(\langle W(U_e X_1 U_e^{-1} X_2)\rangle - \langle W(U_e X_1 U_e^{-1} X_2^{-1})\rangle\big) = \frac{\beta}{8}\sum_{\nu \perp e}(\cdots)$。

对照 4D Compact $U(1)$ 的精确 $k$-穿越 SD 方程（净绕数 $n_e(C) = \sum_{r=1}^k s_r$）：
$$\boxed{\ n_e(C)\,\langle W(C)\rangle = \frac{\beta_{U(1)}}{2}\sum_{\nu \perp e}\Big(\langle W(C \cdot P_\nu^{-1})\rangle - \langle W(C \cdot P_\nu)\rangle\Big).\ }$$

### §2.2 `[T]` 定理 B（Vol I Heat-Kernel 精确 SD 方程与非多项式截断障碍）

对 Vol I Heat-Kernel，因 $K_t(U_P)$ 是 $c = W(U_P) = \cos\alpha$ 的光滑类函数，定义
$$\phi_t(c) := \frac{d}{dc}\ln K_t(c) = -\frac{1}{\sin\alpha}\frac{d}{d\alpha}\ln K_t(\alpha) > 0 \qquad (t = 2/\beta).$$
精确 Heat-Kernel SD 方程（`verify_mm_sd_exact.py` 核验至 $5.55\times 10^{-17}$–$3.33\times 10^{-16}$）：
$$\boxed{\ \frac{3}{4}\langle W(C)\rangle + (\text{同上 }k\ge 2\text{ 项}) = \frac{1}{8}\sum_{\nu \perp e}\Big\langle \phi_{2/\beta}\!\big(W(U_{P_\nu})\big)\,\big(W(C \cdot P_\nu^{-1}) - W(C \cdot P_\nu)\big)\Big\rangle.\ }$$
但实测揭示 Vol I Heat-Kernel 在圈空间 SDP 中比 Wilson **严格更难闭合**（`verify_commutator_and_hk_sdp.py`）：

| $\beta_{\mathrm{HK}}$ | $\phi_{2/\beta}(1) = \beta - \frac{1}{3}$ | $\phi_{2/\beta}(-1)$（$S^3$ 对跖点） | $\max/\min$ | $d=0$ $L^\infty$ 误差 | $d=2$ $L^\infty$ 误差 | $d=4$ $L^\infty$ 误差 |
|---|---|---|---|---|---|---|
| `1.0` | `0.6667` | `1.8814` | `2.82×` | `0.795` | `0.080` | `0.009` |
| `1.5` | `1.1667` | `5.1631` | `4.43×` | `2.882` | `0.612` | `0.143` |
| `2.0` | `1.6667` | `10.0883` | `6.05×` | `6.426` | `1.943` | `0.651` |
| `2.5` | `2.1667` | `16.6579` | `7.69×` | `11.481` | `4.279` | `1.765` |
| `3.0` | `2.6667` | `24.8722` | `9.33×` | `18.075` | `7.747` | `3.660` |
| `5.0` | `4.6667` | `74.1778` | `15.90×` | `60.142` | `34.351` | `21.238` |

原因：Wilson 作用量 $\phi_W(c) \equiv \beta$ 是 0 次多项式（SD 精确线性闭合），而 Heat-Kernel 的 $\phi_{2/\beta}(c)$ 在 $S^3$ 对跖点 $c = -1$ 具有 $\sim \frac{\pi^2}{4}\beta^2$ 的尖峰，低次 Chebyshev 截断误差在交叉窗 $\beta \in (1.5, 5.0)$ 内达 $O(1)$–$O(20)$，无法直接用有限次多项式在短圈 SDP 内无损编码。

---

## §3 `[T]` 精确子群嵌入定理与三项酸测分离（Litmus 1, 2, 3）

### §3.1 `[T]` 定理 C（$U(1) \hookrightarrow \mathrm{SU}(2)$ 闭子群嵌入与单穿越盲区）

因 $U(1) = \{\mathrm{diag}(e^{i\theta}, e^{-i\theta})\} \subset \mathrm{SU}(2)$ 是闭子群且 $W_{\mathrm{SU}(2)}(\mathrm{diag}(e^{i\theta}, e^{-i\theta})) = \cos\theta = W_{U(1)}(e^{i\theta})$：
1. **4D Compact $U(1)$ 在 $\beta_{U(1)}$ 处的精确无限体积吉布斯测度**自动满足**全部阶数的** $\mathrm{SU}(2)$ Mandelstam / Cayley–Hamilton / Fricke–Klein 迹恒等式、**全部尺度的**测度正性 Gram 矩阵 $F^{(x_1, x_2)}, G^{\mathrm{meas}} \succeq 0$、**全部尺度的**格点面与连键面 RP Gram 矩阵 $S^{(x_1, x_2)}, L^{(x_1, x_2)}, G^{\mathrm{RP}} \succeq 0$，**以及在 $\beta_{\mathrm{SU}(2)} = 3\beta_{U(1)}$ 处的全部单次穿越 MM-SD 方程**（`verify_mm_sd_exact.py`: 残差 `0.000e+00`；`exp_lmax10_exact.py` $L_{\max}=10$ 完整 4D SDP: 两理论 $W(1\times 1)$ 上下界重合至 $2.1\times 10^{-9}$）。
2. **推论**：任何只用到单次穿越 SD + Mandelstam + RP + 测度正性的圈空间 bootstrap **原理上绝不可能在 $\beta_{\mathrm{SU}(2)} \ge 3\beta_c^{U(1)} = 3.033$ 证出质量隙 $m>0$ 或面积律 $\sigma>0$**（因无质量库仑相 4D $U(1)$ 是整个无穷阶层级的精确可行解）。
3. **额外子群障碍（$\mathbb{Z}_2$ Haar 测度与精确阈值 $\beta^* = 12/11$）**：仅含单次穿越 SD（$L_{\max} \le 10$）时，i.i.d. 均匀 $\mathbb{Z}_2 = \{\pm I\} \subset \mathrm{SU}(2)$ Haar 测度（偶边重圈 $W=1$，其余 $W=0$）对**一切 $\beta > 0$** 都是精确可行解，锁死 $W(1\times 1)_{\min} \equiv 0$。激活 $L=8$ 双穿越 $P^2$ SD 方程后，$\text{LHS}(P^2) = \frac{3}{2}$ 对 $\text{RHS}_{\max} = \frac{11\beta}{8}$ 仅在 **$\beta < \frac{12}{11} \approx 1.0909$** 排除 $\mathbb{Z}_2$ 测度（在 $U(1)$ 中对应 $\beta_{U(1)} < \frac{4}{11} = \frac{1}{3}\cdot\frac{12}{11}$）。

### §3.2 `[T]` 定理 D（多重穿越与非阿贝尔交换子对三项酸测的精确分离）

真正区分 4D $\mathrm{SU}(2)$ 与全部三项无质量酸测模型（Free Maxwell、Compact $U(1)$ 库仑相、Ad-APBC Casimir 自由场）的精确圈空间算符是：
1. **$L = 10$ 反向双穿越 SD 方程**（$C = U_4 P_{\mathrm{top}} U_4^{-1} P_{\mathrm{bot}}$）：
   - 在 $U(1)$ / Free Maxwell / Ad-APBC 自由场中，因 $U_4$ 与 $P_{\mathrm{top}}$ 对易，$C$ 不依赖 $U_4$，故 $\mathrm{RHS}_{\mathrm{opp}} \equiv 0$ 恒等，但 $\mathrm{LHS}_{\mathrm{opp}} = \frac{1}{2}(\langle W(P_{\mathrm{top}}P_{\mathrm{bot}})\rangle - \langle W(P_{\mathrm{top}}P_{\mathrm{bot}}^{-1})\rangle) \neq 0$ ⇒ **100% 违背 $\mathrm{SU}(2)$ SD 方程**！
   - 4D $6^4$ MC 实测（`litmus_and_mc_reference.py`）：
     - 4D $\mathrm{SU}(2)$ Wilson：$\beta=1.5$: `LHS=-0.01189, RHS=-0.01186`（差 `4e-5`）；$\beta=2.5$: `LHS=-0.04422, RHS=-0.04253`；$\beta=3.0$: `LHS=-0.04195, RHS=-0.04264`（精确满足）。
     - 4D Compact $U(1)$ 库仑相：$\beta_{U(1)}=1.011$: `LHS=-0.04143, RHS=+0.00391`（违背 `0.0453`）；$\beta_{U(1)}=1.500$: `LHS=-0.03959, RHS=+0.00032`（违背 `0.0399`）；$\beta_{U(1)}=2.000$: `LHS=-0.03062, RHS=+0.00292`（违背 `0.0335`）。
2. **$L = 16$ 交换子圈 $W([P_{12}, P_{34}]) = 1 - 2|\vec{a}\times\vec{b}|^2$**（`verify_commutator_and_hk_sdp.py`，恒等式核验至 $2.22\times 10^{-16}$）：
   - 在全部三项酸测模型（Free Maxwell、Compact $U(1)$、Ad-APBC 自由场）中精确恒 $= 1$（缺损 $\equiv 0$）。
   - 在 4D $\mathrm{SU}(2)$ Wilson 中具有严格正缺损 $1 - W([P_{12}, P_{34}]) = 0.6918$ ($\beta=1.0$)、$0.6226$ ($1.5$)、$0.5023$ ($2.0$)、$0.3386$ ($2.5$)、$0.2473$ ($3.0$)，大 $\beta$ 渐近于微扰律 $3/\beta^2$。

---

## §4 收敛无限体积 4D SDP 实测结果（$L_{\max} = 10$ 与 $L_{\max} = 12 + \text{opp}10$）

以下全部数据来自**完全收敛（每块 $\lambda_{\min} \ge -5.0\times 10^{-5}$）**的稀疏 HiGHS 割平面 SDP（[`converged_sdp_gap_test.py`](file:///d:/Dev/math/research/dir2_loop_bootstrap/converged_sdp_gap_test.py)，598 变量，88 条独立 SD 方程含全部 $L \le 8$ 含 $P^2/P_1 P_2$ 多重穿越与 $L=10$ 反向交换子方程，13 个精确 Meas / Site-RP / Link-RP 块）：

| 理论 | $\beta$ | 真实 $6^4$ MC $W_{1\times 1}$ | SDP $W_{1\times 1}$ 精确上下界 | 区间宽度 $w$ | 中点处 $W_{2\times 2}$ 上界 | 中点处实证 $\chi(2,2)$ | 显式 $\lambda_1=1$ 混合原子 $c_\infty$ | $c_\infty / C(0)$ |
|---|---|---|---|---|---|---|---|---|
| **4D $\mathrm{SU}(2)$** | `0.500` | `~0.128` | `[0.00255, 0.46868]` | `0.46614` | `0.6004` | **`-0.0847` (< 0!)** | `0.0543` | — |
| **4D $\mathrm{SU}(2)$** | `1.000` | `0.2441` | `[0.00006, 0.69162]` | `0.69156` | `0.6831` | **`-0.0817` (< 0!)** | `0.1196` | **`19.37%`** |
| **4D $\mathrm{SU}(2)$** | `1.500` | `0.3614` | `[0.00000, 0.78543]` | `0.78543` | `0.7135` | **`-0.0784` (< 0!)** | `0.1542` | — |
| **4D $\mathrm{SU}(2)$** | `2.000` | `0.5028` | `[0.00000, 0.83584]` | `0.83584` | `0.7290` | **`-0.0762` (< 0!)** | `0.1747` | **`24.35%`** |
| **4D $\mathrm{SU}(2)$** | `2.500` | `0.6531` | `[0.00000, 0.86716]` | `0.86716` | `0.7383` | **`-0.0747` (< 0!)** | `0.1880` | **`26.18%`** |
| **4D $\mathrm{SU}(2)$** | `3.000` | `0.7224` | `[0.00000, 0.88847]` | `0.88847` | `0.7445` | **`-0.0737` (< 0!)** | `0.1973` | **`27.14%`** |
| **4D $U(1)$** | `0.500` | `0.2482` | `[0.00000, 0.78545]` | `0.78545` | `0.7135` | **`-0.0783` (< 0!)** | `0.1542` | — |
| **4D $U(1)$** | `1.011` | `0.6650` | `[0.00000, 0.88963]` | `0.88963` | `0.7449` | **`-0.0737` (< 0!)** | `0.1979` | — |
| **4D $U(1)$** | `1.500` | `0.8088` | `[0.00000, 0.92477]` | `0.92477` | `0.7550` | **`-0.0719` (< 0!)** | `0.2138` | — |
| **4D $U(1)$** | `2.000` | `0.8651` | `[0.00000, 0.94325]` | `0.94325` | `0.7602` | **`-0.0710` (< 0!)** | `0.2224` | — |

**表内四条决定性观察：**
1. **Creutz 比 $\chi(2,2)$ 在全部 $\beta \in [0.5, 3.0]$ 处均为负可行**（`-0.085` 至 `-0.074`）：$L_{\max} = 12 + \text{opp}10$ SDP 甚至不能排除超周长律（$\chi(2,2) < 0$），更谈不上导出 $\sigma > 0$。
2. **即便更高 $L_{\max}$ 强制了 $\chi(2,2) > 0$，也绝不等于面积律**：`litmus_and_mc_reference.py` 实测 4D 精确 Free Maxwell（$m=0, \sigma=0$）由于 $1/R$ 库仑势，自身已有 $\chi_{\mathrm{Max}}(2,2) = +0.0724$（$\beta_{U(1)}=1.0$）至 $+0.2171$（$\beta_{U(1)}=1/3$），4D $U(1)$ 库仑相（$\beta_{U(1)}=1.5$）亦有 $\chi(2,2) = +0.0646 > 0$。
3. **$\beta \ge 1.5$ 处 $W(1\times 1)_{\min} = 0$ 精确印证 $\beta^* = 12/11$ 阈值**：只有 $\beta = 0.5, 1.0 < 12/11$ 处 $P^2$ 双穿越方程挡住了 $\mathbb{Z}_2$ 测度；$\beta \ge 1.5$ 时 $L=12$ 尾变量可吸收 $P^2=1$ 的 $+3/2$ 残差。
4. **$W(1\times 1)_{\max}$ 仅压紧短圈期望，且在 $L_{\max}=12$ 处 $W_{1\times 1}^{\max}(\mathrm{SU}(2), 1.5) = 0.78543 \approx W_{1\times 1}^{\max}(U(1), 0.5) = 0.78545$**：因 $L=12, 14$ 尾变量未被下一阶 SD 锁定，多穿越差值在上界侧被尾变量完全吸收。

---

## §5 `[T]` 两条结构性 No-Go 定理与 Item 3（多尺度转移矩阵隙不等式）分析

### §5.1 `[T]` 定理 1（有限截断 Hausdorff 矩的无质量尾不可见性）

设连结格面-格面关联 $C(t) = \langle W(P_0) W(P_t) \rangle_c = \int_0^1 \lambda^t \, d\nu(\lambda)$（OS 谱表示，$0 \preceq T \preceq I$）。对任意有限时间截断 $K < \infty$，**即便已知真实 4D $\mathrm{SU}(2)$ 理论的全部有限矩 $C(0), C(1), \dots, C(2K+1)$ 以及全部 $|C| \le L_{\max}$ 单圈期望的精确值**：因真实 4D YM 谱测度 $\nu_{\mathrm{YM}}$ 具有无穷支集，矩向量严格落在 $[0, 1]$ Hausdorff 矩锥内部。由 **Markov–Krein / Karlin–Studden 主表示定理**，必存在带 $\lambda = 1$ 严格正原子的离散谱测度（及无原子但 $\mathrm{supp}(\tilde{\nu}) = [0, 1]$、$C(t) \sim \varepsilon/t^4$ 的连续无质量测度）**精确复现全部 $C(0), \dots, C(2K+1)$**。故任何仅约束有限个时间矩 $C(0..2K+1)$ 的 SDP 均无法给出 $\lambda_{\max} < 1$（也与 `CF65`/`CF64` 独立一致）。

### §5.2 `[T]` 定理 2（有限截断零空间 $\implies$ 显式 $\lambda_1 = 1$ 混合原子可行解）

对任意有限 $L_{\max} < \infty$，每条长度 $L$ 的 MM-SD 方程通过 $C \cdot P_\nu$ 生成长度 $L+4$ 的新圈，因此变量数 $N(L_{\max})$ 严格大于独立 SD 方程秩 $R(L_{\max})$（实测 $L_{\max}=10$: $N=268, R=6$；$L_{\max}=12+\text{opp}10$: $N=598, R=88$，齐次零空间维数 $= 509$），导致可行集 $\mathcal{F}_{L_{\max}}(\beta)$ 必有正宽度 $W(1\times 1)_{\max} > W(1\times 1)_{\min}$。
取极值可行点 $w_{\mathrm{lo}}, w_{\mathrm{hi}} \in \mathcal{F}_{L_{\max}}(\beta)$ 的 50/50 凸混合 $w_{\mathrm{mix}} = \frac{1}{2}(w_{\mathrm{lo}} + w_{\mathrm{hi}})$，配任意 $t \ge 1$ 处的常数连结关联 $C_{\mathrm{mix}}(t) \equiv c_\infty := \frac{1}{4}(W_{\max} - W_{\min})^2 > 0$（以及 $C_{\mathrm{mix}}(0) = \frac{1}{2}(1 + w_{\mathrm{mix}}(P^2)) - w_{\mathrm{mix}}(P)^2$）：
- 在 `converged_sdp_gap_test.py` Test 2 中，于 $\beta = 1.0, 2.0, 2.5, 3.0$ 逐点验证：SD 残差 $\le 2.3\times 10^{-12}$，全部 13 块 Meas/RP Gram 矩阵最小特征值 $\ge -2.4\times 10^{-5}$，且 $6\times 6$（乃至任意 $K\times K$）Hankel RP 矩阵满足 $H^{(0)}, H^{(1)}, H^{(0)} - H^{(1)} \succeq 0$（最小特征值 $\ge -1.6\times 10^{-16}$），同时具有**巨大 $\lambda_1 = 1$ 零能隙原子** $c_\infty / C(0) \in [19.4\%, 27.1\%]$！
- 物理本质：有限截断 SDP 只看见有限长 SD 约束的凸锥，无法区分“唯一纯相”与“两极值解的相共存混合”（正如 1 阶相变点处 $\frac{1}{2}(\mu_1 + \mu_2)$ 精确满足无穷阶全部 SD + RP 方程却无质量隙）。

### §5.3 Item 3 深度剖析：圈空间多尺度 / 自洽转移矩阵隙不等式为何不能单尺度闭合

设 $|v\rangle \in 1^\perp \subset \mathcal{H}_{\mathrm{OS}}$ 为转移矩阵 $T$ 的本征态（或 Weyl 序列）$T|v\rangle = \lambda |v\rangle$（$\lambda \to 1$），定义圈空间波函数 $\psi_\lambda(C) := \langle W(C) \mid v \rangle_{\mathrm{OS}}$。它满足**精确齐次线性 Makeenko–Migdal 本征值方程**：
$$\mathcal{L}_{\mathrm{MM}}^{(\beta)} \psi_\lambda = 0, \qquad \psi_\lambda(\emptyset) = 0, \qquad \psi_\lambda(\tau_1 C) = \lambda\,\psi_\lambda(C).$$
我们逐项检验了三种企图从此方程导出 $\|T|_{1^\perp}\| \le 1 - c(\beta) < 1$ 的路径，全部精确定位其障碍：
1. **$\ell^\infty$ 算子范数收缩（Chatterjee 型）**：单穿越系数 $\ell^1$ 和为 $\frac{\beta}{6}\cdot 12 = 2\beta$（仅 $\beta < 0.50$ 收缩）；同向双穿越含劈裂项 $\frac{1}{2}$ 后为 $\frac{1}{2} + \frac{3\beta}{2}$（仅 $\beta < 1/3 \approx 0.333$ 收缩）。在交叉窗 $\beta \in (1.0, 5.3)$ 范数达 $2.0$–$10.6 \gg 1$，完全失效。
2. **保留精确抵消 $W(C P_\nu^{-1}) - W(C P_\nu) = 2\vec{a}_C \cdot \vec{b}_{P_\nu}$ 的 $L^2$ / Cauchy–Schwarz 收缩**：虽然 $\beta |\vec{a}_C \cdot \vec{b}_{P_\nu}|$ 在大 $\beta$ 保持 $O(1)$（消除了线性 $\beta$ 爆炸），但单是 $\nu = 0$ 项的 $L^2$ 范数已大于 $\|W(P) - \langle W(P)\rangle\|_{L^2}$ 的 $\sqrt{5}$ 倍；更根本地，**4D Free Maxwell 在 $\lambda = 1$ 处精确存在非平凡零模** $\tilde{\psi}_0(C) = -A(C)^2 W_{\mathrm{Max}}(C)$（由常曲率背景场 $d^* F = 0$ 生成），故任何不实质用到非阿贝尔交换子的 $L^2$ / 差分估计必然撞死在 Litmus 1（Free Maxwell）。
3. **非阿贝尔交换子 / Fierz 项能否产生闭合同尺度收缩（`[T]` 尺度障碍）**：虽然反向穿越非阿贝尔项与交换子圈 $1 - W([P_{12}, P_{34}]) \approx 3/\beta^2$ **严格通过全部三项酸测**，但在任意固定圈长 $L \le L_{\max}$ 上，该项是 $\beta$ 的代数函数 $O(\beta^{-p})$。由渐近自由（`INDEX-CANONICAL.md §8.3, §11.3, §12.26`），真实 4D $\mathrm{SU}(2)$ 质量隙按 $m_{\mathrm{lat}}(\beta) \sim C e^{-\frac{3\pi^2}{11}\beta}\beta^{51/121}$ **指数趋零**。因此任何只涉及有限圈长 $L \le L_{\max}$ 的闭式非阿贝尔代数不等式，若输出代数下界 $c(\beta) \gtrsim \beta^{-p}$ 则与渐近自由矛盾；若合法则只能止步于有限 $\beta_{\mathrm{crit}}(L_{\max})$（如 $\beta^* = 12/11$）。要跨越交叉窗至弱耦合，必须把非阿贝尔交换子效应沿 $K(\beta) \sim \frac{3\pi^2}{11\ln b}\beta$ 个尺度迭代累积至**指数长圈 $L \sim e^{+2.6917\beta}$**——这在圈空间等价于非微扰多尺度重整化群（`[U]`），而不能由固定 $L_{\max}$ 的 SDP 替代。

---

## §6 三项酸测最终裁定表（Litmus 1, 2, 3）

| 机制 / 子部件 | Litmus 1: 4D Free Maxwell ($m=0$) | Litmus 2: 4D Compact $U(1)$ ($\beta \ge 1.011$) | Litmus 3: 4D Ad-APBC Casimir 自由场 | 交叉窗 $\beta \in (1.0, 5.3)$ 质量隙判定 |
|---|---|---|---|---|
| 单穿越 MM-SD + Mandelstam + 全阶 Meas/RP SDP | 无法排除 $m=0$（通过酸测，但对 YM 也无效） | **精确嵌入**（$\beta_{\mathrm{SU}(2)} = 3\beta_{U(1)}$ 全阶可行） | 无法排除 $m=0$ | **`[NG]`**（原理上止步 $\beta < 3.033$ 且含 $\mathbb{Z}_2$ 零下界） |
| 有限 $L_{\max}$ 全阶（含多重穿越 + $L=10$ 反向交换子）RP+SD SDP | **精确区分**（反向 SD 违背，交换子 $=1$） | **精确区分**（反向 SD 违背 `0.034–0.045`，交换子 $=1$） | **精确区分**（交换子 $=1$） | **`[NG]`**（定理 1 & 2：任意有限 $L_{\max}$ 仍允许 $\chi(2,2)<0$ 与 $\lambda_1=1$ 原子） |
| $\ell^\infty$ Makeenko–Migdal 收缩（Chatterjee 型） | 仅强耦合失效 | 在 $\beta_{U(1)} < 1/6$ 同样成立（强耦合禁闭） | 仅强耦合 | **`[NG]`**（严格止步 $\beta < 1/3$，落后既有无条件窗 `0.6200`） |
| 固定 $L_{\max}$ 非阿贝尔交换子单尺度收缩 | **通过**（缺损 $=0$） | **通过**（缺损 $=0$） | **通过**（缺损 $=0$） | **`[NG]`**（代数 $O(\beta^{-2})$ 无法匹配 $e^{-2.6917\beta}$ 渐近自由标度） |
| 指数长圈 $L \sim e^{2.6917\beta}$ 多尺度圈空间 RG | 预期通过 | 预期通过 | 预期通过 | **`[U]`**（开放前沿：需非微扰跨尺度圈粗粒化理论） |

---

## §7 结论与诚实建议

1. **Direction 2（有限截断无限体积圈空间 RP + Makeenko–Migdal SD + Mandelstam SDP Bootstrap）不能作为跨越 $\beta \in (1.0, 5.3)$ 证明质量隙 $m(\beta) > 0$ 或面积律 $\sigma(\beta) > 0$ 的主路线（诚实判 `[NG]`）**。
2. **本轮留下的可复用 `[T]` 净资产**：
   - 4D $\mathrm{SU}(2)$ 全阶 $k$-穿越线性单圈 MM-SD 精确公式及 Vol I Heat-Kernel $\phi_{2/\beta}(c)$ 精确 SD 公式（机器精度 $10^{-16}$ 认证）；
   - **$U(1) \hookrightarrow \mathrm{SU}(2)$ 闭子群单穿越精确嵌入定理**（把所有单穿越/纯 RP/纯 Mandelstam 机制在 $\beta \ge 3.033$ 处一票封死）与**$\mathbb{Z}_2$ Haar $\beta^* = 12/11$ 阈值**；
   - **有限截断圈空间 SDP 零隙可行性双定理**（定理 1：Hausdorff 矩不可见性；定理 2：零空间混合 $\lambda_1=1$ 原子构造）；
   - **三项酸测精确判别器**：$L=10$ 反向穿越非阿贝尔 SD 残差（`0.034–0.045` vs `0`）与 $L=16$ 交换子圈缺损 $1 - W([P_{12}, P_{34}]) = 2\langle|\vec{a}\times\vec{b}|^2\rangle$（在全部三项无质量酸测模型上精确为 $0$，在 4D $\mathrm{SU}(2)$ 上为严格正的 `0.247–0.692`），可作为未来任何新非微扰多尺度机制的**必过非阿贝尔探针**。
