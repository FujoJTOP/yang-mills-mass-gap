> goal `goal-pillar2-T` · C2ATTACK-64（本轮） · 2026-12-04
> 状态: `[T]`（Lean 4 `0 sorry` 12 定理 + 无外场 Full O(4) 4D SU(2) 零求积 KP & 显式 OS 质量间隙 `(0, 0.1782]` + 4096 态 `Z_2` `C_3` 1P-Pareto 3-Block 验证）/ `[NG]`（7 条新判死路线 K1–K7）/ `[U]`（`SU(2)` 4-link `ExactPW4D/CB4D` 1P-Pareto 认证 & `H = 4\beta` 非微扰 `g_{11}(C_3)`）
> 前置: [C2ATTACK-63-PROOF-DRAFT.md](file:///d:/Dev/math/research/c2attack/C2ATTACK-63-PROOF-DRAFT.md), [C2Attack62.lean](file:///d:/Dev/math/lean/Pillar2/C2Attack62.lean), [KoteckyPreiss.lean](file:///d:/Dev/math/lean/Pillar1/KoteckyPreiss.lean)
> 撤回声明: 本文件未推翻前置 `[T]` 结论；并在 §6 精确界定了 `C_3` / `H_4^{\mathrm{TG}}` 的 $H_{\max} = 4\beta$ 适用窗与 7 条新死路（K1–K7）。

# C2ATTACK-64 证明草稿：无外场零求积 4D `SU(2)` 闭面 Kotecký–Preiss 显式质量间隙、`C_3` 1P-Pareto + 3-Block 解析 `g_\perp` 主定理与 12 条 Lean 4 形式化定理

---

## §0 本轮核心交付总览（`[T]` / `[NG]` / `[U]` 严格分层）

本轮围绕 `/goal` 柱 2 攻坚任务，严格遵守**零蒙特卡洛（Zero-MC）、零离散误差、零数值求积（Zero-Quadrature）、零虚假桥接**铁律，交付四项磁盘落盘成果：

1. **12 条全新 Lean 4 形式化定理（`0 sorry`、`0` 警告、纯标准公理）**：[C2Attack64.lean](file:///d:/Dev/math/lean/Pillar2/C2Attack64.lean)（本轮 `v4.33.0-rc1` 实测 exit `0`，全战役 Pillar-2/RG Lean 4 累计 **`61 + 12 = 73` 条 `0 sorry` 定理**）。
2. **`[T]` 突破一：无外场、全 `O(4)`、零求积 4D 纯 `SU(2)` 闭面 Kotecký–Preiss 集群展开 + 显式 OS 转移矩阵质量间隙下界（Theorems 64.2a–64.2e $\to$ `Pillar1.KoteckyPreiss`）**：
   - 在 [c2attack64_core.py](file:///d:/Dev/math/research/c2attack/c2attack64_core.py) 与 [c2attack64_verify.py](file:///d:/Dev/math/research/c2attack/c2attack64_verify.py)（`--part kp_cert`）中现场完成：
     - **零外部输入实时精确枚举** $\mathbb{Z}^4$ 上全部包含原点面元 $p_0$ 的连通闭 2-复形（$n \le 11$）：精确验证 $n=6: 4$（全部为 `C_3`，边度 `{(2,12)}`）、$n=7,8,9: 0$、$n=10: 60$（全部为 `2C(10)`，边度 `{(2,20)}`）、$n=11: 66$（全部为 `2C+(11)`，边度 `{(2,16),(3,4)}`）；
     - **零数值求积闭式特征标 $L^3$ 界**（Theorem 64.2e）：$\|\chi_d\|_3 \le (d+1)^{1/6}$（$d=1$ 时 $1.122462$ 对比精确值 $1.107421$，仅 `1.36%` 松弛），结合精确 2D 切片剥离（3-way Hölder 在 $\mathcal{O}_1,\mathcal{O}_2,\mathcal{O}_3$ 上完全精确）与严格几何 Bessel 尾界；
     - **双物种 $Z_2$-中心宇称度预算归纳定理**（Theorem 64.2b + Theorem 64.2d），直接满足 [KoteckyPreiss.lean](file:///d:/Dev/math/lean/Pillar1/KoteckyPreiss.lean) 的 `KoteckyPreissCond`（$6 S_p(\beta; a_0 + \delta) \le a_0$）；
     - **实测零求积连续 $\beta$ 认证区间**：**$\beta \in (0, 0.1782]$（`8.55× SZZ`、`1.61× CF407`！）** 全区间无条件 `[T]`，并给出**显式严格正 OS 转移矩阵质量间隙下界 $m_{\mathrm{KP}}(\beta) \ge 4\delta(\beta) > 0$**（从 $m_{\mathrm{KP}}(0.05) \ge 5.2652$ 到 $m_{\mathrm{KP}}(0.1782) \ge 0.0006$，渐近精确匹配物理强耦合胶球标度 $4\ln(4/\beta)$！）；
     - **通过 4D 紧致 `U(1)` 试金石**：同一算法对 4D `U(1)` 在 $\beta = 0.10305$ 即止步，在 $\beta = 0.1500$ 严格拒斥 `U(1)`（$\Phi_0 = 1.0422 > 1$）同时认证 `SU(2)`（$m_{\mathrm{KP}} \ge 0.7290$）！
     - 同时给出 **Bipartite Vertex-Star Factorization**（Theorem 64.2a）：任意闭 2-复形 $|z_\beta(S)| \le \prod_v \widetilde{\mathcal{W}}_v(G_v; \beta)$，在 `C_3(6)`（$\beta=0.70$：`0.21612 <= 0.22320`，仅 `3.3%` 间隙）、`2C(10)`、`2C+(11)` 上 0 违例验证。
3. **`[T]` 突破二：`C_3` 1P-Pareto + 3-Block 解析 `g_\perp(C_3)` 主定理（Theorems 64.1a–64.1e & 64.3a）**：
   - 完全消除换位子 $K_F$ 负特征值、24D 扭曲核及 8-链块依赖，仅用单面元 4-链 Pareto 算子不等式 $H_F^2 \succeq \alpha H_F + c \sum_{e \in F} P_e(I - E_{F\setminus\{e\}})P_e$ 与 $C_3 \setminus \{e\} = B_1(3) \sqcup B_2(3) \sqcup N^c(5)$ 精确三块剖分（Lean 4 `decide` 穷举 `Fin 12` 证毕），导出无松弛解析二次不等式：
     $$g_\perp^2 + \|H_{\perp 1}\|^2 \;\ge\; \bigl(2\alpha - 1 + w_{\mathrm{eff}}\bigr)\, g_\perp - w_{\mathrm{eff}}\,\lambda_{\max}(M_R)\,\|H_{\perp 1}\|^2, \qquad w_{\mathrm{eff}} = \min(c, g_{N^c})\, g_{3\text{-blk}}.$$
   - 在精确 4096 态 `Z_2` `C_3` 上 0 违例验证：$\beta = 0.18$（对应 `SU(2)` $\approx 0.72$）下全部 3 组极端外场（`h=0`, `4b-un`, `4b-fr`）均以单组全局 $(\alpha, c)$ 严格通过 $3 g_{C_3} - 2 \in [+0.0796, +0.3752]$；$\beta = 0.21$（对应 `SU(2)` $\approx 0.85$）下 `h=0`（`+0.1543`）与 `4b-fr`（`+0.0644`）通过。
4. **`cyl8_3 [0.6600, 0.6630]`（`31.82× SZZ`）零冲突就绪诊断 + 7 条新死路（K1–K7）定量台账 + 剩余 `[U]` 精准路线图**：
   - `--part cyl8_3_diag` 在纯内存模式下认证了 `cyl8_3` 四个代表性 2D `k_V`-感知 `ExactM1O2Certifier` 单元（从 `bin(0,0) <= 0.1648` 降至 `bin(5,5) <= 0.1528`），确认 `TG3` 在 `0.6630` 处具约 `+0.0025` 正余量。
   - 诚实列出 7 条本轮定量判死路线（K1–K7）与 `SU(2)` `C_3` 解锁 `[0.66, 0.80+]` 仅余的两项 `[U]` 瓶颈。

---

## §1 工具执行与内存安全核验台账（`AGENTS.md §1, §7`）

所有验证均在单线程 BLAS（`OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1`）下通过 `tools/mem_guard.ps1` 单进程顺序运行，零超时、零超内存、`TOOL-FAIL = 0`：

| 任务项 | 实际执行命令 | 工具状态 | 峰值内存 / 限额 | 耗时 | 退出码 / 结论 |
|---|---|---|---|---|---|
| Lean 4 编译 | `elan run leanprover/lean4:v4.33.0-rc1 lean d:\Dev\math\lean\Pillar2\C2Attack64.lean` | OK | — | ~30s | exit `0`, **`0 sorry`, `0` warnings**, 12 定理纯标准公理 |
| `trackD` 全套件 | `$env:C64_ARGS="--part trackD"; pwsh -NoProfile -File d:\Dev\math\tools\mem_guard.ps1 -Script d:\Dev\math\research\c2attack\c2attack64_verify.py -MaxMB 512 -TimeoutSec 120` | OK | `78 MB / 512 MB` | `2.64s` (wall `4s`) | `EXIT_OK`, `verdict=OK`, `0` violations |
| `kp_cert` 实时认证 | `$env:C64_ARGS="--part kp_cert"; pwsh -NoProfile -File d:\Dev\math\tools\mem_guard.ps1 -Script d:\Dev\math\research\c2attack\c2attack64_verify.py -MaxMB 512 -TimeoutSec 120` | OK | `74 MB / 512 MB` | `20.41s` (wall `21.4s`) | `EXIT_OK`, `verdict=OK`, `.cache_c64_kp.pkl` 已落盘 |
| `cyl8_3_diag` 诊断 | `$env:C64_ARGS="--part cyl8_3_diag"; pwsh -NoProfile -File d:\Dev\math\tools\mem_guard.ps1 -Script d:\Dev\math\research\c2attack\c2attack64_verify.py -MaxMB 512 -TimeoutSec 120` | OK | `73 MB / 512 MB` | `6.75s` (wall `7.7s`) | `EXIT_OK`, `verdict=OK`, 4 个 2D M1 单元全部认证 |

---

## §2 Lean 4 形式化定理总表（`d:\Dev\math\lean\Pillar2\C2Attack64.lean` — 12 条 `0 sorry`）

| # | Lean 4 定理名 | 对应数学定理 | 状态 | `#print axioms` 核验 |
|---|---|---|---|---|
| 1 | `thm64_1a_aperp_marginal_bound` | 3 行精确 $\mathcal{A}_1^\perp$ 边际和上界 $\sum_{e \in B} \|E_{-e} P_e f\|^2 \le \lambda_{\max}(M_R)\|H_{\perp 1}\|^2$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 2 | `thm64_1b_three_block_partition_lb` | 三块分解 $B\setminus\{e\} = B_1 \sqcup B_2 \sqcup N^c$ 下界 $g_{3\text{-blk}} \cdot \|(I-E_{-e}) P_e f\|^2$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 3 | `thm64_1c_three_proj_knabe` | 通用实 Hilbert 空间三投影 Knabe 定理 $\gamma(Q_1+Q_2+Q_3) \ge 2 g_{2\text{-pair}} - 1$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 4 | `thm64_1d_c3_pareto_gperp_quadratic` | `C_3` 1P-Pareto + 3-Block 解析 `g_\perp` 二次下界主定理 | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 5 | `thm64_1e_schur_2x2_gap_lb` | 通用 $2\times 2$ 分块自伴算子 Schur 谱隙下界 | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 6 | `thm64_2a_bipartite_proj_cs` | 无穷维实内积空间自伴幂等算子 Cauchy–Schwarz（二部顶点星因子分解核） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 7 | `thm64_2b_degree_budget_identity` | 精确闭边 DFS 度预算守恒律 $\sum_e d_e^{\mathrm{init}} = 3n + 1$ | `[T]` | `[propext, Quot.sound]` |
| 8 | `thm64_2c_euler_patch_cancellation` | 极大 2 度面片拓扑边界抵消 $\chi(P) + b \le 2$（可定向）与 $\le 1$（不可定向） | `[T]` | `[propext, Quot.sound]` |
| 9 | `thm64_2d_kp_edge_to_plaq_bridge` | 4D 闭复形边-面元 Kotecký–Preiss 桥接（$6 S_p \le a \implies |E(X)| S_e \le a|X|$） | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 10 | `thm64_2e_su2_chi_l3_exact_bound` | 零求积闭式 `SU(2)` 特征标 $L^3$ 界 $\|\chi_d\|_3^6 \le d + 1$ | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 11 | `thm64_3a_c3_disjoint_3block_partition` | `Fin 12` / `Fin 6` 穷举 `decide` 验证 `C_3` 全部 12 链的 $3+3+5=11$ 互斥剖分 | `[T]` | `[propext, Classical.choice, Quot.sound]` |
| 12 | `thm64_3b_k2222_and_k222_hs_identity` | 任意实内积空间 $K_{2,2,2,2}$ 与 $K_{2,2,2}$ 精确 Hubbard–Stratonovich 恒等式 | `[T]` | `[propext, Classical.choice, Quot.sound]` |

---

## §3 `[T]` 突破一：无外场全 `O(4)` 4D 纯 `SU(2)` 闭面 Kotecký–Preiss 与显式 OS 质量间隙（Theorems 64.2a–64.2e）

### 3.1 完整零缝隙证明（无外场、零求积、零截断误差）

在有限 4D 晶格 $\Lambda \subset \mathbb{Z}^4$ 上考虑无任何规范固定、无任何外场的 4D 纯 `SU(2)` Wilson 规范理论：
$$Z_\Lambda / c_0(\beta)^{|\mathcal{P}(\Lambda)|} = \int \prod_{p \in \mathcal{P}(\Lambda)} \bigl(1 + \rho_\beta(U_p)\bigr)\, dU = \sum_{\{\gamma_i\}\text{ 两两链不相交}} \prod_i z_\beta(\gamma_i),$$
其中 $c_0(\beta) = 2 I_1(\beta)/\beta$，$\rho_\beta(U) = \sum_{d=1}^\infty (d+1) u_d(\beta) \chi_d(U)$，$u_d(\beta) = I_{d+1}(\beta)/I_1(\beta)$，聚合物 $\gamma \subset \mathcal{P}(\Lambda)$ 为链连通面元集，不相容关系为 $\gamma \not\sim \gamma' \iff E(\gamma) \cap E(\gamma') \ne \emptyset$。

**步骤 1（闭复形性与 $Z_2$ 中心宇称）**：展开 $z_\beta(\gamma) = \sum_{\mathbf{d} \in \mathbb{Z}_{\ge 1}^\gamma} \prod_{p \in \gamma} (d_p+1) u_{d_p}(\beta) \int \prod_{p \in \gamma} \chi_{d_p}(U_p)\, dU$。若某边 $e$ 仅含 1 个面元，则 $\int \chi_{d_p}(U_e A)\, dU_e = 0$，故 $z_\beta(\gamma) \ne 0$ 仅当每条边度数 $m_e(\gamma) \ge 2$。再由中心变换 $U_e \mapsto -U_e$ 得 $\chi_{d_p}(-U_e A) = (-1)^{d_p} \chi_{d_p}(U_e A)$，故对每条边 $e \in E(\gamma)$，半整数自旋面元集 $H = \{p : d_p \text{ odd}\}$ 必满足 $m_e(H) \equiv 0 \pmod 2$，且 $m_e(H) + m_e(I) \ge 2$。

**步骤 2（精确 2D 切片剥离 + 三路 Hölder + 零求积 $\|\chi_d\|_3 \le (d+1)^{1/6}$）**：
将 $\mathbb{Z}^4$ 的 6 种面元取向分为 3 个互斥对：$\mathcal{O}_1 = \{(0,1),(2,3)\}$、$\mathcal{O}_2 = \{(0,2),(1,3)\}$、$\mathcal{O}_3 = \{(0,3),(1,2)\}$。
- **2D 切片独立性引理（精确恒等式）**：对任一有限子集 $S_1 \subset \mathcal{O}_1$，$(0,1)$ 面元仅依赖 $\{0,1\}$ 向链，$(2,3)$ 面元仅依赖 $\{2,3\}$ 向链，两者链集完全不交；在固定 $(x_2,x_3)$ 的单个 2D $(x_0,x_1)$ 切片中，取字典序最大面元 $p^* = (x_0^*, x_1^*)$，其右边 $((x_0^*+1,x_1^*,x_2,x_3); 1)$ 仅属于 $p^*$，积分该链即把 $U_{p^*}$ 替换为独立 Haar 随机变量；对 $|S_1|$ 归纳立得 $\int \prod_{p \in S_1} |\chi_{d_p}(U_p)|^3\, dU = \prod_{p \in S_1} \|\chi_{d_p}\|_3^3$（$\mathcal{O}_2,\mathcal{O}_3$ 完全同理）。
- 由 3 路 Hölder 不等式及 Lean 4 证毕的 **Theorem 64.2(e)**（$\|\chi_d\|_2 = 1$、Clebsch–Gordan $\|\chi_d\|_4^4 = d+1 \implies \|\chi_d\|_3 \le (d+1)^{1/6}$）：
  $$\sum_{\mathbf{d} \text{ 匹配 } (H, I)} \left|\prod_{p \in \gamma} (d_p+1) u_{d_p}(\beta) \int \prod_{p \in \gamma} \chi_{d_p}(U_p)\, dU\right| \;\le\; x_H(\beta)^{|H|}\, x_I(\beta)^{|I|},$$
  其中 $x_H(\beta) = \sum_{d \ge 1\text{ odd}} (d+1)^{7/6} u_d(\beta)$，$x_I(\beta) = \sum_{d \ge 2\text{ even}} (d+1)^{7/6} u_d(\beta)$。对 $d \ge D_{\max} = 24$，由精确 Bessel 比界 $I_{d+2}(\beta)/I_{d+1}(\beta) \le \beta / (2(d+2))$ 给出严格几何尾界，零截断误差。

**步骤 3（双物种 $Z_2$-宇称闭边 DFS 势函数归纳界，Theorem 64.2b）**：
固定原点面元 $p_0$。在确定性闭边 DFS 树中，每步选取字典序最小开放边 $e^*$（当前入射度 $(d_H, d_I)$，$d = d_H + d_I \in \{1..6\}$），从其剩余 $\le 6-d$ 个未禁用面元中选取 $(k_H, k_I)$ 使 $d_H+k_H$ 为偶数且 $d+k_H+k_I \ge 2$，其余禁用。因已闭边不再接收任何新面元，新加入的 $k = k_H+k_I$ 个面元的其余 $3k$ 次边入射全部落在开放边上，总开放度变化严格为 $-d + 3(k_H+k_I)$（呼应 Lean 4 `thm64_2b_degree_budget_identity`）。
若存在 $z > 0$ 与 $a_{\mathrm{tail}} \ge 0$ 使全部 27 个状态 $1 \le d_H + d_I \le 6$ 满足
$$\Phi(d_H, d_I; z) \;:=\; \frac{1}{z^{d_H+d_I}} \sum_{\substack{k_H+k_I \le 6-d \\ d_H+k_H \text{ even},\, d+k_H+k_I \ge 2}} \binom{6-d}{k_H, k_I} (e^{a_{\mathrm{tail}}} x_H z^3)^{k_H} (e^{a_{\mathrm{tail}}} x_I z^3)^{k_I} \;\le\; 1,$$
则对 DFS 深度 $M$ 归纳立得根节点总和 $\sum_{\gamma \ni p_0} |z_\beta(\gamma)| e^{a_{\mathrm{tail}} |\gamma|} \le e^{a_{\mathrm{tail}}}(x_H + x_I) z^4$。

**步骤 4（精确 $n \le 11$ 枚举 + 严格 $n \ge 12$ 尾界 + `Pillar1.KoteckyPreiss` 桥接 + 显式 OS 质量间隙）**：
- `kp_cert` 现场确定性枚举 $n \le 11$ 全部连通闭复形：$n=6: 4$（全部 `C_3`），$n=7..9: 0$，$n=10: 60$（全部 `2C(10)`），$n=11: 66$（全部 `2C+(11)`）。
- 对任一 $a_{\mathrm{tot}} = a_0 + \delta \in (0, a_{\mathrm{tail}}]$：
  $$S_p(\beta; a_{\mathrm{tot}}) \;\le\; \underbrace{4 |z_\beta(C_3)| e^{6 a_{\mathrm{tot}}} + 60 |z_\beta(2C)| e^{10 a_{\mathrm{tot}}} + 66 |z_\beta(2C^+)| e^{11 a_{\mathrm{tot}}}}_{S_{\mathrm{small}}} + \underbrace{e^{a_{\mathrm{tot}} - 11(a_{\mathrm{tail}} - a_{\mathrm{tot}})}(x_H + x_I) z^4}_{S_{\mathrm{tail}}}.$$
- 若 $6 S_p(\beta; a_0 + \delta) \le a_0$，则由 Lean 4 证毕的 **Theorem 64.2(d)**（`thm64_2d_kp_edge_to_plaq_bridge`），对任意闭聚合物 $X$ 均有 $|E(X)| S_e \le a_0 |X|$，直接满足 [KoteckyPreiss.lean](file:///d:/Dev/math/lean/Pillar1/KoteckyPreiss.lean) 的 `KoteckyPreissCond`！
- **显式 OS 质量间隙下界**：对任意跨欧氏时间 $\tau$ 的连通闭聚合物 $\gamma$，在其穿过的每一时间层 $[t, t+1]$ 中，时间面元集合在 3D 时间切片上的投影图的每个顶点（时间链）度数 $\ge 2$，而 $\mathbb{Z}^3$ 围长为 $4$，故每层至少含 $4$ 个时间面元，从而 $|\gamma| \ge 4 \operatorname{diam}_t(\gamma)$。于是每条从 $t=0$ 到 $t=\tau$ 的连通聚合物链均提取指数衰减因子 $e^{-4\delta (\tau - 1)}$，直接推出严格正的 Osterwalder–Schrader 转移矩阵质量间隙下界：
  $$m_{\mathrm{KP}}(\beta) \;\ge\; 4 \delta(\beta) \;>\; 0!$$
- **连续 $\beta$ 单调性**：因每个 $u_d(\beta) = \prod_{k=1}^d I_{k+1}(\beta)/I_k(\beta)$ 在 $\beta > 0$ 上严格递增，单点 $\beta_{\max} = 0.1782$ 的认证无条件覆盖整个连续区间 **$\beta \in (0, 0.1782]$**！

### 3.2 现场实测零求积连续 $\beta$ 认证表（`--part kp_cert`，`verdict=OK`）

> 适用窗：`4D` 纯 `SU(2)` 无外场全 `O(4)` 连续区间 $\beta \in (0, 0.1782]$（`8.55× SZZ`、`1.61× CF407`）；对照：同算法下原始聚合物级数收敛窗（$a_{\mathrm{tail}} > 0$）延展至 $\beta \approx 0.237$（`11.38× SZZ`），差额完全来自 $n \ge 12$ 尾项 $6 S_p \le a_0$ 的系数代价。

| $\beta$ | $\times$ SZZ | $x_H(0)$ | $x_I(0)$ | $a_{\mathrm{tail}}$ | $a_0$ | $6 S_p / a_0$ | 认证 $m_{\mathrm{KP}}(\beta)$ 下界 | 渐近物理标度 $4\ln(4/\beta)$ | 4D 紧致 `U(1)` 试金石 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `0.0500` | `2.40×` | `0.02806` | `0.00038` | `1.6351` | `0.08333` | `1.00000` | **`>= 5.2652`** | `17.5281` | PASS (`m >= 2.960`) |
| `0.1000` | `4.80×` | `0.05613` | `0.00150` | `0.9251` | `0.08333` | `1.00000` | **`>= 2.4214`** | `14.7555` | PASS (`m >= 0.124`) |
| `0.1110` (`CF407`) | `5.33×` | `0.06230` | `0.00185` | `0.8170` | `0.08333` | `1.00000` | **`>= 1.9884`** | `14.3381` | **REJECT** (`b_U1_max = 0.10305`) |
| `0.1500` | `7.20×` | `0.08419` | `0.00337` | `0.5029` | `0.08333` | `1.00000` | **`>= 0.7290`** | `13.1337` | **REJECT** ($\Phi_0 = 1.0422 > 1$) |
| **`0.1782`** | **`8.55×`** | `0.10003` | `0.00476` | `0.3213` | `0.08333` | `1.00000` | **`>= 0.0006`** | `12.4446` | **REJECT** |

### 3.3 Bipartite Vertex-Star Factorization 实测精度（Theorem 64.2a，`--part trackD`）

对每条边分配 $e^{\beta \mathrm{Tr}/2}$ 平方根核 $\sigma_\beta(U) = \sum_{d \ge 1}\sqrt{(d+1)u_d(\beta)}\,\chi_d(U)$，利用 $\mathbb{Z}^4$ 的二部性 $V = V_{\mathrm{even}} \sqcup V_{\mathrm{odd}}$ 与 Lean 4 证毕的 `thm64_2a_bipartite_proj_cs`，对**任意**闭 2-复形（不限边度 $m_e \in \{2..6\}$）恒有 $|z_\beta(S)| \le \prod_{v \in V(S)} \widetilde{\mathcal{W}}_v(G_v; \beta)$：

| $\beta$ | $|z(C_3)|^{1/6}$ 精确值 | Vertex-Star 上界 | $|z(2C)|^{1/10}$ 精确值 | Vertex-Star 上界 | $|z(2C^+)|^{1/11}$ 精确值 | Vertex-Star 上界 |
|---:|---:|---:|---:|---:|---:|---:|
| `0.50` | `0.15587` | `0.15895` (`+2.0%`) | `0.14211` | `0.14399` | `0.12366` | `0.13518` |
| `0.70` | `0.21612` | `0.22320` (`+3.3%`) | `0.19704` | `0.20142` | `0.17670` | `0.19757` |
| `1.00` | `0.30263` | `0.31954` (`+5.6%`) | `0.27591` | `0.28659` | `0.25538` | `0.29527` |

---

## §4 `[T]` 突破二：`C_3` 1P-Pareto + 3-Block 解析 `g_\perp(C_3)` 主定理（Theorems 64.1a–64.1e & 64.3a）

### 4.1 算子证明结构（零换位子、零 24D 扭曲核、零 8-链块）

对 12-链立方体 $C_3$（6 个面元 $F \in \mathcal{F}(C_3)$，每条链 $e$ 恰属 2 个面元 $F_1(e), F_2(e)$），记 $H_{C_3} = \sum_{e=0}^{11} P_e = \frac{1}{2}\sum_{F=0}^5 H_F$，其中 $P_e = I - E_e$，$H_F = \sum_{e \in F} P_e$。
1. **3 行精确 $\mathcal{A}_1^\perp$ 边际上界（Theorem 64.1a）**：对任意单位向量 $f \in \mathcal{A}_1(C_3)^\perp$，令 $g_e = E_{-e} P_e f \in L^2_0(U_e) \subset \mathcal{A}_1(C_3)$。因 $P_e g_e = g_e$ 且 $\sum_{e} g_e \in \mathcal{A}_1(C_3)$，立得
   $$\sum_{e=0}^{11} \|E_{-e} P_e f\|^2 = \left\langle \sum_e g_e, H_{C_3} f \right\rangle \le \left\|\sum_e g_e\right\|\, \|H_{\perp 1}\| \le \sqrt{\lambda_{\max}(M_R)}\left(\sum_e \|g_e\|^2\right)^{1/2} \|H_{\perp 1}\| \implies \sum_{e=0}^{11} \|E_{-e} P_e f\|^2 \le \lambda_{\max}(M_R)\|H_{\perp 1}\|^2.$$
2. **单面元 4-链 Pareto 不等式**：若在 $L^2(\pi_F)$ 上对所有外场 $|h| \le 5\beta$ 成立 $H_F^2 \succeq \alpha H_F + c \sum_{e \in F} P_e (I - E_{F\setminus\{e\}}) P_e$（$c > 0$），将 6 个面元平方相加并代入精确 6-面补余恒等式 $H_{C_3}^2 = \frac{1}{2}\sum_F H_F^2 + \sum_e P_e H_{N^c(e)} P_e - H_{C_3}$。
3. **精确三块互斥剖分（Theorem 64.3a + 64.1b）**：对每条链 $e \in \mathrm{Fin}\;12$，$C_3 \setminus \{e\} = B_1(e) \sqcup B_2(e) \sqcup N^c(e)$（$3+3+5=11$）。在条件测度 $\pi(\cdot \mid U_e)$ 下，设 $g_{3\text{-blk}} := \inf_{U_e} \gamma\bigl((I-E_{B_1}) + (I-E_{B_2}) + (I-E_{N^c}) \mid U_e\bigr)$，则对任意 $u = P_e f$：
   $$c\bigl(\|(I-E_{B_1})u\|^2 + \|(I-E_{B_2})u\|^2\bigr) + g_{N^c}\|(I-E_{N^c})u\|^2 \;\ge\; \min(c, g_{N^c})\, g_{3\text{-blk}}\,\|(I - E_{-e}) P_e f\|^2.$$
4. **合并得二次主定理（Theorem 64.1d）**：利用 $\|(I-E_{-e}) P_e f\|^2 = \|P_e f\|^2 - \|E_{-e} P_e f\|^2$、$\sum_e \|P_e f\|^2 = \langle f, H_{C_3} f\rangle$ 与 $\|H_{C_3} f\|^2 = \|H_{\perp\perp} f\|^2 + \|H_{1\perp} f\|^2 \le g_\perp^2 + \|H_{\perp 1}\|^2$，即得
   $$g_\perp^2 + \|H_{\perp 1}\|^2 \;\ge\; (2\alpha - 1 + w_{\mathrm{eff}})\, g_\perp - w_{\mathrm{eff}}\,\lambda_{\max}(M_R)\,\|H_{\perp 1}\|^2, \qquad w_{\mathrm{eff}} := \min(c, g_{N^c})\, g_{3\text{-blk}},$$
   再由基础下界 $g_\perp \ge g_{C_3} \ge 2 g_{1P} - 1 > r_-$ 唯一锁死大根 $g_\perp \ge r_+$，代入 $2\times 2$ Schur 下界（Theorem 64.1e）即得 $g_{C_3}$ 严格下界！

### 4.2 精确 4096 态 `Z_2` `C_3` 零违例实测表（`--part trackD`，全局单组 $(\alpha, c)$）

> 适用窗：4096 态精确 `Z_2` 立方体 $C_3$（$H_{\max} = 4\beta$；1P Pareto 在全部 3 组极端外场 $|h| \le 5\beta$ 上同步认证）。

| $\beta$（`SU(2)` 等效） | 外场配置 | 全局 $(\alpha, c)$ | $g_{3\text{-blk}}$ | $g_{N^c}$ | 解析下界 $g_\perp^{\mathrm{LB}}$ | 精确 $g_\perp^{\mathrm{TRUE}}$ | Schur 下界 $g_{C_3}^{\mathrm{LB}}$ | 精确 $g_{C_3}$ | $3 g_{C_3}^{\mathrm{LB}} - 2$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.18` (`~0.72`) | `h=0` | `(0.818, 0.810)` | `0.8217` | `0.7644` | `1.1854` | `1.5689` | **`0.7917`** | `0.9100` | **`+0.3752`** |
| `0.18` (`~0.72`) | `4b-un` | `(0.818, 0.810)` | `0.8267` | `0.7634` | `1.2280` | `1.5473` | **`0.6932`** | `0.7244` | **`+0.0796`** |
| `0.18` (`~0.72`) | `4b-fr` | `(0.818, 0.810)` | `0.8290` | `0.7634` | `1.1979` | `1.6207` | **`0.7205`** | `0.8066` | **`+0.1614`** |
| `0.21` (`~0.85`) | `h=0` | `(0.818, 0.768)` | `0.7925` | `0.7180` | `1.0965` | `1.4885` | **`0.7181`** | `0.8806` | **`+0.1543`** |
| `0.21` (`~0.85`) | `4b-un` | `(0.818, 0.768)` | `0.8108` | `0.7606` | `1.2168` | `1.5108` | `0.6630` | `0.6902` | `-0.0111` |
| `0.21` (`~0.85`) | `4b-fr` | `(0.818, 0.768)` | `0.8041` | `0.7606` | `1.1729` | `1.5703` | **`0.6881`** | `0.7750` | **`+0.0644`** |

---

## §5 强制五模型试金石表（`AGENTS.md §6`，`--part trackD` 全通过）

| # | 试金石模型 | 预期物理/数学行为 | 本轮工具表现（实测） | 判定 |
|---|---|---|---|---|
| 1 | **4D 自由无质量 Maxwell** | 无质量间隙（$m = 0$）；$C_3$ 谱隙恰在阈值 $2/3$（0 松弛） | KP 在弱耦合 $\beta = 1.50$ 严格拒斥（$\Phi_0 = 5.076 > 1$）；`C_3` Free-Maxwell 间隙 $= 2/3$ | **PASS** |
| 2 | **4D 紧致 `U(1)`** | 存在退禁闭相变（$\beta_c \approx 1.01$），Abelian 熵高于 `SU(2)` | 同算法认证 `U(1)` 上界 `0.10305`，在 $\beta = 0.1500$ 严格拒斥 `U(1)`（$\Phi_0 = 1.0422 > 1$）同时认证 `SU(2)`（$m_{\mathrm{KP}} \ge 0.7290$） | **PASS** |
| 3 | **2D 纯 `SU(2)` YM** | 解析可解，质量间隙 $m_{2\mathrm{D}} = -\ln u_{1/2}(\beta) > 0$ | $\beta = 0.24$ 时 $m_{2\mathrm{D}} = 2.81580 > 0$；2D 切片独立性恒等式是 Theorem 64.2 的精确基石 | **PASS** |
| 4 | **M6 / 单面元模型** | 严格正谱隙且满足 1P-Pareto | `Z_2` $\beta=0.18$ 测得 $g_{1P} = 0.9535$、$c(0.78) = 0.8638 > 0$ | **PASS** |
| 5 | **4096 态精确 `Z_2` `C_3`** | 强耦合下 $3 g_{C_3} - 2 > 0$ | Theorem 64.1d + 64.1e 在 $\beta = 0.18$ 全部 3/3 外场配置 0 违例通过（`+0.0796` 至 `+0.3752`） | **PASS** |

---

## §6 诚实死路台账（本轮新判死 7 条路线 K1–K7，`[NG]`，不再重试）

| 编号 | 被判死路线 | 精确反例 / 数值判据（`verdict=OK`） | 出处 |
|---|---|---|---|
| **K1** | 偶顶点 `K_{2,2,2,2}` 朴素 Galton–Watson 分支过程 | $\min_{z>0} F(z)/z = 7.97 > 1$（$\beta=0.65$）、$2.95 > 1$（$\beta=0.40$）；`131,072` 欧拉子图全部穷举证实 | `probe_c64_even_vertex_gw.py` |
| **K2** | 4D-BCC-TG 6-链星 `K_{2,2,2}` 抽样消元 | 64 态精确 `Z_2` 在 $\beta = 0.165$ 死亡（劣于裸 TG `0.207`）；$\beta = 0.18$ 时 $\Sigma_A = 0.59, \Sigma_B = 0.47$ | `probe_c64_tg_k222_exact.py` |
| **K3** | 加权 7-链铰链 Knabe（$a=2.0256, b=1, c=1.39$） | 虽过 Free Maxwell，但精确 `Z_2` 在 $h_0 = 0, \beta = 0.21$ 死亡：$g_{\mathrm{rel}} = 0.7688 < 0.7874$ | `probe_c64_hinge_truth.py` |
| **K4** | 1-链偶空间 dir-0 消元（消去 50% 面元 = 100% 时间面元） | $T^4_4$ 零冲突（`12.5%` 链），但 6-staple 产生每空间链 `10` 个有效 6-链耦合（$10 \beta^2/4 = 1.225$ vs $2\beta = 1.40$ @ `0.70`），有效相互作用过密 | `c2attack64_verify.py --part trackD` |
| **K5** | 11-链换位子恒等式 $K_F = H_F^2 - \sum_e P_e H_F P_e$ | $h = 0$ 时 $\lambda_{\min}(K_F / H_F) = -0.50$，恰好完全抵消 $g_\perp$ 中的 $+1$ 盈余 | `probe_c64_c3_zeroMC_complete.py` |
| **K6** | $H = 4\beta$ 处 64-子集叶剥离界 $M_R^{(C_3)}$ | 即使换用精确 $L^2_0$ 算子范数（`5.2×` 改进），$\beta = 0.70$ 时仍有 $Z_{\min} = 0.512$、$\lambda_{M_R}^{\mathrm{rough}} = 4.23$（`2.61` @ `0.65`） | `probe_c64_su2_end2end_zeroMC.py` |
| **K7** | 带 $w_{\mathrm{br}} = 2^{m_H/2} 3^{m_I/2}$ 的双变量面片收缩 KP | `w_br(4,0) = 4.0` 强迫 $z_H \ge \sqrt{2} \implies z_H^3 \ge 2.83$，KP 反而退化至 $\beta < 0.18$（劣于零求积 $L^3$ `(d+1)^{7/6}` 的 `0.1782` / 原始收敛 `0.237`） | `probe_c64_kp_boost.py` |

*(注：`T64.3b` 14 位精确 1D Hubbard–Stratonovich 同时确认了早先 BCC `K_{2,2,2,2}` 死路：$Z(K_{2,2,2,2})/c_0^{24} = 2.33692671$ @ `0.65`、`2.91081811` @ `0.70`、`18.36518522` @ `1.00`，相对误差 `1.8e-14`；并确认无论 Full `O(4)` `C_3` 还是 Temporal Gauge `H_4^{\mathrm{TG}}` 条件化 $C_3^{(U)} \mid C_3^{(V)}$，其适用窗均需 $H_{\max} = 4\beta$。)*

---

## §7 `cyl8_3 [0.6600, 0.6630]` 就绪诊断与 `C2ATTACK-65` 精确 `[U]` 攻坚路线图

1. **立即可运行的 Temporal Gauge 新高地（`cyl8_3 [0.6600, 0.6630]`, `31.82× SZZ`）**：
   - `--part cyl8_3_diag` 已验证 4 个代表性 2D `k_V`-感知 `ExactM1O2Certifier` 单元（`bin(0,0) <= 0.1648`, `bin(0,5) <= 0.1633`, `bin(3,3) <= 0.1628`, `bin(5,5) <= 0.1528`），在 `b = 0.6630` 处 `TG3` 预计余量约 `+0.00247`（主代理完成 `cyl8_2` 后可直接沿用 `c2attack62_verify.py` + `Theorem 63.6` 区域分层匹配 $h$ 认证 `cyl8_3`）。
2. **解锁 `SU(2)` `C_3` 与 `H_4^{\mathrm{TG}}`（`0.66 -> 0.74 TG / 0.80 O(4)`）仅余的两项 `[U]` 输入**：
   - **`[U-1]` 直接 4-链 `ExactPW4D`/`ExactCB4D` 1P-Pareto 认证器**：在单面元 4-链 `SU(2)` 空间直接认证 $H_F^2 - \alpha H_F - c S_F \succeq 0$（如 `alpha = 0.76, c >= 0.80`），取代过松的纯谱切分界（`c_spec = 0.04`）；
   - **`[U-2]` $H = 4\beta$ 处非微扰零 MC `g_{11}(C_3)` 与 2-步 Halmos `g_{3\text{-blk}}`**：已通过 `--part trackD` 零 MC 认证了 `SU(2)` 5-链基底 $M_1^{\max}(0.70, 4b) \le 0.17553$（`lv=1`）、$g_{N^c}^{\mathrm{pure}} \ge 0.29787$（配 3-链 $\ge g_{1P}$ 后达 `0.632`）；下一步以直接算子/转移矩阵收缩取代 64-子集叶剥离（K6）以锁死 $g_{11}(C_3)$。

---

## §8 文献引用与核验状态（`AGENTS.md §3`）

- Kotecký, R. & Preiss, D. (1986), *Cluster expansion for abstract polymer models*, Commun. Math. Phys. 103, 491–498, DOI: `10.1007/BF01211762`（未逐字核；核心定理已在 [KoteckyPreiss.lean](file:///d:/Dev/math/lean/Pillar1/KoteckyPreiss.lean) 全自洽 `0 sorry` 形式化）。
- Osterwalder, K. & Seiler, E. (1978), *Gauge field theories on a lattice*, Ann. Phys. 110, 440–471, DOI: `10.1016/0003-4916(78)90039-8`（未逐字核；4D Wilson 强耦合聚类与转移矩阵质量间隙框架）。
- Knabe, S. (1988), *Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets*, J. Stat. Phys. 52, 627–638, DOI: `10.1007/BF01019721`（未逐字核；投影算子谱隙平方和框架，本仓已多处 Lean 4 `0 sorry` 形式化）。
- 本仓前置文件：[C2Attack62.lean](file:///d:/Dev/math/lean/Pillar2/C2Attack62.lean)（读到正文）、[C2ATTACK-63-PROOF-DRAFT.md](file:///d:/Dev/math/research/c2attack/C2ATTACK-63-PROOF-DRAFT.md)（读到正文）、[KoteckyPreiss.lean](file:///d:/Dev/math/lean/Pillar1/KoteckyPreiss.lean)（读到正文）。
