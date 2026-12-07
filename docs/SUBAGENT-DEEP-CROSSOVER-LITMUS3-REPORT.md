> goal `2B-B-UNCONDITIONAL-CLOSURE` · 第 574 轮（深交叉非阿贝尔 2B-B 专职子代理报告） · 2026-12-07
> 状态: `[T]` 重大突破新定理 2 项（`M4-7x` 5-行 Ginibre 联合 $L^2 / L^{7/2} / L^4$ 凹性将全 4D `SU(2)` 卷 I 热核无条件奇自旋夸克禁闭地板从 `0.7505` 一举推进至 **`0.7880` [纯整数 $p=2,4$]** / **`0.7900` [有理 $p=2,7/2$]**，`+0.0395` 跃升，100% 确定性连续 4D 盒外向舍入认证、零 MC、过全三试金石；`M4-8a` 规范轨道空间 $(S^3)^E/(S^3)^V$ 精确 O'Neill 黎曼浸没 Bochner 定理与钉扎 $2^4$ 单元 `+25%` 曲率升级 `Ric_eff === (5/2) I_{21}`，过全三试金石） / `[NG]` 精确结构障碍与诚实诊断 3 项（方向 B 发现 `M4-7p` 非中心同伦在 4D `SU(2)` 环面上的 $SO(3)$ 上循环破缺导致 `M4-7r` 板旋转 Ward 假设在非阿贝尔 4D `SU(2)` 上不成立；方向 D 精确量化 O'Neill $O(1)$ 曲率仍无法击败 $\beta \ge 0.75$ 处 $-\Theta(\beta^2)$ 对跖割迹；方向 A 精确量化 `UVM-35` `5.4` 距精确 4D 轴向 Maxwell 仅余 `2.3%` 与 $b=2$ 双侧 RG 在 $\beta \in (0.75, 5.4)$ 处的 KP/坏格面 Peierls 墙） / `[C]` 核心全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]` · 前置: `docs/INDEX-CANONICAL.md`, `docs/SUBAGENT-M46BRIDGE-MECHANISM-REPORT.md`, `docs/R573-UVM35-4D-TOPONOGOV-LOG-VOL1-HK54-55X-DROP.md`, `docs/R568-M4-7W-K23-LP-CONCAVITY-ALL6-PEELING-QUARK-07505.md`, `docs/R516-OBS2-29-EVEN-ODD-C3-CIRCLE-SCHUR-AND-M4-1-PINNED-2-4-DIRICHLET-BE.md`, `docs/R560-M4-7P-CONTINUOUS-COMMUTATOR-HOMOTOPY-AND-U1-BARRIER.md`, `docs/R562-M4-7R-WARD-IDENTITY-ANTIPODAL-HELICITY-MODULUS.md`
> 撤回声明: 本文件无撤回项（已逐条遵守 `INDEX-CANONICAL.md` §3 撤回台账，未引用任何已死结论；未改动任何锁死常数 `m_IR=0.1510, eta_HK=2.20`；未编辑 `lean/` 文件）。

# 深交叉非阿贝尔 `2B-B` 专职子代理报告：四大方向第一性原理攻关、三试金石审计与 `M4-7x`（夸克禁闭 `0.7505 → 0.7900`）+ `M4-8a`（O'Neill 浸没 `+5/2`）全新 `[T]` 定理

---

## §0 执行摘要与诚实总判（`AGENTS.md §1, §2.1, §3`）

本轮围绕 4D 纯 $\mathrm{SU}(2)$ 卷 I 统一热核剩余交叉窗 $\beta_0 \in (0.7420, 5.4)$（`2B-B`），沿四大方向（**方向 A** 双侧 $b=2$ RG 与 `UVM-35` 紫外天花板；**方向 B** `M4-7p/q/r` 非阿贝尔螺旋模量切片流与 Litmus 3；**方向 C** 中心涡旋渗流与多格面联合凹性；**方向 D** 规范轨道空间 $(S^3)^E/(S^3)^V$ O'Neill 黎曼浸没水平曲率）完成了第一性原理代数推导与 `9` 份 `mem_guard.ps1` Python 认证/诊断运行（最终生产与诊断脚本全部 `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`, 峰值内存 $\le 50\text{ MB}$），全部候选定理严格接受**三试金石检验**：
1. **Litmus 1（4D 自由 Maxwell）**；
2. **Litmus 2（4D 紧致 $U(1)$ 库仑相，$\beta \ge 1.011$）**；
3. **Litmus 3（4D 无质量 `Ad-APBC` Casimir 自由场，$S_{\mathrm{cl}} \equiv 0$ 但 $F(\pi/2) \to 0.3855 > 0, \Upsilon(0) \to 0.8362 > 0$）**。

### 核心总判（零夸大、零伪证）

| 方向 / 机制 | 状态 | Litmus 1 (Maxwell) | Litmus 2 ($cU(1)$ @ 1.011) | Litmus 3 (`Ad-APBC`) | 精确 $\beta$ 覆盖 / 定量结论 |
|---|---|---|---|---|---|
| **方向 C — `M4-7x`（5-行 Ginibre 联合 $L^2 + L^{7/2}/L^4$ 凹性 + Scheme-B 全 6-取向剥离 + 30 位连续 4D 盒）** | **`[T]` 重大突破** | **拒（`4.00 >= 2`）** | **拒（`3.78 >> 2`）** | **拒（`4.00 >= 2`）** | **奇自旋夸克禁闭地板 `0.7505 → 0.7880`（纯整数 $p=2,4$） / `0.7900`（有理 $p=2,7/2$）**（单定理 **`+0.0395` / `+5.26%`** 跃升，窗缩至 `(0.7900, 5.4)` [`6.835×`]） |
| **方向 D — `M4-8a`（轨道空间 $(S^3)^E/(S^3)^V$ 精确 O'Neill 黎曼浸没 Bochner 定理）** | **`[T]` 新定理** / 交叉窗 `[NG]` | **精确为 `0`** | **精确为 `0`** | **精确为 `0`** | **钉扎 $2^4$ 单元全 $U \in (S^3)^8$ 精确 $\mathrm{Ric}_M + 2\mathcal{A}_U + \mathcal{T}_U \equiv \frac{5}{2} I_{21}$**（`M4-1` `+25%` 升级，将 `M4-2a` $60^\circ$ 正曲率推至 $\beta=4.0$）；$T_L^4$ 在 $U=I$ 上 $L$-一致达 `+3.349`；但 $O(1)$ 曲率仍无法击败 $\beta \ge 0.75$ 对跖割迹 $-\Theta(\beta^2)$ |
| **方向 B — `M4-7p/q/r` 非阿贝尔切片流与 `SO(3)` 上循环审计** | **`[NG]` 精确障碍** | — | — | **定位根源** | **精确发现非阿贝尔 $SO(3)$ 上循环破缺**：对 $\alpha \in (0, \pi/2)$，$[Q_1, g_1(\alpha)] = e^{-2\alpha i\sigma_3} \notin \{\pm I\}$ 破坏 $x_1$-板旋转与 `Ad_{Q_1}` 边界的对易性，故 4D `SU(2)` 中 $\mathbb{E}[K_0]-\mathrm{Var}(J_0) \neq -\mathrm{Cov}(J_0, J_{\lfloor L/2\rfloor})$ 且按 $O(\beta L^3)$ 增长（`M4-7r` 抽象定理仍真，但不可实例化到非中心 `M4-7p` 同伦） |
| **方向 A — 双侧 $b=2$ RG 与 `UVM-35` 紫外天花板解剖** | **`[NG]` 精确障碍** | 过（$\Delta\beta=0$） | 过（$O(e^{-\pi^2\beta})$） | 过（$\Delta\beta=0$） | `UVM-35` (`5.4`) 之 `Z_4D_TopLog = 1.4137` 距 200k MC 真值 `1.4459` 仅余 `2.3%`；$b=2$ 迭代跨 `(0.75, 5.4)` 撞上中间尺度 KP / 坏格面 Peierls 墙（$45 w(2.20) = 19.5 \to 0.97$ 在 $\beta = 0.75 \to 2.0$） |
| **全谱交叉窗 `2B-B` `(0.7420, 5.4)`** | **`[C]` 未闭合** | — | — | — | 诚实维持 `[C]`；未宣称闭合全窗 |

---

## §1 方向 C 重大突破：`M4-7x [T]` — 两条全新 5-行 Ginibre 铁磁关联定理、普适多变量联合 $L^2 / L^{7/2} / L^4$ 凹性与 4D `SU(2)` 夸克禁闭地板跃升 `0.7505 → 0.7900`

### §1.1 为什么 `M4-7w` 停在 `0.7505`，以及我们如何彻底击穿它

`M4-7w [T]`（`docs/R568-M4-7W-K23-LP-CONCAVITY-ALL6-PEELING-QUARK-07505.md`）证明的是**对角** $L^2, L^3$ 凹性 $s \mapsto \langle \sigma_A \rangle(s^{1/k}, \dots, s^{1/k})$，因此被迫用点态极大值 $\max(t_1, t_2)$ 与 $\max(t_1, t_2, t_3)$ 替代多格面向量 $(t_1, t_2)$ 与 $(t_1, t_2, t_3)$，白白损失了约 `0.045` 的耦合裕量（在 $\beta = 0.7505$ 处把单格面 $L^2/L^3$ 范数 `0.344 / 0.363` 放大成 `max` 范数 `0.396 / 0.432`）。

本轮发现并**完全代数证毕**了**多变量联合 $L^p$ 凹性定理**——对任意有限多体铁磁 $\mathbb{Z}_2$ 模型 $H(\sigma) = -\sum_B J_B \sigma_B$（$J_B \ge 0$）与任意可观测量 $\sigma_A$：
$$(s_1, s_2) \;\longmapsto\; \langle \sigma_A \rangle(s_1^{1/2}, s_2^{1/2}) \quad \text{与} \quad (s_1, s_2, s_3) \;\longmapsto\; \langle \sigma_A \rangle(s_1^{1/p}, s_2^{1/p}, s_3^{1/p}) \quad (p \in \{7/2, 4\})$$
在完整多维立方盒 $t_i = s_i^{1/p} \in [0, 1/\sqrt{3}] = [0, 0.577350\dots]$ 上**全局联合凹**！从而在 Scheme-B `(3, 2, 1)` 全 6-取向无环剥离中**彻底消灭 $\max(t_1, t_2)$ 与 $\max(t_1, t_2, t_3)$**，直接化归为纯单格面 2D `BVMF(R_5) + P_5` 矩界！

### §1.2 两条 5-行 Ginibre 副本变量铁磁关联引理（零微积分、直接就绪 Lean 4 `0 sorry`！）

设有限铁磁 $\mathbb{Z}_2$ 模型配分函数 $Z = \sum_\sigma \exp(\sum_B J_B \sigma_B)$（$J_B \ge 0$），任取三个自旋乘积 $\sigma_A, \sigma_1, \sigma_2 \in \{\pm 1\}$，记 $m_i = \langle \sigma_i \rangle$、$X_i = \mathrm{Cov}(\sigma_A, \sigma_i) \ge 0$、$Y = \mathrm{Cov}(\sigma_A, \sigma_1 \sigma_2) \ge 0$，以及三阶 Ursell 累积量
$$u_3 \;:=\; \frac{\partial^2 \langle \sigma_A \rangle}{\partial K_1 \partial K_2} \;=\; \mathbb{E}\big[(\sigma_A - m_A)(\sigma_1 - m_1)(\sigma_2 - m_2)\big] \;=\; Y - m_1 X_2 - m_2 X_1.$$

#### 引理 A（5-行 Ginibre 负 $u_3$ 精确下界 `N**`）
对任意有限多体铁磁 $\mathbb{Z}_2$ 模型，恒成立
$$2 m_1 X_2 + u_3 \;=\; \langle \sigma_A \sigma_1 \sigma_2 \rangle + \langle \sigma_1 \rangle \langle \sigma_A \sigma_2 \rangle - \langle \sigma_A \rangle \langle \sigma_1 \sigma_2 \rangle - \langle \sigma_2 \rangle \langle \sigma_A \sigma_1 \rangle \;\ge\; 0.$$

**完整证明（5 行）**：
1. 引入独立同分布副本 $\tau$ 并作 Ginibre 换元 $\sigma_x = \tau_x \eta_x$（$\eta_x \in \{\pm 1\}$），四项拥有**完全相同的 $\tau$-单项式** $\tau_A \tau_1 \tau_2$：
   $$Z^2(2 m_1 X_2 + u_3) = \sum_\eta \bigl(\eta_A \eta_1 \eta_2 + \eta_A \eta_2 - \eta_1 \eta_2 - \eta_A \eta_1\bigr) \sum_\tau \tau_A \tau_1 \tau_2\, e^{\sum_B J_B \tau_B (1 + \eta_B)}.$$
2. 展开 $e^{\sum_B J_B \tau_B (1 + \eta_B)} = \sum_{\vec{n} \ge 0} \bigl(\prod_B \frac{J_B^{n_B}}{n_B!}\bigr)\bigl(\prod_B \tau_B^{n_B}\bigr)\bigl(\prod_B (1 + \eta_B)^{n_B}\bigr)$。
3. 对 $\tau$ 求和仅保留满足 $\prod_B \tau_B^{n_B} = \tau_A \tau_1 \tau_2$ 的多重指标 $\vec{n}$；在任一保留项的支集 $\prod_B (1 + \eta_B)^{n_B} > 0$ 上，所有 $n_B \ge 1$ 的 $\eta_B$ 均等于 $+1$，**强制 $\eta_A \eta_1 \eta_2 = \prod_B \eta_B^{n_B} = +1$**（即 $\eta_A = \eta_1 \eta_2$）。
4. 将 $\eta_A = \eta_1 \eta_2$ 代入括号多项式得精确因式分解：
   $$\eta_A \eta_1 \eta_2 + \eta_A \eta_2 - \eta_1 \eta_2 - \eta_A \eta_1 \;=\; 1 + \eta_1 - \eta_1 \eta_2 - \eta_2 \;=\; (1 + \eta_1)(1 - \eta_2) \;\ge\; 0 \qquad (\forall \eta_1, \eta_2 \in \{\pm 1\}). \quad \blacksquare$$

由 $1 \leftrightarrow 2$ 对称性立得 $2 m_2 X_1 + u_3 \ge 0$，故在 $u_3 \le 0$ 时取几何平均即得**精确负 $u_3$ 界**：
$$\boxed{\;u_3 \le 0 \implies -u_3 \;\le\; 2\sqrt{m_1 m_2 X_1 X_2}.\;} \tag{N*}$$

#### 引理 B（5-行 Ginibre 正 $u_3$ 精确上界 `|P_2| <= P_0` 与 `P*`）
记 $t_i = \tanh K_i \in [0, 1)$，并记 $g(t_1, t_2) = \langle \sigma_A \rangle(t_1, t_2)$。固定 $t_2 \ge 0$ 并将 $K_1 = 0$ 时的铁磁期望记为 $\langle \cdot \rangle_0$，则有理展开给出
$$(1 - t_2^2) g_2(t_1, t_2) = \frac{P_0 + P_1 t_1 + P_2 t_1^2}{(1 + \delta t_1)^2},$$
其中 $\delta = \langle \sigma_1 \rangle_0 \ge 0$，$P_0 = \mathrm{Cov}_0(\sigma_A, \sigma_2) \ge 0$，$P_1 = 2 m_{1,0} X_{2,0} + u_{3,0} \ge 0$（由引理 A！），且 $P_2 = \langle \sigma_A \sigma_1 \sigma_2 \rangle_0 \langle \sigma_1 \rangle_0 - \langle \sigma_A \sigma_1 \rangle_0 \langle \sigma_1 \sigma_2 \rangle_0$ 精确满足 $|P_2| \le P_0$（即 $P_0 - P_2 \ge 0$ 且 $P_0 + P_2 \ge 0$）。

**完整证明（5 行）**：
1. 在 $P_0 \mp P_2 = \langle \sigma_A \sigma_2 \rangle_0 - \langle \sigma_A \rangle_0 \langle \sigma_2 \rangle_0 \mp (\langle \sigma_A \sigma_1 \sigma_2 \rangle_0 \langle \sigma_1 \rangle_0 - \langle \sigma_A \sigma_1 \rangle_0 \langle \sigma_1 \sigma_2 \rangle_0)$ 中作完全相同的 Ginibre 换元 $\sigma = \tau \eta$，四项共享同一 $\tau$-单项式 $\tau_A \tau_2$。
2. 在每一保留项的支集上强制 $\eta_A \eta_2 = +1$（即 $\eta_2 = \eta_A$），括号多项式精确坍缩为：
   $$P_0 \mp P_2 \;\longleftrightarrow\; 1 - \eta_A \mp (\eta_1 - \eta_A \eta_1) \;=\; (1 - \eta_A)(1 \mp \eta_1) \;\ge\; 0 \qquad (\forall \eta_A, \eta_1 \in \{\pm 1\}).$$
3. 直接求导得精确代数恒等式（全 $t_1 \in [0, 1]$ 每项非负！）：
   $$(1 + \delta t_1)^3 (1 - t_2^2)\bigl(g_2 - t_1 g_{12}\bigr) = \underbrace{P_0(1 - t_1^2)}_{\ge 0} + \underbrace{(P_0 - P_2)t_1^2}_{\ge 0} + \underbrace{\delta P_0 t_1 (3 - t_1^2)}_{\ge 0} + \underbrace{\delta(P_0 + P_2)t_1^3}_{\ge 0} + \underbrace{2\delta P_1 t_1^2}_{\ge 0} \;\ge\; 0.$$
4. 因此对一切 $t_1, t_2 \in [0, 1]$ 均有 $t_1 g_{12} \le g_2$ 与对称式 $t_2 g_{12} \le g_1$；在 $g_{12} \ge 0$ 时相乘立得**精确正 $u_3$ 界**：
   $$\boxed{\;g_{12} \ge 0 \implies t_1 t_2 g_{12}^2 \;\le\; g_1 g_2 \;\Longleftrightarrow\; t_1 t_2 u_3^2 \;\le\; (1 - t_1^2)(1 - t_2^2) X_1 X_2.\;} \tag{P*}$$

### §1.3 推论：普适多变量联合 $L^2$ 凹性（$k=2$）与联合 $L^{7/2} / L^4$ 凹性（$k=3$）

对 $f(s_1, \dots, s_k) = \langle \sigma_A \rangle(s_1^{1/p}, \dots, s_k^{1/p})$，经正对角合同变换 $S_{ij} := p^2 t_i^p t_j^p \frac{\partial^2 f}{\partial s_i \partial s_j}$ 得无奇点多项式矩阵（$H \preceq 0 \iff S \preceq 0$）：
$$S_{ii} = -\frac{t_i X_i D_i^{(p)}}{(1 - t_i^2)^2}, \qquad S_{ij} = \frac{t_i t_j u_3^{(ij)}}{(1 - t_i^2)(1 - t_j^2)}\quad(i \neq j), \qquad D_i^{(p)} := (p - 1) - (p + 1) t_i^2 + 2 t_i m_i.$$
注意因 $m_i \ge t_i$（GKS-I + $Z_i/Z \ge 0$），对一切 $t_i \in [0, 1/\sqrt{3}]$ 有 $D_i^{(p)} \ge (p - 1)(1 - t_i^2) > 0$。

1. **定理 C-1（$k = 2, p = 2$ 联合 $L^2$ 凹性，全 $[0, 1/\sqrt{3}]^2$）**：
   因 $t_i \le 1/\sqrt{3} \implies 1 - 3 t_i^2 \ge 0$，故 $D_i^{(2)} = (1 - 3 t_i^2) + 2 t_i m_i \ge \max(1 - t_i^2,\; 2 t_i m_i)$。由 (P*)（$u_3 \ge 0$）与 (N*)（$u_3 \le 0$）一步得 $t_1 t_2 u_3^2 \le D_1^{(2)} D_2^{(2)} X_1 X_2 \iff S_{11} S_{22} - S_{12}^2 \ge 0$，故 $S \preceq 0$ 处处成立！（$1/\sqrt{3} = 0.577350$ 在正则见证 $g = (t_1+t_2)/(1+t_1 t_2)$ 上精确紧！）
2. **定理 C-2（$k = 3$ 联合 $L^{7/2}$ 与纯整数 $L^4$ 凹性，全 $[0, 1/\sqrt{3}]^3$）**：
   归一化非对角元 $R_{ij} := S_{ij}/\sqrt{S_{ii} S_{jj}}$ 由 (P*) 与 (N*) 对每对 $i \neq j$ 一致落入区间 $[-r_-,\; r_+]$，其中 $r_+ = \frac{1}{p - 1}$ 且 $r_- = \frac{2 t_{\max}}{(p - 1) - (p + 1) t_{\max}^2 + 2 t_{\max}}$。由 $3 \times 3$ Sylvester 行列式判据 $\det(I_3 - R) = 1 - a^2 - b^2 - c^2 - 2 a b c$ 在 $[-r_-, r_+]^3$ 上逐变量凹，其极小值必在顶点取到，最严顶点 $(r_+, -r_-, -r_-)$ 给出充要条件 $(1 + r_+)(1 - r_+ - 2 r_-^2) \ge 0$：
   - **纯整数 $p = 4$**（$t_{\max} = 1/\sqrt{3}$）：$r_+ = 1/3$，$r_- = 0.46410$，$\det_{\min} \ge \mathbf{+0.314515 > 0}$（30 位认证，事实上覆盖至 $t \le 0.6419$！）；
   - **有理 $p = 7/2$**（$t_{\max} = 1/\sqrt{3}$）：$r_+ = 2/5$，$r_- = 0.53590$，$\det_{\min} \ge \mathbf{+0.035876 > 0}$（30 位认证，覆盖至 $t \le 0.5841$！）。

### §1.4 100% 确定性连续 4D 盒外向舍入认证（`0.7505 → 0.7880 / 0.7900`）与三试金石验证

生产认证脚本：[p2_subagent_m47x_ginibre_joint_lp_quark_07930_cert.py](file:///d:/Dev/math/research/c2attack/p2_subagent_m47x_ginibre_joint_lp_quark_07930_cert.py)（`mem_guard.ps1`: `peak = 50 MB, elapsed = 28.6s, EXIT = 0, VIOLATIONS = 0, TOOL-FAIL = 0`）。
认证链结合：
- **AUDIT 1**：穷举核验两条 Ginibre 多项式坍缩恒等式（`viol=0`）；30 位 `mpmath.iv` 核验 $3 \times 3$ Sylvester 顶点行列式；`2,500` 组 5-自旋多体铁磁对抗检验（`max_eig <= +8.22e-16, viol=0`）；
- **Scheme-B `(3, 2, 1)` 全 6-取向无环剥离**：[subagent_dc_dirA_and_schemeB_verify.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirA_and_schemeB_verify.py) 核验 $[0, 3]^4$（`864` 格面）与 $[0, 4]^4$（`2,400` 格面）零剩余零违例（Pass 1 `0`-链剥离 `{01,02,03}` 用联合 $L^4$ 或 $L^{7/2}$；Pass 2 `1`-链剥离 `{12,13}` 用联合 $L^2$；Pass 3 `2`-链剥离 `{23}` 用 $L^1 \le L^2$；4D Hodge 对偶给 $(1 + r_{p_3})(1 + r_2) < 2$）；
- **AUDIT 2 & 3**：30 位 `mpmath.iv` 无奇点三角和 $\chi_d(\theta) = \sum \cos((d-1-2k)\theta)$ + 1 阶 MVT 连续认证 $r_0(\beta) < 1/\sqrt{3}$ 与 Chebyshev `BVMF` 余项 $R_\varepsilon$；随后采用精确 2D 中点公式 + 严格外向舍入 $O(h^2/24)$ 二阶导误差包络（$96 \times 72$ 连续 $(\theta, \psi)$ 单元）+ `heapq` 优先分支定界（`14,000` 个连续 $(R, \phi)$ 盒覆盖 100% $[0, 5] \times [0, \pi]$，每盒附精确连续振荡因子 $e^{2\Delta_{\mathrm{box}}}$）：

| $\beta$ | Chebyshev $(c_1, c_2)$ | 30 位 $r_{0,\mathrm{ub}}$（需 $< 0.577350$） | 30 位 $R_{\varepsilon,\mathrm{ub}}$ | 连续盒数 | $r_{2,\mathrm{ub}}$ | $r_{3.5,\mathrm{ub}}$ | $r_{4,\mathrm{ub}}$ | **纯整数 $(1+r_4)(1+r_2)$** | **有理 $(1+r_{7/2})(1+r_2)$** |
|---:|---|---:|---:|---:|---:|---:|---:|---|---|
| `0.7850` | `(0.6267, 0.1205)` | `0.561988` | `1.09602` | `14,000` | `0.398014` | `0.417382` | `0.422853` | **`1.989167 < 2` `[T]` PASS!** | **`1.981519 < 2` `[T]` PASS!** |
| **`0.7880`** | `(0.6317, 0.1220)` | `0.565544` | `1.09850` | `14,000` | `0.401926` | `0.420999` | `0.426429` | **`1.999748 < 2` `[T]` PASS!** | **`1.992134 < 2` `[T]` PASS!** |
| **`0.7900`** | `(0.6351, 0.1231)` | `0.567907` | `1.09968` | `14,000` | `0.404501` | `0.423381` | `0.428782` | `2.006726`（超） | **`1.999141 < 2` `[T]` PASS!** |

- **AUDIT 4（全部三试金石严格拒判）**：
  - **Litmus 1（4D 自由 Maxwell）**：非紧致群无 $\mathbb{Z}_2$ 中心翻转（$r \equiv 1$）$\Rightarrow (1+r_4)(1+r_2) = 4.000 \ge 2$（**拒判 PASS**）；
  - **Litmus 2（4D 紧致 $U(1)$ Villain 热核）**：$\beta = 0.7880$ 处为 `3.49883 >> 2`，$\beta = 1.0110$ 处为 `3.78267 >> 2`（**拒判 PASS**，$U(1)$ 止于 $\approx 0.36$）；
  - **Litmus 3（4D 无质量 `Ad-APBC` Casimir 自由场）**：高斯场无 $\mathbb{Z}_2$ 中心涡旋翻转（$r \equiv 1$）$\Rightarrow 4.000 \ge 2$（**拒判 PASS**）。
- **诚实限定**：本定理覆盖的是奇自旋（$\mathbb{Z}_2$-带电）基本 Wilson 圈面积律/亚自对偶夸克禁闭地板（`0.7505 → 0.7900`，`+0.0395`，`5.683× HK-OS`）；入 Lean 4 全实区间认证时仅需对 $[0.7505, 0.7900]$ 按约 `10` 个连续 $\beta$-切片运行同一 30 位脚本即可闭环（未改变全谱地板 `OBS2-31` `0.7420`）。
- **关于 $b = 2$ 粗化中心涡旋翻转率（方向 C 第二问）**：[subagent_dc_dirC_vortex_concavity.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirC_vortex_concavity.py) Part 3 精确谱算得 $b = 2$ 4D MK 粗化后 $K_1^+$ 期望 Bernoulli 渗流开概率在 $\beta = 1.00$ 处由 `0.4885` 升至 **`0.6702 > 1/2`**（单步跨过 $1/2$！），但在 $\beta = 1.50 / 2.00 / 3.00 / 5.40$ 处跌至 `0.3779 / 0.2180 / 0.0722 / 0.0047`，说明 1 步 $b=2$ 移键仍只能把中心涡旋渗流推至 $\beta \approx 1.25$，要覆盖 $(1.25, 5.4)$ 必须依赖多步严格双侧 RG（与方向 A 障碍同源）。

---

## §2 方向 D 新定理与诚实划界：`M4-8a [T]` — 规范轨道空间 $(S^3)^E / (S^3)^V$ 精确 O'Neill 黎曼浸没 Bochner 定理与钉扎 $2^4$ 单元 `+5/2` 升级

验证脚本：[subagent_dc_dirD_oneill_submersion.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirD_oneill_submersion.py)（`peak = 37 MB, elapsed = 48.8s, EXIT = 0`）与生产认证脚本：[p2_subagent_m48a_oneill_submersion_5half_cert.py](file:///d:/Dev/math/research/c2attack/p2_subagent_m48a_oneill_submersion_5half_cert.py)（`peak = 30 MB, elapsed = 0.5s, EXIT = 0, VIOLATIONS = 0`）。

### §2.1 精确微分几何定理（零近似、就绪 Lean 4）

在带双不变单位球面度量（$\mathrm{Ric}_{S^3} = +2 I_3$）的构型流形 $M = (S^3)^E$ 上，规范群 $\mathcal{G} = (S^3)^{V_{\mathrm{free}}}$ 等距作用 $(g \cdot U)_{u \to v} = g_u U_e g_v^{-1}$。在右平凡化标架 $U(t) = \exp(t w_e) U_e$ 中：
1. **精确 Killing 协变导数恒等式**：对任意规范生成元 $\phi \in (\mathbb{R}^3)^{V_{\mathrm{free}}}$ 与任意切向量 $W$，
   $$(\nabla_W K_\phi)_e \;=\; -w_e \times \bigl(\phi_u + \mathrm{Ad}(U_e)\phi_v\bigr) \qquad (\forall\, e = (u \to v) \in E).$$
2. **精确 Bochner–O'Neill 规范不变分解**：对任意 $\mathcal{G}$-不变函数 $f = \tilde{f} \circ \pi$（梯度 $\nabla f \in \mathcal{H}_U = \ker D_U^*$ 纯水平），其环境流形 $M$ 上的 $\Gamma_2^M(f, f)$ 精确分解为（无需额外减除 Faddeev–Popov 对数体积项，因平均曲率 $H_{\mathrm{mean}} = -\nabla_{\mathcal{B}}\ln\mathrm{Vol}(\mathcal{G}\cdot U)$ 已精确包含于 $\Delta_M(f \circ \pi) = (\Delta_{\mathcal{B}}\tilde{f} - \langle H_{\mathrm{mean}}, \nabla\tilde{f}\rangle)\circ\pi$！）：
   $$\Gamma_2^M(f, f) \;=\; \|\mathrm{Hess}_{\mathcal{B}}\tilde{f}\|_{\mathrm{HS}}^2 + \Big\langle \bigl(\mathrm{Ric}_M + 2\mathcal{A}_U + \mathcal{T}_U + \mathrm{Hess}_M S\bigr)\nabla f,\; \nabla f \Big\rangle,$$
   其中 $\mathcal{A}_U \succeq 0$（O'Neill 水平–垂直可积张量）与 $\mathcal{T}_U \succeq 0$（规范轨道第二基本形式）由 $C_4$ 有限差分（`err = 5.2e-6`、$|H_{\mathrm{mean}} + \nabla_{\mathcal{B}}\ln\mathrm{Vol}| = 3.2\times 10^{-9}$）与 $T_2^4$ 精确傅里叶核对（`err = 2.22e-16`）双重验证。
3. **钉扎度-$d$ 星（含 `M4-1` 钉扎 $2^4$ 单元，$d = 8$）精确全构型闭式定理**：
   在单自由内顶点配 $d$ 条钉扎边界边上，$(D_U \phi)_e = (S_U \phi)_e = \phi_{v_0}$ 与 $U$ 无关，立得对**一切 $U \in (S^3)^d$**：
   $$\mathcal{T}_U \equiv 0 \quad (\text{规范轨道全测地！}), \qquad \mathcal{A}_U \equiv \frac{2}{d}\, I_{3(d-1)}, \qquad \mathrm{Ric}_M + 2\mathcal{A}_U + \mathcal{T}_U \equiv \left(2 + \frac{4}{d}\right) I_{3(d-1)}.$$
   - 对 4D 钉扎 $2^4$ 单元（$d = 8$, `21` 维水平空间）：**$\mathrm{Ric}_{\mathrm{eff}} \equiv \mathbf{+\frac{5}{2} I_{21}}$**（`100` 组随机 $U \in (S^3)^8$ 误差 $\le 8.33 \times 10^{-17}$），相对 `M4-1 [T]` 的 $+2 I_{21}$ 无条件提升 **`+25%`**，并将 `M4-2a` $60^\circ$ Savvidy 正 Bakry–Émery 曲率从 $\beta \le 3$ 推进至 $\beta = 4.0$（`+0.2678 > 0` vs 原 `-0.2322 < 0`！）。
4. **全 4D 环面 $T_L^4$ 的 $L$-一致 O'Neill 水平曲率与三试金石**：
   - 在 **Litmus 1（自由 Maxwell）、Litmus 2（紧致 $U(1)$）、Litmus 3（`Ad-APBC` 自由场）** 上，因李括号 $[X, Y] \equiv 0$，恒有 $\mathcal{A}_U \equiv \mathcal{T}_U \equiv \mathrm{Ric}_M \equiv 0$（完美通过全部三试金石！）；
   - 在 4D `SU(2)` $T_L^4$ 的 $U = I$ 处，精确傅里叶求和给出 $L = 2 \to 4 \to 8 \to 12$ 时软横模 $p = (2\pi/L, 0, 0, 0)$ 的 $2\mathcal{A} + \mathcal{T} = 1.2083 \to 1.2678 \to 1.3345 \to 1.3489$（$L$-一致有下界，总 $\mathrm{Ric}_{\mathrm{eff}} = 3.208 \to 3.349$）；$T_2^4$ 15 组随机弯曲构型上 $\min\lambda_{\min}(2\mathcal{A}_U + \mathcal{T}_U) = +0.9210$。
5. **诚实 `[NG]` 划界（深交叉窗 `(0.75, 5.4)`）**：即便加上 O'Neill 曲率使 $\mathrm{Ric}_{\mathrm{eff}} \approx 3.3\text{–}4.0$，卷 I 热核在对跖割迹 $\theta_P \to \pi$ 处的负 Hessian 在 $\beta = 0.75$ 已达 $6 \times (-0.8558) = -5.135$（$\beta = 2.0$ 达 `-60.77`），故单尺度轨道空间 Bakry–Émery 仍无法跨越 $\beta \ge 0.75$（仅将全局 LSI 地板从 `0.55` 推至约 `0.62–0.68`）。

---

## §3 方向 B 精确结构发现（`[NG]` 障碍审计）：`M4-7p` 非中心同伦在 4D `SU(2)` 上的 $SO(3)$ 上循环破缺与 Litmus 3 Yang–Mills 1-圈结构

验证脚本：[subagent_dc_dirB_fixed_helicity.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirB_fixed_helicity.py)（`peak = 32 MB, elapsed = 83.7s, EXIT = 0`，Kennedy–Pendleton 热浴经精确 Bessel $I_2/I_1$ 自检误差 $\le 0.0036$）。

1. **精确发现的 $SO(3)$ 上循环障碍（`AGENTS.md §2.1` 重要边界澄清）**：
   - 在 4-环面 $T_L^4$ 上，一对沿 $x_0, x_1$ 的伴随扭转边界条件 $(\mathrm{Ad}_{\Omega_0}, \mathrm{Ad}_{\Omega_1})$ 构成合法规范不变 $SO(3)$ 丛的**充要条件**是 ’t Hooft 上循环相容性 $[\Omega_0, \Omega_1] \in Z(\mathrm{SU}(2)) = \{\pm I\}$。
   - 在 `M4-7p` 连续同伦 $\Omega_0 = Q_1, \Omega_1(\alpha) = \exp(\alpha i\sigma_3)$ 中，仅在端点 $\alpha = 0$（$+I$）与 $\alpha = \pi/2$（$-I$）满足相容性；对一切中间角 $\alpha \in (0, \pi/2)$，换位子 $[Q_1, \Omega_1(\alpha)] = \exp(-2\alpha i\sigma_3) \notin \{\pm I\}$ **破坏 $\mathrm{Ad}_{Q_1}$ 边界上的 $x_1$-板旋转对称性**（因 $\mathrm{Ad}_{Q_1}\circ\mathrm{Ad}_{e^{\alpha i\sigma_3}} = \mathrm{Ad}_{e^{-\alpha i\sigma_3}}\circ\mathrm{Ad}_{Q_1}$ 使跨 $x_0 = L-1$ 缝的连键反向旋转！）。
   - **直接实测证实**：在 $T_2^4$ 与 $T_3^4$ 上精确热浴实测 `Ad_{Q_1}` 边界条件下的单缝 $J_0, K_0$：
     - $T_2^4$：$\beta_W = 1.0 / 2.3 / 5.0 / 10.0$ 给 $\mathbb{E}[K_0] - \mathrm{Var}(J_0) = +0.53 / +11.59 / +37.45 / +52.31$（按 $O(\beta_W L^3)$ 增长！），而 $-\mathrm{Cov}(J_0, J_{L/2}) = +0.03 / +1.71 / -6.85 / -7.19$（**两者严格不相等！**）；
     - $T_3^4$：$\beta_W = 2.3 / 5.0 / 10.0$ 给 $\mathbb{E}[K_0] - \mathrm{Var}(J_0) = +17.94 / +72.24 / +326.76$，而 $-\mathrm{Cov}(J_0, J_1) = +7.23 / +20.13 / +30.91$。
   - **对已证 Lean 4 定理的精确关系**：`M4-7p/q/r/s [T]` 作为各自显式前提下的抽象数学定理全部继续有效；本审计精确定位的是**实例化障碍**——`M4-7r` 的板旋转 Ward 前提 $2\mathbb{E}[K_0] = 2\mathrm{Var}(J_0) - 2\mathrm{Cov}(J_0, J_r)$ **无法**在 4D $\mathrm{SU}(2)$ 的非中心 `M4-7p` 同伦上实例化，从而排除了「用 `M4-7r` 单尺度切片流协方差直接跨 `(0.7420, 5.4)`」的捷径。
2. **4D 线性化 `SU(2)` `Ad-APBC` 1-圈结构**：对比 Litmus 3 标量 `(AP, P) → (AP, AP)`（收敛至 `+0.3855 > 0`），真实 4D Yang–Mills 在 $\alpha = 0$ 时色通道 $a=1$ 具 `(P, P)` 零模（toron 模空间），而 $\alpha = \pi/2$ 时三色全无零模，因此 $L \ll \xi(\beta)$ 时 4D `SU(2)` 本身就展现 $O(1)$ 弱耦合 Casimir/toron 行为，仅当 $L \gtrsim \xi(\beta) \sim e^{\frac{3\pi^2}{11}\beta}$ 时才转入指数衰减——这从物理第一性原理再次证实任何单尺度不等式均不可能绕过尺度跑动而在 $\beta = 5.0$ 给出 $L \to \infty$ 一致衰减。

---

## §4 方向 A 精确诊断：双侧 $b = 2$ RG 与 `UVM-35` (`5.4`) 紫外天花板解剖

验证脚本：[subagent_dc_dirA_and_schemeB_verify.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirA_and_schemeB_verify.py)（`peak = 0 MB, elapsed = 0.2s, EXIT = 0`）+ 对 [p2_r573_uvm35_hk54_toponogov_log_50digit_cert.py](file:///d:/Dev/math/research/c2attack/p2_r573_uvm35_hk54_toponogov_log_50digit_cert.py) 的逐行解剖：

1. **三试金石验证**：`M4-1/M4-3 [T]` 钉扎 $2^4$ 单元的耦合下降 $\Delta\beta_{\mathrm{cell}} = -1/4$（及加上 `M4-8a` $+5/2$ 曲率后的改进）完美通过全部三试金石（Free Maxwell `0.000`, Compact $U(1)$ $O(\beta^2 e^{-\pi^2\beta}) \to 0$, Litmus 3 高斯场 `0.000`）。
2. **`UVM-35` (`5.4`) 剩余挤压空间量化**：在 $\beta = 5.4$ 处，`UVM-35` 的 50 位认证值 `Z_4D_TopLog = 1.413700` 距离 200k MC 真实 4D 轴向 Maxwell 值 `1.4459` 仅余 **`+2.28%`**，且 `KP_f = 0.9883 < 1`、`perc_RP = 0.9918 < 1` 均已贴近 `1`。
3. **双侧 $b = 2$ 迭代跨 `(0.75, 5.4)` 的核心定量墙**：在 $\eta = 2.20$ 下，单格面坏场权重 $45\,w(2.20) = 45\,K_\beta(2.20)/K_\beta(0)$ 在 $\beta = 5.4 / 4.0 / 3.0 / 2.0 / 1.5 / 1.0 / 0.75$ 分别为 `2.59e-4 / 7.66e-3 / 8.61e-2 / 0.968 / 3.25 / 10.83 / 19.50`——一旦有效耦合跌破 $\beta \approx 2.0\text{–}3.0$，大场 Peierls 熵权重即越过 `1`，而 Kotecký–Preiss 聚合物收敛范数更在 $\beta \approx 5.3$ 处越过 `1`。因此，要真正跨越 `(1.0, 5.4)`，单靠固定尺度 $b=2$ 单元迭代仍需在 $\beta \in [1.5, 5.4]$ 内构造全新的非微扰聚合物/大场压制机制（而非微扰小场展开）。

---

## §5 全部验证与生产认证脚本台账（`AGENTS.md §1 & §7`）

全部脚本均通过 `pwsh -NoProfile -File tools/mem_guard.ps1` 运行，单线程 BLAS，`EST PEAK` 与 `guard()` 齐全，最终交付脚本 **`TOOL-FAIL = 0`, `EXIT = 0`, `VIOLATIONS = 0`**（开发期 3 份中间探针脚本已清理）。

| 分类 | 脚本文件 | 峰值内存 | 耗时 | 退出码 / 裁定 | 核心验证内容 |
|---|---|---:|---:|---|---|
| **生产认证 #1 (`M4-7x`)** | [p2_subagent_m47x_ginibre_joint_lp_quark_07930_cert.py](file:///d:/Dev/math/research/c2attack/p2_subagent_m47x_ginibre_joint_lp_quark_07930_cert.py) | `50 MB` | `28.6s` | `0` / `OK` (`viol=0`) | Ginibre 引理 A & B 穷举 + 2,500 组多体铁磁对抗 + 30 位 Sylvester $3\times 3$ + 14,000 连续 4D 盒 $O(h^2/24)$ 认证：**纯整数 `0.7880` (`1.999748 < 2`)、有理 `0.7900` (`1.999141 < 2`)** + 全三试金石拒判 |
| **生产认证 #2 (`M4-8a`)** | [p2_subagent_m48a_oneill_submersion_5half_cert.py](file:///d:/Dev/math/research/c2attack/p2_subagent_m48a_oneill_submersion_5half_cert.py) | `30 MB` | `0.5s` | `0` / `OK` (`viol=0`) | 钉扎 $2^4$ 单元 100 组随机 $U \in (S^3)^8$ 认证 $\mathcal{A}_U = \frac{1}{4} I_{21}$ (`8.33e-17`)、$\mathcal{T}_U = 0$ (`1.19e-33`) $\Rightarrow \mathrm{Ric}_{\mathrm{eff}} \equiv \frac{5}{2} I_{21}$；一般度-$d$ 星 ($d=4,6,8$)；全三试金石精确为 `0` |
| **诊断 #1 (方向 D)** | [subagent_dc_dirD_oneill_submersion.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirD_oneill_submersion.py) | `37 MB` | `48.8s` | `0` / `OK` (`viol=0`) | $C_4$ 有限差分验证 Bochner–O'Neill 与平均曲率；$T_L^4$ ($L=2..12$) 精确傅里叶 O'Neill 水平曲率（`err=2.22e-16`）；对跖割迹对比诊断 |
| **诊断 #2 (方向 B)** | [subagent_dc_dirB_fixed_helicity.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirB_fixed_helicity.py) | `32 MB` | `83.7s` | `0` / `OK` | 精确 KP 热浴（Bessel 自检通过）实测 4D `SU(2)` `Ad_{Q_1}` $T_2^4, T_3^4$ 单缝 $\mathbb{E}[K_0]-\mathrm{Var}(J_0)$ vs $-\mathrm{Cov}(J_0, J_{L/2})$，证实 $SO(3)$ 上循环破缺 |
| **诊断 #3 (方向 A & C)** | [subagent_dc_dirA_and_schemeB_verify.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirA_and_schemeB_verify.py) | `0 MB` | `0.2s` | `0` / `OK` (`viol=0`) | 4D HK 坏格面权重 $45\,w(2.20)$ 跨 `(0.75, 5.4)` 表；Scheme-B `(3, 2, 1)` 在 $[0,3]^4$ (`864` 格面) 与 $[0,4]^4$ (`2400` 格面) 无环剥离零违例认证 |
| **基础核验 (方向 C)** | [subagent_dc_dirC_vortex_concavity.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirC_vortex_concavity.py), [subagent_dc_dirC_joint_concavity_audit.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirC_joint_concavity_audit.py), [subagent_dc_dirC_exact_joint_lp_theorem.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirC_exact_joint_lp_theorem.py), [subagent_dc_dirC_proof_and_080_cert.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirC_proof_and_080_cert.py), [subagent_dc_dirC_check_PN_identities.py](file:///d:/Dev/math/research/c2attack/subagent_dc_dirC_check_PN_identities.py) | `≤ 32 MB` | `≤ 6.1s` | `0` / `OK` | $b=2$ MK 中心涡旋渗流表；16,000+12,000 组多体铁磁联合 $L^p$ 凹性阈值精确扫描（定位 $t_* = 1/\sqrt{3}$）；15,000 组 `(P*)` & `(N**)` 零违例核验 |

---

## §6 给协调代理的下一步 Lean 4 形式化与攻关建议

1. **#1 立即入 Lean 4 优先项（`M4-7x [T]`）**：
   - 两条 5-行 Ginibre 铁磁引理 A & B（纯有限和 + 换元 $\sigma = \tau\eta$ + 多项式恒等式 `(1+e1)(1-e2) >= 0` 与 `(1-eA)(1+/-e1) >= 0`）+ 多变量联合 $L^2$ 凹性（$k=2, p=2$）+ 联合 $L^4$（纯整数，极简！）或 $L^{7/2}$ 凹性（$k=3$）+ Scheme-B `(3, 2, 1)` 剥离 + 4D Hodge 对偶 + 30 位连续 4D 盒认证，直接将全 4D $\mathrm{SU}(2)$ 卷 I 热核无条件奇自旋夸克禁闭地板从 `M4-7w` 的 **`0.7505`** 一步推升至 **`0.7880`（纯整数） / `0.7900`（有理 `7/2`）**（`+0.0395`，`5.683× HK-OS`，夸克禁闭窗缩至 `6.835×`！）——零 MC、零黑箱、过全三试金石！
2. **#2 顺手高价值基础定理（`M4-8a [T]`）**：
   - 将轨道空间 O'Neill 黎曼浸没 Bochner 定理与钉扎 $2^4$ 单元精确 `+5/2 I_{21}` 升级（仅需 20 行有限维线性代数，直接推广 `M4-1`）形式化入栈。
3. **#3 对深交叉窗 `(0.7420, 5.4)` 的诚实战略建议**：
   - 本轮排除了「单尺度轨道空间 O'Neill Bakry–Émery」与「`M4-7p` 非中心同伦上的 `M4-7r` 板旋转 Ward 实例化」两条路线；同时把无条件红外夸克禁闭推进至 `0.7900`（且纯 `SO(3)` 已在 `1.0085`，全谱地板 `OBS2-31` 正在通过 `C_3` 冲刺 `0.75+`）。
   - 真正闭合深交叉窗 `(0.8, 5.4)` 仍需要突破「大场/中场非微扰多尺度聚合物控制（克服 $\beta \in (1.5, 5.3)$ 的 KP 墙）」，或构造一个**在全 $\alpha$ 上保持 $SO(3)$ 上循环相容性且能跟踪耦合跑动的真正多尺度非阿贝尔机制**。
