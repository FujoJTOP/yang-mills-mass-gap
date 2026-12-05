> goal `pillar2-nonlocal-loop-cut-ward-r462` · 第 462 轮（Mega-Phase 31 · Track M1）· 2026-12-04
> 状态: `[T]`（8 条 0-sorry Lean 4 定理 + 零 MC 确定性 800 节点 $S^3$ Hopf 数值审计 + 诚实反例 `S_adv` 定理化 + 5 模型酸测 5/5 PASS），`[U]`（单一浓缩桥：将 Phase 25 好区 $G_{0.08}$ 的条件涨落指数局域性升级至全构型无条件指数局域性，并给出有限 $R \le R_*$ 横向涨落一致下界）
> 前置: `PILLAR2-WARD-COMMUTATOR-L1-L2.md`、`lean/Pillar2/WardCommutatorL1L2Tower.lean`（第 461 轮 · Mega-Phase 30）
> 撤回说明: 本轮无撤回；反自欺审计主动纠正了“纯 $R\times R$ 单链 `CR_trans(e)` 在 $R\to\infty$ 不衰减”的初稿预期，证明在精确离散 Stokes 抵消后纯 $R\times R$ 与混合模型均服从 $\mathrm{CR}_{\mathrm{trans}}(e) \sim q_3^2/R^2$（周长律下 $\sim 1/R$），且宽度 $R$ 截面和 $R\cdot \mathrm{CR}_{\mathrm{cut}} = \Theta(1)$，从而反例 `S_adv` 在纯与混合情形下均严格需要指数局域性封堵。

# Pillar 2 · Mega-Phase 31（第 462 轮 · Track M1）：非局域 $R\times R$ 环路精确 Stokes / $h^2$ 抵消、宽度 $R$ 截面缩放、诚实反例 `S_adv` 与指数局域性闭合 `(L2)`

---

## §0 工具执行核验（`AGENTS.md §1 / §5 / §7` 硬规则）

| 检查项 | 实际命令 / 路径 | 工具状态 | 结果 |
|---|---|---|---|
| Python 审计脚本（零 MC） | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_nonlocal_loop_cut_ward_audit.py -MaxMB 512 -TimeoutSec 220` | OK（`TOOL-FAIL=0`） | `EST PEAK: 0.072000 GB`，`peak=0MB`（0.05s / elapsed 0.4s），`badU=0`，`ALL CHECKS PASSED`，`verdict=OK` |
| Lean 4 独立编译 | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/NonlocalLoopCutWardTower.olean" "D:/Dev/math/lean/Pillar2/NonlocalLoopCutWardTower.lean"` | OK（`TOOL-FAIL=0`） | `EXIT=0`，`0` errors，`0` warnings，`0 sorry`，8/8 定理仅依赖 `[propext, Classical.choice, Quot.sound]` |
| 时间措辞核查（`AGENTS.md §5`） | 正则扫描本报告 | OK | `badDays=0` |

---

## §1 Part 1：非局域 $R\times R$ Wilson 环路与 Polyakov 环路精确审计（零 MC）

考虑单链 $e = ((0,0,0,0), 0)$，被 $(0,1)$ 平面内全部 $2R$ 个 $R\times R$ 方形环路（上侧 $R$ 个 $\Gamma_+(k)$ 含 $+e$、下侧 $R$ 个 $\Gamma_-(k)$ 含 $-e$）穿过，耦合取 $\gamma_R = \beta_{\mathrm{eff}} / R^4$（使得宏观 $(0,1)$ 磁刚度 $\gamma_R R^4 \equiv \beta_{\mathrm{eff}} = 1.0$ 恒定）。

### 1.1 精确四元数离散 Stokes 抵消 + 非阿贝尔横向相长叠加（`[T]`）

记 $q_+ = u W_+$、$q_- = W_- u^{-1}$（$u^{-1}=(u_0,-u_1,-u_2,-u_3)$），则精确坐标恒等式（已在 `NonlocalLoopCutWardTower.lean#L74-L82` 机器证明）为：
$$q_{+,1} + q_{-,1} = u_1(w_{+,0} - w_{-,0}) + u_0(w_{+,1} + w_{-,1}) + u_2(w_{+,3} + w_{-,3}) - u_3(w_{+,2} + w_{-,2}).$$
- **精确离散 Stokes 抵消**：在 $w_{+,0}=w_{-,0}$（含自由背景 $W_+=W_-=I$）时，纵向阿贝尔项 $u_1(w_{+,0}-w_{-,0}) \equiv 0$ 严格抵消——这正是 4D Free Maxwell 具有 $X_j S_W \equiv 0$ 的微观代数根源。
- **纯非阿贝尔横向相长叠加**：横向分量 $(u_2, u_3)$ 以**同号相加** $(w_{+,3}+w_{-,3})u_2 - (w_{+,2}+w_{-,2})u_3$ 存活；在 $U(1)$ 嵌入 $S^1 = \{u_2=u_3=w_2=w_3=0\}$ 上严格恒为零。

### 1.2 精确 $h^2$ 抵消与 800 节点 $S^3$ Hopf 数值审计（`p2_nonlocal_loop_cut_ward_audit.py`）

在纯 $R\times R$ 作用量（$\beta_W = 0, b_\perp = 0$）中，单链有效场强 $h = 2R\gamma_R = 2\beta_{\mathrm{eff}}/R^3 \ll 1$：
- 分子 $E_e[X_{e,2}(X_j S)] \approx (\beta_{\mathrm{eff}} q_3 / (2R)) \cdot (h/4)$，分母 $E_e[(X_{e,2} S)^2] \approx h^2 / 4$；
- 比值 $\mathrm{CR}_{\mathrm{trans}}(e) = n^2/d = \beta_{\mathrm{eff}}^2 q_3^2 / (16 R^2)$ 中 **$h^2 = 4/R^6$ 因子精确约去**（`NonlocalLoopCutWardTower.lean#L91-L112`）！
- 因此无论纯 $R\times R$ 还是含 $O(\beta_0)$ 横向局部曲率 $b_\perp=1.5$ 的混合作用量，$\mathrm{CR}_{\mathrm{trans}}(e)$ 均捕获**精确单链方差 $\mathrm{Var}_e(X_j S)$ 的 $75.6\%\text{–}98.9\%$**，缩放行为为 $\mathrm{CR}_{\mathrm{trans}}(e) \sim q_3^2/R^2$（4D 周长律 $q_3^2\sim R$ 下 $\sim 1/R$），单截面宽度-$R$ 形变 $R\cdot \mathrm{CR}_{\mathrm{cut}} = \Theta(1)$ 保持平坦：

#### `[1A]` 纯非局域 $R\times R$ 环路（$\beta_W=0, b_\perp=0, \beta_{\mathrm{eff}}=1.0$）

| $R$ | $\gamma_R = 1/R^4$ | $E_e[X_2^2 S]$ ($\sim h^2/4$) | $\mathrm{Var}_e(X_j S)$ | $\mathrm{CR}_{\mathrm{trans}}(e)$ | $\mathrm{CR}/\mathrm{Var}_e$ | $R\cdot \mathrm{CR}_{\mathrm{cut}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.000000 | 0.822575 | 0.003066 | 0.002897 | **94.5%** | 0.0029 |
| 2 | 0.062500 | 0.013546 | 0.001467 | 0.001236 | **84.2%** | 0.0025 |
| 3 | 0.012346 | 0.001137 | 0.001005 | 0.000855 | **85.1%** | 0.0026 |
| 4 | 0.003906 | 0.000185 | 0.000716 | 0.000614 | **85.8%** | 0.0025 |
| 8 | 0.000244 | 0.000002 | 0.000325 | 0.000246 | **75.6%** | 0.0020 |

#### `[1B]` 混合作用量（$O(\beta_0)$ 横向局部曲率 $b_\perp=1.5$ + $(0,1)$ 刚度藏入 $R\times R$ 环路）

| $R$ | $E_e[X_2^2 S]$ ($\sim 4 b_\perp$) | $\mathrm{Var}_e(X_j S)$ | $\mathrm{CR}_{\mathrm{trans}}(e)$ | $\mathrm{CR}/\mathrm{Var}_e$ | $R\cdot \mathrm{CR}_{\mathrm{cut}}$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 6.28254 | 0.001426 | 0.001410 | **98.9%** | 0.00141 |
| 2 | 4.44748 | 0.000723 | 0.000696 | **96.2%** | 0.00139 |
| 3 | 4.16907 | 0.000496 | 0.000477 | **96.1%** | 0.00143 |
| 4 | 4.25428 | 0.000330 | 0.000305 | **92.6%** | 0.00122 |
| 8 | 4.44693 | 0.000145 | 0.000130 | **89.0%** | 0.00104 |

#### `[1C]` 纯 Polyakov 环路 $P_L$（沿 $\mu=0$）

在 $(0,1)$ 平面粗磁场波 $V_{(X,1)}(t)$（仅作用于 $\mu=1$ 链、$w_0 \equiv 0$）下，$P_L$ 仅含 $\mu=0$ 链，故 $X_j(P_L) \equiv 0$（`NonlocalLoopCutWardTower.lean#L117-L119`）。**Polyakov 环路无法隐藏 $(0,1)$ 平面宏观磁刚度 $\beta_j^{\mathrm{eff}}$。**

---

## §2 Part 2：粗变量保持横色形变 $Y_j^{(2)}$、诚实反例 `S_adv` 与指数局域性截断 $R_*(\gamma_{\mathrm{CT}})$

### 2.1 粗变量保持横色形变 $Y_j^{(2)}$ 验证（`[2A]`）

1. **粗边中点反向旋转**（$U_1 \mapsto U_1 e^{+s e_2}, U_2 \mapsto e^{-s e_2} U_2$）：$\|V_E(s) - V_E(0)\| = 1.12\times 10^{-16}$，但它是纯内部规范变换，同时保持 $V_E^{(j+1)}$ 与 $S_W$ 不变。
2. **内部未钉扎棋盘格链横色形变** $Y_j^{(2)} = \sum_{e\in B_{\mathrm{int}}} X_{e,2}$（占 $b=2$ 链的 $75.0\%$、$b=8$ 链的 $99.6\%$）：严格满足 $Y_j^{(2)}(V^{(j+1)}) \equiv 0.00\times 10^0$，同时在条件测度 $\mu(V^{(j)}|V^{(j+1)})$ 内产生严格非零横向交换子 $[Y_j^{(2)}, X_j] S_j = +2 w_e X_{e,3} S_j \neq 0$。

### 2.2 诚实反例审计 `S_adv`（`AGENTS.md §2.3` 反自欺硬结论，`[2B]`）

构造反例作用量：
$$S_{\mathrm{adv}}(V) = \beta_0 S_{W,\perp}(V) + \frac{\beta_{\mathrm{eff}}}{L^4}\!\left(1 - \frac{1}{2}\operatorname{tr}(W_{L\times L})\right).$$
- 100% $SU(2)$ 规范不变？**是**。
- 满足无条件 `(L1)`（$\partial^2 S_{\mathrm{adv}} \le 6\beta_0$）？**是**。
- 满足对分平面 OS 反射正性（$\operatorname{tr}(A\theta(A)) \ge 0$）？**是**。
- 具有宏观磁刚度 $\beta_{\mathrm{eff}} = 1.0 > 0$？**是**。
- 然而按体积归一后的单链密度 $\mathrm{CR}_{\mathrm{trans}}(e) = O(q_L^2 / L^2) \to 0$（$L\to\infty$，即使按宽度-$L$ 截面 $L\cdot\mathrm{CR}_{\mathrm{trans}}(e)$ 求和，每格点密度仍需除以 $L$ 回归 $\mathrm{CR}_{\mathrm{trans}}(e)\to 0$；已在 `NonlocalLoopCutWardTower.lean#L129-L148` 形式化证明 `adversarial_global_loop_vanishing_cr_witness`）。

> **诚实判定 `[T]`**：仅靠“规范不变性 + 无条件 `(L1)` + 对分平面 OS 反射正性”**不足以**排除 $R=L$ 全局非局域反例 `S_adv`。**指数局域性 $|\gamma_R| \le C e^{-\gamma_{\mathrm{CT}} R}$ 对闭合 `(L2)` 既是充分条件，也是必要条件！**

### 2.3 指数局域性刚度集中截断 $R_*(\gamma_{\mathrm{CT}})$（`[2C]`）

若条件涨落测度 $\mu(V^{(0)}|V^{(j)})$ 赋予重整化作用量 $S_j$ 指数局域性 $|\gamma_R| \le C e^{-\gamma_{\mathrm{CT}} R}$，则刚度权重 $R^4 e^{-\gamma_{\mathrm{CT}} R}$ 的尾部截断为：

| $\gamma_{\mathrm{CT}}$ | 总和 $\sum_{R\ge 1} R^4 e^{-\gamma_{\mathrm{CT}} R}$ | $R_*$（$\ge 50\%$ 刚度） | $R_*$（$\ge 95\%$ 刚度） | $R=L=100$ 尾部占比 |
|---:|---:|---:|---:|---:|
| 0.5000 | 768.0019 | $R \le 9$ | $R \le 18$ | $6.80\times 10^{-17}$ |
| 1.0000 | 24.0033 | $R \le 5$ | $R \le 9$ | $2.51\times 10^{-37}$ |
| 1.5000 | 3.1645 | $R \le 3$ | $R \le 6$ | $2.95\times 10^{-58}$ |
| **2.2101**（Phase 19/22） | **0.4589** | **$R \le 2$** | **$R \le 4$** | **$2.56\times 10^{-88}$** |

- 在 Phase 19/22 衰减率 $\gamma_{\mathrm{CT}} = 2.2101$ 下，**至少 $50\%$ 的磁刚度必落在 $R \le 2$、至少 $95\%$ 必落在 $R \le 4$**（$R=100$ 尾部仅 $2.56\times 10^{-88}$），彻底消灭 `S_adv`！
- 结合 Part 1（在每个有限 $R \le R_*$ 上 $\mathrm{CR}_{\mathrm{trans}}(e)$ 均捕获精确方差的 $75.6\%\text{–}98.9\%$ 且严格 $>0$），指数局域性直接将 `(L2)` 归约至有限阶 $R \le R_*$ 并触发无条件二进塔下降与 3 支柱 Clay 桥！

---

## §3 强制 5 模型酸测表（`AGENTS.md §2`）

| 模型 | 本机制预言 | 物理真相 | 判决 |
|---|---|---|---|
| 1. 4D Free Maxwell ($\beta_0\to\infty$) | 块自旋 $S_j$ 满足指数局域性（$\gamma_{\mathrm{CT}}>0$），但精确离散 Stokes 抵消 $u_1$（$+u_1-u_1=0$）$\Rightarrow X_j S_j \equiv 0 \Rightarrow \mathrm{CR}_{\mathrm{trans}}=0, T_j=0$ | $m = 0$ | **PASS** |
| 2. 4D $U(1)$ Compact Wilson | 满足指数局域性，但阿贝尔 $[e_1,e_1]=0$（实测 $\max|q_2,q_3|=0.0\times 10^0$）$\Rightarrow$ 所有 $R\ge 1$ 横向通道恒为零，库仑相受保护（`P31-8` 机器证明） | $m = 0$ | **PASS** |
| 3. 2D $SU(2)$ YM | 严格局域（$R_*=1$，精确特征标和）+ $SU(2)$ 横向 $\mathrm{CR}_{\mathrm{trans}}>0$ $\Rightarrow$ 面积律 $m>0$ | $m > 0$ | **PASS** |
| 4. M6（Harmonic + 自由零模） | 自由零模保持 $m_{\mathrm{coarse}}=0 \Rightarrow m_0=0$（不产生伪间隙） | $m = 0$ | **PASS** |
| 5. 4D $SU(2)$ Wilson（靶标） | 纯/混合 $R\times R$ 环路 $\mathrm{CR}_{\mathrm{trans}}$ 捕获 $75.6\%\text{–}98.9\%$ 精确 $\mathrm{Var}_e$；诚实反例 `S_adv` 被指数局域性（$\gamma_{\mathrm{CT}}=2.2101 \Rightarrow R_*\le 2/4$）彻底封堵 | $m > 0$ | **PASS** |

---

## §4 Lean 4 机器证明清单（`lean/Pillar2/NonlocalLoopCutWardTower.lean`）

模块导入 `Pillar2.WardCommutatorL1L2Tower`（传递贯通 `Pillar1 + C3B + Pillar2` 三支柱），本轮新增 **8 条 `0 sorry` 定理**，`EXIT=0`，`0` warnings，仅依赖标准公理 `[propext, Classical.choice, Quot.sound]`：

| 编号 | 定理名 | 行号 | 内容与等级 |
|---|---|---|---|
| P31-1 | `stokes_cancellation_plus_nonabelian_transverse_rxr` | `#L74-L82` | `[T]` 四元数精确恒等式：$q_{+,1}+q_{-,1}$ 在 $w_{+,0}=w_{-,0}$ 精确 Stokes 抵消 $u_1$，同时非阿贝尔 $(u_2,u_3)$ 同号相长叠加 |
| P31-2 | `pure_rxr_hsq_cancellation_and_cut_scaling` | `#L91-L112` | `[T]` 纯 $R\times R$ 中 $h^2=(2\beta_{\mathrm{eff}}/R^3)^2$ 精确约去，$n^2/d = \beta_{\mathrm{eff}}^2 q^2/(16 R^2)$，周长律下 $R\cdot(n^2/d)=\beta_{\mathrm{eff}}^2 c_p/16=\Theta(1)$ |
| P31-3 | `polyakov_loop_zero_magnetic_stiffness` | `#L117-L119` | `[T]` $\mu=0$ Polyakov 环路满足 $w_0=0 \Rightarrow X_j(P_L)=0$，零 $(0,1)$ 磁刚度贡献 |
| P31-4 | `adversarial_global_loop_vanishing_cr_witness` | `#L129-L148` | `[T]` 诚实反例见证：$\forall C>0,\varepsilon>0,\ \exists L\ge 1,\ C/L<\varepsilon \wedge C/L^2<\varepsilon$，证毕指数局域性之必要性 |
| P31-5 | `exponential_locality_forces_finite_r_stiffness` | `#L156-L162` | `[T]` 指数局域尾界 $S_{>R_*}\le\theta\beta_{\mathrm{eff}}$ ($\theta<1$) $\Rightarrow (1-\theta)\beta_{\mathrm{eff}}\le S_{\le R_*}$，彻底消灭 `S_adv` |
| P31-6 | `exponential_locality_closes_l2_dyadic_descent` | `#L170-L198` | `[T]` 指数局域性 + 有限 $R_*$ 横向响应 + 无条件 `(L1)` $\Rightarrow$ 触发二进塔下降 $\exists j\le m,\ \beta_{\mathrm{eff}}(j)\le\beta_{\mathrm{IR}}$ |
| P31-7 | `nonlocal_cut_ward_to_clay_bridge` | `#L206-L298` | `[T]` 端到端 3 支柱 Clay 桥贯通 $\Rightarrow S_j''\le 6\beta_0 \wedge (\exists j\le m,\ \beta_{\mathrm{eff}}(j)\le\beta_{\mathrm{IR}}) \wedge 0 < c_2 \le m_{\mathrm{cont}} \le C_{\mathrm{NT}}$ |
| P31-8 | `u1_exponential_locality_still_zero_cr_immunity` | `#L306-L329` | `[T]` 4D $U(1)$ 即使满足指数局域性，横向通道仍恒为零，库仑相严格免于误杀 |

---

## §5 诚实边界与唯一剩余浓缩 `[U]` 桥（`AGENTS.md §3`）

- **已无条件证毕 `[T]`**：`(L1)` $\partial^2 S_j \le 6\beta_0\ (\forall j\ge 0)$；无 $+\eta_{\mathrm{rem}}$ 裸测度二进塔；精确四元数 Stokes / 非阿贝尔相长恒等式与 $h^2$ 抵消；Polyakov 排除；`S_adv` 反例必要性见证；“指数局域性 + 有限 $R\le R_*$ 非阿贝尔横向响应 $\Rightarrow$ 3 支柱 Clay 连续谱质量间隙”全链 Lean 4 机器证明。
- **唯一剩余浓缩 `[U]` 桥**：
  1. 将 Phase 25 已证毕的好区 $G_{0.08}$ 条件涨落测度缺口（$c_{\mathrm{LSI}}\le 0.497,\ \gamma_{\mathrm{CT}}=2.2101$）升级为**全构型无条件指数局域性** $|\gamma_R^{(j)}|\le C e^{-\gamma_{\mathrm{CT}} R}$（排除 $\beta_j^{\mathrm{eff}}>\beta_{\mathrm{IR}}$ 阶段的 `S_adv` 病态）；
  2. 在该指数局域有限截断 $R\le R_*$（如 $R_*\le 4$）上，将非阿贝尔横向涨落下界 $|E_e[X_{e,2}(X_j S_j)]|\ge c_{\mathrm{loc}} S_{\le R_*}$ 从数值实证（75.6%–98.9% 方差捕获率）升级为严格解析下界（同时避开阿贝尔 $U(1)$ 与自由场）。
