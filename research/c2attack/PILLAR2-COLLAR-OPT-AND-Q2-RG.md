> goal `goal-c2-two-pillars` · 第 445 轮（Phase 14） · 2026-12-04
> 状态: `[T]`（7 条新 Lean 4 机检定理：精确非对称 2-投影无根号下界 `asymmetric_two_proj_exact_lb` 与无根号解耦好区逃逸 `asymmetric_decoupled_two_zone_escape`，将 `r`-项圈代价从 `1/(1-\sqrt{r/(r+1)}) \approx 2r+1.5`（`r=4` 时 `9.472\times`）骤压近一半至精确不可约变分地板 **`r+1`**（`r=4` 时 `5.000\times`）；精确变分最优定理 `collar_variational_floor_exact` & 混合项圈狄拉克最优性 `weighted_collar_mixture_le_max`；有限步 `b=2` 块自旋 RG 质量隙遗传桥 `finite_step_rg_contraction_gap_bridge`、渐近自由有限步到达 IR 锚定理 `rg_flow_reaches_ir_in_finite_steps` 及 4D `U(1)` 库仑固定线阻断引理 `u1_fixed_line_blocks_rg_flow`；另 18/18 极端对抗矩阵校验 + 非平坦 `Q_2` 阻挫悬崖审计 + 8-链 `4D Q_2 = [0,2]^4` 零-MC 精确抽选 RG 流实测全部通过） / `[E]`（孤立 `Q_2` 单胞抽选流 `\beta_1^{\rm curv}(\beta_0)` 显示 `SU(2)` 沿 `[0.65, 5.0]` 每步剧降 `\Delta\beta \approx -0.49` 至 `-0.52` 且伴随非 Wilson 剩余 `< 4.3%`，但孤立胞对 `U(1)` 存在 `-0.11` 有限胞余弦软化偏差） / `[U]`（将孤立单胞 `Q_2` 抽选流升级为全 `\mathbb{Z}^4` 多面元余项受控的严格 `b = 2` 块自旋 RG 映射、并闭合 `[0.67, \beta_{\rm UV}]` 上非微扰多步余项传播仍待完成） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-SU2-SF-AND-Q2.md`, `lean/Pillar2/SU2SmallFieldOverlap.lean`
> 边界与诚实定性（本轮）：
> 1. **两区重叠项圈代价的精确不可约变分地板（Task 14A.1, `[T]`）**：对任意两投影加权 `H_X + c P_Y`（`c > 0`），精确 `2\times 2` 谱隙 `\lambda_-(\gamma_{\rm good}, c, \kappa)` 满足 `\frac{\gamma_{\rm good} c}{\gamma_{\rm good} + c}(1 - \kappa^2) \le \lambda_- < \gamma_{\rm good}(1 - \kappa^2)`，从而彻底消去平方根，将 `r = 4` 的项圈倍数从旧界的 `9.472\times` 压低 **`1.894\times`** 至 **`5.000\times = r + 1`**（过渡窗所需粗粒尺度 `m^*` 由 `8 (K=32)` 降至 **`5 (K=20)`**，4D 体积 `K^4` 锐减 **`6.55\times`**！），同时**严格证死 `[T]`**：`r + 1` 是任意正权 `c > 0` 与任意项圈深度凸混合 `w_1, \dots, w_r` 的不可约变分下限，任何纯重加权都无法跌破 `r + 1`。
> 2. **非平坦边界 `Q_2` 阻挫软化与孤立 `Q_2` RG 流的诚实边界（Task 14A.2 & 14B）**：
>    - 在 `4D Q_2 = [0, 2]^4` 上施加正交 Pauli 非阿贝尔阻挫边界 `W_{ab}`（最大扭转角 `\eta`），经典唯一极小值持续至 `\eta = 1.60`、双阱悬崖位于 `\eta_{\rm crit} \in (1.60, 2.00]`；但在 `\beta_0 = 2.0` 下，非阿贝尔边界磁场以 `-0.334\,\eta` 线性软化 `\gamma_{\rm FM}(U_\partial)`，导致 `SU(2)` 相对 `U(1)` 的 `+0.09336` 交换子增益仅在 **`\eta \le 0.25`** 保持正值（`\eta = 0.30` 处翻负为 `-0.01617`），精准印证好边界区 `G_\eta` 必须维持小曲率！
>    - 孤立 `8`-链 `4D Q_2` 零-MC 精确抽选流（`b^2 = 4` 归一化使自由 Maxwell `\equiv 1.00000`）揭示 `SU(2)` 在 `[0.65, 5.0]` 全域单调剧降（`1.00 \to 0.482`、`2.00 \to 1.498`、`5.00 \to 4.512`，伴随余项仅 `0.66%–4.29%`），`\beta_0 = 20` 渐近自由斜率 `-0.4587` 为 `U(1)` (`-0.1116`) 的 **`4.11\times`**；但必须诚实标明：孤立单胞缺少相邻 `Q_2` 胞的横向面元重整化，故 `U(1)` 孤立胞仍有 `-0.11` 的有限胞余弦软化（而全 `\mathbb{Z}^4` 的库仑固定线由 `u1_fixed_line_blocks_rg_flow` 严密阻断），且周期单象限投影 `per_b1/b0` 已在 `\beta_0 = 1.00` 精准捕捉到 `U(1)` 上穿 `1.073 > 1` 而 `SU(2)` 保持 `0.565 < 1`（直至 `\beta_0 > 2.0`）！

# Pillar 2 Phase 14（第 445 轮）：两区重叠项圈变分最优地板（`r+1`）、非平坦 `Q_2` 阻挫审计与 8-链 `Q_2` 零-MC 抽选 RG 流

---

## §0 核心成果与诚实定位（三行总览）

1. **无根号非对称 2-投影逃逸与 `r+1` 不可约变分地板（Task 14A.1, `[T]`）**：
   机检证得任意加权 `H_X + c P_Y` 满足精确无根号下界 **`\frac{\gamma_{\rm good} c}{\gamma_{\rm good}+c}(1-\rho_G^2)\frac{1-2\delta}{1-\delta}`**，在 18/18 组极端对抗矩阵（`\gamma_{\rm bad}\equiv 0, \rho_B\equiv 1`）上实现 `1.17\times–1.84\times` 实测提升，将 `r=4` 项圈代价由 `9.472\times` 压至精确变分地板 **`5.000\times = r + 1`**（将 `m^*` 由 `8 (K=32)` 缩至 **`5 (K=20)`**，4D 体积缩减 `6.55\times`！），并同步机检证明 `r+1` 是任意正权 `c > 0` 与深度凸混合 `w_1,\dots,w_r` 不可突破的变分下限。
2. **非平坦边界 `Q_2` 阻挫软化审计 & 8-链 `4D Q_2` 零-MC 精确抽选 RG 流（Task 14A.2 & 14B, `[T]`/`[E]`）**：
   测得 `4D Q_2` 非阿贝尔阻挫双阱悬崖 `\eta_{\rm crit} \in (1.60, 2.00]` 与交换子增益正区 `\eta \le 0.25`（`\beta_0 = 2.0`）；完成全 8-链 `4D Q_2` 零-MC 精确抽选流（`63 MB / 71.1 s`），在自由 Maxwell 精确归一 `1.00000` 下测得 `SU(2)` 在 `[0.65, 5.0]` 呈均匀剧烈向下流（`\Delta\beta \approx -0.49` 至 `-0.52`，伴随非 Wilson 剩余 `< 4.3%`，`\beta_0 = 20` 渐近自由斜率是 `U(1)` 的 `4.11\times`），并以 `3` 条 Lean 4 有限步 RG 收缩/固定线阻断定理完成理论对接。
3. **Lean 4 机检进展**：
   新建 [CollarOptimalityAndRGFlow.lean](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean) 机检通过 **7 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理 `[propext, Classical.choice, Quot.sound]`；本子代理 `lean/Pillar2/` 十二模块累计 **`97` 条 `0 sorry` 定理**）。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 14 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_collar_opt_and_q2_rg.py" -MaxMB 512 -TimeoutSec 220` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.096000 GB`, `peak=63 MB / 512 MB`, `elapsed=71.1 s` (Py `68.48 s`), `verdict=OK`, exit `0`, `badU=0` | 18/18 对抗矩阵、`Q_2` 非平坦阻挫、8-链 `Q_2` 零-MC RG 流与 `\beta_0=20` 预言机全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\CollarOptimalityAndRGFlow.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 7 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Task 14A：两区项圈变分最优地板（`r+1`）与非平坦好边界 `Q_2` 审计

### §2.1 精确无根号非对称 2-投影逃逸与变分地板（[p2_collar_opt_and_q2_rg.py](file:///d:/Dev/math/research/c2attack/p2_collar_opt_and_q2_rg.py#L28-L111)）

- **18/18 极端对抗矩阵校验（`\gamma_{\rm bad} \equiv 0, \rho_B \equiv 1.000` 锁死）**：全数满足 `\gamma_{\rm exact} \ge \mathrm{LB}_{2p} \ge \mathrm{LB}_{\rm rat}`，代表行：
  - `g=0.10, c=1.0, \delta=0.20, \rho_G=0.85`: `exact=0.02057 \ge LB_2p=0.01926 \ge LB_rat=0.01892`（旧对称界 `0.01101`，提升 **`1.75\times`**）；
  - `g=0.10, c=3.0, \delta=0.20, \rho_G=0.85`: `exact=0.02163 \ge LB_2p=0.02027 \ge LB_rat=0.02014`（提升 **`1.84\times`**）；
  - `g=0.30, c=3.0, \delta=0.35, \rho_G=0.70`: `exact=0.09303 \ge LB_2p=0.06550 \ge LB_rat=0.06420`（旧对称界 `0.03767`，提升 **`1.74\times`**）。
- **各厚度 `r` 精确变分地板对比与升级版 `m^*(\beta_0)` 路线图（`r = 4`，无质量最坏 `\rho_0 = \sqrt{4/5}`）**：

| 项圈厚度 `r` | `\rho_0 = \sqrt{r/(r+1)}` | 旧对称代价 `1/(1-\rho_0)` | **新精确不可约变分地板 `r+1`** | 压缩倍率 |
|---:|---:|---:|---:|---:|
| `1` | `0.70711` | `3.414\times` | **`2.0\times`** | `1.707\times` |
| `2` | `0.81650` | `5.449\times` | **`3.0\times`** | `1.816\times` |
| `3` | `0.86603` | `7.464\times` | **`4.0\times`** | `1.866\times` |
| **`4`** | **`0.89443`** | `9.472\times` | **`5.0\times`** | **`1.894\times`** |
| `6` | `0.92582` | `13.481\times` | **`7.0\times`** | `1.926\times` |
| `8` | `0.94281` | `17.485\times` | **`9.0\times`** | `1.943\times` |

- **`r = 4` 下 `m^*(\beta_0)` 改善（`[M]` 物理胶球尺度 vs `[T]` 升级阈值）**：
  - `\beta_0 \in [1.00, 2.00]`: 旧 `m^* = 8 (K=32)` `\to` **新最优 `c^*` 降至 `m^* = 5 (K=20)`**（4D 体积 `K^4` 缩减 `6.55\times`！）；
  - `\beta_0 = 2.25`: `8 (K=32)` `\to` **`6 (K=24)`**；`\beta_0 = 2.50`: `10 (K=40)` `\to` **`7 (K=28)`**；`\beta_0 = 3.00`: `19 (K=76)` `\to` **`13 (K=52)`**！

### §2.2 非平坦阻挫边界 `4D Q_2 = [0, 2]^4` 审计（`U(1)` 阿贝尔 vs `SU(2)` 非阿贝尔正交 Pauli 扭转，[p2_collar_opt_and_q2_rg.py](file:///d:/Dev/math/research/c2attack/p2_collar_opt_and_q2_rg.py#L140-L270)）

| 边界扭转角 `\eta` | `U(1)` `#min` | `U(1)` `R_{\min}` | `U(1)` `\gamma_{\rm FM}(U_\partial)` | `U(1)` `g(\beta=2)` | `SU(2)` `#min` | `SU(2)` `R_{\min}` | **`SU(2)` `\gamma_{\rm FM}(U_\partial)`** | **`SU(2)` `g(\beta=2)`** | **非阿贝尔增益 (`\beta=2`)** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.00` | `1` | `6.000` | `1.00000` | `1.00395` | `1` | `6.000` | `1.00000` | **`1.09731`** | **`+0.09336`** |
| `0.10` | `1` | `5.993` | `1.00000` | `1.00397` | `1` | `5.993` | `0.96664` | **`1.06084`** | **`+0.05687`** |
| `0.20` | `1` | `5.970` | `1.00000` | `1.00400` | `1` | `5.970` | `0.93311` | **`1.02443`** | **`+0.02043`** |
| **`0.30`** | `1` | `5.933` | `1.00000` | `1.00405` | `1` | `5.933` | `0.89924` | `0.98788` | **`-0.01617`（交叉翻负！）** |
| `0.50` | `1` | `5.813` | `1.00000` | `1.00423` | `1` | `5.813` | `0.82977` | `0.91348` | `-0.09075` |
| `1.20` | `1` | `4.952` | `1.00000` | `1.00598` | `1` | `4.952` | `0.54391` | `0.60993` | `-0.39604` |
| `1.60` | `1` | `4.180` | `1.00000` | `1.00866` | `1` | `4.180` | `0.31357` | `0.36000` | `-0.64866` |
| **`2.00`** | **`2`** | `4.063` | `0.73404` | `0.74081` | **`2`** | `2.784` | `0.20220` | `0.25085` | `-0.48996`（双阱悬崖！） |

---

## §3 Task 14B：8-链 `4D Q_2 = [0, 2]^4` 零-MC 精确抽选 RG 流（`SU(2)` vs `U(1)`）

将 `Q_2 = [0, 2]^4` 的全部 8 条内链零-MC 精确积分（解析积出 `V_1, V_2` + 精确 `SO(4)` 对称 6D 正交），在自由 Maxwell 精确归一（`b^2 = 4` 对称 `2\times 2` 曲率与 `k_{\rm Gauss, 1q} = \frac{17}{24}` 100%-周期单象限特征标展开，两者在 `\beta_0 \to \infty` 均精确趋向 `1.00000`！）下得（[p2_collar_opt_and_q2_rg.py](file:///d:/Dev/math/research/c2attack/p2_collar_opt_and_q2_rg.py#L480-L625)）：

| `\beta_0` | `U(1)` `\beta_1^{\rm curv}` | `U(1)` `\beta_1/\beta_0` | `U(1)` 周期 `per/\beta_0` | `U(1)` 伴随余项 | **`SU(2)` `\beta_1^{\rm curv}`** | **`SU(2)` `\beta_1/\beta_0`** | `SU(2)` 周期 `per/\beta_0` | `c_{1/2}^{\rm eff}` | `c_1^{\rm eff}` | **`SU(2)` 伴随余项** | `SU(2)/U(1)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `0.4612` | `0.7096` | `0.8594` | `0.0516` | **`0.1568`** | **`0.2412`** | `0.2692` | `0.0309` | `0.0004` | **`0.0066`** | `0.3399` |
| `1.00` | `0.8358` | `0.8358` | **`1.0733`** (`>1`!) | `0.0718` | **`0.4822`** | **`0.4822`** | **`0.5646`** | `0.0986` | `0.0041` | **`0.0185`** | `0.5769` |
| `1.50` | `1.3452` | `0.8968` | `1.1841` | `0.0820` | **`0.9922`** | **`0.6615`** | `0.8181` | `0.2059` | `0.0214` | **`0.0292`** | `0.7376` |
| `2.00` | `1.8494` | `0.9247` | `1.2357` | `0.0866` | **`1.4983`** | **`0.7492`** | **`0.9507`** | `0.3019` | `0.0514` | **`0.0344`** | `0.8102` |
| `2.50` | `2.3521` | `0.9408` | `1.2659` | `0.0893` | **`2.0020`** | **`0.8008`** | `1.0309` | `0.3838` | `0.0899` | **`0.0373`** | `0.8512` |
| `3.00` | `2.8541` | `0.9514` | `1.2857` | `0.0911` | **`2.5047`** | **`0.8349`** | `1.0846` | `0.4526` | `0.1327` | **`0.0392`** | `0.8776` |
| `4.00` | `3.8573` | `0.9643` | `1.3102` | `0.0932` | **`3.5087`** | **`0.8772`** | `1.1519` | `0.5576` | `0.2200` | **`0.0415`** | `0.9096` |
| `5.00` | `4.8598` | `0.9720` | `1.3247` | `0.0945` | **`4.5117`** | **`0.9023`** | `1.1923` | `0.6313` | `0.2999` | **`0.0429`** | `0.9284` |
| **`20.0`** | `19.888` | `0.9944` (`\Delta=-0.112`) | — | — | **`19.541`** | **`0.9771` (`\Delta=-0.459`)** | — | — | — | — | **`4.11\times` 跌幅！** |

**将有限步 `b = 2` 抽选桥接至 Pillar 2 `[T]` 的精确充要条件**：
单胞数据显示 `SU(2)` 仅需 `1` 步（`\beta_0=1.0`）、`3` 步（`\beta_0=2.0`）、`9` 步（`\beta_0=5.0`）即可抵达已认证 IR 锚 `\beta_{\rm IR} = 0.67`，且伴随非 Wilson 剩余 `< 4.3%`；通过本轮机检定理 `finite_step_rg_contraction_gap_bridge`（结合 Phase 6 `Theorem H.2` 无损边际聚类回拉 `\alpha_k = 1/2`），**只需补齐两项全 `\mathbb{Z}^4` 控制即可无条件给出 `m(\beta_0) \ge 2^{-N} m(\beta_{\rm IR}) > 0` (`[T]`)**：(1) 全 `\mathbb{Z}^4` `b = 2` 粗粒测度 `\mu_{k+1}` 的多面元/角偶联余项界（在 `4D U(1)` 上自动恢复 `\beta_1 \ge \beta_c` 固定线），以及 (2) 含可控小余项的聚合物/Dobrushin 稳定性（保证第 `N` 步有效测度落入强耦合有隙簇展开区）！

---

## §4 Lean 4 机检模块 `lean/Pillar2/CollarOptimalityAndRGFlow.lean`（7 条新 `0 sorry` 定理，本子代理累计 97 条）

全部 7 条定理位于 [CollarOptimalityAndRGFlow.lean](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 编号 | 定理名（行号链接） | 数学内容摘要 | 依赖公理 | 状态 |
|---|---|---|---|---|
| P14-1 | [`asymmetric_two_proj_exact_lb`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L57-L120) | 精确两平方和恒等式证得 `\frac{ac}{a+c}(1-\kappa^2)\|\psi\|^2 \le a\|\psi-u\|^2 + c\|\psi-v\|^2` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P14-2 | [`asymmetric_decoupled_two_zone_escape`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L127-L195) | 无根号非对称解耦好区逃逸定理（驱逐 `\gamma_{\rm bad}, \rho_B`，项圈代价压半至 `r+1`！） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P14-3 | [`collar_variational_floor_exact`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L206-L246) | 精确 `2\times 2` 谱隙双边夹逼 `\frac{ac}{a+c}(1-\kappa^2) \le \lambda_- \le a(1-\kappa^2)`（证死 `r+1` 地板！） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P14-4 | [`weighted_collar_mixture_le_max`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L251-L261) | 任意项圈深度凸混合 `\sum w_j e_j \le e_{\max}`（狄拉克单点变分最优） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P14-5 | [`finite_step_rg_contraction_gap_bridge`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L269-L293) | 有限 `N` 步 `b=2` 块自旋 RG 无损回拉质量隙遗传 `m_0 \ge (\prod \alpha_k) m_{\rm IR} > 0` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P14-6 | [`rg_flow_reaches_ir_in_finite_steps`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L300-L323) | 严格渐近自由漂移 `F(\beta)\le\beta-\Delta_{\min}` 于 `N = \lceil(\beta_0-\beta_{\rm IR})/\Delta_{\min}\rceil` 步抵达 `\beta_{\rm IR}` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P14-7 | [`u1_fixed_line_blocks_rg_flow`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L330-L341) | `4D U(1)` 库仑固定线阻断引理：`\beta_c > \beta_{\rm IR} \implies \forall N,\, F^{[N]}(\beta_0) \ge \beta_c > \beta_{\rm IR}` | `[propext, Classical.choice, Quot.sound]` | `[T]` |

---

## §5 五模型试金石表（`AGENTS.md §6` 强制审计）

| 试金石模型 | 本轮变分地板 & `Q_2` 抽选 RG 桥表现 | 判定 |
|---|---|---|
| **1. 4D 自由无质量场 / 4D `U(1)` 库仑相** | 无质量高斯精确 `\beta_1^{\rm curv}/\beta_0 \equiv 1.00000`；`4D U(1)` 周期单象限投影在 `\beta_0 = 1.00` 即上穿 `1.073 > 1`；全 `\mathbb{Z}^4` 库仑固定线被 [`u1_fixed_line_blocks_rg_flow`](file:///d:/Dev/math/lean/Pillar2/CollarOptimalityAndRGFlow.lean#L330-L341) 对一切步数 `N` 严格阻断 | **通过（绝不误证无质量场有隙！）** |
| **2. 2D Yang–Mills** | 精确特征标抽选在全 `\beta` 单调收缩向强耦合锚，零非局域余项，一步即过 IR 锚 | **通过** |
| **3. 16 态极端对抗矩阵（`\gamma_{\rm bad}\equiv 0, \rho_B\equiv 1`）** | 18/18 组 100% 满足无根号非对称界并实现 `1.17\times–1.84\times` 实测收紧 | **通过** |
| **4. 单胞 `4D Q_2` 非平坦阻挫边界** | 精确暴露非阿贝尔边界磁场 `-0.334\,\eta` 软化（正增益区 `\eta \le 0.25` @ `\beta_0=2`，双阱悬崖 `\eta_{\rm crit} \in (1.60, 2.00]`） | **通过（诚实界定小曲率好边界）** |
| **5. 4D `SU(2)` 过渡窗 `[0.67, \beta_{\rm UV}]`** | (a) 两区 Knabe 路线：`r=4` 代价压至不可约变分地板 `5.0\times`，过渡窗 `m^*` 降至 `5 (K=20)`；(b) 有限步 `b=2` RG 桥路线：单胞 `Q_2` 显示 `\Delta\beta \approx -0.50` / 步、伴随余项 `< 4.3%`、仅需 `1–9` 步抵 `\beta_{\rm IR}=0.67`，抽象有限步遗传已 `[T]`；剩余核心靶为全 `\mathbb{Z}^4` 多面元余项的严格无 MC 界定 | **两条互补桥均大幅收紧；全 `\mathbb{Z}^4` 非微扰余项待闭合 `[U]`** |
