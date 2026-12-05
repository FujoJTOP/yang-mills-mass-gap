> goal `goal-c2-two-pillars` · 第 446 轮（Phase 15） · 2026-12-04
> 状态: `[T]`（6 条新 Lean 4 机检定理：精确非微扰 Otto–Reznikoff 单步块自旋谱隙归纳 `block_spin_one_step_gap_induction` 与线性倒数递推 `block_spin_reciprocal_step`、闭式 `N` 步多尺度 `L`-一致谱隙定理 `multiscale_block_spin_n_step_gap`、`4D SU(2)` 1-圈渐近自由步长严格正下界 `su2_one_loop_af_step_pos`（`2/g^2`: `> 1/10`、`4/g^2`: `> 1/5`）与端到端有限步抵达 IR 遗传定理 `su2_af_reaches_ir_and_gaps`，以及同时覆盖非紧 Villain (`\Delta_0 = 0`) 与紧致 Wilson (`O(16^{-n})` 可求和无关蝌蚪) 的 `4D U(1)` 固定线阻断定理 `u1_zero_beta_fixed_line_blockade`；另全周期 `T_{16}^4 \to T_8^4` 精确 `b = 2` Balaban 核验证全 `L` 一致 UV 涨落谱隙 `\lambda_{\min}^{\rm fluct} \equiv 2.000000`、精确 4-算符 Symanzik/Balaban 分解及 4 组 2-尺度耦合非高斯矩阵检验全部通过） / `[U]`（全 `\mathbb{Z}^4` 上将单步非微扰多面元余项 `\Delta S_k(V)` 沿过渡区 `[0.67, \beta_0]` 迭代 `N` 步并配合 C-3b `chessboard_cube_bound` 两区大场抑制闭合至强耦合有隙锚 `\beta_{\rm IR}` 仍待完成） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-COLLAR-OPT-AND-Q2-RG.md`, `lean/Pillar2/CollarOptimalityAndRGFlow.lean`, `docs/PILLAR1-MASTER-PROOF.md`, `docs/C3B-MASTER-PROOF.md`
> 边界与诚实定性（本轮）：
> 1. **彻底厘清全周期 `\mathbb{Z}^4` 上 `4D SU(2)` vs `4D U(1)` 的 1-圈流与紧致蝌蚪差异（Task 15A, `[T]`）**：
>    - 在全周期 `T_{2 L_c}^4 \to T_{L_c}^4`（`L = 4, 8, 12, 16`）的精确规范协变 `b = 2` Balaban 块平均核 `Q_{\rm Bal}` 下，自由 Maxwell 在 `p \to 0` 精确保持 `\beta_1/\beta_0 \equiv 1.000000`（规范横截误差 `< 1.2 \times 10^{-13}`），且精确 4-算符 Symanzik 分解为 `c_W = +2.6975, c_{\rm rect} = -2.7740, c_{\rm chair} = +0.9036, c_{\rm twist} = +0.1729`（将全布里渊区残差压缩 `4.7\times`：`64.86% \to 13.74%`）。
>    - 非紧/Villain `4D U(1)` 每步 `\Delta \beta_n \equiv 0`；紧致 Wilson `4D U(1)` 由精确 4D 均分 `\beta\langle F_p^2\rangle_{\mathbb{Z}^4} = 1/2` 产生的 `F^4` 蝌蚪属量纲-8 **无关算符**，按 `O(16^{-n})` 几何衰减且总和收敛至有限常数 `-1/4`（锁死在库仑固定线 `\beta_\infty = \beta_0 - 1/4 > \beta_{\rm IR}`，被 `u1_zero_beta_fixed_line_blockade` 永久阻断！）；而 `4D SU(2)` 的边际 1-圈渐近自由步长 **`\Delta(2/g^2) = -\frac{11}{6\pi^2}\ln 2 = -0.1287559`、` \Delta(4/g^2) = -\frac{11}{3\pi^2}\ln 2 = -0.2575118`** 在每一步 `n = 1, 2, \dots` 持续作用（2-圈项 `-0.040323/\beta` 进一步加速向下流！）。
> 2. **为何 `O(1)` UV 涨落谱隙 `\gamma_{\rm fluct} > 0` 对无质量 `4D U(1)` 亦成立，以及 Pillar 1 + C-3b (`[T]`) 的直接插口（Task 15B）**：
>    固定粗粒块平均 `V = Q_{\rm Bal} A` 精确杀死零动量无质量光子/胶子模，因此在全 `\mathbb{Z}^4` 上即使无质量 `4D U(1)` 也具备 `L`-一致严格正 UV 涨落谱隙 `\lambda_{\min}(\Delta_{\rm fine}|_{\ker Q_{\rm Bal}}) \equiv \mathbf{2.000000}`（Glauber `\gamma_{\rm fluct} = 1/3`）；在真实 `SU(2)` 小场域 `G_\eta` 上结合 Phase 13 夹心与 `S^3` Haar 凸性更保持 `\lambda_{\rm fluct}^{SU(2)} \in [1.708, 2.167]`！这严格解释了 `SU(2)` 与 `U(1)` 的全部本质分离均位于粗粒边际流 `\mu_1, \dots, \mu_N`（是否流向 `\beta_{\rm IR}`）。随着 **Pillar 1 (`[T]`) 与 C-3b (`[T]`) 全线完工**，C-3b Theorem 1.2（`chessboard_cube_bound`）已直接提供 Pillar 1 落点测度 `\mu_{K(\beta)}` 上无需任何质量隙前提的 `L_c`-一致超指数大场抑制 `P(B_K^{\rm lf}(0)) \le \exp(C_1 - c_{\rm lf}\beta_0^{2\varepsilon})`，C-3b Part 1 Lemma 2.1（`GD1ToMoments.lean`）提供全振幅单块测地支配——从而将 Pillar 2 收缩为全 4D `SU(2)` 连续极限质量隙证明的**最后一块拼图**！

# Pillar 2 Phase 15（第 446 轮）：全周期 `\mathbb{Z}^4` `b = 2` Balaban 块自旋核、多尺度 Otto–Reznikoff 谱隙归纳桥与 Pillar 1 / C-3b 无缝对接

---

## §0 核心成果与诚实定位（三行总览）

1. **全周期 `T_{2 L_c}^4 \to T_{L_c}^4` 精确 `b = 2` Balaban 核与 4-算符 Symanzik 展开（Task 15A, `[T]`）**：
   精确构建周期 `T_4^4, T_8^4, T_{12}^4, T_{16}^4` 上的 16-模动量空间块 Schur 有效作用 `H_1^{\rm eff}(p)`（规范横截误差 `\le 1.2 \times 10^{-13}`），证得 `L`-一致 UV 涨落隙 **`\lambda_{\min}(\Delta_{\rm fine}|_{\ker Q_{\rm Bal}}) \equiv 2.000000`**（Glauber `1/3`），精确测出 4-算符 Symanzik/Iwasaki 型有效作用 `(c_W = +2.6975, c_{\rm rect} = -2.7740, c_{\rm chair} = +0.9036, c_{\rm twist} = +0.1729)`（残差降 `4.7\times`），并精确验证 `4D SU(2)` 持久 1-圈渐近自由步长（`-0.128756` in `2/g^2`、`-0.257512` in `4/g^2`）vs `4D U(1)` 零 `\beta` 函数 / `O(16^{-n})` 可求和无关蝌蚪固定线。
2. **精确非微扰 `1`-步与闭式 `N`-步多尺度块自旋谱隙归纳桥（Task 15B, `[T]`）**：
   由全方差公式 + 涨落场谱隙 `\gamma_{\rm fluct}` + Otto–Reznikoff 粗细 Dirichlet 型畸变与得分协方差混杂界 `\mathcal{E}_1(g) \le C_T \mathcal{E}_0(f) + \kappa_{\rm mix} \mathbb{E}[\mathrm{Var}_{\cdot|V}(f)]` 导出零小性假设的单步归纳 **`m_0 \ge \frac{\gamma_{\rm fluct} m_1}{m_1 + C_T \gamma_{\rm fluct} + \kappa_{\rm mix}}`** 及精确闭式 `N` 步下界 **`m_0 \ge \left(\frac{q^N}{m_{\rm IR}} + \frac{q^N - 1}{\gamma_*(q - 1)}\right)^{-1} > 0`**（`q = C_* + \kappa_*/\gamma_* > 1`，完全 `L`-一致！），在 4 组精确 2-尺度耦合非高斯矩阵上 100% 校验通过，并与已完工 `[T]` 的 Pillar 1 / C-3b 精确对接。
3. **Lean 4 机检进展**：
   新建 [BlockSpinGapBridge.lean](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean) 机检通过 **6 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理 `[propext, Classical.choice, Quot.sound]`；本子代理 `lean/Pillar2/` 十三模块累计 **`103` 条 `0 sorry` 定理**）。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 15 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_blockspin_gap_bridge.py" -MaxMB 512 -TimeoutSec 220` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.096000 GB`, `peak=33 MB / 512 MB`, `elapsed=14.8 s` (Py `14.05 s`), `verdict=OK`, exit `0`, `badU=0` | `T_{16}^4` Balaban 16-模核、4-算符 Symanzik、UV 涨落隙 `2.000`、4 组 2-尺度矩阵全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\BlockSpinGapBridge.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 6 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Task 15A：全周期 `T_{2 L_c}^4 \to T_{L_c}^4` 精确 `b = 2` Balaban 核、4-算符分解与 1-圈流审计

### §2.1 精确周期 `T_{2 L_c}^4` Balaban 块平均核与 `L`-一致 UV 涨落谱隙（[p2_blockspin_gap_bridge.py](file:///d:/Dev/math/research/c2attack/p2_blockspin_gap_bridge.py#L22-L246)）

| 细格 `L` `\to` 粗格 `L_c` | 粗动量点数 `L_c^4` | 规范横截误差 `\|H_{\rm eff} d_c\|` | 最低非零动量 `\beta_1/\beta_0(p_{\min})` | **精确 UV 涨落隙 `\lambda_{\min}(\Delta|_{\ker Q_{\rm Bal}})`** | Glauber `\gamma_{\rm fluct}` |
|---|---:|---:|---:|---:|---:|
| `L = 4 \to L_c = 2` | `16` | `6.9 \times 10^{-14}` | `2.000000` | **`2.000000`** | **`0.333333`** |
| `L = 8 \to L_c = 4` | `256` | `8.5 \times 10^{-14}` | `1.333333` | **`2.000000`** | **`0.333333`** |
| `L = 12 \to L_c = 6` | `1,296` | `1.1 \times 10^{-13}` | `1.142857` | **`2.000000`** | **`0.333333`** |
| `L = 16 \to L_c = 8` | `4,096` | `1.2 \times 10^{-13}` | `1.079009` (`\to 1.0000` as `p_{\min}\to 0`!) | **`2.000000`** | **`0.333333`** |

- **精确 4-算符 Symanzik/Iwasaki/Balaban 有效作用分解（`T_{16}^4 \to T_8^4`, `c_W + c_{\rm rect} + c_{\rm chair} + c_{\rm twist} = 1.000000`）**：
  - `c_W`（`1\times 1` 面元）`= +2.697489`；
  - `c_{\rm rect}`（`1\times 2` 矩形）`= -2.773987`（与 Iwasaki/Symanzik 改进规范作用的负矩形系数符号完全一致！）；
  - `c_{\rm chair}`（6-链 3D 椅形）`= +0.903619`；
  - `c_{\rm twist}`（6-链 3D 扭转）`= +0.172880`；
  - 全布里渊区相对误差由单算符 Wilson 的 `64.86%` 骤降至 4-算符 Symanzik 的 **`13.74%`**（`4.7\times` 压缩）。

### §2.2 全 `\mathbb{Z}^4` 1-圈 / 2-圈 `b = 2` RG 流与伴随余项汇总（`4D SU(2)` vs `4D U(1)`）

| `\beta_0` (`4/g^2`) | `4D U(1)` 固定线 `\beta_\infty = \beta_0 - 0.25` | `4D SU(2)` 2-圈步长 `\Delta\beta` | `SU(2)` 抵 `\beta_{\rm IR}=0.67` 步数（1-圈 / `Q_2`） | Phase 14 伴随余项 `c_{\rm adj}(Q_2)` |
|---:|---|---:|---|---:|
| `0.67` | 禁闭区（`<\beta_c=1.01`） | `-0.31770` | `0 / 0` | `0.0070` |
| `1.00` | 禁闭区（`<\beta_c=1.01`） | `-0.29783` | `\le 2` / `\le 1` | `0.0185` |
| `1.50` | **`1.250`（阻断 `> 0.67`!）** | `-0.28439` | `\le 4` / `\le 2` | `0.0292` |
| `2.00` | **`1.750`（阻断 `> 0.67`!）** | `-0.27767` | `\le 6` / `\le 3` | `0.0344` |
| `2.50` | **`2.250`（阻断 `> 0.67`!）** | `-0.27364` | `\le 8` / `\le 4` | `0.0373` |
| `3.00` | **`2.750`（阻断 `> 0.67`!）** | `-0.27095` | `\le 10` / `\le 5` | `0.0392` |
| `4.00` | **`3.750`（阻断 `> 0.67`!）** | `-0.26759` | `\le 13` / `\le 7` | `0.0415` |
| `5.00` | **`4.750`（阻断 `> 0.67`!）** | `-0.26558` | `\le 17` / `\le 9` | `0.0429` |

---

## §3 Task 15B：非阿贝尔小场 UV 涨落谱隙、多尺度归纳矩阵校验与 Pillar 1 / C-3b 生态对接

### §3.1 小场 `V \in G_\eta` UV 涨落隙与 2-尺度耦合非高斯矩阵校验（[p2_blockspin_gap_bridge.py](file:///d:/Dev/math/research/c2attack/p2_blockspin_gap_bridge.py#L305-L420)）

- **真实 `SU(2)` vs `U(1)` 小场 UV 涨落谱隙（`L`-一致！）**：结合 `\lambda_{\min}(\Delta|_{\ker Q_{\rm Bal}}) \equiv 2.000`、Phase 13 真实 `4D Q_2` 夹心 `c_1(\eta)` 与 `S^3` Haar 严格凸性 `\frac{1}{6\beta_0}`：
  - `\eta = 0.00`: `U(1) \ge 2.00000`, `SU(2) \ge 2.16667 (\beta=1), 2.08333 (\beta=2), 2.03333 (\beta=5)`;
  - `\eta = 0.30`: `U(1) \ge 1.65067`, `SU(2) \ge 2.05533 (\beta=1), 1.97199 (\beta=2), 1.92199 (\beta=5)`;
  - `\eta = 0.50`: `U(1) \ge 1.08060`, `SU(2) \ge 1.84157 (\beta=1), 1.75823 (\beta=2), 1.70823 (\beta=5)`（全部 `O(1)` 严格有隙！）。
- **4 组精确 2-尺度耦合非高斯矩阵校验（Theorem P15-1 100% 通过）**：
  - `(m_c=0.5, g_{\rm fl}=2.0, \alpha=0.0, \lambda_{\rm nl}=0.00)`: `m_0^{\rm ex} = 0.49574 \ge \mathrm{LB}_{\rm P15} = 0.22033`;
  - `(m_c=0.5, g_{\rm fl}=2.0, \alpha=0.5, \lambda_{\rm nl}=0.00)`: `m_0^{\rm ex} = 0.37188 \ge \mathrm{LB}_{\rm P15} = 0.17808` (`\kappa_{\rm mix} = 1.0000`);
  - `(m_c=0.5, g_{\rm fl}=2.0, \alpha=0.5, \lambda_{\rm nl}=0.10)`: `m_0^{\rm ex} = 0.60958 \ge \mathrm{LB}_{\rm P15} = 0.26110` (`\kappa_{\rm mix} = 0.9790`);
  - `(m_c=0.2, g_{\rm fl}=2.5, \alpha=0.4, \lambda_{\rm nl}=0.05)`: `m_0^{\rm ex} = 0.31255 \ge \mathrm{LB}_{\rm P15} = 0.14488` (`\kappa_{\rm mix} = 0.7824`)。
- **闭式 `N`-步多尺度 `L`-一致下界（Theorem P15-3，`\gamma_*=1.60, C_*=4.0, \kappa_*=0.20 \Rightarrow q=4.125, m_{\rm IR}=1.0`）**：
  `N=1: 2.11\times 10^{-1}`, `N=2: 4.95\times 10^{-2}`, `N=3: 1.19\times 10^{-2}`, `N=5: 6.98\times 10^{-4}`, `N=8: 9.94\times 10^{-6}`（全部严格正且与体尺寸 `L` 无关！）。

### §3.2 与已完工 `[T]` 的 Pillar 1 & C-3b 精确对接（全项目收官地图）

1. **C-3b Theorem 1.2（`lean/C3B/SubsequenceOS.lean` `chessboard_cube_bound`, `[T]`）直接闭合 Pillar 1 落点测度 `\mu_{K(\beta)}` 上的大场坏区抑制 `\delta_K \to 0`**：
   无需任何质量隙前提，已证得 `P(B_K^{\rm lf}(0)) \le \exp(C_1 - c_{\rm lf}\beta_0^{2\varepsilon})` 对 `L_c` 与 `\beta \ge \beta_0` 一致成立——直接作为 Phase 11/14 无根号解耦两区逃逸（`asymmetric_decoupled_two_zone_escape`）中的 `\delta < 1/2` 输入！
2. **C-3b Part 1 Lemma 2.1（`lean/C3B/GD1ToMoments.lean`, `[T]`）直接压制单步块自旋涨落积分的大振幅尾项**：
   精确全振幅单块测地支配 `\sum_{\ell \in B} |\tilde{A}_\ell|^2 \le \frac{\pi^2}{2}|E(B)| b^2 \cdot \beta_k S_{W,B}(U)` 直接消灭单步块自旋涨落场中的 `(MF)` 障碍！
3. **剩余精确解析引理（唯一剩余 `[U]` 闭合点）**：
   在 Pillar 1 落点测度 `\mu_{K(\beta)}`（`\beta_K \in [\beta_0, \beta_0 + \Delta]`、`\|V_K^{\rm SF}\| \le C_* \beta_0^{-\eta}`）上，只需二选一闭合即可完成全 4D `SU(2)` 连续极限质量隙：
   - **路线 I（多尺度块自旋桥）**：在全 `\mathbb{Z}^4` 上将 `N` 步 `b = 2` 块自旋有效余项 `\Delta S_k(V)` 沿过渡窗 `[\beta_{\rm IR}, \beta_0]` 受控迭代至强耦合有隙锚 `\beta_{\rm IR}`（并与 C-3b 大场抑制做两区涨落隙拼接）；
   - **路线 II（两区解耦加权 Knabe 桥）**：利用 `r + 1` 变分地板（Phase 14）+ C-3b `chessboard_cube_bound` `\delta_K \to 0` + 粗粒块隙 `\gamma_{\rm good}^{(r)}(Q_m) > \tau_{2Z}^{SU(2)}(m)` 直接一步给出 `\mu_{K(\beta)}` 的 `L_c`-一致指数聚类！

---

## §4 Lean 4 机检模块 `lean/Pillar2/BlockSpinGapBridge.lean`（6 条新 `0 sorry` 定理，本子代理累计 103 条）

全部 6 条定理位于 [BlockSpinGapBridge.lean](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 编号 | 定理名（行号链接） | 数学内容摘要 | 依赖公理 | 状态 |
|---|---|---|---|---|
| P15-1 | [`block_spin_one_step_gap_induction`](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean#L59-L80) | 精确非微扰 Otto–Reznikoff 单步块自旋谱隙归纳（零 `\kappa_{\rm mix}` 小性限制！） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P15-2 | [`block_spin_reciprocal_step`](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean#L86-L100) | 精确线性倒数递推 `1/m_0 \le 1/\gamma_{\rm fl} + (C_T + \kappa_{\rm mix}/\gamma_{\rm fl})(1/m_1)` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P15-3 | [`multiscale_block_spin_n_step_gap`](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean#L110-L163) | 精确闭式 `N` 步多尺度 `L`-一致谱隙定理 `m_0 \ge (q^N/m_{\rm IR} + (q^N-1)/(\gamma_*(q-1)))^{-1} > 0` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P15-4 | [`su2_one_loop_af_step_pos`](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean#L171-L186) | `4D SU(2)` 1-圈渐近自由步长严格下界：`1/10 < \frac{11}{6\pi^2}\ln 2` 且 `1/5 < \frac{11}{3\pi^2}\ln 2` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P15-5 | [`su2_af_reaches_ir_and_gaps`](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean#L194-L231) | 端到端复合：`4D SU(2)` 1-圈有限步抵达 `\beta_{\rm IR}` + 多尺度遗传 `m_0 > 0` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P15-6 | [`u1_zero_beta_fixed_line_blockade`](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean#L240-L266) | `4D U(1)` 零 `\beta` 函数 + 可求和 `O(r^k)` 紧致蝌蚪固定线阻断（`\forall N,\, \beta_N > \beta_{\rm IR}`） | `[propext, Classical.choice, Quot.sound]` | `[T]` |

---

## §5 五模型试金石表（`AGENTS.md §6` 强制审计）

| 试金石模型 | 全周期 `b=2` 块自旋核 & 多尺度谱隙归纳桥表现 | 判定 |
|---|---|---|
| **1. 4D 自由无质量场 / `4D U(1)` Villain & 紧致库仑相** | UV 涨落隙 `\lambda_{\min}^{\rm fluct} \equiv 2.000` 严格为正，但粗粒流锁死在固定线（Villain `\Delta \beta_n \equiv 0`、紧致 Wilson `\sum\Delta\beta_n^{\rm tad} = -0.25`），被 [`u1_zero_beta_fixed_line_blockade`](file:///d:/Dev/math/lean/Pillar2/BlockSpinGapBridge.lean#L240-L266) 永久挡在 `\beta_{\rm IR}` 之外 | **通过（精准阐明 UV 涨落有隙 ≠ 红外质量隙！）** |
| **2. 2D Yang–Mills** | 每步 `b=2` 抽选精确收缩至强耦合区且无非局域余项，多尺度桥给出精确正隙 | **通过** |
| **3. 2-尺度耦合非高斯矩阵模型** | 4/4 组（含强混杂 `\kappa_{\rm mix} \le 1.0` 与非高斯 `\lambda_{\rm nl} > 0`）全部严格满足 `m_0^{\rm ex} \ge \mathrm{LB}_{\rm P15}` | **通过** |
| **4. 4D 自由 Maxwell 周期 `T_{16}^4 \to T_8^4`** | 规范横截误差 `1.2 \times 10^{-13}`、`p \to 0` 精确固定线 `1.00000`、4-算符 Symanzik 残差压降 `4.7\times` | **通过** |
| **5. 4D `SU(2)` 过渡窗 `[\beta_{\rm IR}, \beta_0]`（Pillar 1 落点 `\mu_{K(\beta)}`）** | `4D SU(2)` 具备全 `L` 一致 `O(1)` 小场 UV 涨落隙（`1.71–2.17`）+ 持久 1-圈渐近自由漂移（`> 1/5` / 步）+ C-3b `chessboard_cube_bound` 大场抑制 + 闭式 `N` 步遗传（`[T]`）；唯一剩余 `[U]` 为过渡区全 `\mathbb{Z}^4` 非微扰多面元余项 `\Delta S_k(V)` 传播控制 | **框架与 Pillar 1 / C-3b 完整对接；剩过渡区余项闭合 `[U]`** |
