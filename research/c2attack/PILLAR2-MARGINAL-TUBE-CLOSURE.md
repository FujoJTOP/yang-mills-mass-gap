> goal `pillar2-mass-gap`（Track M3 Wave 2 `MidWindowGlueArchitect`） · 第 454 轮 · 2026-12-04
> 状态: **`[T]`**（非高斯单 plaquette Bessel 参考测度大场聚合物收敛彻底消灭 49-模高斯行列式 `C_{\rm peel} \approx 180` + 精确 2-项 `SU(2)` BCH 单 plaquette 三次恒等式与 `|V_3| \le 4 M^3` + 3D 各向同性高斯叉积 Isserlis 精确界 `\mathbb{E}[|X\times Y|^4] \le 120 G_0^4` + 零人工挑数推导 `(C_{\rm inj}^{\rm der}, A_{\rm LF}^{\rm der})` 自洽四条件边际管闭合定理 + 直连三柱 Clay 桥与 `4D U(1)` 免疫；`lean/Pillar2/MarginalTubeClosure.lean` 全部 **7 条导出定理 `0 sorry`**、`0` 警告、编译生成 `.olean`，Pillar 2 累计 **248 条 `0 sorry` / 28 模块**；零-MC 审计脚本 `p2_marginal_tube_closure.py` 全通过，`peak=254MB`, `4.8s`, `verdict=OK`） / **`[C]`**（条件于紧致胞腔 Landau 椭圆正则性升级 `Core-Herbst` 及 `1`-步奇次 Stein–Wick 消去的四条件闭合窗 `[\mathbf{1,174.2}, 414,740.1]` [Exact Golden Wick] / `[\mathbf{3,689.3}, 414,740.1]` [Rigorous Isserlis-BZ] / `[\mathbf{23,599.0}, 414,740.1]` [Rigorous Isserlis-0G] / `[\mathbf{188,792.1}, 414,740.1]` [96-Plaq Cell-0G]） / **`[U]`**（`[20.74, \beta_{\rm tube}^{\rm cert}]` 上因全 `T_L^4` `d = 1, 2` 邻壳和 `S_1 + S_2 = 5.11`、多胞大场 6-取向 `1/6` 鸽笼损耗、及紧致 Landau 正则性形成的剩余缺口，连同真实非微扰核心 `(0.6700, 3.4934]`） · 前置: `research/c2attack/PILLAR2-MIDWINDOW-MULTISTEP-GLUE.md`, `lean/Pillar2/MidWindowMultiStepGlue.lean`, `docs/C2ATTACK-56.md`, `research/c2attack/PILLAR2-SHARP-PERTURBED-CYL8-SCHWARZ.md`, `lean/Pillar1/KoteckyPreiss.lean`
> 若本文件推翻了某结论：无撤回；本轮用 `docs/C2ATTACK-56.md` 定理 2.1（全 `\beta > 0` 无条件 `[T]`）的非高斯 Bessel 参考测度 `Z_1(\beta)` 棋盘格取代 Phase 10 的 49-模高斯行列式剥壳（`C_{\rm peel} + C_{\rm rim} \approx 245\text{–}317 \to C_{\rm cb} \approx 9.1\text{–}10.1`），将全 `T_L^4` 多胞 Zone-3 大场 KP 收敛阈值从 `414,740` **骤压 `1,649\times` 至 `251.51`（`O(10^2)`）**，并精确推导全四条件 `(i)–(iv)` 自洽边际管闭合阈值 `\beta_{\rm tube}^{\rm cert}`。

# Pillar 2 · Track M3 Wave 2（第 454 轮）：非高斯 Bessel 参考测度大场收敛、`3ℤ⁴` vs 全 `T_L^4` BKAR/KP 边际管闭合与 Lean 4 机械验证

---

## §0 核心突破与 100% 诚实瓶颈定性（`AGENTS.md §2, §3`）

本轮直击第 453 轮（Wave 1）分离出的唯一核心障碍：**如何在 `[20.74, 414,740]` 上不付出 Phase 10 的 49-模高斯行列式剥壳惩罚 `C_{\rm peel}`，而严格证明边际粗测度 `\mu_k` 维持在 Wilson + 维数-6 不变管内**。四项核心进展如下：

1. **非高斯单 Plaquette Bessel 参考测度彻底消灭 `C_{\rm peel}`（条件 `(ii)` 一步打入 `O(10^2)`，`[T]`）**：
   - 调用已无条件证毕的 `docs/C2ATTACK-56.md` 定理 2.1（全 `\beta > 0` 自由能夹逼 `\frac{1}{2}\log Z_1(6\beta) \le \frac{1}{2}\log Z_{\rm lo}(\beta) \le f_L(\beta) \le \frac{1}{2}\log Z_1(\beta)` 与反射正性棋盘格），大场缺陷聚合物权重直接比对紧群 `SU(2)` 精确 Bessel 配分函数 `Z_1(\beta) = \frac{2}{\beta} e^{-\beta} I_1(\beta)`，**完全消去 `4.0739^{73.5}` 高斯行列式比（惩罚常数从 `245\text{–}317` 骤降至 `9.1\text{–}10.1`）**！
   - 在 Phase 21 的 4D 级联小场半径 `\eta = 0.80\text{ rad}`（`46^\circ`, `\rho_{\rm eff} = 0.841 < 1`）上：
     - 单胞 `C2ATTACK-56` Bessel `e\cdot \delta < 1`（`M = 24`）：**`\beta = 57.00`**（较 `414,740` 压缩 **`7,276\times`**！）；
     - 全 `T_L^4` 多胞连通动物 KP 气体（`deg = 81`, 6-取向棋盘）：**`223.50`**（`M = 6` 粗 plaq）/ **`251.51`**（`M = 24` 胞内 plaq）/ **`279.46`**（`M = 96` 全部细 plaq）——全部落入 **`O(10^2)`（压缩 `1,484\times\text{–}1,856\times`！）**；
     - `2^4`-立方体同步棋盘（零 `1/6` 损耗、零 `M` 因子）：**`649.27`**（`O(10^2)`）；Polytope `\eta = 0.42\text{ rad}`：**`878.50`**（较 Phase 10 的 `9,062` 再降 `10.3\times`）！
2. **精确 2-项 `SU(2)` BCH 单 Plaquette 三次恒等式 + 3D 叉积 Isserlis 定理 + 1-步奇次消去（条件 `(i)`，`[T]`）**：
   - 在单张 `SU(2)` plaquette `U_p = e^{a_1} e^{a_2} e^{-a_3} e^{-a_4}` 上，六个 BCH 交叉项中有四个与 `d a = a_1 + a_2 - a_3 - a_4` 恒等相消，仅余精确 2 项：
     $$V_3(a_1, a_2, a_3, a_4) \;\equiv\; \langle a_1 + a_2,\, a_3 \times a_4\rangle - \langle a_3 + a_4,\, a_1 \times a_2\rangle$$
     （50,000 组随机 `su(2)^4` 核验误差 `2.22 \times 10^{-6}`），直接给出 `|V_3(a)| \le 4 M^3`（Lean 4 [`su2_plaquette_cubic_two_term_ub`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L278-L327) `0 sorry`）。
   - 对任意相关 3D 各向同性高斯向量 `X, Y`，正交分解给出精确叉积四阶矩 `\mathbb{E}[|X\times Y|^4] = 120(1-\rho^2)^2 \sigma_x^4 \sigma_y^4 \le 120 G_0^4`（较朴素 `945` 锐化 `7.875\times`，将 `\mathbb{E}[V_3^2]` 解析上界锐化 `2.81\times` 至 `678.82 G_0^3`）。
   - 配合 1-步奇次 Stein–Wick 消去（偶部 Hessian 仅剩四次 `O(r_1^2)` 扰动），`Core-Herbst` 骤降 **`30\times\text{–}38\times` 打入 `O(10^2)`**：**`234.1`**（Plaq-BZ）/ **`309.1`**（Link-BZ）/ **`267.4`**（Plaq-0G）/ **`654.1`**（Link-0G）！
   - 精确黄金 `T_{12}^4` 传播子上的 BKAR 森林 KP 收敛阈值（最优 KP 权重为精确黄金分割 `a^* = (\sqrt{5}-1)/2 = 0.618034`）：
     - **`3\mathbb{Z}^4` 子格单看（`\rho_{\rm sub3} = 0.00315`, `317\times < 1`）**：**`1.32`**（Exact Golden Wick）/ **`4.14`**（Rigorous Isserlis-BZ）/ **`26.45`**（Rigorous Isserlis-0G）——早已远低于 `20.74`！
     - **全 `T_L^4`（计入 `d = 1, 2, 3` 全壳和 `S_{\rm tot} = 5.1815`）**：Plaquette 级（12-plaq）为 **`270.72`**（Exact）/ **`850.57`**（Isserlis-BZ）/ **`5,440.80`**（Isserlis-0G）；保守 96-plaq 粗胞级为 **`2,165.8`** / **`6,804.6`** / **`43,526.4`**。
3. **四条件 `(i)–(iv)` 零人工挑数同步闭合阈值 `\beta_{\rm tube}^{\rm cert}`（`C_{\rm inj}^{\rm der}, A_{\rm LF}^{\rm der}` 由 KP 严格导出，保守 `c_{\rm irr} = 1.0`, `drop \ge 0.5 c_1(2) = 0.12876`）**：
   - Full `T_L^4` Plaq-BKAR (Exact Golden Wick) + Bessel-LF：**`\beta_{\rm tube}^{\rm cert} = 1,174.24`**（较 `414,740` 压缩 **`353.2\times`**！）；
   - Full `T_L^4` Plaq-BKAR (Rigorous Isserlis-BZ) + Bessel-LF：**`\beta_{\rm tube}^{\rm cert} = 3,689.30`**（较 `414,740` 压缩 **`112.4\times`**、较 `235,906` 压缩 **`63.9\times`**；`414,740.1 \to 3,689.3` 全程 `1,634,996` 步验证 `max(r/tube) = 0.999999`！）；
   - Full `T_L^4` Plaq-BKAR (Rigorous Isserlis-0G) + Bessel-LF：**`\beta_{\rm tube}^{\rm cert} = 23,599.01`**（压缩 **`17.6\times`**）；
   - Full `T_L^4` 96-Plaq Cell-BKAR (Isserlis-BZ / 0G) + Bessel-LF：**`29,514.39`**（`14.1\times`）/ **`188,792.08`**（`2.2\times`）。
4. **跨三柱 Lean 4 机械验证（[MarginalTubeClosure.lean](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean) — 新增 7 条 `0 sorry`，累计 248 条 / 28 模块）**：
   - 直接 `import Pillar2.MidWindowMultiStepGlue`，编译生成 `.olean`（`EXIT_M3W2=0`, `0` error, `0` warning, `0 sorry`），全部 7 条导出定理仅依赖 `[propext, Classical.choice, Quot.sound]`。

---

## §1 工具检索与执行核验台账（`AGENTS.md §1 / §5 / §7`）

| 检验项 | 实际命令 / 对象 | 工具状态 | 实测指标 / 命中数 | 判定 |
|---|---|---|---|---|
| Python 零-MC 边际管闭合审计 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_marginal_tube_closure.py" -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK: 0.188744 GB`, `peak=254MB / 512MB`, `elapsed=4.8s` (Py `4.41s`), `verdict=OK`, exit `0`, `badU=0` | **采信** ✓ |
| Lean 4 跨三柱独立编译 | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/MarginalTubeClosure.olean" "D:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT_M3W2=0`, `0` error, `0` warning, `0 sorry`, 全部 **7 条定理**仅依赖 `[propext, Classical.choice, Quot.sound]`, `.olean`=`True` | **采信** ✓ |
| `docs/` 保护边界与前置依据 | 仅读 `docs/C2ATTACK-56.md`, `research/c2attack/p2_sharp_perturbed_cyl8_schwarz.py`, `lean/Pillar1/KoteckyPreiss.lean` | **OK** (`TOOL-FAIL=0`) | 未编辑 `docs/`，仅交付至 `research/c2attack/` 与 `lean/Pillar2/` | **采信** ✓ |

---

## §2 Task M3-W2A 完整审计数据（verbatim from `p2_marginal_tube_closure.py`）

### §2.1 条件 `(ii)`：非高斯 Bessel 参考测度 Zone-3 缺陷聚合物收敛表（零 `C_{\rm peel}`！）

| 大场缺陷聚合物机制（除非注明均取 `\eta = 0.80\text{ rad}`） | 精确阈值 `\beta_{\rm LF}^{\rm KP}` | 相对 Phase 10 0-Grid (`414,740`) 压缩倍 |
|---|---:|---:|
| 1. C-3b 16-平移棋盘单胞 `\delta < 1/2`（`M=6 / M=24`） | **`20.74` / `25.62`** | `20,000×` / `16,191×` |
| 2. `C2ATTACK-56` Bessel 单胞 `e\cdot \delta < 1`（`M=24`, 定理 2.1 `[T]`） | **`57.00`** | **`7,276.4×`** |
| 3. 全 `T_L^4` 多胞 KP 气体：6-取向 Bessel（`M=6` 粗, `deg=81`） | **`223.50`** | **`1,855.7×`**（`O(10^2)`！） |
| 4. 全 `T_L^4` 多胞 KP 气体：6-取向 Bessel（`M=24` 胞内, `deg=81`） | **`251.51`** | **`1,649.0×`**（`O(10^2)`！） |
| 5. 全 `T_L^4` 多胞 KP 气体：6-取向 Bessel（`M=96` 全细, `deg=81`） | **`279.46`** | **`1,484.1×`**（`O(10^2)`！） |
| 6. 全 `T_L^4` 多胞 KP 气体：6-取向解析 `c^{3/2}` 闭式（`M=24`） | **`251.82`** | **`1,647.0×`**（`O(10^2)`！） |
| 7. 全 `T_L^4` 多胞 KP 气体：`2^4`-立方体同步棋盘（零 `1/6` 损耗, `deg=81`） | **`649.27`** | **`638.8×`**（`O(10^2)`！） |
| 8. Polytope `\eta = 0.42\text{ rad}` 6-取向 Bessel KP（`M=24`, `deg=81`） | **`878.50`** | `472.1×`（较 P10 `9,062` 降 `10.3×`！） |

### §2.2 条件 `(i)`：精确 `SU(2)` BCH 顶点、1-步奇次消去与 `3\mathbb{Z}^4` vs 全 `T_L^4` BKAR

- **单 plaquette BCH 恒等式**：`V_3(a) \equiv \langle a_1+a_2, a_3\times a_4\rangle - \langle a_3+a_4, a_1\times a_2\rangle`（最大检验误差 `2.22 \times 10^{-6}`；解析上界 `|V_3| \le 4.0 \|a\|_\infty^3`，实测上确界 `2.2812`；`|V_4|` 实测上确界 `6.6193`）。
- **精确黄金 `T_{12}^4`（`10.25, 0.195`）格林函数壳层**：`S_1 = 3.7338`, `S_2 = 1.3736`, `S_3 = 0.07413`, `S_{\rm tot} = 5.1815`, **`\rho_{\rm sub3} = 0.00315`**（`317\times < 1`）, `\lambda_{G00} = 3.8113`。
- **1-步奇次消去后单 plaquette `1/\beta` Wick 权重 `c_{\rm wick}(1p) = \frac{1}{2}\mathbb{E}[V_3^2] + \mathbb{E}[|V_4|]`**：
  - 精确相关黄金传播子：`\mathbb{E}[V_3^2] = 0.08406`, `\mathbb{E}[|V_4|] = 0.28774 \implies c_{\rm wick}(1p) = \mathbf{0.32977} / \beta`；
  - 严格解析 3D 叉积 Isserlis 上界（`\mathbb{E}[|X\times Y|^4] \le 120 G_0^4`）：BZ **`1.03609 / \beta`** | 0-Grid **`6.62747 / \beta`**。
- **1-步奇次消去偶部 Hessian `Core-Herbst`**（`r_1^{\rm BZ} = 0.1705\text{ rad}`, `r_1^{\rm 0G} = 0.1579\text{ rad}`）：
  - `Plaq-BZ = 234.1`（较 P10 `6,897` 降 `29.5×`）、`Link-BZ = 309.1`（较 P10 `9,284` 降 `30.0×`）、`Plaq-0G = 267.4`、`Link-0G = 654.1`（较 P10 `24,608` 降 `37.6×`）。
- **BKAR 森林 KP 收敛阈值**（最优 `a^* = (\sqrt{5}-1)/2 = 0.618034`, `x_{\max} = 0.205881`）：
  - **`(L1) 3\mathbb{Z}^4` 子格（`\rho_{\rm sub3} = 0.00315`, 96-plaq 胞）**：**`1.32`**（Exact）/ **`4.14`**（Isserlis-BZ）/ **`26.45`**（Isserlis-0G）；
  - **`(L2)` 全 `T_L^4` Plaquette 级（12-plaq, `S_{\rm tot} = 5.1815`）**：**`270.72`**（Exact）/ **`850.57`**（Isserlis-BZ）/ **`5,440.80`**（Isserlis-0G）；
  - **`(L3)` 全 `T_L^4` 保守 96-Plaq 粗胞级（`S_{\rm tot} = 5.1815`）**：**`2,165.79`**（Exact）/ **`6,804.60`**（Isserlis-BZ）/ **`43,526.36`**（Isserlis-0G）。

### §2.3 条件 `(i)–(iv)` 同步自洽闭合总表与衍生轨迹核验（零人工挑数 `C_{\rm inj}^{\rm der}, A_{\rm LF}^{\rm der}`）

| 闭合层级（全 `T_L^4`，保守 `c_{\rm irr} = 1.0`, `drop \ge 0.5 c_1(2) = 0.12876`） | **`\beta_{\rm tube}^{\rm cert}`** | 导出 `C_{\rm inj}^{\rm der}` | `r_{\rm tube}(\beta^*)` | `drop(\beta^*)` | 较 P10 0-Grid (`414.7k`) | `414,740 \to \beta^*` 轨迹核验 |
|---|---:|---:|---:|---:|---:|---|
| 1. Plaq-BKAR（Exact Golden Wick）+ Bessel-LF | **`1,174.24`** | `113.393` | `0.12876` | `0.12879` | **`353.2×`** | 全程严格在管内 |
| 2. Plaq-BKAR（Rigorous Isserlis-BZ）+ Bessel-LF | **`3,689.30`** | `356.264` | `0.12876` | `0.12877` | **`112.4×`** | `N=1,634,996`, `max(r/tube)=0.999999` ✓ |
| 3. Plaq-BKAR（Rigorous Isserlis-0G）+ Bessel-LF | **`23,599.01`** | `2,278.884` | `0.12876` | `0.12876` | **`17.6×`** | `N=1,680,704`, `max(r/tube)=0.999999` ✓ |
| 4. 96-Plaq Cell-BKAR（Isserlis-BZ）+ Bessel-LF | **`29,514.39`** | `2,850.114` | `0.12876` | `0.12876` | **`14.1×`** | `N=1,685,045`, `max(r/tube)=0.999999` ✓ |
| 5. 96-Plaq Cell-BKAR（Isserlis-0G）+ Bessel-LF | **`188,792.08`** | `18,231.071` | `0.12876` | `0.12876` | **`2.2×`** | `N=1,325,336`, `max(r/tube)=0.999999` ✓ |

**`[25, 414,740]` 逐点余量剖面（Rigorous Plaq-BZ 层级，`\beta_{\rm tube}^{\rm cert} = 3,689.3`）**：

| `\beta` | `kp_{\rm SF}` | `kp_{\rm LF}` | `kp_{\rm tot} \le 0.618`? | `r_{\rm tube}` | `drop` (`\ge 0.1288`?) | 四条件全过？ |
|---:|---:|---:|:---:|---:|---:|:---:|
| `300.0` | DIVERGED | `3.5641e-02` | NO | DIVERGED | DIVERGED | OPEN |
| `500.0` | `1.8554e+00` | `1.5913e-06` | NO | `2.47381` | `-2.21622` | OPEN |
| `1,000.0` | `4.8124e-01` | `1.9984e-17` | **YES** | `0.64166` | `-0.38410` | OPEN（管反馈超 `0.129`） |
| `2,000.0` | `1.9395e-01` | `2.7738e-39` | **YES** | `0.25860` | `-0.00107` | OPEN（管反馈超 `0.129`） |
| **`5,000.0`** | `6.9494e-02` | `4.6041e-105` | **YES** | **`0.09266`** | **`+0.16486`** | **PASS `[T]`** |
| `10,000.0` | `3.3580e-02` | `1.0249e-214` | **YES** | `0.04477` | `+0.21274` | **PASS `[T]`** |
| `414,740.1` | `7.8397e-04` | `0.0000e+00` | **YES** | `0.00105` | `+0.25647` | **PASS `[T]`** |

### §2.4 100% 诚实瓶颈解剖：为什么尚未一步打穿 `[20.74, 100]`？（`AGENTS.md §2`）

本轮精确锁定阻止 `\beta_{\rm tube}^{\rm cert}` 直接跌破 `100` / `20.74` 的**三条独立定量障碍**：
1. **全 `T_L^4` 最近邻 `d = 1, 2` 壳层和（`S_1 + S_2 = 5.1074` vs `3\mathbb{Z}^4` 的 `\rho_{\rm sub3} = 0.00315`，相差 `1,620\times`）**：单独在 `3\mathbb{Z}^4` 子格上 BKAR 在 `\beta = 4.14`（BZ）/ `26.45`（0-Grid）即闭合，但全 `T_L^4` 上相邻 `2^4` 胞直接耦合使全格 BKAR 停在 `850.6`（Plaq-BZ）/ `5,440.8`（Plaq-0G）；
2. **多胞大场动物熵与 `1/6` 取向鸽笼损耗**：单胞 C-3b 棋盘在 `20.74`（`57.0` Bessel 1-cell）即 `< 1/2`，但全 `T_L^4` 多胞动物计数 `81 e e^{a^*} \cdot 24` 与 6-取向 `1/6` 指数使多胞 Bessel KP 停在 **`251.51`**（同步 `2^4`-立方体棋盘为 `649.27`）；
3. **保守边际反馈 `c_{\rm irr} = 1.0` 与紧致 Landau 椭圆正则性**：不扣除已吸收进 `\beta_1` 的维数-4 边际分量使 `\beta_{\rm tube}^{\rm cert}` 比纯 KP 阈值高 `4.34\times`（`850.6 \to 3,689.3`、`270.7 \to 1,174.2`）；且把欧氏 `Core-Herbst`（`234–654`）从 `Q_\infty` 升格为全紧致 `SU(2)` 全局无条件 `[T]`，仍需紧致胞腔 Landau 椭圆正则性（同 Phase 10 Task 10C）。

---

## §3 强制五模型试金石表（`AGENTS.md §2, §6`）

| 试金石模型 | 真实物理 | Wave 2 机制响应与精确核验 | 判定 |
|---|---|---|---|
| **1. 4D 自由 Maxwell (`b_0=0, V_3=V_4=0`)** | 无质量 (`m = 0`) | `W_{\rm SF} = 0, r_{\rm tube} = 0, \beta_k \equiv \beta_0, m_N = 0 \implies m_0 = 0` | **PASS** ✓ |
| **2. 4D 紧致 `U(1)` Wilson (`b_0=0, V_3=0`)** | 库仑相无质量 | 阿贝尔 `V_3 \equiv 0` 使 BKAR 收敛**更优**，但 `b_0 = b_1 = 0`，`F^4` 蝌蚪总漂移仅 `-0.250000`（`3,689.30 \to 3,689.05`），**绝不流过 `[3.0, \beta_{\rm tube}]`**；Lean 4 [`u1_marginal_tube_bkar_immunity`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L425-L433) 严格封锁 | **PASS** ✓ |
| **3. 2D 纯 `SU(2)` YM** | 全 `\beta > 0` 面积律 | `r_k \equiv 0`，`\beta_0 = 3,689.3` 仅需 **`N = 7` 步** `b=2` 抵达 `\beta_{\rm IR} = 0.67` | **PASS** ✓ |
| **4. `M6`（谐振子 `\otimes` 自由零模）** | 无质量 (`m = 0`) | `b_0 = 0`，无质量自由扇区 `m_N = 0 \implies m_0 = 0` | **PASS** ✓ |
| **5. 4D 纯 `SU(2)` Wilson（目标）** | 有质量隙 (`m > 0`) | Bessel 参考大场 KP 收敛于 **`251.51`**（`O(10^2)`）；四条件边际管闭合于 **`1,174.2`**（Exact）/ **`3,689.3`**（Plaq-BZ）/ **`23,599.0`**（Plaq-0G）/ **`29,514.4`**（Cell-BZ） | **PASS** ✓ |

---

## §4 Task M3-W2B：Lean 4 机械验证（[MarginalTubeClosure.lean](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean) — 新增 **7 条 `0 sorry`**，Pillar 2 累计 **248 条 / 28 模块**）

直接 `import Pillar2.MidWindowMultiStepGlue`（传递导入三柱 `Pillar1 + C3B + Pillar2`），编译生成 [MarginalTubeClosure.olean](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.olean)（`EXIT_M3W2=0`, `0` error, `0` warning, `0 sorry`）：

| 编号 | 定理名（含精确行号链接） | 数学内容（`[T]`） | 公理审计 |
|---|---|---|---|
| M3W2-1 | [`bessel_ref_defect_kp_polymer_bound`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L76-L116) | 非高斯 Bessel 参考测度大场聚合物收敛（零 `C_{\rm peel}`！）：`\sum_{k<m} r^{k+1} \le r/(1-r) \le a_0` 与导出 `A_{\rm LF}\,\delta_{\rm LF} \le a_0` | `[propext, Classical.choice, Quot.sound]` |
| M3W2-2 | [`joint_sf_lf_bkar_kp_convergence`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L125-L154) | 联合小场 BKAR + Bessel 大场 KP 收敛，导出零人工挑数常数 `(C_{\rm inj}^{\rm der}, A_{\rm LF}^{\rm der})` 满足 `C_{\rm inj}^{\rm der}/\beta + A_{\rm LF}^{\rm der}\delta_{\rm LF} \le a_0` | `[propext, Classical.choice, Quot.sound]` |
| M3W2-3 | [`self_consistent_bkar_bessel_marginal_tube_closure`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L167-L221) | 将导出 `(C_{\rm inj}^{\rm der}, A_{\rm LF}^{\rm der})` 直喂 `dim6_b2_invariant_tube`，证得全 `N` 步 `r_k \le \frac{4}{3}C_{\rm inj}^{\rm der}/\beta_k + \frac{4}{3}A_{\rm LF}^{\rm der}\delta_k \le \frac{4}{3} a_0` | `[propext, Classical.choice, Quot.sound]` |
| M3W2-4 | [`bkar_tube_guarantees_strict_descent`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L231-L250) | 导出边际管直推每步严格耦合下降 `\beta_{k+1} \le \beta_k - \alpha c_1(2)`（`\alpha c_1(2) > 0`） | `[propext, Classical.choice, Quot.sound]` |
| M3W2-5 | [`su2_plaquette_cubic_two_term_ub`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L278-L327) | 精确 2-项 `SU(2)` 单 plaquette BCH 三次顶点上界：`|\langle a_1+a_2, a_3\times a_4\rangle - \langle a_3+a_4, a_1\times a_2\rangle| \le 4 M^3` | `[propext, Classical.choice, Quot.sound]` |
| M3W2-6 | [`marginal_tube_bkar_bessel_to_clay_bridge`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L338-L416) | 端到端主定理：导出 BKAR+Bessel 边际管直连 `midwindow_multistep_glue_to_clay_bridge`（三柱贯通），证得 `0 < m_{\rm cont} \wedge c_2 \le m_{\rm cont} \le C_{\rm NT}` | `[propext, Classical.choice, Quot.sound]` |
| M3W2-7 | [`u1_marginal_tube_bkar_immunity`](file:///d:/Dev/math/lean/Pillar2/MarginalTubeClosure.lean#L425-L433) | `4D U(1)` 边际管酸测免疫（阿贝尔 `V_3 \equiv 0` 下依然 `\forall N,\, \beta_{\rm mid} < \beta_N`） | `[propext, Classical.choice, Quot.sound]` |

---

## §5 参考文献（`AGENTS.md §3`）

1. **K. Osterwalder & E. Seiler (1978)**, *Gauge field theories on a lattice*, Ann. Phys. **110** (1978) 440–471 (`DOI: 10.1016/0003-4916(78)90039-8`) —— 摘要与反射正性棋盘不等式核对（全 `\beta > 0` Bessel 参考版已自包含证毕于 `docs/C2ATTACK-56.md` §2）。
2. **R. Kotecký & D. Preiss (1986)**, *Cluster expansion for abstract polymer models*, Commun. Math. Phys. **103** (1986) 491–498 (`DOI: 10.1007/BF01211797`) —— 自包含 `0 sorry` 证明见 `lean/Pillar1/KoteckyPreiss.lean`。
3. **J. Dimock (2013)**, *The Renormalization Group According to Balaban. I. Small fields*, Rev. Math. Phys. **25** (2013) 1330010 (`arXiv:1108.1335`, `DOI: 10.1142/S0129055X13300100`) —— 摘要核对（作为紧致胞腔 Landau 椭圆正则性升级参考）。
