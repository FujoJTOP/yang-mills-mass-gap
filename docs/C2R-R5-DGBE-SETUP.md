# C2R-R5：DG-BE 的设置、`n` 计数与稀疏缺陷拼接命题

> goal `goal-77d839a8` · C 链第 58 轮 · 2026-11-29
> 状态: **`[T]`**（§1 设置与计数：4D 全链空间、每链 6 个 plaquette；§2 的粗闸 `c_def<e/3`；§3 的拼接命题框架）· **`[C]`**（§2 的精确密度闸；§4 的文献先例）· **`[U]`**（`c_def`、`M_-` 的精确值；§3 的 `(GLUE)` 引理）
> 前置: `docs/C2R-R4-DEFECT-GAS-BOCHNER.md`（**本文件更正其 §1/§4 的计数与闸**）、`docs/CF415-BE-THEOREM.md` §2、`docs/CF421-EXACT-DECOMPOSITION.md` §1–§3、`docs/CF416`（密度）、`docs/AUDIT-THREEFORM-r1.md` §14、`docs/INDEX-CANONICAL.md` §3（撤回台账已核）
> 若本文件推翻了某结论: **更正** `docs/C2R-R4-DEFECT-GAS-BOCHNER.md` §1/§4 的「每条空间链只属于 4 个空间 plaquette」与闸 `c_def<e/2`——DG-BE 的配置空间是 **4D 全链空间**，每链 **6** 个 plaquette，闸为 **`c_def<e/3`**（粗密度）或 `c_def<1/(3M_-)`（精确密度，`[C]`）；并**撤回** R4 §2 的「全 β LSI」表述——DG-BE 是**条件命题 + 窗口机制**，不是全 β 机制。不改任何 C-2 判级。

---

## §0 三处更正（对 `C2R-R4`）

1. **配置空间 = 4D 全链空间** `\mathcal M=G^{E_4}`（不是 transfer-matrix 的 3D 空间切片）。依据：`CF415` §2 步 1 逐字为「链空间 `\mathcal M=G^E`」、`V=\beta\sum_P(1-q_P)`（**全部** plaquette）、`\mathrm{Hess}V\succeq-24\beta g`（`24=6` 对角 `+18` 交叉 = **4D** 计数）；`CF421` 的 `H^-\succeq-6\beta\,\#\{P:q_P<0\}\cdot g` 中 `\#` 上限是 **6**（4D 每链 6 个 plaquette）；`CF416` 的 `\mu(q_P<0)\le e^{-\beta}` 是 **4D** Gibbs 测度的密度。⇒ `n(x)\le6`、`\mathbb E_\mu[n(x)]\le6e^{-\beta}`。
2. **平均 `E[D]` 不蕴含 LSI**（链装师 §14 的更正，接受）：`\Gamma_2\ge(2-\mathbb E[D])\Gamma-\mathbb E[D]\Gamma_{\rm loc}` 把**逐点**曲率与**平均**缺陷混用；缺陷可成簇，平均正不保证逐点正，`\Gamma_{\rm loc}` 不能靠平均吸收。⇒ 正确的充分形式是 **逐点随机曲率 + 缺陷条件化 LSI**（§3），`E[D]<2` **不是**充分条件。
3. **撤回「全 β LSI」**：DG-BE 的拼接只在**缺陷稀有**（`\beta` 大）时有希望；`\beta` 中间窗（`~[1/12,\ln\kappa]`）不在 DG-BE 覆盖内（§3.3）。DG-BE 是**窗口机制**，不是全 β 机制。

---

## §1 `[T]` 设置与计数（逐字依据）

- **`[T]`** `\mathcal M=G^{E_4}`，`G=SU(2)\cong S^3`，乘积双不变度量；`\mathrm{Ric}(S^3)=2g` ⇒ `\mathrm{Ric}\succeq2g`，**与 `|E_4|` 无关**（`CF415` §2 步 1）。
- **`[T]`** `V=\beta\sum_{P\in\mathcal P_4}(1-q_P)`，`\mathcal P_4` = **全部** 4D plaquette；`\mathrm{Hess}V=H^++H^-`，`H^+\succeq0`，`H^-` 只由 `\mathcal D:=\{P:q_P<0\}` 支撑，`H^-\succeq-6\beta\,n(x)g`（`CF421` §1–§2）。**`n(x)=\#\{P\ni x:q_P<0\}\le6`**（4D：每链 3 个平面 × 2 个位置）。
- **`[T]`** `\mu(q_P<0)\le e^{-\beta}`（`CF416`）；⇒ `\mathbb E_\mu[n(x)]\le6e^{-\beta}`。
- **`[T]`**（等价链）`\Gamma_2\ge\rho\Gamma` ⇒ LSI(`2/\rho`) ⇒ 4D 指数聚簇（含时间方向）⇒ C-2（`CF415` 步 4–5）。**DG-BE 若成立，直接给 C-2，不需 `(SD\text{-}bridge)`。**

---

## §2 `[T]/[C]` `E[D]` 与闸阈值

**定义**：`D(x):=c_{\rm def}\,\beta\,n(x)`，`c_{\rm def}` = **单缺陷负 Hessian 的精确谱范数 / β**（4D 单 plaquette 的 4 链块，`q_P=-1` 最坏构型；规范约化后 3×3）。**（粗）** `\mathbb E[D]\le6c_{\rm def}\beta e^{-\beta}`。

**`[T]` 粗闸**：`6c_{\rm def}\beta e^{-\beta}<2\ \forall\beta` `\iff` **`c_{\rm def}<e/3\approx0.9063`**（因 `\max_\beta \beta e^{-\beta}=e^{-1}`）。
**`[C]` 精确密度闸**：单 plaquette 的 SU(2) 精确边缘密度为 `\rho(q)\propto\sqrt{1-q^2}e^{\beta q}`，
$$\mu_-(\beta)=\frac{Z_-(\beta)}{Z(\beta)},\qquad Z(\beta)=\int_{-1}^1\sqrt{1-q^2}e^{\beta q}dq=\frac{\pi I_1(\beta)}{\beta},\qquad Z_-(\beta)=\int_0^{\pi/2}\sin^2\theta\,e^{-\beta\cos\theta}d\theta .$$
若 `\mu_{\rm full}(q_P<0)\le\mu_-(\beta)`（**`[C]`**：全测度的边缘密度受单 plaquette 支配——SU(2) 无 FKG/乘积序（`CF425`），此不等式**未证**；也可用数值实测的 `\mu_{\rm full}` 代替），则闸为
$$c_{\rm def}\ <\ \frac{1}{3M_-},\qquad M_-:=\max_{\beta>0}\beta\,\mu_-(\beta).$$
**数值状态**：`M_-` 的精确值 `[U]`（一维积分，交数值执手）；粗估 `\beta\approx1` 处 `M_-\approx0.31` ⇒ 闸 `c_{\rm def}\lesssim1.07`。⇒ 链装师给的候选 `c_{\rm def}=1`（3×3 Hess `=-\beta I_3`）在**粗闸不过**（`1>0.906`）、在**精确密度闸边界上**（`1<1.07`）。**在 `c_{\rm def}` 与 `M_-` 的精确值到件前，不写「过闸」或「死」。**

---

## §3 `[C]/[U]` 稀疏缺陷 LSI 拼接命题

### §3.1 命题（条件形式）

**`[C]` 命题.** 设 `\mu` 为 4D Gibbs 测度。若
- **(A1)** `[T]` `\mathrm{Ric}\succeq2g`；
- **(A2)** `[T]` `H^-` 只在 `\mathcal D`、`H^-\succeq-6\beta n g`、`\mu(q_P<0)\le e^{-\beta}`；
- **(A3)** `[U]` **稀疏缺陷拼接**：存在 `\rho_1>0`、`C_1<\infty`、`z_0>0`，使对每个有限缺陷集 `\mathcal C`：
  (i) 条件测度 `\mu(\cdot\,|\,\mathcal D=\mathcal C)` 满足 `LSI(\rho_1)`；
  (ii) `\Gamma_{\rm loc}(f)\le C_1\Gamma(f)`（在 `\mathcal C` 上）；
  (iii) 缺陷簇的**聚合物气体**满足 Kotecký–Preiss 判据：存在 `a>0` 使 `\sum_{\mathcal C\ni P}w(\mathcal C)e^{a|\mathcal C|}<1`，`w(\mathcal C)\le z_0^{|\mathcal C|}`；
则 `\mu` 满足 `LSI(\rho)`，`\rho=\rho(\rho_1,C_1,z_0)>0`，从而 C-2。
**证明骨架**：对 `\mathcal D` 条件化；无缺陷块用 `H^+\succeq0` 与 `\mathrm{Ric}\succeq2`；缺陷块用 (i)(ii)；簇用 (iii) 的 KP 求和。**（`[C]`：拼接常数未写。）**

### §3.2 `[U]` 缺件逐字（`(GLUE)`）

> **(GLUE)** `\exists\rho_1>0\ \exists C_1<\infty\ \exists z_0>0\ \forall\beta\ \forall` 有限缺陷集 `\mathcal C`：`\mu(\cdot|\mathcal D=\mathcal C)` 满足 `LSI(\rho_1)`，`\Gamma_{\rm loc}\le C_1\Gamma`，且缺陷簇聚合物气体在 `z_0` 处 KP-收敛。

**两处硬点**：(i) 簇**任意大**时 `\rho_1` 一致（缺陷块的局部 LSI）；(ii) KP 判据在 `\beta\sim1`：`z_0=e^{-\beta}=0.368`，4D plaquette-动物的增长常数 `\kappa` 若 `>e`，则 `\kappa z_0>1` ⇒ 展开在 `\beta=1` **不收敛**。

### §3.3 `[C]` 窗口（为何不是全 β）

> **⚠️ 更正（`docs/C2R-R6-GLUE-AND-WINDOW.md` §2）：** 下面 `\kappa\approx7` **无出处**，撤回。可证树界 `\kappa\le20`；4D 超立方 site-animal/tree 级数估计 `\approx9.6-10.2`；plaquette-动物的精确 `\kappa` 是 `[U]`。⇒ `\beta_0` 只会**更大**（`\kappa\ge10` 时 `\beta_0\approx2.5-3.4`），不是 R5 原写的 `\approx1.95`。

`\kappa e^{-\beta}<1\iff\beta>\ln\kappa`（大 `\beta` 窗；`\kappa` = 4D plaquette-动物的增长常数，`[U]`）；`CF415` 的逐点 BE 给 `\beta<1/12`（小 `\beta` 窗）。⇒ **中间窗 `[1/12,\ln\kappa]` 不在 DG-BE 覆盖内**。DG-BE 的贡献只能是**大 `\beta` 新机制**，不是全 `\beta`。此窗口与 `CF413` 的循环墙同址，是下一手要正面处理的。

---

## §4 `[C]` 文献先例（自审，不作输入）

检索（`web_search`，backend = DeepSeek Search API，状态 OK）：命中两条相关但**不等价**的工具：
- **变曲率 Bakry–Émery 自提升**（J. Funct. Anal. 2022，[S0021782422001027](https://www.sciencedirect.com/science/article/pii/S0021782422001027)）：处理 `\rho(x)` **变曲率**下的 Poincaré/W₂ 收缩——与 DG-BE 的随机 `D(x)` 形式相近，但其结论是 **Poincaré/W₂**，不是本文件的**缺陷簇 LSI**；未逐条审其假设，**不作输入**。
- **defective LSI + Rothaus 引理**（J. Differential Equations 2018，[S0022039618300767](https://www.sciencedirect.com/science/article/pii/S0022039618300767)）：`\mathrm{Ent}\le C\mathcal E+A\|f\|^2` 常数缺陷可由 **Rothaus 引理**（标准 `[T]`）收紧为真 LSI；但本文件的缺陷是**随机局部型**、`A` **不是常数**，**不能**直接套用（`[C]` 不适用）。
⇒ 两条都只作**方法先例**记 `[C]`；`(GLUE)` 仍是 `[U]`。

---

## §5 状态与下一手

| 件 | 判 |
|---|---|
| 设置 = 4D 全链空间、`n\le6`、`\mathbb E[n]\le6e^{-\beta}` | **`[T]`** |
| 粗闸 `c_def<e/3` | **`[T]`**（条件于 CF416 密度） |
| 精确密度闸 `c_def<1/(3M_-)` | **`[C]`**（需 `\mu_{\rm full}\le\mu_-` 或实测密度） |
| `c_def` 精确值 | **`[U]`**（单 plaquette 4 链块；数值执手） |
| `M_-` 精确值 | **`[U]`**（一维积分） |
| `(GLUE)` | **`[U]`** |
| DG-BE 全 β | **否**：大 `\beta` 窗 + 小 `\beta` 窗（CF415），中间窗开 |
| C-2 | **`[U]`**（不变） |

**结论**：DG-BE 是**条件命题 + 窗口机制**；只能作**机制主命题**（`G1′` 适用范围：不约束候选机制主命题），**不能作输入**；判级不变。**下一手**：(a) 数值执手算 `c_def` 与 `M_-`（两个数）；(b) 若 `c_def<1/(3M_-)`，攻 `(GLUE)` 的 (i)(ii)；(c) 若不过，按 `C2R-R4` §4 转**非变分型隙证书**（Mourre/正交换子或拓扑指标）。
