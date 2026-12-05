# C2HESS · 第 1 轮：`Hess V=H⁺+H⁻` 的**有效曲率下界**与 β-标度判定 —— `ρ=O(1)`，不是 `O(a(β))`

> goal `goal-77d839a8`（C 链 · C-2 四类新输入 · 第 4 类：精确分解给曲率下界）
> 第 1 轮（C2HESS 线）· 2026-11-29
> 状态: **`[T]`**（§1 的曲率表达式与两个半群；§2 的逐点界；§3.3 的标度锁定）+ **`[C]`**（§3.4 Hessian 度量 / 一步 RG 的标度论证；§4.2 的密度界）+ **`[U]`**（§4.4 缺陷条件化估计 `(GLUE)`）
> 前置: `docs/CF421-EXACT-DECOMPOSITION.md`、`docs/CF419-VACUUM-PSD.md`、`docs/CF415-BE-THEOREM.md`、`docs/AUDIT-THREEFORM-r1.md` §14.2/§14.6、`docs/C2R-R5-DGBE-SETUP.md` §3.2、`docs/C2R-13-NONSYNC-COUPLING.md` §2、`docs/GAP-VAR-14-E1-EXPONENT-BOOKKEEPING.md`、`docs/REFS-FOURINPUT.md` §1.4、`docs/INDEX-CANONICAL.md` §3/§13（撤回台账已核，见 §6.3）
> 若本文件更正某结论：**判定（补充）**：`docs/REFS-FOURINPUT.md` §1.4 列出的两情形，本模型落在 `O(1)` 一支（§3.3），不是 `O(a(β))`；**不改任何判级**，不撤回 `CF415`/`CF419`/`CF421` 的任何 `[T]` 内容。

---

## §0 首答（五条）

1. **有效曲率表达式**（4D 全链空间、乘积双不变度量、`Ric=2`）：
$$\kappa(x)\ =\ \lambda_{\min}\big(\mathrm{Ric}+\mathrm{Hess}V\big)(x)\ =\ 2-\beta\,\mu(x),\qquad \mu(x)=\sup_{A}\frac{\sum_{P}\frac{d^{2}}{dt^{2}}q_{P}}{|A|^{2}} .$$
`Hess V=H⁺+H⁻`、`H⁺⪰0`、`H⁻` 只由 `q_P<0` 支撑、`−24≤μ≤24`（`μ>0` 只在 `q_P<0` 时出现）。**`[T]`**（`CF419` §2–§3、`CF421` §1–§2、`CF415` §2 步 1–2）。

2. **沿 W₂ 流**：`κ_eff:=ess inf_x κ(x)`。若 `κ_eff>0`，则 `Γ₂≥κ_effΓ ⇒ LSI(2/κ_eff) ⇒` 质量隙 `m≥cκ_eff`（`c>0` 绝对常数）。**`[T]`**（`Γ₂⇒LSI⇒` 隙链；`CF415` 步 4–5）；`W₂` 收缩形式标 **`[C]`**（标准 BE⇒W₂ 结论，另行核）。

3. **`P=Ω^{-1}TΩ` 的半群**：一步 `W₂` 收缩率 `q` ⇒ `λ₂(P)≤q`（`docs/C2R-13-NONSYNC-COUPLING.md` §2 定理 2.1）；最优 `q=λ₂`，故其「有效曲率」`=-log λ₂=m`。**⇒ 转移矩阵半群的曲率就是靶本身，不能作独立输入。`[T]`**

4. **β-标度判定（本轮主答）**：本模型落在 **Case I（`ρ=O(1)`）**，不落在 Case II（`ρ=O(a(β))`）。决定性事实：任一含 `q_P=-1` 的构型上 `κ(x)≤2-β`；故 `β>2` 时 `κ(x)<0<c\,a(β)` 对一切 `c>0`，逐点下界 `κ≥c\,a(β)` 为假。好集（无负 plaquette）上 `κ≥2`（纯规范处 `=2`），仍是 `O(1)`。**没有**由 `Hess V` 构造的曲率给出 `e^{-γ_*\beta}`。**`[T]`**（§3.3）。

5. **缺的那一条**：负模 = 负 plaquette 的 **3 维 holonomy 模**（`q_P=-1` 处规范约化后 Hess `=-\beta I₃`）；密度界 `μ(q_P<0)≤e^{-\beta}` 只是 **`[C]`**（精确单 plaquette 边缘给 `\sqrt{2\beta/\pi}\,e^{-\beta}`，比 `e^{-\beta}` 更大）；`H⁻` 的秩 `≤3|\mathcal D|`、范数 `β`，单个缺陷已使 `κ<0`。平均值不能代替逐点。缺的是缺陷条件化 LSI/胶合 `(GLUE)`；即使补上，胶合后的有效曲率是 `e^{-O(\beta)}`（E1 协议给 `e^{-40\beta}` 单因子 / `e^{-80\beta}` 平方），指数 `40`/`80` 都不是 `2.6917`，所以仍不是 `a(β)`。**`[U]`**（§4.4）。

---

## §1 设置与两个「有效曲率」

### 1.1 `[T]` 几何、测度、Dirichlet 型

- 配置空间 `\mathcal M=G^{E_4}`，`G=SU(2)\cong S^3`，取**乘积双不变度量**（每个 `S^3` 单位半径）。`\mathrm{Ric}(S^3)=2g`，乘积空间 `\mathrm{Ric}\succeq2g`，与 `|E_4|` 无关（`docs/CF415-BE-THEOREM.md` §2 步 1）。
- `V=\beta\sum_{P\in\mathcal P_4}(1-q_P)`，`q_P=\frac12\mathrm{Re\,tr}(U_{l_1}U_{l_2}U_{l_3}U_{l_4})`；`\mu\propto e^{-V}dU`；Dirichlet 型 `\mathcal E(f)=\int|\nabla f|^2d\mu`；Langevin 生成元 `L=\Delta-\nabla V\cdot\nabla`。
- `\Gamma_2(f)=|\mathrm{Hess}f|^2_{HS}+\langle(\mathrm{Ric}+\mathrm{Hess}V)\nabla f,\nabla f\rangle`（`docs/CF415-BE-THEOREM.md` §2 步 3）。

### 1.2 `[T]` Langevin / W₂ 的有效曲率

由 `docs/CF419-VACUUM-PSD.md` §3：
$$\rho(x)=\lambda_{\min}(\mathrm{Ric}+\mathrm{Hess}V)(x)=2-\beta\mu(x),\qquad \mu(x)=\sup_A\frac{\sum_P\frac{d^2}{dt^2}q_P}{|A|^2}.$$
`\mu(x)` 是局部量；`\mu=0` 在任一纯规范处（`docs/CF419` §2 的真空 PSD，核 = 规范方向），Gershgorin 给 `−24≤μ≤24`（`docs/CF419` §3 / `CF415` §2 步 2）。**注意对象不同：本节是 4D 全链 Gibbs 测度的 BE 曲率（`Ric=2` 在 4D 链空间上），§1.3 是 3D 时间片转移矩阵的 `W_2` 曲率；前者是 4D LSI 的输入，后者是 C-2 的靶，不能混写。**

沿 `W_2` 流看：对 `W_2` 测地线 `\gamma`，
$$\mathrm{cur}_{\rm eff}(\gamma)\ :=\ \frac{\int_0^1\langle(\mathrm{Ric}+\mathrm{Hess}V)\dot\gamma_s,\dot\gamma_s\rangle\,ds}{|\dot\gamma|^2}\ =\ 2-\beta\int_0^1\mu(\gamma_s)\,ds .$$
若 `\kappa_{\rm eff}:=\operatorname{ess\,inf}_x\kappa(x)>0`，则 `\Gamma_2\ge\kappa_{\rm eff}\Gamma`，由 Bakry–Émery 得 `\mathrm{LSI}(2/\kappa_{\rm eff})`，从而质量隙 `m\ge c\kappa_{\rm eff}`（`c>0` 绝对常数；`docs/CF415-BE-THEOREM.md` 步 4–5），且 Langevin 半群 `W_2` 收缩率 `\ge\kappa_{\rm eff}`（标准 BE⇒W₂ 结论，本文件标 **`[C]`**）。**注意：BE 只认 `\operatorname{ess\,inf}`（或逐点）曲率；沿典型测地线的平均 `2-\beta\mathbb E\mu` 不是 BE 曲率**——这正是 `docs/AUDIT-THREEFORM-r1.md` §14.2 已裁的「平均≠逐点」。

### 1.3 `[T]` `P=Ω^{-1}TΩ` 半群：曲率 = 靶

设 `P=\Omega^{-1}T\Omega` 是转移矩阵的 Perron–Frobenius 相似核，于 `L^2(\nu)`（`\nu=|\Omega|^2\mu_0`）。若一步 `W_2` 收缩 `W_2(Px,Py)\le q\,d_G(x,y)`，则由 `docs/C2R-13-NONSYNC-COUPLING.md` §2 定理 2.1，`\lambda_2(P)\le q`，于是 `m=-\log\lambda_2(P)\ge-\log q`。反过来 `q\ge\lambda_2(P)`（否则与 `\lambda_2` 的最大性矛盾）；故任何这样的 `q` 给出的界 `-\log q` 都 `\le m`，最优 `q=\lambda_2(P)` 时恰好 `=m`。**⇒ 转移矩阵半群的「有效曲率」`\kappa_P:=-\log\lambda_2(P)=m` 就是靶；它不是新输入。** 本文件**不**把 `W_2` 点态/a.e. 收缩当作输入（那是已排除类）；这里只用它来说明「`P` 半群的曲率 = 靶」这一对象事实。

---

## §2 精确分解给出的下界

### 2.1 `[T]` `H⁺/H⁻` 与负部支撑

由 `docs/CF421-EXACT-DECOMPOSITION.md` §1：
$$\frac{d^2}{dt^2}q_P=-q_P\sum_{l\in P}|A_l|^2+2\!\!\sum_{l<m\in P}\!\!B^{(P)}_{lm}(A_l,A_m),\qquad
\langle A,\mathrm{Hess}V\,A\rangle=\beta\sum_P\Big[q_P\sum_{l\in P}|A_l|^2-2\!\!\sum_{l<m}B^{(P)}_{lm}(A_l,A_m)\Big].$$
`q_P>0` 只给正贡献；`q_P<0` 是唯一的坏项。写 `\mathrm{Hess}V=H^++H^-`：`H^+\succeq0`（丢弃只会更好），`H^-` 只由 `\mathcal D:=\{P:q_P<0\}` 支撑，且
$$H^-\ \succeq\ -6\beta\,n(x)\,g,\qquad n(x)=\#\{P\ni x:q_P<0\}\le6\ \ (4D).$$
（`docs/CF421` §2 ②；`docs/C2R-R5-DGBE-SETUP.md` §1 的计数对账。）

### 2.2 `[T]` 逐点界（这是本轮全部标度信息的来源）

- **好集** `\mathcal D^c`（无负 plaquette）：`H^-=0`、`H^+\succeq0` ⇒ `\mu(x)\le0`、`\kappa(x)\ge2`（纯规范处 `\mu=0`、`\kappa=2`）。这是 `O(1)` 的**正**曲率，与 `a(\beta)` 无关。
- **缺陷点**：取 `q_P=-1` 的最坏构型。`q_P=\cos\theta` 在 `\theta=\pi` 处二阶展开给 `\mathrm{Hess}_\delta=-\beta`；规范约化后是 `3\times3` 的 `-\beta I_3`（9 个 Killing 方向为零），`c_{\rm def}=1`（`docs/AUDIT-THREEFORM-r1.md` §14.6(a)，左不变标架与测地二阶导两法互核）。故 `\mu(x)\ge1`、`\kappa(x)\le2-\beta`。对 `\beta>2` 这是**负**的。
- **Gershgorin 均匀界**：`\mathrm{Hess}V\succeq-24\beta g` ⇒ `\kappa(x)\ge2-24\beta`，只在 `\beta<1/12` 为正（`docs/CF415-BE-THEOREM.md` §2 步 2–3）。
- **全局下确界**：`\kappa_{\rm eff}=\operatorname{ess\,inf}\kappa\le2-\beta`（只要存在 `q_P=-1` 的构型，`\beta>2` 时即为负）。缺陷集在每个 `\beta>0` 上都是正测度（Gibbs 密度处处正），故 `\operatorname{ess\,inf}` 不是「好集上的 2」。

### 2.3 `[C]` 平均曲率：正但不是 BE 曲率

用 `E_\mu[n(x)]\le6\,\mu(q_P<0)`，若采用 `\mu(q_P<0)\le e^{-\beta}`（**`[C]`**，见 §4.2），则
$$\mathbb E_\mu[\kappa]\ \ge\ 2-6\beta\,\mathbb E_\mu[n]\ \ge\ 2-36\beta e^{-\beta}\ \xrightarrow[\beta\to\infty]{}\ 2 .$$
这是 `O(1)` 的**平均**正曲率；但 `\Gamma_2` 是逐点对象，平均正不蕴含逐点下界（`docs/AUDIT-THREEFORM-r1.md` §14.2 的裁定：缺陷可成簇，`\Gamma_{\rm loc}` 不能靠平均吸收）。⇒ 它不能直接喂 BE。

---

## §3 β-标度判定：两个情形分开

### 3.1 Case I：`ρ=O(1)`

**定义**：`\kappa_{\rm eff}(\beta)\ge c>0` 与 `\beta` 无关（或好集上 `\kappa\ge2`）。

**后果**：BE ⇒ `\mathrm{LSI}(2/c)` ⇒ 质量隙 `m\ge c'>0`，**在格点单位下是 `O(1)`**；`W_2` 收缩率 `O(1)`。

**本模型的事实**：好集上 `\kappa\ge2`，确实是 `O(1)`；但全局 `\kappa_{\rm eff}\le2-\beta<0`（`\beta>2`）。所以 Case I 只是**好集上的局部标度**，不是可用的全局下界。若强行把它当全局界，会得到 `m=O(1)`（格点单位），与弱耦合端标准渐近 `a(\beta)\to0` 的标度不相容；事实上缺陷点直接给出 `\kappa<0`。

**对 C-2 的意义**：C-2 只要求固定 `\beta`、`L`-一致的正隙，`\rho` 允许依赖 `\beta`。所以**若**能证全局 `\kappa_{\rm eff}(\beta)>0`（哪怕是 `O(1)`），C-2 就够了。问题不在标度，而在**缺陷点使全局下界为负**；补这个洞的就是 §4.4 的缺陷条件化估计。

### 3.2 Case II：`ρ=O(a(β))`

**定义**：`\kappa_{\rm eff}(\beta)\ge c\,a(\beta)`，`a(\beta)=\Lambda^{-1}e^{-\gamma_*\beta}\beta^{q}`（格点单位；`\Lambda^{-1}` 是 `O(1)` 的动力学长度因子，不影响指数判定）、`\gamma_*=3\pi^2/11=2.691710\ldots`、`q=51/121`。

**后果**：BE ⇒ `\mathrm{LSI}(2/(c a(\beta)))` ⇒ `m\ge c' a(\beta)`，正是 C-3b 的靶形（`m_L(\beta)\ge c\,a(\beta)` 的量词见 `docs/ASSEMBLY-SIX-RING.md` 的 C-3b 行；`docs/GAMMA-3-NT-A-PREREQUISITES.md` §1 有其窗口/次序口径）。

**为什么 `Hess V` 构造给不出它**：
- `\mathrm{Hess}V=\beta\,\mathrm{Hess}V_0` 对 `\beta` 是**线性多项式**；`\kappa=2-\beta\mu`、`\mu\in[-24,24]`，所以 `\kappa` 的绝对值是 `O(\beta)`，没有 `e^{-\gamma_*\beta}` 因子。
- 缺陷扇区能提供的指数只有：密度 `e^{-\beta}`（指数 1）、精确单 plaquette 边缘 `\sqrt{2\beta/\pi}e^{-\beta}`（指数 1 + 对数）、E1 的 HS 损失 `e^{-40\beta}`（单因子）/`e^{-80\beta}`（平方）（`docs/GAP-VAR-14-E1-EXPONENT-BOOKKEEPING.md` §2–§3）、场吸收参考的 `e^{-2\beta}`/`e^{-4\beta}`（但参考 LSI 是 `(MIX)` 未知）。这些指数是 `1,2,4,40,80`，**没有一个是 `\gamma_*=2.6917`**。
- `\gamma_*` 是 RG 流/维度嬗变的量（两圈 `\beta`-函数），不是局部 Hessian 的量。把 `\gamma_*` 写进曲率，等于把 C-3b 的输入预先塞进来。

### 3.3 `[T]` 锁定陈述（本轮主结果）

$$\boxed{\ \text{任一含 }q_P=-1\text{ 的构型上，}\ \kappa(x)\le2-\beta;\qquad \text{故 }\forall\beta>2,\ \forall c>0:\ \ \kappa(x)<0<c\,a(\beta).\ }$$
**⇒ 逐点下界 `\kappa(x)\ge c\,a(\beta)` 对一切 `\beta>2`、一切 `c>0` 为假。** 好集上 `\kappa\ge2=O(1)`，所以存在的正曲率只有 `O(1)` 一支，**不存在以 `O(a(\beta))` 为一致下界的正曲率**（`\kappa` 在好集上 `\ge2`，在缺陷上 `\le2-\beta`，中间值不是一致下界）。

**⇒ 对本轮问题的回答：`\rho` 的 β-标度是 Case I（`O(1)`），不是 Case II（`O(a(\beta))`）。** 量纲上，`Ric=2` 的 `O(1)` 是**格点单位下的 UV 曲率**（`\mathrm{Ric}=2/a_{\rm lat}^2`），`a(\beta)` 是**同一格点单位下的 IR 动力学质量**（指数小）；两者不是同一个对象——把 `\mathrm{Ric}=2` 当 `a(\beta)`，就是把 UV 截断当成 IR 质量。因此这条路（用 `Hess V` 的精确分解给曲率下界）**给不出 `a(\beta)` 型的量**；对 C-2，它的可用内容只能经过 §4.4 的缺陷胶合（得到 `e^{-O(\beta)}` 的正曲率，够 C-2 存在性、不够 C-3b 速率）。

### 3.4 `[C]` 两个「标准升级」也改不了标度

**(a) Hessian 度量 `g=\nabla^2V`。** `V=\beta V_0` ⇒ `g=\beta g_0`、`g_0=\nabla^2V_0`。常数倍尺度下 Levi-Civita 联络不变、`\mathrm{Ric}(g)=\mathrm{Ric}(g_0)=O(1)`；`\mathrm{Hess}_g V=\beta\,\mathrm{Hess}_{g_0}V_0=O(\beta)`（`\mathrm{Hess}_{g_0}V_0` 与 `\beta` 无关）；`\mathrm{Hess}_g\log\det g` 的 `\beta`-部分为零、`g_0`-部分给 `O(1/\beta)`。故
$$\kappa_g\ =\ \mathrm{Ric}_g-\mathrm{Hess}_gV-\tfrac12\mathrm{Hess}_g\log\det g\ =\ -O(\beta)+O(1)\qquad(\beta\to\infty),$$
是**负**的 `O(\beta)`，不是 `O(a(\beta))`。再者 `g=\nabla^2V` 在 `q_P<0` 处**不是正定度量**（`H^-\prec0`），Hessian 度量只在 `\mathrm{Hess}V\succ0` 的局部（真空附近）有定义；要全局化必须加凸化项，而凸化项会主导曲率、把它压回 `O(1)`。这正是 `arXiv:2512.03897`（负 Hessian 使 BE 型技术失效）的边界例在本模型中的对应（文献转述见 `docs/REFS-FOURINPUT.md` §1.4，正文未逐字核）。
**(b) 一步零程 RG 后 BE（`arXiv:1712.03676`）。** 一步 RG 把 `\beta` 变为 `\beta+O(1)`（beta 函数在格点单位是 `O(1)`），曲率仍是 `O(1)` 或 `-O(\beta)`；`e^{-\gamma_*\beta}` 需要**多步**流（`\beta\to\infty`）的累积，不是一步能产生的。故一步 RG 的「有效曲率」也不在 Case II。

**（文献层级：`docs/REFS-FOURINPUT.md` §1.4 只读到摘要、正文未逐字核；本文件的标度论证是自含的，文献只作方法对照，不作输入。）**

---

## §4 缺的那一条：负模、测度、秩

### 4.1 `[T]` 哪个模给出负曲率

`q_P<0` 的 plaquette 的 **3 维 holonomy（法向）模**。在 `q_P=-1` 处，取 `U_1=U_2=U_3=\mathbf1`、`U_4=-\mathbf1`，规范约化到 3 维 holonomy 后 `\mathrm{Hess}[\beta(1-q_P)]=-\beta I_3`；9 个 Killing（规范）方向为零。**每个负 plaquette 给 3 个负方向、每个方向 `-\beta`**；`H^-` 的秩 `\le3|\mathcal D|`、算子范数 `\beta`。**单个**缺陷就足以使 `\kappa\le2-\beta<0`（`\beta>2`），不需要缺陷成簇。

### 4.2 `[C]/[U]` 测度上界（这里有一处语料内不一致，必须按更正的用）

- `docs/C2R-R5-DGBE-SETUP.md` §1 把 `\mu(q_P<0)\le e^{-\beta}` 写成 `[T]`（引 `CF416`）。
- `docs/AUDIT-THREEFORM-r1.md` §14.6(c) 已更正：该式作为**单 plaquette 边缘分布命题不成立**；精确边缘密度 `\propto\sqrt{1-q^2}e^{\beta q}` 给 `\mu/e^{-\beta}\to\sqrt{2\beta/\pi}>1`（`\beta=2` 已 `1.13`、`\beta=5` 为 `1.85`）。要它成立必须靠全模型邻域抑制（FKG/单调耦合型，属禁区），该论证未写。**⇒ 按 `[C]` 用**，不是 `[T]`。
- 唯一可用的 `[T]` 密度是平凡的 `\mu(q_P<0)\le1/2`（按 `docs/AUDIT-THREEFORM-r1.md` §14.6(c) 的口径；单 plaquette 的 `\beta`-单调性，全模型版仍需论证），它给不出 `\beta`-一致的正性。
- 所以 §2.3 的平均曲率正性本身是 `[C]`（条件于密度界），不是 `[T]`。

### 4.3 `[T]` 为什么秩/大小不够

- `\mathrm{rank}\,H^-\le3|\mathcal D|`，但 `|\mathcal D|` 无界（平均 `\sim e^{-\beta}N_p`，按 §4.2 的 `[C]` 密度）；在 `\beta` 固定、`L\to\infty` 时 `N_p\sim L^4`，`|\mathcal D|` 可以任意大。
- 秩小**不**控制二次型：在 3 维负模上取 `\nabla f`，`\langle H^-\nabla f,\nabla f\rangle=-\beta\|\nabla f\|^2`，与秩无关。故「小秩」不能把负部吸收成 `o(\beta)`。
- 测度界控制的是**平均**，不是 `\operatorname{ess\,sup}`；缺陷集在每个 `\beta>0` 上正测度，故 `\operatorname{ess\,inf}\kappa\le2-\beta`。平均 `\mathbb E\kappa\to2`（§2.3）与逐点 `\kappa\le2-\beta` 可以同时成立——这正是 `\Gamma_2` 需要逐点、不能只用平均的原因。

### 4.4 `[U]` 缺的估计（逐字）

补洞的唯一已知形状是**缺陷条件化 LSI / 稀疏缺陷拼接**（`docs/C2R-R5-DGBE-SETUP.md` §3.2 的 `(GLUE)`）：
> **(GLUE)** `\exists\rho_1>0\ \exists C_1<\infty\ \exists z_0>0\ \forall\beta\ \forall` 有限缺陷集 `\mathcal C`：`\mu(\cdot\,|\,\mathcal D=\mathcal C)` 满足 `LSI(\rho_1)`，`\Gamma_{\rm loc}\le C_1\Gamma`，且缺陷簇聚合物气体在 `z_0` 处 KP-收敛。

若 `(GLUE)` 成立，则 `\mu` 满足 `LSI(\rho)`、`\rho=\rho(\rho_1,C_1,z_0)>0`，从而 C-2（`docs/C2R-R5` §3.1 的 `[C]` 命题）。但**即使补上**，经 E1 协议的唯一合法参考（自由块）与 HS 损失，`\rho\ge\rho_{\rm ref}e^{-40\beta}`（单因子）/`e^{-80\beta}`（平方）（`docs/GAP-VAR-14` §3），指数 `40`/`80` **不是** `\gamma_*=2.6917`。⇒ `(GLUE)` 给的是 `e^{-O(\beta)}` 的正曲率（够 C-2 存在性、窗口 `\beta\gtrsim2.46`），**不是** `a(\beta)`（不够 C-3b 速率）。

**⇒ 精确的缺失陈述：** 要得到 `\rho=O(a(\beta))`，还缺一条**把缺陷条件化后的曲率指数压到 `\gamma_*`** 的估计；这不是 `Hess V` 的局部代数能给的，需要多步 RG/维度嬗变（C-3b 的输入）或一条新的非微扰曲率估计。`docs/CF421` 的精确分解本身只到 `(GLUE)` 的入口，不到 `a(\beta)`。

---

## §5 四模型酸测（判据承 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2/§3.1；三态：判据失败 / N/A / 判据通过）

| 模型 | 曲率数据 | 机制的读数 | 期望 | 判定 |
|---|---|---|---|---|
| **无质量自由场**（`\mathbb R^N`） | `\mathrm{Ric}=0`、`V=0` | `\kappa=0`，BE 不给正隙 | 必须失败（不得给假隙） | **失败 ✓** |
| **M6**（谐振子 `\otimes` 自由模） | 自由因子 `\mathrm{Ric}=0`；`G''=2\omega>0` 但 `m=0` | `\kappa_{\rm eff}=0`（min 取自由方向），BE 不给隙 | 必须失败（防「`G''>0` 即隙」假阳性） | **失败 ✓** |
| **2D YM** | `\mathrm{Ric}=2`；每链 `\le2` 个 plaquette，缺陷更少 | 强耦合端 `\kappa>0`；弱耦合端靠缺陷胶合，窗口更宽 | 必须通过（2D YM 有精确隙 `m=3g^2/8`） | **通过 ✓**（但 `\mathrm{Ric}=2` 逐链、维数无关 ⇒ 不是 4D 专属机制；通过不构成 4D 证据） |
| **单 plaquette** | 4 链、1 plaquette；`\mathrm{Ric}=2`；`q_P=-1` 处仍有 `-\beta` 块 | 0 维，无 `L\to\infty`、无质量隙可保护 | 协议 `N/A`（不得记「过」） | **N/A ✓**（若按「不得误报」读，等同通过；但按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 的三态，记 N/A） |
| **正控：有质量自由场** | `\mathrm{Ric}=0`、`\mathrm{Hess}V=m^2>0` | `\kappa=m^2`，BE 给 `m` | 必须通过 | **通过 ✓** |

**方向/词序自查（`[T]`）**：本轮的主不等式是**曲率下界** `\kappa\ge\ldots`；经 BE 给的是**质量隙下界** `m\ge c\kappa`。方向没有写反。`\kappa=O(1)` 不是「太弱」，而是**太强**（会给 `m=O(1)`）；缺陷使它甚至不成立。

---

## §6 状态、依赖、登记

### 6.1 判级表

| 件 | 判 | 位置 |
|---|---|---|
| `\kappa=2-\beta\mu`、`\mu\in[-24,24]`、`\mathrm{Ric}=2` | **`[T]`** | §1.2（引 `CF419`/`CF415`） |
| `H^+/H^-`、`H^-` 只由 `q_P<0` 支撑、`H^-\succeq-6\beta n(x)g` | **`[T]`** | §2.1（引 `CF421`/`R5`） |
| 好集 `\kappa\ge2`；`q_P=-1` 处 `\kappa\le2-\beta`；`\kappa_{\rm eff}\le2-\beta` | **`[T]`** | §2.2 / §3.3 |
| `P` 半群的有效曲率 `=-log\lambda_2=m`（靶改写） | **`[T]`** | §1.3（引 `C2R-13` §2） |
| β-标度：Case I（`O(1)`），非 Case II（`O(a(\beta))`） | **`[T]`** | §3.3 |
| Hessian 度量 / 一步 RG 的标度论证 | **`[C]`** | §3.4（正文未逐字核外部定理） |
| 密度界 `\mu(q_P<0)\le e^{-\beta}` | **`[C]`**（`R5` 写 `[T]`，按 `AUDIT` §14.6(c) 更正） | §4.2 |
| `(GLUE)` 缺陷条件化 LSI | **`[U]`** | §4.4（引 `R5` §3.2） |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

### 6.2 依赖声明

- 本文件**不**证明 C-2；它只回答「`Hess V` 精确分解给的有效曲率能否给 `a(\beta)` 型下界」。答案：**不能**（Case I）。
- 对 C-2：本路线的可用内容 = `(GLUE)` + 缺陷胶合，得到 `e^{-O(\beta)}` 的正曲率；这**够**大 `\beta` 窗内固定 `\beta`、`L`-一致的正隙（存在性；窗口 `\beta\gtrsim2.46` 见 `docs/C2R-R5-DGBE-SETUP.md` §3.3），**不够** C-3b 速率。`(GLUE)` 与 `DG-BE` 的缺口是**同一条**，不是新输入。
- 对 C-3b：`\rho=O(1)`（好集）或 `-O(\beta)`（缺陷）或 `e^{-40\beta}`（胶合后），指数都不是 `\gamma_*=2.6917`。⇒ 这条路**不提供** C-3b 的 `a(\beta)` 标度。

### 6.3 检索执行核验（`AGENTS.md` §1）与撤回台账

| 项 | 工具 | 检索式 | 状态 | 命中 |
|---|---|---|---|---|
| 撤回台账 | `grep` | `CF415`、`CF419`、`CF421`、`Ric=`、`真空 PSD`、`Hessian` @ `docs/INDEX-CANONICAL.md` | OK | **0**（无撤回条目；`§13 #7` 撤的是 `(H-Hess)` 命题，不是 `Hess V` 的精确分解） |
| 精确分解 | `read` | `docs/CF421-EXACT-DECOMPOSITION.md` 全 92 行 | OK | 逐字核 §1–§2 |
| 真空 PSD | `read` | `docs/CF419-VACUUM-PSD.md` 全 91 行 | OK | 逐字核 §2–§3 |
| BE 输入 | `read` | `docs/CF415-BE-THEOREM.md` 全 132 行 | OK | 逐字核 §2 步 1–3 |
| 密度更正 | `read` | `docs/AUDIT-THREEFORM-r1.md` §14.6(c) | OK | 逐字核；`R5` 的 `[T]` 标注与它冲突，本文件按 `[C]` 用 |

**本轮无数值作业**（按 `AGENTS.md` §7/§7.5/§7.7，未调用 `辅助证明bot1`）；**未改他人文件**；`TOOL-FAIL` 0。C-2 仍 `[U]`；六环/position 未动（等级与靶均未变，`AGENTS.md` §6 未触发）。
