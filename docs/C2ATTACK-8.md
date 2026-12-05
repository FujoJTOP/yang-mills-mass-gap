# C2ATTACK-8 · 常数模（toron）扇区：字符展开/正性判定 + 「全谱隙恰 0」逐字核对

> goal `goal-77d839a8`（C 链 · C-2 · 无条件形）· 第 3 轮 · 2026-11-30
> 状态: **`[T]`**（§1 的精确核与字符展开恒等式；§2.1 `T_0` 的有限 `(L,\beta)` 正下界；§4.2 全 `T` 的核对与更正）· **`[C]`**（§2.2 的 minisuperspace 量、§3.3 的相互作用读法、§3.6 的不能性判定）· **`[U]`**（C-2 本体）
> 前置: `docs/C2ATTACK-6-THREE-BLOCKS.md` §A/§B/§D、`docs/C2ATTACK-3.md` §1/§2/§3、`docs/C2ATTACK-9.md` §3、`docs/CF12-TORON-GAPLESS-DIRECTION.md`、`docs/CF44-SPECTRAL-GAP-IS-TORON.md`、`docs/CF74-CKSQ-MUST-BE-EXPONENTIALLY-SMALL.md`、`docs/CF113-VAR-IDENTITY-AND-SU2-CONTINUOUS-TORONS.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`
> 若本文件更正某结论：**登记（不改他文）** `CF113` §4 的「`SU(2)` 的**有限体积全谱隙恰为 0**」应读作「`\beta\to\infty`（固定 `L`）与 `L\to\infty`（固定 `\beta`）的**极限**为 0；每个有限 `(L,\beta)` 的隙严格为正」。不改变 `CF12`/`CF44`/`CF74` 的「全谱 $\ne$ 物理质量」结论；C-2 仍 `[U]`。
> 数值: `research/c2attack/c2attack8_char.py`（`EST PEAK < 0.05 GB`、`MEM-GUARD peak=58MB / limit=512MB / verdict=OK`、elapsed 0.1 s）
> **不宣称**：本文件不交 `C-2 = [T]`；不撤任何既有判级；§3 是**否定判定**（字符展开/正性不能给抬升），不是 C-2 的否证。

---

## §0 三句

1. **常数模扇区的 `T` 有精确核**（§1.2），其字符展开系数全正；但常数模上的有效耦合是 `\beta L^3`（空间 plaquette 在常数模上给 `\beta L^3\sum s`），**`L^3` 积在指数上**。一次-plaquette 的 `c_\rho(\beta)=I_{2j+1}(\beta)/I_1(\beta)` 在常数模上变成 $c_\rho(\beta L^3)$（或等价地带 `L^3` 重数）。
2. **关键判定（第 3 条）：不能。** 全正系数**不能**给出 `L`-一致隙下界，也**不能**给出 `e^{2\gamma_*\beta}` 抬升。字符展开在常数模上给出的自然标度是
   $$\boxed{\ 1-c_{1/2}(\beta L^3)\ \simeq\ \frac{3}{2\beta L^3}\ =\ \frac{3}{8}\,\omega_{\rm toron}\ }$$
   （`\omega_{\rm toron}=4/(\beta L^3)`），在 `L_0(\beta)` 处 $=a(\beta)\cdot O(e^{-2\gamma_*\beta})$——**恰是靶的反面**。失效是 **`L^3` 累积**，不是求和发散（`\sum_{n\ge1}n^2I_n(x)=xe^x/2` 收敛；见 §3.3）。
3. **零模核对（第 4 条）：** `CF12`/`CF44`/`CF113` 的「`SU(2)` 连续 toron $\Rightarrow$ 全谱隙恰 0」在**有限 `L`、有限 `\beta`** 上**逐字不成立**：`T` 的核严格正 $\Rightarrow$ 正性改进 $\Rightarrow$ Krein–Rutman 给顶本征值单重 $\Rightarrow$ 隙 $>0$（`C2ATTACK-3` §1.3 已 `[T]`）。正确陈述是**极限为 0**（`\beta\to\infty` 固定 `L` 时率 `\asymp 4/(\beta L^3)`；`L\to\infty` 固定 `\beta` 时 $\to0$，下确界 0）。常模扇区藏的是**准零模**、不是精确零模。**「C-2 必须绕开全谱」的结论不变**：`-\ln(\lambda_1/\lambda_0)` 是 toron 主导、不是物理质量；C-2 只能取通道形（§4.4）。

---

## §1 常数模扇区的精确定义与转移矩阵（第 1 条）

### 1.1 Hilbert 空间与「有限维但 `L`-依赖」的逐字核

- 空间切片 `\Lambda=(\mathbb Z/L)^3`，空间链 `N_s=3L^3`；链变量 $U_i(x)\in G=SU(2)$，$i=1,2,3$。
- 物理 Hilbert 空间 $\mathcal H=L^2(G^{N_s})^G$，Gauss 律
  $$\Psi(\Omega(x)U_i(x)\Omega(x+\hat i)^\dagger)=\Psi(\{U\}),\qquad \Omega(x)\in G .$$
- **常数模扇区**：$\mathcal H_0=L^2(G^3)^G$，三个常数链 $U_1,U_2,U_3$，Gauss 律为**同时共轭**
  $$(U_1,U_2,U_3)\mapsto(\Omega U_1\Omega^\dagger,\Omega U_2\Omega^\dagger,\Omega U_3\Omega^\dagger).$$
  这是 C-2 空间切片上「零动量」子空间的模型（`C2ATTACK-6` §A.4、§B.3 的 9 维常数链 $\to$ 6 维物理商）。
- **逐字核（任务书措辞）**：$\mathcal H_0$ 是**无限维**的（Peter–Weyl：每个 $j\in\frac12\mathbb Z_{\ge0}$ 给有限维，$j$ 跑无穷）。任何 Peter–Weyl 截断 $\oplus_{j\le J}$ 是有限维的，但**维数与 `L` 无关**；`L` 只经有效耦合 `\beta L^3` 进入（§1.4）。所以「有限维（但 `L`-依赖）」若指截断，**维数不随 `L` 变**；若指全 $\mathcal H_0$，它是无限维。下文对全 $\mathcal H_0$ 与任意截断同时陈述，结论相同。

### 1.2 全转移矩阵与常数模精确核

Wilson 作用量 $S=\beta\sum_p(1-\frac12\mathrm{tr}U_p)$，转移矩阵（`C2ATTACK-3` §1.1 `[T]`）
$$T=M_f\,\mathcal K\,M_f,\qquad M_f(U)=e^{-\frac{\beta}{2}S_{\rm sp}(U)},\qquad \mathcal K(U,V)=\int\prod_x dW(x)\,e^{-\beta S_{\rm tp}(U,V,W)},$$
$$S_{\rm sp}(U)=\sum_{p\text{ 空间}}\Big(1-\frac12\mathrm{tr}U_p\Big),\qquad S_{\rm tp}=\sum_{x,i}\Big(1-\frac12\mathrm{tr}\big(U_i(x)W(x+\hat i)V_i(x)^\dagger W(x)^\dagger\big)\Big).$$
在常数构型 $U_i(x)\equiv U_i$、$V_i(x)\equiv V_i$ 上，核为
$$\boxed{\ T_0(V,U)=e^{-\frac{\beta}{2}L^3\sum_{i<j}s(V_i,V_j)}\;K_0(V,U)\;e^{-\frac{\beta}{2}L^3\sum_{i<j}s(U_i,U_j)}\ }$$
$$\boxed{\ K_0(V,U)=\int\prod_x dW(x)\,\exp\Big[-\beta\sum_{x,i}\Big(1-\frac12\mathrm{tr}\big(U_iW(x+\hat i)V_i^\dagger W(x)^\dagger\big)\Big)\Big]\ }$$
其中单 plaquette 精确势（`C2ATTACK-6` §B.1 `[T]`；2000 随机对复核，最大偏差 $8.9\times10^{-16}$）
$$s(A,B)=1-\frac12\mathrm{tr}(ABA^\dagger B^\dagger)=2\sin^2\frac{\alpha}{2}\sin^2\frac{\gamma}{2}\sin^2\varphi,\qquad A=e^{i\frac{\alpha}{2}n\cdot\sigma},\ B=e^{i\frac{\gamma}{2}m\cdot\sigma},\ \cos\varphi=n\cdot m .$$
$T_0$ 是 $\mathcal H_0$ 上的积分算子：核连续、有界、**严格正**（$M_f>0$、被积函数 $>0$）。**口径说明**：严格地说，`T_0` 是把全核限制到常数构型得到的算子；它与 minisuperspace `e^{-H_0}`（§1.3）的差别是 `O(1)` 归一与高阶横向项，不改变 §3 的 `L^3` 标度。任务书要的「`T|_{\rm 常模}` 矩阵元」就是 `T_0(V,U)`。

### 1.3 minisuperspace 有效 Hamiltonian 与自由 toron 基准

常数模截断下的 Hamiltonian（`C2ATTACK-6` §A.4、§B；`S^{(2)}=\frac1{2g^2}\sum(F^a)^2$、`g^2=4/\beta`）
$$\boxed{\ H_0=-\frac{g^2}{2L^3}\Delta_{\mathcal H_0}+\beta L^3V(U),\qquad V(U)=\sum_{i<j}s(U_i,U_j)\ }$$
（$\Delta$ 为 $G^3$ 上 `|A|^2`-度规的 Laplace–Beltrami 算子、限制到 $G$-不变函数；`T_0\approx e^{-H_0}`，常数模截断的 `O(1)` 归一不影响标度）。精确事实（`C2ATTACK-6` §B `[T]`）：

| 件 | 内容 |
|---|---|
| $V\ge0$；$V=0$ | $\iff$ 三个 $U_i$ 落在**同一极大环面**内（平坦集，5 维；模空间 $\mathrm{Hom}(\mathbb Z^3,SU(2))/\mathrm{conj}\cong T^3/W$，3 维） |
| 二阶 | 在 $\theta=0$ 处 $\mathrm{Hess}=0$；首项四阶 $=\frac{\beta L^3}{8}\sum_{i<j}\sum_a([A_i,A_j]^a)^2t^4$ |
| 自由理论 | $V\equiv0$，物理常数模空间 $SU(2)^3/\mathrm{conj}$ 上 $-\Delta$ 最低非零本征值 $\lambda_1=2$ $\Rightarrow$ $\omega_{\rm toron}=g^2\lambda_1/(2L^3)=4/(\beta L^3)$ |

### 1.4 字符展开

单 plaquette（`[T]`，数值复核；`n=2j+1`、$j\in\frac12\mathbb Z_{\ge0}$）
$$\boxed{\ e^{x\,\frac12\mathrm{tr}A}=\sum_{j\in\frac12\mathbb Z_{\ge0}}(2j+1)\frac{2I_{2j+1}(x)}{x}\,\chi_j(A) =\sum_{n\ge1} n\,\frac{2I_n(x)}{x}\,\chi_{(n-1)/2}(A)\ }$$
所有系数 $>0$；在 $A=1$ 处化为恒等式（脚本：$x=0.5,1,2.3,10$ 的相对误差 $\le3.3\times10^{-16}$）
$$\boxed{\ \frac{2}{x}\sum_{n\ge1}n^2I_n(x)=e^x\ }$$
归一系数（任务书给定形）$c_\rho(x)=I_{2j+1}(x)/I_1(x)>0$。

**常数模上的有效耦合。** 空间 plaquette 在常数模上的作用量是 `\beta L^3\sum_{i<j}s`；时间 plaquette（minisuperspace 取 $W(x)\equiv W$）是 `\beta L^3\sum_i(1-\frac12\mathrm{tr})`。所以展开参数是
$$\boxed{\ x_{\rm eff}=\Theta(\beta L^3)\ }$$
（空间侧给 $\beta L^3/2$、时间侧给 $\beta L^3$；精确 `O(1)` 因子依赖归一，标度固定）。**这就是本轮的关键结构：`L^3` 进入指数。**

> **逐字边界。** 任务书给的 `c_\rho(\beta)=I_{2j+1}(\beta)/I_1(\beta)` 是**一次-plaquette**（或一般构型、$L^3$ 个独立 plaquette）的系数；它**不是**常数模扇区上 $T_0$ 的谱系数。把 $c_\rho(\beta)$ 直接当成 $T_0$ 的系数，等于漏掉 §1.2 核里的 `L^3` 重数与 `W`-积分的 Gauss 约束。

---

## §2 `1-T_0` 有没有下界（第 2 条）

### 2.1 抽象层面：每个有限 `(L,\beta)` 有正下界（`[T]`）

$T_0$ 是紧空间 $G^3/G$ 上核连续、**严格正**的积分算子：Hilbert–Schmidt（$\Rightarrow$ 紧）、正性改进。已知 $T_0\succeq0$、$T_0\Omega=\Omega$、$\|T_0\|=1$（`C2ATTACK-3` §1.1 对全 `T` 的 `[T]`；常数模压缩保持）。Krein–Rutman（或 Perron–Frobenius）给顶本征值单重、本征向量 $\Omega>0$，故
$$\boxed{\ 1-T_0\ \succeq\ \varepsilon(L,\beta)\,P_{\Omega^\perp},\qquad \varepsilon(L,\beta)>0\quad\text{每个有限 }(L,\beta)\ }$$
（$P_{\Omega^\perp}=1-|\Omega\rangle\langle\Omega|$）。**这是抽象正下界**；它的**大小**才是 C-2 的问题。

**关于截断（任务书的「有限维」读法）.** 对任何 Peter–Weyl 截断 $\mathcal H_0^{(J)}=\oplus_{j\le J}$（维数与 `L` 无关，§1.1），压缩 $P_JT_0P_J$ 仍是正算子；其隙在 §2.2 的自由基准与 §2.3 的标度之间。关键是：**任何截断都保持 `V` 在平坦集上恒 0**（§1.3），故平坦方向的 `L^3` 标度在每一阶截断里都不变。⇒ 截断不改变 §3.6 的判定。

### 2.2 定量：自由 toron 基准 `4/(\beta L^3)`（`[T]` 自由 / `[C]` 相互作用）

自由理论（$V\equiv0$）的常数模谱精确：
$$H_0^{\rm free}=-\frac{g^2}{2L^3}\Delta,\qquad \lambda_1=2\ \Longrightarrow\ \omega_{\rm toron}=\frac{g^2}{2L^3}\lambda_1=\frac{4}{\beta L^3}\qquad(\text{`[T]`，对自由理论}).$$
相互作用把 $V\ge0$ 加上去；`V` 在平坦模空间上**恒为 0**，故 at leading order 模方向的谱仍是 `(g^2/2L^3)\times`（模空间 Laplacian），横向方向被四阶/二阶势抬起（`C2ATTACK-6` §B.2）。**本文件只用到自由基准 `4/(\beta L^3)` 作为「字符展开必须匹配的标度」；相互作用是否把常数模隙抬到自由基准之上（例如横向行列式的零点能），不在本文件的判定范围内（`[C]/[U]`，见 §3.4）。**

### 2.3 数值（现行 `(E2)` 端点 `\beta^{(K)}=6.391\times10^{-9}`，`C2ATTACK-9` §3）

| `\beta` | `L_0` | `\omega_{\rm toron}` | `a(\beta)` | `\omega/a` | `1-c_{1/2}(\beta L_0^3)` | `(1-c)/a` |
|---|---|---|---|---|---|---|
| 2.3 | `4.883018e2` | `1.493713e-8` | `2.909213e-3` | `5.134424e-6` | `5.601424e-9` | `1.925409e-6` |
| 3.0 | `3.213548e3` | `4.017764e-11` | `4.944426e-4` | `8.125844e-8` | `1.506661e-11` | `3.047192e-8` |
| 5.0 | `6.998011e5` | `2.334351e-18` | `2.815999e-6` | `8.289600e-13` | `8.753815e-19` | `3.108600e-13` |
| 10.0 | `4.897216e11` | `3.405746e-36` | `5.389374e-12` | `6.319371e-25` | `1.277155e-36` | `2.369764e-25` |

自检：`(1-c)/\omega = 0.375 = 3/8` 全程（`1-c\simeq3/(2x)`、`\omega=4/x`）；`\ln(\omega/a)\approx-2\gamma_*\beta+O(\ln\beta)`。所需抬升 `a/\omega`：`1.95\times10^5`（`\beta=2.3`）、`1.58\times10^{24}`（`\beta=10`）（与 `C2ATTACK-9` §3 一致）。

$\Rightarrow$ **`1-T_0` 有下界，但其自然标度是 `1/(\beta L^3)`，不是 `a(\beta)`；在 `L=L_0` 处小 `e^{-2\gamma_*\beta}` 量级。**

---

## §3 关键判定：全正字符系数不能给 `L`-一致下界，也不能给抬升（第 3 条）

### 3.1 正性给的是哪个方向

字符展开把 $T_0$ 写成**正项之和**：
$$T_0=\sum_{\rho}w_\rho\,\mathcal O_\rho,\qquad w_\rho\ge0 .$$
正性给出的是 $T_0\succeq$（某些正项），即 $T_0$ 的**下界**。而 `1-T_0\succeq\varepsilon` 要的是 $T_0$ 在 $\Omega^\perp$ 上的**上界** $T_0\preceq(1-\varepsilon)$。**方向相反**：全正系数对「上界」没有信息。这与 `C2ATTACK-3` §2.1 的循环性一致：若想把 $\sum_{\rho\ne0}T_\rho=T-T_{\rm triv}$ 压到 $1-ca$，写出来逐字就是 C-2 本身（这里 $T_{\rm triv}$ 是平凡表示的项，不是 §1.2 的常数模核 $T_0$）。

**一个常见的错误分解**（必须写死）：不能把字符展开当成谱分解
$$T_0\ \ne\ \sum_\rho c_\rho(\beta L^3)\,P_\rho\qquad(P_\rho\ \text{不是投影，}\ \textstyle\sum P_\rho\ne1).$$
若把它当成谱分解，会得到「间隙 $\ge1-c_{1/2}(\beta L^3)\simeq3/(2\beta L^3)$」——**这个数在自由理论上就与精确值 `4/(\beta L^3)` 同阶（比值 3/8），不是抬升**；若用一次-plaquette 的 `1-c_{1/2}(\beta)\simeq3/(2\beta)`，则比自由精确值 `4/(\beta L^3)` **大** $L^3$ 倍，是**假下界**。假的那一步正是「把字符展开当谱分解」。

### 3.2 失效在 `L^3` 累积（主因）

常数模上 $V$ 的作用量是 `\beta L^3 V`，故字符展开参数是 `x_{\rm eff}=\Theta(\beta L^3)`（§1.4）。于是**唯一能从系数读出的标度**是
$$1-c_{1/2}(x_{\rm eff})\ \simeq\ \frac{3}{2x_{\rm eff}}\ =\ O\!\Big(\frac{1}{\beta L^3}\Big).$$
它与自由 `\omega_{\rm toron}=4/(\beta L^3)` 同阶（`3/8`）；在 `L_0` 处 `=a\cdot O(e^{-2\gamma_*\beta})`（§2.3 表）。**没有任何正系数组合能把 `x_{\rm eff}` 从 `\beta L^3` 变成 `\beta L^2` 或 `\beta L`**——那正是抬升 `e^{2\gamma_*\beta}` 所需的量级改变。

### 3.3 不是求和发散（次因，须分清）

字符展开本身**收敛**：`I_n(x)` 对固定 `x` 在 `n` 上阶乘衰减，`\sum_{n\ge1}n^2I_n(x)=xe^x/2<\infty$（§1.4 数值到 $10^{-16}$）。所以「Boltzmann 权重的字符展开发散」是**假的**。

真正会发散的只有**完备性/预解式**层面的形式求和：
$$\sum_{j}(2j+1)\chi_j(U)\chi_j(V)^*=\delta(U-V)$$
逐点不收敛（$\delta$ 是分布）。若有人试图用「$\sum_\rho\mathcal O_\rho=1$」把 `1-T_0` 写成正项分解，就会撞上这个发散。**但这是症状，不是主因**：即使把这个和正则化，得到的标度仍是 §3.2 的 `1/(\beta L^3)`。$\Rightarrow$ 任务书的二分：**是 `L^3` 累积**（主因）；「求和的发散」只出现在完备性操作，不是 Boltzmann 展开。

### 3.4 若坚持要 `L`-一致（或抬升），需要什么

需要一个**不经过常数模字符展开**的输入，且其 `L`-标度必须是 `L^2`（或非微扰的 `e^{2\gamma_*\beta}`）而不是 `L^3`。库内没有这样的输入（`C2ATTACK-3` §3 的型差：正性/PF/Krein 类给多项式，靶要指数；`C2ATTACK-6` §D.2：只用「横向 Gaussian + 常数模紧性/有效势」最多给 `a(2\beta)`）。本文件**不**排除相互作用把常数模隙抬到自由基准之上（例如横向行列式的零点能），但那属于另一条线（`C2ATTACK-6` 的模空间/有效势；`[C]/[U]`），**不是**字符展开/正性；而且若真抬到 `\gtrsim ca`，它也不是由 `c_\rho` 的正性给出的。

### 3.5 四模型试金石（被测对象 = §3.1–§3.3 的「字符展开不能给上界/抬升」判定）

| 模型 | 精确事实 | 本判定读数 | 判 |
|---|---|---|---|
| 无质量自由场 | `V\equiv0`，常数模隙 `4/(\beta L^3)` | 字符展开给同一标度 `3/(2\beta L^3)`，**不产生抬升** | **符合** ✓（不误报隙） |
| M6（谐振子 $\otimes$ 自由模） | `G''=2\omega>0` 而 `m=0` | 判定只读 `V=0` 的平坦方向与 `\beta L^3` 参数，不读 `G''` | **符合** ✓（不误报） |
| 2D YM | 真实隙 `m=3g^2/8=O(1/\beta)`；常数模 `T^2` 自由标度 `O(1/(\beta L^2))` | 字符展开在常数模上给 `1/(\beta L^2)`，**看不到** `O(1/\beta)` 的真实隙 | **N/A**（不冒充正控；只说明字符展开在 2D 也看不到真隙） |
| 单 plaquette | 无 `L`、无模空间 | 不适用 | **N/A** |

### 3.6 判定（第 3 条，一句话）

> **不能。** 全正字符系数在常数模扇区给出的是 $T_0$ 的**下界**，而隙要**上界**（§3.1）；唯一能从系数读出的标度被 `L^3` 累积钉在 `1/(\beta L^3)`（§3.2），在 `L_0` 处 `=a\cdot O(e^{-2\gamma_*\beta})`，**恰是靶的反面**。失效是 **`L^3` 累积**，不是求和发散（§3.3）。常数：`3/(2\beta L^3)`（由 `1-c_{1/2}` 读出）；`\beta`-阶：`\beta^{-1}L^{-3}`，**不是** `e^{-c\beta}` 形、更不是 `e^{+\gamma_*\beta}` 形。

---

## §4 零模核对（第 4 条）

### 4.1 逐字引文

- `CF12` §2：`[T]`「指数损失 `\Delta=\beta\cdot O(\theta^2)` 可任意小 $\Rightarrow$ `\lambda_2/\lambda_1\to1`；有限 `L` 上有无能隙方向」；§4：「toron 是有限体积伪影；`L\to\infty` 时被压制；C-2 必须在 `L\to\infty` 之后取」。
- `CF44` §3：`[T]`「`\beta\to\infty` 时 `\lambda_1\to\lambda_0`（8 重简并，差 `O(1/8)` 的 `1/\beta` 修正）$\Rightarrow$ `-\ln(\lambda_1/\lambda_0)` 是 **toron 分裂**，不是质量」。
- `CF113` §4：`[T]`「`\dim\mathrm{Hom}(\mathbb Z^3,SU(2))=3`（连续）$\Rightarrow$ `SU(2)` 的 toron 模是连续的；`\lambda_0` 有无穷多个简并本征向量」；「`SU(2)` 的**有限体积全谱隙恰为 `0`**」。

### 4.2 逐字核对：有限 `(L,\beta)` 上「恰为 0」是**假的**

**命题（`[T]`）.** 对每个**有限** `L`、**有限** `\beta`，$T$ 的全谱隙 `1-\lambda_1>0`（$\lambda_1$ 为第二特征值，按重数计）。

**证明.** `\mathcal K` 的核严格正（Haar 积分 + Wilson 权重在全构型空间 $>0$；`C2ATTACK-3` §1.3 已用此条），`M_f>0$，故 $T=M_f\mathcal K M_f$ 的核严格正；$T$ 是紧空间上连续核的积分算子（Hilbert–Schmidt $\Rightarrow$ 紧）、正性改进。$T\succeq0$、$T\Omega=\Omega$、$\|T\|=1$。Krein–Rutman（或有限图上的 Perron–Frobenius）$\Rightarrow$ 顶本征值单重且本征向量 $\Omega>0$。于是 $T|_{\Omega^\perp}$ 的谱半径 $<1$，即 `1-\lambda_1>0`。$\blacksquare$

**推论.** 「连续 toron $\Rightarrow$ 恰 0」在有限 `(L,\beta)` 上**不成立**。连续平坦模空间不产生精确简并；它产生的是**一族准零模**，其分裂（gap）在 `\beta\to\infty` 时趋于 0。`CF113` §4 的「无穷多个简并本征向量」只在**极限** `\beta=\infty`（磁作用量权重退化为平坦集上的投影）成立；那是极限算子的性质，不是有限 `\beta` 的 $T$ 的性质。

> **备注（不动他文）.** `CF107`/`CF112` 在 `Z_2` 上测到的 `\lambda_1=\lambda_0` 精确简并是 `Z_2` 的**模型特例**，本条**只判 `SU(2)`**、不引用也不外推 `Z_2` 的读数。`SU(2)` 的核严格正，PF/Krein–Rutman 不允许多重顶本征值。

### 4.3 正确陈述（把「恰 0」换成什么）

$$\boxed{\ \text{有限 }(L,\beta):\quad 1-\lambda_1>0;\qquad
\lim_{\beta\to\infty}\big(1-\lambda_1\big)=0\ \text{（固定 }L\text{，自由率 }\simeq4/(\beta L^3)\big);\qquad
\lim_{L\to\infty}\big(1-\lambda_1\big)=0\ \text{（固定 }\beta\text{，全谱）};\qquad \inf_{L,\beta}(1-\lambda_1)=0.\ }$$
即：**「下确界为 0 / 极限为 0」真，「每个有限 `(L,\beta)` 恰为 0」假**（自由理论的两个极限为 `[T]`；相互作用同一标度的陈述为 `[C]`）。这也是 `CF12` §4 自己写的「`L\to\infty` 之后取」的精确读法；`CF44` §3 的「`\beta\to\infty` 时 `\lambda_1\to\lambda_0`」本来就是极限陈述；只有 `CF113` §4 的「有限体积…恰为 0」需要收紧为上式。

### 4.4 对 C-2 靶的后果（必须写死）

1. **常模扇区藏的是准零模，不是精确零模。** 其自由标度 `4/(\beta L^3)` 在 `L_0(\beta)` 处比 `a(\beta)` 小 `e^{2\gamma_*\beta}` 量级（§2.3）。所以 `-\ln(\lambda_1/\lambda_0)`（全谱隙）**不是** C-2 的 `m_L`：它在 `\beta` 大时被 toron 压到零，是有限体积伪影（`CF12` §3、`CF44` §3 的 `[T]` 结论不变）。
2. **C-2 只能取通道形**：`m_L:=\inf\operatorname{supp}\nu_L`，`\nu_L` 是零动量 plaquette 算符 `q_P` 在真空上的谱测度（`C2ATTACK-1` §1 的 `m_L=\inf\operatorname{supp}\nu_L`；`CF430` §4 定理 4.1 的等价形）。`q_P` 在平坦连接上恒为 1（`CF74` §1、`CF44` §3），故 toron **不进** `\nu_L`；把全谱隙当 `m_L` 是**对象错配**（`C2ATTACK-6` §C.2 的 `[T]` 纪律）。
3. **任何未来把「全谱隙 `\ge ca`」当 C-2 输入的路线，按本条直接拒绝**（不是因为它未被证，而是因为它不是靶）。C-2 的合法对象只有 `\nu_L([0,m])=0` / `K_Q`（`C2ATTACK-1` §1、`CF13`）。**这一条写死。**

### 4.5 更正登记（不改他文）

| 文件 | 原文 | 应读作 | 影响 |
|---|---|---|---|
| `CF113` §4 | 「`SU(2)` 的**有限体积全谱隙恰为 `0`**」；「`\lambda_0` 有无穷多个简并本征向量」 | 「有限 `(L,\beta)` 隙 $>0$；`\beta\to\infty` / `L\to\infty` 极限为 0；`\inf=0`；无穷简并只在 `\beta=\infty` 极限」 | **无下游影响**：`CF74` §1 只用「`q_P` 在平坦连接上恒 1」；`CF44` §3 本来就是 `\beta\to\infty` 陈述；`CF12` §4 本来就要求 `L\to\infty`。C-2 等级不变。 |

---

## §5 与其它线的关系（各一句）

- **`C2ATTACK-3` §2.1**：字符展开正项分解的循环性——本文件 §3.1 给出同一结论的常数模版本，并补上 `L^3` 累积的定量（§3.2）。
- **`C2ATTACK-6` §D.1/§D.2**：自由 toron `4/(\beta L^3)` 与「只用 Gaussian + 常数模紧性最多 `a(2\beta)`」——本文件 §3 说明字符展开/正性也在这条上限之内，不能突破 `e^{2\gamma_*\beta}`。
- **`C2ATTACK-9` §3**：窗口自由度不能消掉 `e^{2\gamma_*\beta}`（天花板 `2.45\times`）；本文件 §2.3 的数值用其现行端点，结论一致。
- **`C2ATTACK-6.md` §4.4**：`\lambda_M`（toron 质量）仍 `[U]`；本文件不提供它（字符展开/正性不能），但把「全谱隙不是靶」写死。
- **`C2ATTACK-1` §1**：`\nu([0,m])\le m` 与「零 vs 连续小权重」——与本文件不冲突；本文件不改变 C-2 的剩余内容。

---

## §6 判级表

| 件 | 判 | 位置 |
|---|---|---|
| 常数模精确核 `T_0(V,U)=M_fK_0M_f`；`s(A,B)=2\sin^2\frac\alpha2\sin^2\frac\gamma2\sin^2\varphi` | **`[T]`** | §1.2 |
| `\mathcal H_0=L^2(SU(2)^3)^G` 无限维；Peter–Weyl 截断维数与 `L` 无关；`L` 只进 `\beta L^3` | **`[T]`** | §1.1 |
| 字符展开恒等式 `\frac2x\sum n^2I_n(x)=e^x`；系数全正 | **`[T]`**（数值 $10^{-16}$） | §1.4 |
| 常数模有效参数 `x_{\rm eff}=\Theta(\beta L^3)$`；`1-c_{1/2}(x)\simeq3/(2x)` | **`[T]`**（渐近） | §1.4、§3.2 |
| 每个有限 `(L,\beta)`：`1-T_0\succeq\varepsilon>0`（严格正核 + Krein–Rutman） | **`[T]`** | §2.1 |
| 自由 toron `\omega_{\rm toron}=4/(\beta L^3)`；`\lambda_1=2` | **`[T]`**（自由理论） | §1.3 |
| 字符展开/正性给不出 `L`-一致下界、给不出 `e^{2\gamma_*\beta}` 抬升；失效 = `L^3` 累积（非求和发散） | **`[T]`**（结构）/ **`[C]`**（不能性判定） | §3.6 |
| 常数 `3/(2\beta L^3)`；`L_0` 处 `(1-c)/a=1.93\times10^{-6}`（`\beta=2.3`） | **`[T]`**（算术） | §2.3 |
| 有限 `(L,\beta)` 全谱隙 $>0$；`\lim=0`、`\inf=0`；「恰 0」应改为极限陈述 | **`[T]`**（有限正性/核对）/ **`[C]`**（相互作用极限） | §4.2–4.3 |
| C-2 必须取通道形；全谱隙不是靶 | **`[T]`**（纪律） | §4.4 |
| C-2 本体 | **`[U]`** | — |

---

## §7 工具四项（`AGENTS.md` §1）

| # | 工具 | 目标/检索式 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | `read` | `docs/C2ATTACK-6-THREE-BLOCKS.md`（全 230 行） | OK | §A.4/§B.1–B.4/§D.1 逐字 |
| 2 | `read` | `docs/CF12-…md`（69 行）、`docs/CF44-…md`（83 行）、`docs/CF113-…md`（122 行） | OK | §2/§3/§4 逐字引文 |
| 3 | `read` | `docs/C2ATTACK-1.md`、`docs/C2ATTACK-3.md`、`docs/C2ATTACK-9.md`、`docs/C2ATTACK-6.md` | OK | 靶形、PF/Krein 条、`L_0`/端点、`\lambda_M` |
| 4 | `glob` | `docs/C2ATTACK*.md` | OK | 7 个（1/3/4/6/6-THREE/8/9；无 7） |
| 5 | `grep` | `toron`、`CF12`/`CF44`/`CF113` @ `docs/*.md` | OK | 250+ / 249（截断落盘） |
| 6 | `pwsh` | `mem_guard.ps1 -Script research/c2attack/c2attack8_char.py -MaxMB 512 -TimeoutSec 120` | OK | `verdict=OK`、`peak=58MB`、elapsed 0.1 s |

`TOOL-FAIL`：0。未改他人文件；只新建本文件与 `research/c2attack/c2attack8_char.py`。

---

## §8 一句话净增

$$\boxed{\ \text{字符展开/正性在常数模扇区能读出的标度是 }1/(\beta L^3)\text{（}1-c_{1/2}\simeq3/(2\beta L^3)\text{），不是 }a(\beta)\text{；失效是 }L^3\text{ 累积。}\quad
\text{「有限 }(L,\beta)\text{ 全谱隙恰 0」为假，正确为极限 0；C-2 只能是通道形。}\ }$$
C-2 仍 `[U]`；六环等级不变。**位置文件**：本文件只改子路线记账（字符展开/正性不是 toron 抬升的入口；「全谱隙不是靶」的纪律已在 `CF12`/`CF44`/`CF74`/`C2ATTACK-6` §C.2 里，本文件只把它写死并核对 `CF113` §4 的措辞），**不触发** `docs/position-current.html` 的等级/靶定义变更。
