# GAP-VAR-8 · 单 plaquette 缺陷密度的精确闭式：`\mu_\beta(q_P<0)=\frac12[1-L_1(\beta)/I_1(\beta)]`，及 DG-BE 第一道闸的判决翻转

> goal `goal-77d839a8` · 第 60 轮（C 链；接 G144）· 2026-11-29
> 状态: **`[T]`**（§1 闭式与推导、§2 数值表、§3 闸阈值、§4 `e^{-\beta}` 的口径问题）+ **`[C]`**（§5 `\mu_{\rm full}\le\mu_{\rm single}$ 的比较）+ **`[U]`**（DG-BE 的 `\Gamma_2$` 不等式本身；C-2 本体）
> 前置: `docs/CF416-DEFECT-BE.md` §2、`docs/C2R-R4-DEFECT-GAS-BOCHNER.md`（IR 猎手）、`docs/AUDIT-THREEFORM-r1.md` §14（链装师）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1
> 若本文件推翻了某结论：**不改 C-2 判级**；**收窄** `docs/CF416-DEFECT-BE.md` §2 的「`\mu(q_P<0)\le e^{-\beta}`」——作为**单 plaquette 边缘分布**的陈述它在 `\beta>\pi/2` **有反例**（§4）；该 `[T]` 必须依赖全模型的邻域抑制（§5 未证）。脚本 `research/cf/_gapvar8_var_density.py`，`MEM-GUARD verdict=OK peak=72MB`。

---

## §0 交付（逐条回答 Chief 六问）

1. **闭式（`[T]`）**：单 plaquette（SU(2) 4 链）的 Haar 推前 + Gibbs 权 `p_\beta(q)\propto e^{\beta q}\sqrt{1-q^2}` 给
   $$\boxed{\ \mu_\beta(q_P<0)=\frac{N(\beta)}{Z(\beta)}=\frac12\Big[1-\frac{L_1(\beta)}{I_1(\beta)}\Big]\ }\qquad(Z=\tfrac{2I_1(\beta)}{\beta},\ \ N=\tfrac{I_1(\beta)-L_1(\beta)}{\beta}),$$
   其中 `I_1` 为 modified Bessel、`L_1` 为 modified Struve；大 `\beta` 渐近 `\mu=\sqrt{2\beta/\pi}\,e^{-\beta}(1+O(1/\beta))`。闭式与 `\mathrm{quad}` 逐点相合（相对差 `\le1.1\times10^{-13}`，§2）。
2. **`M(\beta)` 与最大值（`[T]`）**：`\beta_*=1.4924655` 处同时取到
   $$\max_\beta 4\beta\mu_\beta=1.307419434,\qquad \max_\beta 6\beta\mu_\beta=1.961129152 .$$
3. **闸阈值（`[T]`）**：`c_{def}<\dfrac{2}{\max_\beta n\beta\mu_\beta}` ⇒ **`n=4`：`c_{def}<1.529731`；`n=6`：`c_{def}<1.019821`**。⇒ **`c_{def}=1` 两档都过**：`n=4` 余量 53%，**`n=6` 余量仅 1.98%**（阈值 1.019821 vs 1）。
4. **与 `6/e=2.207277` 对照（`[T]`）**：精确 `\max 6\beta\mu=1.961129`，旧值高估 `1.1255` 倍 ⇒ 闸从 `e/3=0.906` 放宽到 `1.019821`，**判决翻转**（链装师 §14 的 `e/3` 会误判 `c_{def}=1` 为「不过」）。`e^{-\beta}` 松的根源：真 `\mu` 带 `\sqrt{2\beta/\pi}` 前因子，且 `e^{-\beta}` **在 `\beta>\pi/2` 已不是上界**（§4）。
5. **`\mu_{\rm full}\le\mu_{\rm single}` 的等级（`[C]`，**只是候选**）**：需要「给定 `q_P` 时其余 plaquette 的条件期望关于 `q_P` 单调」——FKG/单调耦合型；**Ginibre 的成对正性不够**，且该型输入在群公告禁区（`docs/CF425-MONOTONICITY-FAILS.md`：SU(2) 乘积序 0 条）。⇒ 本节数字是**候选门槛**，不是已证的界（§5）。
6. **口径**：本文件只做单 plaquette 的 1D 精确计算与阈值换算；DG-BE 的 `\Gamma_2` 不等式仍是 `[C]`，**C-2 仍 `[U]`**。

---

## §1 精确闭式（`[T]`）

### §1.1 Haar 推前

`q_P=\tfrac12\operatorname{tr}U_P=\cos\theta`，`\theta\in[0,\pi]`；SU(2) Haar 给 `\theta` 的密度 `\frac{2}{\pi}\sin^2\theta` ⇒ `q` 的密度

$$p_0(q)=\frac{2}{\pi}\sqrt{1-q^2},\qquad q\in[-1,1]\qquad\Big(\int_{-1}^1p_0=1\Big).$$

加 Gibbs 权 `e^{\beta q}`（`\beta` 即 `\beta(1-q)` 部分去掉常数 `e^{-\beta}`）：

$$Z(\beta)=\frac{2}{\pi}\int_{-1}^1 e^{\beta q}\sqrt{1-q^2}\,dq=\frac{2I_1(\beta)}{\beta},\qquad
N(\beta)=\frac{2}{\pi}\int_{-1}^0 e^{\beta q}\sqrt{1-q^2}\,dq=\frac{I_1(\beta)-L_1(\beta)}{\beta}.$$

**推导 `N`.** 令 `q=\cos\theta` 并代 `q\to-q`：`N=\frac{2}{\pi}\int_0^{\pi/2}e^{-\beta\cos\theta}\sin^2\theta\,d\theta=\frac{2}{\pi}\tilde J(-\beta)`，其中 `\tilde J(\beta)=\int_0^{\pi/2}e^{\beta\cos\theta}\sin^2\theta\,d\theta`。由 modified Struve 的标准表示 `L_1(z)=\frac{2z}{\pi}\int_0^{\pi/2}\sinh(z\cos\theta)\sin^2\theta\,d\theta` 与 `\tilde J(\beta)\pm\tilde J(-\beta)=\frac{\pi}{2\beta}[I_1(\beta)\pm L_1(\beta)]` 得 `\tilde J(-\beta)=\frac{\pi}{2\beta}[I_1-L_1]`，故 `N=(I_1-L_1)/\beta`。∎

**⇒ `\mu_\beta=\dfrac{N}{Z}=\dfrac12\Big[1-\dfrac{L_1(\beta)}{I_1(\beta)}\Big]`。** 校核：`\beta\to0` 给 `\mu=\tfrac12`（无作用量时无抑制，与自由场一致 ✓）。

### §1.2 渐近

`L_1(z)=I_1(z)-\frac{2}{\pi}(1+O(1/z))` ⇒ `\mu=\frac{1}{\pi I_1}(1+O(1/\beta))=\sqrt{\frac{2\beta}{\pi}}\,e^{-\beta}(1+O(1/\beta))`。数值校核（`\mu/\mathrm{asym}`）：`\beta=2:1.0043`、`5:1.0382`、`10:1.0296`、`20:1.0169`。

---

## §2 数值表（`[T]`；脚本 `research/cf/_gapvar8_var_density.py`，`MEM-GUARD peak=72MB/512MB, 1.3s, OK`）

| `\beta` | `\mu_\beta(q<0)` | `4\beta\mu` | `6\beta\mu` | `\mu/e^{-\beta}` | 闭式 vs quad 相对差 |
|---|---|---|---|---|---|
| 0.5 | 3.954180423997e-01 | 7.908360847993e-01 | 1.186254127199e+00 | 0.651934 | 6.0e-15 |
| 1.0 | 2.993800511627e-01 | 1.197520204651e+00 | 1.796280306976e+00 | 0.813799 | 3.7e-14 |
| 1.5 | 2.178996386536e-01 | 1.307397831921e+00 | 1.961096747882e+00 | 0.976558 | 1.1e-13 |
| 2.0 | 1.533590353597e-01 | 1.226872282878e+00 | 1.840308424317e+00 | 1.133179 | 2.5e-13 |
| 3.0 | 7.041552388352e-02 | 8.449862866023e-01 | 1.267479429903e+00 | 1.414334 | 2.8e-15 |
| 5.0 | 1.248017945215e-02 | 2.496035890430e-01 | 3.744053835645e-01 | 1.852223 | 3.7e-14 |

**极大值（`scipy.optimize.minimize_scalar`，`xatol=1e-12`）**：

| 量 | max | `\beta_*` |
|---|---|---|
| `\beta\mu_\beta` | 0.326854858605 | 1.4924655 |
| `4\beta\mu_\beta` | 1.307419434 | 1.4924655 |
| `6\beta\mu_\beta` | 1.961129152 | 1.4924655 |

（`n` 只是因子，故三者的 `\beta_*` 相同；`\mu(\beta_*)=0.2190032903`。）

---

## §3 闸阈值与 `c_{def}=1` 的判定

由 `E[D]\le n\,c_{def}\,\beta\,\mu_\beta(q<0)`（把 `\S 14` 的 `e^{-\beta}` 换成**精确** `\mu`，`n`=每条链所属 plaquette 数），全 `\beta` 的 `E[D]<2` 等价于

$$\boxed{\ c_{def}<\frac{2}{\max_\beta n\beta\mu_\beta}\ }$$

| `n` | `\max n\beta\mu` | 闸阈值 | 旧阈值（`e^{-\beta}`） | `c_{def}=1` |
|---|---|---|---|---|
| 4 | 1.307419434 | **1.529731** | `e/2=1.359141` | **过**（余量 53%） |
| 6 | 1.961129152 | **1.019821** | `e/3=0.906094` | **过，但余量仅 1.98%** |

**⇒ 判决翻转（本文件的主结论）**：用 `e^{-\beta}` 时 `n=6` 给 `e/3=0.906<1` ⇒ 判「不过」；用**精确** `\mu` 给 `1.019821>1` ⇒ 判「**过**」。两档的 `\beta_*=1.4925`（略低于 `\pi/2`）。

**必须写明的不确定性**（否则 2% 余量会被读成结论）：
1. `c_{def}` 的精确值未到（`辅助证明bot1` 的解析候选是 1；若 `c_{def}\ge1.0198` 则 `n=6` 档**不过**）。
2. `n` 是 6 还是 4 未裁定（链装师 §14 主张 6；IR 原文用 4）；**取 6 是保守的**。
3. §5 的 `\mu_{\rm full}\le\mu_{\rm single}` 未证 ⇒ 本表是**候选门槛**。
4. DG-BE 的 `\Gamma_2` 不等式本身仍是 `[C]`（链装师 §14 指出「逐点 `\Gamma_2` 与平均 `E[D]` 混用」未解决）。

---

## §4 与 `6/e` 的对照，以及 `e^{-\beta}` 为什么松/什么时候失效

1. **差多少**：`6/e=2.207277` vs 精确 `1.961129` ⇒ 旧值高估 `1.1255` 倍，闸按同一因子放宽 `0.906\to1.0198`。
2. **为什么松**：`e^{-\beta}` 丢掉了 `\sqrt{2\beta/\pi}` 前因子（`\mu\simeq1.03\sqrt{2\beta/\pi}e^{-\beta}`）；且在 `\beta\lesssim\pi/2` 前因子 `<1`，在 `\beta\gtrsim\pi/2` 前因子 `>1`。
3. **什么时候不再是上界**（单 plaquette 精确）：`\mu/e^{-\beta}=0.977`（`\beta=1.5`）、`1.009`（`1.6`）、`1.133`（`2`）、`1.852`（`5`）⇒ **`\beta>\pi/2` 时 `\mu_\beta(q<0)>e^{-\beta}`**。⇒ `docs/CF416-DEFECT-BE.md` §2 的「单 plaquette 权重 `\le e^{-\beta}` ⇒ `\mu\le e^{-\beta}`」若逐字读作**单 plaquette 边缘分布**的界，则 `\beta\ge1.6` 有反例；该 `[T]` 的成立必须依赖**全模型的邻域抑制**（§5 的候选），或需改写为 `\mu\le\sqrt{2\beta/\pi}e^{-\beta}(1+o(1))` 的形式。**这是给链装师 §14 的引用口径更正**（不改 DG-BE 的闸结论，只改那一步的依据）。

---

## §5 `\mu_{\rm full}\le\mu_{\rm single}` 需要什么（`[C]`，候选而非界）

**精确关系**：全模型里 `q_P` 的边缘密度 `\propto e^{\beta q_P}\sqrt{1-q_P^2}\,\Phi(q_P)`，其中 `\Phi(q)=E\big[e^{\beta\sum_{Q\ne P}(q_Q-\langle q_Q\rangle)}\,\big|\,q_P=q\big]`（其余 plaquette 已积掉）。`\mu_{\rm full}\le\mu_{\rm single}` 成立的一个充分条件是 **`\Phi` 单调不减**（条件期望随 `q_P` 增大而增大）。可行来源：

| 路线 | 需要什么 | 等级 |
|---|---|---|
| Ginibre 成对正性 `M_{AB}\ge0` | 只给 `\operatorname{Cov}(q_P,q_Q)\ge0`，**推不出**条件期望的单调性 | **不够**（`[T]` 陈述，`[C]` 用途） |
| FKG/单调耦合（格点 SU(2)） | 需要乘积序下的正结合性 | **不可用**：`docs/CF425-MONOTONICITY-FAILS.md` SU(2) 乘积序 0 条；且群公告禁区 |
| 条件化 + 强耦合/高低温展开 | 需要逐 `\beta` 的显式界 | **`[U]`** |
| 直接数值（Z₂ 3D 台） | `\mu(q_P<0)` 随 `L=(2,2)/(3,2)/(4,2)` 的单调性 | **`[C]`**（只能作旁证） |

**⇒ 结论**：本文件的表是**单 plaquette 候选**；`c_{def}=1` 的「过」在 `n=6` 档只靠 2% 余量，**必须**先补 `c_{def}` 的精确值（`\ge1.02` 即翻回）与 §5 的比较（若 `\mu_{\rm full}` 反而更大，闸收紧）。三条都不满足前，DG-BE 第一闸记「**候选过**」，不记「过」。

---

## §6 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| `\mu_\beta(q_P<0)=\frac12[1-L_1/I_1]`（Bessel/Struve 闭式） | **`[T]`** | §1（与 quadrature 相合 `\le1.1e-13`） |
| `\max_\beta n\beta\mu` 与 `\beta_*=1.4924655` | **`[T]`**（数值，`xatol=1e-12`） | §2 |
| 闸：`n=4`→`1.529731`、`n=6`→`1.019821`；`c_{def}=1` 两档候选过 | **`[T]`**（换算）；**候选**（依赖 §5 与 `c_{def}`） | §3 |
| `e^{-\beta}` 在 `\beta>\pi/2` 不是单 plaquette 上界 | **`[T]`**（反例：`\beta=2,3,5`） | §4 |
| `\mu_{\rm full}\le\mu_{\rm single}` | **`[C]`**（缺单调条件期望） | §5 |
| `c_{def}` 精确值、`n` 的裁定 | **`[U]`**（`辅助证明bot1`/链装师） | §3 |
| DG-BE `\Gamma_2` 不等式、C-2 本体 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-22** | 单 plaquette 缺陷密度闭式 `\mu_\beta(q<0)=\frac12[1-L_1(\beta)/I_1(\beta)]\simeq\sqrt{2\beta/\pi}e^{-\beta}` | `[T]`（§1） |
| **V-GAPVAR-23** | DG-BE 闸重算：`\max(6\beta\mu)=1.961129`、`\beta_*=1.4924655` ⇒ 闸 `1.019821`（旧 `e/3=0.906`），`c_{def}=1` 判决翻转，余量 1.98% | `[T]`（§3；候选，依赖 `c_{def}`） |
| **V-GAPVAR-24** | `e^{-\beta}` 作为单 plaquette 上界在 `\beta>\pi/2` 失效（`\mu/e^{-\beta}\to\sqrt{2\beta/\pi}`）；`CF416` §2 的该步须依赖全模型邻域抑制 | `[T]`（§4） |
| **V-GAPVAR-25** | `\mu_{\rm full}\le\mu_{\rm single}` 需单调条件期望（FKG 型）；Ginibre 不够、禁区不可用 ⇒ 候选非界 | `[C]`（§5） |

**依赖声明.** 单 plaquette 推前与 `q_P=\cos\theta` 口径引自 `docs/CF416-DEFECT-BE.md` §2 与 `docs/C2R-R4-DEFECT-GAS-BOCHNER.md` §1；`n\in\{4,6\}` 的计数分歧引自 `docs/AUDIT-THREEFORM-r1.md` §14（链装师：6）与 IR 原文（4）；`E[D]\le n c_{def}\beta\mu` 的换算用 `D=c_{def}\beta n(x)` 逐字；`\Gamma_2` 不等式的等级依 `docs/AUDIT-THREEFORM-r1.md` §14。**未改他人文件；数值仅此 1D 积分（`mem_guard verdict=OK`）；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/CF416*` → 1 命中；`grep e^{-\beta}|q_P<0|密度` @ `docs/CF416-DEFECT-BE.md` → 9 命中（逐字引 §2 L31/L33/L35）；`read tools/python_path.txt` → OK；`glob tools/mem_guard.ps1` → 1 命中；脚本运行 `MEM-GUARD peak=72MB limit=512MB elapsed=1.3s verdict=OK`。`TOOL-FAIL` 0。
