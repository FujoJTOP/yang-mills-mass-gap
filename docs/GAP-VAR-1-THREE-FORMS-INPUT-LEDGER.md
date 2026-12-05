# GAP-VAR-1 · 三写法统一与可核输入清单：`(SD_0)` / `(CV)` / `\theta^*`

> goal `goal-77d839a8` · 第 54 轮 · 2026-11-29（C-2 攻坚队第 1 轮）
> 状态: **`[T]`**（序链、物理向量恒等式、常数换算、靶句恒等 `\theta^*_Q=\theta_{CV}`、免费上界）+ **`[C]`**（通道假设 `(V1)`，已移出靶路径）+ **`[U]`**（C-2 本体）
> 前置: `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`docs/C2R-13-NONSYNC-COUPLING.md` §1.1/引理 3.1、`docs/NEWMECH-11-ONE-SIDED-DEFECT-GAS.md` §2、`docs/NEWMECH-12-SD-CONTRACTION.md` §3、`docs/NEWMECH-13-SD-BRIDGE.md` §1、`docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1、`docs/NEWMECH-15-CV-M.md` §1–§3、`docs/NEWMECH-16-GLOBAL-ARCH.md` §1/§4.2、`docs/AUDIT-NEWMECH-ACID-TEST.md` §20–§23、`docs/INDEX-CANONICAL.md` §3/§8.2
> 若本文件推翻了某结论：**修正** `docs/NEWMECH-13-SD-BRIDGE.md` §1 与 `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §0–§1 的向量归一化（`K=\langle Q,T^tQ\rangle_{\mu_0}` / `g=\Omega Q` ⇒ 物理向量 `Q_c`，见 **V-GAPVAR-1**）；**撤销** `docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4 的 `(CV)` 可见性缺口 `V-NM14-1` 中属于“第二条”的部分（在正确向量下 `(CV)\iff(SD_0)` 无条件，见 **V-GAPVAR-2**）；**收窄** `docs/NEWMECH-16-GLOBAL-ARCH.md` §4.2 的“可算性 `[U]`”（取 `f=Q_c` 时试验函数比值就是 `K`-序列的函数，见 **V-GAPVAR-3**）。以上三条请链装师复核后再落 `position`；本文件不改 C-2 的任何判级。
> **复核回填（链装师，第 54 轮）：V-GAPVAR-1/2/3 全部接受 `[T]`**；链装师自纠 `docs/AUDIT-THREEFORM-r1` §3-F2 的 `g=Q/\Omega`（`\langle Q/\Omega,P^t(Q/\Omega)\rangle_\nu=\langle Q,T^tQ\rangle_{\mu_0}` 同是 μ0-内积；正解 `K(t)=\langle Q_c\Omega,T^t(Q_c\Omega)\rangle_{\mu_0}=\langle Q_c,P^tQ_c\rangle_\nu`，OS 数值 `\le3.8\times10^{-15}`，`\Omega Q_c` 偏 `0.50`–`3.97` 倍、`Q/\Omega` 偏 `0.13`–`1.85` 倍）。**勘误 E-GAPVAR-1（同轮）**：G1/附录 B 的校准量是 `\chi_{\rm zm}`（零空间动量易感率），不是旗舰 `\chi_L=\|\Gamma_L\|_{2\to2}`；`K(0)=\chi_{\rm zm}\le\chi_L`（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 引理 2.1；β=0.3 数值 `0.2486` vs `0.4007`），且 `S_{12}:=\sum_{t=0}^{L_t-1}K(t)` 满足 `\chi_{\rm zm}\le S_{12}\le\chi_L`（`S_{12}`=12-平面块的时间求和；一般 `S_{12}<\chi_L`，不可互相代替）。**规范形对齐**：团队靶句改为 `\theta^*_Q=1-e^{-2t_Q}`；本文件 §2.3/§2.4 给 `\theta^*_Q=1-\mu_Q^2=\theta_{CV}`（恒等，`[T]`），全通道 `\theta^*=1-e^{-2t_{\rm op}}` 只给 `\Rightarrow`。

---

## §0 一页纸：三写法是什么、差在哪、需要什么

**一个算子、一个向量、三种取法。** 在物理切片空间 `L^2(\nu)`（`\nu=\Omega^2\mu_0`）上，`P=\Omega^{-1}T\Omega` 是 unital、保正、`\nu`-自伴的压缩，`P\mathbf 1=\mathbf 1`。令 `Q_c:=Q-E_\nu[Q]`（连通 plaquette，`Q=q_P` 的零动量版）。则 C-2 的 `K`-序列就是

$$K(t)=\|P^{t/2}Q_c\|_\nu^2,\qquad t=0,1,2,\ldots$$

（引理 1.1，`[T]`）。于是三种写法只是对这个**同一个** `K` 做三件事：

| 写法 | 取法 | 常数 | 与 `K` 的关系 |
|---|---|---|---|
| `(SD_0)` | `K` 的**一步**比值 | `\theta_{SD}=1-\mu_Q` | `K(t+1)\le(1-\theta_{SD})K(t)` |
| `(CV)` | `K` 的**两步**差分（条件方差） | `\theta_{CV}=1-\mu_Q^2` | `K(t+2)\le(1-\theta_{CV})K(t)` |
| `\theta^*` | 对**一切** `f\perp\mathbf 1` 取 inf | `\theta^*=1-\lambda_2(P)^2` | `\theta^*\le\theta_{CV}`，等号 $\iff$ `(V1)` |

其中 `\mu_Q:=e^{-t_Q}` 是 `K` 的谱底（plaquette 通道），`\lambda_2(P)` 是 `P` 在 `\mathbf 1^\perp` 上的第二谱点（全通道），`t_Q:=-\log\mu_Q`、`t_{\rm op}:=-\log\lambda_2(P)`。

**三句结论（对应 Chief 的三问）：**

1. **等价链**：`(SD_0)\iff(CV)\iff` C-2（plaquette 通道）**无条件 `[T]`**，常数换算是精确的 `\theta_{CV}=2\theta_{SD}-\theta_{SD}^2`。`\theta^*` 是**全局**写法：`\theta^*\le\theta_{CV}`，`\theta^*>0\Rightarrow` C-2；反向等号只在**通道假设**
   $$\textbf{(V1)}\qquad \lambda_2(P)=\mu_Q\qquad(\text{即 }t_{\rm op}=t_Q)$$
   下成立。`(V1)` 的等级 `[C]`（`docs/AUDIT-NEWMECH-ACID-TEST.md` §23.1 已判；本文件把它从“三写法等价”里单独拆出来）。⇒ **`\theta^*=1-e^{-2t_1}` 里的 `t_1` 必须是全局第二谱点；若 `t_1` 指 plaquette 通道底，则只有 `\theta^*\le1-e^{-2t_1}`。**
2. **可核输入**：结构件 15 条全部 `[T]`（§4.1）；真正缺的只有 `(V1)` 一条 `[C]` + C-2 本体一条 `[U]` + 一个数值 `[U]`（§4.2）。没有“第三条隐藏输入”。三写法都只能作**靶**；唯一合法的输出是 `t_1` 的**上界**（§4.5），不是下界。
3. **靶的选择**：若本群靶就是“plaquette 通道 C-2”，用 `(SD_0)`/`(CV)` 即可，**不必**付 `(V1)` 的代价；若装配需要**全通道**质量隙，则 `\theta^*` 才是自然写法，C-2 只是它的 plaquette 子通道，`(V1)` 是必须点名的通道识别（物理上 `0^{++}` 最轻，属 G3 型物理输入，不能作 `[T]`）。**不要把“C-2 的等价写法”与“全隙的等价写法”混写。**

**规范形对齐（团队 notice，`[T]`）**：靶句 `\theta^*_Q=1-e^{-2t_Q}` 满足 `\theta^*_Q=1-\mu_Q^2=\theta_{CV}`——它与 `(CV)` 是**同一个数**，故团队靶句就是 `(CV)`；`\theta^*`（全通道）只作强化命题。⇒ 本群靶 = `(SD_0)`/`(CV)`；`(V1)` 从三写法等式链中**移出**（小格点已经验失败，§3.2）。

---

## §1 设定、物理向量与 `K` 的谱表示

### §1.1 算子与测度（逐字承 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1）

`\mathcal X=\prod_{l\in\text{空间链}}SU(2)`，`\mu_0=` 乘积 Haar。`T=M_fKM_f` 是 Gibbs 型核，`T` 自伴于 `L^2(\mu_0)`、`0\preceq T\preceq1`（C-1，`docs/CF1-REFLECTION-POSITIVITY-IS-KNOWN.md`）、`T\Omega=\Omega`（`\Omega>0`，PF）。**4D 关键事实（`V-C12-0`）**：`T\mathbf 1\ne\mathbf 1`；`\mathbf 1` 是 `T^*` 的本征向量（左 PF），不是 `T` 的本征向量（`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4 的 `V-NM14-2`）。

$$P:=\Omega^{-1}T\Omega,\qquad P\mathbf 1=\mathbf 1,\qquad \nu:=|\Omega|^2\mu_0\ \text{为概率测度},\qquad \operatorname{spec}(P)=\operatorname{spec}(T)\subset[0,1].$$

`P` 在 `L^2(\nu)` 上保正、unital、`\nu`-自伴（`[T]`，`docs/C2R-13-NONSYNC-COUPLING.md` §1.1）。`\Pi:=1-|\mathbf 1\rangle\langle\mathbf 1|_\nu` 是 `\mathbf 1^\perp` 的正交投影。`Q` 是零动量 plaquette 可观测（有界、实）；`Q_c:=\Pi Q=Q-E_\nu[Q]`。

### §1.2 引理 1.1（物理向量是 `Q_c`，不是 `\Omega Q`）`[T]`

**陈述.** 按转移矩阵的标准归一化（时间片物理测度 `\nu=\Omega^2\mu_0`，`\|\Omega\|^2_{\mu_0}=1`），对一切 `t\ge0`：

$$\boxed{\ K(t):=\sum_{\vec y}\operatorname{Cov}_\mu\big(q_{(0,\vec 0)},q_{(t,\vec y)}\big)=\|P^{t/2}Q_c\|^2_\nu=\langle Q_c,P^tQ_c\rangle_\nu\ }$$

（`Q` 取零动量归一化 `Q=L_s^{-3/2}\sum_{\vec y}q_{\vec y}` 或任意与 `t` 无关的正规化；差一个正常数因子不改变 `\mu_Q` 与全部常数换算。）

**证明.** OS 重构给（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1）

$$\operatorname{Cov}_\mu(f_0,g_t)=\frac{1}{\|\Omega\|^2_{\mu_0}}\langle\Omega,\hat f\,T^t(\hat g\Omega)\rangle_{\mu_0}-\langle f\rangle_\nu\langle g\rangle_\nu .$$

取 `\hat f=\hat g=Q`（零动量），用 `T^t=\Omega P^t\Omega^{-1}`：

$$\langle\Omega,Q\,T^t(Q\Omega)\rangle_{\mu_0}=\langle\Omega,Q\,\Omega P^tQ\rangle_{\mu_0}=\int \Omega^2Q\,P^tQ\,d\mu_0=\langle Q,P^tQ\rangle_\nu .$$

故 `K(t)=\langle Q,P^tQ\rangle_\nu-\langle Q\rangle_\nu^2=\langle Q_c,P^tQ_c\rangle_\nu`；`P` 在 `L^2(\nu)` 上自伴、`P\succeq0`，故 `\langle Q_c,P^tQ_c\rangle_\nu=\|P^{t/2}Q_c\|^2_\nu`。∎

**两条校准（可核判据 G1）：**
- `K(0)=\chi_{\rm zm}:=\sum_{\vec y}\operatorname{Cov}_\mu(q_{(0,\vec 0)},q_{(0,\vec y)})`（**零空间动量易感率**；不是 `\operatorname{Var}(q)`，也**不是**旗舰 `\chi_L`）、`\lim_{t\to\infty}K(t)=0`（因 `Q_c\perp\mathbf 1`）。
- `\chi_{\rm zm}=K(0)\ \le\ S_{12}:=\sum_{t=0}^{L_t-1}K(t)=\sum_{x\in T^4_L}\operatorname{Cov}_\mu(q_{P_{12}(0)},q_{P_{12}(x)})\ \le\ \|\Gamma^{(12)}\|\ \le\ \chi_L=\|\Gamma_L\|_{2\to2}\ \le\ 1`（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 引理 2.1 逐字；`S_{12}` 是 12-平面块的**时间求和**，`\chi_L` 是含全部 6 平面/12 取向的算子范数，故一般 `S_{12}<\chi_L`，**不可互相代替**）。⇒ 校准必须用**同对象** `\chi_{\rm zm}`；β=0.3 数值 `\chi_{\rm zm}=0.2486` vs `\chi_L=0.4007`（`S_{12}` 另算，见 N1c）。若数值上 `K(0)` 与 `\chi_{\rm zm}` 不符，则归一化写错、本引理不适用。**E-GAPVAR-1**
- 2D YM 上 `\Omega\equiv\mathbf 1`（`M_f\equiv1`，`V-C12-0`）⇒ `P=T`、`\nu=\mu_0`，本引理退化为通常的 `K(t)=\|T^{t/2}Q_c\|^2` ✓。

**为什么这条重要（V-GAPVAR-1）.** `docs/NEWMECH-13-SD-BRIDGE.md` §1 写 `K(t)=\langle Q,T^tQ\rangle_{\mu_0}`，`docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §0 相应地把代价写成“`\langle Q,T^tQ\rangle_{\mu_0}=\langle\Omega Q,P^t(Q/\Omega)\rangle_\nu` 变成**双侧**矩阵元”，并使用 `g=\Omega Q`。但 `\langle Q,T^tQ\rangle_{\mu_0}` 是**乘积测度** `\mu_0` 下的内积，不是物理协方差；CF430 的 `K` 是物理协方差（`Cov_\mu`），对应的向量是 `Q_c`，不是 `\Omega Q`。两者差一个 `\Omega` 权，**只在 2D（`\Omega\equiv1`）重合**。⇒ 正确写法是**单向量** `Q_c`，不是双侧元；`(CV)` 的“代价”随之消失。

### §1.3 引理 1.2（完全单调、比值单调）`[T]`

由引理 1.1 与谱定理，`K(t)=\sum_{n\ge1}w_n\lambda_n^t`，`w_n\ge0`、`0\le\lambda_n<1`（`n=0` 真空项已被 `Q_c` 减掉），`\mu_Q:=\max_n\lambda_n=e^{-t_Q}`。于是：
- `K` 完全单调：非负、单调不增、凸、各阶差分交替（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 推论 1.1）；
- `r(t):=K(t+1)/K(t)` 单调增、`r(t)\to\mu_Q`（`docs/NEWMECH-11-ONE-SIDED-DEFECT-GAS.md` §2 引理 A）；
- `\log K` 凸（`K(t)^2\le K(t-1)K(t+1)`，Cauchy–Schwarz/谱表示）——下一步换算 (CV) 用的就是这一条。

---

## §2 三写法的精确形式

### §2.1 `(SD_0)`：一步 Dirichlet 型

$$\textbf{(SD}_0)\qquad \forall\beta\ \exists\theta(\beta)>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\quad K(t)-K(t+1)\ \ge\ \theta(\beta)\,K(t).$$

由 `r(t)\uparrow\mu_Q`，`(SD_0)` 的最优常数是 `\theta_{SD}=1-\mu_Q`；`t_0` 任意（令 `t\to\infty` 得 `\theta\le1-\mu_Q`，见 `docs/NEWMECH-13-SD-BRIDGE.md` §1 与 `docs/AUDIT-NEWMECH-ACID-TEST.md` §21.2）。`(SD_0)\iff` C-2（plaquette 通道）`[T]`。

### §2.2 `(CV)`：条件方差 / 两步差分

**正确形式（用 `Q_c`；V-GAPVAR-1）：**

$$\textbf{(CV)}\qquad \forall\beta\ \exists\theta(\beta)>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\quad E_\nu\big[\Gamma_P(f_t)\big]\ \ge\ \theta(\beta)\,E_\nu[f_t^2],\qquad f_t:=P^{t/2}Q_c,$$

其中 `\Gamma_P(f)=P(f^2)-(Pf)^2=\operatorname{Var}_{P(x,\cdot)}(f)\ge0`（Kadison–Schwarz，`docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1，`[T]`）。

**等价改写（纯代数，[T]）.** 令 `b(t):=\|P^{t/2}Q_c\|^2_\nu=K(t)`。耗散恒等式 `E_\nu[f_t^2]-E_\nu[(Pf_t)^2]=E_\nu[\Gamma_P(f_t)]`（`[T]`，同文件 §1）给

$$E_\nu[\Gamma_P(f_t)]=b(t)-b(t+2).$$

故 `(CV)` 恰是 `b(t+2)\le(1-\theta)b(t)`，即 `K` 的**两步**几何衰减。

**与 `(SD_0)` 的精确换算 `[T]`.** 由 `\log K` 凸：

$$b(t+1)^2\le b(t)b(t+2)\ \Longrightarrow\ \frac{b(t+1)}{b(t)}\le\sqrt{\frac{b(t+2)}{b(t)}}\le\sqrt{1-\theta_{CV}} .$$

反之 `b(t+1)\le(1-\theta_{SD})b(t)` ⇒ `b(t+2)\le(1-\theta_{SD})^2b(t)`。故

$$\boxed{\ \theta_{CV}=1-(1-\theta_{SD})^2=2\theta_{SD}-\theta_{SD}^2,\qquad \theta_{SD}=1-\sqrt{1-\theta_{CV}}\ }$$

是**双向**的，`(CV)\iff(SD_0)` 无条件成立。⇒ `docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4 的“`(CV)` 需可见性引理、可能严格弱于 C-2”在正确向量下**不再需要**：那条缺口是 `g=\Omega Q` 写法引入的，`Q_c` 写法下 `(CV)` 与 `(SD_0)` 是同一个序列的两步/一步差分。

**关于 `g=\Omega Q` 版本的判定（保留供追溯）.** 若坚持用 `g=\Pi(\Omega Q)`，则 `f_t=P^{t/2}g` 的 `b_g(t)` 与 `K(t)=b_{Q_c}(t)` 是**不同向量**的范数；`(CV)` 与 `(SD_0)` 的等价就需一条“`g` 与 `Q_c` 见同一谱底”的可见性引理（原 `V-NM14-1` 的实质内容）。本文件判定：**不需要走这条**；`g=\Omega Q` 是 `\mu_0`-内积的产物，不是物理向量（`V-GAPVAR-1`）。若链装师裁定保留旧版，则旧版需要 `(V2)`：`\mu_g=\mu_{Q_c}`，等级 `[C]`；本文件的主线不需要它。

### §2.3 `\theta^*`：全局变分式

$$\theta^*:=\inf_{\substack{f\perp\mathbf 1\\ f\ne0}}\frac{E_\nu[\Gamma_P(f)]}{E_\nu[f^2]}=1-\big\|P|_{\mathbf 1^\perp}\big\|^2=1-\lambda_2(P)^2 .$$

这是 `[T]`（`\Gamma_P\ge0` + 耗散 + `P` unital/自伴；`docs/NEWMECH-16-GLOBAL-ARCH.md` §1、`docs/AUDIT-NEWMECH-ACID-TEST.md` §23.1）。注意：
- 恒等式**不靠** `\Gamma_P\ge0`；`\Gamma_P\ge0` 保证比值 `\ge0`、`\theta^*` 可解释为“隙”。
- `\theta^*` 是**全通道**对象；C-2 的 `\mu_Q` 是 plaquette 通道。`Q_c\perp\mathbf 1` ⇒ `\lambda_2(P)\ge\mu_Q` ⇒ `\theta^*\le1-\mu_Q^2=\theta_{CV}`。等号 $\iff$ `(V1)`。
- `\theta^*>0\iff\lambda_2(P)<1\iff` 全通道隙 `t_{\rm op}>0`；C-2 $\iff\mu_Q<1\iff t_Q>0$。⇒ `\theta^*>0\Rightarrow` C-2；C-2 $\not\Rightarrow\theta^*>0$（除非 `(V1)`）。
- `\theta^*=1-e^{-2t_1}` 若 `t_1` 定义为**全局**第二谱点，则成立（`[T]`，按定义）；若 `t_1` 定义为 **plaquette 通道底**（CF430 的 `t_1`），则只有 `\theta^*\le1-e^{-2t_1}`，等号是 `(V1)` `[C]`。**两种 `t_1` 不得混用**——这是本文件给 Chief 等式加的唯一定语。

### §2.4 常数换算表（`[T]`，可直接用于筛子 S / D1）

| 形式 | 常数 | 等价的 `\mu`/`t` 表示 | 小常数展开 | 给出的 `K` 衰减率 |
|---|---|---|---|---|
| `(SD_0)` | `\theta_{SD}` | `1-e^{-t_Q}` | `t_Q` | `m\ge-\log(1-\theta_{SD})\approx\theta_{SD}` |
| `(CV)` | `\theta_{CV}` | `1-e^{-2t_Q}` | `2t_Q` | `m\ge-\tfrac12\log(1-\theta_{CV})\approx\theta_{CV}/2` |
| `\theta^*` | `\theta^*` | `1-e^{-2t_{\rm op}}` | `2t_{\rm op}` | `m\ge-\tfrac12\log(1-\theta^*)\approx\theta^*/2` |
| 曲率 | `c` | `2\cosh t_Q-2` | `t_Q^2` | `m\ge\operatorname{arcosh}(1+c/2)\approx\sqrt c` |

**读法：** 同一句话“给 `\theta`”在三种写法里的**单位不同**。`\theta_{CV}\approx2\theta_{SD}`；`c\approx t_Q^2`。任何候选的常数必须先换到同一栏再与 D1 的 `t_1\le m_{\rm phys}a(\beta)` 比较；直接把 `\theta_{CV}` 与 `\theta_{SD}` 当同一个数，会把速率算错一倍（曲率形式更会错成平方）。`docs/NEWMECH-13-SD-BRIDGE.md` §4 的“`\theta=O(a)`（一阶） vs `c=O(a^2)`（曲率）”正是本表的两行，不是两条独立筛子。

---

## §3 统一定理与唯一的通道输入

### §3.1 定理 3.1（三写法序链）`[T]`

在 §1 的设定下：

1. **`(SD_0)\iff(CV)\iff` C-2（plaquette 通道）**；常数按 `\theta_{CV}=2\theta_{SD}-\theta_{SD}^2` 精确换算。
2. **`\theta^*\le1-\mu_Q^2=\theta_{CV}`**；`\theta^*>0\Rightarrow(CV)\Rightarrow` C-2。
3. **等号 $\iff$ `(V1)`**：`\lambda_2(P)=\mu_Q`。此时三常数统一为 `\theta^*=\theta_{CV}=1-\mu_Q^2=2\theta_{SD}-\theta_{SD}^2`。
4. 若 `(V1)` 不成立（别的通道更轻），则 `\theta^*<\theta_{CV}`，`\theta^*` 是**严格更强**的命题；C-2 仍可由 `(SD_0)`/`(CV)` 单独给出，不依赖 `\theta^*`。

**证明.** 1 由 §2.1–§2.2；2 由 `Q_c\perp\mathbf 1` 与 `\lambda_2(P)` 的定义；3 是 2 的等号条件；4 是 2 的否定读法。∎

**推论 3.2（速率）.** 若 `(SD_0)` 以 `\theta_{SD}` 成立，则 C-2 以 `m\ge-\log(1-\theta_{SD})` 成立；若 `(CV)` 以 `\theta_{CV}` 成立，则 `m\ge-\tfrac12\log(1-\theta_{CV})`；若 `\theta^*>0`，则全隙 `t_{\rm op}\ge-\tfrac12\log(1-\theta^*)`。三式都只用初等函数，可直接与 D1 的 `m_{\rm phys}a(\beta)` 对表。

### §3.2 `(V1)`：唯一未证的通道识别 `[C]`

$$\textbf{(V1)}\qquad \lambda_2(P)=\mu_Q\qquad\Longleftrightarrow\qquad t_{\rm op}=t_Q .$$

**等价说法**：`Q_c` 与 `P` 的**最慢非真空模**不正交（`Q_c` 在该模上的投影非零）；或 `Q_c` 在 `\mathbf 1^\perp` 内是**循环向量**（更强）。**为什么需要**：`\lambda_2(P)` 是 `\sup` 全体 `f`，`\mu_Q` 只是一个 `f=Q_c`；`\lambda_2\ge\mu_Q` 恒成立，等号不是自动的。**判级**：`[C]`（`docs/AUDIT-NEWMECH-ACID-TEST.md` §23.1 已判；本文件不升）。**物理期望**：plaquette 算符含 `0^{++}` 分量，而 `SU(2)` YM 最轻态是 `0^{++}`（Morningstar–Peardon），故 `(V1)` 物理上应成立；但这是 **G3 型物理输入**，不能作 `[T]`。**可攻的充分条件（都未证）**：
- (i) PF/严格正性 + 符号论证：若 `Q_c\ge0` 且 `P` 严格正，能否强迫 `\langle Q_c,\varphi_{\rm top}\rangle\ne0`？——`Q_c` 变号（`q_P\in[-1,1]`），不能直接给；需先证 `Q_c` 与 top 模同号（未做）。
- (ii) 对称性：若 top 模有确定的反射/旋转量子数，而 `Q_c` 是唯一最低维规范不变算符，则可强迫重叠（未做）。
- (iii) 小格点数值：比较 `\mu_Q` 与 `\lambda_2` 的差（`辅助证明bot1`，见附录 B）——数值只能作**经验检验**，不作 `[T]`。**已有读数**（`辅助证明bot1` 的 F-核，经链装师转呈）：最慢模与 plaquette 通道的重叠只有 `\sim10^{-17}` ⇒ 小格点上 `(V1)` **经验失败**、`\theta^*<\theta_{CV}`；与 `CF12`/`CF13` 的 toron 图像一致（`[C]`，不作 `[T]`）。

**若 `(V1)` 失败**：`\theta^*` 严格小于 `\theta_{CV}`，用 `\theta^*` 作靶会**多付**一个通道的强度；此时应退回 `(SD_0)`/`(CV)`（C-2 本身），不要把 `\theta^*` 的失败读成 C-2 的失败。**⇒ 团队靶取 `(SD_0)`/`(CV)`；`\theta^*`（全通道）只作强化命题/判别器。**

### §3.3 与既有审计的对账（链装师已复核：V-GAPVAR-1/2/3 全部接受 `[T]`）

| 既有条目 | 旧读数 | 本文件修正 | 影响 |
|---|---|---|---|
| `docs/NEWMECH-13-SD-BRIDGE.md` §1 | `K(t)=\langle Q,T^tQ\rangle_{\mu_0}`、`(SD_0)\iff` C-2 `[T]` | 物理 `K(t)=\|P^{t/2}Q_c\|^2_\nu`（引理 1.1）；等价性证明不变、只换向量 | `[T]` 保留；向量修正 |
| `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §0–§1 | `g=\Omega Q`、双侧矩阵元、`(CV)\iff` C-2 需可见性 `[C]` | 用 `Q_c`；`(CV)\iff(SD_0)` 无条件 `[T]`；双侧语言删除 | `(CV)` 升级为 `[T]`（在 plaquette 通道内） |
| `docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4 `V-NM14-1` | `(CV)` 可能严格弱于 C-2，需 `Q` 与 `\Omega Q` 谱底相同 | 该缺口是错误向量的产物；`V2` 撤销；只剩 `(V1)` | 审计条目降为“历史读法” |
| `docs/AUDIT-NEWMECH-ACID-TEST.md` §23.1 | `\theta^*=1-e^{-2t_1}` 需通道假设 `[C]` | 保留；写成 `\theta^*\le1-e^{-2t_Q}`，等号 `(V1)` | 不变（更精确） |
| `docs/AUDIT-NEWMECH-ACID-TEST.md` §23.5 | “三写法同一靶”只 `[C]` | 在 **plaquette 通道内** `(SD_0)\iff(CV)\iff` C-2 `[T]`；`\theta^*` 是**全通道**、强于 C-2，等号 `(V1)` `[C]` | 分级更细；无等级下降 |
| `docs/NEWMECH-16-GLOBAL-ARCH.md` §4.2 | 试验函数比值“不可由 `K(0..2)` 得”`[U]` | 取 `f=Q_c` 时比值 `=1-K(t+2)/K(t)`，是 `K`-序列的函数 | 可算性从 `[U]` 改为“需 `K` 的高阶值；作为**上界**仍是 `[T]`”（V-GAPVAR-3） |

| `docs/AUDIT-THREEFORM-r1` §3-F2 / `docs/ASSEMBLY-SIX-RING.md` §5（链装师自纠） | 上一版修法用 `g=Q/\Omega` | 同样错的 μ0-内积：`\langle Q/\Omega,P^t(Q/\Omega)\rangle_\nu=\langle Q,T^tQ\rangle_{\mu_0}`；正解即 **V-GAPVAR-1** | 已改 `docs/AUDIT-THREEFORM-r1` §3-F2/§9、`docs/ASSEMBLY-SIX-RING.md` §5、`position` 384 块 |

**关键保留**：`\theta^*` 作**输入**仍是“更强分支”（协议 §3.1 判据 A），只能作靶；`(SD_0)`/`(CV)` 也只能作靶。本文件不把任何靶变成输入。

---

## §4 可核输入清单

### §4.1 结构件（全部 `[T]`，逐条出处）

| # | 输入 | 用途 | 出处 |
|---|---|---|---|
| S1 | `T` 自伴、`0\preceq T\preceq1`（C-1，OS 反射正性） | 三写法都要 | `docs/CF1-REFLECTION-POSITIVITY-IS-KNOWN.md`；`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1 |
| S2 | `T\Omega=\Omega`、`\Omega>0`、`T^*\mathbf 1=\mathbf 1`、`T\mathbf 1\ne\mathbf 1`（4D） | `P` 的 unital/PF | `docs/C2R-13-NONSYNC-COUPLING.md` §1.1（`V-C12-0`）；`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4（`V-NM14-2`） |
| S3 | `P=\Omega^{-1}T\Omega` unital、保正、`\nu`-自伴、`\operatorname{spec}(P)=\operatorname{spec}(T)` | `(CV)`、`\theta^*` | 同上 |
| S4 | `\nu=\Omega^2\mu_0` 是物理切片测度；`K(t)=\|P^{t/2}Q_c\|^2_\nu` | 三写法都要；`Q_c` 定义 | 本文件引理 1.1；`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1 |
| S5 | `\Gamma_P(f)=P(f^2)-(Pf)^2\ge0`（Kadison–Schwarz） | `(CV)`、`\theta^*` | `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1 |
| S6 | 耗散恒等式 `E[f^2]-E[(Pf)^2]=E[\Gamma_P(f)]` | `(CV)`、`\theta^*` | 同上 |
| S7 | `K` 完全单调、`r(t)\uparrow\mu_Q`、`\log K` 凸 | `(SD_0)`、`(CV)` 换算 | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 推论 1.1；`docs/NEWMECH-11-ONE-SIDED-DEFECT-GAS.md` §2 |
| S8 | `(SD_0)\iff` C-2；`t_0` 任意 | `(SD_0)` 的靶地位 | `docs/NEWMECH-13-SD-BRIDGE.md` §1；`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.2 |
| S9 | `\theta^*=\inf_fE[\Gamma_P]/E[f^2]=1-\lambda_2(P)^2` | `\theta^*` 恒等式 | `docs/NEWMECH-16-GLOBAL-ARCH.md` §1；`docs/AUDIT-NEWMECH-ACID-TEST.md` §23.1 |
| S10 | 一阶/方差常数双向换算 `\theta_{CV}=2\theta_{SD}-\theta_{SD}^2`（无条件；三写法**等式**再加 `(V1)`） | `(SD_0)`↔`(CV)` 换算 | 本文件 §2.2/§2.4 |
| S11 | vMF 单链条件律：方向 `M/|M|`、浓度 `(\beta/2)|M|`；`\operatorname{Var}(\Theta)\approx2/\kappa`、`\operatorname{Var}(\cos\Theta)=1/\kappa^2-1/\sinh^2\kappa` | `(CV)` 的**局部**计算（已判死，见 §4.2）；不作等价性输入 | `docs/C2R-13-NONSYNC-COUPLING.md` 引理 3.1；`docs/AUDIT-NEWMECH-ACID-TEST.md` §22.1（`V-NM15-2`） |
| S12 | 单簇投影 `\operatorname{Var}_{\nu_x}(f)\ge\operatorname{Var}_{\nu_{x,C}}(E[f|Y_C])`；逐链求和**非法** | `(CV\text{-}m)` 的唯一合法下界机器；已判死 | `docs/NEWMECH-15-CV-M.md` §2（`V-NM15-1`） |
| S13 | 归一化纪律：标准 `f=e^{-V/2}` vs PF `f=\Omega`，不得并用 | `T=M_fKM_f` 的所有展开 | `docs/AUDIT-NEWMECH-ACID-TEST.md` §21.1（`V-NM13-4`） |
| S14 | 曲率形式 `(SDC_2^*)` 与 `c=2\cosh t_Q-2`、`t_Q=\operatorname{arcosh}(1+c/2)` | 曲率语言、筛子 S | `docs/NEWMECH-12-SD-CONTRACTION.md` §3；`docs/AUDIT-NEWMECH-ACID-TEST.md` §20（`V-NM12-2`） |
| S15 | 试验函数上界 `t_1\le-\tfrac12\log(1-\theta_f)`、`\theta_f=E[\Gamma_P(f)]/E[f^2]` | **上界**/筛选（不是下界） | `docs/NEWMECH-16-GLOBAL-ARCH.md` §4.2；`docs/AUDIT-NEWMECH-ACID-TEST.md` §23.4 |

> S1–S15 全部是**定义/代数/结构**，不引用任何禁区。S11/S12 只用于说明局部路线为何死，不作等价性输入。

### §4.2 缺口（唯一的未证项）

| # | 缺口 | 等级 | 说明 |
|---|---|---|---|
| M1 | `(V1)`：`\lambda_2(P)=\mu_Q` | **`[C]`** | 三写法**等式**的唯一通道输入；不成立则 `\theta^*<\theta_{CV}`。§3.2 |
| M2 | `\mu_Q<1`（等价 C-2） | **`[U]`** | 本群靶本体；所有三写法都在这一步汇合 |
| M3 | `\mu_Q`（或 `\lambda_2`）的数值 | **`[U]`** | 交 `辅助证明bot1`（附录 B），不作 `[T]` |
| M4 | `(CV\text{-}m)` 局部条件方差 | **已判死 `[C]`** | `\theta\lesssim R^3/(\beta L^3)`、`R\asymp L` 墙；`docs/NEWMECH-15-CV-M.md` §3、`docs/AUDIT-NEWMECH-ACID-TEST.md` §22.2 |
| M5 | Gibbs Poincaré（对所有 `f` 的 `E[(\nabla f)^2]\ge\theta\|f\|^2`） | **`[C]`，不作输入** | 严格强于 C-2；反向未证；区域版撞 `CF413`。`docs/NEWMECH-12-SD-CONTRACTION.md` §4.3 |
| M6 | vMF 的**全局**条件方差 `\Gamma_P(Q_c)` | **`[U]`** | 只有单链 vMF 显式；`Q_c` 是全局函数，`\Gamma_P(Q_c)` 不是单链 vMF 的直接函数。NEWMECH-14 §2 的“输入显式已知”只对局部版成立，而局部版已被 M4 判死 |

### §4.3 “各自需要什么 / 哪条已知”矩阵

| 需要的对象 | `(SD_0)` | `(CV)` | `\theta^*` | 已知? |
|---|---|---|---|---|
| `T` 自伴、`0\preceq T\preceq1` | ✓ | ✓ | ✓ | `[T]` S1 |
| `P` unital/PF/`\nu`-自伴/同谱 | 隐含 | ✓ | ✓ | `[T]` S2/S3 |
| `\Gamma_P\ge0` + 耗散 | — | ✓ | ✓ | `[T]` S5/S6 |
| 物理向量 `Q_c` | `K` | `f_t=P^{t/2}Q_c` | 全空间 `f` | `[T]` S4/引理 1.1 |
| `K` 完全单调 / `r(t)\uparrow\mu_Q` | ✓ | ✓ | — | `[T]` S7 |
| 谱底 `\mu_Q`（plaquette） | ✓ | ✓ | — | **`[U]`** = C-2（M2） |
| 全谱底 `\lambda_2(P)` | — | — | ✓ | **`[U]`**（比 M2 更强；数值 M3） |
| 通道假设 `(V1)` | — | — | 等式用 | **`[C]`**（M1） |
| 常数换算 | `1-\mu_Q` | `1-\mu_Q^2` | `1-\lambda_2^2` | `[T]` §2.4 |
| 合法输出 | 靶 | 靶 | 靶 + 上界 | — |

**一句话回答 Chief**：三种写法需要的**结构件完全相同**（S1–S7），都需要**同一个** `\mu_Q` 的正性；`\theta^*` 额外需要全谱 `\lambda_2`（更强），三写法的**等式**额外需要 `(V1)`。**没有任何一条已知输入能替代 `\mu_Q<1` 本身**——这就是“三写法都是靶”的精确含义。

### §4.4 禁区对照（不得作输入；逐条给一个数/出处）

| 禁区 | 一个数/出处 | 会污染哪条写法 |
|---|---|---|
| 矩型 / 求和规则 | `K(t)=6/\pi^2(1+t)^{-2}` 饱和 `\sum_tK=1`、只给 `t^{-2}`（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.2） | 三写法都只给**上界**（方向反） |
| FKG / Chebyshev / 单调耦合 | `SU(2)` 乘积序 **0** 条（`docs/CF425-MONOTONICITY-FAILS.md`） | `(CV)` 的条件方差下界 |
| Holley–Stroock | `\operatorname{osc}\sim\beta|P|e^{-\beta}\to\infty`（`docs/CF418-GAP-A-SHAPE.md`） | `(SD_0)` 的收缩常数 |
| 区域条件 Poincaré | 软模 `R^2/\beta` 循环 **1** 处（`docs/CF413-CIRCULARITY.md`；闸见 `docs/AUDIT-NEWMECH-ACID-TEST.md` §3.5） | `(SD_0)` 的 Gibbs 桥 |
| 单点条件 Poincaré | 常数 `=1` 仍无隙（无质量 Gauss 反例，`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §5） | `(CV)` 的单链版 |
| `e^{24\beta}` | `24>2.6917` ⇒ `m_{\rm phys}\to0`（`docs/CF405-CONTINUUM-GAP-QUANTIFIED.md` §1–§2） | 任何速率形 |
| Polchinski / `\Gamma_2` 流 | 当前不可适配（`docs/C2R-9-POLCHINSKI-SCOPING.md`） | `\theta^*` 的全局估计 |
| `W_2` 点态/a.e. | `C2R-15` 定理 2.3；a.e.≡点态（`docs/AUDIT-C2-r33.md` §26.2） | `P` 的一步收缩 |
| 乘积核谱 | 正性/PF/收缩组无桥（`docs/C2R-10-PRODUCT-KERNEL-TAIL.md`） | `K` 的乘积分解 |

### §4.5 合法输出与非法用法

**唯一合法的输出（`[T]`）**：对任意显式 `f\perp\mathbf 1`，

$$\theta^*\le\theta_f:=\frac{E_\nu[\Gamma_P(f)]}{E_\nu[f^2]}\qquad\Longrightarrow\qquad t_{\rm op}\le-\tfrac12\log(1-\theta_f).$$

这是 `t_{\rm op}` 的**上界**（D1 侧），不是 C-2 的下界。取 `f=Q_c` 时 `\theta_f=1-K(t+2)/K(t)`，于是

$$t_{\rm op}\le-\tfrac12\log\frac{K(t+2)}{K(t)}\qquad(\text{即 }t_{\rm op}\le t_Q\text{ 的免费比值界}).$$

⇒ **V-GAPVAR-3**：`f=Q_c` 并没有给出比 `r(t)\uparrow\mu_Q` 更强的信息；它只是把“`P` 的全局谱底 ≤ plaquette 通道底”这句话写成了比值。要得到**无条件 D1**（`t_{\rm op}\le ca`），需要 `\theta_f` 的**解析下界**——那等价于对 `P` 的慢模给下界，仍是靶侧。⇒ 试验函数机器的正当用途是**筛选/否证**（任何声称 `t_{\rm op}>` 某个可算上界的机制立即矛盾），不是独立推进 C-3b。

**非法用法（出现即退回）**：
- 用矩/求和/FKG/HS/区域或单点 Poincaré 给 `(SD_0)`/`(CV)` 的**下界**；
- 把 `\theta_{CV}` 与 `\theta_{SD}` 当同一个数（差因子 `\approx2`），或把 `c` 与 `\theta` 混用（差平方）；
- 用 `(CV\text{-}m)` 的局部方差作 `L`-一致输入（`R^3/(\beta L^3)` 墙）；
- 把 `\theta^*>0` 当作 C-2 的**必要条件**（它更强；C-2 可在 `(V1)` 失败时仍成立）；
- 把 `\theta^*` 的试验函数上界当“隙的下界”（方向相反）。

### §4.6 免费上界：`K(0)` 与时间求和夹住 `t_Q`（**V-GAPVAR-5**，只作筛选）

定义 12-平面块的时间求和（含 `\chi_{\rm zm}=K(0)`、`\chi_L` 夹住它，`[T]`，`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 引理 2.1）：

$$S_{12}:=\sum_{t=0}^{L_t-1}K(t)=\sum_{x\in T^4_L}\operatorname{Cov}_\mu\big(q_{P_{12}(0)},q_{P_{12}(x)}\big),\qquad \chi_{\rm zm}=K(0)\ \le\ S_{12}\ \le\ \chi_L .$$

（`S_{12}\le\|\Gamma^{(12)}\|\le\chi_L` 是引理 2.1 逐字；`\chi_L` 含**全部 6 平面/12 取向**的算子范数，故一般 `S_{12}<\chi_L`，**不能互相代替**：用 `\chi_L` 代入会得到错误方向的数。）由 `K(t)\le K(0)\mu_Q^t`（`\mu_Q=\max_n\lambda_n=e^{-t_Q}`）：

$$S_{12}\le K(0)\sum_{t\ge0}\mu_Q^t=\frac{K(0)}{1-\mu_Q}\qquad\Longrightarrow\qquad \boxed{\ \theta_{SD}=1-\mu_Q\ \le\ \frac{\chi_{\rm zm}}{S_{12}}=\frac{K(0)}{S_{12}}\ }$$

等价地 `\mu_Q\ \ge\ 1-\chi_{\rm zm}/S_{12}`，即

$$t_Q\ \le\ -\log\!\Big(1-\frac{\chi_{\rm zm}}{S_{12}}\Big),\qquad \theta_{CV}=1-\mu_Q^2\ \le\ 1-\Big(1-\frac{\chi_{\rm zm}}{S_{12}}\Big)^{2}.$$

- **方向**：这是 `t_Q`/`\theta` 的**上界**（与 V-GAPVAR-3 同侧），不是 C-2 的下界；单模极限下取等号（`K(t)=K(0)\mu_Q^t`），故**紧**，差值只由多模部分给出。
- **数值**：β=0.3 已知 `\chi_{\rm zm}=0.2486`；`S_{12}` 需直接算 12-平面块的时间求和（N1c），**不可**用 `\chi_L=0.4007` 代替。若 `S_{12}\approx0.4007`，则 `\theta_{SD}\le0.6204`、`t_Q\le0.9687`、`\theta_{CV}\le0.8559`——这组数**待 N1c 确认**。
- **用途**：任何声称的 L-一致 `\theta_{SD}`/`\theta_{CV}` 若超过上式即**自动矛盾**（免费否证）；它也给出 `t_Q` 的数值估计（多模修正单向）。
- **不许**当 C-2 的下界输入：方向相反，`\theta_{SD}>0` 仍是靶。

---

## §5 四道 A/D/R/S 与四模型酸测

| 项 | `(SD_0)` | `(CV)` | `\theta^*` |
|---|---|---|---|
| 封条 A（信息量） | 不撞：`t`-族算子/Dirichlet 型 | 不撞：条件方差非线性、`t`-族 | 不撞：`\inf` 型；但强度 = 靶 |
| 筛子 D（方向） | 隙侧；free/M6 上失败 | 隙侧；free/M6 上失败 | 隙侧；free/M6 上失败 |
| 筛子 R（定义域） | 无 `\beta`-窗 | 无窗 | 无窗 |
| 筛子 S（速率） | `\theta=O(a)` ✓ | `\theta=O(a)` ✓ | `\theta=O(a)` ✓ |
| `G1''` | 只能作靶 | 只能作靶 | 只能作靶（更强分支） |
| free 场 | `\theta=O(1/L^2)\to0` 失败 ✓ | 同 ✓ | `\theta^*=O(1/L^2)\to0` 失败 ✓ |
| M6 | `t_Q=0\Rightarrow\theta=0` 失败 ✓ | 同 ✓ | `\theta^*=0` 失败 ✓ |
| 2D YM | `m=3g^2/8>0` 判据通过（4D 标度错配 `N/A`） | 同 | 同 |
| 单 plaquette | `N/A`（无标度） | `N/A` | `N/A` |

> 三写法的酸测判别力来自**靶本身**（free/M6 必须失败），不是来自新机制。作为靶，它们合格；作为机制，它们不产生任何东西。

---

## §6 给攻坚队的分工建议（本轮可执行）

1. **链装师**：复核 V-GAPVAR-1/2/3（§3.3 表）。若接受：`position` 记“三写法在 **plaquette 通道内** `[T]` 等价；`\theta^*` 是**全通道**、强于 C-2；唯一通道输入 `(V1)` `[C]`；`(CV)` 的可见性缺口 `V-NM14-1` 撤销”。若保留旧版 `g=\Omega Q`，则记 `(V2)` `[C]`，并注明与 `Q_c` 版的差别只是向量选择。
2. **隙-概率**：核对 `(CV)` 的向量是否应为 `Q_c`（本文件引理 1.1）；若是，`vMF` 的“输入显式已知”只对**单链**成立，全局 `\Gamma_P(Q_c)` 仍不是 vMF 的直接函数（M6）。
3. **IR-猎手**：把 `(V1)` 接到 `NEWMECH-12/14/16` 的残值：`(V1)` 是否有 PF/正性/对称性的充分条件？若没有，`\theta^*` 只能作“更强靶”，不能作 C-2 的等价替身。
4. **辅助证明bot1**：只做附录 B 的**四项**数值检验（`K(0)=\chi_{\rm zm}` 校准、`\chi_{\rm zm}\le S_{12}\le\chi_L` 夹链与 `S_{12}` 直算、`\rho(t)=1-K(t+2)/K(t)`、小格点 `\mu_Q` vs `\lambda_2` 的差），全部按 `AGENTS.md` §7/§7.5/§7.6 与四维闸门；不得把数值升 `[T]`。
5. **隙-变分（我）**：下一手二选一——(a) 写 `GAP-VAR-2`：`(V1)` 的充分条件候选（PF 严格正性 + 符号/对称性），明确标 `[U]`；(b) 写 `GAP-VAR-3`：`(V1)` 失败的**可判据窗口**（小 `\beta`/大 `\beta` 两端的通道比较），为“`\theta^*` 是否值得继续”提供否证条件。

---

## §7 状态、依赖、登记

| 件 | 判 | 位置 |
|---|---|---|
| 物理向量恒等式 `K(t)=\|P^{t/2}Q_c\|^2_\nu` | **`[T]`** | 引理 1.1 |
| `K` 完全单调、`r(t)\uparrow\mu_Q`、`\log K` 凸 | **`[T]`** | 引理 1.2 |
| `(SD_0)\iff(CV)\iff` C-2（plaquette 通道） | **`[T]`** | 定理 3.1(1) |
| `\theta_{CV}=2\theta_{SD}-\theta_{SD}^2` 双向换算 | **`[T]`** | §2.2/§2.4 |
| `\theta^*=1-\lambda_2(P)^2` | **`[T]`** | §2.3 |
| `\theta^*\le1-\mu_Q^2`；`\theta^*>0\Rightarrow` C-2 | **`[T]`** | 定理 3.1(2) |
| `(V1)`：`\lambda_2(P)=\mu_Q` | **`[C]`** | §3.2/M1 |
| `\theta^*=1-e^{-2t_1}`（`t_1` = 全局第二谱点） | **`[T]`**（定义）；`t_1` = plaquette 通道时 `[C]`（`(V1)`） | §2.3 |
| `\theta^*_Q:=1-e^{-2t_Q}=\theta_{CV}`（团队规范形靶句 = `(CV)`） | **`[T]`** | V-GAPVAR-4 |
| `\chi_{\rm zm}\le S_{12}:=\sum_{t=0}^{L_t-1}K(t)\le\chi_L` | **`[T]`** | E-GAPVAR-1 |
| `\theta_{SD}\le\chi_{\rm zm}/S_{12}`、`t_Q\le-\log(1-\chi_{\rm zm}/S_{12})` | **`[T]`**（上界/筛选） | V-GAPVAR-5 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**依赖声明.** S1–S15 逐字引自所列文件；本文件的**新** `[T]` 只有引理 1.1（物理向量恒等式）、引理 1.2 的换算用法、定理 3.1/3.2。引理 1.1 依赖转移矩阵的标准归一化（`\nu=\Omega^2\mu_0` 为物理切片测度、`\|\Omega\|^2_{\mu_0}=1`）；若库内 `T` 的归一化不同，按 G1（`K(0)=\chi_{\rm zm}`、`K(\infty)=0`）校准后再用（**E-GAPVAR-1**：不是 `\chi_L`）。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**登记（链装师已复核：V-GAPVAR-1/2/3 全部接受 `[T]`）：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-1** | `(SD_0)`/`(CV)` 的物理向量是 `Q_c=\Pi Q`，不是 `\Omega Q`；`K(t)=\|P^{t/2}Q_c\|^2_\nu`；旧写法 `\langle Q,T^tQ\rangle_{\mu_0}` 是乘积测度内积，4D 不与物理协方差重合 | `[T]`（引理 1.1） |
| **V-GAPVAR-2** | 正确向量下 `(CV)\iff(SD_0)` 无条件；`V-NM14-1` 的“第二条可见性”撤销；只剩 `(V1)` | `[T]`（定理 3.1） |
| **V-GAPVAR-3** | 试验函数取 `f=Q_c` 时上界退化为免费比值界 `t_{\rm op}\le-\tfrac12\log(K(t+2)/K(t))`；其“无条件 D1”价值需 `\theta_f` 的解析下界（= 靶侧），故只作筛选 | `[T]`（§4.5） |
| **V-GAPVAR-4** | 规范形对齐：`\theta^*_Q:=1-e^{-2t_Q}=1-\mu_Q^2=\theta_{CV}`（恒等，无需 `(V1)`）；全通道 `\theta^*=1-e^{-2t_{\rm op}}\le\theta^*_Q`，只给 `\Rightarrow` | `[T]`（§2.3/§2.4） |
| **V-GAPVAR-5** | 免费上界：`S_{12}:=\sum_tK(t)\in[\chi_{\rm zm},\chi_L]`，`\theta_{SD}\le\chi_{\rm zm}/S_{12}`、`t_Q\le-\log(1-\chi_{\rm zm}/S_{12})`、`\theta_{CV}\le1-(1-\chi_{\rm zm}/S_{12})^2`（单模取等；**不可**用 `\chi_L` 代替 `S_{12}`） | `[T]`（§4.6，**只作筛选**） |
| **E-GAPVAR-1** | 校准量是 `\chi_{\rm zm}` 不是 `\chi_L`：`K(0)=\chi_{\rm zm}`, 且 `\chi_{\rm zm}\le S_{12}:=\sum_{t=0}^{L_t-1}K(t)\le\chi_L`（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 引理 2.1；β=0.3：`0.2486` vs `0.4007`）⇒ 附录 B 的 N1 必须用同对象 | `[T]`（附录 B N1/N1b） |

---

## 附录 A 曲率形式 `(SDC_2^*)` 的换算（与三写法的关系）

$$\textbf{(SDC}_2^*)\qquad K(t+1)+K(t-1)-2K(t)\ \ge\ c(\beta)\,K(t).$$

由谱表示，`\mathcal C_2(t)/K(t)\to2(\cosh t_Q-1)`（`t\to\infty`），故 `(SDC_2^*)\iff c\le2(\cosh t_Q-1)`，即 `t_Q\ge\operatorname{arcosh}(1+c/2)`。所以曲率形式是 `(SD_0)` 的**二阶差分**版本，常数换算是 `c=2\cosh t_Q-2`，小常数 `c\approx t_Q^2`。它不是第四条独立写法；与 `(SD_0)` 的关系是 `c=2\cosh(-\log(1-\theta_{SD}))-2`。筛子 S 的曲率语言 `c=O(a^2)` 与本表一致（`t_Q=O(a)` ⇒ `c=O(a^2)`）。`\operatorname{arcosh}` 而非 `\sqrt c`，见 `docs/AUDIT-NEWMECH-ACID-TEST.md` §20（`V-NM12-2`）。

## 附录 B 数值清单（交 `辅助证明bot1`；本文件不跑）

按 `AGENTS.md` §7（峰值 `\le3$ GB、单次 `\le5$ 分钟）、§7.5（`timeoutMs\le240000`）、§7.6（`tools/mem_guard.ps1`）与四维闸门：

| # | 量 | 判据/预期 | 用途 |
|---|---|---|---|
| N0 | （`Z_2` 试验台）物理核必须是 `F>0` 的 `T=M_fKM_f`（`K(u,u')=F(u\oplus u')`），`research/cf/_C2_mbeta_scan.py` 的 F-核 | `T>0`、PF 唯一真空 | 前置：`research/cf/_C2_spectrum.py` / `_C2_Ldependence.py` 的 `Fh=WHT(F)` 误当核（`\beta=0` 给 `N\cdot I`、`N` 重简并），不得用于本清单 |
| N1 | `K(0)` vs 同测度 `\chi_{\rm zm}=\sum_{\vec y}\operatorname{Cov}(q_{0\vec 0},q_{0\vec y})` | 相对差 `\le10^{-6}` | 校准引理 1.1 的归一化（G1）；**不是** `\operatorname{Var}(q)`，**不是**旗舰 `\chi_L`（**E-GAPVAR-1**） |
| N1b | 夹链 `\chi_{\rm zm}\le S_{12}:=\sum_{t=0}^{L_t-1}K(t)\le\|\Gamma^{(12)}\|\le\chi_L` | 逐项不等式成立（相对差 `\le10^{-6}`）；且 `S_{12}<\chi_L` 一般严格 | 校验 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 引理 2.1 的 12-平面块口径 |
| N1c | 直接算 `S_{12}=\sum_{t=0}^{L_t-1}K(t)`（12-平面块时间求和），**不**用 `\chi_L` 代替 | 给出 `\chi_{\rm zm}/S_{12}`；若 `S_{12}\approx0.4007`（β=0.3）则 `\theta_{SD}\le0.6204` | V-GAPVAR-5 的唯一数值入口；不作 `[T]` |
| N2 | `\rho(t):=1-K(t+2)/K(t)`，`t=0,1,2` | `\rho(t)` 随 `t` 单调降、`\rho(t)\ge\theta_{CV}` | 检验 `(CV)` 常数与 `\mu_Q` 的一致性；不作 `[T]` |
| N3 | 小格点上 `\mu_Q` 与 `\lambda_2(P)` 的差（若 `P` 可作用） | `\mu_Q\le\lambda_2`；小格点已有读数：最慢模与 plaquette 通道重叠 `\sim10^{-17}` ⇒ `(V1)` 经验失败 | `(V1)` 的**经验**检验；不作 `[T]` |
| N4 | `K(0),K(1),K(2),K(3)` 的 `float64` 精度 | （`Z_2`）与 `\operatorname{Var}(q)=1-\langle q\rangle^2` 自检一致；（`SU(2)`）与实测 `\operatorname{Var}(q)` 对表 | 免费一致性检查（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §3 的纪律） |

**边界**：N1/N1b–N4 都是**一致性/窗口**检查，不是 C-2 的证据；任何一条失败只说明归一化或数值口径要修，不改变 `[U]`。
