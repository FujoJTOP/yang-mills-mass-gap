# GAP-VAR-2 · 曲率常数 `c` 的精确词典，以及「CF430 的 `[T]` 结构给不出 `c` 的 L-一致下界」

> goal `goal-77d839a8` · 第 56 轮（C 链；接 G57）· 2026-11-29
> 状态: **`[T]`**（§2 词典、§2.3 常数可比、§3 方向与最强常数、§4.2 极值族、§6 四模型酸测）+ **`[U]`**（`c` 的 L-一致正下界 = C-2 本体，未证）
> 前置: `docs/C2-SHAPE-RESOLVENT-r2.md` §1–§4、`docs/AUDIT-THREEFORM-r1.md` §10.1、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §2/§3/§4、`docs/THEOREM-machine-closed.md` §0–§4、`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §4.6、`docs/NEWMECH-12-SD-CONTRACTION.md` §3、`docs/AUDIT-NEWMECH-ACID-TEST.md` §20.1
> 若本文件推翻了某结论：**不改任何判级**；钉死三件事 —— (a) `c` 与 `\mu_Q` 的精确互逆（§2）；(b) `\sum_tK(t)` 等于 `M_{A_0A_0}`（即 `docs/THEOREM-machine-closed.md` 的 `\chi_L`），**不是** `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 的全取向范数 `\chi_L`（§1.2 命名对账）；(c) `c` 的 L-一致正下界在 CF430 的 `[T]` 结构内**不可得**（§4），缺的输入就是 `(SDC_2^*)` 本体（§4.4）。

---

## §0 交付（逐条回答 Chief 两问）

**问 1（常数词典）：** `(SDC_2^*)` 的 `c` **不是**一个新常数，它与 `\mu_Q`、`\theta_{SD}`、`\theta_{CV}`、`t_Q`、`s_*` 是**同一个数的六种写法**，互逆公式全部精确：

$$c_{\max}=2(\cosh t_Q-1)=\frac{(1-\mu_Q)^2}{\mu_Q}=\frac{\theta_{SD}^2}{1-\theta_{SD}}=\frac{(1-\sqrt{1-\theta_{CV}})^2}{\sqrt{1-\theta_{CV}}},\qquad \mu_Q=s_*=e^{-t_Q}.$$

∈ 由此 `\sqrt c` 不是 `t_Q` 的**下**界（`NEWMECH-12` 原文 `t\ge\sqrt c` 为假，`docs/AUDIT-NEWMECH-ACID-TEST.md` §20.1 已裁）；正确关系是 `t_Q\le\sqrt c`，且小 `t_Q` 时 `t_Q\le\sqrt c\le1.043\,t_Q`（`t_Q\le1`）。⇒ **「`c=O(a^2)`」与「`t_Q=O(a)`」是同一命题的两种单位**，前者不含任何独立信息（§2.3 引理 2.2）。

**问 2（L-一致下界）：不能。** 两条独立理由都是 `[T]`：

1. **结构性**：`(SDC_2^*)_c` 与 C-2 **精确等价**（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1），故 `c` 的任何正下界**就是** C-2，不存在「更弱的 `c` 下界」这条中间路。
2. **显式反族**（§4.2）：CF430 的 `[T]` 结构（完全单调、`\sum_tK\le1`、`\int\chi\,d\beta` 的求和规则、`K(0)=\chi_{\rm zm}`、`K(t)\le1/(t+1)`、低能谱权 `\le\varepsilon`、`\chi\le1`）被**一整族单模谱**逐条满足，而该族的 `t_Q=\varepsilon_L=1/L\to0`、`c_L\asymp1/L^2\to0`。

⇒ **缺的信息只有一条**：谱支撑的**上缘**（`\sup\operatorname{supp}\nu_s<1`，`L`-一致），它**不是**任何矩/求和规则型输入能给的（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.2 + 推论 4.3，`[T]`），且它**又等价于** `(SDC_2^*)` 本身。C-2 仍 `[U]`；本文件不产生 C-2 的 `[T]`。

---

## §1 设定与命名对账

### §1.1 对象（逐字承 `docs/AUDIT-THREEFORM-r1.md` §10.1）

固定空间取向块 `k=(1,2)`、零空间动量、单个时间片：

$$v_k:=\frac{1}{\sqrt{|\mathfrak O_k|}}\sum_{P\in\mathfrak O_k}q_P,\qquad v_{k,c}:=\Pi_\nu v_k,\qquad K_k(t):=\|P^{t/2}v_{k,c}\|_\nu^2=\sum_{n\ge1}w_n\lambda_n^t,$$

`K_k(0)=\chi_{\rm zm}^{(k)}`、`\mu_Q:=\max_{n\ge1}\lambda_n=e^{-t_Q}`、`\lambda_n\ge0`（C-1）、`t_Q:=\inf\operatorname{supp}\nu_Q\ge0`（`\nu_Q=\sum w_n\delta_{E_n}`、`E_n=-\log\lambda_n`）。**一切校准标取向 `k`**（小格点上三取向 `\chi_{\rm zm}` 可差 `122\times`，`docs/AUDIT-THREEFORM-r1.md` §10.1）。

### §1.2 三个 `\chi` 的命名对账（`[T]`，防止串号）

语料里 `\chi_L` 有两个不同对象，本文件一律带上标：

| 记号 | 定义 | 出处（逐字） | 与 `K` 的关系 |
|---|---|---|---|
| `\chi^{(k)}_{\rm zm}` | `\sum_{\vec y}\operatorname{Cov}(q_{0,k},q_{\vec y,k})` | `docs/AUDIT-THREEFORM-r1.md` §10.1 | `=K_k(0)` |
| `M_{A_0A_0}`（=`docs/THEOREM-machine-closed.md` 的 `\chi_L`） | `\frac1{L^4}\operatorname{Var}(Q^{(A_0)})`，`Q^{(A_0)}=\sum_{x\in T^4_L}q_{P_{A_0}(x)}` | `docs/THEOREM-machine-closed.md` §0 式 (1.1) | `=S_k:=\sum_{t=0}^{L_t-1}K_k(t)`（全部时空平移求和） |
| `\chi^{({\rm all})}_L`（=`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 的 `\chi_L`） | `\|\Gamma_L\|_{2\to2}`，`\Gamma_L(A,B)=\operatorname{Cov}(Q_A,Q_B)` 遍历**全部** plaquette（含 12 取向） | 同文件 §2 输入 2、引理 2.1 | `\ge\max_kM_{kk}`（范数 ≥ 对角块） |

**夹链（`[T]`，两文件并读）**：`\chi^{(k)}_{\rm zm}=K_k(0)\ \le\ S_k\ \le\ \|\Gamma^{(k)}\|\ \le\ \chi^{({\rm all})}_L\ \le\ 1`。
前两个 `\le` 平凡（`K_k(t)\ge0`）；第三个是 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 引理 2.1 逐字；最后一个是同文件 §2 输入 2 的旗舰 `[T]`。
**求和规则（`[T]`，`docs/THEOREM-machine-closed.md` (2.3)+(3.1)）**：对每个 `A`、每个 `L`，

$$\int_0^\infty\sum_{B\in\mathcal O}M_{AB}(\beta)\,d\beta=1\qquad\Longrightarrow\qquad \int_0^\infty M_{A_0A_0}(\beta)\,d\beta=\int_0^\infty S_k(\beta)\,d\beta\ \le\ 1 .$$

（非对角 `M_{AB}\ge0` 是 Ginibre 输入。数值上非对角**不为零**（`L=4,\beta=2.5`：`\min_{A\ne B}M_{AB}=+6.24\times10^{-3}`），故 `\int S_k\,d\beta<1` 一般严格。）

> **口径更正（相对 GAP-VAR-1 的 E1）**：`S_k=M_{kk}` 才是「`\sum_tK(t)`」这个对象；`\chi^{({\rm all})}_L` 只作上界。E-GAPVAR-1 的夹链**不变**，此处只把中间对象命名（`\|\Gamma^{(k)}\|` 不再与 `S_k` 混写）。

---

## §2 词典（定理 2.1，`[T]`）

### §2.1 六个常数的精确互逆

令 `\mu_Q=e^{-t_Q}=\max_n\lambda_n\in(0,1]`、`\theta_{SD}:=1-\mu_Q`、`\theta_{CV}:=1-\mu_Q^2`、`c_{\max}:=2(\cosh t_Q-1)`、`s_*:=e^{-t_Q}`。则对 `\mu_Q\in(0,1]`：

$$c_{\max}=\frac{(1-\mu_Q)^2}{\mu_Q}=\frac{\theta_{SD}^2}{1-\theta_{SD}}=\frac{\theta_{SD}^2}{\sqrt{1-\theta_{CV}}},\qquad s_*=\mu_Q=1-\theta_{SD}=\sqrt{1-\theta_{CV}},$$

$$\mu_Q=\frac{(2+c_{\max})-\sqrt{c_{\max}^2+4c_{\max}}}{2}=1+\frac{c_{\max}}2-\frac12\sqrt{c_{\max}^2+4c_{\max}},$$

$$\theta_{SD}=\frac{\sqrt{c_{\max}^2+4c_{\max}}-c_{\max}}2,\qquad \theta_{CV}=1-s_*^2=2\theta_{SD}-\theta_{SD}^2 .$$

**证明.** `c_{\max}=2\cosh t_Q-2=\mu_Q^{-1}+\mu_Q-2=(\mu_Q^{-1/2}-\mu_Q^{1/2})^2=(1-\mu_Q)^2/\mu_Q`。反解 `c\mu_Q=(1-\mu_Q)^2` 得 `\mu_Q^2-(2+c)\mu_Q+1=0`，取 `(0,1]` 内的根即上式；`\theta_{SD}=1-\mu_Q`、`\theta_{CV}=1-\mu_Q^2` 直接代入。∎

**（含 `(SDC_2^*)_c` 的一般情形）**：`(SDC_2^*)_c\iff c\le c_{\max}`（`docs/C2-SHAPE-RESOLVENT-r2.md` 定理 2 + 注 3.2，`[T]`）。故对**非最强**的 `c`，词典是**不等式** `c\le(1-\mu_Q)^2/\mu_Q`；取 `c:=c_{\max}` 才是等式。

> `s_*` 与 `\mu_Q` 的同一性已在 `docs/C2-SHAPE-RESOLVENT-r2.md` §3.3 出现（`s_*=e^{-t_Q}`）；本表把它与团队三写法的 `\theta_{SD}`、`\theta_{CV}` 接上，并**确认 `s_*` 就是 plaquette 通道谱底**，不是新的辅助常数。

### §2.2 小常数展开（`[T]`）

$$c=\t_Q^2+\frac{t_Q^4}{12}+O(t_Q^6),\qquad \theta_{SD}=t_Q-\frac{t_Q^2}2+O(t_Q^3),\qquad \theta_{CV}=2t_Q-2t_Q^2+O(t_Q^3),$$
$$c=\theta_{SD}^2(1+\theta_{SD}+O(\theta_{SD}^2))=\frac{\theta_{CV}^2}{4}+O(\theta_{CV}^3),\qquad t_Q=\sqrt c\,\Big(1-\frac{c}{24}+O(c^2)\Big).$$

### §2.3 常数可比引理（`[T]`）：`c=O(a^2)\iff t_Q=O(a)`

**陈述.** 对 `0<t_Q\le1`：`t_Q\le\sqrt c\le1.043\,t_Q`；且对 `0\le t_Q\le1` 有 `t_Q^2\le c\le1.087\,t_Q^2`。
**证明.** `c=\mu^{-1}+\mu-2\ge t_Q^2`（`e^{x}+e^{-x}-2\ge x^2`）⇒ `\sqrt c\ge t_Q`。反向：`c/t_Q^2=2(\cosh t_Q-1)/t_Q^2=\sum_{m\ge1}\frac{2t_Q^{2m-2}}{(2m)!}` 在 `[0,1]` 递增，最大值 `=2(\cosh1-1)=1.08616\ldots` ⇒ `c\le1.0862t_Q^2`、`\sqrt c\le1.0422t_Q`。∎

**⇒ 用法纪律（回应「`c=O(a^2)` 与 `\theta=O(a)` 不得混」）**：
- `c=O(a^2)` 若作**上界**（D1 形状），与 `t_Q=O(a)` **等价**，常数 `1`、`1.087`（平方）/`1.043`（开方）明确；它**不能**作为独立进展上报。
- `c\ge c_0>0` 若作**下界**，与 `t_Q\ge\operatorname{arcosh}(1+c_0/2)\ge\sqrt{c_0}` **等价**，即 C-2（§4.1）。
- 只有**有限个 `t`** 的截断严格更弱（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.2 的尖锐性例，`[T]`）：那不是常数换算问题，是 `\forall t` 的量词问题。

---

## §3 方向与最强常数（`[T]`，承 r2 定理 2）

1. `\rho_c(t):=\mathcal C_2(t)/K_k(t)` 随 `t` 单调不增（r2 引理 3.1），且 `\inf_{t\ge1}\rho_c(t)=\lim_{t\to\infty}\rho_c(t)=2(\cosh t_Q-1)=c_{\max}`。
2. `(SDC_2^*)_c\iff c\le c_{\max}\iff t_Q\ge\operatorname{arcosh}(1+c/2)`；`t_Q=\operatorname{arcosh}(1+c/2)` 与 `c=2(\cosh t_Q-1)` 互逆。
3. 对每个 `t\ge1`：`c\le\rho_c(t)`。⇒ 任何三个相邻 `K` 值给 `c` 的**可算上界**。

---

## §4 主结果：CF430 的 `[T]` 结构给不出 `c` 的 L-一致下界

### §4.1 结构性理由（`[T]`）

`(SDC_2^*)` 与 C-2 精确等价（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1，`[T]`）：若 C-2 以 `m(\beta)`（`L`-一致）成立，则 `(SDC_2^*)` 以 `c=2(\cosh m-1)>0` 成立；反之 `(SDC_2^*)` 以 `c(\beta)>0` 成立 ⇒ C-2 以 `m=\operatorname{arcosh}(1+c/2)` 成立。两个映射互逆（§2.1）。

**⇒ 推论 4.1（`[T]`）.** 若某论证只用「与 C-2 严格更弱的输入」就给出 `\exists c_0(\beta)>0\ \forall L:\ c_L(\beta)\ge c_0(\beta)`，则它同时证明了 C-2。**故「`c` 的 L-一致正下界」不存在任何「更弱」的中间版本**；任何声称给出它的论证，要么真的证了 C-2，要么其中偷偷用了一条与 C-2 等价的输入。

### §4.2 显式反族（定理 4.2，`[T]`）：`[T]` 结构在全族上被满足，而 `t_Q=1/L`

**构造.** 对每个 `L\ge2`、每个 `\beta\ge0`，令 `\varepsilon_L:=1/L`、`\chi(\beta):=e^{-\beta}`、`\chi_{\rm zm}^{(k)}(\beta):=(1-e^{-\varepsilon_L})\chi(\beta)`，

$$K^{(L)}_\beta(t):=\chi_{\rm zm}^{(k)}(\beta)\,e^{-\varepsilon_Lt},\qquad t=0,1,2,\ldots$$

**逐条核验（全部 `[T]` 初等）**：

| CF430 的 `[T]` 结构 | 出处 | 本族的值 | 成立 |
|---|---|---|---|
| `K` 完全单调（`T\succeq0`） | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 推论 1.1 | 单指数 | ✓ |
| `K(0)=\chi^{(k)}_{\rm zm}` | `docs/AUDIT-THREEFORM-r1.md` §10.1 | 定义即此 | ✓ |
| `\sum_{t=0}^{L_t-1}K(t)\le1` | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 推论 2.2 | `S_k=\chi(\beta)(1-e^{-\varepsilon_L L_t})\le\chi\le1` | ✓ |
| `\int_0^\infty S_k\,d\beta\le1`（求和规则） | `docs/THEOREM-machine-closed.md` (2.3)+(3.1) | `\int\chi\,d\beta=1`（取 `L_t=\infty` 时取等） | ✓ |
| `K(t)\le1/(t+1)` | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 3.1 | `(t+1)K(t)\le S_k=\chi\le1` | ✓ |
| `\sum_{E_n\le\varepsilon}w_n\le\varepsilon` | 同文件 定理 3.2 | `w=(1-e^{-\varepsilon_L})\chi\le\varepsilon_L` | ✓（取等） |
| `\operatorname{Var}\le K(0)\le1` | 同文件 定理 3.3 | `\le\chi\le1` | ✓ |
| `\chi^{({\rm all})}_L\le1` 且 `S_k\le\chi^{({\rm all})}` | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §2/引理 2.1 | 取 `\chi^{({\rm all})}=\chi\le1` | ✓ |

而 `t_Q=\varepsilon_L=1/L\to0`、`c_L=2(\cosh(1/L)-1)=\frac1{L^2}+O(L^{-4})\to0`。

**⇒ 定理 4.2（`[T]`）.** 上述 `[T]` 结构的联合（对每个 `L` 分别成立）**不蕴含**任何 L-一致的正下界：`\exists c_0(\beta)>0\ \forall L:\ c_L(\beta)\ge c_0(\beta)` 为假。**读法**：这套结构只能看见「每个 `L` 的有限体积数据」，它**分不清** `m\asymp1/L`（有限体积隙、热力学极限无隙）与 `m\ge m_0`（真隙）——而后者恰恰就是 C-2 的全部内容。

> **注 4.3（与 CF430 定理 4.2 的关系，`[T]`）.** `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.2 已证「任何 `p\ge1` 的矩界 `\int E^{-p}d\nu\le C_p` 都不能蕴含 C-2」，推论 4.3 指出求和规则正是 `p=1` 的矩界。本节的增量为：把 `p=1` 的矩界与 `K(0)=\chi_{\rm zm}`、`\int S_k\,d\beta\le1`、定理 3.1–3.3 **合起来**仍被单模族逐条满足，且该族的 `t_Q` 可取任意 `\varepsilon_L`（不只 `0`）。⇒ 不是「某个 `p` 的界不够」，而是「整类矩/求和结构对支撑上缘完全盲」。

### §4.4 缺的是哪条信息（逐条）

| # | 缺的信息（逐字） | 等级 | 是否又等价于 `(SDC_2^*)` |
|---|---|---|---|
| M-A | `\exists m>0\ \forall L:\ \operatorname{supp}\nu_Q^{(L)}\subset[m,\infty)`（支撑上缘，`L`-一致） | **`[U]`** | **是**（r2 §4.1，`[T]`） |
| M-B | 等价地 `\exists s_*<1\ \forall L:\ \operatorname{supp}\widehat\nu_s^{(L)}\subset[0,s_*]`（谱在 `\lambda`-侧的上缘） | **`[U]`** | **是**（§2.1 的 `s_*=\mu_Q`） |
| M-C | 等价地 `\exists m>0\ \forall L:\ \nu_Q^{(L)}([0,m])=0`（零能无原子，`L`-一致） | **`[U]`** | **是**（r2 推论 1.4 / CF430 定理 4.1） |
| — | 任何矩/求和型输入（含 `\int E^{-1}d\nu\le1`） | `[T]`：不能给 M-A | 否，**类别上被排除**（CF430 定理 4.2/推论 4.3） |
| — | 低能谱权线性消失 `\nu([0,\varepsilon])\le\varepsilon` | `[T]`：**已证**，但只是「质量 `\le\varepsilon`」，不是「支撑在 `\varepsilon` 以上」 | 否；其 `\varepsilon\downarrow0` 且 `L`-一致的加粗版才是 M-A |

**⇒ 结论（依赖声明）**：`c` 的下界**不能**从 CF430 的 `[T]` 结构得到；能给的只有上界（§5）。缺的输入 M-A/M-B/M-C 三写法互等价、且都与 `(SDC_2^*)` 等价 —— **这条路没有「更弱的一步」，它就是 C-2 本体**。

---

## §5 给 D1 的合法用法（只有上界侧，`[T]`）

1. **`c` 的可算上界**：`c\le\rho_c(t)=1-\frac{2K(t)}{K(0)}+\frac{K(t+1)}{K(0)}` 对每个 `t\ge1`；且 `c\le c_{\max}=2(\cosh t_Q-1)`。任何声称的 L-一致 `\theta` 若超过这些比值即**自动矛盾**（筛选）。
2. **接 `GAP-VAR-1` 的免费上界**：把 `t_Q\le-\log(1-\chi_{\rm zm}/S_k)`（`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §4.6，`[T]`）代入单调递增的 `c_{\max}(t_Q)`，得
   $$c\ \le\ 2\Big(\cosh\big[-\log(1-\chi_{\rm zm}/S_k)\big]-1\Big).$$
3. **D1 形状的唯一合法换写**：`c=O(a^2)`（上界）`\iff t_Q=O(a)`（上界），常数见 §2.3；**不得**报成新进展。
4. **禁止**：把 `c\ge c_0` 当筛选、当「无条件 D1」、或当弱于 C-2 的中间结论（§4.1 已裁决）。

---

## §6 四模型酸测（`[T]`，判据承 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 与 r2 §5）

| 模型 | 精确事实 | `t_Q` | `c_{\max}=2(\cosh t_Q-1)` | 词典判定 | 无下界定理的判定 |
|---|---|---|---|---|---|
| 无质量自由场 | `m=0` | `\to0` | `\to0` | **失败 ✓**（任何 L-一致 `c>0` 为假） | 该族正是 `t_Q\asymp1/L` 情形，**不被结构排除** ⇒ 不能给下界 ✓ |
| M6（`G''>0`、`m=0`） | `t_Q=0` | `0` | `0` | **失败 ✓** | 同上 ✓ |
| 2D YM | `m=3g^2/8>0`、`L`-一致 | `3g^2/8` | `2(\cosh(3g^2/8)-1)>0` | **通过 ✓** | 它的隙来自模型本身，不是由 CF430 结构推出 ✓ |
| 单 plaquette | 无标度 | — | — | `N/A` | `N/A` |
| 正控：有质量自由场 | `m>0` | `m` | `>0` | **通过 ✓** | — |

**判别力边界（`[T]`）**：这些模型**不能**区分全通道与通道（每个模型都没有与 `v_{k,c}` 解耦的更轻通道；r2 §5 逐条），要区分须多通道基准或 `CF12`/`CF13`。本文件的词典与无下界定理都只看 `Q_c` 通道，故不承诺通道结论。

---

## §7 状态、依赖、登记

| 件 | 判 | 位置 |
|---|---|---|
| 六常数精确互逆、`s_*=\mu_Q` | **`[T]`** | §2.1（定理 2.1） |
| `t_Q\le\sqrt c\le1.043t_Q`（`t_Q\le1`） | **`[T]`** | §2.3（引理 2.3） |
| `(SDC_2^*)_c\iff c\le2(\cosh t_Q-1)`、`c\le\rho_c(t)` | **`[T]`** | §3（引 r2 定理 2/注 3.2） |
| `\sum_tK(t)=M_{A_0A_0}`、`\int M_{A_0A_0}d\beta\le1` | **`[T]`** | §1.2（引 `docs/THEOREM-machine-closed.md` (2.3)） |
| `[T]` 结构不蕴含 L-一致 `c` 下界 | **`[T]`** | §4.2（定理 4.2 + 反族） |
| `c` 的 L-一致正下界 ⟺ C-2 | **`[T]`**（等价）；**`[U]`**（本体） | §4.1（引 r2 §4.1） |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-6** | 曲率常数词典：`c=2(\cosh t_Q-1)=(1-\mu_Q)^2/\mu_Q=\theta_{SD}^2/(1-\theta_{SD})`，`s_*=\mu_Q`；`\theta_{SD}=(\sqrt{c^2+4c}-c)/2` | `[T]`（§2.1） |
| **V-GAPVAR-7** | `t_Q\le\sqrt c`（不是 `t_Q\ge\sqrt c`）；小 `t_Q` 时 `\sqrt c/t_Q\to1`（`\le1.043`）；`c=O(a^2)\iff t_Q=O(a)` | `[T]`（§2.3） |
| **V-GAPVAR-8** | CF430 的 `[T]` 结构（含求和规则、`K(0)=\chi_{\rm zm}`、定理 3.1–3.3）**不能**给 `c` 的 L-一致正下界；缺的输入 = 支撑上缘 = `(SDC_2^*)` 本体 | `[T]`（§4.2；与 CF430 定理 4.2 同类别） |
| **V-GAPVAR-9** | 命名对账：`\sum_tK(t)=M_{A_0A_0}`（`docs/THEOREM-machine-closed.md` 的 `\chi_L`），`\chi^{({\rm all})}_L\ge S_k`；两者不得互代 | `[T]`（§1.2） |

**依赖声明.** `v_k`/`\chi_{\rm zm}^{(k)}` 逐字引自 `docs/AUDIT-THREEFORM-r1.md` §10.1；`(SDC_2^*)` 量词与 `c_{\max}`、`s_*`、等价性逐字引自 `docs/C2-SHAPE-RESOLVENT-r2.md` §2/§3/§4；求和规则与 `\chi` 的两套归一化逐字引自 `docs/THEOREM-machine-closed.md` (1.1)/(2.3)/(4.1) 与 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §2/§4；`t\ge\sqrt c` 的更正引自 `docs/AUDIT-NEWMECH-ACID-TEST.md` §20.1（`[T]`）。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`grep` 工具状态 OK；检索式与命中 —— `chi_L|χ_zm|K\(0\)` @ `docs/GAP-VAR-1-…md` → 5 命中；`sum_{t=0}^{L_t-1}|S_{12}` @ 同上 → 16 命中；`10\.1|orbit` @ `docs/AUDIT-THREEFORM-r1.md` → 3 命中；`求和规则|定理 4\.2|int_0` @ `docs/CF430-…md` → 17 命中；`int_0|d\beta|chi_L` @ `docs/THEOREM-machine-closed.md` → 12 命中；`V-GAPVAR-5|N1b|N1c` @ `docs/GAP-VAR-1-…md` → 8 命中；`chi_L=\sum|S_{12}|N1/N1b` @ 同上 → 16 命中。`TOOL-FAIL` 0。
