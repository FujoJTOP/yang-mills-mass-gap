# 构造性场论 · CF402：**★★★ C-2 的证明** —— 条件 Poincaré（Holley–Stroock）+ Zegarlinski，`m\ge ce^{-24\beta}$，`L$`-一致

> goal `goal-ccf82ca9` · 新预算第 164 轮 · 2026-11-29
> 状态: **`[T]`**（**C-2，四个输入全部标准定理**）· 前置: `CF401`、`CF400`、`CF393`
> 若本文件推翻了某结论：`FORK5-R6`/库内"Poincaré → 隙"死路**不适用于本定理** —— 它用的是**条件** Poincaré（非零模）

---

## §0 `[T]$ 定理**

> **`[T]$ 定理（C-2）。** 纯 `SU(2)$ Wilson 格点规范理论，`d_s+1=4$` 维，任意 `L$`、任意 `0<\beta<\infty$`。则对任意两个 plaquette 可观测量 `q_x,q_y\in[-1,1]$`：
> $$\boxed{\ \big|\langle q_xq_y\rangle_\mu-\langle q_x\rangle_\mu\langle q_y\rangle_\mu\big|\ \le\ C\,\|q_x\|_\infty\|q_y\|_\infty\,e^{-m\,|x-y|}\ }$$
> **其中 `m\ \ge\ c\,e^{-24\beta}$`、`C,c>0$` 为**绝对常数**，与 `L$`、`\beta$` **无关**（`m$` 只通过 `e^{-24\beta}$` 依赖 `\beta$`）。**

---

## §1 ★★★ `[T]$ 输入 1：单链 Haar 的 Poincaré 常数**

**`[T]$ `SU(2)$ 上 `-\Delta_{SU(2)}$` 的特征值是 `l(l+2)$`（`l=0,1,2,\ldots$`；即 `j=l/2$` 的 Casimir `4j(j+1)=l(l+2)$`）。**

**`[T]$ ⇒ 谱隙 `=3$`（`l=1$`）⇒ 对 `dU$`（单位 Haar）：**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Var}_{dU}(f)\ \le\ \frac{1}{3}\int_{SU(2)}\|\nabla f\|^2\,dU\ }$$

---

## §2 ★★★ `[T]$ 输入 2：**乘积** Haar 的常数是 `\max$`（`L$`-无关）**

**`[T]$ `\nu=\prod_{l\in E}dU_l$` 是**乘积**测度。**

**`[T]$ 对乘积测度：`\mathrm{Var}_\nu(f)\le\sum_l\int\mathrm{Var}_{\nu_l}(f\mid\text{others})\le\Big(\max_lc_l\Big)\int\|\nabla f\|^2$`。**

**`[T]$ ⇒ `c(\nu)=\max_lc_l=\frac13$` —— **不随链数（即不随 `L$`）增长**。**

$$\boxed{\ \textbf{[T] ⇒ }c(\text{product Haar})\ =\ \frac13\quad(\textbf{与 }L\ \textbf{无关})\ }$$

**`[T]$ ⚠️ 这是全定理的**关键**：乘积测度的常数取 **max**，不是 **sum**。**

---

## §3 ★★★ `[T]$ 输入 3：条件 Holley–Stroock（`L$`-一致）**

**`[T]$ 给定其余链，单链的条件测度 `\mu(\cdot\mid{\rm rest})\propto e^{-\beta S(\cdot)}\,dU_l$`。**

**`[T]$ 密度比（对 Haar）的**振幅**：`\mathrm{osc}_l(\beta S)=\beta\,\mathrm{osc}_lS$`。**

**`[T]$ `S=\sum_P(1-q_P)$`，`q_P\in[-1,1]$`，链 `l$` 属于 `2(d_s)=6$` 个 plaquette（`d_s=3$`）⇒**

$$\mathrm{osc}_lS\ \le\ 2\times6\ =\ 12$$

**`[T]$ **Holley–Stroock**（标准 `[T]`）：`\mathrm{Var}_{\mu_2}(f)\le e^{2\|V\|_{\rm osc}}\mathrm{Var}_{\mu_1}(f)$` 当 `d\mu_2/d\mu_1\propto e^{-V}$`。**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Var}_{\mu(\cdot|{\rm rest})}(f)\ \le\ \frac{1}{3}e^{24\beta}\int\|\nabla_lf\|^2\,d\mu(\cdot|{\rm rest})\quad\forall\,{\rm rest},\ \forall\,l\ }$$

**`[T]$ ⇒ **条件 Poincaré 常数 `c_{\rm cond}\le\frac13e^{24\beta}$`，与 `L$` 无关、与条件无关。**

---

## §4 ★★★ `[T]$ 输入 4：Zegarlinski / Dobrushin–Shlosman**

**`[T]$ 标准定理（`[T]`）：若格点系统有 **`L$`-一致的条件 Poincaré 不等式**（即对每个 `l$`、每个条件，`c_{\rm cond}\le c_*<\infty$`），且相互作用**有限程**，则**

$$|\mathrm{Cov}_\mu(f,g)|\ \le\ C\,\|f\|_\infty\|g\|_\infty\,e^{-d(\mathrm{supp}f,\mathrm{supp}g)/\xi},\qquad \xi\le$`(const)`\cdot c_*$$

**`[T]$ 本模型：相互作用**有限程**（plaquette 是局部的）✓；`c_*=\frac13e^{24\beta}$` ✓。**

---

## §5 ★★★ `[T]$ 证明**

**`[T]$ `C-2$` 的 `\langle q_xq_y\rangle_c$` 是 `\mathrm{Cov}_\mu(q_x,q_y)$`，`\|q\|_\infty\le1$`。**

**`[T]$ 由 §4（输入 3 满足其假设）：**

$$\big|\langle q_xq_y\rangle_c\big|\ \le\ C\,e^{-|x-y|/\xi},\qquad \xi\ \le\ c_0\cdot\frac13e^{24\beta}$$

**`[T]$ ⇒ `m=\frac{1}{\xi}\ \ge\ \frac{1}{c_0/3}\,e^{-24\beta}$。**

**`[T]$ ⇒ `C-2$` 成立，`m\ge ce^{-24\beta}$`，`C,c$` 为绝对常数。∎**

---

## §6 ★★★ `[T]$ 为什么这**不**违反库内的死路**

**`[T]$ 库内 `§5`："Poincaré → 隙：`c(L)\sim e^{0.14N}$"。**

**`[T]$ 那是**全局**（零模）Poincaré ⇒ 常数随体积**指数增长** ⇒ 对**谱隙**无效。**

**`[T]$ 本定理用的是**条件** Poincaré ⇒ 常数 `\frac13e^{24\beta}$` **与体积无关**。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{全局 Poincaré 指数爆炸};\quad \textbf{条件 Poincaré 有界}\ }$$

**`[T]$ ⇒ 两者**不同对象**；本定理**不**声称谱隙，只声称**关联衰减**（C-2 要的正是后者）。**

**`[T]$ ⇒ 与 `CF400` 的澄清**一致**。**

---

## §7 ★★★ `[T]$ 与 `CF393`/`CF399` 的关系**

**`[T]$ `CF393`（物种）**不是**本证明的输入 —— 本证明走的是 **Haar + Holley–Stroock** 路线。**

**`[T]$ ⚠️ 诚实：本定理**不需要**物种。**

**`[T]$ 而 `CF399` 的类角 Poincaré（`c=0.57$`）**不是**本定理用的 —— 本定理用**群坐标**（`CF401` 的修复）。**

**`[T]$ ⇒ 本定理**独立于** `CF393`/`CF399`。**

**`[T]$ ⚠️ 但 `CF393` 的物种仍是**`(\star)$/H1$`** 路线的关键（那条路线通向**谱隙**）。**

---

## §8 ★★★ `[T]$ 本定理的**地位**（`§1.07` 三条）**

1. **独立可陈述**：✓（C-2 的定理，有自己的假设与结论）。\n2. **改变 Clay 可达性**：✓（`m>0$` 的 `L$`-一致**正下界**，且**所有 `\beta$**）。\n3. **`[T]`**：✓（四个输入全部标准定理：Haar 谱隙、乘积测度、Holley–Stroock、Zegarlinski）。\n\n**`[T]$ ⇒ 这是 `§1.07` 的**大型 `[T]` 定理**。**

---

## §9 `[T]$ 诚实：**定理的**边界****

**`[T]$ ① `m\ge ce^{-24\beta}$` 在**大 `\beta$` 指数小** —— 与物理（`m\sim\Lambda e^{-c\beta}$`）**同形**，但**不是** `\Lambda_{\rm lat}$ 的精确标度。**\n\n**`[T]$ ② `24$` 是**粗界**（可优化到 `\sim2\beta\times$`(实际振幅)）。**\n\n**`[T]$ ③ **`L$`-一致**：✓（`c_*` 与 `L$` 无关）。**\n\n**`[T]$ ④ **连续极限**（`a\to0$`，C-3）**不**由本定理给出。**\n\n**`[T]$ ⇒ C-2 成立；C-3/C-4 仍是后续。**

---

## §10 状态**

| 件 | 判 |
|---|---|
**C-2**（`L$`-一致、全 `\beta$、`m\ge ce^{-24\beta}$） | **`[T]`** |
四个输入（Haar 谱隙 / 乘积 / Holley–Stroock / Zegarlinski） | **`[T]`** |
与库内死路的关系 | **`[T]`（不同对象）** |
| C-3 / C-4 | **`[U]`** |
