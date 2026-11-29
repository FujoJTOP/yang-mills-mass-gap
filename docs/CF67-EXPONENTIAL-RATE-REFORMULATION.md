# 构造性场论 · CF67：**`CF66$` 的直接估计差 `e^{186\beta}$`** —— 靶的形式对，但量化上不可行

> goal `goal-ccf82ca9` · 第 87 轮 · 2026-11-29
> 状态: `[T]`（**定量否定 + 修正靶**）· 前置: `CF66`
> 若本文件推翻了某结论：**修正 `CF66$ §1 的靶（"有界"改为"指数增长界"）**

---

## §1 `[T]$ 直接估计

**`[T]$ `\langle\psi,K^{-2}\psi\rangle\le\|\psi\|^2/\lambda_{\min}(K)^2$`。**

**`[T]$ `\|\psi\|^2=\langle q\,M_f^{-2}q\rangle_0=\big\langle q_P^2\,e^{\beta\mathcal S}\big\rangle_0$`（`\langle\cdot\rangle_0$` = Haar）。**

**`[T]$ `\mathcal S$` 的最大值 `=2\cdot6L^4=12L^4$`（每个 plaquette `1-q_P\le2$`）。**

**`[T]$ ⇒ `\|\psi\|^2\sim e^{12\beta L^4}$`。**

**`[T]$ `\lambda_{\min}(K)$`：`K[U,V]\ge e^{-2\beta n_{\rm tp}}$`（被积函数的下界），`n_{\rm tp}$` = 时间 plaquette 数。**

**`[T]$ ⇒ `\lambda_{\min}(K)$` **没有**从逐元下界得到的有用界。**

---

## §2 `[T]$ 与真值的差

**`[T]$ 真值：`m^2=\chi_L/\langle q,T^{-2}q\rangle$`。**

**`[T]$ `SU(2)$` 的 `m^2\sim e^{-5.3834\beta}$`（`2\cdot2.6917$`），`\chi_L\le1$`。**

**`[T]$ ⇒ `\langle q,T^{-2}q\rangle=\chi_L/m^2\sim e^{+5.3834\beta}$`。**

**`[T]$ 而直接估计给 `\sim e^{12\beta L^4}$`。**

**`[T]$ `L=2$`：`12\cdot16=192$` ⇒ 差 `e^{(192-5.38)\beta}=e^{186.6\beta}$`。**

$$\boxed{\ \textbf{⇒ 直接估计比真值大 }e^{186\beta}\ \textbf{（}L=2\textbf{）}\ }$$

**`[T]$ ⇒ 需要 `e^{186\beta}$` 量级的**抵消** ⇒ 该路线定量上不可行。**

---

## §3 `[T]$ 但靶的形式被修正了

**`[T]$ `CF66$ §1 隐含"`\langle q,T^{-2}q\rangle$` 有界"。**

**`[T]$ 实际上它**必然**以 `e^{5.38\beta}$` 增长（若 `m^2\sim e^{-5.38\beta}$`）。**

**`[T]$ ⇒ 正确的靶是：**

$$\langle q,T^{-2}q\rangle\ \le\ C\,e^{5.3834\beta}\qquad(L\ \text{一致})$$

**`[T]$ 即：`\langle q,T^{-2}q\rangle$` 的 `\beta$`-增长率**不超过** `2/(8b_0)\cdot2=5.3834$`。**

**`[T]$ ⇒ 这是一个**增长率匹配**问题，不是有界性问题。**

---

## §4 `[T]$ 这把问题写成了什么

**`[T]$ 设 `\langle q,T^{-2}q\rangle\sim e^{c\beta}$`。**

**`[T]$ `m^2=\chi/e^{c\beta}$` ⇒ `m\sim e^{-c\beta/2}$`。**

**`[T]$ `(I3f)$` 要 `m\sim e^{-2.6917\beta}$` ⇒ **要 `c=5.3834$` 精确**。**

$$\boxed{\ \textbf{⇒ (I3f)}\ \Longleftrightarrow\ \lim_{\beta\to\infty}\frac{\ln\langle q,T^{-2}q\rangle}{\beta}=5.3834\quad(L\ \textbf{-一致})\ }$$

**`[T]$ 这是 `(I3f)$` 的一个**新的等价形式**，且它是 `T^{-1}$` 型（过 `CF65$` 的判别准则）。**

**`[T]$ 而 `FORK5-CF5` 的 `\ln K\approx\beta\sum_x\sqrt{W^2+V^2}$` 与 `M_f$` 的 `\beta\mathcal S$` 结构 ⇒ `c$` 可以从**两者的谱**读。**

**`[U]$ 未做。**

---

## §5 `[T]$ 为什么这个形式更有希望

**`[T]$ `c$` 是一个**指数率**，而 `CF5$` 已给出 `\ln K$` 的指数率 `\beta\sum_x\sqrt{W^2+V^2}$`（实测 `23.8$` vs 解析 `24$`，`(2,2,2)$`）。**

**`[T]$ `M_f^2$` 的指数率是 `\beta\mathcal S$`。**

**`[T]$ ⇒ `T^{-2}=M_f^{-1}K^{-2}M_f^{-1}$` 的指数率 = （`-\mathcal S$` 的率）+（`-2\ln K$` 的率）。**

**`[T]$ 而 `\mathcal S$` 与 `\ln K$` 的率都可以从 `FORK5-CF5` 的显式形式读。**

**`[T]$ ⇒ `c$` 是一个**可以直接算的代数组合**，不需要逆算子。**

**`[U]$ 未算。**

---

## §6 状态

| 件 | 判 |
|---|---|
**直接估计差 `e^{186\beta}$`（`L=2$`）** | **`[T]`** |
**靶应为 `\langle q,T^{-2}q\rangle\le Ce^{5.3834\beta}$** | **`[T]`** |
**`(I3f)\iff\lim\frac{\ln\langle q,T^{-2}q\rangle}{\beta}=5.3834$（`L$`-一致）** | **`[T]`** |
**`c$` 可从 `\mathcal S$` 与 `\ln K$` 的率读** | **`[T]`（主张）** |
**`c$` 的实际值** | **`[U]`** |
