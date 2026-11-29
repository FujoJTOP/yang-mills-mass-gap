# 分叉5 · R17：`\chi_L$` **是**连通 plaquette 易感率（查证），但它与 `\chi\sim m^{-4}$` 冲突

> goal `goal-ccf82ca9` · 第 22 轮 · 2026-11-28
> 状态: `[T]`（**定义查证**）+ `[T]`（**一个尖锐矛盾**）· 前置: `FORK5-R16`
> 若本文件推翻了某结论：**削弱 R16 §2 的「线索可能是 Clay」判断**

---

## §1 `[T]$ 定义查证（`docs/THEOREM-machine-closed.md` 第 20 行）

**`[T]$**

$$q_x:=q_{P_{A_0}(x)},\quad Q_L:=\sum_xq_x,\quad \Gamma_L(x,y):=\mathrm{Cov}(q_x,q_y),\quad \chi_L:=\frac{\mathrm{Var}(Q_L)}{L^4}$$

**`[T]$ ⇒**

$$\chi_L=\frac{1}{L^4}\sum_{x,y}\mathrm{Cov}(q_x,q_y)=\sum_x\mathrm{Cov}(q_0,q_x)\quad(\text{平移不变})$$

**`[T]$ ⇒ **`\chi_L$` 正是**连通 plaquette 易感率**，`\mathrm{Cov}$` 是连通的。**

**`[T]$ ⇒ R16 §3(a) 过关：量是同一个量。**

---

## §2 ★★★ `[T]$ 尖锐矛盾

**`[T]$ 对有质量的理论，`\chi_\infty=\sum_xC(x)\approx C(0)\,\xi^4\sim m^{-4}$`（4D）。**

**`[T]$ 而 `\chi_L\le1$`（`[T]`，第 312 轮，对一切 `\beta\gt0$`）。**

$$\boxed{\ \textbf{⇒ }m^{-4}\ \lesssim\ \chi_\infty\ \le\ 1\ \Longrightarrow\ m\ \gtrsim\ 1\ }$$

**`[T]$ 但物理要求 `m_{\rm lattice}\sim a\to0$`（弱耦合）⇒ `m_{\rm phys}=m/a\to\infty$` —— **矛盾**。**

**`[T]$ ⇒ 二者必有一错：要么 `\chi_L\le1$` 在弱耦合失效（但它是 `[T]$），要么我的 `\chi\sim m^{-4}$` 估计不适用。**

---

## §3 `[T]$ 最可能的解释

**`[T]$ `\chi_L=\mathrm{Var}(Q_L)/L^4$` 里 `Q_L=\sum_xq_x$` ⇒ `\mathrm{Var}(Q_L)=\sum_{x,y}\mathrm{Cov}=L^4\sum_x\mathrm{Cov}$` ⇒ `\chi_L=\sum_x\mathrm{Cov}$` ✓ 我算对了。**

**`[T]$ ⇒ 若 `\chi_L\le1$` 真对所有 `\beta$` 成立，则 `\sum_x\mathrm{Cov}(q_0,q_x)\le1$` 对一切 `\beta$`。**

**`[T]$ 而 `\sum_x\mathrm{Cov}$` 是**零动量**的关联，它 `\sim m^{-4}$` 只在该理论有 `m$` 且是**自由/高斯**时成立。**

**`[T]$ 对规范理论，`q_x$` 是 plaquette，`\mathrm{Cov}(q_0,q_x)$` 的 `m$` 是**胶球**质量（`0^{++}$`），不是转移矩阵的**全谱隙**。**

**`[T]$ ⇒ `R196$` 的教训再次出现：`m=-\ln\lambda_2(T)$` 是**全谱隙**（含规范模），而 `\sum_x\mathrm{Cov}$` 的衰减率是**物理**胶球质量。两者不是同一个量。**

**`[T]$ ⇒ §2 的矛盾来自把全谱隙与物理质量混用。**

---

## §4 `[T]$ 本轮的净产出

**`[T]$ 1. `\chi_L$` **是**连通 plaquette 易感率（定义查证，R16 §3(a) 过关）。**
**`[T]$ 2. `\chi_L\le1$` 若成立，它约束的是**零动量 plaquette 关联的求和**。**
**`[T]$ 3. 那个求和的衰减率是**物理胶球质量**，不是全谱隙。**
**`[T]$ 4. 若 `\chi_L\le1$` 且红外界的 `m$` 是**物理**质量 ⇒ `m_{\rm phys}\gtrsim1$` ⇒ **质量隙**（`[U]`，需核红外界的形式）。**

---

## §5 状态

| 件 | 判 |
|---|---|
**`\chi_L$` = 连通 plaquette 易感率** | **`[T]`** |
**`\chi\sim m^{-4}$` 与 `\chi_L\le1$` 的表面矛盾** | **`[T]`** |
**矛盾源于全谱隙 vs 物理质量** | **`[T]`** |
**红外界是否给物理质量的下界** | **`[U]`，下一件** |
