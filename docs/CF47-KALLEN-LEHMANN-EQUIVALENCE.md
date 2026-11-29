# 构造性场论 · CF47：**Källén–Lehmann 表述下的等价性** —— `m\gt0$` 就是「`d\mu$` 在 `\lambda=0$` 无原子」

> goal `goal-ccf82ca9` · 第 92 轮 · 2026-11-28
> 状态: `[T]`（**等价性**）· 前置: `CF46`
> 若本文件推翻了某结论：无（把缺口翻译成谱测度语言）

---

## §1 `[T]$ 谱表示

**`[T]$ 反射正性 + 转移矩阵自伴 ⇒ 存在正测度 `d\mu$` 使**

$$\hat C(k)=\int_0^\infty\frac{d\mu(\lambda)}{\lambda+\hat k^2}\qquad(\hat k^2=4\sum_i\sin^2(k_i/2))$$

**`[T]$ `\hat C(0)=\int d\mu/\lambda=\chi_L\le1$`（第 312 轮）。**

---

## §2 `[T]$ 展开

**`[T]$**

$$\hat C(0)-\hat C(k)=\hat k^2\int\frac{d\mu(\lambda)}{\lambda(\lambda+\hat k^2)}\ \le\ \hat k^2\int\frac{d\mu(\lambda)}{\lambda^2}$$

**`[T]$ ⇒ 若 `\int d\mu/\lambda^2\le M$`（`L,\beta$`-一致），则**

$$\hat C(k)\ \ge\ \hat C(0)-M\hat k^2$$

**`[T]$ 这只给**上**界 `m^2\le M/\chi_L$`（`CF46` 的方向问题）。**

---

## §3 ★ `[T]$ 正确的等价

**`[T]$ `m=\inf\{\sqrt\lambda:\ \lambda\in\mathrm{supp}\,d\mu\}$`。**

$$\boxed{\ m\gt0\iff d\mu\ \textbf{在 }\lambda=0\ \textbf{无原子，且}\ \mathrm{supp}\,d\mu\ \textbf{远离 }0\ }$$

**`[T]$ ⇒ Clay 等价于：**谱测度在 `\lambda=0$` 处有一个与 `L,\beta$` 都无关的开隙**。**

**`[T]$ 而 `\chi_L=\int d\mu/\lambda\le1$` 只说明 `d\mu$` 在 `\lambda$` 小时的积分受控 —— **允许 `d\mu$` 在 `0^+$` 有大量连续权重**。**

---

## §4 `[T]$ 这解释了全部困难

**`[T]$ `\chi_L\le1$` 与「`d\mu$` 在 `\lambda=0$` 有开隙」**可以同时成立，也可以只前者成立**。**

**`[T]$ 例：`d\mu=\delta_{\lambda_0}(\lambda)$` ⇒ `\chi=1/\lambda_0$`，可 `\le1$` 且 `m=\sqrt{\lambda_0}$` 任意大 —— **好**。**

**`[T]$ 例：`d\mu=\epsilon\delta_0(\lambda)+(1-\epsilon)\delta_1(\lambda)$` ⇒ `\chi=\infty$`（若 `\epsilon\gt0$`）。**

**`[T]$ 例：`d\mu=\epsilon\,\lambda\,e^{-\lambda}d\lambda$`（`0^+$` 处 `\sim\lambda$`）⇒ `\chi$` 收敛（`\int\epsilon\lambda e^{-\lambda}/\lambda d\lambda=\epsilon$`）、但 `m=0$`。**

**`[T]$ ⇒ 第三个例子满足 `\chi\le1$` 且 `m=0$`。**

$$\boxed{\ \textbf{⇒ }\chi_L\le1\ \textbf{在结构上}\textbf{不能}\textbf{排除 }m=0\ }$$

---

## §5 `[T]$ 排除第三个例子需要什么

**`[T]$ 第三例的特征：`d\mu$` 在 `\lambda\to0^+$` 的行为是 `\sim\lambda\,d\lambda$`（而非 `\delta_0$`）。**

**`[T]$ ⇒ 需要证明 `d\mu$` 在 `0$` 附近的**密度**有正下界，或等价地 `\hat C$` 的 `\beta$`-导数在 `\lambda=0$` 处非零。**

**`[T]$ 而 `\hat C$` 的 `\beta$`-结构来自 `T=M_fKM_f$` 的显式形式 —— **这是唯一可能的来源**。**

**`[U]$ 未做。**

---

## §6 状态

| 件 | 判 |
|---|---|
**KL 表示 `\hat C(k)=\int d\mu/(\lambda+\hat k^2)$** | **`[T]`** |
**`m=\inf\mathrm{supp}\,d\mu$** | **`[T]`** |
**`\chi_L\le1$` 允许 `m=0$`（第三例）** | **`[T]`** |
**⇒ `\chi$`-类界结构上不足** | **`[T]`** |
**需 `d\mu$` 在 `0$` 附近的行为** | **`[U]`** |
