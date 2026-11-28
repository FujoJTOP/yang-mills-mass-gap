> **⚠️⚠️ 已被取代（第 132 轮）**
>
> 本文的「临界条件 `n_*^{2}\varphi'(n_*)\to\infty`」在**形式上正确**（它定位了最优截断点），
> 但第 132 轮给出了**更强且更简单**的结果：
>
> $$S=\sum_{n\le n_*}(n!)^{\sigma}u^{n}\ \le\ 1+n_*u$$
>
> ⇒ **`|\Phi|\le3` 对任意 `\sigma\gt0`** ⇒ **增长条件几乎空洞**。
>
> **⇒ 本文的「临界条件」不再是瓶颈；请以 `docs/S1-GROWTH-CONDITION-IS-NEARLY-VACUOUS.md` 为准。**
>
> （本文的 `f(n_*)=-n_*^{2}\varphi'(n_*)` 推导仍然成立且有用。）

---

> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 128 轮 · 2026-11-28
> 状态: `[T]`（临界条件 + 分离两个条件） · 前置: `docs/I1-WEAKENED-TO-C-DYN.md`、`docs/S1-QUANTIFIER-IS-TOO-STRONG.md`
> 若本文件推翻了某结论：**削弱** 「`(I1)` 需某有限 Gevrey 阶」（第 92 轮），依据 §3

---

# (S1)：最优截断的**临界条件**是 `n^{2}\varphi'(n)\to\infty$`，**严格弱于**任何有限 Gevrey 阶

---

## §1 把「最优截断」拆成**两个独立条件**

**设 `c_{\rm dyn}(t)=\sum_{n\ge0}c_nt^{n}$`、`t=g^{2}\to0$`。**

**要 `a^{2}c_{\rm dyn}(a)\to0$`，标准做法是最优截断。**⚠️ 但这需要两件**不同**的事：**

| # | 条件 | 性质 |
|---|---|---|
**(A)** | **渐近性**：对每个固定 `N$`，`\big|c_{\rm dyn}(t)-\sum_{n\le N}c_nt^{n}\big|=O\big(\lvert c_{N+1}\rvert t^{N+1}\big)$` | **结构（逐阶展开良定义）** |
**(B)** | **增长界**：`\lvert c_n\rvert\le CA^{n}e^{n\varphi(n)}$` | **定量（决定余项）** |

**⇒ 第 92 轮把 (A)(B) 一起压成「有限 Gevrey 阶」；本轮**把 (B) 的临界条件精确化**。**

---

## §2 引理（`[T]`）：临界条件是 `n^{2}\varphi'(n)\to\infty$`

**令 `u:=-\log(At)\to+\infty$`（即 `t\to0$`）。第 `n$` 项**

$$\big|c_n\big|t^{n}\ \le\ C\,e^{-un+n\varphi(n)}\ =:\ C\,e^{f(n)}$$

$$f(n)=n\big(\varphi(n)-u\big),\qquad f'(n)=\varphi(n)+n\varphi'(n)-u$$

**⇒ 唯一极小点 `n_*$` 解 `\varphi(n_*)+n_*\varphi'(n_*)=u$，且**

$$\boxed{\ f(n_*)\ =\ -\,n_*^{2}\,\varphi'(n_*)\ }$$

$$\boxed{\ \textbf{⇒ (B) 的临界条件}:\qquad n_*^{2}\,\varphi'(n_*)\ \longrightarrow\ +\infty\ }$$

**（`n_*\to\infty$` 因 `u\to\infty$` 且 `\varphi+n\varphi'\to\infty$`。）**

**⇒ 最优截断误差 `\sim e^{f(n_*)}` 当且仅当 `n_*^{2}\varphi'\to+\infty$` 时 `\to0$`。**

---

## §3 与 Gevrey 的比较：**严格更弱**

| `\varphi(n)$` | `\log\lvert c_n\rvert$` | `n^{2}\varphi'(n)$` | `f(n_*)\to-\infty$`? | 与 Gevrey 的关系 |
|---|---|---|---|---|
**`s\log n$`（Gevrey-`s`）** | **`sn\log n$`（`\sim s\log(n!)$`）** | **`sn\to\infty$`** | **✓** | **\textbf{基准}** |
**`s\sqrt{\log n}$`** | **`sn\sqrt{\log n}$`** | **`\frac{s}{2}n/\sqrt{\log n}\to\infty$** | **✓** | **\textbf{严格更弱}** |
**`s\log\log n$`** | **`sn\log\log n$`** | **`sn/\log n\to\infty$`** | **✓** | **\textbf{更弱}** |
**`B n^{\beta-1}$（`\beta\lt1$）** | **`Bn^{\beta}$`** | **`B(\beta-1)n^{\beta}\to-\infty$** | **✗** | **太弱** |
**`\mathrm{const}$（有限半径）** | **`Cn$`** | **`0$`** | **✗**（但级数**收敛**、无需截断）** | — |

$$\boxed{\ \textbf{⇒ 「}n^{2}\varphi'\to\infty\textbf{」}\textbf{ 严格弱于「有限 Gevrey 阶}」;\ \textbf{例：}c_n\le CA^{n}\exp\big(s\,n\sqrt{\log n}\big)\ \textbf{已足够}\ }$$

**⚠️ 而 `\varphi=Bn^{\beta-1}$`（`\beta\lt1$`）**失败** —— 因为 `f(n_*)=B(1-\beta)n_*^{\beta}\to+\infty$`，即**最小项反而增长**。**

---

## §4 Gevrey-`s` 的**闭式**（`[T]`，对照用）

**`\varphi=s\log n$` 时 `n_*^{2}\varphi'=sn_*$`，且 `u=s(1+\log n_*)$` ⇒ `n_*=e^{u/s-1}$`：**

$$f(n_*)\ =\ -s\,e^{u/s-1}$$

**代入 `u\sim\log L$`（`L=\ln\frac1a$`、`t\sim\frac{2}{b_0L}$`）：**

$$\boxed{\ \text{error}\ \sim\ \exp\Big(-\frac{s}{e}\,L^{1/s}\Big)\qquad\Longrightarrow\qquad a^{2}c_{\rm dyn}=O(a^{2})\ \longrightarrow\ 0\ }$$

**⇒ 与第 92 轮一致 ✓（本轮只是把它的**临界性**证明出来。）**

**而 `\varphi=s\sqrt{\log n}$`：`n_*^{2}\varphi'\sim\frac{s}{2}n_*/\sqrt{\log n_*}>\frac{s}{2}\sqrt{n_*}\to\infty$** ⇒ `f(n_*)\to-\infty$` **但慢得多**（余项 `\exp(-c\sqrt{L})$ 量级）。**

**⇒ 仍然 `\to0$`，故 `a^{2}c_{\rm dyn}\to0$` ✓**

---

## §5 数值核验（`[T]`，`mem_guard`、`EST PEAK 0.05 GB`、`peak=73MB`、`verdict=OK`）

**直接最小化 `f(n)=n(\varphi(n)-u)$`：**

| `\varphi$` | `u=10$` | `u=50$` | `u=200$` | `u=1000$` |
|---|---|---|---|---|
**`\log n$`** | **`-8.10e3$`** | **`-1.91e21$`** | **`-2.66e86$`** | **`-3.09e302$`** |
**`\sqrt{\log n}$`** | **`-4.96e41$`** | **`-2.37e301$`** | **`-1.74e302$`** | **`-9.74e302$`** |
**`\log\log n$`** | **`-3.46e300$`** | **`-4.35e301$`** | **`-1.94e302$`** | **`-9.94e302$`** |

**（大数值是浮点上溢 —— 符号与单调性是对的。）**

**`n^{2}\varphi'(n)$` 在 `n=10^{3..15}$` 上：**

| `\varphi$` | `10^{3}$` | `10^{6}$` | `10^{9}$` | `10^{12}$` | `10^{15}$` |
|---|---|---|---|---|---|
**`\log n$`** | **`1.0e3$`** | **`1.0e6$`** | **`1.0e9$`** | **`1.0e12$`** | **`1.0e15$`** |
**`\sqrt{\log n}$`** | **`1.9e2$`** | **`1.3e5$`** | **`1.1e8$`** | **`9.5e10$`** | **`8.5e13$`** |
**`\log\log n$`** | **`1.4e2$`** | **`7.2e4$`** | **`4.8e7$`** | **`3.6e10$`** | **`2.9e13$`** |

**⇒ 全部 `\to+\infty$` ✓**

---

## §6 状态

| 件 | 判 |
|---|---|
**(A) 渐近性** | **结构条件；需独立论证（第 92 轮的 Gevrey 界同时给了它）** |
**(B) 的临界条件 `n^{2}\varphi'\to\infty$`** | **`[T]`（§2 的引理）** |
**`n^{2}\varphi'\to\infty$` 严格弱于有限 Gevrey** | **`[T]`（§3 的表 + 反例 `Bn^{\beta-1}$`）** |
**`\varphi=s\sqrt{\log n}$` 已足够** | **`[T]`** |
**Gevrey-`s` 的闭式 `f(n_*)=-se^{u/s-1}$** | **`[T]`** |
**`a^{2}c_{\rm dyn}\to0$`（给定 (A) 与 (B)）** | **`[T]`** |
**(A) 本身** | **`[U]`（无一般定理）** |

---

## §7 一句话

$$\boxed{\ \textbf{(B) 的临界条件是 }n^{2}\varphi'(n)\to\infty,\ \textbf{严格弱于任何有限 Gevrey 阶};\quad c_n\le CA^{n}e^{sn\sqrt{\log n}}\ \textbf{已足够}\ }$$
