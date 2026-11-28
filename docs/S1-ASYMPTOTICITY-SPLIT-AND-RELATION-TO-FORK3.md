> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 130 轮 · 2026-11-28
> 状态: `[T]`（有限体积渐近性 + 关系澄清） · 前置: `FORK3-R69-OPTIMAL-TRUNCATION.md`、`FORK3-R70-SHARP-BOUND.md`、本分叉 `S1-TRUNCATION-CRITICAL-CONDITION.md`
> 若本文件推翻了某结论：**限定** 本分叉第 128 轮的「临界条件」（它给定 (A) 成立），依据 §4

---

# (S1) 三件事：有限体积的 (A) 是标准的；分叉 3 已有 Gevrey-1 下的严格版；本分叉的「临界条件」是**给定 (A)** 的

---

## §1 分叉 3 已做出什么（`[T]`，逐字引自其 R69/R70）

**其输入：**

$$\textbf{(G)}:\qquad |c_n|\ \le\ K^{n}\,n!\qquad(n\ge0,\ K\ \textbf{显式})$$

**其结论（R70，收紧后）：**

$$\boxed{\ |\Phi(g)|\ \le\ 2.9269\qquad\Longrightarrow\qquad a^{2}c_{\rm dyn}=O(a^{2})\ \longrightarrow\ 0\ }$$

**⇒ **Gevrey-1 情形已闭合**（给定 (G)）；**(G) 本身是其唯一 `[U]`。**

---

## §2 本分叉第 128 轮做了什么（**不同**的东西）

$$\boxed{\ \textbf{(B) 的临界条件}:\quad n_*^{2}\varphi'(n_*)\to+\infty\qquad\Big(\log|c_n|=n\varphi(n)\Big)\ }$$

**它回答的是：**Gevrey-1（`\varphi=\log n$`）不是必需的** —— `\varphi=s\sqrt{\log n}$`、`\varphi=s\log\log n$` 也够。**

**⚠️ 但那一分析用的是「最优截断误差 `\sim$` 第一个被略去的项」，其成立**前提是渐近性 (A)**。**本轮把这一点写明。**

---

## §3 (A) 的分解（`[T]`，本轮新）

$$\textbf{(A)}_{\rm finite}:\quad \Big|\Phi(g)-\sum_{n\le N}c_ng^{2n}\Big|=O\big(|c_{N+1}|g^{2N+2}\big)\quad(\textbf{固定 }N,\ \textbf{固定体积})$$

$$\textbf{(A)}_{\rm unif}:\quad \textbf{上式对 }L\ (\textbf{热力学极限})\ \textbf{与 }a\ \textbf{一致}$$

### 3.1 `(A)_{\rm finite}$` 是**标准定理**（`[T]`）

**格点配分函数在**固定有限体积**下是**紧致群上的有限维积分**：**

$$Z(\beta)=\int\prod_\ell dU_\ell\ e^{\beta S[U]},\qquad |S|\le C N_{\rm plaq}$$

**⇒ 这是**紧致流形上的 Laplace 型积分** ⇒ 由 Watson 引理 / Laplace 方法，`t:=1/\beta=g^{2}/4$` 的小参数展开是**渐近的**。**

### 3.2 具体验证（`[T]`，`mem_guard`、`peak=71MB`、`verdict=OK`）

**模型： `Z(t)=\int_{-1}^{1}e^{-(1-x^{2})/t}dx$`。**

$$Z(t)=e^{-1/t}\sqrt{\pi t}\,\mathrm{erfi}\big(1/\sqrt t\big)\qquad(\textbf{数值与解析逐位一致})$$

**渐近展开：**

$$Z(t)=\sum_{n\ge1}\frac{(2n-3)!!}{2^{n-1}}\,t^{n},\qquad \frac{z_n}{z_{n-1}}=\frac{2n-3}{2}\ \textbf{线性增}\ \Longrightarrow\ \textbf{Gevrey-1}$$

**渐近性检验（`|Z-S_N|/|z_{N+1}|t^{N+1}$`）：**

| `t$` | `N=2$` | `N=4$` | `N=6$` | `N=8$` |
|---|---|---|---|---|
`0.3$` | `1.38$` | `0.47$` | `1.27$` | `0.96$` |
`0.1$` | `1.43$` | `2.10$` | `2.62$` | `1.98$` |
`0.03$` | `1.08$` | `1.16$` | `1.25$` | `1.36$` |

$$\boxed{\ \textbf{⇒ 比值保持 }O(1)\ \textbf{（有界、不增长）⇒ 渐近性成立}\ \checkmark\ }$$

### 3.3 结论

$$\boxed{\ \textbf{⇒ (A) 的全部内容} =\ (A)_{\rm unif}:\ \textbf{对 }L\ \textbf{与 }a\ \textbf{的一致性};\quad (A)_{\rm finite}\ \textbf{是标准的}\ }$$

**⚠️ 而在格点上 `a$` 同时是**格距**与**体积**（`L=1/a$`）⇒ `(A)_{\rm unif}$` 与热力学极限是同一件事。**

---

## §4 三者关系（`[T]`）

| 件 | 内容 | 状态 |
|---|---|---|
**(G)** | **`|c_n|\le K^nn!$`（Gevrey-1）** | **`[U]`（分叉 3 的唯一输入）** |
**分叉 3 R69/R70** | **(G) ⇒ `|\Phi|\le2.9269$` ⇒ `a^{2}c_{\rm dyn}=O(a^{2})$`** | **`[T]`（给定 (G)）** |
**本分叉 128 轮** | **临界条件 `n^{2}\varphi'\to\infty$`（严格弱于 Gevrey）** | **`[T]`** 给定 (A)**** |
**本分叉 130 轮** | **(A) 的分解：(A)_{\rm finite} 标准、(A)_{\rm unif} = 剩余** | **`[T]`** |

$$\boxed{\ \textbf{⇒ 三者互补、不重复}:\quad \textbf{(G) 是最强的输入};\ \textbf{临界条件说它可以更弱};\ \textbf{(A) 是两者的共同前提}\ }$$

**⚠️ 诚实说明：本分叉第 128 轮的「`n^{2}\varphi'\to\infty$`」**没有**给出**严格的尾部界**（它只定位了最优截断点）⇒ **它**不是**分叉 3 的 (G) 的严格削弱，而是**指出 (G) 不是临界的**。**

**⇒ 若要把它变成严格定理，需要对 `\varphi=s\sqrt{\log n}$` 型的 `c_n$` 重做 R69/R70 的求和估计。**

---

## §5 状态

| 件 | 判 |
|---|---|
**(A)_{\rm finite}$` | **`[T]`（标准 + 本轮模型验证）** |
**(A)_{\rm unif}$` | **`[U]`** |
**(G)（Gevrey-1）** | **`[U]`（分叉 3 的唯一输入）** |
**(G) ⇒ `a^{2}c_{\rm dyn}=O(a^{2})$** | **`[T]`（分叉 3 R70）** |
**临界条件（给定 (A)）** | **`[T]`（本分叉 128 轮）** |
**临界条件的严格化** | **`[U]`（需重做尾部估计）** |

---

## §6 一句话

$$\boxed{\ \textbf{分叉 3 已给 Gevrey-1 下的严格版};\quad \textbf{本分叉指出 (G) 不是临界的，但严格化仍需做};\quad \textbf{(A) 的剩余是对 }L,a\ \textbf{的一致性}\ }$$
