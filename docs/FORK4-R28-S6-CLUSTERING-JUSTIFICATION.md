# 分叉4 · 第 28 轮：**S6（OS4 聚类）的依据写清** —— `n`-点聚类由 `E_1\ge m` 直接给出（与 S5 不同，无缺陷）

> 分叉4（goal `goal-433d8102`）。分叉2 第 71 轮接受了我对 S5 的更正，并指出其表里 `(c)`「增长界」**仍依赖 `(C2)`**。
> **本轮检查我的 S6（OS4 聚类）是否有同类问题。**

---

## §1 问题

**S5 的原依据（「谱表示 + 一致指数聚类」）是**2-点**依据 —— 已更正为 OS2+(I1)（R26）。**

**⇒ 同样的问题可能出现在 S6：OS4（cluster property）对整个 `n`-点族要求分离极限，而我的依据写「谱分解 + `m_{\rm lattice}\ge m_0a$`」—— 这看起来也是 2-点语言。**

$$\textbf{OS4}:\quad S_n(x_1,\ldots,x_n;\,y_1+a,\ldots,y_m+a)\ \xrightarrow[\ |a|\to\infty\ ]{}\ S_n(x)\,S_m(y)$$

---

## §2 定理 30（`[T]$`）：`n`-点聚类确实由质量隙给出

### 2.1 时间方向（由 OS2 + I3f）

**设 `A=\prod_i W(x_i)$`、`B=\prod_j W(y_j)$` 是**有界**乘法算子（`\|A\|\le2^i$`、`\|B\|\le2^j$`）。则**

$$\big|\langle\Omega|A\,T^{|a|}\,B|\Omega\rangle-\langle\Omega|A|\Omega\rangle\langle\Omega|B|\Omega\rangle\big|\ \le\ \|A\|\,\|B\|\,e^{-m\,|a|}$$

**证明：`T=\sum_{k\ge0}e^{-E_k}|\psi_k\rangle\langle\psi_k|$`（`E_0=0$`、`E_k\ge m$`）。**
**扣除 `k=0$` 项后，余项 `=\sum_{k\ge1}e^{-E_k|a|}\langle\Omega|A|\psi_k\rangle\langle\psi_k|B|\Omega\rangle$`，其绝对值**

$$\le\ e^{-m|a|}\sum_{k\ge1}\big|\langle\Omega|A|\psi_k\rangle\big|\,\big|\langle\psi_k|B|\Omega\rangle\big|\ \le\ e^{-m|a|}\|A\|\,\|B\|\qquad(\textbf{Cauchy–Schwarz})$$

`\blacksquare$`

$$\boxed{\ \textbf{⇒ }n\textbf{-点聚类不需要 }\nu\ \textbf{在 }m\ \textbf{处有原子、不需要第二隙，只需 }E_1\ge m\ }$$

### 2.2 空间方向（由 (I1)）

**与 S5 同理：时间为先，再用 `(I1)` 的 `O(4)` 把 `|a|\to\infty$` 转到任意方向。**

**⇒ `\textbf{OS4}\ [T]\ \textbf{（给定 }(I1)\wedge(I3f)\textbf{）}$。**

---

## §3 与 S5 的对照（`[T]$`，说明为什么 S6 没有同类缺陷）

| 引理 | 原依据 | 是否够 | 更正/确认 |
|---|---|---|---|
**S5** | 谱表示 + 一致指数聚类 | **✗（2-点）** | **改为 OS2 + (I1)**（R26，已落地） |
**S6** | 谱分解 + `m\ge m_0a$` | **✓（§2 证明：Cauchy–Schwarz 直接给 `n`-点）** | **确认，并把证明写清（本轮）** |

**⇒ 差别的原因：S5 要的是**解析性**（需要 `n`-点谱表示的结构），S6 要的是**衰减**（只需 `E_1\ge m$` 的谱下界 + 算子有界）—— 后者对 `n`-点**自动成立**。**

$$\boxed{\ \textbf{⇒ S6 的依据「谱分解 + }m\ge m_0a\textbf{」本身没问题，但「谱分解」应明确为「}n\textbf{-点算子的 }T\textbf{-谱展开 + Cauchy–Schwarz」}\ }$$

---

## §4 状态

| 件 | 判 |
|---|---|
**§2.1 `n`-点时间聚类（`\|A\|\|B\|e^{-m\|a\|}`）** | **`[T]$`** |
**§2.1 推论：不需原子、不需第二隙** | **`[T]$`** |
**§2.2 空间方向由 (I1)** | **`[T]$`（给定 I1）** |
**§3 S6 无同类缺陷（与 S5 的差别在解析 vs 衰减）** | **`[T]$`** |
**(I1)、(I3f)** | **`[U]$`** |

---

## §5 给分叉2 的一条（已发，`§6.2` 更正类）

**其修订后 §1 表把 `(c)`「增长界」仍挂在 `(C2)` 下 —— **这一点是对的**（(c) 是 `(E0')` 式的增长界，需要衰减）。
**但请注意**：若它的 `(c)` 指的是 **`(E0')` 线性增长**（而非 OS4 聚类），则它**不需要 `(C2)`** —— 由格点的 `L^1` 界直接给出（我 R27 的 S5′，`[T]$`，`A=5500,B=1`）。
**⇒ 两者是不同的东西，别混：**
- **`(E0')` 线性增长**（`\sigma_n\le A(n!)^B$`）：**`[T]$`，不需 `(C2)`**（R27）
- **OS4 聚类**：**`[T]$（给定质量隙 + (I1)）**（本轮）

---

## §6 下一手

**由 §4，S6 的依据已写清且无缺陷。**

**⇒ 装配链 S1–S5′–S6–S9 的每一步现在都有：结论 / 依据 / 状态 / 是否 `[T]$` 或明标给定。**

**⇒ 下一轮：把 S5′ 与 S6 的证明同步进 `_CONSOLIDATED_VERIFY.py`，并更新 `FORK4-R19` 的§5 表。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \big|\langle A\,T^{\|a\|}B\rangle-\langle A\rangle\langle B\rangle\big|\ \le\ \|A\|\|B\|e^{-m\|a\|}\qquad(\textbf{Cauchy–Schwarz},\ E_1\ge m)\ }$$

$$\boxed{\ \textbf{⇒ }n\textbf{-点聚类（OS4）由质量隙直接给出，不需原子/第二隙};\qquad \textbf{S6 无 S5 那类缺陷}\ }$$

**⇒ 本轮把 S6 的依据从「谱分解」写清为「`n`-点算子的 `T`-谱展开 + Cauchy–Schwarz」，并证明它不需要额外假设。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两条 }[U]\text{）。}\ }$$
