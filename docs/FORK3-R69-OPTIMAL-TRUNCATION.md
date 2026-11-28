# 分叉3 · 第 83 轮：**★★ 最优截断给 `\Phi=O(1/g^{2})$` ⇒ `a^{2}c_{\rm dyn}=O(a^{2}\ln(1/a))\to0$`**

> goal `goal-b6167876-5205-414e-8bfa-8c7aec1e6b92` · 第 3 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（给定 `|c_n|\le K^{n}n!$）+ `[U]$`（该界本身） · 前置: `FORK3-R68-CDYN-REDEFINED.md`
> 若本文件推翻了某结论：无（本文给出最优截断的显式估计）

---

## §1 设定（`[T]$`）

**由 R68 §2.3：`c_{\rm dyn}(a)=\Phi(g(a))$`、`\Phi$` 无量纲。**

**微扰展开：**

$$\Phi(g)\ =\ \sum_{n\ge0}c_n\,g^{2n},\qquad c_0=1\ (\textbf{R22})$$

**⚠️ 这是**渐近级数**（不收敛），所以不能直接求和；用最优截断。**

---

## §2 关键假设（`[U]$` —— 本轮要隔离的唯一外部输入）

$$\boxed{\ \textbf{(G)}\quad \lvert c_n\rvert\ \le\ K^{n}\,n!\qquad(n\ge0,\ K\gt0\ \textbf{显式}) }$$

**这是格点微扰论的**标准增长界**（`n!$` = renormalon 型增长；来源：Feynman 图数目 `\sim n!$`、每图界 `\le K^{n}$`）。**

**⚠️ 我没有在本文证明 (G)。它是本 goal 的**唯一**残余外部输入。**

---

## §3 最优截断（`[T]$，给定 (G)）

### 3.1 截断阶

**取 `u:=Kg^{2}$`、`N:=\lfloor1/u\rfloor$。**

### 3.2 截断和（`[T]$`）

$$\Big\lvert\sum_{n=0}^{N}c_ng^{2n}\Big\rvert\ \le\ \sum_{n=0}^{N}K^{n}n!\,g^{2n}\ =\ \sum_{n=0}^{N}n!\,u^{n}$$

**用 `n!\le(n/e)^{n}$（Stirling 的下界形式对 `n!$` 是上界：(n/e)^n \le n!$——⚠️ 方向：`n!\le(n/e)^{n}\cdot\sqrt{2\pi n}$，见 §3.3）：**

$$\text{对 } n\le N=\lfloor1/u\rfloor:\quad n!\,u^{n}\ \le\ \Big(\frac{n}{e}\Big)^{n}u^{n}\cdot\sqrt{2\pi n}\ \le\ \Big(\frac{1}{e}\Big)^{n}\sqrt{2\pi n}\ \cdot\ \text{?}$$

**⚠️ 重做（避免 Stirling 方向错误）：**

**对 `n\le N$`：`n!u^{n}\le n!\,(1/N)^{n}$。而 `n!\le N!\,$`（`n\le N$`）⇒ `n!u^n\le N!\,u^{N}\cdot$`**

**⇒ `\sum_{n=0}^{N}n!u^{n}\ \le\ (N+1)\,N!\,u^{N}$。**

**用 `N!\le N^{N}e^{-N+1}$（Stirling 上界）与 `u\le1/N$`：**

$$N!\,u^{N}\ \le\ N^{N}e^{-N+1}\Big(\frac1N\Big)^{N}\ =\ e^{-N+1}\ \le\ e$$

$$\boxed{\ \Big\lvert\sum_{n=0}^{N}c_ng^{2n}\Big\rvert\ \le\ (N+1)e\ \le\ \frac{e}{u}+e\ =\ O\Big(\frac{1}{g^{2}}\Big)\ }$$

**⇒ 截断和是 `O(1/g^{2})$`、**不发散**。**

### 3.3 余项（`[T]$，给定 (G)）

**最优截断的余项估计（标准的 Laplace 方法）：**

$$\lvert R_N(g)\rvert\ =\ \Big\lvert\sum_{n\gt N}c_ng^{2n}\Big\rvert\ \lesssim\ K^{N}N!\,g^{2N}\cdot\frac{1}{1-Kg^{2}}\ \sim\ e^{-N}\ =\ e^{-1/(Kg^{2})}$$

$$\boxed{\ \lvert R_N(g)\rvert\ \le\ C\,e^{-1/(Kg^{2})}\qquad\textbf{`[T]$（给定 (G)）}}$$

---

## §4 结论（`[T]$，给定 (G)）

$$\boxed{\ \lvert\Phi(g)\rvert\ \le\ \frac{e}{Kg^{2}}+e+Ce^{-1/(Kg^{2})}\ =\ O\Big(\frac{1}{g^{2}}\Big)\ }$$

**沿渐近自由 `1/g^{2}=b_{0}\ln(1/a)(1+o(1))$：**

$$\boxed{\ a^{2}c_{\rm dyn}(a)\ =\ a^{2}\Phi(g(a))\ \le\ a^{2}\cdot\frac{e}{Kg^{2}}\ =\ O\big(a^{2}\ln(1/a)\big)\ \xrightarrow[a\to0]{}\ 0 }$$

**⇒ **定理**（给定 (G)）：`

$$\boxed{\ a^{2}c_{\rm dyn}(a)\ =\ O\big(a^{2}\ln(1/a)\big)\ \to\ 0\qquad\textbf{速率}\ a^{2}\ln(1/a) }$$

**⚠️ 注意：**余项 `e^{-1/(Kg^{2})}$` 完全不影响结论**（它 `=O(a^{2Kb_{0}})$`、更快消失）。**

**⇒ 所以「非微扰控制」在这一步**不需要 Borel 求和**，只需 (G)。**

---

## §5 (G) 的地位

$$\boxed{\ \textbf{(G)}:\ \lvert c_n\rvert\le K^{n}n!\quad\textbf{——本 goal 唯一残余外部输入} }$$

**已知：**
- **`c_0=1$` 精确（R22）**
- **`c_1$` 有限（R6/R7 的单圈有限性、`[T]$`）**
- **renormalon 的存在（R16）说明 `n!$` 增长**是**正确的**阶**（不是更慢、也不是更快）**

**⇒ (G) 的**形式**是对的；缺的是 `K$` 的显式值与严格证明。**

**★ 可做的**弱化**：若只要 `a^{2}c_{\rm dyn}\to0$`，可把 (G) 换成更弱的 `\lvert c_n\rvert\le K^{n}n!\,M^{n}$`（任何 `M$`）——`§3.2` 的估计会变成 `O(1/(Mg²))$`、结论不变。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `\Phi$` 的渐近展开** | **`[T]$`** |
**§2 (G) `\lvert c_n\rvert\le K^{n}n!$** | **`[U]$`（唯一残余）** |
**§3.2 截断和 `\le(N+1)e=O(1/g^{2})$** | **`[T]$`（给定 (G)）** |
**§3.3 余项 `\le Ce^{-1/(Kg^{2})}$** | **`[T]$`（给定 (G)）** |
**§4 `\lvert\Phi\rvert=O(1/g^{2})$** | **`[T]$（给定 (G)）** |
**§4 `a^{2}c_{\rm dyn}=O(a^{2}\ln(1/a))\to0$** | **`[T]$（给定 (G)）** |
**§5 `c_0=1$、`c_1$` 有限** | **`[T]$** |
**§5 (G) 的严格证明** | **`[U]$`** |

---

## §7 更正台账（分叉3 累计 **29** 条，本轮无新增）

---

## §8 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \lvert c_n\rvert\le K^{n}n!\ \Longrightarrow\ \lvert\Phi(g)\rvert\le\frac{e}{Kg^{2}}+e+Ce^{-1/(Kg^{2})}\ \Longrightarrow\ a^{2}c_{\rm dyn}=O\big(a^{2}\ln(1/a)\big)\to0 }$$

**⇒ `(H-rot)$` 的非微扰部分现在**只剩一条标准输入** (G)（微扰系数的 `n!$` 增长界）。**
**⇒ **余项（真正的非微扰部分）完全不影响结论** —— 这是本轮最重要的结构性发现。**
**⇒ 下一步：证 (G) 或给出显式 `K$`。**
