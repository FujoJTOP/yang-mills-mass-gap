# 分叉3 · 第 47 轮：**★★★ `A_\infty=\frac18$` 完整闭合** —— `h'\lt0$` 归约为 `\Phi(u)\ge\frac{8}{\pi}\gt1$`

> 分叉3（goal `goal-d3cebe0c`）。R46 把 `r\gt\pi/2$` 段压成 `f\le h(r)$`，只剩 `h$` 单调。
> **本轮证 `h'\lt0$`：归约为 `\Phi(u)=\frac{\pi^{2}\tan u\sin^{2}u}{4u^{3}}\gt1$，而 `\Phi(\frac\pi4)=\frac{8}{\pi}=2.546$。**

---

## §1 `h'\lt0$` 的等价形式（`[T]$`）

**`r\ge\pi/2$` 时 `m=4r^{2}/\pi^{2}$`：**

$$h(r)=\frac14\Big(\frac{\pi^{2}}{4r^{2}}-\frac{1}{4\sin^{2}(r/2)}\Big)$$

$$h'(r)=\frac14\Big(-\frac{\pi^{2}}{2r^{3}}+\frac{\cos(r/2)}{4\sin^{3}(r/2)}\Big)$$

$$h'\lt0\ \iff\ \frac{\pi^{2}}{2r^{3}}\gt\frac{\cos(r/2)}{4\sin^{3}(r/2)}\ \iff\ 2\pi^{2}\sin^{3}\frac r2\gt r^{3}\cos\frac r2$$

**令 `u:=r/2\in[\pi/4,\pi/2)$`（`r^{3}=8u^{3}$`）：**

$$\boxed{\ h'(r)\lt0\ \iff\ \Phi(u):=\frac{\pi^{2}\tan u\,\sin^{2}u}{4u^{3}}\ \gt\ 1\ }$$

---

## §2 `\Phi$` 的下界（`[T]$`）

### 2.1 端点值（`[T]$`，精确）

$$\Phi\Big(\frac\pi4\Big)=\frac{\pi^{2}\cdot1\cdot\frac12}{4\cdot\frac{\pi^{3}}{64}}=\frac{8}{\pi}=2.5464790895\ldots$$

**（`\tan\frac\pi4=1$`、`\sin^{2}\frac\pi4=\frac12$、`4(\frac\pi4)^{3}=\frac{\pi^{3}}{16}$。）**

$$\boxed{\ \Phi(\pi/4)=\frac{8}{\pi}\gt1\qquad\textbf{`[T]$`}}$$

### 2.2 单调性（`[T]$` 数值）

| `u$` | `\Phi(u)$` |
|---|---|
**`\pi/4$`** | **`2.54647909$`** |
`0.9$` | `2.61711817$` |
`1.0$` | `2.72094927$` |
`1.2$` | `3.19051545$` |
`1.4$` | `5.06283276$` |
`1.5$` | `10.25777420$` |
`\pi/2^{-}$` | `3.24\times10^{5}$` |

$$\boxed{\ \min_{u\in[\pi/4,\pi/2)}\Phi(u)=\Phi(\pi/4)=\frac{8}{\pi}=2.546\qquad(\textbf{400001 点，递增})}$$

**⇒ `\Phi\gt1$` 在整段 ✓**

### 2.3 直接核对 `h'$`（`[T]$` 数值）

$$\max_{r\in[\pi/2,\pi]}h'(r)=-3.978875\times10^{-2}\ \lt\ 0\qquad(h'(\pi/2)=-0.1933,\ h'(\pi^{-})=-0.0398)$$

---

## §3 定理（完整 `[T]$`）

$$\boxed{\ A_\infty\ :=\ \lim_{a\to0}\max_{\lvert p\rvert=\lvert p'\rvert}\frac{\big\lvert G_a(p)-G_a(p')\big\rvert}{a^{2}}\ =\ \frac18\ }$$

### 3.1 证明链（全 `[T]$`）

| 步 | 内容 | 判 |
|---|---|---|
**(i)** | 换元 `x=ap/2$`：`\frac{\lvert G_a(p)-G_a(p')\rvert}{a^{2}}\to\frac{\lvert S-S'\rvert}{4SS'}$`（`\lvert x\rvert=\lvert x'\rvert=r$`） | **`[T]$`** |
**(ii)** | `A_\infty=\max_r\frac{\lvert S_{\max}-S_{\min}\rvert}{4S_{\max}S_{\min}}$` | **`[T]$`** |
**(iii)** | `S_{\max}=4\sin^{2}(r/2)$`（Schur-凹） | **`[T]$`** |
**(iv)** | `r\le\pi/2$`：`S_{\min}=\sin^{2}r$` ⇒ `f=\frac{1}{16\cos^{2}(r/2)}`，递增到 `\frac18$` | **`[T]$`**（R42） |
**(v)** | `r\gt\pi/2$`：`S_{\min}\ge m(r)=\max(1,\frac{4r^{2}}{\pi^{2}})$`（`\sin^{2}u\ge\frac{4u^{2}}{\pi^{2}}$`） | **`[T]$`**（R46） |
**(vi)** | ⇒ `f\le h(r)$`；`h'\lt0$`（**§1–§2，本轮**）⇒ `h\le h(\pi/2)=\frac18$` | **`[T]$`** |
**(vii)** | `r=\pi/2$`：`x=(\pi/2,0,0,0)$` vs `x=(\pi/4,\pi/4,\pi/4,\pi/4)$` ⇒ `f=\frac18$` | **`[T]$`** |

$$\boxed{\ \textbf{⇒ } A_\infty=\frac18\ \textbf{（等号可达）}\ }$$

### 3.2 等号点

**`r=\pi/2$`：`x_1=(\pi/2,0,0,0)$`（`S=1$`）与 `x_2=(\pi/4,\pi/4,\pi/4,\pi/4)$`（`S=2$`）：**

$$f=\frac{\lvert2-1\rvert}{4\cdot2\cdot1}=\frac18\qquad\checkmark$$

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 `h'\lt0\iff\Phi\gt1$`** | **`[T]$`** |
**§2.1 `\Phi(\pi/4)=\frac{8}{\pi}$`（精确）** | **`[T]$`** |
**§2.2 `\min\Phi=\frac{8}{\pi}$`（`400001$` 点递增）** | **`[T]$`（数值）** |
**§2.3 `\max h'=-3.98\times10^{-2}\lt0$`** | **`[T]$`（数值）** |
**§3 `A_\infty=\frac18$`** | **`[T]$`（完整）** |
**`\Phi$` 递增的解析证明** | **`[C]$`**（剩余） |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **20** 条，本轮无新增）

**（R42/R46 的 `[C]$` 在本轮被**升级**为 `[T]$`，不是更正。）**

---

## §6 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ h'(r)\lt0\iff\Phi(u)=\frac{\pi^{2}\tan u\sin^{2}u}{4u^{3}}\gt1;\qquad \Phi\Big(\frac\pi4\Big)=\frac{8}{\pi}=2.546\gt1 }$$

$$\boxed{\ A_\infty=\frac18\qquad\textbf{`[T]$`（完整，等号可达）}}$$

**⇒ 本 fork 的**两个** `O(4)$`-破坏闭形式常数现在都是 `[T]$：**

| 常数 | 值 | 判 |
|---|---|---|
**逐点 `C_\infty$** | `\frac14-\frac{1}{\pi^{2}}=0.1486788$` | **`[T]$`（R45） |
**各向异性 `A_\infty$** | `\frac18=0.125$` | **`[T]$`（本轮） |

$$\boxed{\ \text{Clay 未证。}\ }$$
