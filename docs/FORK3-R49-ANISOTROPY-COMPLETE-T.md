# 分叉3 · 第 49 轮：**★★★ `A_\infty=\frac18$` 完全闭合** —— `L\gt0$` 用换元 `t=\tan u$` 三步证完

> 分叉3（goal `goal-d3cebe0c`）。R48 把 `A_\infty=\frac18$` 归到 `L(u)\gt0$`（`L=\frac{d}{du}\ln\Phi$`），但 `L\gt0$` 只有数值。
> **本轮换元 `t=\tan u\in[1,\infty)$`，把 `L\gt0$` 变成 `F(t)\gt0$`，用**三阶导数**证完。**

---

## §1 换元（`[T]$`）

**`t:=\tan u\in[1,\infty)$`（`u\in[\pi/4,\pi/2)$`）。**

$$\sin2u=\frac{2t}{1+t^{2}},\qquad \cot u=\frac1t,\qquad u=\arctan t$$

$$L(u)=\frac{2}{\sin2u}+2\cot u-\frac{3}{u}=\frac{1+t^{2}}{t}+\frac{2}{t}-\frac{3}{\arctan t}=\frac{t^{2}+3}{t}-\frac{3}{\arctan t}$$

$$L\gt0\ \iff\ (t^{2}+3)\arctan t\gt 3t\ \iff\ F(t):=(t^{2}+3)\arctan t-3t\ \gt\ 0$$

---

## §2 `F\gt0$` 的三步（`[T]$`）

### 2.1 三阶导

$$F'(t)=2t\arctan t-2+\frac{2}{1+t^{2}}$$

$$F''(t)=2\arctan t+\frac{2t}{1+t^{2}}-\frac{4t}{(1+t^{2})^{2}}=2\arctan t+\frac{2t(t^{2}-1)}{(1+t^{2})^{2}}$$

### 2.2 归纳（`[T]$`）

**`t\ge1$` ⇒ `\arctan t\ge\frac{\pi}{4}$` 且 `t(t^{2}-1)\ge0$`：**

$$\boxed{\ F''(t)\ \ge\ 2\cdot\frac{\pi}{4}+0\ =\ \frac{\pi}{2}\ \gt\ 0\qquad\textbf{`[T]$`}}$$

**⇒ `F'$` 严格递增；`F'(1)=2\cdot\frac{\pi}{4}-2+1=\frac{\pi}{2}-1=0.5708\gt0$：**

$$\boxed{\ F'(t)\ \ge\ F'(1)=\frac{\pi}{2}-1\ \gt\ 0\qquad\textbf{`[T]$`}}$$

**⇒ `F$` 严格递增；`F(1)=4\cdot\frac{\pi}{4}-3=\pi-3=0.1416\gt0$：**

$$\boxed{\ F(t)\ \ge\ F(1)=\pi-3\ \gt\ 0\qquad\textbf{`[T]$`}}$$

$$\boxed{\ \Longrightarrow\ L(u)\gt0\ \Longrightarrow\ \Phi\ \textbf{严格递增}\ \Longrightarrow\ \Phi\ge\Phi\Big(\frac\pi4\Big)=\frac{8}{\pi}=2.5464790895\gt1\ }$$

---

## §3 数值核对（`[T]$`）

| 量 | `\min$` | 端点解析值 |
|---|---|---|
`F$` | `1.4159265359\times10^{-1}$` | `\pi-3=0.1415926536$` ✓ |
`F'$` | `5.7079632679\times10^{-1}$` | `\frac{\pi}{2}-1=0.5707963268$` ✓ |
`F''$` | `1.5707963268\times10^{0}$` | `\frac{\pi}{2}=1.5707963268$` ✓ |
`L$` | `0.180281365795$` | `4-\frac{12}{\pi}=0.180281365795$` ✓ |

**（`t$` 与 `u$` 各 `400001$`/`500001$` 点。）**

---

## §4 定理（完整 `[T]$`）

$$\boxed{\ A_\infty\ :=\ \lim_{a\to0}\max_{\lvert p\rvert=\lvert p'\rvert}\frac{\big\lvert G_a(p)-G_a(p')\big\rvert}{a^{2}}\ =\ \frac18\ }$$

### 4.1 全链（八步，全 `[T]$`）

| 步 | 内容 | 判 |
|---|---|---|
**(i)–(iii)** | 换元 / `S_{\max}=4\sin^{2}(r/2)$`（Schur-凹） | **`[T]$`** |
**(iv)** | `r\le\pi/2$`：`f=\frac{1}{16\cos^{2}(r/2)}\le\frac18$` | **`[T]$`** |
**(v)** | `r\gt\pi/2$`：`S_{\min}\ge\max(1,\frac{4r^{2}}{\pi^{2}})$` | **`[T]$`** |
**(vi)** | `f\le h(r)$` | **`[T]$`** |
**(vii)** | `h'\lt0\iff L\gt0$`；**`L\gt0$ 三步证（§1–§2）** | **`[T]$`** |
**(viii)** | 等号在 `r=\pi/2$` 达到 | **`[T]$`** |

**⇒ 等号点：`x_1=(\pi/2,0,0,0)$`（`S=1$`）、`x_2=(\pi/4,\pi/4,\pi/4,\pi/4)$`（`S=2$`）：`f=\frac{\lvert2-1\rvert}{4\cdot2\cdot1}=\frac18$`。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 换元 `t=\tan u$`** | **`[T]$`** |
**§2.2 `F''\ge\frac{\pi}{2}$`、`F'\ge\frac{\pi}{2}-1$`、`F\ge\pi-3$`** | **`[T]$`** |
**§3 数值核对（`\pi-3$`/`\frac{\pi}{2}-1$`/`\frac{\pi}{2}$`/`4-\frac{12}{\pi}$`）** | **`[T]$`** |
**§4 `A_\infty=\frac18$`** | **`[T]$`（完整）** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §6 更正台账（分叉3 累计 **20** 条，本轮无新增）

**（R48 的 `[C]$` 在本轮被**升级**为 `[T]$`。）**

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净，完整证明）：**

$$\boxed{\ F''\ge\frac{\pi}{2}\gt0\ \Rightarrow\ F'\ge\frac{\pi}{2}-1\gt0\ \Rightarrow\ F\ge\pi-3\gt0\ \Rightarrow\ L\gt0\ \Rightarrow\ \Phi\ge\frac{8}{\pi}\gt1\ }$$

$$\boxed{\ A_\infty=\frac18\qquad\textbf{`[T]$`（完整，八步链，等号在 } r=\pi/2）}$$

**⇒ 本 fork 的**两个** `O(4)$`-破坏闭形式常数现在是**同时完整 `[T]$**：**

| 常数 | 值 | 链 |
|---|---|---|
**逐点 `C_\infty$** | `\frac14-\frac{1}{\pi^{2}}=0.1486788$` | R40+R43+R44+R45（三段覆盖） |
**各向异性 `A_\infty$** | `\frac18=0.125$` | R41+R42+R46+R47+R48+R49（八步） |

$$\boxed{\ \text{Clay 未证。}\ }$$
