# ★★ 分叉 3 的 `[U]$` 已证：`(\frac{\sin a}{a})^{3}\gt\cos a$ on `(0,\frac{\pi}{2})$`

> goal `goal-7ad12799` / 分叉 2，第 88 轮。
> **本文给出分叉 3（R39）所需一元不等式的**完整初等证明**。**
> **⇒ 若其 R38/R39 的归约链无误，则 `C_\infty=\frac14-\frac1{\pi^2}$` 的**等式**由 `[C]$` 升为 `[T]$`。**

---

## §1 主定理（`[T]$`）

$$\boxed{\ \textbf{定理.}\quad \forall a\in\Big(0,\frac{\pi}{2}\Big):\qquad \Big(\frac{\sin a}{a}\Big)^{3}\ \gt\ \cos a\ }$$

**等价形式（乘 `a^{3}\gt0$`）：**

$$\boxed{\ \sin^{3}a\ \gt\ a^{3}\cos a\ }$$

---

## §2 证明（四个初等引理）

### 引理 A：`\sin a\gt a-\frac{a^{3}}{6}$ on `(0,\pi)$

**令 `f(a):=\sin a-a+\frac{a^{3}}{6}$。**

$$f''(a)=a-\sin a\ \gt\ 0\quad(a\gt0)\qquad\Longrightarrow\quad f'\ \textbf{严格增}$$

$$f'(0)=\cos0-1+0=0\qquad\Longrightarrow\quad f'(a)\ \gt\ 0\quad(a\gt0)\qquad\Longrightarrow\quad f\ \textbf{严格增}$$

$$f(0)=0\qquad\Longrightarrow\qquad f(a)\ \gt\ 0\quad(a\gt0)\qquad\blacksquare$$

**（注：`a-\sin a\gt0$` 对 `a\gt0$` 是标准的——`\sin$` 的凹性，或同样的两阶论证。）**

### 引理 B：`\cos a\lt1-\frac{a^{2}}{2}+\frac{a^{4}}{24}$ on `(0,\pi)$

**令 `h(a):=1-\frac{a^{2}}{2}+\frac{a^{4}}{24}-\cos a$。**

$$h'(a)=-a+\frac{a^{3}}{6}+\sin a=f(a)\ \gt\ 0\quad(\textbf{引理 A})\qquad h(0)=0$$

$$\Longrightarrow\qquad h(a)\ \gt\ 0\quad(a\gt0)\qquad\blacksquare$$

### 引理 C：`\big(1-\frac{a^{2}}{6}\big)^{3}\gt1-\frac{a^{2}}{2}+\frac{a^{4}}{24}$ for `0\lt a\lt3$

**精确展开（`(1-x)^3=1-3x+3x^2-x^3$`，`x=\frac{a^{2}}{6}$`）：**

$$\Big(1-\frac{a^{2}}{6}\Big)^{3}=1-\frac{a^{2}}{2}+\frac{a^{4}}{12}-\frac{a^{6}}{216}$$

**与右端作差：**

$$\frac{a^{4}}{12}-\frac{a^{6}}{216}-\frac{a^{4}}{24}=\frac{a^{4}}{24}-\frac{a^{6}}{216}=a^{4}\Big(\frac{1}{24}-\frac{a^{2}}{216}\Big)=\frac{a^{4}}{216}\big(9-a^{2}\big)$$

$$\Longrightarrow\qquad \gt0\ \iff\ a^{2}\lt9\ \iff\ a\lt3\qquad\blacksquare$$

### 引理 D：`a-\frac{a^{3}}{6}\gt0$` for `0\lt a\lt\sqrt{6}$

$$a-\frac{a^{3}}{6}=a\Big(1-\frac{a^{2}}{6}\Big)\ \gt\ 0\ \iff\ a^{2}\lt6\ \iff\ a\lt\sqrt6\qquad\blacksquare$$

---

## §3 装配

**取 `a\in(0,\frac{\pi}{2})$`。注意**

$$\frac{\pi}{2}=1.5708\ \lt\ \sqrt6=2.4495\ \lt\ 3$$

**⇒ 引理 C、D 的条件都满足。**

**由引理 A + D：`\sin a\gt a-\frac{a^{3}}{6}\gt0$`；由 `x\mapsto x^{3}$` 在 `(0,\infty)$` 严格增：**

$$\sin^{3}a\ \gt\ \Big(a-\frac{a^{3}}{6}\Big)^{3}=a^{3}\Big(1-\frac{a^{2}}{6}\Big)^{3}$$

**由引理 C：**

$$a^{3}\Big(1-\frac{a^{2}}{6}\Big)^{3}\ \gt\ a^{3}\Big(1-\frac{a^{2}}{2}+\frac{a^{4}}{24}\Big)$$

**由引理 B：**

$$a^{3}\Big(1-\frac{a^{2}}{2}+\frac{a^{4}}{24}\Big)\ \gt\ a^{3}\cos a$$

**连起来：**

$$\boxed{\ \sin^{3}a\ \gt\ a^{3}\cos a\qquad\Longleftrightarrow\qquad \Big(\frac{\sin a}{a}\Big)^{3}\ \gt\ \cos a\ }\qquad\blacksquare$$

---

## §4 数值核验（`[T]$`，`mem_guard`）

| 断言 | 数值 | 判 |
|---|---|---|
**引理 A `\min_a f$**` | `0$`（`a\to0$`） | ✓ |
**`(1-\frac{a^{2}}{6})^{3}=1-\frac{a^{2}}{2}+\frac{a^{4}}{12}-\frac{a^{6}}{216}$**` | `\max$` 差 `3.33\times10^{-16}$` | ✓ |
**引理 C `\min a^{4}/216\cdot(9-a^{2})$**` | `4.17\times10^{-38}\gt0$` | ✓ |
**引理 B `\min_a h$**` | `\approx0$`（`a\to0$`） | ✓ |
**结论 `\min_a\big[(\\frac{\sin a}{a})^{3}-\cos a\big]$**` | `-2.22\times10^{-16}$`（机器零） | ✓ |

**（网格 `200001$` 点，`EST PEAK 0.01 GB`，`peak=0MB`，`verdict=OK`。）**

---

## §5 余量（`[T]$`）

$$\frac{\pi}{2}=1.5708\qquad\textbf{vs}\qquad\sqrt6=2.449\qquad\textbf{vs}\qquad3$$

**⇒ 三条界都有**大量余量**：**

| 引理 | 需要 | 实际 | 余量 |
|---|---|---|---|
**D** | `a\lt\sqrt6$` | `1.5708$` | **`0.879$`** |
**C** | `a\lt3$` | `1.5708$` | **`1.429$`** |

$$\boxed{\ \textbf{⇒ 证明在更宽的区间 }(0,\sqrt6)\ \textbf{上仍成立}\ }$$

---

## §6 对分叉 3 的意义

**分叉 3 的 R39 把 `C_\infty$` 的上界归约成这个一元不等式。**若其归约链（R38 的 `G'\gt0$`、R39 的换元）无误，则：**

$$\boxed{\ C_\infty=\frac14-\frac{1}{\pi^{2}}\quad\textbf{由}\ [C]\ \textbf{升为}\ [T]\ }$$

**⚠️ 但仍**需要**其归约链的**逐环核验**：**

1. **R38：四维极大 ⇒ 单变量 `G'\gt0$`；**
2. **R39：`G'\gt0\iff(\sin a/a)^{3}\gt\cos a$`。**

**⇒ 本文只证**第 2 条的最后一环**（那个一元不等式），**不**声称整条链闭合。**

---

## §7 状态

| 件 | 判 |
|---|---|
**引理 A/B/C/D** | **`[T]$`（初等微积分）** |
**装配** | **`[T]$`** |
**`(\sin a/a)^{3}\gt\cos a$ on `(0,\pi/2)$**` | **`[T]$`** |
**更强：on `(0,\sqrt6)$**` | **`[T]$`** |
**`C_\infty=\frac14-\frac1{\pi^2}$ 的等式** | **`[T]$`（**若**分叉 3 的归约链无误）** |
