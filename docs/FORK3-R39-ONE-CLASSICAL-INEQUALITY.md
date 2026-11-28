# 分叉3 · 第 39 轮：**★ `C_\infty=\frac14-\frac{1}{\pi^{2}}$ 的上界归约成**一个一元不等式** —— `(\frac{\sin a}{a})^{3}\gt\cos a$`

> 分叉3（goal `goal-d3cebe0c`）。R38 把四维极大问题压成单变量 `G'\gt0$`。
> **本轮把 `G'\gt0$` 再压成一个**干净的经典不等式**：`(\sin a/a)^{3}\gt\cos a$（`a\in(0,\pi/2)$`）。**

---

## §1 归约链（`[T]$`）

### 1.1 `G'\gt0$` 的等价形式

**`G(S)=\frac1S-\frac1{h(S)}$`，`G'=\frac{S^{2}h'(S)-h(S)^{2}}{S^{2}h(S)^{2}}$。**

$$\boxed{\ G'\gt0\ \iff\ S^{2}h'(S)\ \gt\ h(S)^{2}\ }$$

### 1.2 换元 `S=\sin^{2}a$`

**`h(S)=a^{2}$`、`\frac{dS}{da}=\sin2a$、`h'(S)=\frac{2a}{\sin2a}$：**

$$S^{2}h'(S)=\sin^{4}a\cdot\frac{2a}{2\sin a\cos a}=\frac{a\sin^{3}a}{\cos a}$$

**条件 `S^{2}h'\gt h^{2}$`：**

$$\frac{a\sin^{3}a}{\cos a}\ \gt\ a^{4}\qquad\Longleftrightarrow\qquad \sin^{3}a\ \gt\ a^{3}\cos a$$

$$\boxed{\ \Longleftrightarrow\qquad \Big(\frac{\sin a}{a}\Big)^{3}\ \gt\ \cos a\qquad\big(a\in(0,\pi/2)\big)\ }$$

---

## §2 数值核验（`[T]$`，数值）

**`(\sin a/a)^{3}-\cos a$` 在 `(0,\pi/2)$` 的 `400001$` 个点上：**

$$\min\ =\ -3.33\times10^{-16}\quad(\textbf{机器零，在 } a\to0\ \textbf{处})$$

| `a$` | `(\sin a/a)^{3}$` | `\cos a$` | 差 |
|---|---|---|---|
`0.1$` | `0.9950107379$` | `0.9950040832$` | `+6.655\times10^{-6}$` |
`1.0$` | `0.5958230076$` | `0.5403020047$` | `+5.552\times10^{-2}$` |
`\pi/2$` | `0.2580122755$` | `0$` | `+2.580\times10^{-1}$` |

**小 `a$` 的 `a^{4}$` 系数：**

$$\frac{(\sin a/a)^{3}-\cos a}{a^{4}}\ \to\ \frac{1}{40}+\frac{1}{12}-\frac{1}{24}\ =\ \frac{1}{15}\ =\ 0.066667$$

**（实测 `a=10^{-3}$` 给 `0.067057$` ✓）**

---

## §3 为什么还没证（但它现在**只是一元不等式**）

### 3.1 已证的 `[T]$` 部分

**取对数：`f(a):=3\ln\sin a-\ln\cos a-3\ln a$`，`f(0^{+})=0$`。**

$$f'(a)=3\cot a+\tan a-\frac3a$$

**`f'\gt0$` 等价于 `2a(1+2\cos^{2}a)\gt3\sin2a$`。**

**小 `a$`：`2a(1+2\cos^{2}a)-3\sin2a=\frac{8}{15}a^{5}+O(a^{7})\gt0$` ✓**

**`a\to\pi/2$`：`f'\to+\infty\gt0$` ✓**

**⇒ `f'\gt0$` 在两端成立 `[T]$`；中间需要额外论证。**

### 3.2 缺口

$$\boxed{\ \textbf{缺的是一行：}\ f'(a)\gt0\ \textbf{在整段 } (0,\pi/2)\ \textbf{上}\ }$$

**等价形式 `2a(1+2\cos^{2}a)\gt3\sin2a$` 是一个**经典型**的一元不等式（无参数、无维度）。**

---

## §4 主结论

$$\boxed{\ C_\infty=\frac14-\frac{1}{\pi^{2}}\qquad\Big[\textbf{下界 }[T];\ \textbf{上界 }[C]\ \textbf{现只差 } \big(\tfrac{\sin a}{a}\big)^{3}\gt\cos a\Big] }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 归约链（`G'\gt0\iff S^{2}h'\gt h^{2}\iff(\sin a/a)^{3}\gt\cos a$）** | **`[T]$`** |
**§2 数值：`400001$` 点，min `=-3.3\times10^{-16}$`（机器零）** | **`[T]$`（数值）** |
**§2 `a^{4}$` 系数 `=1/15$`** | **`[T]$`** |
**§3.1 `f'\gt0$` 在两端（小 `a$` 的 `\frac{8}{15}a^{5}$`、`\pi/2$` 处 `\to\infty$）** | **`[T]$`** |
**§3.2 `f'\gt0$` 在整段** | **`[C]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §6 更正台账（分叉3 累计 **18** 条，本轮无新增）

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ C_\infty=\frac14-\frac{1}{\pi^{2}}\ \Longleftarrow\ \Big(\frac{\sin a}{a}\Big)^{3}\gt\cos a\quad(a\in(0,\pi/2)) }$$

$$\boxed{\ \textbf{等价形式}:\ 2a(1+2\cos^{2}a)\gt3\sin2a;\qquad \textbf{小 }a\textbf{ 的差}=\frac{8}{15}a^{5}+O(a^{7}) }$$

**⇒ `C_\infty$` 的证明现在只差**一个经典的一元不等式**（无参数、无维度）。**
**⇒ 这是本项目在 Theorem 14 上能给出的最锐形式。**

$$\boxed{\ \text{Clay 未证。}\ }$$
