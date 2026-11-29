# 构造性场论 · CF72：**`T^{-1}$` 路线的抵消**必须来自 `K^{-1}$` 的非对角结构**

> goal `goal-ccf82ca9` · 第 92 轮 · 2026-11-29
> 状态: `[T]`（**定位**）· 前置: `CF66`、`CF67`
> 若本文件推翻了某结论：**细化 `CF66$ §3 的机制（不是"反相关"，而是非对角结构）**

---

## §1 `[T]$ 对角近似

**`[T]$ `K[U,V]=\prod_x\mathcal K(W_x,V_x)$`，`(W_x,V_x)$` 是 `V_\ell U_\ell^{-1}$` 的函数。**

**`[T]$ `V=U$` ⇒ overlap `=1$` ⇒ `W_x=d_s=3$`、`V_x=0$` ⇒ `\mathcal K(3,0)$` **是常数**。**

**`[T]$ ⇒ `K$` 的对角元 `= \mathcal K(3,0)^{N_s}$`，与构型无关。**

**`[T]$ 若 `K$` 近似对角（`K\approx\mathcal K(3,0)^{N_s}\cdot\mathbb 1$`），则**

$$\langle\psi,K^{-2}\psi\rangle\ \approx\ \frac{\|\psi\|^2}{\mathcal K(3,0)^{2N_s}}$$

**`[T]$ 而 `\|\psi\|^2=\langle q^2e^{\beta\mathcal S}\rangle_0\sim e^{12\beta L^4}$`（`CF67` §1）。**

$$\boxed{\ \textbf{⇒ 对角近似给 }e^{12\beta L^4};\quad \textbf{无抵消。}\ }$$

---

## §2 `[T]$ 所以抵消必须在 `K^{-1}$` 的非对角部分

**`[T]$ 写 `K=D+O$`（`D$` 对角、`O$` 非对角）。**

**`[T]$ `K^{-1}=D^{-1}-D^{-1}OD^{-1}+\cdots$`。**

**`[T]$ `\langle\psi,K^{-2}\psi\rangle=\frac{\|\psi\|^2}{D^2}-2\frac{\langle\psi,O\psi\rangle}{D^3}+\cdots$`**

**`[T]$ ⇒ 需要 `\langle\psi,O\psi\rangle$` 与 `\|\psi\|^2$` **同阶或更大**（差 `e^{186\beta}$` 的抵消）。**

**`[T]$ 而 `O$` 的矩阵元 `\le K$` 的矩阵元 `\sim e^{\beta\sqrt{W^2+V^2}}$`（`CF5`）。**

**`[T]$ ⇒ 抵消的机制是 `\psi$` 在 `O$` 的核上的**符号振荡**。**

---

## §3 `[T]$ 符号振荡在哪里

**`[T]$ `O[U,V]=K[U,V]$`（`U\ne V$`），而 `K\ge0$`（`CF1`/`FORK5` 的 `K\ge0$` 逐元）。**

**`[T]$ ⇒ **`K$` 无非对角符号**（全正）。**

**`[T]$ ⇒ `\langle\psi,O\psi\rangle=\sum_{U\ne V}\psi(U)K(U,V)\psi(V)$` 的符号由 `\psi$` 的符号决定。**

**`[T]$ `\psi=M_f^{-1}q$`，而 `M_f^{-1}>0$`、`q\in[-1,1]$`。**

**`[T]$ ⇒ `\psi$` 的符号 = `q$` 的符号 ⇒ **在 `q<0$` 的构型上取负**。**

**`[T]$ 而 `q_P<0$` ⟺ 该 plaquette 反平坦。**

**`[T]$ ⇒ 需要 `q<0$` 的构型与 `q>0$` 的构型贡献**相消**。**

**`[U]$ 定量 —— 未做。**

---

## §4 `[T]$ 一个必须核的量

**`[T]$ `\langle\psi,O\psi\rangle/\|\psi\|^2$` —— 若它 `\to0$`，则 `CF66$` 的路线**结构性**失效（因为对角项 `e^{12\beta L^4}$` 无法被抵消）。**

**`[T]$ 用 `\langle\psi,O\psi\rangle=\langle\psi,(K-D)\psi\rangle=\langle\psi,K\psi\rangle-\|\psi\|^2D$`。**

**`[T]$ ⇒ `\frac{\langle\psi,O\psi\rangle}{\|\psi\|^2}=\frac{\langle\psi,K\psi\rangle}{\|\psi\|^2}-D$。**

**`[T]$ ⇒ 需要 `\langle\psi,K\psi\rangle/\|\psi\|^2\gg D$`。**

**`[T]$ `D=\mathcal K(3,0)^{N_s}$`、`N_s=L^3$`。**

**`[U]$ `\langle\psi,K\psi\rangle$` 未算。**

---

## §5 `[T]$ 这一轮的净结果

**`[T]$ 把 `CF66$ 的"反相关"启发**精确化为**：抵消必须来自 `K^{-1}$` 的非对角项，而 `K$` 全正 ⇒ 符号来自 `\psi$` 的 `q$`-符号。**

**`[T]$ ⇒ 具体的可算量：`\langle\psi,K\psi\rangle/\|\psi\|^2$` 与 `D=\mathcal K(3,0)^{N_s}$` 的比。**

**`[U]$ 未算。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`K$` 对角元 = `\mathcal K(3,0)^{N_s}$`（常数）** | **`[T]`** |
**对角近似给 `e^{12\beta L^4}$`，无抵消** | **`[T]`** |
**抵消必须来自 `K^{-1}$` 的非对角项** | **`[T]`** |
**`K$` 全正 ⇒ 符号来自 `\psi$` 的 `q$`-符号** | **`[T]`** |
**`\langle\psi,K\psi\rangle/\|\psi\|^2$`** | **`[U]`** |
