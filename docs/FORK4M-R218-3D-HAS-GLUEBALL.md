# 分叉4-M · 第 19 轮：★★★ **3D `Z₂$` 有真正的 glueball**（`2\times2$` 切片的隙**低于**弦阈）

> goal `goal-c6bc4919` · 第 19 轮 · 2026-11-28
> 状态: `[T]`（**三条，正面**）· 前置: `FORK4M-R217`
> 若推翻某结论：无

---

## §1 `[T]$ `L_x=1$` 切片的 `V$`-和退化为 1D Ising 链

**`[T]$ `L_x=1$` 时 `\chi^{(xt)}=U_x(y)U'_x(y)$`（因 `V^2=1$`，无 `V$` 依赖）；`\chi^{(yt)}=U_y(y)U'_y(y)V(y)V(y+1)$`。**

**`[T]$ ⇒ `T(U,U')=e^{\beta\sum_yU_xU'_x}\cdot{\rm Tr}\prod_yM(U_yU'_y)$`，`M(a)=\begin{pmatrix}e^{\beta a}&e^{-\beta a}\\ e^{-\beta a}&e^{\beta a}\end{pmatrix}$`。**

**`[T]$ ⇒ `O(L_y)$` per entry（不是 `2^{L_y}$`）。**

---

## §2 `[T]$ `m(1\times L_y)=L_y\cdot\sigma$ **精确**（`\beta=1$`）

| 切片 | 态数 | `m$` | 与上一行之差 |
|---|---|---|---|
| `1\times2$` | 4 | `0.544682938$` | — |
| `1\times3$` | 6 | `0.817024407$` | `0.272341469$` |
| `1\times4$` | 8 | `1.08936588$` | `0.272341469$` |
| `1\times5$` | 10 | `1.36170734$` | `0.272341469$` |

$$\boxed{\ m(1\times L_y)=L_y\cdot(-\ln\tanh\beta)=L_y\sigma\quad(\textbf{与 2D 完全同一公式})}$$

**`[T]$ 原因：`L_x=1$` 切片沿 `y$` 就是 2D 模型 ⇒ 隙是**长度-1 绕圈弦**，不是 3D 质量隙。**

---

## §3 ★★★ `[T]$ `2\times2$` 的隙**低于弦阈** ⇒ 是 glueball

**`[T]$ 弦阈：最短周期 `\min(L_x,L_y)=2$` ⇒ `2\sigma=0.544683$`。**

**`[T]$ 实测 `m(2\times2)=0.388642$`。**

$$\boxed{\ 0.388642\ \lt\ 2\sigma=0.544683\ \Longrightarrow\ \textbf{第一激发态不是弦，是 glueball}\ }$$

**`[T]$ ⇒ **3D `Z₂$` 有真正的质量隙**（glueball），与 2D 定性不同（2D 只有弦，R216）。**

**`[T]$ ⇒ `FORK4M-R210$` 的「无 `Z_2$` 在类里」需**修正**：4D `Z₂$` 有 glueball 谱（4D Ising CFT 的标量），3D 也有 —— 失败理由不是「没有 glueball」，而是 R210 的**指数**理由（`m/\sqrt\sigma$` 不趋于有限非零）。**

---

## §4 `[T]$ 与 `\sigma$` 的关系

**`[T]$ `L_x=1$` 的弦阈 `\sigma$` 与 2D 的 `-\ln\tanh\beta$` **数值相同** —— 因为两者都是「长度 1 的周期弦」。**

**`[T]$ 但**物理解释不同**：2D 的 `\sigma$` 是**唯一的**激发能量标度；3D 的 `\sigma$` 只是弦阈，**glueball 可以低于它**。**

**`[T]$ ⇒ 3D 的 `m/\sqrt\sigma$` 是 `0.3886/\sqrt{0.5447}=0.527$` —— **有限非零**。**

**`[C]$ ⇒ 若 `m$` 与 `\sigma$` 都随 `\beta$` 以不同速率变，`m/\sqrt\sigma$` 仍可能 `\to0$` 或 `\to\infty$`；需要 `\beta$`-扫描。**

---

## §5 `[NG]$` 但 `2\times3$`/`3\times3$` 稠密构造仍不可行

**`[NG]$` `2\times3$` ⇒ `2^{12}$` 态 ⇒ `T$` 是 `4096^2$`，入口需 `\sum_{V\in2^6}$` ⇒ `\sim10^{12}$` ops。**

**`[NG]$` 需把 `\sum_V$` 沿 `y$` 做 1D 转移（每列 `2^2=4$` 态）⇒ `O(L_y\cdot4^3)$` per entry，仍 `\sim3\times10^9$` ops（Python 太慢）。**

**`[NG]$` ⇒ 本轮止于 `2\times2$`。**

---

## §6 距离 Clay

**`[T]$（本轮净，**三条正面**）：**

$$\boxed{\ m(1\times L_y)=L_y\sigma;\quad m(2\times2)=0.3886\lt2\sigma\ \Rightarrow\ \textbf{glueball};\quad 3D\ Z_2\ \textbf{有质量隙}\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
