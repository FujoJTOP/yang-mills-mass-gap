# 分叉4 · 第 75 轮：**第 20 条线（面积律 + 反射正性 ⇒ 隙）判 `[NG]$`** —— 它归约回 R55 的上界

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 75 轮 · 2026-11-28
> 状态: `[T]`（谱表示 + 面积律的谱含义）+ `[NG]$`（第 20 条线） · 前置: `FORK4-R55`（静势界）、`FORK4-R74`（三判据）
> 若推翻某结论：无（新增）

---

## §1 本轮试的**新**路线（第 20 条线）：**面积律 + 反射正性 ⇒ 隙**

**动机**（R74 §5）：造一个**新蕴含**，且不先算谱量（避开判据 (iii)）。**

---

## §2 `[T]$ 谱表示（反射正性给的正性）

**由反射正性与谱分解：**

$$\langle W(R,T)\rangle\ =\ \int_0^1\lambda^T\,d\mu_R(\lambda)\qquad(\mu_R\ \textbf{是 }[0,1]\ \textbf{上的正测度})$$

**`[T]$`：这是 `\widehat W_R$` 在真空扇区谱测度的矩。**

---

## §3 `[T]$ 面积律的**谱含义**

**面积律 `\langle W(R,T)\rangle\le e^{-\sigma RT}$`（`T$` 大）⇒**

$$\int_0^1\lambda^Td\mu_R(\lambda)\ \le\ e^{-\sigma RT}\ \forall T\ \Longrightarrow\ \operatorname{supp}\mu_R\ \subseteq\ \big[0,\ e^{-\sigma R}\big]$$

$$\boxed{\ \textbf{⇒ 与 }\widehat W_R\ \textbf{耦合的所有态的能量}\ \ge\ \sigma R\ }$$

**⇒ 这正是静势的下界 `V(R)\ge\sigma R$`（与 `FORK4-R55` §3 一致）。**

---

## §4 `[NG]$ 为什么这**不**给隙：归约回上界

$$\boxed{\ \sigma R\ \le\ V(R)\ =\ \min_{n:\ c_n(R)\ne0}E_n\quad\textbf{而}\quad m\ =\ \min_{\text{all }n\ne0}E_n\ \le\ V(R)\ }$$

**⇒ 面积律给的是**子族**的**下界** `\ge\sigma R$`；而 `m$` 是**全体**的**最小值** ⇒ 只能得**

$$\boxed{\ m\ \le\ V(R)\qquad(\textbf{上界，}\ R55\ \textbf{已给})}$$

**⇒ 第 20 条线**归约回** R55 的上界（且 R55 还有 `\mu$` 的 perimeter 发散）。**

**⇒ 判 `[NG]$`。**

### 4.1 `[T]$ 为什么「子族下界 ⇒ 全体下界」不可能

**`m$` 是**全体**的最小值。任何「某一子族有下界」的陈述，**在逻辑上**只能给 `m\le$` 该下界。**

$$\boxed{\ \textbf{⇒ 这是 L14（}m\ \textbf{是极大值}）的}\textbf{第四次现身}\ \textbf{（前三次：R37 变分、R55 静势、R57-A）}\ }$$

---

## §5 `[T]$ 面积律的**反方向**（唯一的出路）

**逆否：`m=0\Rightarrow\sigma=0$`（无隙 ⇒ 无面积律）。**

**`[T]$`：若谱无隙（`\operatorname{supp}\mu_R$` 触到 `\lambda=1$`），则 `\int\lambda^Td\mu_R$` **不**指数衰减 ⇒ 无面积律 ✓**

**⇒ **这条蕴含是 `[T]$ 的**（且方向正确）：**

$$\boxed{\ \textbf{面积律}\ \Longrightarrow\ \operatorname{supp}\mu_R\ \textbf{整体}\textbf{远离 }\lambda=1\quad(\textbf{以 }\sigma R\ \textbf{为速率})\ }$$

**⚠️ 但它仍然只说 `\widehat W_R$`-扇区，**不说真空扇区**。**

**⇒ 缺的正是「从一个扇区跨到另一个扇区」的桥 —— 而那正是 R12 §1 说的「不同扇区」。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§2 谱表示 `\langle W\rangle=\int\lambda^Td\mu_R$** | **`[T]$`** |
**§3 面积律 ⇒ `\operatorname{supp}\mu_R\subseteq[0,e^{-\sigma R}]$** | **`[T]$`** |
**§3 即 `V(R)\ge\sigma R$`** | **`[T]$`（与 R55 一致）** |
**§4 `m\le V(R)$` 上界（归约回 R55）** | **`[T]$`** |
**§4 L14 的第四次现身** | **`[T]$`（结构）** |
**§5 逆否 `m=0\Rightarrow\sigma=0$** | **`[T]$`** |
**§5 缺「跨扇区的桥」** | **`[U]$`** |
**§4 第 20 条线 `[NG]$** | **`[T]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §7 下一手（第 21 条线）

**§5 已把缺口命名：**跨扇区的桥**。**

**`[T]$` 两个扇区：真空扇区（`m$`）与 `\widehat W_R$`-扇区（`V(R)$`）。**

**★ 候选桥（从未试过）：**`\widehat W_R$` 本身作为**算子**在真空扇区的作用** —— 即 `\|\widehat W_R\Omega\|$` 的衰减。**

**`[T]$`：`\|\widehat W_R\Omega\|^2=\langle W^\dagger W\rangle=\langle W(2R,0)\rangle$`-型（同一时间片的两个环的关联）。**

**⇒ 若 `\|\widehat W_R\Omega\|$` 小，则 `\widehat W_R\Omega$` 与真空间的交叠小 ⇒ 有桥。**

**⇒ 下一轮（第 21 条线）：**算 `\|\widehat W_R\Omega\|$` 与它的 `R$`-依赖**，看能否把 `m$` 与 `V(R)$` 连起来。**

**⚠️ 但 `\|\widehat W_R\Omega\|` 是个**测试向量**的量 ⇒ 判据 (iii) 警告。**⇒ 下一轮先核它是否落入 (iii)。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \langle W(R,T)\rangle=\int_0^1\lambda^Td\mu_R(\lambda);\quad \textbf{面积律}\iff\operatorname{supp}\mu_R\subseteq\big[0,e^{-\sigma R}\big]\ }$$

$$\boxed{\ \textbf{⇒ }V(R)\ge\sigma R\quad\textbf{但 }m\le V(R)\quad\Longrightarrow\quad \textbf{只得上界（L14 第四次）}\ }$$

**⇒ 本轮判掉第 20 条线，并把缺口**精确命名**为「**跨扇区的桥**」（`\widehat W_R$`-扇区 ↔ 真空扇区）。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \|\widehat W_R\Omega\|\ \textbf{与 }m\ \textbf{的桥（第 21 条线）}.\ }$$
