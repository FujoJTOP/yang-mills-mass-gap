# 分叉4 · 第 76 轮：**第 21 条线（`\|\widehat W_R\Omega\|$`）—— 它**就是** `(I3f)$` 的形式 (c)，但给出一个**具体的桥对象**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 76 轮 · 2026-11-28
> 状态: `[T]`（三条恒等式/识别）+ `[NG]$`（作为**界**） · 前置: `FORK4-R75`、`FORK4-R14`（形式 (c)）
> 若推翻某结论：无（新增）

---

## §1 本轮试的**新**路线（第 21 条线）：`\|\widehat W_R\Omega\|$`

---

## §2 `[T]$ 三条恒等式

### 2.1 `\|\widehat W_R\Omega\|^2=\mathrm{Var}(\widehat W_R)$`

**`\|\widehat W_R\Omega\|^2=\langle\widehat W_R^\dagger\widehat W_R\rangle$`。`\widehat W_R$`（Wilson 线对）厄米 ⇒ `=\langle\widehat W_R^2\rangle$`。**

**而**中心对称**（R56 §iii）给 `\langle\widehat W_R\rangle=0$`：**

$$\boxed{\ \|\widehat W_R\Omega\|^2\ =\ \langle\widehat W_R^2\rangle\ =\ \mathrm{Var}(\widehat W_R)\ \ge\ 0\ }$$

### 2.2 `\mathrm{Var}(\widehat W_R)\sim e^{-mR}$`

**由 L12（聚类）与形式 (c)：`\mathrm{Var}(\widehat W_R)=\sum_n|c_n(R)|^2$`，其中 `c_n(R)=\langle\Omega|\widehat W_R|n\rangle$`。**

**⇒ `[T]$：这是 `(I3f)$` 的**形式 (c)** 的**具体实现**：**

$$\boxed{\ \mathrm{Var}(\widehat W_R)\ \sim\ e^{-mR}\qquad(\textbf{即 }(c)\ \textbf{的 }\widehat W_R\ \textbf{版本})\ }$$

### 2.3 `[T]$ 方向的**判据**

$$\boxed{\ \mathrm{Var}(\widehat W_R)\ \le\ C\,e^{-\gamma R}\quad\forall R\ \Longrightarrow\ m\ \ge\ \gamma\ }$$

**⇒ 一个**正量**（`\mathrm{Var}\ge0$`）的**上界**给 `m$` 的**下界** —— 与定理 36（`Z_n$`）**同一结构**。**

---

## §3 `[NG]$ 作为**界**：与 `Z_n$` 同病

**`\mathrm{Var}(\widehat W_R)$` 与 `Z_n$` 是同一类对象：**

| 对象 | 空间 | 衰减率 |
|---|---|---|
**`Z_n-1$`** | **时间方向（`S^1_n$`）** | **`e^{-mn}$`** |
**`\mathrm{Var}(\widehat W_R)$`** | **空间方向（`R$`）** | **`e^{-mR}$`** |

$$\boxed{\ \textbf{⇒ 两者都}\textbf{是}「\textbf{某方向上的热力学对象}」\textbf{，其衰减率都是 }m;\ \textbf{都需要一个}\textbf{独立的上界}\ }$$

**⇒ 而 `R73$` 已证：`m$` 在 `\beta=\infty$` 平坦 ⇒ 微扰看不见 ⇒ **`\mathrm{Var}$` 的微扰部分也给不出指数界**。

**⇒ 第 21 条线作为**界**判 `[NG]$`（与 R61–R64 同一障碍）。**

---

## §4 ★ `[T]$ 但有一个**具体**的桥对象了

**R75 §5 把缺口命名为「跨扇区的桥」。本轮的 `\mathrm{Var}(\widehat W_R)$` **就是**那个桥的**具体形式**：**

$$\boxed{\ \underbrace{\widehat W_R\textbf{-扇区}}_{\mathrm{Var}(\widehat W_R)}\ \longleftrightarrow\ \underbrace{\textbf{真空扇区}}_{m}\qquad\textbf{通过 } e^{-mR}\ \textbf{连起来}\ }$$

**⇒ 桥**存在**（`[T]$`）；缺的是**桥的速率的上界**。**

**⇒ 这把 R75 的抽象缺口变成了**一个具体的、非负的、`[T]$` 定义的对象的速率问题**。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§2.1 `\|\widehat W_R\Omega\|^2=\mathrm{Var}(\widehat W_R)$** | **`[T]$`** |
**§2.2 `\mathrm{Var}(\widehat W_R)\sim e^{-mR}$（形式 (c) 的实现）** | **`[T]$`** |
**§2.3 `\mathrm{Var}\le Ce^{-\gamma R}\Rightarrow m\ge\gamma$** | **`[T]$`（方向正确）** |
**§3 与 `Z_n$` 同病（需独立上界）** | **`[T]$`** |
**§3 第 21 条线作为界 `[NG]$** | **`[T]$`** |
**§4 桥的**具体对象** = `\mathrm{Var}(\widehat W_R)$** | **`[T]$`** |
**§4 桥速率的**上界** | **`[U]$`（唯一缺口，现已是具体对象）** |
**`(I3f)$** | **`[U]$`** |

---

## §6 下一手（第 22 条线）

**由 §4，缺口现在是一个**具体对象的上界**：**

$$\boxed{\ \textbf{求 }C,\gamma:\quad \mathrm{Var}(\widehat W_R)\ \le\ C\,e^{-\gamma R}\quad(\textbf{弱耦合、}R\to\infty)\ }$$

**★ 关键新机会：`\mathrm{Var}(\widehat W_R)$` 是 `\langle\widehat W_R^2\rangle$` —— 一个**两点函数**（两条 Wilson 线），而 `Z_n$` 是 `n$` 点函数。**

**⇒ 两点函数的**所有**已知工具都可用（反射正性、OS 重构、谱表示）。**

**⇒ 下一轮（第 22 条线）的具体靶：**`\mathrm{Var}(\widehat W_R)$` 在反射正性下的**谱表示**，以及能否用**正性**给出上界。**

**⚠️ 但 R74 判据 (ii) 说「逐点/正性界 ⇒ 体积指数」。⇒ 先核 `\mathrm{Var}(\widehat W_R)$` 是否受 (ii) 限制。**

**关键区别：`\widehat W_R$` 是**局域**算子（一条线），不是整个系统的正性泛函 ⇒ 可能避开 (ii)。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \|\widehat W_R\Omega\|^2=\mathrm{Var}(\widehat W_R)\ \sim\ e^{-mR};\qquad \mathrm{Var}(\widehat W_R)\le Ce^{-\gamma R}\Rightarrow m\ge\gamma\ }$$

$$\boxed{\ \textbf{⇒ 缺口从抽象变具体}:\quad \textbf{桥}=\mathrm{Var}(\widehat W_R),\ \textbf{缺的是它的速率上界}\ }$$

**⇒ 本轮把 R75 的抽象缺口**具体化**为一个**非负、`[T]$ 定义、两点函数**的对象 `\mathrm{Var}(\widehat W_R)$`。**

**⇒ 它与 `Z_n$` 同构（方向不同），但**两点函数**的身份给了它更多工具。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \mathrm{Var}(\widehat W_R)\ \textbf{的谱表示与正性上界}.\ }$$
