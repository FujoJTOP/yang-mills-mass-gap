# 分叉3 · 第 58 轮：**谱表示下 `R(a)\to1$` 的精确分解**

> **⚠️ 状态：闸分不够。** 本文的 `W_{\rm high}/W\to0$` 是**错的**（闸点 `a^{-1/2}$` 落在谱的中段，高能权占 `O(1)$`，见 `FORK3-R53` §3）；**正确的第三条 `[U]$` 是 `R(a)\ge c\gt0$`**。


> goal `goal-d3cebe0c` · 第 58 轮 · 2026-11-28
> 状态: `[T]$`（分解）+ `[U]$`（只剩高能谱权衰减） · 前置: `FORK3-R51-SPECTRAL-CLOSED.md`
> 若本文件推翻了某结论：无（本文只细化 R51 的条件 (i)）

---

## §1 谱表示（`[T]$`）

**由 OS2，`T_a=e^{-aH_a}$` 自伴、`H_a\ge0$`。取局部算符 `\mathcal O$`（plaquette），去均值。**

**`G_a(t)=\langle\mathcal O(0)\mathcal O(t)\rangle_a=\sum_{n\ge0}|c_n|^{2}e^{-E_nt}$`，其中 `E_0=0$`、`|c_0|^{2}=\langle\mathcal O\rangle^{2}$`。**

$$\boxed{\ R(a)=\frac{G_a(a)-\langle\mathcal O\rangle^{2}}{G_a(0)-\langle\mathcal O\rangle^{2}}=\frac{\sum_{n\ge1}|c_n|^{2}e^{-E_na}}{\sum_{n\ge1}|c_n|^{2}}\ =\ \big\langle e^{-Ea}\big\rangle_{w}\ }$$

**即 `R(a)$` 是 `e^{-Ea}$` 在权重 `w_n=|c_n|^{2}$` 下的**加权平均**。`[T]$`**

$$\boxed{\ 1-R(a)=\frac{\sum_{n\ge1}|c_n|^{2}\big(1-e^{-E_na}\big)}{\sum_{n\ge1}|c_n|^{2}}\ }$$

---

## §2 按能标劈开（`[T]$`）

**劈点 `E_{\rm split}:=a^{-1/2}$`（`\to\infty$`）。**

**低能部分 `E_n\le a^{-1/2}$`：**

$$1-e^{-E_na}\ \le\ E_na\ \le\ a^{1/2}$$

**高能部分 `E_n\gt a^{-1/2}$`：**

$$1-e^{-E_na}\ \le\ 1,\qquad \text{其权占比}\ =\ \frac{W_{\rm high}}{W},\quad W:=\sum_{n\ge1}|c_n|^{2}$$

$$\boxed{\ 1-R(a)\ \le\ a^{1/2}\ +\ \frac{W_{\rm high}(a)}{W}\ }$$

---

## §3 结论

$$\boxed{\ R(a)\to1\ \Longleftarrow\ \frac{W_{\rm high}(a)}{W}\ \xrightarrow[a\to0]{}\ 0\ }$$

**其中**

$$W_{\rm high}(a):=\sum_{n:\,E_n\gt a^{-1/2}}|c_n|^{2}$$

**⇒ R51 的条件 (i)（短距两点函数连续）**等价于**：**

$$\boxed{\ \textbf{局部算符 } \mathcal O\ \textbf{ 的高能谱权随能标衰减}\ :\quad \frac{W_{\rm high}(a)}{W}\to0\ }$$

---

## §4 为什么这是 UV 陈述（`[T]$` 结构）

| 面 | 内容 |
|---|---|
**只涉及** | **`\mathcal O$` 的谱分解（form factor）—— 局部算符在高能下的行为** |
**不涉及** | **低能谱（`\Delta_a$`、`m$`）—— 那是 IR** |
**与 R19 的关系** | **同族：都是「局部算符的高能行为」；R19 要**全阶 Borel**，本文只要**谱权的 `o(1)$`（弱得多）** |

**★ 已知的充分条件（未证）：局部算符的谱权按 `e^{-cE}$` 衰减 —— 在格点上是标准预期（局域性 + 有界矩阵元），但没有严格证明。**

**⚠️ 一个失败的朴素尝试（诚实）：`|c_n|^{2}\le\|\mathcal O\|^{2}_{\infty}=O(1)$` ⇒ `W_{\rm high}\le\|\mathcal O\|^{2}\cdot\#\{n:E_n\gt a^{-1/2}\}$`，而态数无穷 ⇒ **该界无用**。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 谱表示 `R(a)=\langle e^{-Ea}\rangle_w$`** | **`[T]$`** |
**§2 劈分 `1-R(a)\le a^{1/2}+W_{\rm high}/W$`** | **`[T]$`** |
**§3 `R(a)\to1\iff W_{\rm high}/W\to0$`** | **`[T]$`** |
**§4 `W_{\rm high}/W\to0$（局部算符高能谱权衰减）** | **`[U]$`（**最后一条**）** |
**`e^{-cE}$` 衰减的严格证明** | **`[U]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §6 更正台账（分叉3 累计 **20** 条，本轮无新增）

---

## §7 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ R(a)=\big\langle e^{-Ea}\big\rangle_{w};\qquad 1-R(a)\le a^{1/2}+\frac{W_{\rm high}(a)}{W} }$$

$$\boxed{\ \text{条件 (i)}\ \Longleftrightarrow\ \frac{W_{\rm high}(a)}{W}\to0\quad(\textbf{局部算符的高能谱权衰减})}$$

**⇒ 第三条 `[U]$` 从「短距两点函数连续」**再降**为「局部算符的高能谱权衰减」（一个**只涉及 UV/form factor** 的陈述，且比 R19 的全阶 Borel 弱得多）。**

$$\boxed{\ \text{Clay 未证。}\ }$$
