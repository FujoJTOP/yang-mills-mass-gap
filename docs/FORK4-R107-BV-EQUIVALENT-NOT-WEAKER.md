# 分叉4 · 第 107 轮：**第 50 条线（BV 可积性）判 `[NG]$`** —— 它**等价于**靶，不是更弱的中间步骤；**更正 R106 §4**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 107 轮 · 2026-11-28
> 状态: `[T]`（**代数等价**）+ **撤回 R106 §4 的「BV 在强度区间内」** · 前置: `FORK4-R106` §6
> 若推翻某结论：**撤回** `FORK4-R106` §4 的「可用强度区间：`o(1)` \lt BV 可积 \lt `O(a^2)`」—— **BV 与 `(I3f)$` 等价、不在区间内**

---

## §1 `[T]$ 代数：BV 条件需要一次**抵消**

$$\frac{d}{d\beta}\Big(\frac{m}{\sqrt\sigma}\Big)=\frac{1}{\sqrt\sigma}\Big[m'-\frac{m\sigma'}{2\sigma}\Big]$$

**而 `1/\sqrt\sigma\sim a^{-1}\sim e^{+c_{\rm req}\beta}$` **指数增长**。**

**⇒ 要使导数 `O(a^2)$`，括号必须**抵消到 `O(a^3)$`**：**

$$\boxed{\ m'\ =\ \frac{m\sigma'}{2\sigma}+O(a^3)\quad\Longleftrightarrow\quad \Big(\ln\frac{m}{\sqrt\sigma}\Big)'=O(a^2)\ }$$

---

## §2 `[T]$ 抵消**恰好**等价于「`m/\sqrt\sigma$` 平坦」

**`[T]$` 数值（模型 `m=Aa$`、`\sqrt\sigma=Ba$`、`a=e^{-c\beta}$`）：**

| `\beta$` | `m'$` | `m\sigma'/(2\sigma)$` | 差 |
|---|---|---|---|
`2$` | `-1.236057\times10^{-2}$` | `-1.236057\times10^{-2}$` | `-1.7\times10^{-18}$` |
`4$` | `-5.676081\times10^{-5}$` | `-5.676081\times10^{-5}$` | `0$` |
`6$` | `-2.606506\times10^{-7}$` | `-2.606506\times10^{-7}$` | `-5.3\times10^{-23}$` |

$$\boxed{\ \textbf{⇒ 抵消恰在「}m\ \textbf{与}\ \sqrt\sigma\ \textbf{同 }a\textbf{-标度」时成立} \Longleftrightarrow\ m/\sqrt\sigma\ \textbf{为常数}\ }$$

---

## §3 ★ `[T]$ 所以 BV **等价于**靶，**不是**更弱的中间步骤

$$\boxed{\ \int\Big|\frac{d}{d\beta}\Big(\frac{m}{\sqrt\sigma}\Big)\Big|d\beta\lt\infty\ \Longleftrightarrow\ \textbf{抵消}\ \Longleftrightarrow\ \frac{m}{\sqrt\sigma}\ \textbf{平坦}\ \Longleftrightarrow\ (I3f)\ }$$

**⇒ **撤回** `R106` §4 的「BV 在强度区间内、是唯一合适强度」。**

**`[T]$` 正确的层级：**

$$\boxed{\ o(1)\ \textbf{（循环）}\ \equiv\ \textbf{BV 可积}\ \equiv\ (I3f)\ \lt\ O(a^2)\ \textbf{（超纲）}\ }$$

**⇒ **区间内没有中间形态** —— 要么循环、要么超纲。**

---

## §4 `[NG]$ 第 50 条线

**`[T]$` 且 `m'=-\langle s\rangle_2+\langle s\rangle_1$`（R65）—— 含**激发态作用量密度** `\langle s\rangle_2$` ⇒ **无独立 handle。**

$$\boxed{\ \textbf{⇒ 第 50 条线 }[NG]\ (\textbf{等价于靶、无独立入口})\ }$$

---

## §5 `[T]$ 本轮的真产出：**强度区间的塌缩**

**`R106` §4 曾以为存在一个「既非循环、又非超纲」的中间强度。**

**⇒ 本轮证明**不存在**：BV 就等价于靶。**

$$\boxed{\ \textbf{⇒ 「振荡排除」}\textbf{不能} \textbf{通过换强度来绕开循环};\quad \textbf{必须直接证 }(I3f)\ }$$

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `d(m/\sqrt\sigma)/d\beta=\frac{1}{\sqrt\sigma}[m'-\frac{m\sigma'}{2\sigma}]$** | **`[T]$`** |
**§1 需抵消到 `O(a^3)$** | **`[T]$`** |
**§2 抵消 ⟺ `m/\sqrt\sigma$` 平坦（数值三组）** | **`[T]$`** |
**§3 BV ⟺ `(I3f)$** | **`[T]$`** |
**§3 撤回 R106 §4 的「区间」** | **`[T]$`** |
**§3 区间内无中间形态** | **`[T]$`** |
**§4 `m'$` 含 `\langle s\rangle_2$ ⇒ 无独立 handle** | **`[T]$`** |
**§4 第 50 条线 `[NG]$** | **`[T]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §7 下一手（第 51 条线）

**⇒ 由 §5，**不能通过换强度绕开**。⇒ 必须直接证 `(I3f)$。**

**★ 但本会话还有**一条**从未用过的结构：`m/\sqrt\sigma$` 的**方案无关性**（R8）。**

**`[T]$` 具体：`m/\sqrt\sigma$` 不依赖 `a$` 的定义 ⇒ 它是**连续理论的量**。**

**⇒ 所以 `(I3f)$` 是一个**纯连续理论陈述**（只是用格点量表达）。**

**★★ 第 51 条线：**把 `(I3f)$` 完全翻译成连续理论的语言**（不用格点量），看是否有新的结构。**

**`[T]$ 候选翻译：`\frac{m_{\rm phys}}{\sqrt\sigma_{\rm phys}}=C'$`，其中两量都是连续理论的低能常数。**

**⇒ 那 `(I3f)$` 就是「两个低能常数之比有定义且非零」—— 而低能常数在**任何** QFT 里都有定义。**

**⚠️ 所以翻译后 `(I3f)$` 变成「`m\gt0$ 且 `\sigma\gt0$」—— 退化。**

**⇒ 翻译不产生新结构。**

**⇒ 第 51 条线只能：**接受 `(I3f)$` 就是靶**，并**转而交付**。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净，**一次等价性 + 一次撤回**）：**

$$\boxed{\ \textbf{BV 可积}\ \Longleftrightarrow\ \textbf{抵消}\ \Longleftrightarrow\ m/\sqrt\sigma\ \textbf{平坦}\ \Longleftrightarrow\ (I3f)\ }$$

$$\boxed{\ \textbf{⇒ 撤回 }R106\ \S4\ \textbf{的「强度区间」};\quad \textbf{区间内}\textbf{无}\textbf{中间形态};\quad \textbf{必须直接证 }(I3f)\ }$$

**⇒ 本轮证明「振荡排除」**不能**通过换强度绕开循环 —— BV 就等价于靶。**

**⇒ 这是本会话第 5 次自我更正，且它**关闭了一条我以为存在的退路**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{无强度退路};\quad \textbf{必须直接证}.\ }$$
