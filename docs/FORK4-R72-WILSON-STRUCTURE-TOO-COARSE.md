# 分叉4 · 第 72 轮：**Wilson 特有结构给出逐点界但太粗**（第 17 条线 `[NG]$`）+ 转到 **Borel 奇点**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 72 轮 · 2026-11-28
> 状态: `[T]`（Wilson 结构 + 锐化形式）+ `[NG]$`（第 17 条线） · 前置: `FORK4-R71` §5、`FORK4-R14`（L6）、`FORK4-R65`（求和规则）
> 若推翻某结论：无（新增）

---

## §1 本轮试的**新**路线（第 17 条线）：**Wilson 作用量的具体形式**

### 1.1 `[T]$ Wilson 特有结构（公理化拿不到的三条）

| # | 结构 | 内容 |
|---|---|---|
`W1$` | **每 plaquette 只依赖 4 条链** | `S_W=\beta\sum_{\rm pl}(1-\tfrac12{\rm tr}U_{\rm pl})$` |
`W2$` | **逐点界** | `0\le 1-\tfrac12{\rm tr}U_{\rm pl}\le 2` ⇒ `0\le s\le 2\beta` |
`W3$` | **Bianchi 恒等式** | 绕一个立方体的 6 个 plaquette 之积 `=1$` |

### 1.2 `[NG]$ 但三条都**不鉴别**自由场

$$\boxed{\ \textbf{W1/W2 在 Gaussian 极限下同样成立};\quad \textbf{W3 是}\textbf{运动学}\textbf{的（自由场也满足）}\ }$$

**⇒ 第 17 条线的**直接**用法失败。**

### 1.3 `[T]$ 逐点界的**定量**后果（太粗）

**由 R65 的求和规则 `m(\beta)=\int_\beta^\infty(P_2-P_1)d\beta'$` 与 W2（`P_k\in[0,2]$` 每 plaquette）：**

$$\boxed{\ 0\ \le\ P_2-P_1\ \le\ 2\quad(\textbf{每 plaquette})\ \Longrightarrow\ m(\beta)\ \le\ 2\int_\beta^\infty d\beta'\ \textbf{（发散，无用）}\ }$$

**⇒ 逐点界**不能**给出有用的 `m$` 界。**

---

## §2 `[T]$ 锐化：`(I3f)$` 的**精确指数形式**

**由 L6（`FORK4-R14`）：所需指数率精确为 `c_{\rm req}=1/(8b_0)=2.6917102912$`。**

$$\boxed{\ \textbf{(I3f)}\ \Longleftrightarrow\ m(\beta)\ \sim\ C\,e^{-c_{\rm req}\,\beta}\qquad(\beta\to\infty)\ }$$

**⇒ 这是 `(I3f)$` 的**最锐**形式：不只是「`m\gt0$`」，而是「`m$` 以**指定的**指数率衰减」。**

**⚠️ 与 `FORK4-R51` 的 Bogomolny 一起：`c_{\rm req}=2.6917$` **低于**瞬子作用量 `2\pi^2=19.7392$` ⇒ **不是瞬子型的指数**。**

---

## §3 `[T]$ 为什么逐点界必然太粗（结构性理由）

$$\boxed{\ \textbf{逐点界只给 }\|P_2-P_1\|_\infty\le2;\quad \textbf{而 }m\sim e^{-c\beta}\ \textbf{是指数小};\quad \textbf{从 }O(1)\ \textbf{的界拿不到指数小的量}\ }$$

**⇒ 任何**只用量级/逐点界**的路线都**注定**失败（与 R57-B 的「体积指数」、R69 的「广延」同族）。**

**⇒ 这是**第四个**结构性失败模式：**界太粗，量级不匹配**。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.1 Wilson 三条特有结构** | **`[T]$`** |
**§1.2 三条都不鉴别自由场** | **`[T]$`** |
**§1.3 逐点界 ⇒ 发散** | **`[T]$`** |
**§2 `(I3f)\iff m\sim Ce^{-c_{\rm req}\beta}$** | **`[T]$`（L6）** |
**§2 与 Bogomolny 并置：非瞬子型** | **`[T]$`（R51）** |
**§3 第四个失败模式（量级不匹配）** | **`[T]$`** |
**§3 第 17 条线 `[NG]$** | **`[T]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §5 下一手（第 18 条线）：**Borel 奇点**

**由 §2，`(I3f)$` 要求 `m(\beta)\sim Ce^{-c_{\rm req}\beta}$`。而 `m$` 的**微扰展开**是 `1/\beta$` 的渐近级数。**

$$\boxed{\ \textbf{非微扰项 }e^{-c\beta}\ \textbf{在 Borel 平面里}\textbf{对应 }t=c\ \textbf{处的奇点}\ }$$

**⇒ **第 18 条线的具体靶**：**

$$\boxed{\ \textbf{Borel 变换 }B[m](t)\ \textbf{是否在 }t=c_{\rm req}=2.6917\ \textbf{有奇点？}\ }$$

**`[T]$` 为什么这条**可能**可行：**

1. **Borel 奇点的位置由**微扰系数的大 `n$` 行为**决定（`a_n\sim n!\,c^{-n}$`），而 `a_n$` **可算**（有限阶微扰）；**
2. **`c_{\rm req}=1/(8b_0)$` 是一个**纯数**，可能正好是某个已知的**重整子（renormalon）**位置；**
3. **若 `B[m]$` 在 `t=c_{\rm req}$` 有奇点，则 `m$` 的 `e^{-c_{\rm req}\beta}$` 项**存在**——**这是 `(I3f)$` 所需的正项。**

**⚠️ 预期障碍**：`B[m]$` 的奇点结构由**微扰**决定，而微扰**看不见** `m$`（`m$` 本身是 `e^{-c\beta}$`）。⇒ **可能只能得到「`m$` 的微扰部分」的 Borel 奇点，而不是 `m$` 本身。**

**⇒ 下一轮先做**可行性判定**：`m$` 的微扰展开是否存在、其 Borel 奇点在哪。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{Wilson 三条特有结构（4-链 plaquette、逐点界、Bianchi）}\textbf{都不鉴别}\textbf{自由场}\ \Longrightarrow\ \textbf{第 17 条线 }[NG]\ }$$

$$\boxed{\ \textbf{(I3f)}\iff m(\beta)\sim Ce^{-c_{\rm req}\beta}\ (c_{\rm req}=2.6917)\quad(\textbf{最锐形式})}$$

**⚠️ 且 `c_{\rm req}\lt2\pi^2$` ⇒ **非瞬子型**（R51）。**

**⇒ 本轮判掉第 17 条线，并把 `(I3f)$` 锐化成**指定指数率**的形式。**

**⇒ 下一轮（第 18 条线）：**Borel 奇点是否在 `t=c_{\rm req}$** —— 一个**可算**、且与 `c_{\rm req}$` 的纯数身份直接对上的靶。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \text{Borel}\ \textbf{奇点位置}\ vs\ c_{\rm req}.\ }$$
