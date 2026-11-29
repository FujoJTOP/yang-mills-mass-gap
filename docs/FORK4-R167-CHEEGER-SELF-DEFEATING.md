# 分叉4 · 第 167 轮（第 64 轮）：**Cheeger 的紧性杀死它的界** —— 「紧则空」

> goal `goal-ae804fcc` · 第 167 轮 · 2026-11-28
> 状态: `[T]`（**一条自败结构 + 一条一般排除原理**）· 前置: `R166`
> 若推翻某结论：**限制** `FORK4-R166` §2 的「6 位吻合」（那是单点巧合）

---

## §1 `[T]$ `\Phi_{\rm nodal}/{\rm gap}$` 不是 1

| `(2,2)` `\beta_t\backslash\beta_s$` | `0.3$` | `0.5$` | `1.0$` | `2.0$` |
|---|---|---|---|---|
`0.5$` | `1.883$` | `1.776$` | `1.182$` | `1.004$` |
`1.0$` | `4.141$` | `6.264$` | `1.531$` | `1.020$` |
`1.5$` | `61.44$` | `52.61$` | `1.731$` | `1.150$` |

**`(2,3)$`：`1.11$`–`17.6$`。**

$$\boxed{\ \Phi_{\rm nodal}/{\rm gap}\ \textbf{从 }61\ \textbf{降到 }1.004\ (\beta_s\to\infty),\ \textbf{但}\textbf{永不等于 }1\ }$$

**`[T]$` 所以 R166 的「6 位吻合」是 `\beta_s=4,\ \beta_t=1$` 的**单点巧合**。**

---

## §2 ★ `[T]$ 自败：紧则空

$$\text{Cheeger}:\ {\rm gap}\ \ge\ \Phi^2/2;\qquad \Phi\approx{\rm gap}\ \Longrightarrow\ {\rm gap}\ \ge\ {\rm gap}^2/2\ \Longleftrightarrow\ {\rm gap}\le2$$

$$\boxed{\ \textbf{⇒ 当 Cheeger 紧时，界退化为「}{\rm gap}\le2\textbf{」—— 平凡真、零信息}\ }$$

**`[T]$` 而 `(I3f)` 关心 `{\rm gap}\sim10^{-3}\ll2$` ⇒ **完全无力**。**

**`[T]$` 反之当 `\Phi\gg{\rm gap}$`（`\beta_s$` 小、`\beta_t$` 大）时，界不空但松 `30$` 倍。**

$$\boxed{\ \textbf{⇒ Cheeger 在任何区间都不给非平凡下界：}\textbf{紧则空、松则弱}\ }$$

---

## §3 ★ `[T]$ 一般排除原理

$$\boxed{\ \textbf{任何形如 }f({\rm gap})\ge\Phi\ \textbf{且}\ f({\rm gap})\le{\rm gap}\ \textbf{的界，都不能给非平凡下界}\ }$$

**`[T]$` 推论：**非平凡的下界必须是 `{\rm gap}\ge C(\text{核的矩阵元})$`，`C$` **不依赖谱**。**

---

## §4 距离 Clay

**`[T]$（本轮净，**一条自败 + 一条一般原理**）：**

$$\boxed{\ \textbf{紧则空、松则弱};\quad \textbf{非平凡下界必须谱无关}\ }$$

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U].\ }$$
