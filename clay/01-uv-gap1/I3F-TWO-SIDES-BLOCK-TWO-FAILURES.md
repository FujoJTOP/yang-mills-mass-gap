> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 143 轮 · 2026-11-28
> 状态: `[T]`（两侧精确对应两个失效模式） · 前置: `docs/R65-CORRECTION-NONTRIVIALITY-NOT-FREE.md`、`docs/CHI-UNIFIES-GAP-AND-NONTRIVIALITY.md`、`FORK3-R81-CORRECT-R65-NONTRIVIAL.md`
> 若本文件推翻了某结论：无（闭合第 141 轮的一个环节）

---

# `(I3f)$` 的**两侧**精确对应**两个失效模式**；而 `(C2)$` 的表述形式决定它排不排除平凡

---

## §1 分叉 3 提出的精确化（我核验，成立）

**其 `FORK3-R81` 观察：**

- **(C2)$ 若写成 `\Delta_a\to m$`（**有限极限**）⇒ 平凡理论（`\Delta_a\to\infty$`）被排除**
- **(C2)$ 若写成 `\Delta_a\ge m_0$`（**一致下界**）⇒ 平凡理论**通过** ⇒ 需单独 `\chi\gt0$**

**⇒ **表述形式**决定排不排除平凡。其观察成立 `[T]`。**

**⚠️ 而 Clay 的官方表述是**一致下界**（`\inf\ge m_0$`）⇒ **必须**单独给非平凡 ✓（本分叉第 141 轮）**

---

## §2 ★ `(I3f)$` 的两侧各自排除什么（`[T]`，本轮）

**单位：`\sigma_{\rm lat}=a^{2}\sigma_{\rm phys}$ ⇒ `\sqrt{\sigma_{\rm lat}}=a\sqrt{\sigma_{\rm phys}}$。**

**写 `m_{\rm lat}=a^{1-p}$（`p$` 为参数）：**

$$\frac{m_{\rm lat}}{\sqrt{\sigma_{\rm lat}}}\ =\ \frac{a^{1-p}}{a\sqrt{\sigma_{\rm phys}}}\ =\ \frac{a^{-p}}{\sqrt{\sigma_{\rm phys}}}\ =\ \frac{m_{\rm phys}^{\,}}{\sqrt{\sigma_{\rm phys}}}\cdot a^{\,0}\ \ \textbf{（恒等）}$$

**⇒ `m_{\rm lat}/\sqrt{\sigma_{\rm lat}}=m_{\rm phys}/\sqrt{\sigma_{\rm phys}}$ —— **它本来就是物理比值**。**

| `p$` | `m_{\rm phys}=a^{-p}$` | 理论类型 | `m_{\rm lat}/\sqrt{\sigma_{\rm lat}}$` | `(I3f)$` |
|---|---|---|---|---|
`p\gt0$` | `\to\infty$` | ****平凡**** | `\to\infty$` | **✗ 排除（`C'\lt\infty$` 侧）** |
`p=0$` | `=1$`（有隙） | 非平凡 | `=1/\sqrt{\sigma_{\rm phys}}$` | **✓** |
`p\lt0$` | `\to0$` | ****无隙**** | `\to0$` | **✗ 排除（`C'\gt0$` 侧）** |

**数值（`\sigma_{\rm phys}=1$`）：**

| `p$` | `m_{\rm phys}$`（`a=0.1\to10^{-4}$`） | 比值 |
|---|---|---|
`0$` | `1.00,\ 1.00,\ 1.00,\ 1.00$` | `1.00,\ 1.00,\ 1.00,\ 1.00$` |
`0.5$` | `3.16,\ 10.0,\ 31.6,\ 100$` | `3.16,\ 10.0,\ 31.6,\ 100$` |
`1.0$` | `10.0,\ 10^{2},\ 10^{3},\ 10^{4}$` | 同 |
`-0.5$` | `0.316,\ 0.100,\ 0.0316,\ 0.0100$` | 同 |

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{的 }C'\lt\infty\ \textbf{侧} = \textbf{排除平凡};\qquad C'\gt0\ \textbf{侧} = \textbf{排除无隙};\qquad \textbf{两侧合起来} = \chi\in(0,\infty)\ }$$

---

## §3 ⇒ 这**闭合**了第 141 轮的一个环节

**第 141 轮说：「`(I3f)` 本身含非平凡性（`C'\lt\infty$` 侧）⇒ `MANIFEST` 没遗漏 ✓」**

**⇒ 本轮给了**显式的失效模式对应**：**

$$\underbrace{m_{\rm phys}\to\infty}_{\chi=0\ (\textbf{平凡})}\ \xrightarrow{\ \textbf{使}\ }\ C'=\infty\ \xrightarrow{\ \textbf{被}\ }\ C'\lt\infty\ \textbf{排除}$$

$$\underbrace{m_{\rm phys}\to0}_{\textbf{无隙}}\ \xrightarrow{\ \textbf{使}\ }\ C'=0\ \xrightarrow{\ \textbf{被}\ }\ C'\gt0\ \textbf{排除}$$

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{的两侧}\textbf{不是}\textbf{风格上地}写成两边的};\quad \textbf{它们各自挡掉一个具体的失效模式}\ }$$

---

## §4 而 `(C2)$` 只有一侧

$$\textbf{(C2)}:\quad \inf\big({\rm spec}H\setminus\{0\}\big)\ \ge\ m_0\gt0$$

**⇒ 它只挡 `m_{\rm phys}\to0$`（无隙）；**不挡** `m_{\rm phys}\to\infty$`（平凡）。**

| 表述 | 挡无隙 | 挡平凡 |
|---|---|---|
**`\inf({\rm spec}H\setminus\{0\})\ge m_0$（Clay 官方、一致下界）** | **✓** | ****✗**** |
**`\Delta_a\to m$（有限极限）** | **✓** | **✓** |
**`(I3f)$：`m/\sqrt\sigma\to C'\in(0,\infty)$** | **✓（`C'\gt0`）** | **✓（`C'\lt\infty`）** |

$$\boxed{\ \textbf{⇒ 用 }(C2)\ \textbf{时必须另加 }[\chi\gt0];\ \textbf{用 }(I3f)\ \textbf{时不必}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**分叉 3 的「表述形式决定排不排除平凡」** | **`[T]`（我核验成立）** |
**`m_{\rm lat}/\sqrt{\sigma_{\rm lat}}=m_{\rm phys}/\sqrt{\sigma_{\rm phys}}$** | **`[T]`（恒等）** |
**`(I3f)` 的 `C'\lt\infty` 侧 ⟺ 排除平凡** | **`[T]`（§2 的显式模式）** |
**`(I3f)` 的 `C'\gt0` 侧 ⟺ 排除无隙** | **`[T]`** |
**`(C2)`（一致下界）只挡无隙** | **`[T]`** |
**⇒ 用 `(C2)` 必须另加 `[\chi\gt0]`** | **`[T]`** |

---

## §6 一句话

$$\boxed{\ (I3f)\ \textbf{的两侧各挡一个具体失效模式（平凡 \/ 无隙）};\ \ (C2)\ \textbf{只挡其中一个};\ \textbf{这就是为什么链上写 }(I3f)\ \textbf{而不写 }(C2)\ }$$
