> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 137 轮 · 2026-11-28
> 状态: `[T]`（等价刻画） · 前置: `docs/S2-HUV2-STRICTLY-STRONGER.md`、`docs/S3-CHAIN-NEEDS-NONTRIVIALITY-NOT-AREALAW.md`
> 若本文件推翻了某结论：无（新增等价刻画）

---

# `\chi\in(0,\infty)$` 是「隙 + 非平凡」的**单一等价刻画**

---

## §1 定义

$$\chi\ :=\ \sum_x\big\langle O(0)O(x)\big\rangle_c\ =\ G^{\rm full}(0)\qquad(\textbf{磁化率，即 propagator 在 }p=0)$$

**（`O$` 为某个局域规范不变算符，如 `{\rm Re}\,{\rm tr}\,U_p$。）**

---

## §2 谱表示（`[T]`，OS 框架）

**由 OS 重构 + 谱定理：**

$$\chi\ =\ \sum_{n\ge1}\frac{\big|\langle\Omega|O|n\rangle\big|^{2}}{2E_n}\qquad(\textbf{离散情形；一般情形为积分})$$

**记 `A:=\sum_{n\ge1}|\langle\Omega|O|n\rangle|^{2}$（谱权）、`m:=E_1=\inf({\rm spec}H\setminus\{0\})$。**

**⇒ 定性上**

$$\chi\ \asymp\ \frac{A}{m}$$

---

## §3 三个端点（`[T]`）

| 条件 | `\chi$` | 含义 |
|---|---|---|
**`m\gt0$` 且 `A\lt\infty$**` | **`\lt\infty$** | **有隙** |
**`m=0$`** | **`=+\infty$`** | **无隙**（`\chi\sim m^{-2}$`，4D）** |
**`A=0$`（`O$` 是 c-数）** | **`=0$`** | **平凡（该算符不产生态）** |

$$\boxed{\ \chi\in(0,\infty)\iff\ \big(m\gt0\big)\ \wedge\ \big(A\gt0\big)\iff\ \big(\textbf{有隙}\big)\ \wedge\ \big(\textbf{非平凡}\big)\ }$$

---

## §4 ⇒ 两个**半边**分别是哪条输入

$$\boxed{\ \underbrace{\chi\lt\infty}_{\textbf{有隙}}\ =\ (H\text{-UV})_2\ \textbf{在}\ p=0\ \textbf{的部分};\qquad \underbrace{\chi\gt0}_{\textbf{非平凡}}\ =\ \textbf{链的 }(I3f)\ \textbf{的 limsup 侧}\ }$$

**⇒ 由此**再次**看清本分叉第 124 轮的结论：**

$$\boxed{\ (H\text{-UV})_2\ \textbf{等价于}\ \chi\lt\infty\ \textbf{（有隙）};\quad \textbf{它}\textbf{不}\textbf{包含}\ \chi\gt0\ \textbf{（非平凡）}\ }$$

**⚠️ 更精确：`(H-UV)_2$` 允许 `\chi=0$`（平凡）⇒ **它只给有隙这一半，不给非平凡这一半。**

**⇒ 但**有隙**这一半恰是 `(C2)$` ⇒ **`(H-UV)_2$` 仍含 `(C2)$` ⇒ 不能作链的输入（第 124 轮）✓**

---

## §5 与 `(I3f)$` 的关系（`[T]`，必须写清）

**`(I3f)$` 的形式是**

$$\frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ \longrightarrow\ C'\in(0,\infty)$$

**它**不是** `\chi$` —— `\sigma$` 是弦张力、与 `\chi$` 无关。**

**⇒ 本文件**不**把 `(I3f)$` 换成 `\chi$`：**

| 件 | 内容 | 关系 |
|---|---|---|
**`\chi\in(0,\infty)$`** | **隙 + 非平凡（`2$-点函数层面）** | **等价于 `(H-UV)_2$` 的 `p=0$` 部分 + 非平凡** |
**`(I3f)$`** | **`m/\sqrt\sigma\to C'$`** | **更强的**归一化陈述**（也含非平凡）** |

**⇒ 两者**不**等价；`\chi$` 那一版更弱、更接近 `(C2)+\text{非平凡}`。**

---

## §6 ⇒ 一个**可用的替代表述**（`[T]`）

**链的 IR 输入可以写成以下**之一**（按强度递减）：**

$$\underbrace{\frac{m}{\sqrt\sigma}\to C'\in(0,\infty)}_{(I3f)_{\rm orig}}\ \Longrightarrow\ \underbrace{\chi_{\rm phys}\in(0,\infty)}_{\textbf{隙 + 非平凡}}\ \Longrightarrow\ \underbrace{m_{\rm phys}\gt0}_{\textbf{仅隙}}$$

**⚠️ 而链需要的是**中间那一个**（因为 `(C2)$` 允许 `m_0=\infty$` ⇒ 必须加非平凡）。**

$$\boxed{\ \textbf{⇒ 链的 IR 输入的最弱可用形式}:\quad \chi_{\rm phys}\in(0,\infty)\ }$$

---

## §7 ⚠️ 这不降低难度（诚实）

**`\chi_{\rm phys}\in(0,\infty)$` 的**两半**分别是：**

- **`\chi\lt\infty$` ⟺ 质量隙 `m\gt0$` ⟺ **`(C2)$` 本身**；**
- **`\chi\gt0$` ⟺ 非平凡 ⟺ **`A\gt0$`**。**

**⇒ 两半都是**原来就有的**要求。**

**⇒ 本文件的价值是**把两半合并成一个式子**，而不是消除任何一半。**

$$\boxed{\ \textbf{⇒ (S3)}\ \textbf{的正确靶：}\ \chi_{\rm phys}\gt0\ \textbf{（非平凡）；它不能从 }m\gt0\ \textbf{推出（}A=0$ 与 `m=\infty$` 同一件事）\ }$$

---

## §8 状态

| 件 | 判 |
|---|---|
**`\chi=\sum_n|\langle\Omega|O|n\rangle|^2/(2E_n)$**` | **`[T]`（OS + 谱定理）** |
**`\chi\in(0,\infty)\iff(m\gt0)\wedge(A\gt0)$**` | **`[T]`** |
**`(H-UV)_2$` = `\chi\lt\infty$` = 有隙（不含非平凡）** | **`[T]`（与第 124 轮一致）** |
**链的 IR 输入最弱可用形式 = `\chi_{\rm phys}\in(0,\infty)$**` | **`[T]`** |
**`\chi_{\rm phys}\gt0$`（非平凡）** | **`[U]`（= (S3) 的正确靶）** |

---

## §9 一句话

$$\boxed{\ \chi\in(0,\infty)\ \textbf{一个式子同时装了隙与非平凡};\ \textbf{链的 IR 输入最弱形式就是它};\ \textbf{但它不消除任何一半}\ }$$
