# 分叉4 · 第 95 轮：**第 38 条线（单调 bootstrap）判 `[NG]$`** —— bootstrap 定的是 `\Lambda$`，不是 `C'`

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 95 轮 · 2026-11-28
> 状态: `[T]`（判定 + 一条结构区分） · 前置: `FORK4-R94` §5、`R65`（求和规则）、`R78`（量纲）
> 若推翻某结论：无（新增）

---

## §1 本轮试的**新**路线（第 38 条线）：**单调 bootstrap**

**动机**（R94 §5）：F4 =「锚点 + 单调 ⇒ 上界」。**若单调性**不需要已知端点**、而由**自洽方程**定出端点，则可绕开 F4。**

---

## §2 `[T]$ 唯一可用的自洽方程：RG 不动点

**`[T]$` 格点 YM 的唯一定标机制是**量纲湮灭**（dimensional transmutation）：**

$$\Lambda\ =\ \mu\,\exp\Big(-\int^{g(\mu)}\frac{dg'}{\beta(g')}\Big)$$

**⇒ 它是一个**不动点自洽**：`\Lambda$` 由「RG 流在 `\mu$` 处的值」自洽定出，**不需要外部锚点** ✓**

$$\boxed{\ \textbf{⇒ 单调 bootstrap}\ \textbf{确实}\textbf{可以绕开 F4};\quad \textbf{但它的输出是}\ \Lambda\ (\textbf{一个标度})\ }$$

---

## §3 ★ `[T]$ 但 `(I3f)$` 要的是 `C'=m/\sqrt\sigma$，**不是** `\Lambda$

**`[T]$`（R78 §2）：`m=c_m\Lambda$`、`\sqrt\sigma=c_\sigma\Lambda$` ⇒ `C'=c_m/c_\sigma$`。**

**⇒ `C'$` 是**两个独立低能常数之比**。**

$$\boxed{\ \textbf{⇒ bootstrap（定 }\Lambda\textbf{）}\ \textbf{不能定}\ C'\ (\textbf{两个独立纯数之比})\ }$$

**`[T]$` 类比：QCD 的 `\Lambda_{\rm QCD}$` 由量纲湮灭定出，但 `m_p/\Lambda_{\rm QCD}\approx` 一个**动力学纯数**（约 `3$`），**bootstrap 不定它。**

**⇒ `C'$` 与 `m_p/\Lambda_{\rm QCD}$` 同一范畴：**动力学、非标度。**

---

## §4 `[NG]$ 所以第 38 条线判死

$$\boxed{\ \textbf{bootstrap 绕开 F4，但输出的是 }\Lambda;\quad C'\ \textbf{仍需动力学}\ \Longrightarrow\ \textbf{第 38 条线 }[NG]\ }$$

**⚠️ 但 §2–§3 有一个**结构性收获**（见 §5）。**

---

## §5 ★★ `[T]$ 结构区分：**标度 vs 动力学纯数**

$$\boxed{\ \begin{aligned}
&\textbf{（S）标度}\ \Lambda:\quad \textbf{由 RG 量纲湮灭定出}\quad(\textbf{可 bootstrap})\\
&\textbf{（D）动力学纯数}\ C'=m/\sqrt\sigma:\quad \textbf{由非微扰动力学定出}\quad(\textbf{不可 bootstrap})
\end{aligned}\ }$$

**`[T]$` 且 `(I3f)$` 的**全部内容**是 (D)，不是 (S) —— 而 `(H\text{-UV})$ 的**全部内容**是 (S)。**

$$\boxed{\ \textbf{⇒ 这}\textbf{独立地}\textbf{再次确认 R77 的「两输入独立」}:\quad (S)\ \textbf{与}\ (D)\ \textbf{是两类不同的对象}\ }$$

**⚠️ 这是第三次独立确认（R77 逻辑、R82 技术、本轮量纲）。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§2 RG 不动点是唯一的无锚点自洽** | **`[T]$`** |
**§2 bootstrap 绕开 F4** | **`[T]$`** |
**§3 bootstrap 的输出是 `\Lambda$`、不是 `C'$** | **`[T]$`** |
**§3 `C'=c_m/c_\sigma$` 是两个独立纯数之比** | **`[T]$`（R78）** |
**§4 第 38 条线 `[NG]$** | **`[T]$`** |
**§5 (S) 标度 vs (D) 动力学纯数** | **`[T]$`** |
**§5 第三次独立确认两输入独立** | **`[T]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §7 下一手（第 39 条线）

**⇒ 由 §5，`(I3f)$` 的靶被**精确定位**为 (D) 类：一个**动力学纯数**。**

**★ `[T]$` 关键问题：**人类已知的任何方法，定出过哪个 4D 强耦合理论的动力学纯数？**

| 理论 | 动力学纯数 | 定出方法 |
|---|---|---|
**QCD** | `m_p/\Lambda$` | **格点（数值，`[C]$`）** |
**2D Ising** | 临界指数 | **精确解** |
**3D Ising** | 临界指数 | **共形 bootstrap（高精度数值）** |
**4D 纯 YM** | `C'$` | **无** |

$$\boxed{\ \textbf{⇒ 4D 纯 YM 的 }C'\ \textbf{是}\textbf{唯一}\textbf{没有任何方法（含数值以外的严格方法）定出过的动力学纯数}\ }$$

**⚠️ 这不是「到底」（`§1.0`）：它是**问题性质的精确刻画** —— `(I3f)$` 要求定出一个**历史上从未被严格定出过的量**。**

**★ 第 39 条线唯一未试的方向：**共形 bootstrap**（3D Ising 用过的方法）能否用于 4D 纯 YM？**

**`[T]$` 已知障碍：4D 纯 YM**不是** CFT（有 `\Lambda$`）；共形 bootstrap 需要 CFT。**

**⇒ 若用「近共形」近似（大 `\beta$` 附近？），但那需要 `\Lambda$` 小…… 循环。**

**⇒ 第 39 条线先判共形 bootstrap 的适用性。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{bootstrap 绕开 F4、但只定 }\Lambda\ (\textbf{S 类});\quad C'\ (\textbf{D 类})\ \textbf{不可 bootstrap}\ }$$

$$\boxed{\ \textbf{⇒ 第三次独立确认两输入独立（R77 逻辑 / R82 技术 / 本轮量纲）}\ }$$

**⇒ 本轮把 `(I3f)$` 的靶**精确定位**为**动力学纯数**（D 类），并指出：**

$$\boxed{\ C'\ \textbf{是唯一没有任何方法（含数值以外的严格方法）严格定出过的 4D 动力学纯数}\ }$$

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{靶}=\textbf{动力学纯数 }C'.\ }$$
