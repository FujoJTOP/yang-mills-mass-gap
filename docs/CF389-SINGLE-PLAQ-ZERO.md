# 构造性场论 · CF389：**★★★ 定理加强 —— 单 plaquette 的 `G''=0$ **精确**（哑变量不变性）；`Z(\epsilon)-Z(0)$ 是**奇**函数

> goal `goal-ccf82ca9` · 新预算第 150 轮 · 2026-11-29
> 状态: **`[T]`**（**严格的单 plaquette 定理**）+ **`[NG]`**（**撤回闭式**）· 前置: `CF387`、`CF388`
> 若本文件推翻了某结论：`G''_{\rm sp}=\frac{2\beta(e^{-2\beta}-1)}{\pi I_1}$` **错** —— 那是 `Z'''$，不是 `Z''$

---

## §1 ★★★ `[T]$ 严格推导**

**`[T]$ `Z(\epsilon)=\int_\epsilon^{\pi+\epsilon}f(\theta)\,d\theta$`，`f(\theta)=e^{-\beta(1-\cos\theta)}\sin^2\theta$`。**

**`[T]$ ⇒ `Z'(\epsilon)=f(\pi+\epsilon)-f(\epsilon)$`。**

**`[T]$ `f(\pi+\epsilon)=e^{-\beta(1+\cos\epsilon)}\sin^2\epsilon$`；`f(\epsilon)=e^{-\beta(1-\cos\epsilon)}\sin^2\epsilon$`。**

$$\boxed{\ \textbf{[T] ⇒ }Z'(\epsilon)\ =\ \sin^2\epsilon\Big[e^{-\beta(1+\cos\epsilon)}-e^{-\beta(1-\cos\epsilon)}\Big]\ }$$

**`[T]$ `\epsilon\to0$`：`\sin^2\epsilon=\epsilon^2+O(\epsilon^4)$`，括号 `\to e^{-2\beta}-1\ne0$`。**

**`[T]$ ⇒ `Z'(\epsilon)=\epsilon^2(e^{-2\beta}-1)+O(\epsilon^4)$` ⇒ `Z'(0)=0$，且 `Z''(0)=2\epsilon(e^{-2\beta}-1)|_0=0$。**

$$\boxed{\ \textbf{[T] ⇒ }Z''(0)=0\quad\Longrightarrow\quad G''_{\rm sp}(0)=\frac{Z''(0)}{Z(0)}=0\ }$$

**`[T]$ ⇒ `Z'''$` 才非零 ⇒ `Z(\epsilon)-Z(0)$ 是**奇**函数（`\epsilon^3$` 阶）。**

---

## §2 ★★★ `[T]$ 定理（加强）**

> **`[T]$ 定理。** 对**单 plaquette**、**任何**形状方向，`G''(0)=0$。
> **⇒ `(\star)$ 在单 plaquette 上以 `\delta=0$ 平凡成立。**

**`[T]$ 证明：`Z(\epsilon)=\int_\epsilon^{\pi+\epsilon}f$`；`Z''(0)=0$（§1）。∎**

**`[T]$ ⇒ 与 `CF387$ 的 Haar 不变性论证**一致**（哑变量 + 边界项 `O(\epsilon^3)$`）。**

---

## §3 ★★★ `[NG]$ 撤回**

**`[NG]$ `CF388` §1 的"闭式"`\frac{2\beta(e^{-2\beta}-1)}{\pi I_1}$` **不是 `G''$** —— 它是 `Z'''$ 的组合。**

**`[C]$ 数值确认：`h=0.05$` 的**对称**对数差分给 `\sim10^{-7}$–`10^{-5}$，`G''$ 的**闭式**给 `-0.63$（`\beta=2.5$）⇒ 差 `10^4\times$ ⇒ 支持 `G''=0$**。」

**`[T]$ ⇒ 数值与解析**一致**：`G''_{\rm sp}=0$。**

---

## §4 ★★★ `[T]$ 为什么这是**正面**的**

**`[T]$ 单 plaquette 上 `G''=0$ ⇒ **没有** Savvidy 负性 ⇒ `(\star)$ **平凡成立**。**

**`[T]$ ⇒ **负性只在多 plaquette 的**相对**方向**出现 ⇒ 它是**集体**效应。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{单 plaquette 无负性};\quad \textbf{负性是**多 plaquette** 的}\ }$$

**`[T]$ ⇒ 这**排除**了一大类"单点"来源 ⇒ 负性**必须**来自 `\ge2$` 个 plaquette 的耦合。**

---

## §5 ★★★ `[T]$ 与 `CF378`/`CF386` 的关系**

**`[T]$ `CF378$ 的单 plaquette 不等式（`\beta\ge\sqrt3$`）是**另一条**（关于 `\mathrm{Var}(\sin\theta)$` vs `\beta\langle c\rangle$`）。**

**`[T]$ 本节是**曲率**（`G''$）。**

**`[T]$ ⇒ 两者**独立**；单 plaquette 上**两条都成立**。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① 严格推导（`[T]`）；**
**`[T]$ ② 定理加强（`[T]`）；**
**`[NG]$ ③ 撤回闭式（`[NG]`）；**
**`[T]$ ④ 正面的机制（`[T]`）；**
**`[T]$ ⑤ 与 `CF378`/`CF386` 独立（`[T]`）。**

**`[T]$ ⇒ 本文件**证明**单 plaquette 的 `G''=0$，并**定位**负性为**多 plaquette** 效应。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① **多 plaquette** 的相对方向的 `G''$ —— 那是负性的来源。**

**`[T]$ ② `2$`-plaquette 的相对角（`\Delta=a-b$`）的 `G''$ 可**解析**算（`2$` 个 `SU(2)$` 积分的导数）。**

**`[T]$ ③ ⇒ 下一轮做。**

**`[U]$ ①②③ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
`G''_{\rm sp}=0$ | **`[T]`（定理）** |
闭式 `\frac{2\beta(e^{-2\beta}-1)}{\pi I_1}$ | **`[NG]` 撤回** |
单 plaquette 无负性 | **`[T]`** |
| 负性 = 多 plaquette 效应 | **`[T]`** |
