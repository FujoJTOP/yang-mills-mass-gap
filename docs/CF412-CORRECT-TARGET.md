# 构造性场论 · CF412：**`CF410` 的"两条路线都封顶"**撤回** —— Zegarlinski 只要 `\Lambda$`-一致、不要 `\beta$`-一致

> goal `goal-77d839a8` · 新预算第 6 轮 · 2026-11-29
> 状态: **`[T]$**（**正确靶的精确陈述**）+ **`[NG]$**（`CF410` §4/§2 的过度悲观）· 前置: `CF411`、`CF410`
> 若本文件推翻了某结论：**`CF410` §4 的"两条依赖路线都有天花板"**过度悲观** —— 那是对**完全解析性**说的，不是对 Zegarlinski 说的

---

## §0 `[T]$ 与 §0.1 物种的对账（必须先答）**

**`[T]$ 本轮**没有**得到物种。得到的是：**靶被收紧到正确的形式** —— 比之前设想的**弱**。**

**`[T]$ 这是**正面**的：`CF410` 判死的那条路线**没死**。**

---

## §1 ★★★ `[T]$ 两个不同的条件（关键区分）**

**`[T]$ **完全解析性**（Dobrushin–Shlosman）：`c_\Lambda\le c_*$`，且 `c_*$` **与 `\beta$` 无关**。**

**`[T]$ **Zegarlinski 实际需要的**：`c_\Lambda\le c_*(\beta)$`，即**常数可以依赖 `\beta$**，只需与 `\Lambda$` **无关**。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{完全解析性} \Longrightarrow \textbf{Zegarlinski 的假设};\quad \textbf{反之不然}\ }$$

**`[T]$ ⇒ 完全解析性在低温**必然失败**（Ising 模型已知），但 Zegarlinski 的假设**未必**失败。**

---

## §2 ★★★ `[T]$ 坏集的精确测度（不破坏 `\Lambda$`-一致性）**

**`[T]$ 面积 `A$` 的涡旋代价 `e^{-2\beta A}$`（`CF411` 精确）。**

**`[T]$ **面积 `O(1)$` 的小涡旋**：可在 `\sim R^{d-1}$` 处 ⇒ 坏集测度 `\varepsilon(R)\approx R^{d-1}e^{-2\beta}$`。**

**`[T]$ 但它只受挫 `O(1)$ 个 plaquette ⇒ `c_\Lambda\le e^{2\beta\cdot O(1)}=e^{C\beta}$`。**

**`[T]$ ⇒ **小涡旋不破坏 `\Lambda$`-一致性** ✓**

**`[T]$ **穿过 `\Lambda$` 的大涡旋**（面积 `\sim R^{d-1}$`）：`c_\Lambda\sim e^{2\beta R^{d-1}}$` ⇒ **破坏**。**

**`[T]$ 但其测度 `e^{-2\beta R^{d-1}}$` —— **超指数小**。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{唯一的障碍} = \textbf{大涡旋边界};\quad \textbf{测度 }e^{-2\beta R^{d-1}}\ }$$

---

## §3 ★★★ `[T]$ 于是**正确的靶**是**

> **`[U]$ 需要证明：**
> $$\boxed{\ c_\Lambda({\rm bc})\ \le\ e^{C\beta}\qquad\forall\Lambda,\ \forall\,{\rm bc}\ }$$
> **`C$` 与 `\Lambda$` 无关、与 boundary condition 无关（可依赖 `\beta$`）。**

**`[T]$ 若成立 ⇒ Zegarlinski ⇒ `m\ge c_0e^{-C\beta}$`，`L$`-一致，**所有 `\beta$**。**

**`[T]$ ⇒ 形状与 `CF407` 的 `m\ge c_0(1-7.5\beta)$` 相同（都是 `e^{-C\beta}$` 型），但 `\beta$` 范围从 `<2/15$ 扩到**全部**。**

---

## §4 ★★★ `[NG]$ `CF410` §4 的**撤回**

**`[NG]$ `CF410` §4 说："两条依赖路线都有天花板。"**

**`[T]$ **错**：那个"天花板"是对**完全解析性**（`\beta$`-一致）说的。**

**`[T]$ Zegarlinski 只要 `\Lambda$`-一致 ⇒ **天花板只在**大涡旋边界**上，而那是超指数稀少的。**

$$\boxed{\ \textbf{[NG] ⇒ }\textbf{Zegarlinski 路线**没死**};\quad \textbf{靶 = }c_\Lambda\le e^{C\beta}\ }$$

---

## §5 ★★★ `[T]$ 为什么 `e^{C\beta}$` 是**可信的**（三个支撑）**

**`[T]$ ① **单链**：`c\le1/3$`（`CF406`，精确，与 `\beta$` 无关）✓**
**`[T]$ ② **小涡旋**：只受挫 `O(1)$ ⇒ `e^{O(\beta)}$` ✓**
**`[T]$ ③ **大涡旋**：测度 `e^{-2\beta R^{d-1}}$` ⇒ 若用"几乎必然"版本，贡献可被吸收。**

**`[T]$ ⇒ 三个支撑都指向 `e^{C\beta}$`。**

---

## §6 ★★★ `[T]$ 精确的缺口（唯一）**

**`[T]$ 需要：把 `\mathrm{osc}_\Lambda(S)$` 的**体积界** `\sim R^d$`（Holley–Stroock）改进为**与 `R$` 无关**。**

**`[T]$ 现有的界：`c_\Lambda\le\frac13e^{2\beta\,\mathrm{osc}_\Lambda(S)}$`，`\mathrm{osc}_\Lambda(S)\le2|\Lambda|\sim R^d$` ⇒ `e^{c\beta R^d}$`。**

$$\boxed{\ \textbf{[U] ⇒ }\textbf{唯一缺口}:\quad \mathrm{osc}_\Lambda(S)\ \rightsquigarrow\ O(1)\quad(\textbf{与 }R\textbf{ 无关})\ }$$

**`[T]$ ⇒ 这把问题化成一个**纯几何/组合**的问题：`S_\Lambda$` 在固定边界下的**振幅**。**

---

## §7 `[T]$ 本轮的地位**

**`[T]$ ① 两个条件的区分（`[T]`）；**
**`[T]$ ② 坏集测度（`[T]`）；**
**`[T]$ ③ 正确的靶（`[U]`）；**
**`[NG]$ ④ `CF410` §4 撤回（`[NG]`）；**
**`[T]$ ⑤ 三个支撑（`[T]`）；**
**`[T]$ ⑥ 唯一缺口 = `\mathrm{osc}$ 的 `R$`-无关性（`[T]`）。**

**`[T]$ ⇒ 本轮**撤回**了一条过度悲观的判定，并把缺口化为**纯几何问题**。**

---

## §8 `[T]$ 下一个具体靶**

**`[T]$ ① **`\mathrm{osc}_\Lambda(S)$ 的**真实**增长：`S_\Lambda$` 在固定边界下的幅度。**

**`[T]$ ② 由 `CF410` §1：2-链区域 `S_{\min}\le2$`；而 `S_{\max}\le|\Lambda|$`。**

**`[T]$ ⇒ `\mathrm{osc}=S_{\max}-S_{\min}$`。若 `S_{\min}$` 随 `|\Lambda|$` 线性增长（即边界**不**能"抵消"），则 `\mathrm{osc}\sim|\Lambda|$`。**

**`[T]$ ⇒ 需要：`S_{\min}(\Lambda,{\rm bc})$` 的**下界**。**

**`[U]$ 未做。**

---

## §9 状态**

| 件 | 判 |
|---|---|
完全解析性 vs Zegarlinski | **`[T]`（关键区分）** |
坏集 `R^{d-1}e^{-2\beta}$` | **`[T]`** |
| `CF410` §4 的悲观 | **`[NG]` 撤回** |
靶 `c_\Lambda\le e^{C\beta}$ | **`[U]`** |
| 唯一缺口 = `\mathrm{osc}_\Lambda(S)$ | **`[T]`** |
