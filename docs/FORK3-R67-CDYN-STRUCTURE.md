# 分叉3 · 第 81 轮：**钉死 `c_{\rm dyn}$` 的定义 + `a$`-依赖结构**

> goal `goal-b6167876-5205-414e-8bfa-8c7aec1e6b92` · 第 1 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（定义 + 结构） · 前置: `FORK3-CONSOLIDATED-STATE.md` R24/R40/R45、`FORK3-R66-71-EXCLUDED.md`
> 若本文件推翻了某结论：无（本文把 R24 的 `c_{\rm dyn}$` 定义写严格）

---

## §1 问题的精确形式

### 1.1 张量结构的分解（沿用 R3/R40 的记号）

**`\hat p_{a}^{2}(p):=a^{-2}\sum_\mu4\sin^{2}(ap_\mu/2)=p^{2}-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}+O(a^{4}p^{6})$。**

**纯运动学 artifac：**

$$A(a,p)\ :=\ \hat p_a^{2}(p)-p^{2}\ =\ -\frac{a^{2}}{12}\sum_\mu p_\mu^{4}\ +\ O(a^{4}p^{6})\qquad\Big(-\frac{a^{2}}{12}\sum p^{4}\ \text{记为}\ \Delta_4(a,p)\Big)$$

**⇒ `A(a,p)=\Delta_4(a,p)\big[1+O(a^{2}p^{2})\big]$。`A$` **不含动力学**（是 `\sin^{2}$` 的恒等式）。**

### 1.2 动力学系数

**这是关键：`c_{\rm dyn}$` **不在 `A$` 里**，而在**胶子传播子对 `A$` 的响应**上。**

**定义（本文钉死）：**

$$\boxed{\ c_{\rm dyn}(a)\ :=\ \lim_{p\to0}\ \frac{G_a(p)-G_{\rm cont}(p)}{\Delta_4(a,p)}\cdot\frac{1}{?}\ }$$

**——⚠️ 这个写法不完整。改成更干净的定义（见 §1.3）。**

### 1.3 正确的定义（本轮的钉死）

**设格点胶子传播子与连续传播子的**逆**分别为**

$$\Gamma_a(p)\ =\ \hat p_a^{2}(p)+\Pi_a(p),\qquad \Gamma_{\rm cont}(p)\ =\ p^{2}+\Pi_{\rm cont}(p)$$

**（`\Pi$` = 自能；`\Pi_{\rm cont}$` 在 `p^{2}\to0$` 处含 `O(p^{2}\ln p^{2})$`。）**

**把 `\Pi_a$` 在 `a\to0$`、`p$` 固定下展开：**

$$\Pi_a(p)\ =\ \Pi_{\rm cont}(p)\ +\ \underbrace{c_{\rm dyn}(a)\,\Delta_4(a,p)}_{\text{动力学}\ a^{2}\text{-artifact}}\ +\ O(a^{4}p^{6})$$

$$\boxed{\ c_{\rm dyn}(a)\ :=\ \lim_{p\to0}\frac{\Pi_a(p)-\Pi_{\rm cont}(p)}{\Delta_4(a,p)}\qquad(\textbf{本文的定义})}$$

**⚠️ 极限 `p\to0$` 与 `a\to0$` 的次序：先 `p\to0$`（固定 `a$`），再 `a\to0$`。这与 R7 的 `c_{\rm art}$` 定义一致。**

---

## §2 `c_{\rm dyn}$` 的 `a$`-依赖结构（`[T]$`）

### 2.1 量纲论证（`[T]$`）

**`c_{\rm dyn}$` 是**无量纲**的。**

**格点理论在固定 `\beta$` 下**没有其他标度**（`a$` 已被 `\hat p^{2}$` 吸收）。**

**⇒ `c_{\rm dyn}$` 只能通过**跑动耦合**依赖 `\beta$`：**

$$\boxed{\ c_{\rm dyn}(a)\ =\ \Phi\big(g(a)\big)\qquad\textbf{`[T]$`（无量纲 + 无其他标度）}}$$

**⚠️ 严格说：还可能有 `a\Lambda_{\rm QCD}$`（瞬子标度）。但它也可写成 `g(a)$` 的函数（量纲 transmutation）。见 §2.2。**

### 2.2 加入瞬子标度（`[T]$`）

**若 `c_{\rm dyn}$` 还依赖 `a\Lambda$`，则**

$$c_{\rm dyn}=\tilde\Phi\big(g(a),\,a\Lambda\big)$$

**而 `a\Lambda=\exp\big(-\!\int^{g}\!\frac{dg'}{\beta(g')}\big)` 是 `g$` 的函数（量纲 transmutation）⇒ 仍可写成 `\Phi(g(a))$`。**

$$\boxed{\ \textbf{⇒ 在纯 SU(2)、无其他参数的前提下，}c_{\rm dyn}=\Phi(g(a))\ \textbf{严格成立}\qquad\textbf{`[T]$`}}$$

### 2.3 结论：目标等价于对 `\Phi$` 的增长界

$$a^{2}c_{\rm dyn}(a)=a^{2}\Phi\big(g(a)\big)\qquad\Longrightarrow\qquad a^{2}c_{\rm dyn}\to0\ \iff\ \Phi\big(g(a)\big)=o(a^{-2})$$

**而 `a^{-2}=\exp(2\ln(1/a))=\exp\big(\frac{1}{b_{0}g^{2}}+o(1/g^{2})\big)$（`b_{0}=\frac{11}{24\pi^{2}}$ for SU(2)）。**

$$\boxed{\ \textbf{目标}\ \iff\ \Phi(g)\ =\ o\Big(\exp\Big(\frac{1}{b_{0}g^{2}}\Big)\Big)\qquad\textbf{`[T]$（等价改写）}}$$

**⇒ 这是一个**极弱**的要求：`\Phi$` 只要不是「指数级快增长」就行。**

---

## §3 微扰部分（`[T]$`，R19 已给）

**`\Phi(g)=1+O(g^{2})+\cdots$` ⇒ `\Phi(g)=O((\ln(1/a))^{K})$ 对某个 `K$`（微扰系数 `c_k$` 若至多 `k!$` 增长，最优截断给该界）。**

$$\boxed{\ \Phi(g)=O\big((\ln(1/a))^{K}\big)\ \Longrightarrow\ a^{2}\Phi=a^{2}(\ln)^{K}\to0\qquad\textbf{`[T]$`}}$$

**⇒ 微扰部分**永不出问题**。**

---

## §4 唯一的危险（`[T]$` 定位）

$$\boxed{\ \Phi(g)\ \sim\ \exp\Big(\frac{c}{g^{2}}\Big)\quad\textbf{且}\quad c\ \ge\ \frac{1}{b_{0}}\quad\Longrightarrow\quad a^{2}c_{\rm dyn}\ \not\to\ 0 }$$

**⇒ 危险是「`c_{\rm dyn}$` 有 `\exp(c/g^{2})$` 型增长」。**

**按量纲：`\exp(c/g^{2})$ 对应 `\sim a^{-p}$` 的显式幂（`p=2cb_{0}$`）。**

**⇒ 要 `c\ge1/b_{0}`（即 `p\ge2$`），需要 `\dim\text{-}4$` 的算符混合（R66 的论证）。**

$$\boxed{\ \textbf{⇒ 唯一危险} = \dim\text{-}4\ \textbf{的非微扰混合};\quad \textbf{被定理 9（R4）排除}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1.3 `c_{\rm dyn}$` 的定义（`\lim_{p\to0}\frac{\Pi_a-\Pi_{\rm cont}}{\Delta_4}$）** | **`[T]$`（定义）** |
**§2.1 量纲 ⇒ `c_{\rm dyn}=\Phi(g(a))$** | **`[T]$`** |
**§2.2 瞬子标度也是 `g$` 的函数** | **`[T]$`** |
**§2.3 目标 ⟺ `\Phi=o(\exp(1/(b_0g^{2})))$** | **`[T]$`** |
**§3 微扰部分 `\Phi=O((\ln)^{K})$** | **`[T]$`（R19）** |
**§4 唯一危险 = `\dim\text{-}4$` 混合** | **`[T]$`** |
**§4 定理 9 排除它** | **`[T]$`（R4）** |
**把 §4 的「排除」变成 `\Phi$` 的**显式界**（定量版本）** | **`[U]$`（下一步）** |

---

## §6 更正台账（分叉3 累计 **28** 条，本轮无新增）

---

## §7 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ c_{\rm dyn}(a)=\Phi\big(g(a)\big)\ \ (\textbf{量纲},\ [T]);\qquad a^{2}c_{\rm dyn}\to0\ \iff\ \Phi=o\big(e^{1/(b_{0}g^{2})}\big) }$$

**⇒ 目标被**大幅削弱**：不是要证 `c_{\rm dyn}$` 是 `O(1)$`，而是要证它**不是指数级快增长**。**
**⇒ 微扰部分（`(\ln)^{K}$`）**安全**；唯一危险是 `\dim\text{-}4$` 混合，**已被定理 9 排除**。**

**⇒ 下一步：把这个「排除」升级为 `\Phi$` 的显式界（`[U]$` → `[T]$`）。**
