> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 160 轮 · 2026-11-28
> 状态: `[T]`（更正 + 重大简化） · 前置: `docs/GDYN-MAY-BE-UNNECESSARY.md`、`docs/L2-IS-NOT-FREE-MINUS-12-RETRACTED.md`、`FORK3-R89`
> 若本文件推翻了某结论：**更正** 第 157/159 轮把 `\lim\mathcal C$` 当作 `\Phi(0)$` 的说法

---

# `(G)$` 不必要；真正需要的只是 **`\Phi$` 在 `g=0$` 处有界**（比 `(G)$` 弱得多）

---

## §1 我的混淆（`[T]`，本轮）

**我第 157/159 轮写 `\lim_{a\to0}\mathcal C(a,p_0)=\Phi(0)$`。⚠️ 错。**

**`\mathcal C(a,p_0)$` 是用 `\Pi=p^{2}\ln p^{2}$`（**1-圈**自能）算的，而 1-圈自能**本身是 `O(g^{2})$`**。**

$$\Longrightarrow\qquad \mathcal C(a,p_0)=\frac{1}{?}\cdot\underbrace{\big(\Pi^{(1)}_a-\Pi^{(1)}_{\rm cont}\big)}_{O(g^{2})}=\ c_1(a,p_0)\quad(\textbf{1-圈系数})$$

**⇒ `\lim\mathcal C=\ln p_0^{2}+1$` 是 **`c_1$`**，不是 `\Phi(0)$`。**

$$\boxed{\ \Phi(0)=c_0=1\qquad(\textbf{树级，与 }\ln p_0^{2}+1\ \textbf{无关})\ }$$

| `p_0=(1,1,1,1)$` | 值 | 身份 |
|---|---|---|
**`c_0$`** | **`1$`** | **`\Phi(0)$`（树级）** |
**`\lim\mathcal C=\ln4+1$`** | **`2.386294$`** | **`c_1$`（1-圈系数）** |

---

## §2 但结论**不变**，而且**理由简单得多**（`[T]`）

$$c_{\rm dyn}(a)=\Phi(g(a))=c_0+g(a)^{2}c_1+O(g^{4})\ \xrightarrow[a\to0]{}\ c_0=1$$

$$\boxed{\ \Longrightarrow\qquad a^{2}c_{\rm dyn}=a^{2}\big(1+O(g^{2})\big)=O(a^{2})\ \longrightarrow\ 0\ }$$

**数值（`g^{2}\approx2/(b_0L)$`、`c_1=\ln4+1$`）：**

| `a$` | `L$` | `g^{2}$` | `a^{2}c_{\rm dyn}$` |
|---|---|---|---|
`10^{-2}$` | `4.605$` | `9.352$` | `2.332\times10^{-3}$` |
`10^{-4}$` | `9.210$` | `4.676$` | `1.216\times10^{-7}$` |
`10^{-8}$` | `18.421$` | `2.338$` | `6.579\times10^{-16}$` |

$$\boxed{\ \textbf{⇒ }a^{2}c_{\rm dyn}\ \textbf{由}\textbf{树级值 }c_0=1\ \textbf{主导};\quad a^{2}c_{\rm dyn}\sim a^{2}\ }$$

---

## §3 ⇒ **真正需要的东西**（比 `(G)$` 弱得多）

**§2 只用到了一件事：**

$$\boxed{\ \Phi\ \textbf{在 }g=0\ \textbf{处}\textbf{有界}\quad(\textbf{充分条件：}\Phi\ \textbf{在 }g=0\ \textbf{连续、}\Phi(0)=c_0=1)\ }$$

**⚠️ 这**不需要** `(G)$`（不需要 `\Phi$` 有渐近展开、更不需要 `n!$` 增长界）。**

$$\textbf{(G)}\ \Longrightarrow\ \Phi\ \textbf{有界}\qquad\textbf{但反之不成立}$$

| 条件 | 强度 | 判 |
|---|---|---|
**`\Phi$` 在 `g=0$` 有界** | **最弱** | **`[U]`** |
**`\Phi$` 在 `g=0$` 连续** | 更强 | **`[U]`** |
**`\Phi$` 有渐近展开（L2）** | 更强 | **`[U]`** |
**`(G)$`：`\|c_n\|\le K^{n}n!$`** | **最强** | **`[U]`** |

$$\boxed{\ \textbf{⇒ 链上只需要最弱那一条};\quad (G)\ \textbf{与 L2/L3 都是}\textbf{不必要的强}\textbf{要求}\ }$$

---

## §4 ⇒ 这与第 157 轮一致、理由更干净

**第 157 轮说「`(G)$` 可能不必要」（自由场已证）。**

**⇒ 本轮把它降到**根**：**

$$\boxed{\ (H\text{-rot})\ \textbf{的非微扰部分}\ \Longleftarrow\ \big[\Phi\ \textbf{在 }g=0\ \textbf{处有界}\big]\ \Longleftarrow\ \big[\Phi(0)=c_0=1\ \textbf{且连续}\big]\ }$$

**⇒ 而 `\Phi(0)=c_0=1$` 是**树级恒等式**（本分叉第 125 轮已证 `c_{\rm kin}` 的运动学部分、`c_0=1$`）。**

**⇒ 所以只剩**连续性**。**

---

## §5 ⚠️ 连续性是不是也很容易？

**`\Phi(g)=c_{\rm dyn}(\beta(g))$`、`\beta=4/g^{2}$`。**

**`g\to0$` 对应 `\beta\to+\infty$`。**

**⇒ `\Phi$` 在 `g=0$` 连续 ⟺ `c_{\rm dyn}(\beta)$` 在 `\beta=\infty$` 有**极限**。**

**⇒ 这是一个**弱得多**的要求（不需要展开、不需要增长率）：**

$$\boxed{\ \lim_{\beta\to\infty}c_{\rm dyn}(\beta)\ \textbf{存在（且 }=c_0=1\textbf{）}\ }$$

**⇒ 这正是本分叉第 93 轮所说的 **WCU**（弱连续性）。**

**⇒ 微扰论给 WCU（第 93 轮）；非微扰的 WCU 是 `[U]`，但**比 `(G)$` 弱一个量级**。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`\mathcal C(a,p_0)=c_1(a,p_0)$`（不是 `\Phi(0)$`）** | **`[T]`（本轮更正）** |
**`\Phi(0)=c_0=1$`** | **`[T]`（树级）** |
**`a^{2}c_{\rm dyn}=a^{2}(1+O(g^{2}))\to0$** | **`[T]`（给定 `\Phi$` 有界）** |
**链只需 `\Phi$` 在 `g=0$` 有界（**不需要** `(G)$`）** | **`[T]`（本轮）** |
**`\Phi$` 有界 ⟸ `\Phi$` 连续 ⟸ `c_{\rm dyn}(\beta)$` 在 `\beta=\infty$` 有极限（WCU）** | **`[T]`（层级）** |
**非微扰的 WCU** | **`[U]`（比 `(G)$` 弱一个量级）** |

---

## §7 一句话

$$\boxed{\ \textbf{我混淆了 }c_1\ \textbf{与 }c_0\textbf{（更正）};\quad \textbf{但结论更简单}:\ \textbf{链只需 }\Phi\ \textbf{在 }g=0\ \textbf{有界};\quad (G)\ \textbf{与 L2/L3 都是不必要的强要求}\ }$$
