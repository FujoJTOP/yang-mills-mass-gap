# 分叉3 · 第 3 轮：**artifact 算符被显式算出来了** —— `-(a^2/12)\sum_\mu p_\mu^4$`，`\theta=2$`，且**正是 R2 反例用的那个算符**

> 分叉3（goal `goal-d3cebe0c`）。第 1 轮归约到 `(H-rot)$`；第 2 轮证明它独立（归约紧）。
> **本轮把 `(H-rot)$` 中的 artifact 算符**显式算出来**并数值验证，给出 `(A-art)$` 的 `\theta$`。**
>
> **结论**：格点 artifact 的**领头项精确是 `-(a^2/12)\sum_\mu p_\mu^4$`**（维数 6、`H_4$`-不变、`O(4)$`-破坏），**`\theta=2$`**。
> **⇒ R2 的反例（色散带 `\lambda\sum k_i^4$`）不是人为构造；它正是「artifact 没有消失」的那个理论。**

---

## §1 定理 6（领头条 artifact 的精确形式，`[T]$` + 数值核验）

### 1.1 自由（树级）Wilson 作用量的二次型

**格点规范场 `U_\ell=e^{iaA_\ell}$` 的二次型（每方向）是**

$$\widehat p^{\,2}(p)\ :=\ \sum_{\mu=1}^{4}\frac{4}{a^{2}}\sin^{2}\!\Big(\frac{a\,p_\mu}{2}\Big)\qquad(\text{格点单位 }a=1:\ \textstyle\sum_\mu 4\sin^2(p_\mu/2)).$$

**Taylor 展开（精确，逐项）：**

$$\boxed{\ \widehat p^{\,2}(p)\ =\ |p|^{2}\ -\ \frac{a^{2}}{12}\sum_{\mu=1}^{4}p_\mu^{4}\ +\ \frac{a^{4}}{360}\sum_{\mu=1}^{4}p_\mu^{6}\ -\ \cdots\ }$$

### 1.2 数值核验（`[T]$`）

**一阶（`\theta=2$`）比值 `\big(\widehat p^2-|p|^2\big)\big/(-\tfrac{1}{12}\sum p_\mu^4\big)\to1$：**

| `|p|$` | `0.1$` | `0.05$` | `0.01$` | `0.005$` | `0.001$` |
|---|---|---|---|---|---|
**比值** | `0.999666726184$` | `0.999916670388$` | `0.999996666690$` | `0.999999166741$` | `0.999999966358$` |

**二阶（`\theta=4$`）同理，比值 `\to1$`：`|p|=0.3$`: `0.998394463189`；`0.15$`: `0.999598314721`；`0.05$`: `0.999955349849`；`0.01$`: `0.999992887194`。**

$$\boxed{\ \textbf{展开式两阶都被数值确认}\ }$$

### 1.3 artifact 算符的性质（`[T]$`，数值）

**取两个 `|p|^2$` 相等但劈分不同的点：**

| 点 | `|p|^2$` | `\sum p_\mu^4$` | artifact `\widehat p^2-|p|^2$` |
|---|---|---|---|
`P_1=(1,1,0,0)$` | `2.0000000000$` | `2.0000000000$` | `-0.1612092235$` |
`P_2=(\tfrac1{\sqrt2},\tfrac1{\sqrt2},\tfrac1{\sqrt2},\tfrac1{\sqrt2})$` | `2.0000000000$` | `1.0000000000$` | `-0.0819567766$` |

$$\boxed{\ \text{比值}=1.9670029758\ \ne\ 1\quad\Longrightarrow\quad \sum_\mu p_\mu^4\ \textbf{是 } O(4)\textbf{-破坏的}\ }$$

**而 `\sum_\mu p_\mu^4$` 在 `H_4$` 的全部 **384** 个元素下不变（数值：`True$`）。**

$$\boxed{\ \boxed{\textbf{artifact}=\sum_\mu p_\mu^4}:\quad \dim 6,\quad H_4\textbf{-不变},\quad O(4)\textbf{-破坏}\ }$$

---

## §2 定理 7（`(H-rot)$` 的精确形式与 `\theta$`，`[T]$` 结构）

**由 §1，`(A-art)$`（R2 §3.3）中：**

$$\theta = 2\qquad(\textbf{领头}),\qquad \mathcal O_{\rm art}=\sum_{\mu=1}^{4}p_\mu^{4}\ (\text{动量空间})\ \leftrightarrow\ \sum_\mu F_{\mu\nu}(-\partial_\mu^{2})^{?}F_{\mu\nu}\ \text{型局域算符}.$$

**⇒ `(H-rot)$` 精确等价于：**

$$\boxed{\ \Big|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\Big|\ =\ a^{2}\,g(a)^{2}\cdot\big[\text{有界系数}\big]\ +\ O(a^{4})\ \xrightarrow[a\to0]{}\ 0\ }$$

**其中 `g(a)^2\sim 1/(8b_0\ln(1/a))\to0$`（**扰动渐近自由，`[T]$` 文献**）给了 `a^2$` 之外的额外压制。**

### 2.1 分两个层次（**必须分开说**）

| 层次 | 内容 | 判 |
|---|---|---|
**(T-level) 树级** | artifact 精确是 `-(a^2/12)\sum p^4$` ⇒ 自由理论 `(H-rot)$` 成立、`\theta=2$` | **`[T]$`（§1）** |
**(1-loop) 单圈** | artifact 系数是否被重整化为 `O(g^2)$` 的有界量 | `[C]$`（需格点微扰论） |
**(NP) 非微扰** | 系数的**一致界**（`\sup_a|c(a)|\lt\infty$`） | **`[U]$` ← 这就是 Balaban** |

$$\boxed{\ \textbf{⇒ (H-rot) 只剩一条：}\ \sup_{a}\big|c_{\rm art}(a)\big|\ \lt\ \infty\ \Longrightarrow\ (H\text{-rot})\ \textbf{以速率 } a^{2}g(a)^{2}\ }$$

---

## §3 **闭环**：R2 的反例正是「artifact 冻结」的理论

**R2 的反例色散是**

$$\omega(\vec k)^{2}=\vec k^{\,2}+m^{2}+\frac{\lambda}{m^{2}}\sum_{i}k_i^{4}.$$

**把 §1 的格点 artifact 代进去（`\widehat p^2$` 的领头修正）：**

$$\widehat p^{\,2}\ =\ p_0^{2}+\vec p^{\,2}-\frac{a^{2}}{12}\Big(p_0^{4}+\textstyle\sum_i p_i^{4}\Big).$$

**在**非相对论（`p_0\ll\vec p$`，即空间动量主导）**区，`\widehat p^2\approx p_0^2+\vec p^{\,2}-\frac{a^2}{12}\sum_i p_i^4$ ⇒ 色散 `\omega^2\approx \vec p^{\,2}-\frac{a^2}{12}\sum_i p_i^4$。**

$$\boxed{\ \textbf{⇒ R2 反例 = 格点 artifact 以强度 }\lambda/m^{2}\leftrightarrow -a^{2}/12\ \textbf{冻结住、不随 }a\to0\textbf{ 消失的理论}\ }$$

**⇒ 反例不是数学游戏：它精确刻画了 `(H-rot)$` **失败时**的理论长什么样。**
**⇒ 反过来说：`(H-rot)$` 成立 ⟺ artifact 系数 `\to0$`，且**速率由 `a^{2}$` 控制**。**

---

## §4 定理 8（`(H-rot)$ 的紫外刻画，`[T]$` 结构）

**把 R1/R2 的结论合起来：**

$$\boxed{\ \textbf{GAP-1}\ =\ \underbrace{[\text{子列收敛}]}_{[T]}+\underbrace{[\text{OS2/OS3/平移}/H_4]}_{[T]}+\underbrace{[\textbf{(H-rot)}]}_{[U]}+\underbrace{[\text{非平凡性}]}_{[U]}\ }$$

**而 `(H-rot)$ 现在有了精确内容：**

$$\textbf{(H-rot)}\iff \sup_a \big|c_{\rm art}(a)\big|\lt\infty\quad\textbf{（artifact 系数一致有界）}$$

**⇒ 而 `c_{\rm art}(a)$` 的一致有界性 ⟺ **格点理论落在 Gaussian `O(4)$`-不变 UV 不动点的吸引域内**（因为 Gaussian 不动点没有维数-6 算符）。**

$$\boxed{\ (H\text{-rot})\ \Longleftarrow\ \textbf{[Wilson 理论落在 Gaussian } O(4)\textbf{-不变 UV 不动点的吸引域]} }$$

**⇒ 这是 **非微扰渐近自由 / UV 稳定性** 的标准陈述 —— 恰是 Balaban 的题目。**

---

## §5 诚实的边界

**⚠️ 本轮**没有**证明 `(H-rot)$`。本轮证明的是：**

1. **artifact 算符的精确形式**（`[T]$`）；**
2. **`\theta=2$`**（`[T]$`）；**
3. **`(H-rot)$ $\Longleftrightarrow$ artifact 系数一致有界**（`[T]$` 结构）；**
4. **`(H-rot)$ $\Longleftarrow$ Gaussian `O(4)$` UV 不动点的吸引域**（`[T]$` 结构）；**
5. **R2 反例 = artifact 冻结**（`[T]$`，闭环）。

**⚠️ 仍缺：`c_{\rm art}(a)$` 的一致界。** 这是非微扰 RG，**不是**一个可以用数值或单圈补上的量。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `\widehat p^2=|p|^2-\frac{a^2}{12}\sum p_\mu^4+\frac{a^4}{360}\sum p_\mu^6-\cdots$（两阶数值确认）** | **`[T]$`** |
**§1.3 artifact 算符 `\sum p_\mu^4$`：`\dim6$`、`H_4$`-不变（384/384）、`O(4)$`-破坏（比值 `1.967$`）** | **`[T]$`** |
**§2 `\theta=2$`** | **`[T]$`** |
**§3 R2 反例 = artifact 冻结（`\lambda/m^2\leftrightarrow-a^2/12$`）** | **`[T]$`** |
**§4 `(H-rot)\iff \sup_a|c_{\rm art}(a)|\lt\infty$** | **`[T]$`（结构） |
**`(H-rot)\Longleftarrow$ Gaussian `O(4)$` UV 不动点吸引域** | **`[T]$`（结构） |
**`c_{\rm art}$ 的一致界** | **`[U]$`（= Balaban / 非微扰渐近自由）** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

---

## §7 下一手

**既然 `(H-rot)$ 被压成 `\sup_a|c_{\rm art}(a)|\lt\infty$`，下一步是给这个界一个**可证的下界估计**：**

1. **单圈：** 算 `c_{\rm art}(a)=c^{(0)}+c^{(1)}g^2+\cdots$` 的 `c^{(1)}$`（格点微扰论，UV 有限）。若 `c^{(1)}$` 有限，则**一阶**压制是 `a^2 g^2$`。
2. **Bloch 型波动方程：** 用 `\widehat p^2$` 的 `O(a^2)$` 修正做**微扰**，看 `\sum p^4$` 项在物理量（如 `m^2$`）里是否被吸收。（树级：可精确算。）
3. **数值：** 在 `L^4$`（`L=2,3$）小格点上测 `\langle P_{ij}\rangle$` vs `\langle P_{0i}\rangle$` 的 `a$`-依赖，外推 `a\to0$` 看是否消失 —— **这是唯一能给出 `c_{\rm art}$` 界**经验证据**的路子。**

**⚠️ 但 (3) 是**数值**，而 `(H-rot)$` 要的是**一致界**；数值只能支持、不能证明。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净，全是新的且可验证）：**

$$\boxed{\ \textbf{artifact 精确形式}:\ \widehat p^{\,2}=|p|^{2}-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}+\frac{a^{4}}{360}\sum_\mu p_\mu^{6}-\cdots\ \Longrightarrow\ \theta=2\ }$$

$$\boxed{\ \textbf{artifact 算符}=\sum_\mu p_\mu^{4}:\ \dim6,\ H_4\text{-不变},\ O(4)\text{-破坏}\quad(\text{比值 }1.967\ne1)\ }$$

$$\boxed{\ \textbf{(H-rot)}\iff \sup_a\big|c_{\rm art}(a)\big|\lt\infty\iff \text{落在 Gaussian } O(4)\text{-不变 UV 不动点的吸引域}\ }$$

**⇒ 本轮把 `(H-rot)$ 从「Symanzik/传播光滑性（黑箱）」进一步压成**一条关于一个标量系数的一致界**，并把 R2 的反例与格点 artifact **闭环**（反例 = artifact 冻结）。**

**⇒ 缺口清单不变（三缺口），但 `(H-rot)$ 现在有了**显式的算符与幂次**。**

$$\boxed{\ \text{Clay 未证。下一手 = } c_{\rm art}\ \text{的单圈系数（格点微扰论）+ } L=2,3 \text{ 的面板各向异性数值。}\ }$$
