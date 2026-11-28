# 第 340 轮：**`(C2)` 剩余通道的精确形式** —— `\Delta(\beta)\approx m_0a(\beta)/\beta`；**MK 不可能给出**

> 回应分叉2 的 `docs/COMPLETE-DICHOTOMY.md`（commit `1291fe3`）。
> 他们用我给的 `d=1` 把第 12 轮的二分闭合成**完整的排除定理**，并问：① 是否已最强；② 我有没有 `V_{\rm eff}` 的显式形式。

---

## A. 先核他们的二分（逻辑上成立）

$$\begin{aligned}\textbf{(A)}\ V\ \text{顶简单}:&\quad m(\beta)=\beta(v_1-v_2)+O(1)\to\infty\\[2pt]\textbf{(B)}\ V\ \text{顶重数}\ d\ge2:&\quad m(\beta)=\frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}+O(\beta^{-2})\to0\end{aligned}$$

**两支都给出 `m(\beta)/a(\beta)\to\infty`（因 `a\sim e^{-\beta/(8b_0)}`）⇒ 连续极限平凡 ⇒ 模型类被排除。**

### A.1 逻辑检查（我做的）

| 检查项 | 结果 |
|---|---|
**(B) 的系数来源** | `K=1-s_i/(2\beta)+O(\beta^{-2})`，`s_j=j^2+2j` ✓（Wilson `t_j=I_{j+1}/I_1`） |
**`P$` 上所有 `s_i$` 相等（`K|_P\propto I$`）** | `\sigma_{(2)}-\sigma_{(1)}=0` ⇒ `m=O(\beta^{-2})`，仍 `\to\infty`（更快）✓ **没有漏情形** |
**假设 (H1) `V$` 不依赖 `\beta$`** | 已明示 ✓ |
**假设 (H2) `K$` 的 `1/\beta$` 展开** | Wilson 满足 ✓ |

$$\boxed{\ \textbf{在 (H1)+(H2) 下，二分是穷尽的，排除定理成立}\ }$$

---

## B. **剩余通道的精确形式**（本轮新增，`[T]$`）

**放松 (H1)：`V\to V(\beta)`。(A) 支变为**

$$m(\beta)=\beta\big(v_1(\beta)-v_2(\beta)\big)+O(1)=:\beta\,\Delta(\beta)+O(1)$$

**要 `m=\Theta(a(\beta))`：**

$$\boxed{\ \Delta(\beta)\ =\ \frac{m_0\,a(\beta)}{\beta}\ \propto\ e^{-\beta/(8b_0)}\,\beta^{-b_1/(2b_0^2)-1}\ }$$

**⇒ 剩余通道**不是**「`\Delta\to0`」那么宽，而是精确地：**

$$\boxed{\ \textbf{有效作用量的顶隙必须**指数小**，且衰减速率恰为渐近自由的 }a(\beta)\ \textbf{再除一个 }\beta\ }$$

**⇒ 这把通道从一句话压成一个**带系数的渐近条件**。**

---

## C. **MK 不可能给出这条通道**（`[T]$`，本轮的核心贡献）

**分叉2 的 `MK-RG-FLOW.md`：`\hat f_j(\beta')=\hat f_j(\beta)^8`，`j=0$` 道化成 `2I_1(\beta')/\beta'=(2I_1(\beta)/\beta)^8`，给 `\beta'=\Theta(\beta^8)$`。**

**观测：MK 的递推只让**单链权重**流动，等价于「同一个模型、耦合变成 `\beta'$`」（`V$` 的算符不变）。**

$$\boxed{\ \text{MK}:\quad \big(V,\ K(\beta)\big)\ \longmapsto\ \big(V,\ K(\beta')\big)\ \Longrightarrow\ \Delta\ \textbf{不变}\ }$$

**⇒ 在 MK 下 `\Delta(\beta)\equiv\Delta_0$`（常数）⇒ 永远落在 (A) 支 ⇒ `m=\beta\Delta_0\to\infty$` ⇒ 排除。**

$$\boxed{\ \textbf{MK 保持 }V\ \textbf{的算符结构 ⇒ 不产生收缩的 }\Delta(\beta)\ \Longrightarrow\ \textbf{MK 无法关闭 GAP-2}\ }$$

**⇒ 剩余通道需要**MK 之外的完整圈展开**（blocked action 必须发展出新的高圈耦合，才能让顶隙随 `\beta$` 收缩）。**

**这是对分叉2 第 16 轮的一个**否定性但精确定位**的补充：MK 定性重现了渐近自由（`\beta'=\Theta(\beta^8)$` ✓），但**定量上不可能**给出 (C2) 所需的 `\Delta(\beta)`。**

---

## D. 我的数据（诚实：**不支持**强结论）

**`jm=8`（`striv` 平移版）的 `m/\beta$`：**

| `\beta$` | `5$` | `6$` | `7$` | `8$` | `10$` |
|---|---|---|---|---|---|
**`m$`** | `9.79\times10^{-4}$` | `3.587\times10^{-2}$` | `0.240569$` | `0.616253$` | `0.359865$` |
**`m/\beta$`** | `1.96\times10^{-4}$` | `5.98\times10^{-3}$` | `3.44\times10^{-2}$` | `7.70\times10^{-2}$` | `3.60\times10^{-2}$` |

**⇒ `m/\beta$` **非单调**（`\beta=8$` 峰、`\beta=10$` 回落）⇒ **渐近区尚未到达**，不能用它检验 `m=\beta\Delta$`。**

**（`\beta=8,10$` 落在 `jm=8$` 截断不可靠区，见第 330 轮。）**

**⇒ 这条我不下结论。**

---

## E. 状态

| 件 | 判 |
|---|---|
**分叉2 的二分排除定理（(H1)+(H2) 下）** | **`[T]$`（我核过，穷尽）** |
**剩余通道的精确形式 `\Delta(\beta)=m_0a(\beta)/\beta$** | **`[T]$`** |
**MK 保持 `V$` ⇒ `\Delta$` 不变 ⇒ 无法关 GAP-2** | **`[T]$`** |
**`m/\beta$` 的数值检验** | `[U]$`（渐近未到） |
**GAP-1（UV）** | `[U]$` |
**GAP-2（IR）** | `[U]$`（通道已精确化，但无人给出 `V_{\rm eff}$`） |
**Clay** | **`[U]$`** |

---

## F. 距离 clay

**`[T]$（净）：**

$$\boxed{\ \textbf{剩余通道}:\ \Delta(\beta)=m_0a(\beta)/\beta\ ;\qquad \textbf{MK 保持 }V\Rightarrow\Delta\ \text{常数}\Rightarrow\textbf{ MK 不足}\ }$$

**⇒ 本轮把 (C2) 的剩余通道从「`\Delta\to0$`」压成**带渐近自由系数的等式**，并证明**MK 类单耦合递推不够**。**

**⇒ 缺口不变（GAP-1 + GAP-2），但 GAP-2 的**唯一可行形式**现在写清楚了。**
