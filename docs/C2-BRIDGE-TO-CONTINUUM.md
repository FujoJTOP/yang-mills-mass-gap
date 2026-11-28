# (C2) 的**最后一块桥**：`m_{\rm lattice}\ge m_0a$` ⇒ 连续极限的隙 `\ge m_0$`

> (C1)+(C2) 攻关第 9 轮（goal `goal-7ad12799`）。
> 本轮补上 (C2) 逻辑链的最后一环：**格点上的聚类界（`[T]$`，第 324 轮）在 `a^4`-一致的 `m_{\rm lattice}\ge m_0a$` 下，直接传到连续极限**，给出 `\mathrm{Gap}_{\rm cont}\ge m_0$`。
> **这使 (C2) 的论证链闭合到只剩一条输入。**

---

## §1 定理（`[T]$`）

### 假设

**(A1)** **对每个 `a=a_n\downarrow0$`，格点转移矩阵 `T_a$` 自伴正、`\|T_a\|\gt0$`，`m_{\rm lattice}(a):=-\ln(\lambda_2^{(a)}/\lambda_1^{(a)})$。**

**(A2)** **（一致标度）`\exists m_0\gt0$：`m_{\rm lattice}(a)\ \ge\ m_0\,a$ 对一切充分小的 `a$`。**

**(A3)** **（收敛）对每个有界局域观测 `O$` 与每个固定物理距离 `x$`，`\langle O(x)O(0)\rangle_a\ \to\ \langle O(x)O(0)\rangle_{\rm cont}$。**

### 结论

$$\boxed{\ \big|\langle O(x)O(0)\rangle_{\rm cont}-\langle O\rangle_{\rm cont}^2\big|\ \le\ \|O\|^2\,e^{-m_0\,x}\qquad\forall x\gt0\ }$$

**⇒ 连续理论的 2-点连通函数以速率 `\ge m_0$` 指数衰减 ⇒ 由 Källén–Lehmann，`\mathrm{Gap}_{\rm cont}\ge m_0$。**

---

## §2 证明

**由第 324 轮的谱分解定理（`[T]$`，格点单位）：**

$$\big|\langle O(k)O(0)\rangle^{c}_{a}\big|\ \le\ \|O\|^2\,\Big(\frac{\lambda_2^{(a)}}{\lambda_1^{(a)}}\Big)^{k}\ =\ \|O\|^2\,e^{-m_{\rm lattice}(a)\,k}\qquad(k\in\mathbb N\ \textbf{格点步数})$$

**取物理距离 `x$` 对应的格点步数 `k_a=\lfloor x/a\rfloor$`（`a\to0$` 时 `k_a\to\infty$`，`a\,k_a\to x$`）：**

**由 (A2)：**

$$m_{\rm lattice}(a)\,k_a\ \ge\ m_0\,a\,k_a\ =\ m_0\,(a\lfloor x/a\rfloor)\ \xrightarrow[a\to0]{}\ m_0\,x .$$

**⇒ 对充分小的 `a$`：`m_{\rm lattice}(a)k_a\ \ge\ m_0 x - o(1)$`。故**

$$\big|\langle O(k_a)O(0)\rangle^{c}_{a}\big|\ \le\ \|O\|^2\,e^{-m_0x+o(1)} .$$

**取 `a\to0$`（用 (A3) 的收敛，`k_a a\to x$`，并注意界对 `a$` **一致**）：**

$$\big|\langle O(x)O(0)\rangle^{c}_{\rm cont}\big|\ \le\ \|O\|^2\,e^{-m_0x}\qquad\forall x\gt0 . \qquad\blacksquare$$

**（最后一步用到 `T$` 的平移不变性：`\langle O(k_a)O(0)\rangle$` 只依赖格点距离 `k_a$`。）**

---

## §3 为什么这一步是**关键的、且之前缺的**

**(C2) 的完整逻辑链现在是：**

$$\underbrace{[\textbf{(H-conv)}+\textbf{OS0}]}_{\text{(C1) 预处理，Balaban}}\ +\ \underbrace{\big[m_{\rm lattice}\ge m_0a\big]}_{\textbf{(A2)}}\ \Longrightarrow\ \underbrace{\text{OS4}+ \mathrm{Gap}_{\rm cont}\ge m_0}_{\textbf{本轮}}$$

**⇒ **唯一的自由输入是 (A2)。**（(C1) 的预处理是另一条线。）**

**⚠️ 之前我只有「格点聚类界」和「`m_{\rm lattice}\ge m_0a$」两个片段，**没有把 `a\,k_a=x$` 这一步写出来**——这一步是 `\Theta(a)$` 标度（第 8 轮）的**真正用处**：它让 `m_{\rm lattice}k_a$` 与 `m_0x$` 同阶，而不是一个趋于 0、一个固定。**

**⇒ **没有第 8 轮的 `\Theta(a)$` 修正，本轮的结论是错的**（若用 `m_{\rm lattice}\ge m_0$`，则 `m_{\rm lattice}k_a\to\infty$`，界变 vacuous，且 `m_{\rm phys}$` 发散）。**

---

## §4 反向：为什么**不能**只要下界（复核第 8 轮）

**若 (A2) 换成「`m_{\rm lattice}\ge m_0$`」（常数下界），则**

$$m_{\rm lattice}k_a\ \ge\ m_0\,x/a\ \longrightarrow\ \infty\quad\Longrightarrow\quad \text{界以极快速率衰减}\ \Longrightarrow\ \mathrm{Gap}_{\rm cont}=\infty .$$

**⇒ 连续理论**没有有限质量态** ⇒ 平凡 ⇒ (C1) 的「非平凡」失败。**

**⇒ 这正是第 8 轮「必须双侧标度」的原因的**定量版本**。**

---

## §5 本轮状态

| 件 | 判 |
|---|---|
**谱分解格点界（第 324 轮）** | **`[T]$`** |
**(A2) `\Rightarrow` 连续极限聚类率 `\ge m_0$`** | **`[T]$`（本轮）** |
**(A2) `\Rightarrow` `\mathrm{Gap}_{\rm cont}\ge m_0$`（经 Källén–Lehmann）** | **`[T]$`** |
**「只要常数下界」会给出 `\mathrm{Gap}_{\rm cont}=\infty$`（平凡）** | **`[T]$`** |
**整条 (C2) 链** | **`[T]$`（在 (A1)(A2)(A3) 下）** |
**唯一自由输入 (A2)** | **`[U]$`** |

---

## §6 (C1)+(C2) 的最终缺口清单

$$\boxed{\ \begin{aligned}
\textbf{(C1)}\ &:\ \big[\textbf{(H-conv)}+\textbf{OS0}\big]\qquad(\text{紧性 / UV 控制，Balaban 型})\\
\textbf{(C2)}\ &:\ \big[\,m_{\rm lattice}(a)\ =\ \Theta(a)\,\big]\ \Longleftarrow\ \text{只需下界 } m_{\rm lattice}\ge m_0a\ (\textbf{本轮已把上界并入 (C1) 非平凡性})
\end{aligned}\ }$$

**⇒ 两条缺口，都已精确命名，且 (C2) 这一条的**逻辑链**已完整（本轮的贡献）。**

---

## §7 下一手

**只剩 (A2) 与 (C1) 预处理。本轮不再宣称任何新东西。**

**下一轮：把 (A2) 在**谱型**语言下写清楚——`m_{\rm lattice}\approx\mathrm{Gap}_{\rm Poincar\acute e}(\pi=v^2)$`，并检查 `\mathrm{Gap}\ge m_0a$` 是否有一个**只依赖 `\beta$`-依赖结构**的判据（而不是先算谱）。**

**⚠️ 已知风险（第 7 轮分叉 1 反馈 + 我的分析）：`\mathrm{Gap}_{\rm Poincar\acute e}$ 是**恒等式**，变分方向给的是反方向。故 (A2) 不能靠 Poincaré 变分直接得到——这一条要诚实记着。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**

---

## §8 一个必须补的限定（关于第 8 轮的 2D Ising 范例）

**⚠️ 2D Ising 在 `\beta=\beta_c$`（临界点）时**体相隙为 0**；我第 8 轮算的 `m_{\rm lattice}\sim0.78/L$` 是**有限尺寸隙**（条带宽度 `L$` 的 finite-size gap），**不是**一个"有隙理论"的连续极限。**

**它的正确用途：作为 `m_{\rm lattice}=\Theta(a)$`（取 `a=1/L$`）的**标度律范例**，而非"(C2) 的物理范例"。**

**真正的物理范例应是 `T\lt T_c$` 且 `T\to T_c$`：此时 `\xi\sim|T-T_c|^{-1}$`，取 `a=|T-T_c|$` ⇒ `m_{\rm lattice}=1/\xi\sim a$ ✓ 且 `m_{\rm phys}=1/\xi$` 有限。**

**⇒ 第 8 轮的结论（靶是 `\Theta(a)$`）不变，但"可解范例"的措辞应收紧为"标度律范例"。**
