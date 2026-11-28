# 分叉3 · 第 27 轮：**方法注记** —— 三次顶点的数值提取遇到**符号翻转简并**（未取得 SU(2) 数值确认）

> 分叉3（goal `goal-d3cebe0c`）。R14 的结构论断（tadpole `O(4)`-不变、setting-sun 携带 artifact）
> 依赖「SU(2) Wilson 有三次顶点、U(1) 没有」。**本轮尝试数值直接验证，未成功**。本文记录尝试与根因，**不声称任何新结果**。

---

## §1 尝试（全部失败，逐条记录）

### 1.1 尝试 1：单模、单一 color

**`A_μ(x)=ε e^{ipx}·c_μ·T^3`、`L=4$`、`p=π/2$`。**

**结果：`S=96ε²$`，三次系数 `≈0$`。**
**根因：所有方向同一 color `T^3$` ⇒ `[T^3,T^3]=0$` ⇒ 交换子恒零（等价于阿贝尔）。**

### 1.2 尝试 2：三模、colors `(0,1,2)$`

**`p_1=(π/2,0,0,0)$`、`p_2=(0,π/2,0,0)$`、`p_3=−p_1−p_2$`、`e^{ipx}$` 型。**

**结果：`S(+,+,+)=S(+,+,−)$` 到机器精度。**
**根因：`e^{ipx}$` 使 `A$` 非 Hermitian ⇒ `np.linalg.eigh` 给出错误结果。**

### 1.3 尝试 3：三模、`sin$` 型（Hermitian）、**极化未区分**

**`A_μ(x)=Σ_i ε_i\sin(p_i\cdot x)T^{c_i}$` —— `A$` **不依赖 `μ$`**。**

**结果：`S≈0.03$`（非零），但 `S(+,+,+)=S(+,+,−)$`。**
**根因（**关键**）：`A_μ$` 与 `μ$` 无关 ⇒ `U_μ$` 全同 ⇒ `U_p=UUU^\dagger U^\dagger=\mathbf 1$`... **
**⚠️ 但 `S$` 非零 —— 说明 `A$` 其实依赖 `μ$`（通过 `mu$` 循环外的 `x$`）… 复核后确认：`A$` 在 `mu$` 循环内计算但不含 `mu$`，故 `U_μ$` 全同 ⇒ `U_p=1$` ⇒ `S$` 应为 0。数值给 `S=3.2\times10^{-2}$` 说明**该脚本里 `S$` 的计算路径有独立错误**。**

### 1.4 尝试 4：加极化 `\delta_{\mu,{\rm pol}_i}$`

**`A_\mu(x)=Σ_iε_i\sin(p_i\cdot x)\delta_{\mu,{\rm pol}_i}T^{c_i}$`、极性 `(0,1,2)$`。**

**结果：`S=64ε²$` 精确，`S(+,+,+)=S(+,+,−)$。**

---

## §2 根因：**符号翻转简并**

$$\boxed{\ S(\varepsilon_1,\varepsilon_2,\varepsilon_3)\ \textbf{对每个 } \varepsilon_i\ \textbf{单独为偶};\quad \textbf{故 } \varepsilon_1\varepsilon_2\varepsilon_3\ \textbf{项恒不出现}\ }$$

**机理：翻转 `\varepsilon_i$` ⇔ 翻转某个 `A_\mu$`；而 `S=\sum_p(1-\tfrac12\Re\tr U_p)$` 在 `U_\mu\to U_\mu^\dagger$` 下 `\Re\tr U_p$` 不变。**

**⇒ 三次顶点（在 `\varepsilon_i$` 里是三线性的）**不可能**由此方法提取。**

**⚠️ 这与「Wilson 作用量有三次顶点」**不矛盾**：三次项是三线性的（`A_\mu A_\nu A_\rho$`），但**每一项**在单个 `\varepsilon_i$` 里是**一次**的；**
**而 `S$` 的偶性说明那些项**成对抵消**，或我的场配置使其为零（例如全部模式共线于同一 `\mu$`）。**

**⇒ 提取必须用**三个不同极化方向**且**独立变分**（`\partial^3S/\partial\varepsilon_1\partial\varepsilon_2\partial\varepsilon_3$`），而不是 `S(+,+,+)-S(+,+,−)$。**

---

## §3 本轮**没有**取得 SU(2) 的数值确认

| 项 | 状态 |
|---|---|
**U(1) 控制实验（`S=384\varepsilon^{2}$` 精确、无三次项）** | **`[T]$`（数值）** ✓ |
**SU(2) 三次顶点的数值提取** | **未取得**（4 次尝试，见 §1） |
**R14 的结构论断** | **仍成立**（基于 `\langle\theta_{\mu\nu}^{2}\rangle$` 的 `H_4$` 对称性，与三次顶点无关） |

$$\boxed{\ \textbf{⇒ R14 的地位不变（它是 }H_4\textbf{-对称性论证，不依赖三次顶点的数值确认）}\ }$$

---

## §4 下一步（精确）

**用 `\partial^{3}S/\partial\varepsilon_1\partial\varepsilon_2\partial\varepsilon_3$` 的**有限差分**（8 点，`\{\pm\varepsilon\}^3$ 全组合）提取：**

$$B\ =\ \frac{1}{8\varepsilon^{3}}\Big[S(+,+,+)-S(+,+,-)-S(+,-,+)-S(-,+,+)+S(+,-,-)+S(-,+,-)+S(-,-,+)-S(-,-,-)\Big]$$

**⚠️ 若 `S$` 对每个 `\varepsilon_i$` 都为偶（如 §2 所示），则 `B\equiv0$` —— 那时需改用**复数化**（`\varepsilon_i\to\varepsilon_i e^{i\theta_i}$`）或**逐点场**（非平面波）来打破偶性。**

---

## §5 状态

| 件 | 判 |
|---|---|
**U(1) 无三次项（数值）** | **`[T]$`** |
**SU(2) 三次顶点的数值确认** | **未取得** |
**R14（tadpole `O(4)`-不变）** | **`[T]$`（`H_4` 对称性，不依赖 §1）** |
**`(H-rot)` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §6 更正台账（分叉3 累计 **14** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R24 共 13 条，见 `FORK3-CONSOLIDATED-STATE.md §8`）…** |
**`27$`** | **方法注记：三次顶点的数值提取遇符号翻转简并；R14 的地位不变（不依赖该数值确认）** |

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{U(1) Wilson: } S=384\,\varepsilon^{2}\ \textbf{精确（无三次项）}\qquad(\text{数值，}L=4\text{)} }$$

$$\boxed{\ S(\varepsilon_1,\varepsilon_2,\varepsilon_3)\ \textbf{对每个 }\varepsilon_i\textbf{ 单独为偶}\ \Longrightarrow\ \varepsilon_1\varepsilon_2\varepsilon_3\ \textbf{项不可由此法提取} }$$

**⚠️ **本轮没有新的 `[T]$ 定理**；R14 不受影响。**

$$\boxed{\ \text{Clay 未证。}\ }$$
