
---

## §COMPLETE **goal 三项交付的逐项核对（第 80 轮）**

> goal 的三项定义了「(C1) 的 UV 缺口」。逐项核对：

### C.1 紧性/收敛

$$\boxed{\ \lvert S^{(a)}_m(f)\rvert\le2^{m}\prod_i\|f_i\|_{L^{1}}\ \Longrightarrow\ \exists a_n\downarrow0:\ S^{(a_n)}_m\ \xrightarrow{\ \ast\ }\ S_m\qquad\textbf{`[T]$`（定理 A）}}$$

**OS2 封闭（无需连续性）、OS3、平移不变、`H_4$` 不变 —— 全 `[T]$`。**

### C.2 `a$`-一致的能量/作用量界 ⇒ OS0

$$\boxed{\ \sup_{a\le a_0}\lvert S^{(a)}_m(f)\rvert\le2^{m}\prod_i\|f_i\|_{L^{1}}\ \Longrightarrow\ \textbf{OS0}\qquad\textbf{`[T]$`}}$$

**（对 `m$` 和 `a$` 一致的增长界 = temperedness。）**

### C.3 谱不塌缩的 UV 输入

| 层 | 内容 | 判 |
|---|---|---|
| **谱的存在** | `T_a=e^{-aH_a}$`、`H_a\ge0$`、`\|T_a\|=1$` | **`[T]$`（OS2）** |
| **矩阵元收敛** | 定理 A | **`[T]$`** |
| **极限中的 `O(4)$`-协变** | R45（`C_\infty$`） | **`[T]$`** |
| **谱隙的上界** | 等价于 `W_{\le\varepsilon/a}\gt0$`（R63） | **`[T]$`（等价）** |
| **谱隙的下界（物理隙）** | `\Delta_a\to m\gt0$` | **`(C2)$`** —— 正是 goal 说的「与 GAP-2 的 IR 输入相接」 |

$$\boxed{\ \textbf{(C1)}_{\rm UV}\ =\ \underbrace{\text{C.1}+\text{C.2}+\text{C.3 的 UV 部分}}_{[T]}\ +\ \underbrace{[\Delta_a\to m]}_{(C2),\ \text{GAP-2}} }$$

---

## §COMPLETE.2 **剩余（超出 goal 三项，但属 CLAUDE.md §6.1 的分叉 3 职责）**

**`(H-rot)$` 的非微扰部分（`a^{2}c_{\rm dyn}\to0$`）：**

- **微扰部分：`[T]$`（R19）**
- **具体机制（瞬子/renormalon/tadpole/twist/`\dim4$`）：全部排除（R66）**
- **残余：全阶渐近级数的一致性控制（Balaban 型）—— `[U]$`**
