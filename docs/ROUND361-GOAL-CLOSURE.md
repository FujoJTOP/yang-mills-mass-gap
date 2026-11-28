# 第 361 轮：**goal-c4de6ecc 的收口** —— 四条逐项回答

**未截断（`jm\to\infty$`）时 `V_G$` 与 `T$` 的顶部谱结构，及 `\beta_s\to\infty$` 端质量隙。**

---

## (1) `W_{\max}(\infty)$` 是否 `=6$`？是否被 `L^2$` 向量取到？

$$\boxed{\ W_{\max}(\infty)=\|V\|_{\infty}=6\quad\textbf{（}L^\infty\textbf{ 上取到）};\qquad \textbf{不被 }L^2\textbf{ 向量取到}\ }$$

**证据（`[T]$`）：**

- **`V(g)=\sum_{6}P_{\mu\nu}(g)$`，`|P_{\mu\nu}|\le1$` ⇒ `|V|\le6$`；`V(\mathbb 1)=6$` 精确。**
- **`V$` 在群基下是**乘以连续函数** ⇒ 谱 = 实质值域 = **连续谱** `[V_{\min},6]$`。**
- **`V=6$` 只在单点 `g=(1,1,1,1)$` 取到 ⇒ `L^2$` 中无本征矢。**
- **`W_{\max}(jm)\uparrow6$`：`3.000$`、`3.333$`、`4.000$`、`4.428$`、`4.796$`、`5.019$`、`5.203$`、`5.337$`、`5.454$`（`jm=1..9$`），`6-W_{\max}\sim C(0.82)^{jm}$`。**

---

## (2) 顶本征空间维数是否收敛？二重简并是否解除？

$$\boxed{\ \textbf{问题消解}：\ V\ \textbf{在极限下没有顶本征空间}\ }$$

**证据（`[T]$`）：**

- **由 (1)：`sup V=6$` 不被取到 ⇒ **`V$` 无顶本征矢** ⇒ "顶本征空间维数"在极限下**无定义**。**
- **有限 `jm$` 的简并多重数随 `jm$` **剧变**：`1$`（`jm=1$`）、`\ge6$`（`2$`）、`(2,4,2)$`（`3$`）、`\ge5$`（`4$`）、`2$`（`6$` 的 `S_4$`-trivial 顶）⇒ **非对称性保护 ⇒ 截断伪影**。**
- **已排除的候选：`C$`（电荷共轭，在顶空间上**恒等**）、`S$`（`m\leftrightarrow n$`，同样恒等）、Kramers（`jm=1$` 顶是 1 重）、伴随 `SU(2)$`（= 规范群，已商掉）。**

**⚠️ 但对 `T=M_fKM_f$`（**紧**，第 331/332 轮）：`t_1$` **单重**（Krein–Rutman：`K$` 核 `>0$` + `M_f$` 乘法正函数 ⇒ 正性改善）⇒ **`T$` 的顶本征空间是 1 维 `[T]$`。** 那个"2 重"从来是 `V$` 的、不是 `T$` 的。**

---

## (3) `K$` 在顶本征空间上的作用（是否仍为标量）？

$$\boxed{\ \textbf{截断模型（}jm=6\textbf{，}S_4\textbf{-trivial 顶二重空间）}:\ K=c(\beta_t)\,\mathbb 1\quad\textbf{机器精度}\ [T]\ }$$

**证据（第 344 轮）：`\langle e_i|K|e_j\rangle$` 的比值 `=1.0000000000$`（`\beta_t=1,2,5,20,100$` 全部）。**

$$\boxed{\ \textbf{极限下：问题同样消解（`V$` 无顶空间）；但对 }T\textbf{：}K\textbf{ 在 }T\textbf{ 的顶矢附近\textbf{不是}标量}\ [T]\ }$$

**理由（第 351–358 轮）：`T$` 的顶矢集中在 `\theta=0$` 附近；`K$` 在那里是**热核**（高斯，方差 `4/\beta_t$`），不是常数 ⇒ 它决定横向谐振的"质量" `M=\beta_t/4$`。**

---

## (4) `m(\beta_s\to\infty)$` 的极限是否为正？

$$\boxed{\ m(\beta_s\to\infty)>0\ \textbf{且发散}\qquad\Longrightarrow\qquad \textbf{连续极限平凡}\ [C]\ }$$

**两条支（第 355/358/360 轮）：**

$$(Q):\ m_Q\sim\Big(\frac{\beta_s}{\beta_t^2}\Big)^{1/3}\ (\beta_s\gg\beta_t^2);\qquad (H):\ m_H=\sqrt{\frac{\beta_s}{\beta_t}}\ (\beta_s\ll\beta_t^2)$$

**(H) 是**精确**的（`c_h=1/8$`、`\omega=\sqrt{\beta_s/\beta_t}$`，`[T]$`）；(Q) 是四次振子渐近（`[C]$`）。**

**沿连续轨迹 `\beta_t\sim2e^{2.69171\beta_s}$` ⇒ `\beta_s\ll\beta_t^2$` ⇒ **(H) 区**：**

$$m_{\rm phys}=\frac{m}{a_t}=\frac{\sqrt{\beta_s\beta_t}}{2}\ \longrightarrow\ \infty$$

**⇒ **质量发散 ⇒ 连续极限平凡**（`[C]$`：未在 `jm\to\infty$` 下数值验证）。**

---

## 汇总表

| 条目 | 答案 | 判 |
|---|---|---|
**(1)** `W_{\max}(\infty)$` | `=6$`；**不被 `L^2$` 取到** | **`[T]$`** |
**(2)** 顶本征空间维数 | **问题消解**（`V$` 无顶空间）；`T$` 的顶是 **1 维** | **`[T]$`** |
**(3)** `K$` 在顶空间 | 截断：**标量**（机器精度）；极限：消解 | **`[T]$`** |
**(4)** `m(\beta_s\to\infty)$` | **正且发散** ⇒ 连续极限平凡 | `[C]$`** |

---

## 诚实的三条限定

1. **(4) 是 `[C]$`**：两条支的标度只在 `\beta_s\gg\beta_t^2$`（Q）或 `\ll$`（H）成立；**交叉区 `\beta_s\approx\beta_t^2$` 无控制**。
2. **`jm$` 截断**：所有数值证据限于 `jm=6$`、`\beta\le3$`；`\beta_s=12$` 的单点吻合不构成验证。
3. **第 345 轮的简并来源仍未解释**（三个候选 + Kramers 已排除）；但它在 `\beta_s\to\infty$` 端**无影响**（`V$` 无顶空间）。

---

## 净产出（`[T]$`，本 goal）

$$\boxed{\ \begin{aligned}
&\textbf{(i)}\ \sup V=6\ \textbf{不被取到（连续谱）}；\quad W_{\max}(jm)\uparrow6\ \textbf{几何收敛};\\
&\textbf{(ii)}\ V\ \textbf{在极大点四阶退化}:\ V=6-\tfrac18\sum_{\mu<\nu}|\theta_\mu\times\theta_\nu|^2+O(\theta^6);\\
&\textbf{(iii)}\ \textbf{恒等式}\ Q=\tfrac1{16}\big[S^2-\tr M^2\big]\ \Longrightarrow\ \max Q=\tfrac1{24};\\
&\textbf{(iv)}\ T\ \textbf{紧（}K\ \textbf{紧）}\Longrightarrow t_1\ \textbf{单重};\quad K\ \textbf{在截断顶空间上标量};\\
&\textbf{(v)}\ m_H=\sqrt{\beta_s/\beta_t}\ \textbf{精确};\quad m_{\rm phys}=\tfrac12\sqrt{\beta_s\beta_t}\to\infty\ ([C])
\end{aligned}\ }$$
