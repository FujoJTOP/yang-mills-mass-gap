# ★ 完整二分定理：`T(\beta)=e^{\beta V/2}K(\beta)e^{\beta V/2}$（`V$` 不流动）**在有限体积内**给不出 (C2)\n\n> **⚠️ 第 27 轮范围更正**：本定理用到 `V$` 的**离散谱** `\{v_i\}$`，故只对**有限体积**（有限 `L$` 和/或 `jm$`-截断）成立。无穷体积下 `range(V)=O(L^4)\to\infty$`、谱连续，二分不适用。见 `docs/SCOPE-CORRECTION-FINITE-VOLUME.md`。\n

> (C1)+(C2) 攻关第 24 轮（goal `goal-7ad12799`）。
> 第 12 轮给了二分（(A) 非退化 / (B) 退化）的**结构**；第 13–14 轮算了 (B) 的系数。
> **本轮把两支合起来，得到一条**完整**的排除定理**：
> **只要 `V$` 不随 `\beta$` 流动，`m(\beta)$` 只能是 `\beta\Delta$`（增长）或 `c/\beta$`（多项式衰减）——**两者都使 `m_{\rm phys}\to\infty$` ⇒ 连续极限平凡。**
> **主对话的实测 `d=1$`（`jm=5,6,7$`）确认单点模型落在 (A)。**

---

## §1 设定与假设

**`T(\beta)=e^{\beta V/2}K(\beta)e^{\beta V/2}$`，其中**

**(H1)** **`V$` 自伴有界、**不依赖 `\beta$`**；`v_{\max}=v_1\gt v_2\ge\cdots$` 为其谱。**

**(H2)** **`K(\beta)$` 是对角正算子（在 `V$` 的本征基下），其对角元**

$$k_i(\beta)\ =\ 1-\frac{s_i}{2\beta}+O(\beta^{-2}),\qquad 0\lt s_i\lt S\lt\infty .$$

**（Wilson 的 `t_j=I_{j+1}(\beta)/I_1(\beta)$` 满足：`s_{j_i}` 由第 13 轮的 `t_j=1-\frac{j^2+2j}{2\beta}+O(\beta^{-2})$` 给出。）**

---

## §2 定理（完整二分）

$$\boxed{\ \begin{aligned}
\textbf{(A)}\ V\ \textbf{顶简单}\ (v_1\gt v_2):&\qquad m(\beta)\ =\ \beta\,(v_1-v_2)\ +\ O(1)\ \longrightarrow\ \infty\\
\textbf{(B)}\ V\ \textbf{顶重数}\ d\ge2:&\qquad m(\beta)\ =\ \frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}\ +\ O(\beta^{-2})\ \longrightarrow\ 0\ \ (\textbf{多项式})
\end{aligned}\ }$$

**其中 `\sigma_{(1)}\le\sigma_{(2)}` 是 `P\,{\rm diag}(s)\,P|_P$` 的最小两个本征值（`P$` = `V$` 的顶本征投影）。**

### 证明

**(A)** **由第 12 轮定理 (A)：`\lambda_j(T)=e^{\beta v_j}(c_j+o(1))$`，`\lambda_1/\lambda_2=e^{\beta(v_1-v_2)}(1+o(1))$。**

**(B)** **由第 12 轮定理 (B)：`\lambda_j(T)=e^{\beta v_{\max}}(\mu_j+o(1))$`，`\mu_j={\rm eig}(PKP|_P)$。**

**由 (H2)：`PKP|_P=I-\frac{1}{2\beta}P{\rm diag}(s)P|_P+O(\beta^{-2})$` ⇒ `\mu_j=1-\frac{\sigma_j}{2\beta}+O(\beta^{-2})`。**

**`\mu$` 最大 ↔ `\sigma$` 最小，故**

$$\frac{\mu_1}{\mu_2}=1+\frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}+O(\beta^{-2})\qquad\Longrightarrow\qquad m=\frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}+O(\beta^{-2}).\qquad\blacksquare$$

**（第 14 轮已在自建模型上数值验证：预测 `5.08804409` vs 实测（`\beta=10^6$`）`5.0876544688$`。）**

---

## §3 推论：**模型类无条件被排除**

**取渐近自由标度 `a(\beta)\sim\Lambda^{-1}e^{-\beta/(8b_0)}\beta^{-b_1/(2b_0^2)}$`。**

$$\textbf{(A)}:\quad \frac{m}{a}\ \sim\ \beta(v_1-v_2)\,\Lambda\,e^{\beta/(8b_0)}\ \beta^{b_1/(2b_0^2)}\ \longrightarrow\ \infty$$

$$\textbf{(B)}:\quad \frac{m}{a}\ \sim\ \frac{c}{2\beta}\,\Lambda\,e^{\beta/(8b_0)}\ \beta^{b_1/(2b_0^2)}\ \longrightarrow\ \infty$$

$$\boxed{\ \textbf{两支都使 } m_{\rm phys}\to\infty\ \Longrightarrow\ \textbf{连续理论无有限质量态}\ \Longrightarrow\ \textbf{平凡}\ \Longrightarrow\ \textbf{与 (C1) 的「非平凡」矛盾}\ }$$

---

## §4 主对话的实测：单点模型落在 **(A)**

**主对话（`session-61acbbbf$`）在 `S_4$`-trivial 表示内（`V_G|_{\rm triv}=6P_{(01)}$`，`#orbits\approx\dimG/23$`）用 Lanczos + 位移求顶层 Ritz 对（`[T]$`）：**

| `jm$` | `V_G$` 顶部（trivial rep） | **顶重数 `d$`** | `\lambda_1-\lambda_2$` |
|---|---|---|---|
`5$` | `5.367084,\ 4.777639,\ 4.694109,\ldots$` | **`1$`** | `0.589$` |
`6$` | `5.650712,\ 5.005695,\ 4.931705,\ldots$` | **`1$`** | `0.645$` |
`7$` | `5.797112,\ 5.187443,\ 5.112132,\ldots$` | **`1$`** | `0.610$` |

$$\boxed{\ d=1\ \Longrightarrow\ \textbf{情形 (A)}\ \Longrightarrow\ m\sim\beta\Delta\ \Longrightarrow\ \textbf{与 (C2) 不相容}\ }$$

**这与他们 `\beta=8,10$` 的实测一致（`ma$` 回升到 `0.2$`–`0.6$`；`\beta\approx7$` 的 `2\times10^{-4}$` 是相消点、不是零点）。**

---

## §5 一处必须更正的旧说法（第 12 轮 §4）

**第 12 轮我写「退化在规范理论里是结构性的：`W_{\max}$` 的重数在 `jm=4$` 时 `\ge7$`」。**

**⚠️ 不成立**：那个 `\ge7$` 是**全空间**的重数；而 `K$` 能起分裂作用的只有 `S_4$`-trivial 表示内，**该表示内顶是单重的（`d=1$`）**。

$$\boxed{\ \textbf{⇒ 「结构性退化」不能给 (C2) 提供入口}\ }$$

**已在 `docs/BETA-ASYMPTOTICS-OF-T.md` §4 就地更正。**

---

## §6 所以剩下什么

**由 §3 与 §5：**

$$\boxed{\ \textbf{单点框架（}V\ \textbf{固定）内没有路。唯一自由度：换一个 }\beta\textbf{-流动的 } V\ }$$

**⇒ 这正好回到第 13/16 轮的 RG 结论：需要 `V$` 随 `\beta$` 流动（blocking/有效作用量）。**

---

## §7 状态

| 件 | 判 |
|---|---|
**§2 完整二分定理**（(A) `\beta\Delta$`；(B) `c/\beta$**`） | **`[T]$`** |
**(B) 的系数 `(\sigma_{(2)}-\sigma_{(1)})/2$**` | **`[T]$`（第 14 轮数值验证）** |
**§3 模型类无条件排除** | **`[T]$`** |
**§4 单点模型 `d=1$`（主对话实测）** | **`[T]$`（他们的领地，我采用）** |
**§5 更正「结构性退化」** | **`[T]$`** |
**要 (C2) 必须 `V$` 流动** | **`[T]$`（结构）** |

---

## §8 下一手

**二分已封闭。剩下的唯一出路是 `\beta$`-流动的 `V$`（RG）。**

**下一轮：把「`V$`-流动」写成**最小可检验**的形式——例如：一步 blocking 后 `V_{\rm eff}(\beta')$` 与 `V(\beta)$` 的关系；若 `V_{\rm eff}$` 的顶隙 `v_1-v_2$` 随 `\beta$` **减小**（而不是固定），则 (A) 的 `\beta\Delta$` 变为 `\beta\Delta(\beta)$`，有可能给出 `\Theta(a)$`。**

**⚠️ 这是 (C2) 唯一还开着的定量通道。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**

---

> **⚠️ 全库更正横幅（第 119 轮重发；第 114 轮那一版因编码事故损坏，已替换）**
> 本文若出现下列任一论证，**均已撤回**，请以 `docs/THEOREM-MODEL-CLASS-CLOSURE.md` §113 为准：
>
> 1. **「`k=22/3\notin\mathbb Z` ⇒ 所需机制不可能」** —— **已撤回**（第 111 轮）：
>    该论证把 `n` 固定成 1；取 `n=3,\ k=11h^\vee=22` 得 `2\cdot3\cdot\pi^2/22=2.6917102912=c_{\rm req}`
>    （**逐位相同**）。数集隶属 ≠ 构型可实现。
> 2. **sphaleron 行（`c_d=6.5797`）** —— **已撤回**（第 112 轮）：`6.58<2\pi^2=19.74` **违反 Bogomolny**；
>    sphaleron 是静态 3D 鞍点（欧氏作用量 `\to\infty`），**不是** 4D 有限作用量构型。
> 3. **`\mathcal C=\{0\}\cup\{2n\pi^2/k\}` 的「k-free 更强版」** —— **已撤回**（第 111 轮）：
>    `k` 可任意大 ⇒ 该族含任意小正元 ⇒ 从 `\notin[2\pi^2,\infty)` 推不出 `\notin\{2n\pi^2/k\}`。
>
> **仍成立的（`[T]`）**：`\mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)`，
> `c_{\rm req}=2.6917<2\pi^2=19.739` ⇒ `c_{\rm req}\notin\mathcal C_{\rm phys}`；
> **物理障碍是 `\rho=S_{\rm req}/S_{\min}=3/22<1`（Bogomolny 挡住 `Q\ne0` 的隧穿）。**
> **⚠️ 限定**：Bogomolny 只排除 `Q\ne0`；`Q=0` 但 `c_d\in(0,2\pi^2)` 的非微扰机制**不被本论证覆盖**。
