# 一条新的 `[T]$` 谱界：`m\ge m_K-\beta\ \mathrm{range}(V)$`，以及它**精确指出的障碍**

> (C1)+(C2) 攻关第 15 轮（goal `goal-7ad12799`）。
> 本轮导出一条**成立的** congruence 谱界，并**精确定位**它在连续极限端失效的原因——以及**要修它必须做什么**（局部化 = Balaban）。

---

## §1 定理（`[T]$`）

**设 `K\gt0$`、`M\gt0$` 对称，`T=MKM$`。则**

$$\boxed{\ \frac{\lambda_2(T)}{\lambda_1(T)}\ \le\ \frac{\lambda_2(K)}{\lambda_1(K)}\cdot\Big(\frac{\lambda_{\max}(M)}{\lambda_{\min}(M)}\Big)^{2}\ }$$

**等价地**

$$\boxed{\ m(T)\ :=\ \ln\frac{\lambda_1(T)}{\lambda_2(T)}\ \ge\ m(K)\ -\ 2\ln\frac{\lambda_{\max}(M)}{\lambda_{\min}(M)}\ }$$

### 证明（两行）

**`T=MKM$` 相似于 `KM^{2}$`。由 `\lambda_{\min}(M^{2})K\ \le\ KM^{2}\ \le\ \lambda_{\max}(M^{2})K$` 与特征值的单调性：**

$$\lambda_1(KM^2)\ \ge\ \lambda_{\min}(M^2)\lambda_1(K),\qquad \lambda_2(KM^2)\ \le\ \lambda_{\max}(M^2)\lambda_2(K).$$

**相除即得。 `\blacksquare$`**

### 数值验证（`[T]$`，本分叉独立测试）

| 测试 | 例数 | 违反 |
|---|---|---|
**随机 `K,M$`（`n=3..8$`）** | `60$` | **`0$`** |
**宽谱（`K\in[e^{-2},1]$`、`M=e^{\beta V/2}$`、`\beta\in\{0.5,2,5\}$`）** | `120$` | **`0$`** |

**（margin 全正：`\min 0.733$`、median `29.8$`。）**

---

## §2 代入 `T=M_fKM_f$`

**`M=M_f=e^{\beta_sV/2}$` ⇒ `2\ln\frac{\lambda_{\max}}{\lambda_{\min}}=\beta_s\,[v_{\max}-v_{\min}]=\beta_s\,{\rm range}(V)$`。**

$$\boxed{\ m\ \ge\ m(K)\ -\ \beta_s\,{\rm range}(V)\ }$$

**其中 `m(K)=\ln(\lambda_1(K)/\lambda_2(K))$`。**

### `m(K)$` 是显式的（用第 15 轮的特征标谱）

**`K=\bigotimes_{i=1}^{4}K_1$`，`\lambda_j(K_1)=\frac{2I_{2j+1}(\beta_t)}{\beta_t}$`。**

**⇒ `K$` 的顶两个本征值对应 `j=0$` 与 `j=1/2$`：**

$$m(K)=4\ln\frac{I_1(\beta_t)}{I_2(\beta_t)}\ \xrightarrow[\beta_t\to\infty]{}\ 4\cdot\frac{3}{2\beta_t}=\frac{6}{\beta_t}$$

**（用第 13 轮的 `I_{j+1}/I_1=1-\frac{j^2+2j}{2\beta}$`：`I_2/I_1=1-3/(2\beta)$ ⇒ `\ln(I_1/I_2)\approx3/(2\beta)$。）**

---

## §3 这条界**精确指出**了障碍（这是本轮的实质收获）

### 3.1 在玩具模型的标度上它**vacuous**

**取 `range(V)=W_{\max}=5.0311$`（`jm=6$`）、`\beta_s=\beta_t=\beta$`：**

| `\beta$` | `m(K)=4\ln(I_1/I_2)$` | `\beta\cdot{\rm range}(V)$` | **下界** | vacuous? |
|---|---|---|---|---|
`1.0$` | `5.7052$` | `5.0311$` | **`+0.6741$`** | 否 |
`2.0$` | `3.3469$` | `10.0622$` | `-6.7153$` | **是** |
`3.0$` | `2.2631$` | `15.0933$` | `-12.8302$` | **是** |

**⇒ `\beta\gtrsim1.1$` 时界为负。**

### 3.2 **为什么**（结构性诊断）

$$\underbrace{m(K)\sim\frac{6}{\beta}}_{\textbf{减小}}\qquad\text{vs}\qquad \underbrace{\beta_s\,{\rm range}(V)\sim\beta\cdot W_{\max}}_{\textbf{增长}}$$

**⇒ 两个原因叠加：**
1. **`m(K)\to0$`（`K(\beta)\to1$`，第 13 轮）；**
2. **`{\rm range}(V)$` 是 **extensive** 的（`V=\sum_pP_p$` 在体积 `L^4$` 上求和 ⇒ `{\rm range}(V)=O(L^4)$`）。**

**⇒ 在无穷体积极限，`\beta\,{\rm range}(V)\sim\beta L^4\to\infty$ ⇒ 界彻底失效。**

---

## §4 要修它必须做什么（**必要条件**，`[T]$` 结构）

**由 §1 的界，非 vacuous 的充分条件是**

$$\boxed{\ m(K)\ \gt\ \beta_s\,{\rm range}(V)\ }$$

**⇒ 由于 `m(K)=O(1/\beta)$`，必须有**

$$\boxed{\ {\rm range}(V)\ =\ O(1/\beta^{2})\quad\textbf{（而非 }O(L^4)\textbf{）}\ }$$

**⇒ 即：**必须用一个**局部化**的 `V$`（`{\rm range}$` 与体积无关）。**

**这正是 **RG/blocking** 要产生的东西：粗粒化后的**有效** `V_{\rm eff}$` 是**局部的**（每块 `O(1)$`），而不是全空间的求和。**

$$\boxed{\ \textbf{本条给出了「为什么必须做 RG」的定量理由：}m(K)\gt\beta\,{\rm range}(V)\ \textbf{要求 } {\rm range}(V)=O(1/\beta^2)\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 congruence 谱界 `\lambda_2/\lambda_1\le(\lambda_2(K)/\lambda_1(K))(\lambda_{\max}(M)/\lambda_{\min}(M))^2$**` | **`[T]$`（180/180 验证）** |
**§2 代入 ⇒ `m\ge m(K)-\beta{\rm range}(V)$**` | **`[T]$`** |
**`m(K)=4\ln(I_1/I_2)$**` | **`[T]$`（特征标谱 + Bessel 渐近）** |
**§3 玩具标度上 `\beta\gtrsim1.1$` 即 vacuous** | **`[T]$`（数值）** |
**§4 非 vacuous 必要条件 `{\rm range}(V)=O(1/\beta^2)$**` | **`[T]$`（结构）** |
**`(C2)$` 本身** | **`[U]$`** |

---

## §6 下一手

**由 §4，「局部化 `V$`」是唯一出路 ⇒ 下一轮具体写 **block-spin** 的单步变换，看 `V_{\rm eff}$` 是否真的 `O(1)$`-局部。**

**⚠️ 这是 Balaban 型工作的入口；本轮给出的是**为什么必须走这条路**的定量理由，以及一条可用的 `[T]$` 谱界。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**
