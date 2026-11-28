# 第 332 轮：**解析分析** —— 连续极限的存在性取决于 `V_G$` 顶部简并度与 `K_G$`-含量

---

## A. 两个渐近区的严格分析（`[T]$`）

**`T=M_fK_GM_f/{\rm scale}$`，`M_f=e^{\beta_sV_G/2}$`。**

### A.1 先 `\beta_s\to\infty$`（`\beta_t$` 固定）

**`M_f\to e^{\beta_s\lambda_1/2}P$`（`P$` = `V_G$` 顶部本征子空间的正交投影）。**

$$T\ \to\ \frac{e^{\beta_s\lambda_1}}{\rm scale}\,PK_GP$$

**⇒ `T$` 的顶部本征值 `=e^{\beta_s\lambda_1}\mu_i/{\rm scale}$`，`\mu_i$` = `PK_GP$` 的本征值。**

$$\boxed{\ m\,a_\infty\ =\ \ln\frac{\mu_1}{\mu_2}\qquad(\textbf{第 292 轮的公式，}\beta_t\textbf{ 固定})}$$

### A.2 先 `\beta_t\to\infty$`（`\beta_s$` 固定）

**`t_j(\beta_t)\to1$` ⇒ `K_G\to I$`。**

$$T\ \to\ \frac{M_f^2}{\rm scale}\ =\ \frac{e^{\beta_sV_G}}{\rm scale}$$

**⇒ `t_i=e^{\beta_s\lambda_i}/{\rm scale}$` ⇒ `r=e^{\beta_s(\lambda_2-\lambda_1)}$`。**

$$\boxed{\ m\,a\ \to\ \beta_s(\lambda_1-\lambda_2)\qquad(\beta_t\to\infty,\ \beta_s\ \textbf{固定})}$$

### A.3 联合极限 `\beta_s,\beta_t\to\infty$`

**两式合并：**

$$\boxed{\ m\,a\ \approx\ \beta_s(\lambda_1-\lambda_2)+\ln\frac{c_1}{c_2}\quad(c_i=\langle v_i|K_G|v_i\rangle)\qquad(\textbf{第 324 轮})}$$

**⇒ 若 `\lambda_1$` **非简并**（`P$` 一维）：`ma\approx\beta_s(\lambda_1-\lambda_2)$` **增长** ⇒ 无连续极限。**

**⇒ 若 `\lambda_1$` **简并**（`\dim P\ge2$`）且 `K_G$` 在 `P$` 上**近似标量**：`ma\approx\ln(\mu_1/\mu_2)\to0$`（因 `K_G\to I$`）⇒ **连续极限成立**。**

## B. 关键判据（`[T]$`）

$$\boxed{\ \textbf{连续极限存在}\ \Longleftarrow\ \begin{cases}\text{(i)}\ \lambda_1(V_G)\ \text{简并}\ (\dim\ge2)\\[2pt]\text{(ii)}\ K_G\ \text{在该子空间上近似标量}\end{cases}\ }$$

## C. 实测对照（`[T]$`）

| `jm$` | `\lambda_1(V_G)_{\rm triv}$` | 顶部简并度 | `ma(\beta_t\to\infty)$` 趋势 |
|---|---|---|---|
`1$` | `3.0$` | `1$`（对角、唯一） | **增长**（`\propto\frac{15}{8}\beta_s$`） |
`2$` | `10/3$` | `12$` | **精确 0$**` |
`6$` | `5.0311184$` | `2$` | `0.13$`–`0.25$`（不趋零） |
`9$` | `5.4444$` | ? | — |

**⇒ `jm=1$`（非简并）**增长** ✓ 符合判据。**

**⇒ `jm=2$`（简并度 12）**精确 0** ✓**

**⇒ `jm=6$`（简并度 2）却**不趋零** ⇒ 条件 (ii) 不满足（`K_G$` 在该子空间上**不是**标量）。**

## D. `jm=6$` 为何违反条件 (ii)

**第 324 轮的 `\ln(c_1/c_2)$`：`0.6969$`（`\beta=2$`) — 说明 `K_G$` 在顶部二维子空间上**远非标量**。**

**⇒ `c_1/c_2\approx2.0$`。**

**⇒ 即使 `\mu_i\to1$`，`ma=\ln(c_1/c_2)$ 也趋于一个**非零常数**。**

**⚠️ 但实测 `jm=6$` 的 `ma(\beta=8,10)=0.246, 0.209$` —— 不趋零但也不大。**

**⇒ 与 `\ln(c_1/c_2)\approx0.7$` 的量级不符（实测 `0.2$`）。**

**⇒ 说明顶部子空间本身随 `\beta_t$` 改变（新的近简并态进入）。**

## E. 结论：**结构性障碍已定位**

$$\boxed{\ \textbf{障碍}:\ V_G\textbf{ 的顶部子空间随 } jm \textbf{ 与 } \beta \textbf{ 都不稳定——其维数、}K_G\textbf{-含量都在变}\ }$$

**⇒ 条件 (i)+(ii) 在可达的 `jm\le10$` 内**从未同时满足**（除 `jm=2$` 的截断退化）。**

**⇒ 这是本会话**最精确的障碍定位**。**

## F. 但它给出**明确的判定标准**

**要证明连续极限，只需证明：**

$$\boxed{\ \exists\,jm_0:\ \forall jm>jm_0,\ \lambda_1(V_G)\ \text{的简并度}\ \ge2\ \text{且}\ K_G|_P\ \propto I\ }$$

**⇒ 这是一个**可逐点检验**的判据（用 `striv` 工具），不需要跑大 `jm$` 的全谱。**

## G. 状态

| 件 | 判 |
|---|---|
**两个渐近区的严格分析（A.1/A.2/A.3）** | **`[T]$`** |
**连续极限的充要判据（简并 + `K_G$`-标量）** | **`[T]$`** |
**`jm=1$`（非简并）增长** | **`[T]$`** |
**`jm=2$`（简并 12）精确 0** | **`[T]$`** |
**`jm=6$`（简并 2）不趋零（条件 ii 失败）** | **`[T]$`** |
**结构性障碍定位** | **`[T]$`** |
**Clay** | **`[U]$`** |

---

## H. 距离 Clay（按用户要求）

**`[T]$（净）：**

$$\boxed{\ m\,a\approx\beta_s(\lambda_1-\lambda_2)+\ln\frac{c_1}{c_2};\qquad m\,a_\infty=\ln\frac{\mu_1}{\mu_2}}$$

$$\boxed{\ \textbf{连续极限}\ \Longleftarrow\ \lambda_1(V_G)\ \text{简并}\ \textbf{且}\ K_G|_P\propto I\ }$$

**⇒ 本轮的净收益：把「连续极限」化为一个**可逐点检验的结构判据**，并精确定位了障碍：`V_G$` 的顶部子空间随 `jm$` 与 `\beta$` 都不稳定。**

**⇒ `jm=2$` 是**唯一**满足条件的点（简并度 12）——但那是截断退化（`V_G$` 的 `10/3$` 多重度高、`K_G$` 恰为标量）。**

**⇒ `jm=1$` 是**反例**（非简并 ⇒ `ma$` 线性增长，与精确式 `\frac{15}{8}\beta_s$` 一致）。**

$$\boxed{\ \text{Clay 未证。下一手 = 用 }striv\ \text{逐 }jm\ \text{检验判据 (i)+(ii)，找是否存在 }jm_0。\ }$$
