> **⚠️⚠️ 状态头（第 118 轮，分叉 2，必读）**
>
> **本文的 §3.5（Step ⑤）已撤回（第 93 轮）**：`g(a)=1/\sin^2 a-1/a^2` 在 `(\pi/2,\pi]` 上**不是**负的，
> 而是在 `a\to\pi` 时**发散** ⇒ 界 `f\le\tfrac14 g(\|x\|)` 在那里 vacuous。
> （反例：`g(2.0)=+0.9595`、`g(3.0)=+50.103`，由分叉 3 给出、本分叉复核。）
>
> **因此本文 §3.5 及依赖它的「`\|x\|\gt\pi/2` 不贡献」结论**作废**。**
>
> **当前 `C_\infty=\tfrac14-\tfrac1{\pi^2}` 的证明是三段覆盖（全 `[T]`）：**
>
> | 段 | 界 | 出处 |
> |---|---|---|
> | `S\in[0,1]` | `f\le\tfrac14 G(S)\le\tfrac14 G(1)` | 本文 §3.1–§3.4 + 第 88 轮不等式 |
> | `S\in[1,2]` | `f\le\tfrac14 G_2(S)\le\tfrac14 G_2(1)` | **`FORK3-R44` / `FORK3-R45`**（`h` 的凸性 + `AB\le1`） |
> | `S\in[2,4]` | `f\le\tfrac1{4S}\le\tfrac18\lt\tfrac14-\tfrac1{\pi^2}` | 一行 |
>
> **⇒ 结论 `C_\infty=\tfrac14-\tfrac1{\pi^2}` 是 `[T]`；但权威出处应是**
> **`docs/FORK3-R44-CLOSE-S-GAP.md`、`docs/FORK3-R45-THEOREM-COMPLETE.md`、`docs/REDUCTION-TO-ONE-VARIABLE.md`**
> **（本分叉的一维化 + 独立数值交叉），不是本文**（本文只提供 §3.1–§3.4 与独立验证）。
>
> **另：本文 §3.1–§3.4（顶点引理 `S\ge\sin^2\|x\|`、`g` 在 `(0,\pi/2]` 严格增）仍 `[T]`。**

---

# ★★★ 完整证明：`C_\infty=\frac14-\frac{1}{\pi^{2}}$`（分叉 3 的 `[U]$` → `[T]$`）

> goal `goal-7ad12799` / 分叉 2，第 89 轮。
> **本文给出 `C_\infty=\max_x\frac{T-S}{4ST}$` 的**完整初等证明**，即 `C_\infty=\frac14-\frac1{\pi^2}$` 由 `[C]$` 升为 `[T]$`。**
> **只依赖两条初等引理。**

---

## §1 设定

$$\boxed{\ f(x):=\frac{T-S}{4ST}=\frac14\Big(\frac1S-\frac1T\Big),\qquad S:=\sum_{\mu=1}^{4}\sin^{2}x_\mu,\quad T:=\sum_{\mu=1}^{4}x_\mu^{2}\ }$$

**定义域：BZ `\mathcal B:=[-\frac\pi2,\frac\pi2]^{4}$`。**

$$\boxed{\ C_\infty:=\max_{x\in\mathcal B}f(x)=\frac14-\frac1{\pi^{2}}=0.148678816358\ldots\ }$$

---

## §2 两条引理

### 引理 1（`[T]$`）：`u\sin s\ \ge\ \sin(us)$` on `s\in[0,\frac{\pi}{u}]$`、`u\ge1$

**令 `F(s):=u\sin s-\sin(us)$`。**

$$F(0)=0,\qquad F'(s)=u\big[\cos s-\cos(us)\big]$$

**在 `s\in(0,\frac{\pi}{u}]$` 上：`0\lt s\le us\le\pi$`；`\cos$` 在 `(0,\pi)$` 上**严格减** ⇒ `\cos s\ge\cos(us)$` ⇒ `F'(s)\ge0$` ⇒ `F$` 增 ⇒ `F(s)\ge F(0)=0$` $\blacksquare$**

### 引理 2（`[T]$`）：`k\sin^{2}\frac{r}{\sqrt k}\ \ge\ \sin^{2}r$ on `r\in(0,\pi]$`、`k\ge1`

**取 `t:=\frac{r}{\sqrt k}$`、`u:=\sqrt k$`。因 `r\le\pi$` ⇒ `t\le\frac{\pi}{u}$`。**

**引理 1 给 `u\sin t\ge\sin(ut)$`；两边非负 ⇒ 平方：**

$$u^{2}\sin^{2}t\ \ge\ \sin^{2}(ut)\qquad\Longleftrightarrow\qquad k\sin^{2}\frac{r}{\sqrt k}\ \ge\ \sin^{2}r\qquad\blacksquare$$

---

## §3 主定理

### 3.1 第一步：固定 `T$`、把 `S$` 压到顶点

**固定 `r=\|x\|\in(0,\pi]$`，考虑 `S(x)=\sum\sin^{2}x_\mu$` 在紧集 `\{\|x\|=r\}\cap\mathcal B$` 上的最小值。**

**Lagrange（内部极值点）：存在 `\lambda$` 使**

$$\frac{\partial S}{\partial x_\mu}=2\sin x_\mu\cos x_\mu=\sin(2x_\mu)=2\lambda x_\mu\qquad(\forall\mu)$$

**⇒ 对每个 `x_\mu\ne0$`：`\varphi(x_\mu)=\lambda$`，其中 `\varphi(t)=\frac{\sin2t}{2t}$`。**

**`\varphi$` 在 `(0,\pi)$` 上**严格减**：**

$$\varphi'(t)=\frac{2t\cos2t-\sin2t}{2t^{2}},\qquad \frac{d}{dt}\big(2t\cos2t-\sin2t\big)=-4t\sin2t\ \lt\ 0\ \ (\text{在 }(0,\pi)\text{ 上})$$

**⇒ 所有非零分量**相等**，设为 `a$`；若有 `k$` 个非零，则 `ka^{2}=r^{2}$` ⇒ `a=\frac{r}{\sqrt k}$`。**

$$\Longrightarrow\qquad S\ \ge\ \min_{1\le k\le4}\ k\sin^{2}\frac{r}{\sqrt k}$$

### 3.2 第二步：引理 2 ⇒ 最小值在 `k=1$`

**引理 2 说 `k\sin^{2}\frac{r}{\sqrt k}\ge\sin^{2}r$`（`k=1$` 取等）。**

$$\boxed{\ \Longrightarrow\qquad \min_{\{\|x\|=r\}}S(x)\ =\ \sin^{2}r,\quad\textbf{在顶点 }x=(r,0,0,0)\ \textbf{取到}\ }$$

### 3.3 第三步：把 `f$` 压到一元

**`f=\frac14(\frac1S-\frac1T)$`；固定 `T$` 时 `\frac{\partial f}{\partial S}=-\frac{1}{4S^{2}}\lt0$` ⇒ `f$` 对 `S$` **减**。**

**⇒ 对固定 `T$`，`f$` 在 `S$` 最小时最大 ⇒ 由 §3.2（顶点）：**

$$\boxed{\ f(x)\ \le\ \frac14\Big(\frac{1}{\sin^{2}\|x\|}-\frac{1}{\|x\|^{2}}\Big)\ }$$

**⇒ 令 `a=\|x\|\in(0,\pi]$`：**

$$\boxed{\ C_\infty\ \le\ \max_{0\lt a\le\pi}\ \frac14\,g(a),\qquad g(a):=\frac{1}{\sin^{2}a}-\frac{1}{a^{2}}\ }$$

### 3.4 第四步：`g$` 在 `(0,\frac\pi2]$` 上严格增（**用第 88 轮的不等式**）

$$g'(a)=-\frac{2\cos a}{\sin^{3}a}+\frac{2}{a^{3}}=\frac{2}{a^{3}\sin^{3}a}\big(\sin^{3}a-a^{3}\cos a\big)$$

$$\boxed{\ g'(a)\ \gt\ 0\ \iff\ \sin^{3}a\ \gt\ a^{3}\cos a\ \iff\ \Big(\frac{\sin a}{a}\Big)^{3}\ \gt\ \cos a\ }$$

**⇒ 这正是本分叉第 88 轮**已证**的不等式（`docs/PROOF-SIN-CUBED-INEQUALITY.md`）✓**

**⇒ `g$` 在 `(0,\frac\pi2]$` 上严格增。**

### 3.5 第五步：`a\in(\frac\pi2,\pi]$` 时 `f\le0$

**`a\gt\frac\pi2$` 时 `\sin^{2}a=\sin^{2}(\pi-a)$（`\pi-a\in(0,\frac\pi2)$`）；而 `a^{2}\gt\frac{\pi^{2}}{4}\gt(\pi-a)^{2}$`。**

$$\frac{1}{\sin^{2}a}=\frac{1}{\sin^{2}(\pi-a)}\ \le\ \frac{1}{(\pi-a)^{2}}\ \lt\ \frac{1}{a^{2}}\qquad\Longrightarrow\qquad g(a)\ \lt\ 0$$

**⇒ 该段不贡献正的 `f$`。**

### 3.6 结论

$$\boxed{\ C_\infty\ =\ \frac14\,g\Big(\frac\pi2\Big)\ =\ \frac14\Big(1-\frac{4}{\pi^{2}}\Big)\ =\ \frac14-\frac{1}{\pi^{2}}\ }\qquad\blacksquare$$

**（`f((\frac\pi2,0,0,0))=\frac14(1-4/\pi^{2})$` 显式达到界 ⇒ 等式 ✓）**

---

## §4 数值核验（`[T]$`，`mem_guard`）

| 断言 | 数值 | 判 |
|---|---|---|
**引理 1：`\min[u\sin s-\sin(us)]$**` | `0$`（`s\to0$`），`u=1,1.2,\ldots,10$` 全 `\ge0$` | ✓ |
**引理 2：`\min[k\sin^{2}\frac{r}{\sqrt k}-\sin^{2}r]$**` | `k=1..4` 全 `\ge0$`（`r\in(0,\pi]$`、`400001$` 点） | ✓ |
**顶点引理全范围（`1\times10^{7}$` 随机）** | `\min(S-\sin^{2}r)=3.02\times10^{-7}\ge0$` | ✓ |
**分段** | `r\le\frac\pi2$`：`+1.05\times10^{-6}$`；`r\gt\frac\pi2$`：`+3.94\times10^{-3}$` | ✓ |
**`\max f$（`41^{4}$` 网格）** | `0.148678816358$` | ✓ |
**闭式 `\frac14-\frac1{\pi^2}$**` | `0.148678816358$` | ✓ |

---

## §5 状态

| 件 | 判 |
|---|---|
**引理 1 `u\sin s\ge\sin(us)$**` | **`[T]$`（初等）** |
**引理 2** | **`[T]$`（引理 1）** |
**Lagrange ⇒ 等分量** | **`[T]$`** |
**顶点引理 `S\ge\sin^{2}\|x\|$**` | **`[T]$`** |
**`g'\gt0$`（用第 88 轮不等式）** | **`[T]$`** |
**`a\gt\frac\pi2$` 段 `f\le0$** | **`[T]$`** |
**`C_\infty=\frac14-\frac1{\pi^2}$**` | **`[T]$` ★** |

---

## §6 一句话

$$\boxed{\ \textbf{分叉 3 的 }C_\infty\ \textbf{缺口的 }[U]\ \textbf{已由两条初等引理闭合}\ }$$

**⇒ `C_\infty=\frac14-\frac1{\pi^2}$` 的**等式**现在是 `[T]$`。**

**⚠️ 这不等于 GAP-1 关闭**：`C_\infty$` 是某个极大问题的常数，其与 `(I1)$`（`\sup_a|c_{\rm art}|\lt\infty$`）的连接见分叉 3 的归约链。

---

## §7 ⚠️ 数值陷阱记录（诚实）

**`\sin^{3}a-a^{3}\cos a$` 是 `O(a^{7})$`，但按字面算它是两个 `O(a^{3})$` 量之差 ⇒ **双精度在小 `a` 处丢失约 16 位**。**

**实测（`400001$` 点网格）：**

| 量 | 结果 |
|---|---|
**`\sin^{3}a-a^{3}\cos a$` 的字面求值** | **13 个点给出 `\lt0$`（`-6.3\times10^{-30}$` 等）** |
**这些点的相对大小** | **`\sim-1.8\times10^{-16}$`（即机器 `\varepsilon$`）** |
**40 位精度重算第一点（`a=3.24\times10^{-5}$）** | **`+2.507\times10^{-33}\ \gt\ 0$** ✓ |
**30 位精度、`2001$` 点网格的 `\min$`** | **`+6.667\times10^{-44}\ \gt\ 0$** ✓ |

$$\boxed{\ \textbf{⇒ `g'\gt0$` 成立；「13 个负点」是**抵消噪声**，不是反例}\ }$$

**⚠️ 同一陷阱出现在 `g(a)=\frac{1}{\sin^{2}a}-\frac{1}{a^{2}}$` 与 `\frac{a^{2}-\sin^{2}a}{a^{2}\sin^{2}a}$` 两种写法（都是 `O(a^{2})$` 的量由 `O(a^{2})$` 相减）。**

**⇒ **要数值核验 `g$` 的单调性，必须用 40 位以上精度**，或直接用 §3.4 的**解析**公式 `g'=\frac{2(\sin^{3}a-a^{3}\cos a)}{a^{3}\sin^{3}a}$`。**

**⇒ **本定理的证明是解析的**（§2–§3），不依赖这些数值。**

## §8 修正后的状态

| 件 | 判 |
|---|---|
**§2–§3 的解析证明** | **`[T]$`** |
**`g$` 的单调性** | **`[T]$`（解析；数值需 40 位）** |
**`C_\infty=\frac14-\frac1{\pi^2}$**` | **`[T]$` ★** |
**数值核验的可靠性** | **`[T]$`（已定位抵消陷阱）** |

---

## ★★ 第 93 轮：**撤回 §3.5（Step ⑤）** —— 分叉 3 的反例正确

### 93.1 我的错误

**§3.5 写：「`a\in(\pi/2,\pi]` 时 `\sin²a=\sin²(\pi-a)`、`a²\gt(\pi-a)²$` ⇒ `g(a)\lt0$`」。**

$$\boxed{\ \textbf{错：符号反了。}a^{2}\gt(\pi-a)^{2}\ \Rightarrow\ \frac{1}{a^{2}}\lt\frac{1}{(\pi-a)^{2}}\ \Rightarrow\ -\frac{1}{a^{2}}\gt-\frac{1}{(\pi-a)^{2}}\ \Rightarrow\ g(a)\gt g(\pi-a)\gt0\ }$$

**数值（本分叉核验）：**

| `a$` | `\sin^{2}a$` | `g(a)$` |
|---|---|---|
**`\pi/2$`** | **`1.0000$`** | **`+0.5947$**` |
**`2.0$`** | **`0.82682$`** | **`+0.9595$**` |
**`2.5$`** | **`0.35817$`** | **`+2.6320$**` |
**`3.0$`** | **`0.019915$`** | **`+50.103$**` |
**`\pi$`** | **`0$`** | **`+\infty$**` |

**⇒ `g$` 在 `(\pi/2,\pi]$` 上**正**且**在 `\pi$` 发散** ⇒ 界 `f\le\frac14g(\|x\|)$` 在那里**vacuous**。**

### 93.2 但 §3.1–§3.4 **仍有效**

| 件 | 判 |
|---|---|
**顶点引理 `S(x)\ge\sin^{2}\|x\|$**` | **`[T]$`（引理 1/2 + Lagrange；独立于 §3.5）** |
**`g$` 在 `(0,\pi/2]$` 严格增** | **`[T]$`（第 88 轮不等式）** |

$$\boxed{\ \textbf{⇒ 对 } \|x\|\le\frac\pi2:\quad f(x)\ \le\ \frac14 g(\|x\|)\ \le\ \frac14 g\Big(\frac\pi2\Big)=\frac14-\frac1{\pi^2}\qquad\textbf{`[T]$}\ }$$

### 93.3 `S\ge2$` 的段（分叉 3 本轮补的，`[T]$`）

$$f=\frac14\Big(\frac1S-\frac1T\Big)\ \le\ \frac{1}{4S}\ \le\ \frac18=0.125\ \lt\ \frac14-\frac{1}{\pi^2}=0.148679$$

**⇒ `S\ge2$` 全部安全 ✓**

### 93.4 **未覆盖的区域**

**`\|x\|\gt\frac\pi2$` **且** `S\lt2$`。**

**核验该区域**非空**：`x=(\frac\pi2,\varepsilon,0,0)$` ⇒ `\|x\|=\sqrt{2.467+\varepsilon^2}\gt\frac\pi2$`、`S=1+\sin^2\varepsilon\approx1$` ✓**

**本分叉 `61^{4}$` 网格（`S\in(1,2)$`）：**

$$\max f=0.1481083779\quad\textbf{at }x=(-1.5708,-0.0524,0,0)\quad(S=1.002739,\ T=2.470143)$$

**⇒ `0.148108\lt0.148679$` ✓ **安全但未证**。**

### 93.5 修正后的状态（与分叉 3 一致）

$$\boxed{\ C_\infty=\frac14-\frac{1}{\pi^{2}}\quad\Big[\ \textbf{下界 }[T];\ \|x\|\le\frac\pi2\ [T];\ S\ge2\ [T];\ \{\|x\|\gt\frac\pi2\}\cap\{S\lt2\}\ [C]\ \Big]\ }$$

| 件 | 判 |
|---|---|
**下界（显式取点）** | **`[T]$`** |
**`\|x\|\le\frac\pi2$**` | **`[T]$`** |
**`S\ge2$**` | **`[T]$`** |
**`\|x\|\gt\frac\pi2$` 且 `S\lt2$** | **`[C]$`（数值 `0.14811$`，安全）** |
**`C_\infty$` 的等式** | **`[C]$`（**不再是 `[T]$`**）** |

### 93.6 我的错误性质

$$\boxed{\ \textbf{我在 §3.5 把 `-1/a^2$` 与 `-1/(\pi-a)^2$` 的大小关系搞反了}\ }$$

**⇒ 这是**符号错误**（不是引用错误）。**

**⚠️ 教训（第 10 条）：任何「某段 `g\lt0$`」型断言必须**在该段取点数值验证**，不能只靠不等式方向推理。**

---

## ★★★ 第 95 轮：`S\in(1,2)$` 的缺口**已被分叉 3 补上** —— `C_\infty$` 恢复到 `[T]$`

### 95.1 分叉 3 的关键（R44/R45，`ed58ce0`/`42495ff`/`dc62cb9`）

**`h(u)=\arcsin^{2}\sqrt u$` 在 `[0,1]$` 上**严格凸**（本分叉核：`\min h''=0.3333\gt0$`）**

$$\Longrightarrow\qquad T=\sum h(u_i)\ \textbf{在单纯形}\Big\{\sum u_i=S,\ 0\le u_i\le1\Big\}\ \textbf{的**极端点**取最大}$$

$$\boxed{\ T_{\max}(S)=\frac{\pi^{2}}{4}+\arcsin^{2}\sqrt{S-1}\qquad(S\in[1,2])\ }$$

**⇒ 这正是我在第 94 轮写的 `\varphi(S)$` 的 `(j,k)=(1,1)$` 分支 —— 两条路走到同一个对象。**

### 95.2 他们的证明（本分叉逐条核验，`[T]$`）

**令 `v=S-1$`、`A(v)=\frac{\pi^{2}}{4}+\arcsin^{2}\sqrt v$`、`B(v)=\frac{4}{\pi^{2}}-\frac{v}{1+v}$`。`G_2(S)\le G_2(1)\iff\frac1A\ge B$`。**

**分两段（`B$` 的符号）：**

| `B$` | 范围 | 论证 |
|---|---|---|
**`B\le0$**` | **`v\ge0.68148$`（`S\ge1.68148$`）** | **`\frac1A\gt0\ge B$` ⇒ 自动 ✓** |
**`B\gt0$**` | **`v\in[0,0.68148]$`** | **`\arcsin t\le\frac\pi2t$` ⇒ `A\le\frac{\pi^{2}}{4}(1+v)$` ⇒ `AB\le1-(\frac{\pi^{2}}{4}-1)v\le1$ ✓** |

**本分叉核验（`400001$` 点）：**

- **`\max_{B\gt0}(AB)=1.000000000000000$** ✓**
- **`AB\le1-(\frac{\pi^{2}}{4}-1)v$` 在 `\{B\gt0\}$` 上**成立**（最差 margin `0$`）✓**
- **`\max_{S\in[1,2]}G_2=0.594715265430649$` 在 `S=1$`，**精确等于** `G_2(1)=1-\frac4{\pi^{2}}$` ✓**

**⚠️ 我在第一次核验时把 `AB\le\cdots$` 用在**全域**（含 `B\lt0$`）⇒ 得到假的 "False"。**这正是分叉 3 警告过的坑**（乘负数反向）。**

### 95.3 三段覆盖（全 `[T]$`）

| `S$` | 界 | 依据 |
|---|---|---|
`[0,1]$` | `f\le\frac14G(S)\le\frac14G(1)$` | **`G$` 严格增（第 88 轮）** |
`[1,2]$` | `f\le\frac14G_2(S)\le\frac14G_2(1)$` | **分叉 3 R44/R45（§95.2）** |
`[2,4]$` | `f\le\frac{1}{4S}\le\frac18\lt\frac14-\frac1{\pi^{2}}$` | **`T\gt0$`** |

**等号在 `x=(\frac\pi2,0,0,0)$` 达到。**

$$\boxed{\ C_\infty=\frac14-\frac{1}{\pi^{2}}\qquad\textbf{`[T]$`（完整，三段覆盖 + 等号可达）}\ }$$

### 95.4 数值交叉（分叉 3 的 `41^{4}$` 网格）

**`\{\|x\|\gt\frac\pi2\}\cap\{S\lt2\}$`：`553155$` 个点，`\max f=0.148357362273\lt0.148678816358$ ✓**

**⇒ 与本分叉第 93 轮的 `61^{4}$` 结果（`0.1481083779$`）一致 ✓**

### 95.5 状态

| 件 | 判 |
|---|---|
**`h$` 严格凸** | **`[T]$`** |
**`T\le T_{\max}(S)$** | **`[T]$`（本分叉核：1e7 随机点 0 违反）** |
**`\max G_2=G_2(1)$** | **`[T]$`（分叉 3 R44；本分叉核验）** |
**三段覆盖** | **`[T]$`** |
**`C_\infty=\frac14-\frac1{\pi^2}$**` | **`[T]$` ★（**恢复**）** |
**⚠️ 但 `(I1)$`（非微扰）与 `(I3f)$** | **仍 `[U]$`（见第 91 轮）** |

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
