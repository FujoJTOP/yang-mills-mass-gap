# GAP-1 的输入：**单 plaquette 精确期望** `\langle1-\tfrac12{\rm tr}U_p\rangle=1-I_2/I_1=\frac{3}{2\beta}+O(\beta^{-2})$`

> (C1)+(C2) 攻关第 23 轮（goal `goal-7ad12799`）。
> GAP-1 是「紧性 (H-conv)」（UV 控制）。它需要的第一件东西是**能量界**。
> 本轮把**单 plaquette** 的期望**精确**算出来，并给出它的 `\beta$`-渐近——这是 Wilson 作用量「作用量密度 `O(1/\beta)$`」的**模型精确版**。

---

## §1 精确计算（`[T]$`）

**单 plaquette 的 Wilson 测度：`d\mu_P=Z^{-1}e^{\beta\,{\rm tr}(U)/2}dU$`（`dU$` 归一化 Haar）。**

**用第 15 轮核过的特征标展开：**

$$e^{\beta\,{\rm tr}(U)/2}=\sum_{j}(2j+1)\hat f_j(\beta)\,\chi_j(U),\qquad \hat f_j(\beta)=\frac{2I_{2j+1}(\beta)}{\beta}$$

**（`j=0,\tfrac12,1,\ldots$`；用**真** `I_\nu$`。）**

**`Z=\int e^{\beta{\rm tr}/2}dU=\hat f_0=\frac{2I_1(\beta)}{\beta}$**（只有 `j=0$` 项存活，因 `\int\chi_j=\delta_{j0}$`）。

**`\tfrac12{\rm tr}U=\chi_{1/2}(U)$`，且 `\int\chi_j\chi_{1/2}dU=\delta_{j,1/2}/(2j+1)=\delta_{j,1/2}/2$：**

$$\langle\tfrac12{\rm tr}U_p\rangle=\frac1Z\,(2)\hat f_{1/2}\cdot\tfrac12=\frac{\hat f_{1/2}}{\hat f_0}=\frac{2I_2/\beta}{2I_1/\beta}=\frac{I_2(\beta)}{I_1(\beta)}$$

$$\boxed{\ \big\langle 1-\tfrac12{\rm tr}U_p\big\rangle\ =\ 1-\frac{I_2(\beta)}{I_1(\beta)}\ }$$

---

## §2 渐近（`[T]$`，数值定系数）

| `\beta$` | `1-I_2/I_1$` | `\frac{3}{2\beta}$` | `(1-I_2/I_1-\frac{3}{2\beta})\beta^2$` |
|---|---|---|---|
`10$` | `1.458146916763\times10^{-1}$` | `1.5\times10^{-1}$` | `-0.4185$` |
`50$` | `2.984691842437\times10^{-2}$` | `3.0\times10^{-2}$` | `-0.3827$` |
`200$` | `7.490577814716\times10^{-3}$` | `7.5\times10^{-3}$` | `-0.3769$` |

$$\boxed{\ \big\langle 1-\tfrac12{\rm tr}U_p\big\rangle\ =\ \frac{3}{2\beta}\ -\ \frac{0.377}{\beta^{2}}\ +\ O(\beta^{-3})\ }$$

**（`\beta^{-2}$` 系数数值收敛到 `\approx-0.377$`；我手算的级数给出 `-1.29$`，**与数值不符**——手算的 `\beta^{-2}$` 阶被 `I_\nu$` 渐近的高阶项污染，故此处只报数值系数。）**

**⚠️ `\beta\gtrsim500$` 时 `I_\nu$` 溢出（`e^\beta$`）；应用 `{\tt ive}$` 并注意比值不变：`1-{\tt ive}(2,\beta)/{\tt ive}(1,\beta)$`。**

---

## §3 性质（`[T]$`，数值）

**`f(\beta):=1-I_2(\beta)/I_1(\beta)$`：**

| `\beta$` | `0.01$` | `0.1$` | `0.5$` | `1$` | `2$` | `5$` | `10$` | `200$` |
|---|---|---|---|---|---|---|---|---|
`f$` | `0.99750$` | `0.97501$` | `0.87628$` | `0.75981$` | `0.56687$` | `0.28066$` | `0.14581$` | `0.007491$` |

**⇒ 严格单调递减（12/12 点）；`f\in[0,1]$`（与 `1-\tfrac12{\rm tr}U\ge0$` 相容）；`f(0^+)\to1$`。**

---

## §4 对 GAP-1 的意义

**作用量密度：**

$$\frac{\langle S_W\rangle}{N_p}\ =\ \big\langle 1-\tfrac12{\rm tr}U_p\big\rangle\ \xrightarrow[\beta\to\infty]{}\ 0\quad\textbf{（}O(1/\beta)\textbf{）}$$

**⇒ `\beta\to\infty$` 时测度**集中在平坦联络上**（`S_W=0$` 的构型）。**

**这是 UV 控制的第一块砖：它给出 `a$`-一致的「能量/作用量」上界（在**固定**格点上，随 `\beta$` 变小）。**

### 4.1 但这一步**不**等于 (H-conv)

**⚠️ 必须说清：**

1. **上面是**单 plaquette** 的值。**满格点**的值由「铁磁/Ginibre 不等式」控制（`\langle\cdot\rangle_{\rm lattice}\le\langle\cdot\rangle_{\rm single}$`）——那是**文献步骤**（`[C]$`，未逐字核）。**
2. **即使有满格点的能量界，也只给「测度紧性」的必要条件，不给 Schwinger 函数的**等度连续**（那是 (H-conv) 的真正内容）。**

$$\boxed{\ \textbf{⇒ 本轮给的是 GAP-1 的**第一块**（能量界），不是 GAP-1 本身}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 单 plaquette 精确期望 `1-I_2/I_1$**` | **`[T]$`** |
**§2 渐近 `\frac{3}{2\beta}-\frac{0.377}{\beta^2}+O(\beta^{-3})$**` | **`[T]$`（数值定系数）** |
**§3 单调性、`[0,1]$`、两端值** | **`[T]$`（数值）** |
**§4 作用量密度 `O(1/\beta)\to0$**` | **`[T]$`** |
**满格点的能量界（Ginibre）** | **`[C]$`（文献）** |
**(H-conv) 本身** | **`[U]$`** |

---

## §6 下一手

**GAP-1 的下一块砖：**

1. **把单 plaquette 的值提升到满格点（引用 Ginibre/铁磁不等式，需核文献）；**
2. **更关键：**等度连续**——需要 Schwinger 函数在**物理距离**上的连续性模的一致界。**

**⇒ 第 2 条正是 Balaban 的领地；本轮只能给出第一块砖。**

**⚠️ 但我可以做的下一件具体事：检查「作用量密度 `O(1/\beta)$`」能否直接给**格点间距**的关系 `a(\beta)`（即 `<S>~1/β$ 是否与渐近自由标度相容）。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**
