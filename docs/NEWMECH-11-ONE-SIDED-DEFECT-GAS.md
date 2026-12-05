# NEWMECH-11 · 单侧缺陷气体：精确不等式、方向引理、与缺的那一条

> goal `goal-77d839a8` · 第 29 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变）。本文件：① 把需要的单侧不等式写成精确形式（`(OS-1)` 靶形、`(OS-2)` 机制骨架、`(OS-3)` 缺的那一条）；② **方向引理（`[T]`）**：完全单调性使 `r(t)=K(t+1)/K(t)` 单调增且 `\to\mu=e^{-t_1}`，故**一切正性/单侧/变分工具只产生 `t_1` 的上界**，而 C-2 需要的是下界 ⇒ 缺陷气体的单侧性**方向相反**；③ 精度不是障碍（窗内缺陷数 `\lesssim e^{-17.05\beta}`）；④ **加法分裂在 `e^{-2\pi^2\beta}` 阶不定义**（V-NM11-1）；⑤ **筛子 D**（新）：只产生 `K` 下界的候选，酸测判别力恒为 0，直接拒。**不宣称全 `\beta` 机制。**
> 前置: `docs/NEWMECH-10-RES-TRUNCATION.md`（收敛域外才有对象）、`docs/NEWMECH-3-M-WINDOW-MECHANISMS.md`（幂次表 `S/\beta\ge\gamma_*`）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4 定理 4.1、`docs/AUDIT-NEWMECH-ACID-TEST.md` §16（G1″、筛子 S 适用域）
> 若本文件推翻了某结论：无（但把 `docs/NEWMECH-3-M-WINDOW-MECHANISMS.md` 幂次表的**结论范围**收窄：`S/\beta\ge\gamma_*` 是"不破坏 D1 标度"的必要条件，**不是**"缺陷气体可作机制"的充分条件；记 V-NM11-2，依据 §3–§4）。

---

## §0 三句结论

1. **需要的单侧不等式**：`(OS-1)` `\forall\beta\ \exists t_0(\beta)\ \exists\rho(\beta)<1\ \forall L\ \forall t\ge t_0:\ K(t+1)\le\rho(\beta)K(t)`。它与 C-2 **精确等价**（引理 A），所以**不能当输入**；机制只能以骨架形式出现：`(OS-2)` 显式 `K^{\rm ref}`（有 `L`-一致指数率）+ 显式 `\varepsilon`，`K(t)\le K^{\rm ref}(t)+\varepsilon(\beta)`。
2. **方向引理（`[T]`）**：`r(t):=K(t+1)/K(t)` 单调增、`r(t)\to\mu:=e^{-t_1}`。⇒ **每个有限 `t` 的 `r(t)` 都是 `t_1` 的上界**（免费、全 `\beta`、全 `L`）；`t_1` 的**下**界等价于对**极限**的上界，即对 `K` 的**尾部上界**。正性（反射正性、缺陷测度正性、字符正性）只给 `K` 的**下界** ⇒ 只给 `t_1` 的**上**界 ⇒ **方向相反**。这不是估计松，是类别性的。
3. **缺的那一条**：`(OS-2)` 里的 `K^{\rm ref}` 必须是**指数衰减**的，而微扰/高斯参考的率是 `O(1/L^2)`（有限体积零点模）⇒ 不是 `L`-一致的 ⇒ 拿它当参考直接违反 C-2 的 `L`-一致性。要补就得让缺陷修正传播子（screening），而"screening at scale `m`"**蕴含隙**⇒ 是隙输入，不能当输入。⇒ 缺陷气体在本问题里只能是**误差项**，不能是**主项**。

---

## §1 需要的单侧不等式（精确形式）

记号同 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1：`K(t)=\sum_{n\ge1}w_n\lambda_n^t`，`w_n\ge0`，`\lambda_n=e^{-E_n}\in(0,1]`，`\nu\ne0` ⇒ `K(t)>0`，`K(0)=\nu(\mathbb R)\le1`，`t_1:=\inf\operatorname{supp}\nu`，`\mu:=e^{-t_1}=\max_n\lambda_n`。

**(OS-1)（靶形，等价于 C-2，不作输入）**
$$ \forall\beta\ \exists t_0(\beta)\ \exists\rho(\beta)<1\ \forall L\ \forall t\ge t_0:\qquad K(t+1)\ \le\ \rho(\beta)\,K(t). $$
**等价性（引理 A(ii)）**：`(OS-1)` ⟺ `\mu\le\rho` ⟺ `t_1\ge-\log\rho>0`（`L`-一致）⟺ `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.1(1)。

**(OS-2)（机制骨架，唯一可投入的形状）**
$$ \forall\beta\ \exists\big(K^{\rm ref},\varepsilon\big):\quad \forall L\ \forall t\ \ge 0:\qquad K(t)\ \le\ K^{\rm ref}(t)\ +\ \varepsilon(\beta),\qquad K^{\rm ref}(t)=K^{\rm ref}(0)\,\rho^{\,t}, $$
要求：`K^{\rm ref}` **显式、只含 `\beta`、`\rho(\beta)<1` 且 `\rho` 与 `L` 无关**；`\varepsilon(\beta)` 显式、`L`-一致、非谱（不得由 `t_1`/`\lambda_2`/`m`/`(I_\lambda)` 定义）。目标是形状
$$ \rho(\beta)=e^{-c\,a(\beta)},\qquad a(\beta)=e^{-\gamma_*\beta}\beta^{q},\qquad \gamma_*=\tfrac{3\pi^2}{11}, $$
或更弱的任何 `\rho(\beta)<1`（stage-2 只要求 unscaled `(I_\lambda)`；`(RG-1)` 形状属 C-3b，严格更强）。

**注（`+ε` 只适合误差项，V-NM11-3）**：`(OS-2)` 的加法 `\varepsilon` 若**不随 `t` 衰减**，大 `t` 端只剩 `K\le\varepsilon`——那是**有界性不是率**。机制主项必须**乘性**：`K(t)\le(1+\varepsilon)K^{\rm ref}(t)`（即 `(OS-3)`）。缺陷气体的天然产出是加法项，所以它只能坐**误差项**这一侧。**而主项 `K^{\rm ref}` 必须自带指数率**——这一点是本文档的判定核心（§5）。

---

## §2 引理 A（方向引理）`[T]`

**(i) 比值的单调性与极限.** `r(t):=K(t+1)/K(t)` 满足
$$ r(t)\ =\ \mathbb E_{\nu_t}[\lambda],\qquad d\nu_t:=\frac{\lambda^{t}\,d\nu}{K(t)}, $$
且 `\nu_{t+1}\propto\lambda\,d\nu_t` 相对 `\nu_t` 是**似然比递增**的 ⇒ `\nu_{t+1}\succeq\nu_t`（随机序）⇒ `r(t+1)\ge r(t)`。初等证明（Cauchy–Schwarz）：
$$ K(t)^2=\Big(\sum_n w_n\lambda_n^{t}\Big)^2=\Big(\sum_n\sqrt{w_n\lambda_n^{t-1}}\sqrt{w_n\lambda_n^{t+1}}\Big)^2\le K(t-1)K(t+1). $$
`\nu_t` 集中在 `\lambda` 的最大点（`\lambda=\mu`）⇒ `r(t)\to\mu`。∎

**(ii) 只有上界方向是免费的.** 由 (i)，`\forall t:\ r(t)\le\mu` ⇒
$$ t_1\ \le\ -\log r(t)\qquad\forall t\ \text{（自动、全 }\beta\text{、全 }L\text{、无窗）}. $$
反之
$$ t_1\ \ge\ m\iff \mu\le e^{-m}\iff \lim_{t\to\infty}r(t)\le e^{-m}, $$
而 `r` 单调增 ⇒ `\lim r\le e^{-m}` **不被任何有限个 `r(t)` 蕴含**。∎

**(iii) 推论（正性工具的方向）.** 任何只给出 `K(t)\ge c(t)` 或逐项非负/单调/凸的陈述，只约束 `r` 的**下界**，故只给出 `t_1` 的**上界**。C-2 需要的是 `t_1` 的**下界** ⇒ 这类陈述**类别上**不能闭合 C-2。∎

**(iv) 附（唯一的免费上界，弱）.** 超可乘性 `K(t+s)\ge K(t)K(s)`（同源于 (i)）给 `t_1\le-\log K(1)`：全 `\beta`、全 `L`、无条件，但在 `\beta=4` 处 `-\log K(1)=O(1)`，被 D1 的 `t_1\le m_{\rm phys}a(\beta)=e^{-\gamma_*\beta}` 严格强于（`a(4)=2.11\times10^{-5}`）⇒ 无增量，只作方向校验。

---

## §3 精度不是障碍（`[C]`，稀薄口径）

测隙窗取 `t\le T^*:=1/(ca(\beta))=e^{\gamma_*\beta}/c`（在 `t\sim T^*` 上 `K(t)` 已降到 `e^{-c}` 量级，正是必须控住的范围）。连通缺陷骨架在窗内的期望个数
$$ N_{\rm def}\ \lesssim\ (T^*+1)\,e^{-2\pi^2\beta}\ =\ \frac{1}{c}\,e^{-(2\pi^2-\gamma_*)\beta}\ =\ \frac{1}{c}\,e^{-\frac{19}{11}\pi^2\beta}\ =\ \frac{1}{c}\,e^{-17.046\,\beta}\ \ll\ 1 . $$
（`2\pi^2-\gamma_*=\pi^2(2-\tfrac{3}{11})=\tfrac{19}{11}\pi^2=17.0457`。）

**⇒ 缺陷扇区在整个相关窗内可被控到 `e^{-17\beta}` 的精度，而 C-2 只需要 `O(1)` 的相对精度。精度富余 17 个指数。这与 `docs/AUDIT-NEWMECH-ACID-TEST.md` §16 的"`(M)` 的瓶颈不是非微扰项、而是微扰/高斯部分"独立一致。** ⇒ 缺陷气体失败的地方**不是**精度（V-NM11-2：幂次表只说明"够小"，不说明"可用"）。

---

## §4 三条正性候选，逐条判定（Chief 点 2）

| 候选 | 给出的形状 | 方向 | 判定 |
|---|---|---|---|
| (a) **缺陷测度正性**（拓扑扇区 `Z_n\ge0`）——**降 `[C]`（V-NM11-4）**：`Z_n\ge0` **推不出**自 `\theta=0` 的 RP（反例 `Z(\theta)=2(1-\cos\theta)\ge0` 而 `Z_1=-1`）⇒ 无对象 | `K=\sum_nK_n`，逐项 `K_n\ge0` ⇒ `K(t)\ge K_n(t)` **（条件于逐扇区非负，未证）** | `K` 的**下**界 | 若成立则引理 A(iii) ⇒ 只给 `t_1` 上界、不适用；不成立则**无对象**。两种都关闭，等级不同 |
| (b) **反射正性** `\langle\theta FF\rangle\ge0` | `K(t)\ge0`、`K` 单调不增、log-凸 `K(t)^2\le K(t-1)K(t+1)` | `r(t)` 的**下**界（单调增） | 同上 ⇒ 不适用 |
| (c) **对偶变换后的正性**——**引用收窄（V-NM11-5）**：`docs/CF425-MONOTONICITY-FAILS.md` 只排**原始链变量**上的 FKG/Chebyshev/Harris，**不**排"对偶正性一定是乘积序"（中心 `Z_2` 有乘积序、`CF425` 不适用） | 面/弦变量的乘积序 FKG | — | 正确判据：4D SU(2) **无已知可用对偶** ⇒ **无对象**（`[C]`），不是被 `CF425` 排除 |

**结论**：三条都把单侧性放在**下界**一侧。要从正性表示拿到**上界**，表示必须**符号交错**：若 `K(t)=\sum_{m}(-1)^mc_m(t)`、`c_m\ge0` 且 `c_m` 递减，则截断误差**单侧且方向朝上**（交错级数）。这是目前唯一已知的"单侧上界机器"，而它在库里的现身处是**行列式/Fredholm 线**（C-2 的 A2 形状）——按 `AGENTS.md` §2.1 独立路纪律，**本路不展开**，只登记这条边界：**单侧上界 ⇐ 符号交错；符号交错 ⇐ 行列式/容斥**。

---

## §5 缺的那一条：`(OS-3)`

$$ \textbf{(OS-3)}\qquad \exists\,\text{显式 }K^{\rm ref},\varepsilon:\quad \forall L\ \forall t:\quad \big|K(t)-K^{\rm ref}(t)\big|\ \le\ \varepsilon(\beta)\,K^{\rm ref}(t),\qquad K^{\rm ref}(t)=K^{\rm ref}(0)e^{-c\,a(\beta)\,t}. $$

**三条独立理由说明它在"微扰 + 缺陷"加法架构里不可得**：

1. **参考本身无 `L`-一致率（`[T]`-级）**：微扰/高斯参考在 `L^3\times L_t` 环面上的最低模是 `2\pi/L`，故 `K^{\rm pert}` 的率是 `O(1/L^2)`。取它作 `K^{\rm ref}` ⇒ `\rho(\beta)=e^{-O(t/L^2)}`，**与 `L` 有关** ⇒ 直接违反 `(OS-2)` 的 `L`-一致性。这不是"算不准"，是**参考对象错了**。（同一事实即 `\mathrm{free}` 酸测：自由场 `m=0`。）
2. **加法分裂在缺陷阶不定义（V-NM11-1，`[C]` 标准）**：`K^{\rm pert}` 是渐近级数，其 Borel 求和歧义与单瞬子同阶（renormalon–instanton 重合；本库幂次表把 `2\pi^2` 与 `\pi^2` 并列，二者只差因子 2）。⇒ `K=K^{\rm pert}+K^{\rm def}` 的**两项各自都不是方案无关的数**，分裂的方案依赖恰好落在 `e^{-2\pi^2\beta}` 阶 = 缺陷贡献的阶。⇒ 任何"逐扇区非负"的单侧性在**跨越分裂**时失效。
3. **4D 稀薄气体本身不收敛（`[C]` 标准）**：瞬子尺度分布 `\propto\rho^{-5}`（`SU(2)`，`N=2`），大 `\rho` 处只被跑动耦合截断 ⇒ 稀薄参数 `O(1)`，不是小量。`S=2\pi^2\beta` 控制的是**固定截断下的密度**，不是展开的收敛性。

**唯一出路是第 4 条**：让缺陷修正**传播子**（screening / Debye–Meissner），即把缺陷重求和进二次型。但"screening at scale `m`"**蕴含** `K(t)\le Ce^{-mt}`（`[T]`，直接由谱表示），即它就是隙本身 ⇒ 是**隙等价输入**，不能当输入（协议 G1′/G1″ 对**输入**的约束）。⇒ **缺陷气体只能作误差项**。

---

## §6 筛子 D（新，与 S/R 并列）

**陈述.** 候选若其第一条可核不等式只给出 `K(t)` 的**下界**（等价地：只给出 `t_1` 的上界），则其**酸测判别力恒为 0**：代入 `\nu^{(N)}`（`m\to0`）、`\mathrm{free}`、`M6` 后不等式自动成立 ⇒ "M6 上必须失败"以**恒成立**达成 ⇒ 空过。

**判据（可操作）**：把候选的主不等式在 `\nu^{(N)}`（无原子但隙趋 0）上代入；若自动成立 ⇒ 拒、不进酸测。

**性质**：这不是测试设计的缺陷，而是**方向引理 A(iii)** 的结构性推论。它一次性解释了为什么 (a)(b) 两类正性工具和缺陷气体在 `M6` 上"永远失败、但失败不携带信息"——**判别力为零是它们的方向决定的**。

---

## §7 依赖、边界、酸测、下一手

| 件 | 判 | 位置 |
|---|---|---|
| 方向引理（`r(t)` 单调增、`\to\mu`；有限比给 `t_1` 上界） | **`[T]`** | §2 |
| `(OS-1)` ⟺ C-2 | **`[T]`** | §1、§2(ii) |
| 精度富余 `N_{\rm def}\lesssim e^{-17.05\beta}` | **`[C]`**（稀薄口径） | §3 |
| 三条正性候选全部方向相反 / 关闭 | **`[T]`**（(c) 依 `docs/CF425-MONOTONICITY-FAILS.md`） | §4 |
| `(OS-3)` 在加法架构内不可得（三条理由） | **`[T]`**（理由 1）+ **`[C]`**（理由 2、3） | §5 |
| 筛子 D | **`[T]`**（引理 A(iii) 的推论） | §6 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**酸测.** `\mathrm{free}`：无缺陷 ⇒ 缺陷项 `=0` ⇒ 不出假隙 ✓，但判别力 0（筛子 D）；`M6`：由引理 A(iii) 任何下界候选在 `m=0` 上**自动成立** ⇒ "必须失败"以恒成立达成 ⇒ **判别力 0，且是结构性的**；2D YM：有精确解、缺陷=全部物理，判据通过但无证据力（`docs/AUDIT-NEWMECH-ACID-TEST.md` §16 口径）；单 plaquette：`N/A`。

**与 G1″/筛子 S/R、C-3b 的边界.** ① `G1″`：本候选的**主命题**若成立按 `G1″` 不受 `G1′` 约束；但它的**输入**（缺陷测度正性、稀薄性）须过 `G1` 依赖表——前者 `[T]`、后者在 4D **不成立**（§5 理由 3）。② **筛子 S**（适用域 = 大 `\beta` 端）：给的率 `2\pi^2\beta` 不是 `\Omega(1)`/`\Omega(\beta^p)` ⇒ 过 S，但先被筛子 D 拒。③ **筛子 R**：缺陷气体是**渐近**而非收敛幂级数 ⇒ 不在 R 字面域，但其 Borel 化正是 R 警告的对象 ⇒ 记"R 边界"。④ **C-3b**：`\gamma_*` 可共用；`\beta(a)`、`\Sigma\eta`、Borel 参数**不借**。⑤ 给出的是 unscaled `(I_\lambda)` 形状（stage-2 够用），`(RG-1)` 形状仍缺（不属本文件）。

**下一手（具体两条，都不以正性为唯一工具）**
1. **plaquette 通道的符号交错表示**：找 `K(t)=\sum_m(-1)^mc_m(t)`、`c_m\ge0` 递减的显式族（Mayer/容斥型）。审慎边界：行列式/Fredholm 是 A2 的现成处，本路若沿此线须与 C2-行列式 交叉核验（`AGENTS.md` §2.1），不得抄。
2. **带严格收缩的 Schwinger–Dyson 不等式**：形如 `K(t+1)\le\rho K(t)+(\text{显式可算项})`、`\rho(\beta)<1`。现有 `0\le K(t)\le1/(t+1)` 正是 SD/Riccati 型关系的**幂律级**输出；要指数级必须出现**线性收缩系数 `\rho<1`**。IBP 机器（`docs/CF395-IBP-RESPONSE-BOUND.md`、`docs/CF396-DELTA-FROM-SPECIES.md`）是现成供给，且这条不是正性、不是矩、不是 RG。
