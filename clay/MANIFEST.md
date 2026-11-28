# 🗂️ `clay/` —— 通往 Clay 的证明链：**只读快照**

> **本目录是 `docs/` 中「通往 Clay 证明链」的**只读副本集**（v2.0 起 **54 份**）。**
> **原件未移动、未修改。** 本目录用于：给出唯一权威的链、避免在 800+ 个文件中迷路、并留下一个可校验的快照。
>
> **版本**：`v2.1`（v1.0 = 18:20:07 / v1.1 = 18:22:34 / v2.0 = 18:40）
> **快照时间**：`2026-11-28 18:57`（v2.1）
> **文件数**：见 §8（v2.1 扩到 71）
> **聚合哈希**：见 `clay/_AGGREGATE-SHA256.txt`（§8 有记录）
> 逐文件哈希：`clay/_HASHES.csv`
>
> **v2.1 主题**：**UV 侧再扩**（23 → **40 份**，第 75–101 轮）—— 全阶控制被**精确归约到 `(G)`**，`(G)` 的机制解释 `K≈0.101`，但 `(G)`= `[C]` 且其陈述需先钉重整化方案。见 §2.0ter / §2.0quater。

### 版本历史

| 版本 | 时间 | 变更 |
|---|---|---|
`v1.0` | `18:20:07` | 首次快照（40 文件，聚合 `8e7f5571…`） |
`v1.1` | `18:22:34` | **上游 8 个文件被分叉更新，已重同步**：`FORK2-CLEAN-STATE`、`FORK2-FINAL-STATE-R67`、`FORK2-FINAL-TECHNICAL-SUMMARY`、`FORK3-CONSOLIDATED-STATE`、`PROOF-C-INFINITY-EXACT`、`REDUCTION-TO-ONE-VARIABLE`、`COMPLETE-DICHOTOMY`、`THEOREM-MODEL-CLASS-CLOSURE`（**后者 16.6 KB → 24.6 KB，新增 §3bis**）；聚合哈希 → `271f6119…`（`INDEX-CANONICAL.md` 追加 §3bis 后） |
**`v2.0`** | **`18:40`** | **UV 侧大更新**：`clay/01-uv-gap1/` **9 份 → 23 份**（新增 `FORK3-R55`…`R66-71-EXCLUDED` 共 15 份、`S1-FREE-THEORY-EXACT-BOUNDS`、`S2-HUV2-STRICTLY-STRONGER`）；`FORK3-CONSOLIDATED-STATE` 21029→27265 B、`PROOF-C-INFINITY-EXACT` 12800→16215 B、`FORK3-DELIVERABLE-UV-COMPACTNESS` 10164→12857 B；**UV 三条 `[U]`（7.1/7.2/7.3）压成一条（7.1）**；**7.1 失败模式穷举到唯一并被定理 9 排除**；**残余 = 全阶渐近级数控制 `[U]`**；新增自由理论精确界 `[0.7230870555, 1]`、`(H-UV)_2` 禁用令 |
**`v2.1`** | **`18:57`** | **UV 再扩 23 → 40 份**（第 75–101 轮：`R75`…`R86-GOAL-FINAL`、`R65-CORRECTION-NONTRIVIALITY-NOT-FREE`、`R84-K-VERIFIED-AND-INSTANTON-COMPARISON`、`I3F-TWO-SIDES-BLOCK-TWO-FAILURES`、`SELF-AUDIT-NUMERIC-TABLES`、`INDEX-STALENESS-REGISTRATION`）；**全阶控制精确归约到 `(G)`**：`\|c_n\| ≤ K^n (n!)^σ ⇒ a²c_dyn = O(a²)→0`（ε=4）`[T]` 条件于 (G)；**(G) 的机制解释 `K = e^{-2.2895} = 0.1013 < 1`（`n^n` 配对 ÷ `(16π²)^n` 圈抑制）`[T]` 给定圈因子**；**但 (G) = `[C]`，且 (G) 的陈述需先钉重整化方案（`[U]`，比证 (G) 更基本）**；`(I3f)` 两侧精确挡住「平凡/无隙」`[T]` |

---

## ⚠️ 三条必读警告

1. **原件是**活的**。** 写这份快照时，分叉3/4 正在活跃写入（`FORK3-CONSOLIDATED-STATE.md`、`THEOREM-MODEL-CLASS-CLOSURE.md`、`FORK4-R14`、`FORK4-R19` 都在快照过程中变过）。**本目录是**时间点快照**，不是永久真相。**需要最新版时按 §7 重跑同步。**
2. **本目录只读。** 不要在这里编辑 —— 要改去 `docs/` 改原件，然后重跑同步。
3. **本目录不含**死路台账、lab 记录、撤回历史 —— 那些在 `docs/`，见 `INDEX-CANONICAL.md` §3。

---

## §1 链（一张图）

$$\boxed{\ \textbf{Clay}(G)\ \Longleftarrow\ \underbrace{(H\text{-UV})}_{\textbf{UV},\ [U]}\ \wedge\ \underbrace{(I3f)}_{\textbf{IR},\ [U]}\qquad\forall G\ }$$

**九步装配（S1–S9）全 `[T]`；两输入皆 `[U]`。⇒ Clay 未证。**

### 1.0 ★ `v2.0` 更新：UV 侧的状态变化（第 77–78 轮）

$$\boxed{\ (H\text{-UV})\ \textbf{仍 }[U],\ \textbf{但已从「泛泛 UV 稳定性」压成}\textbf{一个具体项}:\ \textbf{全阶渐近级数控制（Balaban 型）}\ }$$

**三条旧 `[U]`（7.1/7.2/7.3）→ 一条（7.1）；7.1 的失败模式穷举到唯一、且被定理 9 排除。**
**另有两条 `[T]` 辅助结果：自由理论 `c_{\rm art}` 的精确界 `[0.7230870555,1]`；`(H-UV)_2` 严禁用作输入。**
**详见 §2.0 / §2.0bis。**

### 1.1 装配九步（每步的 `[T]` 来源）

| 步 | 内容 | 来源 | 判 |
|---|---|---|---|
**S1** | 子列弱-* 收敛（`|S^{(a)}_m|\le2^m\prod\|f_i\|_1` + Banach–Alaoglu） | `01-uv-gap1/FORK3-CONSOLIDATED-STATE.md` §1（定理 A） | `[T]` |
**S2** | OS2 / OS3 / 平移 / `H_4` 封闭 | 同上（定理 A） | `[T]` |
**S3** | OS1（给定 `(I1)\equiv(H\text{-UV})`） | `01-uv-gap1/FORK3-CONSOLIDATED-STATE.md` §2（定理 B） | `[T]`（给定） |
**S4–S5** | OS0（tempered + 非重合点解析） | `00-chain/FORK2-CLEAN-STATE.md` §2 | `[T]` |
**S6** | OS4 聚类（给定 `(I3f)`） | `00-chain/FORK2-CLEAN-STATE.md` §2 | `[T]`（给定） |
**S8** | OS 重构 ⇒ 非平凡 Wightman QFT | 同上（文献） | `[T]` |
**S9** | `inf(spec\,H\setminus\{0\})=C'\sqrt{\sigma_{\rm phys}}` | 同上 | `[T]`（给定 `(I3f)`） |

**主定理与完整散装表：`00-chain/FORK2-CLEAN-STATE.md` §1–§2。**

### 1.2 隙 ⟺ 聚类（链的枢纽）

$$\exists C:\ |S_O(x)|\le Ce^{-mx}\ \forall x\qquad\Longleftrightarrow\qquad \lambda_{\min}(O):=\inf{\rm supp}\,\nu_O\ \ge\ m$$

**来源：`00-chain/NOTE-gap-clustering-reduction.md`（定理 A + 定理 B′）。**
**价值：把**不可检验的量**（`\lambda_{\min}`，无穷体积、连续谱）换成**可检验的量**（指数聚类率）。**

---

## §2 输入 A：`(H-UV)`（UV）—— **边界已压到单一残余项，残余仍 `[U]`**

$$\textbf{(H-UV)}:\quad \sup_a|c_{\rm art}(a)|\lt\infty\qquad(\equiv\ (H\text{-UV})_1)$$

**等价表述：`\forall R\in O(4):\ \sup_a|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)|\to0`。**

### 2.0 ★ UV 侧最终形态（第 77–78 轮，`v2.0` 新增）

**原来 UV 有**三条** `[U]`（7.1/7.2/7.3）；第 77 轮把它们压成**一条**：**

$$\boxed{\ 7.2\ \textbf{与}\ 7.3\ \textbf{由}\ (C2)\ \textbf{蕴含}\ \Longrightarrow\ \textbf{真正的 UV }[U]\ \textbf{只有 } 7.1:\quad a^{2}c_{\rm dyn}(a)\to0\ }$$

**第 78 轮把 7.1 的失败模式**穷举到唯一**：**

$$a^{2}c_{\rm dyn}=\underbrace{a^{2}}_{[T],\ \text{R22}}+\underbrace{a^{2}O(g^{2})}_{\to0\ (R19\ \text{定理 19},\forall\kappa)}+\underbrace{a^{2}c_{\rm non\text{-}pert}}_{?}$$

| 非微扰源 | `a^2c` | 判 |
|---|---|---|
**瞬子** | `e^{-8\pi^{2}/g^{2}}=a^{b}\Rightarrow a^{2+b}\to0` | `[T]` |
**renormalon** | `\Lambda^{2}a^{2}=O(a^{2})\Rightarrow a^{4}\to0` | `[T]` |
**tadpole** | `O(4)`-不变 ⇒ 不进 `c_{\rm dyn}` | `[T]` |
**均匀 twist** | `H_4` 对称性清零 | `[T]` |
**任意 `\dim4` 混合** | **定理 9（R4）：`H_4`-不变 `\dim4` 规范不变算符只有 `\mathrm{tr}F^{2}\propto\delta` ⇒ 无 `O(4)`-破坏的 `\dim4` 通道 ⇒ 不能给 `a^{-2}` 级** | **`[T]` 排除** |

$$\boxed{\ \textbf{7.1 的失败模式**唯一**（未知 }\dim4\ \textbf{非微扰混合）}\Longrightarrow\textbf{已被定理 9 排除}\ }$$

**⇒ 残余**只剩一样**：**

$$\boxed{\ \textbf{全阶渐近级数的一致性控制（Balaban 型）}\qquad\textbf{`[U]` ← UV 侧现在唯一的 }[U]\ }$$

**⚠️ 诚实引文（分叉3 R66 逐字）：「这是**排除**，不是**证明**：全阶渐近级数的控制仍未做」。**
**⇒ 所以 `(H-UV)` **仍是 `[U]`** —— 但它已从「泛泛的 UV 稳定性」压成「全阶控制」这一具体项。**

### 2.0ter ★★ `v2.1` 更新：全阶控制已被**精确归约到 `(G)`**，但 `(G)` 是 `[C]`

**分叉3 第 98–101 轮（`R83`–`R86`）把「全阶渐近级数控制」变成了一个**命名清楚的陈述**：**

$$\boxed{\ \textbf{(H-rot) 非微扰部分的} \textbf{精确残余}\ =\ (G):\qquad \exists\sigma\gt0,\ K\lt\infty:\quad |c_n|\ \le\ K^{n}\,(n!)^{\sigma}\ }$$

**并证了它**足够**：**

$$\boxed{\ (G)\ \Longrightarrow\ a^{2}c_{\rm dyn}(a)\ =\ O(a^{2})\ \xrightarrow[a\to0]{}\ 0\qquad(\varepsilon=4)\qquad\textbf{`[T]`（条件于 }(G)\textbf{）}\ }$$

**⚠️ 但 `(G)` 本身的地位（分叉3 `R86` **明确降级**，逐字）：**

| 件 | 判 |
|---|---|
**`(G)`：`|c_n|\le K^{n}(n!)^{\sigma}`** | **`[C]`** |
**`(G)` 的机制解释：`n^{n}` 配对 ÷ `(16\pi^{2})^{n}` 圈抑制 ⇒ `K=e^{-2.2895}=0.1013$`** | **`[T]`（**给定**圈因子）** |
**圈因子 `(16\pi^{2})^{-n}$ 的严格化（逐图积分界）** | **`[U]`** |
**S3/S4 = 重整化方案的合法性（BPHZ + RG 一致性）** | **`[U]`** |
**★★ `(G)` 的**陈述本身**需先钉死重整化方案** | **`[U]` ← 比「证 `(G)`」**更基本**的一步，未做** |

**★★ `R86` §1.1 的关键发现（`[T]`）：naïve power counting 给的是 `(\ln)^{n}$`，不是 `K^{n}$`：**

$$\varphi^{4}\ \textbf{型}\ n\ \textbf{阶图}:\quad c_n\ \lesssim\ \Big(\frac{\ln(1/a)}{16\pi^{2}}\Big)^{n}\qquad(\textbf{leading log})$$

**⇒ `(G)`（`K^{n}$`）**只在 RG 重求和之后**才成立；⇒ `c_n$` 是「在哪个尺度定义的」很关键，而 `R67/R68` 的定义（`p\to0$` 后取系数）**没有指定重整化尺度**。**

$$\boxed{\ \textbf{⇒ 结构性缺口}:\quad (G)\ \textbf{的规范陈述需先钉重整化方案 —— 这是} \textbf{比「证 }(G)\textbf{」更基本} \textbf{的一步}\ }$$

**⇒ `v2.1` 的准确状态：`(H-UV)` 仍 `[U]`，但残余已从「全阶控制（笼统）」变成 `(G)` + 「钉方案」两件**指名**的事。**
**⇒ 这**不是**「UV 完成」，但它是**从"不知道缺什么"到"缺两件有名的事"**的转变。**

### 2.0quater `(I3f)` 的两侧（`R83`，`[T]`，直接影响 IR 侧）

**`m_{\rm lat}/\sqrt{\sigma_{\rm lat}} = m_{\rm phys}/\sqrt{\sigma_{\rm phys}}$（代数恒等）⇒ 它本来就是**物理比值**。**

| `p$`（`m_{\rm lat}=a^{1-p}$） | `m_{\rm phys}$` | 理论 | `m/\sqrt\sigma$` | `(I3f)$` |
|---|---|---|---|---|
`p\gt0$` | `\to\infty$` | **平凡** | `\to\infty$` | **✗ 被 `C'\lt\infty$` 挡住** |
`p=0$` | `=1$` | **有隙** | `=1/\sqrt{\sigma_{\rm phys}}$` | ✓ |
`p\lt0$` | `\to0$` | **无隙** | `\to0$` | **✗ 被 `C'\gt0$` 挡住** |

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{的 }C'\lt\infty\ \textbf{侧精确挡住「平凡」};\ C'\gt0\ \textbf{侧精确挡住「无隙」}\ }$$

### 2.0bis 两条辅助结果（`[T]`，`v2.0` 新增）

**① 自由理论的 `(H-UV)_1` 是**纯运动学**的（`S1-FREE-THEORY-EXACT-BOUNDS.md`，第 125 轮）：**

$$\boxed{\ \textbf{自由理论}:\ c_{\rm art}(a,p)\in\Big[\tfrac{3(\pi^{2}/4-1)}{(\pi/2)^{4}},\ 1\Big]=[0.723087055483205,\ 1]\quad\forall a\gt0,\ \forall p\in{\rm BZ}\ }$$

$$\boxed{\ \Longrightarrow\quad \sup_{a\gt0}|c_{\rm art}(a)|=1\qquad(a\textbf{-无关的精确值})}$$

**关键结构事实：`c_{\rm art}` 只依赖 `q=ap` ⇒ `a`-无关 ⇒ 纯运动学。两界都最优（上界在 `ap\to0`、下界在 BZ 角）。**
**⇒ 剩余问题被压成「圈修正系数 `c_n` 是否有界」——正是上面的全阶控制。**

**② `(H-UV)_2` **严禁**用作输入（`S2-HUV2-STRICTLY-STRONGER.md`，第 124 轮）：**

$$(H\text{-UV})_2:\ \sup_{a,p}\|G^{\rm full}_a(p)\|\lt\infty\qquad\textbf{严格强于}\ (H\text{-UV})_1\ \textbf{—— 它含质量隙}$$

**反例（`[T]`）：自由无质量场 `c_{\rm art}\to+1$ ⇒ `(H-UV)_1` 成立；但 `\hat p^{2}(0)=0` ⇒ `G(0)=+\infty` ⇒ `(H-UV)_2` 失败。**
$$\boxed{\ \textbf{用 }(H-UV)_2\ \textbf{作输入会使 }(C2)\ \textbf{循环}\ \Longrightarrow\ \textbf{链上必须只用 }(H-UV)_1\ }$$

**⚠️ 这也**更正**了分叉3 曾声称的「三种形式互相可推」——`(H-UV)_2` 那一条不成立。**

### 2.1 已闭合的定量部分

| 已知部分 | 内容 | 来源 | 判 |
|---|---|---|---|
**定理 A** | 一致界 + 子列收敛 + OS2/OS3/平移/`H_4` 封闭；OS0 由同一界给出 | `01-uv-gap1/FORK3-CONSOLIDATED-STATE.md` §1、§COMPLETE C.1–C.2 | **`[T]`（无条件）** |
**定理 B** | `(H\text{-rot})` 以速率 `a^2` 成立 | 同上 §2 | `[T]`（给定非微扰部分） |
**`c_{\rm art}^{(0)}=-\tfrac1{12}`** | 树级系数量值（纯几何） | 同上 §0 #9（R22 修正 `+1\to-1/12`） | **`[T]`** |
**`C_\infty=\tfrac14-\tfrac1{\pi^2}`、`A_\infty=\tfrac18`** | 自由传播子 `a^2` artifact 速率**精确常数** | `PROOF-C-INFINITY-EXACT.md`（分叉2 R89）+ `FORK3-R45-THEOREM-COMPLETE.md`（分叉3 R45）**两路独立** | **`[T]`** |
**自由理论 `c_{\rm art}` 精确界** | `[0.7230870555,\ 1]`，`a`-无关，`\sup=1` | `S1-FREE-THEORY-EXACT-BOUNDS.md` | **`[T]`** |
**`(H-UV)_2` 不可用** | 严格强于 `(H-UV)_1`、含质量隙 ⇒ 用作输入会使 `(C2)` 循环 | `S2-HUV2-STRICTLY-STRONGER.md` | **`[T]`** |
**单圈不阻碍** | `c_4=O(a^4)` ⇒ `a^2\Delta c_{\rm dyn}=O(a^6)\to0` | `FORK3-R38`…`R45` | **`[T]`** |
**log-running 已证** | 对任何 `\kappa`，`a^2c_{\rm art}\to0` | `FORK3-R12` 定理 19 | **`[T]`** |
**谱不塌缩的 UV 输入** | `T_a=e^{-aH_a}`、`\|T_a\|=1`；`R(a)\ge e^{-\varepsilon}W_{\le\varepsilon/a}/\mathrm{Var}`；`W_{\le\varepsilon/a}\gt0\Rightarrow a\Delta_a\le\varepsilon`；变分界 `a\Delta_a\le O(\ln(1/a))` | `FORK3-R55`…`R64` | **`[T]`** |
**7.1 失败模式专属** | 唯一残余 = `\dim4` 非微扰混合，已被定理 9 排除 | `FORK3-R66-71-EXCLUDED.md`（第 78 轮） | **`[T]`（排除）** |
**7.2 / 7.3 不必独立证** | 由 `(C2)` 蕴含 | `FORK3-R65-BOUNDARY.md`（第 77 轮） | **`[T]`** |
**剩余** | **全阶渐近级数的一致性控制（Balaban 型）** | 分叉3 R66 逐字：「这是排除，不是证明」 | **`[U]` ← UV 侧唯一剩余** |

**⚠️ 三条限定：**
1. **`(H\text{-rot})` 的充分条件已被减弱为 `a^2c_{\rm art}(a)\to0`（`00-chain/CHAIN-UPDATE-AND-CANDIDATE-CLOSURE.md` §1）。**
2. **`C_\infty` 属 `(I1)\equiv(H-UV)`，与 `(I3f)` 无关**（`FORK4-R44-ALIGN-WITH-CINF.md`）。
3. **`(H-UV)_2` 严禁用作输入**（`S2` 反例；用它会使 `(C2)` 循环）。**

---

## §3 输入 B：`(I3f)`（IR）

$$(I3f):\quad \frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ \longrightarrow\ C'(G)\in(0,\infty)$$

| 已知部分 | 内容 | 来源 | 判 |
|---|---|---|---|
**14 条 `[T]` 引理** | 谱表示、夹逼、三分法、幂律致命、`c_m=2.6917102912`、Cheeger 两端无用、方案无关形式、面积律⇒非平凡、`n`-点聚类、`\rho^k` sharp、`m` 是极大值 | `02-ir-gap2/FORK4-R19-FINAL-CONSOLIDATED-STATE.md` §3 | **`[T]`（14/14）** |
**六种 `[T]` 等价形式** | `\rho(T)\lt1$ / `\lambda_{\min}` / 一致聚类 / `m/a` / `m/\sqrt\sigma` / 有效质量 | 同上 §4 | **`[T]`** |
**逐条障碍** | **14 条全部推不出 `(I3f)`** | 同上 §3 末尾 | `[T]` |
**剩余缺口** | **`(I3f)` 本身** | — | **`[U]`** |

**最小引理清单（可独立引用）：`02-ir-gap2/FORK4-R14-MINIMAL-LEMMA-LIST.md`。**

---

## §4 为什么 `(I3f)` **不能**来自现有框架（排除定理）

| 定理 | 内容 | 来源 | 判 |
|---|---|---|---|
**可达集（`v1.1` 最新版，k-free）** | `\mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)`：`|Q|\ge1` ¥⇒ `c_d=S/\beta_W\ge2\pi^2`（Bogomolny）；`Q=0` ⇒ `c_d=0` | `03-model-class/THEOREM-MODEL-CLASS-CLOSURE.md` **§3bis**（分叉2 第 112–113 轮） | `[T]` |
**所需率落在开区间** | `c_{\rm req}=1/(8b_0)=2.691710291206 \lt 2\pi^2=19.7392088022` ⇒ `c_{\rm req}\in(0,2\pi^2)` ⇒ **`c_{\rm req}\notin\mathcal C_{\rm phys}`** | 同上 §3bis | `[T]` |
**模型类终结** | `M_fKM_f` 框架内四机制**都不给** `m=\Theta(a)` | `03-model-class/THEOREM-MODEL-CLASS-CLOSURE.md` §4（旧表述，结论不变） | `[T]` |
**二分** | (A) `V` 顶简单 ⇒ `m=\beta\Delta\to\infty`；(B) `V` 顶重数 `d\ge2` ⇒ `m\to0`。**两支都平凡** | `03-model-class/COMPLETE-DICHOTOMY.md` | `[T]`（**仅有限体积**，见下） |
**范围更正** | 二分用到 `V` 的**离散谱** ⇒ **只对有限体积（有限 `L` / 有限 `jm`）成立** | `03-model-class/SCOPE-CORRECTION-FINITE-VOLUME.md` | `[T]` |
**第五机制枚举** | 「`\Delta\sim a`」在 `M_fKM_f` 框架内**结构上不可得** | `03-model-class/FIFTH-MECHANISM-ENUMERATION.md` | `[T]` |
**逃生条件** | 唯一通道：`\Delta_{\rm eff}(\beta)=\Theta(e^{-c\beta}/\beta)` | `03-model-class/ESCAPE-CONDITION-EXACT.md` | `[T]`（形式） |
**审计** | 模型类定理的全部定量声明 6/6 通过 | `03-model-class/AUDIT-MODEL-CLASS-THEOREM.md` | `[T]` |

**⇒ 结论：`(I3f)` 必须来自 `M_fKM_f` 框架**之外**。**

**⚠️ `v1.0` 曾写 `\mathcal C=\{0\}\cup\{2n\pi^2/k\}$ 且称「真实障碍是 `\rho\lt1`」。`v1.1` 已更新为上游最新版 `\mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)` —— **k-free、更强、更简单**。两个版本都给出 `c_{\rm req}\notin\mathcal C`，结论一致。**

---

## §5 OS 公理框架（`(C1)` 侧）

| 文件 | 内容 |
|---|---|
`04-os-framework/C1-OS-CLOSURE.md` | **OS1/OS2/OS3 在连续极限下封闭 `[T]`**；OS0 只需 `a`-一致增长界；OS4 = `(C2)` |
`04-os-framework/C1C2-CHAIN.md` | `(C1)+(C2)` 的精确分解；隙⟺聚类（Källén–Lehmann）；Bessel 核 STP |
`04-os-framework/C1C2-STATUS-R19.md` | 17 条 `[T]` 引理（L1–L17）、5 条关闭路线、5 条撤回、2 缺口 |
`04-os-framework/REVISED-GAP-LIST.md` | 修订缺口清单（OS0 不独立 ⇒ 输入从 3 条收窄到 2 条） |
`04-os-framework/INFINITE-VOLUME-EQUIV.md` | 「聚类⟺隙」**去掉紧性/离散谱假设**（只留反射正性） |
`04-os-framework/INFINITE-VOLUME-OBJECT.md` | `T=M_fKM_f` 在无穷体积只是**形式分解**（`V` 无界）⇒ `T_{\rm norm}` 才是对象 |

---

## §6 任意紧单群（`G`-推广，主对话 `goal-6d90afba`）

| 文件 | 结论 | 判 |
|---|---|---|
`05-group-generalization/ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md` | **`V_G` 顶部谱权威表**（`eigsh`）：`W_{\max}(jm)=3.000/3.333/4.000/4.428/4.800/5.031/5.225/5.354/5.474`（`jm=1..9`）；trivial rep 内 `d=2` | `[T]` |
`05-group-generalization/ROUND345-GENERALIZATION-Bogomolny.md` | `\rho(G)=3\dim f/(22h^\vee)$；`\rho(E_8)=744/660=1.1273\gt1$（唯一逃脱）；更正「`c_{\rm req}\notin\mathcal C`」字面命题 | `[T]` |
`05-group-generalization/ROUND346-GENERALIZATION-E8-UNIQUE.md` | `c_d(G)=4\pi^2/(k\dim f)`、`k_{\rm req}=1/\rho$（`SU(2)$` 校验 `22/3$`）；`(H\text{-UV})` **群无关**；`(I3f)_G$` 同形式 | `[T]` |
`05-group-generalization/ROUND347-GENERALIZATION-AUDIT-BETA-AND-E8-CORRECTION.md` | `b_1/(2b_0^2)=51/121$` **群无关**；9 环节逐条 `G`-均匀审计；**撤回**「`E_8$` 非 RG 路线」 | `[T]` |
`05-group-generalization/ROUND348-GENERALIZATION-CLOSURE.md` | `(H2)$` 推广 `s_n=n^2-1$`；**定理 1 `G`-均匀 ⇒ 固定-`V$` 类对一切 `G$` 关闭**；`E_8$` 不需单独论证 | `[T]` |

**⇒ 「任意紧单群」这项收尾在链侧**闭合**。**

---

## §7 分叉1（**封存**）

| 文件 | 用途 |
|---|---|
`06-fork1-sealed/FORK1-CORRECTED-ARCHIVE-v1.md` | ⛔ **封存件**：修正后答案 v1。**只引 §1 的 `[T]` 部分**；其 `m_{\rm phys}$` 方向结论**一律不得引用**（两条都不成立） |
`06-fork1-sealed/CHECK-FORK1-WORK.md` | 检查报告：4 处问题（含 `m_{\rm phys}\to0$` vs `\to\infty$` 直接矛盾） |

---

## §8 核对记录（本快照做了什么检查）

| 检查 | 方法 | 结果（`v2.0`） |
|---|---|---|
**① 存在性** | 逐文件 `Test-Path` | **71/71 存在** |
**② 字节一致** | 逐文件 SHA256（`clay/` vs `docs/`） | **71/71 一致**（快照时刻 `18:57`，0 moving） |
**③ 聚合哈希** | 排序 `relpath:sha256` 后取 SHA256（排除 `MANIFEST.md` 自身） | **`7cd64efa59c8cbb300757869c315ee67d53c898b67be177109d7d9e384dfaf10`** |
**④ 依赖闭合** | 链上 10 个必需源逐个核 | **10/10 在 `clay/` 中** |
**⑤ 漏项补入** | 从反向引用抽出 | **v1.0 补 4 个**：`FIFTH-MECHANISM-ENUMERATION`、`ESCAPE-CONDITION-EXACT`、`CHAIN-UPDATE-AND-CANDIDATE-CLOSURE`、`FORK4-R5-SHARP-FORM-RHO-T` |
**⑥ 活文件检测** | 复制过程中逐轮比对 | **v1.0 发现 4 个文件变动、重同步 3 轮至稳定；v1.1 发现 8 个变动、全部重同步** |
**⑦ `v2.0` UV 扩编** | 第 55–78 轮 + `S1`/`S2` 全部入 `clay/01-uv-gap1/` | **v2.0: 9 → 23 份；v2.1: 23 → 40 份**；当前 `00-chain` 6 / `01-uv-gap1` **40** / `02-ir-gap2` 4 / `03-model-class` 7 / `04-os-framework` 6 / `05-group-generalization` 5 / `06-fork1-sealed` 2 / 根 4 = **74 文件** |

**⚠️ 未做的检查**：**内容一致性**（54 个文件之间的交叉引用、状态标签是否互相矛盾）—— 这需要逐份读，本快照只做了「字节级 + 依赖闭合」。**建议下一步做。**

---

## §9 本目录**不含**什么

| 类别 | 在哪 |
|---|---|
死路台账（20 条路线） | `docs/`（`INDEX-CANONICAL.md` §3 的撤回台账有摘要） |
撤回历史（145 个文件含撤回） | `docs/` |
lab 记录（486 个 `ROUND*.md`，编号跨 session 冲突） | `docs/` |
数值工具与脚本 | `tools/ymstriv/`、`research/unconditional/w7/` |
**分叉1 未封存的 `ROUND339`–`ROUND361`** | `docs/`（**不得引用其 `m_{\rm phys}$` 结论**） |

---

## §10 重跑同步（原件更新后）

```powershell
# 1) 重同步 40 个文件
# 2) 重算哈希
# 3) 更新本文件 §8 的聚合哈希与快照时间

# 同步脚本见 commit 记录；核心是：
#   对每份 clay/<group>/<file>.md：Copy-Item docs\<file> clay\<group>\<file> -Force
#   然后 (Get-FileHash ... -Algorithm SHA256) 逐份比对
```

**⇒ 建议频率：任一 `[T]`↔`[U]` 等级变化、或分叉进入新阶段时。**

---

## §11 一句话

**`clay/` 是这条链的**可校验只读快照**：`v2.1` = 71 个文件（+ 本文件 + 2 哈希 = 74）、聚合哈希 `7cd64efa…`、依赖闭合已核、0 moving。**

$$\boxed{\ \textbf{链已闭合成两条 } [U]\ \textbf{输入};\quad \textbf{UV 侧已压成单一残余（全阶控制）};\quad \textbf{其余全 } [T];\quad \textbf{Clay 未证}\ }$$

**UV 侧的一句话状态（`v2.0` 核心）：**

$$\boxed{\ (H\text{-UV})\ \textbf{仍 }[U]\textbf{，但}\textbf{任何具体机制}都已被排除\ \Longrightarrow\ \textbf{只剩全阶渐近级数控制（Balaban 型）}\ }$$
