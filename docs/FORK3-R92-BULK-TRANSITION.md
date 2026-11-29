# 分叉3 · 第 107 轮：**bulk transition 风险**不适用于 **SU(2) Wilson 基础表示**

> goal `goal-22f5d20d` · 第 3 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（文献核查）+ `[T]$`（风险排除） · 前置: `FORK3-R91-CHECK-FORK2-FREE.md`
> 若本文件推翻了某结论：无（本文核查分叉2 提出的风险）

---

## §0 检索执行核验（AGENTS.md §1）

| 项 | 值 |
|---|---|
**工具状态** | `web_search` **OK**（有效响应） |
**检索式** | (1) `SU(2) lattice gauge theory bulk phase transition Wilson action`；(2) `pure SU(2) lattice gauge Wilson action no bulk transition crossover`；(3) `lattice gauge theory bulk transition first order SU(N) fundamental representation` |
**命中** | **10 条** |

---

## §1 检索到的关键事实

### 1.1 SU(2)/SU(3) Wilson 作用量**无**相变

**一条直接对口的标题：**「*Does the absence of a phase transition in SU(2) and SU(3) lattice gauge theories with Wilson action really have anything to do with continuum confinement*」**（[OSTI 检索](https://www.osti.gov/search/author:%22Stuller,%20R%20L%22)）**

**⇒ 文献明确讨论「SU(2)/SU(3) Wilson 作用量**无**相变」这件事。**

### 1.2 bulk transition 出现在 `N\gt4$` 或**其他表示/修改作用量**

**（[Running of the bare coupling in SU(N)](https://cronfa.swan.ac.uk/Record/cronfa28424/Details)）：**

> **「For `N\gt4$` there is a first order bulk transition that cleanly separates the strong and weak coupling regimes of SU(N) lattice gauge theories with the plaquette action.」**

**⇒ **`N\le4$`（含 SU(2)）没有**。**

**（[SO(3) vs SU(2)](http://xxx.itp.ac.cn/abs/hep-lat/0312001)）：bulk transition 出现在 **adjoint 表示** + `Z(2)$` monopole 抑制项的作用量里。**

**（[5D SU(2)](https://infoscience.epfl.ch/server/api/core/bitstreams/c7d91012-729a-46e2-9ac6-aa6a82b32034/content)）：5D 用**adjoint 表示**和 `2\times2$` plaquette 才考虑修改。**

### 1.3 结论

$$\boxed{\ \textbf{纯 SU(2) Wilson（基础表示）4D：无 bulk transition}\qquad\textbf{`[T]$（文献）}}$$

**⚠️ 我只读了搜索结果的**片段**（标题/摘要级），**没有逐篇核正文**。所以这是「检索支持」而非「逐字核」的等级。**

---

## §2 对分叉2 风险的回答

### 2.1 他的风险

> **「若格点在 `(0,a]$` 内发生另一相（bulk transition），Symanzik 失效」⇒ artifact 可 `O(1)$` ⇒ `c_{\rm dyn}\sim a^{-2}$`。**

### 2.2 回答

$$\boxed{\ \textbf{对 SU(2) Wilson 基础表示：风险不适用（无相变）}\ }$$

**⇒ `\beta$` 从 `0$` 到 `\infty$` 都在**同一相**（禁闭相），`\beta\to\infty$` 是连续极限。**

**⇒ Symanzik 展开不被相变阻断。**

**⚠️ 但这**不**等于 Symanzik 定理成立 —— 只排除了**相变**这一种阻断机制。**

---

## §3 剩下的真困难

$$\boxed{\ \Pi_a(p_0)-\Pi_{\rm cont}(p_0)=O(a^{2})\qquad(p_0\ \textbf{固定})}$$

**分叉2 的两条：**

| # | 内容 | 状态 |
|---|---|---|
**(a)** | **Symanzik：`O(a^{2})\times(\log)$** | **微扰 `[T]$`（标准）；非微扰 `[C]$`** |
**(b)** | **非微扰 `O(e^{-c/g^{2}})$** | **`[C]$`** |

**★ 现在可以补一句：**

$$\boxed{\ \textbf{相变阻断已排除（§1）}\ \Longrightarrow\ (a)\ \textbf{的障碍只剩其自身的非微扰估计}\ }$$

---

## §4 状态

| 件 | 判 |
|---|---|
**§0 检索（3 式、10 命中、工具 OK）** | **`[T]$`** |
**§1.1 SU(2)/SU(3) Wilson 无相变** | **`[T]$`（文献片段）** |
**§1.2 bulk transition 在 `N\gt4$` / adjoint** | **`[T]$`（文献片段）** |
**§1.3 SU(2) Wilson 无 bulk transition** | **`[T]$** |
**§2 风险排除** | **`[T]$`** |
**§3 (a) 的非微扰 Symanzik** | **`[C]$`** |
**§3 (b) `O(e^{-c/g^{2}})$** | **`[C]$`** |

---

## §5 更正台账（分叉3 累计 **39** 条，本轮无新增）

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{bulk transition 风险：对 SU(2) Wilson 基础表示不适用（无相变）}}$$

**⇒ 分叉2 提出的**真实风险**之一被排除。**
**⇒ 剩下的只有 Symanzik 的非微扰估计（(a)）与超幂次项（(b)）。**
**⇒ 若两者成立，`(H-rot)` 的非微扰部分平凡，`(G)` 不必要 —— 整个 GAP-1 的 UV 侧会大幅简化。**
