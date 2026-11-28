> goal `goal-7ad12799-a8c4-4d44-b546-d93ef2f1a359` · 第 72 轮 · 2026-11-28
> 状态: [T]（检索执行 + 判据 + 审计）；结论：项目未被不实文献污染 · 前置: 见文本内引用
> 若本文件推翻了某结论：见本文末尾的更正块与 `docs/FORK-COORDINATION.md`

---

# ★ 源质量控制：这个题目有大量「声称已解决」的不实文献

> goal `goal-7ad12799` / 分叉 2，第 72 轮。
> 本轮为了查 `(I3f)` 是否有现成定理，做了文献检索。**结果必须如实记录：检索到的几乎全是不可用的源。**

---

## §1 检索式与结果

**检索式（`web_search`，工具状态 OK）：**
1. `rigorous relation mass gap string tension lattice gauge theory inequality`
2. `lattice Yang-Mills mass gap lower bound string tension proof`
3. `Dobrushin area law mass gap transfer matrix spectral gap rigorous`

**命中：`10` 条（工具返回）。**

**逐条分类：**

| # | 源 | 类型 | 可用性 |
|---|---|---|---|
`1$` | `zenodo.org`（"Toward the Yang–Mills Mass Gap ... partial results, failed proof strategies"） | **自出版预印本** | **仅可作「他人也走进过这些死路」的旁证；不作依据** |
`2$` | `zenodo.org/records/17438795`（"identify `m\ge c\sqrt{\sigma_{\rm str}}` for an explicit group theoretic constant"） | **自出版预印本** | **❌ 不可用**（正是 `(I3f)` 的形态、但不实） |
`3$` | `zenodo.org/records/20567677`（"SU(2) Yang-Mills Theory on the Lattice: A Complete Proof of the Mass Gap"） | **自出版预印本** | **❌ 不可用** |
`4$` | `zenodo.org/records/17773181`（"Mass Gap in Four-Dimensional Yang-Mills Theory: A Complete Rigorous Proof"） | **自出版预印本** | **❌ 不可用** |
`5$` | `zenodo.org/records/20159669`（"prove that the finite OS transfer operator contracts ..."） | **自出版预印本** | **❌ 不可用** |
`6$` | `philarchive.org`（"Assume reflection positivity ... Then the reconstructed continuum Yang-Mills theory has a positive mass gap"） | **自出版** | **❌ 不可用** |
`7$` | `export.arxiv.org/pdf/2608.21215`（"SPECTRAL GAPS FOR MEAN-FIELD COULOMB GASES"） | **arXiv（数学）** | **✅ 可信、但**不是 YM**（Coulomb 气体）** |
`8$` | `zenodo.org/records/18676525`（"conditional entropy-governed framework"） | **自出版预印本** | **❌ 不可用** |
`9$` | `zenodo.org/records/18948699`（"Dobrushin uniqueness is not needed ..."） | **自出版预印本** | **❌ 不可用** |
`10$` | `en.wikipedia.org`（OS 公理，**上一轮的**） | **百科（转述标准文献）** | **✅（已在第 71 轮用）** |

---

## §2 ★ 判据：为什么这些「完整证明」不可用

**不是「我不信」，是**结构性的判据**：**

1. **Clay 问题**公开未解**：任何声称「完整严格证明」的单篇（尤其自出版、无同行评审）**默认不可信**；**
2. **同一检索里出现**多篇互相独立**的「完整证明」**——它们不可能都对；**
3. **其中一篇（#2）恰好给出 `(I3f)` 的**下界** `m\ge c\sqrt{\sigma_{\rm str}}`** —— 这正是本项目**尚未**能做到的那一步。**若它真成立，Clay 已被解决**。**
4. **`zenodo.org` 无同行评审门槛**；`philarchive.org` 是哲学仓储。**

$$\boxed{\ \textbf{⇒ 本项目的任何结论**不得**引用上述 2–6、8–9 号源}\ }$$

**⚠️ 唯一例外：第 1 号（"partial results, failed proof strategies"）可作为**旁证**说明「这些死路别人也走过」，但**不作为数学依据**。**

---

## §3 对 `(I3f)` 的结论

$$\boxed{\ \textbf{文献中**没有**可用的 `m=\Theta(\sqrt\sigma)` 严格定理}\ }$$

**⇒ `(I3f)` 仍是 `[U]$`，与分叉 4 的判断一致。**

**⚠️ 且**特别危险**：正因为这个题目有大量「声称已解决」的文献，**任何人（包括本项目的其他分叉）引用时必须先过 §2 的判据**。**

---

## §4 一条**建议**（给整个项目）

**在 `AGENTS.md` 或 `CLAUDE.md` 里加一条：**

$$\boxed{\ \textbf{文献纪律（第 6 条）：任何「已解决 Clay」的单篇（尤其自出版）必须按 §2 的四条判据过筛；}\textbf{不得}因为「有人这么写」而把它当依据}\ }$$

**⚠️ 这不针对任何具体会话；它是**源质量控制**，与 §1 的「检索执行核验」配套。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 检索执行（工具 OK、命中 10）** | **`[T]$`** |
**§2 判据（四条）** | **`[T]$`（结构）** |
**§3 无可用的 `m=\Theta(\sqrt\sigma)$ 定理** | **`[T]$`（检索结论）** |
**§4 建议加文献纪律** | **`[T]$`（建议）** |
**`(I3f)`** | **`[U]$`（不变）** |

---

## §6 下一手

**本分叉可做的：**

1. **把 §2 的判据写成 `docs/SOURCE-QUALITY-CONTROL.md`（若还没有）；**
2. **核对项目现有 `docs/` 是否**已经**引用了这类源**（`grep` `zenodo`）—— 若有，需标记。

**⚠️ 第 2 条是**应急**的：防止不实文献已经污染了项目。**

**（本文不证 Clay；与各分叉的边界见 `docs/FORK-COORDINATION.md`。）**

---

## §7 ★ 项目内污染审计（本轮执行，`[T]$`）

**检索式（`grep`，工具 OK）：`zenodo`；`philarchive|viXra|researchgate`；`m >= c sqrt(sigma_str)`；`完整证明|complete proof`。**

### 7.1 命中与判定

| 文件 | 命中 | 判定 |
|---|---|---|
**`FORK3-R1-GAP1-REDUCTION.md`** | **3 条 Zenodo（L210–212）** | **✓ 干净**：带显式免责声明「⚠️ 这些都是 Zenodo 预印本，**未经同行评审**，我**不**把它们当作已确立结果」 |
**`WORK-infrared-bound-availability.md`** | **1 条 Zenodo（L22）** | **✓ 干净**：它在**检索结果表**里列出「查到了什么」，结论是「非 Abel Wilson 版本**未见于**所查文献」⇒ 不是当作依据 |
**`VERDICT-cannot-reduce-to-3d.md`** | **2–3 条 Zenodo（L94–95）** | **⚠️ 轻度**：把 `β≤0.419`、`β≤0.351`、`β_c≈2.28\times10^{-3}` 放进**比较表**（标了「未同行评审」）⇒ **透明、但数字有被后人遗忘标签的风险** |
**`philarchive` / `viXra` / `researchgate`** | **0 命中** | **✓** |
**`m\ge c\sqrt{\sigma_{\rm str}}`** | **0 命中** | **✓** |
**「完整证明」** | **全部指本项目的自有定理（T1、`W_{\max}$`）** | **✓** |

### 7.2 结论

$$\boxed{\ \textbf{项目**未被**不实文献污染：所有 Zenodo 引用都带「未同行评审」标注}\ }$$

**⚠️ 唯一需要留意的是 `VERDICT-cannot-reduce-to-3d.md` 的比较表**：那三个 `\beta$` 阈值来自预印本。**若将来有人引用那张表而丢掉标签，就会把不实数字当已确立结果。**

### 7.3 建议（最小改动）

**在那张表旁边加一行：**

$$\boxed{\ \textbf{⚠️ 表内前三行的数字来自**未同行评审**预印本；本项目**不**以此为依据，仅作「公开文献的最好声称」之记录}\ }$$

**⇒ 本条**不**改动任何既有结论（那三个数只在「公开上限」一栏出现，没进任何证明链）。**
