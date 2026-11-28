# 🗂️ `clay/` —— 通往 Clay 的证明链：**只读快照**

> **本目录是 `docs/` 中「通往 Clay 证明链」的 40 个文件的**只读副本**。**
> **原件未移动、未修改。** 本目录用于：给出唯一权威的链、避免在 814 个文件中迷路、并留下一个可校验的快照。
>
> **版本**：`v1.1`（v1.0 = 18:20:07；v1.1 重同步了 8 个被上游改动的文件）
> **快照时间**：`2026-11-28 18:22:34`
> **文件数**：40（参与哈希）+ 本文件 + 2 个哈希文件
> **聚合哈希**（SHA256 of 排序后的 `relpath:sha256` 清单，**排除本文件以免自指**）：`271f6119170e591b8648783ceda24893d8eb4e8ef424472ec74d7ab6a11469c1`
> 逐文件哈希：`clay/_HASHES.csv`、`clay/_AGGREGATE-SHA256.txt`

### 版本历史

| 版本 | 时间 | 变更 |
|---|---|---|
`v1.0` | `18:20:07` | 首次快照（40 文件，聚合 `8e7f5571…`） |
`v1.1` | `18:22:34` | **上游 8 个文件被分叉更新，已重同步**：`FORK2-CLEAN-STATE`、`FORK2-FINAL-STATE-R67`、`FORK2-FINAL-TECHNICAL-SUMMARY`、`FORK3-CONSOLIDATED-STATE`、`PROOF-C-INFINITY-EXACT`、`REDUCTION-TO-ONE-VARIABLE`、`COMPLETE-DICHOTOMY`、`THEOREM-MODEL-CLASS-CLOSURE`（**后者 16.6 KB → 24.6 KB，新增 §3bis**）；聚合哈希 → `271f6119…`（`INDEX-CANONICAL.md` 追加 §3bis 后） |

---

## ⚠️ 三条必读警告

1. **原件是**活的**。** 写这份快照时，分叉3/4 正在活跃写入（`FORK3-CONSOLIDATED-STATE.md`、`THEOREM-MODEL-CLASS-CLOSURE.md`、`FORK4-R14`、`FORK4-R19` 都在快照过程中变过）。**本目录是**时间点快照**，不是永久真相。**需要最新版时按 §7 重跑同步。**
2. **本目录只读。** 不要在这里编辑 —— 要改去 `docs/` 改原件，然后重跑同步。
3. **本目录不含**死路台账、lab 记录、撤回历史 —— 那些在 `docs/`，见 `INDEX-CANONICAL.md` §3。

---

## §1 链（一张图）

$$\boxed{\ \textbf{Clay}(G)\ \Longleftarrow\ \underbrace{(H\text{-UV})}_{\textbf{UV},\ [U]}\ \wedge\ \underbrace{(I3f)}_{\textbf{IR},\ [U]}\qquad\forall G\ }$$

**九步装配（S1–S9）全 `[T]`；两输入皆 `[U]`。⇒ Clay 未证。**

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

## §2 输入 A：`(H-UV)`（UV）

$$\textbf{(H-UV)}:\quad \sup_a|c_{\rm art}(a)|\lt\infty$$

**等价表述：`\forall R\in O(4):\ \sup_a|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)|\to0`。**

| 已知部分 | 内容 | 来源 | 判 |
|---|---|---|---|
**定理 A** | 一致界 + 子列收敛 + OS2/OS3/平移/`H_4` 封闭 | `01-uv-gap1/FORK3-CONSOLIDATED-STATE.md` §1 | **`[T]`（无条件）** |
**定理 B** | `(H\text{-rot})` 以速率 `a^2` 成立 | 同上 §2 | **`[T]`（给定非微扰部分）** |
**`c_{\rm art}^{(0)}=-\tfrac1{12}`** | 树级系数量值（纯几何，与动力学无关） | 同上 §0 #9（R22 修正 `+1\to-1/12`） | **`[T]`** |
**`C_\infty=\tfrac14-\tfrac1{\pi^2}`** | 自由传播子的 `a^2` artifact 速率**精确常数** | `01-uv-gap1/PROOF-C-INFINITY-EXACT.md`（分叉2 R89，初等 2 引理） + `01-uv-gap1/FORK3-R45-THEOREM-COMPLETE.md`（分叉3 R45，`\arcsin` 凸性）**两路独立** | **`[T]`** |
**单圈不阻碍** | `c_4=O(a^4)` ⇒ `a^2\Delta c_{\rm dyn}=O(a^6)\to0` | `01-uv-gap1/FORK3-R38` … `R45` 系列（R26 起步） | **`[T]`** |
**log-running 已证** | 对任何 `\kappa`，`a^2c_{\rm art}\to0` | `FORK3-R12` 定理 19（见 `FORK3-CONSOLIDATED-STATE.md`） | **`[T]`** |
**剩余缺口** | **排除 `c_{\rm art}` 的幂律型非微扰增强** | — | **`[U]` ← 这就是 `(H-UV)` 本身** |

**⚠️ 范围**：`(H\text{-rot})` 的充分条件已被减弱为 `a^2c_{\rm art}(a)\to0`（见 `00-chain/CHAIN-UPDATE-AND-CANDIDATE-CLOSURE.md` §1）。**`C_\infty` 属 `(I1)`，与 `(I3f)` 无关**（`02-ir-gap2/FORK4-R44-ALIGN-WITH-CINF.md`）。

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

| 检查 | 方法 | 结果 |
|---|---|---|
**① 存在性** | 逐文件 `Test-Path` | **40/40 存在** |
**② 字节一致** | 逐文件 SHA256（`clay/` vs `docs/`） | **40/40 一致**（快照时刻） |
**③ 聚合哈希** | 排序 `relpath:sha256` 后取 SHA256 | **`8e7f5571…c62aeb`** |
**④ 依赖闭合** | 链上 10 个必需源逐个核 | **10/10 在 `clay/` 中** |
**⑤ 漏项补入** | 从 `FORK2-CLEAN-STATE`/`INTEGRATED-CHAIN` 的反向引用抽出 | **补入 4 个**：`FIFTH-MECHANISM-ENUMERATION`、`ESCAPE-CONDITION-EXACT`、`CHAIN-UPDATE-AND-CANDIDATE-CLOSURE`、`FORK4-R5-SHARP-FORM-RHO-T` |
**⑥ 活文件检测** | 复制过程中逐轮比对 | **发现 4 个文件在快照中变动，已重同步 3 轮至稳定（0 moving）** |

**⚠️ 未做的检查**：**内容一致性**（40 个文件之间的交叉引用、状态标签是否互相矛盾）—— 这需要逐份读，本快照只做了「字节级 + 依赖闭合」。**建议下一步做。**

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

**`clay/` 是这条链的**可校验只读快照**：40 个文件、聚合哈希已记录、依赖闭合已核。**

$$\boxed{\ \textbf{链已闭合成两条 } [U]\ \textbf{输入};\quad \textbf{其余全 } [T];\quad \textbf{Clay 未证}\ }$$
