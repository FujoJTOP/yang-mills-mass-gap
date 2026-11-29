# 📇 索引：这份语料怎么读（唯一入口）

> **本文件是 814 个 `docs/*.md`（4.2 MB / 55,697 行）的唯一入口。**
> 机器扫描表：`docs/INDEX-ALL-DOCS.tsv`（814 行）、`docs/INDEX-BY-GOAL.txt`（按 goal 分组）。
> **⚠️ 规则：任何新轮次开始前，先读本文件 §1–§4；不要直接 `ls docs/`。**

---

## §0 为什么需要这个文件（实测问题）

| 问题 | 数 |
|---|---|
**文件总数** | **814 个 `.md`，55,697 行，4.2 MB** |
**无 `goal-*` 标记** | **621 个（76%）⇒ 无法归属** |
**含「撤回/RETRACT」** | **145 个** |
**含「更正/CORRECTION」** | **174 个** |
**`ROUND*.md`** | **486 个** |
**`ROUND` 编号跨 session 冲突** | **是（例：`ROUND343` 有两个不同文件）** |

**⇒ 语料已到「不可按文件名导航」的规模。本文件给出**唯一权威路径**。**

---

## §1 当前真相（三行，无需读别的）

$$\boxed{\ \textbf{Clay}(G)\ \Longleftarrow\ \underbrace{(H\text{-UV})}_{\text{UV},\ [U]}\ \wedge\ \underbrace{(I3f)}_{\text{IR},\ [U]}\qquad\forall G\ }$$

- **(H-UV)**: `sup_a|c_art(a)| < ∞`（等价：`(H-rot)` 的非微扰部分）
- **(I3f)**: `m_lattice/√σ_lattice → C'(G) ∈ (0,∞)`
- **九步装配全 `[T]`；两输入皆 `[U]`。Clay 未证。**

---

## §2 按主题的**权威文件**表

### 2.1 链与框架（读这三份就够）

| 主题 | **权威文件** | 状态 |
|---|---|---|
两输入条件定理、九步装配 | **`FORK2-CLEAN-STATE.md`**（分叉2 第 67 轮） | `[T]` |
链的整合、三缺口独立性 | `INTEGRATED-CHAIN-THREE-GAPS.md` | `[T]` |
隙⟺聚类的严格归约（定理 A + B′） | **`NOTE-gap-clustering-reduction.md`** | `[T]` |
分叉2 全量技术总结 | `FORK2-FINAL-TECHNICAL-SUMMARY.md`（53 轮） | 参考 |

### 2.2 GAP-1（UV，分叉3）

| 内容 | **权威文件** |
|---|---|
**`C_∞ = 1/4 − 1/π²` 完整证明** | **`PROOF-C-INFINITY-EXACT.md`**（分叉2 第 89 轮）**★ 另见 `FORK3-R45-THEOREM-COMPLETE.md`（独立第二证明）** |
GAP-1 分解（定理 A/B + `(H-UV)`） | `FORK3-CONSOLIDATED-STATE.md` |
UV 交付物 | `FORK3-DELIVERABLE-UV-COMPACTNESS.md` |

### 2.3 GAP-2（IR，分叉4）

| 内容 | **权威文件** |
|---|---|
**(I3f) 的 14 条 `[T]` 引理 + 六等价形式** | **`FORK4-R19-FINAL-CONSOLIDATED-STATE.md`** |
最小引理清单 | `FORK4-R14-MINIMAL-LEMMA-LIST.md` |
`C_∞` 与 `(I3f)` 无关的裁定 | `FORK4-R44-ALIGN-WITH-CINF.md` |

### 2.4 `G`-推广（任意紧单群，主对话）

| 内容 | **权威文件** |
|---|---|
**`W_max(jm)` / `V_G` 顶部谱权威表（`eigsh`）** | **`ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md`** |
Bogomolny/`ρ(G)` 与 `c_d(G)` 推广 | `ROUND345-GENERALIZATION-Bogomolny.md` |
`E₈` 唯一性 + 链的群均匀性 | `ROUND346-GENERALIZATION-E8-UNIQUE.md` |
`b₁/(2b₀²)=51/121` + 9 环节审计 | `ROUND347-GENERALIZATION-AUDIT-BETA-AND-E8-CORRECTION.md` |
`(H2)` 推广 `s_n=n²−1` + 收口 | `ROUND348-GENERALIZATION-CLOSURE.md` |

### 2.5 分叉1（**已封存**）

| 内容 | **权威文件** |
|---|---|
**封存的修正后答案** | **`FORK1-CORRECTED-ARCHIVE-v1.md`** ⛔ 不得编辑 |
检查报告（4 处问题） | `CHECK-FORK1-WORK.md` |

**⚠️ 引用分叉1 时：只引 `FORK1-CORRECTED-ARCHIVE-v1.md` §1 的 `[T]` 部分；其 `ROUND339`–`ROUND361` 的 `m_phys` 方向结论**一律不得引用**。**

### 2.6 数值/工具层

| 内容 | 文件 |
|---|---|
`S₄`-降维工具（`striv`/`dump`） | `tools/ymstriv/README.md` |
导出/`eigsh` 脚本 | `research/unconditional/w7/_eigsh_fromdump.py`、`_eigsh_big.py`、`_degcheck.py` |

---

## §3 ⚠️ 撤回台账（**必读**——这些结论已死，不得引用）

| # | 已撤回的结论 | 撤回依据 | 日期 |
|---|---|---|---|
`1$` | `jm=1$` 精确式 `ma=(9/8)\beta_s-\ln u$` | `ROUND326-CORRECTION-jm1-formula.md`、`ROUND327`（结构上不可能：`K=t_1$` 被 `\Sigma m=0$` 禁） | 11-28 |
`2$` | `V_G$` 顶部简并度 `d=1$` | `ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md`（`eigsh$`：实为 `d=2$`） | 11-28 |
`3$` | `\lambda_1 = 4.795870 / 5.018744 / \ldots$` | 同上（正确：`4.8000000000 / 5.0311184047 / \ldots$`） | 11-28 |
`4$` | `ROUND324$` 的 gap「欠收敛、应为 `0.6$`」 | `ROUND341-SELF-CORRECTION-lambda1.md`（`ROUND324$` 的 `\approx0.06$` 本来是对的） | 11-28 |
`5$` | 「`E_8$` 存在非 RG 的 `(I3f)$` 候选路线」 | `ROUND347`（那是**过滤器**失效，不是物理新路） | 11-28 |
`6$` | 「`c_{\rm req}\notin\mathcal C$」字面命题 | `ROUND345`（见证 `n=3,k=11h^\vee$`）；真实障碍是 `\rho<1$` | 11-28 |
`7$` | `b_1/(2b_0^2) = 4.485$` | 正确 `51/121 = 0.4214876033$`（`ROUND347$` 精确算） | 11-28 |
`8$` | `c_{\rm art}^{(0)} = +1$` | `FORK3-R22$`（正确 `-1/12$`） | 11-28 |
`9$` | 分叉1 的 `m_{\rm phys}\to0$` **与** `m_{\rm phys}\to\infty$` | `FORK1-CORRECTED-ARCHIVE-v1.md`（**两条都不成立**，方向 `[U]$`） | 11-28 |
`10$` | `FORK3-R40$`「完整 `[T]$」 | `FORK3-R43$` 撤回，`FORK3-R45$` 重新闭合（`\arcsin$` 凸性） | 11-28 |
`11$` | 「MK 能关 GAP-2」 | `ROUND340-RemainingChannel-ExactForm.md`（MK 保持 `V$` ⇒ `\Delta$` 不变） | 11-28 |
`12$` | 「20+ 轮以来的各向同性数据 = 连续极限证据」 | `ROUND341-CORRECTION-CONTINUUM-TRAJECTORY.md`（正确连续轨迹**不是**各向同性线） | 11-28 |

`13$` | **`\lambda_2(T)\le1-c$**（常数 `c$`）| `FORK4-R114`：与 `m=\Theta(a)\to0$` 矛盾（**D2**）；正确形式 `\lambda_2\le1-c\,a$` | 11-28 |
`14$` | 尺度/动量分解 `T-P_\Omega=\sum_jR_j$` | `FORK4-R128`：二进壳是正交投影 ⇒ `\|\sum_jR_j\|=\|R_0\|=\lambda_2$` **恒等**，无中间步骤 | 11-28 |
`15$` | `\partial_{\beta_t}m=2(\langle C\rangle_1-\langle C\rangle_2)$` | `FORK4-R154`：`\partial_{\beta_t}K$` 是 **Hadamard 积**（数值 `3.8e-5` vs `6.8e5`）⇒ 无此恒等式 | 11-28 |
`16$` | `\partial_{\beta_s}m=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)$`（符号）| `FORK4-R154`：数值符号相反 | 11-28 |
`17$` | `m=-\ln t_{1/2}+2\int_0^\beta(\ldots)$` 积分表示 | `FORK4-R154`：依赖 #16 | 11-28 |
`18$` | 局域 SoS 是独立工具 | `FORK4-R132`：`\beta_t=0$` 的 telescoping 常数平凡；一般情形**与谱隙等价** | 11-28 |
`19$` | `\beta_s\to\infty$` 时 `m\to-\ln t_{1/2}$` | `FORK4-R135`：可精确对角化的 `2\times2$` `Z_2$` 模型否证（差 `0.42/0.26/0.037$`）| 11-28 |
`20$` | `m_\infty\propto\beta_t/L^2$`（SU(2) 软模）| `FORK4-R159`：**归一化错误**；正确 `\propto L^{d-2}$` | 11-28 |
`21$` | 「`m_\infty$` 必须 `L$`-依赖（否则违反 D2）」| `FORK4-R155`：D2 针对 `\beta\to\infty$`，`m_\infty(\beta)\to0$` 已相容 | 11-28 |
`22$` | 「体积墙」（R139）| `FORK4-R141`：`L_x=2$` 序列陡降主要是**长宽比**伪影 | 11-28 |
`23$` | 「指数随 `L$` 增长」| `FORK4-R148`：速率 `7.50/8.55/8.31/10.82$` **非单调** | 11-28 |
`24$` | `\kappa=4d$`（一切归到瓶颈指数）| `FORK4-R162`：`\Phi$` 是 `\pi$`-加权且为 `O(1)$`；此前 `e^{-8.5\beta}$` 是 `P(l,m)$` 漏 `1/\pi(l)$` 的 **bug** | 11-28 |
`25$` | Cheeger 给 `(I3f)$` 的下界 | `FORK4-R163`：扫描只给**上界**；下界需精确最小割（NP-hard）| 11-28 |
`26$` | 「16 vs 2.69 是障碍」（指数比 5.94）| `FORK4-R160`：**范畴错误** —— `4d$` 是格点能量、`2.69$` 是单圈 RGE 系数 | 11-28 |
`27$` | 分数化指数 | `FORK4-R161`：`K$` 严格正 ⇒ `\log K^p/p$` **递增**（`4.20\to6.68$`）⇒ 超可加 | 11-28 |
`28$` | `m_\infty\propto\beta_t/L^2$` 的 SU(2) 版本 | `FORK4-R159`（同 #20）| 11-28 |
`29$` | 单位点 WHT 模可作主导模 | `FORK4-R149`：奇偶选择定则 ⇒ 奇权系数**精确为 0** | 11-28 |
`30$` | `K\|_{\rm flat}$` 在 `Z_2$` 上是 `(Z_2)^V$` 卷积 | `FORK4-R146`：拓扑 `2$` 使它是 `2^{V+1}$` 维上的更大算子 | 11-28 |
`31$` | 「`m_\infty$` 是 SU(2) 的 `L$`-一致下界」| `FORK4-R156`：依赖未验证的 holonomy-模空间识别；降级 `[C]$` | 11-28 |

**⇒ 分叉4 净可靠资产（50 轮后）：** `m(0,\beta_t)=-\ln t_{1/2}(\beta_t)$`（R116，仅 `\beta_s=0$` 切片）、`m$` 关于 `\beta_s$` 单调不增（R136，2020 次数值）、`m_\infty=\text{gap}(K|_{\rm flat})$` 与 `|{\rm flat}|=2^{V+1}$`（R144，`Z_2$`）、WHT 闭式（R147，`L_x\ge3$`）、融合规则与闭式两级解（R125）、尺度分解恒等（R128）、局域 SoS⇒面积律（R129）、`\langle C\rangle_1=0$`（R153）。

**⇒ `(I3f)$ 状态：**`[U]$`**。50 轮内 8 条路线全部关闭（正性/凸性/谱/Perron、RG、Hilbert 射影、瓶颈、Cheeger），每条原因均已定位。**

---

---

## §4 ⚠️ `ROUND` 编号冲突（**致命，必读**）

**486 个 `ROUND*.md` 来自**多个 session**，全部沿用 `ROUND` 前缀且编号**互不协调**。已确认重复：`ROUND31–44` 中多个编号各有 2 个文件。**

**典型：**
- **`ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md`** ← 主对话（`V_G` 谱）
- **`ROUND343-PHYS-MASS-VANISHES.md`** ← 分叉1（`goal-a3fca033`）

**⇒ `ROUND` 编号**不能**用作时间或身份标识。**
**⇒ 引用时必须**连文件名全称**，不能只写「第 N 轮」。**

**唯一可靠的归属方式：**
1. **文件内的 `goal-XXXXXXXX` 标记**（但 76% 没有）；
2. **`FORK-COORDINATION.md` 的追加记录**（有 goal 归属）；
3. **文件 mtime**（`docs/INDEX-ALL-DOCS.tsv` 有）。

---

## §5 新读者路径（按此顺序，约 1 小时）

1. **`FORK2-CLEAN-STATE.md` §1**（链是什么，5 分钟）
2. **`NOTE-gap-clustering-reduction.md` §2–§4**（为什么隙 = 聚类，20 分钟）
3. **`FORK4-R14-MINIMAL-LEMMA-LIST.md`**（IR 侧的 14 条引理，15 分钟）
4. **`FORK3-CONSOLIDATED-STATE.md` §1–§2**（UV 侧的定理 A/B，15 分钟）
5. **`PROOF-C-INFINITY-EXACT.md`**（一个完整可读的精确证明，例子，10 分钟）
6. **本文件 §3 撤回台账**（避免踩错，5 分钟）

**⇒ 之后按需进各 fork 的 `*CONSOLIDATED*`。**

---

## §6 文件状态约定（**新建文件必须遵守**）

**每个新 `docs/*.md` 的开头必须有：**

```markdown
> goal `<goal-id>` · 第 N 轮 · 日期
> 状态: [T] / [C] / [U] · 前置: <依赖的文件>
> 若本文件推翻了某结论，必须写: **撤回** `<文件名>` 的 `<结论>`，依据 §X
```

**⇒ 这条是为了让**下一个读者**不必重读 55,697 行。**

**（已有 76% 的文件不满足——这是历史欠账，不强制回填，但**新文件**必须遵守。）**

---

## §7 本文件的维护

| 触发 | 动作 |
|---|---|
**任一 `[T]`↔`[U]` 等级变化** | 更新 §2 权威表 |
**任一结论被撤回** | 追加到 §3 |
**新的 goal 或分叉** | 更新 §2 分组 |
**`docs/*.md` 增加 >20 个** | 重跑 `research/unconditional/w7/_build_index.py` 刷新 TSV |

---

## §3bis ⚠️ 第 6 条的**更新版**（2026-11-28 18:22，来自分叉2 第 112–113 轮）

**§3 第 6 条写的是「`c_req ∉ C` 字面命题被 `ROUND345` 更正；真实障碍是 `ρ<1`」。**

**分叉2 已在 `THEOREM-MODEL-CLASS-CLOSURE.md` §3bis 给出**更强、更简单、k-free** 的表述，并**核对过本文件 §3 第 6 条**（其 §109 逐字复算 `2·3·π²/22 = 6π²/22 = 2.691710291206 = c_req` 逐位相同）：**

$$\boxed{\ \mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)\qquad(\textbf{k-free})\ }$$

$$\boxed{\ |Q|\ge1:\ c_d=S/\beta_W\ge2\pi^2\ (\textbf{Bogomolny});\qquad Q=0:\ c_d=0\ }$$

$$\boxed{\ c_{\rm req}=2.691710291206\ \lt\ 2\pi^2=19.7392088022\ \Longrightarrow\ c_{\rm req}\notin\mathcal C_{\rm phys}\ }$$

**⇒ 结论不变（`c_req ∉ C`），但表述升级。** 引用时请用 §3bis 的 `\mathcal C_{\rm phys}` 写法。**

**（`\rho(G)=3\dim f/(22h^\vee)` 是主对话在 `\beta=2\dim f/g^2` 约定下的等价写法；两者对 `SU(2)` 一致。）**

---

## §1bis ⚠️ **`v2.0` 更新：UV 侧的状态（第 77–78 轮 + `S1`/`S2`）**

**§1 写「两输入皆 `[U]`」仍然成立，但 UV 侧的**形态**已大改：**

$$\boxed{\ \textbf{UV 的三条 }[U]\ (\text{7.1}/\text{7.2}/\text{7.3})\ \longrightarrow\ \textbf{一条}\ (7.1):\quad a^{2}c_{\rm dyn}(a)\to0\ }$$

**依据：`FORK3-R65-BOUNDARY.md`（第 77 轮 `[T]`）—— 7.2 与 7.3 由 `(C2)` 蕴含。**

**7.1 的失败模式已被穷举到**唯一**（`FORK3-R66-71-EXCLUDED.md`，第 78 轮 `[T]`）：**

$$a^{2}c_{\rm dyn}=\underbrace{a^{2}}_{[T]}+\underbrace{a^{2}O(g^{2})}_{\to0,\ \forall\kappa}+\underbrace{a^{2}c_{\rm non\text{-}pert}}_{\textbf{唯一残余}}$$

**四个已知非微扰源（瞬子 / renormalon / tadpole / 均匀 twist）全部 `\to0$ `[T]`；唯一可能的失败模式 = `\dim4$` 非微扰混合，**已被定理 9 排除**（`H_4$`-不变 `\dim4$` 规范不变算符只有 `\mathrm{tr}F^{2}\propto\delta$ ⇒ 无 `O(4)$`-破坏通道）。**

$$\boxed{\ \Longrightarrow\quad \textbf{残余只剩：全阶渐近级数的一致性控制（Balaban 型）}\quad \textbf{`[U]`}\ }$$

**⚠️ 诚实引文（分叉3 R66 逐字）：「这是**排除**，不是**证明**：全阶渐近级数的控制仍未做」。**

### 两条 `[T]` 辅助结果（新）

**① 自由理论 `c_{\rm art}$` 的**精确双边界**（`S1-FREE-THEORY-EXACT-BOUNDS.md`，第 125 轮）：**

$$\boxed{\ c_{\rm art}(a,p)\in[0.723087055483205,\ 1]\quad\forall a\gt0,\ \forall p\in{\rm BZ};\qquad \sup_a|c_{\rm art}|=1\ }$$

**关键：`c_{\rm art}$` 只依赖 `q=ap$` ⇒ `a$`-无关 ⇒ 纯运动学。⇒ 剩余被压成「圈系数 `c_n$` 是否有界」。**

**② `(H-UV)_2$` **严禁**用作输入**（`S2-HUV2-STRICTLY-STRONGER.md`，第 124 轮）：

$$(H\text{-UV})_2:\ \sup_{a,p}\|G^{\rm full}_a(p)\|\lt\infty\quad\textbf{严格强于}\ (H\text{-UV})_1\ \textbf{—— 含质量隙}$$

**反例（`[T]`）：自由无质量场 `c_{\rm art}\to+1$（⇒ `(H-UV)_1$` 成立）但 `G(0)=+\infty$（⇒ `(H-UV)_2$` 失败）。**

$$\boxed{\ \textbf{⇒ 链上必须只用 }(H-UV)_1;\quad \textbf{用 }(H-UV)_2\ \textbf{会使 }(C2)\ \textbf{循环}\ }$$

**⇒ 这也更正了分叉3 曾声称的「三种形式互相可推」—— `(H-UV)_2$` 那一条不成立。**

**详见 `clay/01-uv-gap1/`（v2.0 扩到 23 份）与 `clay/MANIFEST.md` §2.0 / §2.0bis。**

---

## §8 ⚠️ 分叉4 第 174–203 轮（隔离解除后）的净资产与撤回台账

> 2026-11-28 · goal `goal-ae804fcc` · 隔离由用户解除后，分叉4 触碰了 `(H-UV)`

### 8.1 【`[T]` 新资产，可引用】

| # | 陈述 | 文件 | 数值/验证 |
|---|---|---|---|
**1** | **`m(0,\beta_t)=3/(2\beta_t)+O(\beta_t^{-2})`** | `FORK4-R189` | `m\cdot\beta\to1.5$`，`\beta=512$` 给 `1.5014655548$` |
**2** | **Casimir 标度**：`\lambda_j/\lambda_0=1-2j(j+1)/\beta_t+O(\beta_t^{-2})$` | `FORK4-R198` | `j=\tfrac12,1,\tfrac32$` 给 `1.5,\ 4,\ 7.5$` |
**3** | **`c_{\rm req}=3\pi^2/11$`（精确）** | `FORK4-R190` | `1/(8b_0)=3\pi^2/11=2.691710291206$` |
**4** | **`(I3f)\ \Longleftrightarrow\ m_{\rm phys}\propto\Lambda$** | `FORK4-R190` | `a\sim(1/\Lambda)e^{-3\pi^2\beta/11}$` |
**5** | **核心靶 `m\ge ca\ \Longleftrightarrow\ m_{\rm phys}\ge c$** | `FORK4-R200` | 1 行等价 |
**6** | **核心靶失败 `\Longleftrightarrow$` 存在指数压制机制** | `FORK4-R200` | 5 情形表 |
**7** | **`\Sigma$` 沿纯规范方向二阶平坦 ⇒ 不平坦方向的零模** | `FORK4-R194` | `\Sigma=\Sigma_{\max}-\tfrac12F^2$` |
**8** | **`K_{\rm overlap}$` 是精确转移矩阵的大 `\beta$` 鞍点** | `FORK4-R199` | `K_{\rm exact}=K_{\rm overlap}(1+O(1/\beta))$` |
**9** | **瞬子贡献 `\sim a^{22/3}$`（比 `a$` 小 `19/3$` 个幂）** | `FORK4-R201` | `2\pi^2/(3\pi^2/11)=22/3$` |
**10** | **`(H-UV)_1$` 的假设是 `\beta\ge\beta_0$`（非循环）** | `FORK4-R182` | 二次来源 |
**11** | **R9 的 Theorem 15 独立核验通过** | `FORK4-R186` | `A(2a)/A(a)\to4.000$`、`c_{\rm art}\to1.000$` |

### 8.2 【撤回 —— 不得再引用】

| # | 已撤结论 | 撤回文件 | 原因 |
|---|---|---|---|
**R1** | **`\kappa=12\lvert c_4\rvert$`** | `FORK4-R180` | **`c_4$` 对应 `dim-8$` 算符、不进 `c_{\rm art}$`；正确是 `\kappa=\lvert c_2\rvert$`** |
**R2** | **R136：`m$` 关于 `\beta_s$` 单调不增** | `FORK4-R191` | **二阶微扰给 `\delta^2m\gt0$`（`\lambda_1$` 上推、`\lambda_2$` 下压）；截断无关** |
**R3** | **R189 §4：`m(\beta,\beta)\le m(0,\beta)$** | `FORK4-R191` | **依赖 R2，已撤** |
**R4** | **`m=-\ln\lambda_2(T)$` 是物理质量** | `FORK4-R196` | **它是**全谱隙**，含规范模；物理质量须在单态扇区** |
**R5** | **R125 的两级解可代表理论** | `FORK4-R192` | **`\{0,\tfrac12\}$` 截断里 `D^{1/2}$` 纯非对角 ⇒ `\Sigma$` 只连接 `n=0\leftrightarrow n=4$`** |
**R6** | **R202 的「`\lambda_2(2a)=\lambda_2(a)^2$」是新结果** | —— | **同义反复（由 `m=m_{\rm phys}a$` 定义直接得），无新内容** |
**R7** | **R174 的「`\delta_1=-12c_4$」** | `FORK4-R180` | **同上，正确是 `\delta_1=g^2c_2$`** |
**R8** | **`FORK4M-R217` §2 / `R219` §1 的 3D 数值**（`m=0.5447`、`0.3886`、`m~e^{-4β}` 的量级） | `FORK4M-R223` | **稠密码的时间型 plaquette 漏了一个 `V(x,y)`；修正后 `2×2` 是 `8.239×10^{-2}`（梯子与稠密交叉验证到 `1.78×10^{-16}`）。标度律 `m~e^{-4β}` 由 `R224` 恢复。** |
**R9** | **`FORK4M-R220` §1/§2 的 4D 数值**（`m_Ising`、`m/√τ`） | `FORK4M-R227` | **（a）键去重失效（追加 `(i,j)` 而非排序对）；（b）`τ` 取自 `2^4` 环面而 `m` 取自 `2^3` 层 —— 几何混用。修正后（同一 `2^3` 层算子）`m/√τ = 18.72, 5.470, 0.4287, 0.02113` ⇒ **结论不变**（`→0`）。** |
**R10** | **把 §9 的 `C_P` 当成 `1/Δ(T)`** | `FORK4M-R197`、`R198` | **§9 的 `C_P=1/4`（`Z_2`）是**单链鞅/张化**常数，对 `L` 与 `β` 都一致；它与 `1/Δ(T)=1/(1-e^{-m})`（随 `β` 跨数量级变）**不是同一个对象**。`β_s=0` 时单链常数精确为 `1/2`（取 `E=⟨f,Lf⟩/2`）或 `1/4`（取 `E=⟨f,Lf⟩`）—— 只是归一化约定，**不矛盾**。** |
**R11** | **`FORK4M-R229`/`R230`/`R231` 的「解析排除」论证方向**（用固定 `L` 的 `m ≤ L_min σ` 推 `m/√σ → 0`） | `FORK4M-R232` | **极限次序错：`(I3f)` 是 `lim_{a→0}lim_{L→∞}`（先 `L→∞`），而 `Lσ → ∞` ⇒ 该不等式在热力学极限下**无信息**。**结论**「2D `Z₂` 不在类里」保留，但原因是 `m/√σ → ∞`（弦能广延），**不是** `→0`；3D 的解析证明**失效**，回到 `[C]`。 |
**R12** | **`FORK4M-R225`/`R226`/`R228`/`R234`/`R235` 的全部 3D `2×3` 数值与基于它们的结论**（「`m/(2σ)` 单调降到 0」、「强耦合趋弦、弱耦合趋 glueball」、切片独立性、比值单调降） | `FORK4M-R245` | **`L_x=2` 的梯子把 `(xt)` 项写成 `(a₀+a₁)v₀v₁`（对称），正确是 `a₀v₁v₀+a₁v₀v₁`（行指标 `v_{x+1}`、列指标 `v_x`，**非对称**）；`L_y=2` 时同迹（巧合），`L_y≥3` 时分歧。修正值：`m(2×3)=0.3732`（旧 `0.0500` 错）⇒ `m/(2σ)` 从 `0.151` **升到** `0.685`（**趋近弦**，非 glueball）⇒ **结论反转**。`2×2` 的单点值 `0.082391` 保留（被稠密验证）。 |

### 8.3 【结构性诊断（`[T]` 级，不得用作正面进展）】

**`[T]` 本会话第 1–203 轮用过的**全部**工具类在**微扰区**工作，而 `(I3f)$` 住在**非微扰区**：**

| 工具类 | 给出的尺度 | 与靶的关系 |
|---|---|---|
**谱 / 正性 / Cheeger** | `O(1)$`（截断） | **不对** |
**`\beta$`-展开 / Casimir** | `O(1/\beta)$` | **不对** |
**局部势（`\Sigma$`）** | 多项式 | **不对** |
**瞬子** | `a^{22/3}$` | **不对** |
**RG / 维度嬗变** | **`a$`** | **对** —— 但本会话**从未**在非微扰层面实现 |

**`[T]` ⇒ `(I3f)$` 的机制**必须**是维度嬗变；这是第 201 轮的唯一正面结论。**

---

## §9 ✅ 分叉4-P（第 104–118 轮）：**`L`-一致 Poincaré 不等式已证**（`[T]`）

> goal「分叉4-P」· 2026-11-28 · 交付：`FORK4P-R204`–`R214`

### 9.1 【`[T]` 定理】

$$\boxed{\ \mathrm{Var}_\pi(f)\ \le\ C_P\,E(f,f)\qquad\forall f,\ \forall L,\ \forall\beta\ }$$

**`Z_2$`：`C_P=1/4$`（`L$`-与 `\beta$`-**都**一致）。**
**`SU(2)$`：`C_P=c(\beta_s)\lt\infty$`（**只依赖单链** ⇒ 与 `L$`-无关）。**

### 9.2 【`[T]` 证明：鞅/张化五步】（`FORK4P-R207`）

1. **鞅方差分解** `\mathrm{Var}(f)=\sum_\ell\langle(\mathbb E[f|\mathcal F_\ell]-\mathbb E[f|\mathcal F_{\ell-1}])^2\rangle$`；
2. **增量零均值**；
3. **单坐标条件 Poincaré**（`Z_2$`：`c=1/4$`，`\mathrm{Var}/E=p(1-p)$`）；
4. **条件期望 `L^\infty$`-压缩且与翻转交换** ⇒ `\mathbb E[(\nabla_\ell g_\ell)^2]\le\mathbb E[(\nabla_\ell f)^2]$`；
5. **求和。**

### 9.3 【`[T]` `SU(2)$` 的常数（定量）】

| 区间 | 值 | 文件 |
|---|---|---|
`\beta_s=0$` | `c=4/3$`（精确 `=1/C_2(\tfrac12)$`） | `FORK4P-R210` |
`\beta_s$` 小 | `c=\frac43-\frac{16}{45}\beta^2+O(\beta^4)$`（`\lambda_1=\frac34+\frac{\beta^2}{5}$`，`\lambda_1'(0)=0$` 由 Peter–Weyl） | `FORK4P-R213` |
`\beta_s\ge8/3$` | `c\lesssim2/\beta_s\le3/4$`（局部 Brascamp–Lieb） | `FORK4P-R212` |
中间 | `[U]`（数值单调，不影响目标） | —— |

### 9.4 【12 类排除自查】

**逐条核：微扰 ✗、逐点/正性 ✗、线性泛函 ✗、**谱评价 ✗**（不解特征方程）、公理化 ✗、块化 ✗、拓扑 ✗、对偶 ✗、组合 ✗、遍历 ✗、信息论 ✗、SoS ✗。**

**⇒ 属**新方法**（鞅/张化），不落入任一排除类。**

### 9.5 【`[T]` 一个必须登记的等价性问题】（`FORK4P-R209` §3）

**该 Poincaré 常数是**单时间片 Glauber 动力学**的隙，**不是** 4D 转移矩阵的质量隙。**

**⇒ 本节定理**不**给出 Clay；`Poincaré ⟺ (C2)` 的等价**未被证明**。**

---

## §10 分叉5（第 1–4 轮）：**精确转移矩阵 vs 重叠截断**

> goal `goal-ccf82ca9` · 2026-11-28 · 交付：`FORK5-R1`–`R4`

### 10.1 【`[T]` 撤回】重叠截断的斜率是**伪值**

**`T=M_fKM_f$` 的 `K_{\rm overlap}=\prod_\ell e^{\beta_tc_\ell}$` 只保留**同链**的时间耦合。**

**精确 `K` 含 `x\ne x'$` 的空间耦合（`P_{0i}$` 里的 `U_0(x+\hat i)$`）。**

**⇒ 重叠截断把 `Z_2$` 的斜率从 `-3.3$` 放大到 `-8$`（`2.4$` 倍）。**

### 10.2 【`[T]` 精确 `Z_2$` 2+1D Wilson 的相结构】

| 相 | `\beta$` | 隙的 `V$`-依赖 |
|---|---|---|
**禁闭** | `\beta\lt0.76$` | **`V$`-无关** ✓ |
**退禁闭** | `\beta\gt0.76$` | **`V$`-压低（拓扑简并）** |

**⇒ 模型**没有**问题；之前「无质量隙」的判断是**截断**造成的。**

### 10.3 【`[C]` 禁闭相的斜率】

**`(2,2)$`：`m=3.159,2.263,1.572,1.020$`（`\beta=0.2..0.5$`）⇒ 局部斜率 `-3.33,-3.64,-4.32$`。**

### 10.4 【本会话**作废**的结论】

**以下全部基于重叠截断，作废：**

- **`FORK4R-R233$` 的 `斜率=\mathrm{osc}(\Sigma)=N_p\Delta$`**
- **`FORK4R-R234$` 的「格点组合指数 `d\le1$`」**
- **`FORK5-R1$` 的「`2\Delta\Sigma_{\rm link}$」**
- **`FORK5-R2$` 的「`O(1/\beta)$` 主导」**

**`[T]$ 保留：`FORK4Q-R224$` 的 `K$` 谱（那是对重叠核的**精确**陈述，不是对 Wilson 理论的）。**

---

## §11 分叉5（第 1–25 轮）：**截断错误的定位 + 有限体积墙 + 目标的正确分解**

> goal `goal-ccf82ca9` · 2026-11-28 · 交付：`FORK5-R1`–`R20`、`FORK5-HANDOFF`

### 11.1 【`[T]`】重叠截断是伪值

**`K_{\rm overlap}=\prod_\ell e^{\beta_tc_\ell}$` 只是精确核的 `\beta\to\infty$` 首项；精确 `K$` 含空间耦合（`P_{0i}$` 里的 `U_0(x+\hat i)$`）。**

**`[C]$ `Z_2$`、`\beta_s=\beta_t=0.4$`：重叠给斜率 `-8$`、精确给 `-3.3$`。**

**⇒ `FORK4R-R233/R234`、`FORK5-R1/R2` 的斜率结论**全部作废**。**

### 11.2 【`[T]`】有限体积墙（决定性）

**`T(\beta)$` 的每个矩阵元在 `\beta$` 上**整**（Bessel）⇒ `m(\beta)$` 与 `d\ln m/d\beta$` **实解析**。**

$$\Rightarrow\ d\ln m/d\beta=-\frac{3\pi^2}{11}\ \textbf{只能在孤立 }\beta\ \textbf{成立（crossing，非 exponent）}$$

**定量：`\beta_*(L)\approx0.3715\ln L$`；超过它就是环面谱。**

**⇒ **任何有限格点转移矩阵都看不到 `2.6917$`**（`(2,2)$` 与 `(2,2,1)$` 的 `\beta_*$` 相同）。**

### 11.3 【`[T]`】目标的正确分解

$$\ln m_{\rm lattice}=-\frac{3\pi^2}{11}\beta+\ln C+o(1),\qquad C=\frac{m_{\rm phys}}{\Lambda}$$

**`2.6917$` 是**已知的一半**（一圈系数）；Clay 是 `C\gt0$`（截距）。**

**`C\gt0$` 需要 `L\gt e^{2.6917\beta}$` ⇒ **指数大体积** ⇒ 有限格点方法原理上不行。**

### 11.4 【`[T]`】`2.6917$` 不能来自格点组合

**`Z_2$` 的 `d=1$`、`2T/2O/2I$` 的 `d\le0.5$`，全 `\ne2.6917$`（`FORK4R-R234`，重叠截断修正后仍成立，因那是**单链**核的谱）。**

### 11.5 【`[T]`】`\chi_L\le1$` 不能给质量隙（判死）

**`\chi_L=\sum_x\mathrm{Cov}(q_0,q_x)$`、`q=\frac12\mathrm{tr}U_P\in[-1,1]$`。**

**`\chi_\infty\propto\xi^4$` 在 `\beta\approx2.42$` 处超过 `1$`，而 `\chi_L\le1$` 声称对一切 `\beta$`。**

**⇒ `\chi_L\ne\chi_\infty$` 的弱耦合值；`\chi_L\le1$` 在强耦合有内容、弱耦合近平凡。**

### 11.6 **本会话最大教训（已升为宪法 §7）**

**任何关于 `T$` 的谱的结论，必须先检验 `K$` 是否真的逐链分解；首项在指数小的量上给**相反**的指数。**

---

## §12 构造性场论路线（第 34–40 轮，`CF1`–`CF6`）

> 用户 2026-11-28 指令：路径转向构造性场论，完成后回到 Clay，不设时间限制。

### 12.1 【`[T]`】C-1 不需要重证

**Wilson 格点规范测度的反射正性 = Osterwalder–Seiler 1978。对任意紧致群、任意 `\beta`、任意 `L`。**

**`[T]` 撤回一个错误推理：「`M_f` 对角正 + `K\ge0` 逐元 ⇒ 反射正」。entrywise 正 ≠ PSD（反例 `[[1,2],[2,1]]`）。反射正性用的是**反射分解**，不是 `K` 的谱。**

### 12.2 【`[T]`】物理质量 = `-\ln\lambda_2(\hat T)$`，不是 `-\ln\lambda_2(T)$`

**`FORK4-R196` 说 `\lambda_2(T)` 是全谱隙（含规范模）。OS 重构给物理 Hilbert 空间 `\mathcal H$`，`\hat T=PTP$`，规范模被商掉。**

**`[T]` 关键不等式（方向重要）：**

$$\lambda_2(\hat T)\ \le\ \lambda_2(T)\qquad\Longrightarrow\qquad -\ln\lambda_2(\hat T)\ \ge\ -\ln\lambda_2(T)$$

**⇒ 全谱隙是物理质量的**下界**。`FORK4` 系列所有 `-\ln\lambda_2(T)` 的结果都是物理质量的下界。**

### 12.3 【`[T]`】精确 `K` 的显式结构（本会话最可复用的工具）

**`SU(2)` Itzykson–Zuber 闭式（数值核验到蒙卡精度）：**

$$\int dU\,e^{\beta\sum_i\frac12\mathrm{tr}(UB_i)}=\frac1\pi\int_0^{2\pi}\sin^2\frac t2\,e^{\beta W\cos\frac t2}\frac{\sinh(\beta\sin\frac t2|V|)}{\beta\sin\frac t2|V|}dt$$

**其中 `W=\sum_iw_i$`、`V=\sum_i\vec v_i$`（四元数）。**

**⇒ `K=\prod_x\mathcal K(W_x,V_x)$`，只依赖每 site 的 4 个实数；`\mathcal K\ge1$`、`\mathcal K(0,0)=1` 精确。**

**`[T]` 渐近：`\ln\mathcal K=\beta\sqrt{W^2+V^2}+O(\ln\beta)$`（鞍点；`\beta=8$` 时比值实测 `0.66$`–`0.76$`）。**

### 12.4 【`[T]`】凸性不够

**`\ln K$` 对链变量凸（`\sqrt{W^2+V^2}$` 凸 + `(W,V)$` 线性）；但 `-\ln M_f=\beta_s\sum_p(1-\frac12\mathrm{tr}U_p)$` 在 `\theta_p\to\pi$` 不凸。**

**⇒ 全作用量既非凸也非凹 ⇒ 凸性单独给不出 `T$` 的谱界。**

**下一手：`M_f$` 的非凸只出现在测度极小处 ⇒ 截断 + 尾部估计。**

### 12.5 唯一的未知数

**`-\ln\lambda_2(T)$` 在**精确核**下的标度。**

**`[T]` 已知它**不是** `\prod\lambda_2(k_\ell)$`（那个只对重叠截断成立，已撤回）。**

**`[U]` 它到底是 `1/\beta$` 还是 `a$`-量级 —— 未算。这是构造性场论路线的第一个真实数字。**
