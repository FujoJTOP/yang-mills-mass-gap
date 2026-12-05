# REFS-GAP-ALLBETA · 全 `\beta` 质量隙：文献核（有没有一条可直接引用的定理？）

> goal `goal-77d839a8`（C 链 · C-2 · 外部输入核验）· 第 1 轮 · 2026-11-30
> 状态: **`[T]`**（文献状态判定：4D 格点规范理论的质量隙定理**全部只在强耦合**，覆盖 `\beta\ge1/9` 的 **0 条**）· **`[C]`**（未审的 Zenodo 预印本，只登记不入账）
> 前置: `docs/INDEX-CANONICAL.md` §1/§3、`docs/CF1-*`（C-1 的 O–S 引用）、`docs/CF407-DOBRUSHIN-2-15.md`（按 `AUDIT-CF407-NADJ` 读 `\beta<1/9`）、`docs/REFS-NC-UVSTAB.md`（同族检索的先例）
> **不宣称**：本文件不改任何判级；C-2 仍 `[U]`。本文件只回答「能否从文献导入 C-2」——答案是否。

---

## §0 三句

1. **没有全 `\beta` 定理。** 已发表的 4D 格点规范理论质量隙结果**全部在强耦合**：Osterwalder–Seiler 1978 给**无穷体积极限的存在性/解析性与禁闭界**（摘要**不含**「指数衰减/质量隙/全 `\beta`」）；Shen–Zhu–Zhu CMP 2023 在 `|\beta|<1/(16(d-1))`（`d=4`：`1/48`）给**严格正质量隙 + LSI/Poincaré**。两条都远低于项目的 `1/9`。
2. **红外界（Guerra–Rosen–Simon）不是入口。** 它的方向是**相关函数上界**（⇒ 代数衰减上界），C-2 要的是**质量下界**（指数衰减的下界）；方向相反。未检索到把它推广到 4D 非阿贝尔格点规范理论并给**正**质量下界的定理。
3. **`\nu([0,m])=0`（`m>0`、与体积无关）这一形的定理：0 条。** 文献的强耦合质量隙给的是**聚类**，常数依赖 `\beta`；没有任何定理给 `m\ge c\,a(\beta)`（随 `\beta` 指数衰减、与 `L` 一致的下界）。⇒ **C-2 不能由文献导入**；项目的 `1/9` 窗**已超过**公开文献的 `1/48`（SU(2)）。

---

## §1 逐条核（读到摘要 / 正文）

### 1.1 Osterwalder–Seiler 1978 —— 只强耦合

- **出处**：K. Osterwalder, E. Seiler, "Gauge field theories on a lattice", *Annals of Physics* **110**(2) (1978) 440–471. **DOI: 10.1016/0003-4916(78)90039-8**（[Scopus 记录](https://www.scopus.com/pages/publications/33744753218)；[Mendeley 摘要](https://www.mendeley.com/catalogue/9567e292-b185-30e2-aead-0eef624f1f99/)）。
- **读到**：**摘要**（付费墙，正文未逐字核）。
- **摘要逐字要点**（转写）：
  1. 「we verify **physical positivity** for the Schwinger functions of these approximations. This implies the existence of a **positive self-adjoint transfer matrix**」；
  2. 「we then prove **existence and analyticity of the infinite volume limit of strongly coupled Yang–Mills theories** on the lattice」；
  3. 「we verify **Wilson's confinement bound**」；
  4. 「a rigorous treatment of the Higgs mechanism」。
- **判**：证的是**强耦合**（小 `\beta`）的无穷体积极限、解析性、禁闭界；**摘要中没有「exponential decay」「mass gap」「all `\beta`」**。⇒ **C-1（反射正性）引用正确**；把它当 C-2 的来源是**误读**（本项目 `CF1` 只引第 1 条，正确）。

### 1.2 Shen–Zhu–Zhu 2023 —— 强耦合，但给了 `L`-一致隙

- **出处**：H. Shen, R. Zhu, X. Zhu, *Communications in Mathematical Physics* **400**(2) (2023) 805–851（[NSTL 条目](https://jngx.nstl.gov.cn/search.html?t=JournalPaper,ProceedingsPaper,DegreePaper&q=WWFuZy1NaWxscyBtYXNzIGdhcA#1)；[中科院数学院报道](http://amss.cas.cn/kyjz1/202303/t20230320_6701879.html#0)）。
- **读到**：**摘要**（正文未逐字核）。
- **逐字条件**：「Assuming `|β| < N^{-2}/(32(d-1))N` for the structure group `SO(N)`, or `|β| < 1/(16(d-1))` for `SU(N)`」；`'t Hooft` 标度 `βN` 为逆耦合。
- **逐字结论**：Langevin 动力学的**不变测度全格唯一**、`Wasserstein` 指数遍历；有限体积测度**收敛到该唯一测度**；**Log-Sobolev 与 Poincaré 不等式**成立；**严格正质量隙**。
- **判**：`d=4, SU(N)`：`|β|<1/48`（若其 `β` 按 't Hooft 归一 `βN`，对应标准 `β_std<N/48=1/24`；两种读法都 `<1/9`）。**仍是强耦合**；但它是**固定 `β` 的 `L`-一致**隙（与本项目 C-2 的量词形一致），可作 `\beta<1/48` 段的**独立第二路交叉验证**（与 Dobrushin `1/9` 不冲突：`1/48<1/9`，本项目窗更宽）。

### 1.3 红外界（Guerra–Rosen–Simon）—— 方向相反

- RGS 红外界给的是 `\hat C(k)\le C/|k|^2` 型的**相关函数上界**（⇒ 至多代数衰减），用于 O(n) 自旋模型证明「质量下界不存在时相关函数仍受控」等。C-2 要的是 `m_L\ge c\,a(\beta)`，即**指数衰减速率的下界**。
- **检索结果**：未找到把它推广到 4D 非阿贝尔格点规范理论并给**正**质量下界的定理（检索式见 §3；命中 `0` 条符合）。**判：不是入口**（与 `CF40`/`CF47` 的「现有资产全是上界」一致）。

### 1.4 `\nu([0,m])=0` 形 —— 0 条

- 文献里的「质量隙」：强耦合聚类（O–S、SZZ）、2D 精确（Migdal）、3D 特例、`N=\infty`/超对称。**没有**「`\nu([0,m])=0` 对 `m>0`、`m` 与体积无关、且 `m\ge c\,a(\beta)`」这一形。
- ⇒ **C-2 的靶形在文献中没有对应物。** 项目自有的 `1/9`（Dobrushin，`N_adj=18`）是当前最大 `[T]` 窗。

---

## §2 差距表（群 / 维数 / 作用量 / 边界 / 差在哪）

| 定理 | 群 | `d` | 作用量 | 边界 | 与我们的差距 |
|---|---|---|---|---|---|
| O–S 1978 | 任意紧致 | 4（任意 `d`） | Wilson | 环面/自由 | **只小 `\beta`**；无质量下界 |
| SZZ 2023 | `SO(N)`, `SU(N)` | `d>1` | Wilson | 环面 | `|\beta|<1/48`（`SU(N),d=4`）；固定 `\beta` 的 `L`-一致，**非 `\beta`-一致** |
| **本项目** | `SU(2)` | 4 | Wilson | 环面 | `\beta<1/9`（Dobrushin，`N_adj=18`）**比 SZZ 宽 5.33×** |
| 本项目 `C2BLK-4` | `SU(2)` | 4 | 块化像 | 环面 | `\beta<1/108`（**对块化像**，不是裸 Wilson） |

**⇒ 文献不能改进 C-2 的窗。** 窗的进一步扩张只能来自项目自有的 Dobrushin/曲率界（`C2RG-2` §1.3 的 `c(S)\le9(\beta_*+\eta)`；`C2BLK-4` 的零基准 `\beta_*=0`）。

### 2.1 未审预印本（只登记，不入账）

检索到若干 **Zenodo 自发布**预印本声称更强的结果（例：「Mass Gap of Lattice Yang–Mills Theory up to the Dobrushin Ceiling ... `\beta_W=2/9`」；「... for Every Compact Simple Group ... `\beta_W=0.345` for SU(2)」）。**判 `[C]`：**（i）非同行评审；（ii）其对象（「sharp quarter for vMF on the three-sphere」「sharp Hessian `4d`」）与本项目 `C2RG-2`/`C2BLK-4` 的术语**逐字重合**，极可能是本项目或同源的早期产出，**不能作为外部输入**；（iii）即使 `2/9` 成立，对 `L_0` 的影响只有 `e^{\gamma_*(2/9-1/9)}=e^{0.299}=1.35\times`（`C2ATTACK-9` §2.2 的自由度上界），**不改变 C-2 的缺口结构**。

---

## §3 检索执行核验（`AGENTS.md` §1 四项）

| # | 工具 | 实际检索式 / 目标 | 命中 | 判 |
|---|---|---|---|---|
| 1 | `web_search`（backed by DeepSeek Search API） | `Osterwalder Seiler 1978 gauge field theories on a lattice exponential decay strong coupling mass gap` | 10 sources | **OK** |
| 2 | `web_search` | `mass gap lattice gauge theory all beta rigorous exponential decay Wilson loop` | 10 sources | **OK** |
| 3 | `web_search` | `rigorous mass gap 4D SU(2) lattice gauge theory weak coupling proof` | 10 sources | **OK** |
| 4 | `web_search` | `infrared bound lattice gauge theory Gaussian domination mass gap` | 10 sources | **OK** |
| 5 | `web_search` | `cluster expansion lattice gauge theory mass gap beta small Seiler` | 10 sources | **OK** |
| 6 | `web_search` | `"Gauge field theories on a lattice" Osterwalder Seiler Annals of Physics 110 1978 440` | 10 sources | **OK**（得 DOI + 摘要） |
| 7 | `web_search` | `Shen Zhu Zhu mass gap lattice gauge theory Communications in Mathematical Physics 2023 SU(N)` | 10 sources | **OK**（得 CMP 400(2) 805–851 + 逐字条件） |
| 8 | `web_search` | `Osterwalder Seiler exponential decay Wilson loop strong coupling beta small theorem statement` | 10 sources | **OK** |
| 9 | `web_fetch` | 未调用（两条主文献在付费墙后；按 `AGENTS.md` §3 记「正文未逐字核」） | — | — |
| 10 | 全 `\beta` 质量隙定理 | 上述 8 条检索式的并集 | **0 条同行评审** | **采信（工具 OK、命中 0）** |
| 11 | RGS 红外界 → 格点规范理论正质量下界 | 检索式 4/5/9 | **0 条** | **采信** |
| 12 | `\nu([0,m])=0` 形定理 | 检索式 2/3 | **0 条** | **采信** |

**`TOOL-FAIL`：0。** 无 `ENOENT`、无 `ripgrep provider failure`、无超时、无空响应（每批均返回 10 条 sources）。
**「0 命中」读法：** 是「未查到（检索式见上；工具 OK；命中 0）」——不是「不存在」。检索后端只覆盖公开索引，付费墙/未索引文献不在覆盖内。

---

## §4 判定与对 C-2 的影响

1. **C-2 不能由文献导入。** 唯一可引用的外部 `[T]` 是 C-1（O–S 1978 反射正性/转移矩阵）与 SZZ 2023 的强耦合质量隙（`\beta<1/48`，可作独立交叉验证）。
2. **项目的 `1/9` 是当前最大 `[T]` 强耦合窗**（对裸 Wilson）；文献的 `1/48` 更窄。⇒ 窗的扩张是**项目自有资产**，不是文献缺口。
3. **剩下的路只有两条**（与 `ASSEMBLY` 一致）：(i) 把流送进窗（`(NC)_{\rm 1D}` + `(NC)_u`，见 `GAMMA-3`/`C2ATTACK-10`）；(ii) 在大 `\beta` 端直接证 `(stability)`（等价于 `\|R_K\|_{\rm loc}=O(1)` 型的有效作用量控制，Balaban 型）。**文献对两条都不给。**
