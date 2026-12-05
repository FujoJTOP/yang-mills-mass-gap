# NTA-17 · `(E3-dyn)` 的判决：单边形 `m_A\le C\,m_L`（`k`-一致 `C`）**不可证**，且有强耦合反例

> goal `goal-77d839a8`（C 链 · C-2 · `(E3-dyn)` 落地端）· 第 1 轮（本序列）· 2026-11-30
> 状态: **`[T]`**（§1 反例：`\beta<1/48` 上 `m_A=b^km_L`，故 `k`-一致的 `C` 不存在）· **判定**（§2：无结构性/全 `\beta` 证明；弱端证明 = OPE 片段）· **`[U]`**（弱端的 `m_A\le C m_L` 本身）
> 前置: `docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md` §1.2/§3、`docs/C2RG-E3-r3.md` §1.1/§1.2、`docs/C2E3-3.md` §4、`docs/NTA-16-E3DYN-LANDING.md` §2/§3、`docs/PROOF-P3-UNCONDITIONAL.md`（`\beta<1/48` 的簇展开收敛域）、`docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §2.2
> 若本文件推翻了某结论：**判定一条**——`docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md` §3 定理 3.1(a) 的假设 `m_A\le m_L` **不可能由格点结构得到**（§1 的反例），故它只能是弱耦合端（≈ 连续极限）的输入。不改 `NTA-11` 正文。

---

## §0 判决（一句话）

$$\boxed{\ \textbf{不存在与 }k\textbf{ 无关的 }C\textbf{ 使 }m_A\le C\,m_L\ \textbf{在 }0<\beta<1/48\textbf{ 上成立；强耦合端 }m_A=b^k\,m_L\ }$$

**⇒ `(E3-dyn)`（及其可用单边形）没有"格点结构 + 全 `\beta`"的证明；它的证明必然消费弱耦合/连续极限（OPE）输入。这是判决，不是"未找到工具"。**

---

## §1 反例（`[T]` 模簇展开收敛域）

### 1.1 设定

乘积型块化（`V_x=U_xU_{x+1}\cdots U_{x+b-1}`，`C2RG-E3-r3` §1.1）：层 `k` 的通道算符 `A=A_k` 的拉回**逐字**是细格点的 `b^k\times b^k` Wilson 圈（`NTA-11` §1.1）。记
$$m_A=m_{b^k}:=\text{衰减率 of }\langle A(t)A(0)\rangle_c,\qquad m_L=m_1:=\text{衰减率 of }\langle q_P(t)q_P(0)\rangle_c .$$
两者都是 `t\to\infty` 下该关联的指数率（`= \inf\operatorname{supp}\nu`，`C2RG-E3-r3` §1.1）。

### 1.2 强耦合端的领头最小曲面

`\beta<1/48`（`PROOF-P3-UNCONDITIONAL.md` 的簇展开收敛域），`\tfrac12\mathrm{tr}` 归一，字符展开按最小面积：

| 关联 | 张成两圈的最小曲面 | 面积 | 指数 |
|---|---|---|---|
`\langle q(0)q(t)\rangle_c` | `1\times1\times t` 棱柱：侧 `4t` + 2 帽 | `4t+2` | `\beta^{4t+2}` |
`\langle A(0)A(t)\rangle_c` | `b^k\times b^k\times t` 棱柱：侧 `4b^kt` + 2 帽 | `4b^kt+2b^{2k}` | `\beta^{4b^kt+2b^{2k}}` |

⇒ 每单位时间 `-\ln` 增量：`4\ln(1/\beta)` 与 `4b^k\ln(1/\beta)`。**故（在 `\beta<1/48`、`t\to\infty`）**
$$\boxed{\ m_A\ =\ b^k\,m_L\qquad(\text{领头阶})\ }$$

### 1.3 严格化的两句话（为什么它是 `[T]` 而不是 `[C]`）

(i) 两式的**指数**由最小面积唯一给出，其余曲面的面积 `\ge` 最小面积 `+1`（`b=2`、整数格），故比值在 `t\to\infty` 收敛到 `b^k`；系数（帽面积带来的 `\beta^{2}` vs `\beta^{2b^{2k}}`）只给 `O(\beta^{2})` 级修正，`\beta\to0` 时不影响比值。
(ii) 收敛性用 `\beta<1/48` 的簇展开（`PROOF-P3-UNCONDITIONAL.md`；`C2CLOSE-2` §2.2 同一域）。

### 1.4 推论（判决）

若存在 `k`-无关的 `C` 使 `m_A\le C m_L` 对一切 `\beta` 成立，则取 `\beta\to0` 得 `b^k\le C` 对一切 `k` 成立——**矛盾**。∎

**⇒ `m_A\le C m_L`（`C` 与 `k` 无关）在 `\beta<1/48` 上为假。** 而 `C2RG-E3-r3` §4 的 `C=b^{\Delta j}` 正是这件事的另一种写法（`\Delta j=1`）。**两者一致。**

---

## §2 判决的三条后果

### 2.1 没有结构性证明

任何只用"格点结构 + `T\succeq0` + 平移不变 + RP"的论证，若证明 `m_A\le C m_L`，则对一切 `\beta` 成立；§1 否证了这一点。**⇒ 结构性证明不存在**（不是"尚未找到"）。

### 2.2 弱耦合端的证明 = OPE 片段

`(E3-dyn)` 在 **bare（弱）耦合** 处的唯一可用机制是算符匹配：`A_k=b^{4k}A_0+O(a_k^6)`（`C2RG-E3-r3` §1.4 的经典 Symanzik），据此两算符落在 `F^2` 的同一能级上 ⇒ `m_A=m_L`。**这条正是 `docs/C2E3-6.md` 的 `(OM')`（已证）配 `(ME)`（低端矩阵元连续极限匹配，属 C-3b）。**
**⇒ `(E3-dyn)` 弱端的证明 ⟺ `(ME)` ⟺ C-3b 的一端。**（与 `(S)` 的结论完全一致：`(S)\iff(OM')\wedge(ME)`。）

### 2.3 对 C-2 链的最终账

$$\textbf{C-2}\ \Longleftarrow\ \underbrace{(E1)}_{\text{体积墙}}\wedge\underbrace{(E2)}_{\text{C2-行列式}}\wedge\underbrace{\text{ext-blocking}}_{\text{块化流}}\wedge\underbrace{(ME)}_{\in\ \text{C-3b}}\wedge\underbrace{m_A\le m_L}_{\text{由 }(ME)\text{ 给（弱端）}}$$
**⇒ `(E3-dyn)` 不是独立缺口：它的可用形只能从 C-3b 取。**

---

## §3 判级

| 件 | 判 | 位置 |
|---|---|---|
`\beta<1/48` 上 `m_A=b^km_L` | **`[T]`**（模簇展开收敛域） | §1.2–§1.3 |
`k`-一致 `C` 不存在（`m_A\le Cm_L` 为假） | **`[T]`** | §1.4 |
无结构性证明 | **`[T]`**（由 §1.4） | §2.1 |
弱端 `m_A=m_L` ⟸ `(OM')\wedge(ME)` | **`[T]`**（`C2E3-6`）+ **`[U]`**（`(ME)`） | §2.2 |
`(E3-dyn)` 独立缺口身份 | **取消**（∈ C-3b） | §2.3 |
C-2 全 `\beta` | **`[U]`** | — |

---

## §4 四模型（含 M6）

| 模型 | 读数 | 判 |
|---|---|---|
**无质量自由场** | `m_A=m_L=0`，比值无定义；任何 `C` 皆可（`0\le C\cdot0`） | **正确沉默 ✓** |
**有质量自由场** `M>0` | 两圈同族、`m_A=m_L=M` ⇒ `C=1` | **通过 ✓（与 §1 的强耦合 `b^k` 对照：同一族在不同区间的比值不同，这正是判决的来源）** |
**M6** | 自由模 ⇒ 两端 0 ⇒ 沉默；不读 `G''` | **正确沉默 ✓** |
**2D YM** | 同族 + Migdal ⇒ `m_A=m_L` 精确 ⇒ `C=1` | **通过 ✓** |
**单 plaquette** | 无 `k` | **`N/A`** |

---

## §5 检索核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/目标 | 命中 | 判定 |
|---|---|---|---|---|
| 1 | `read` | `docs/NTA-11-…md` §1–§3、`docs/NTA-16-E3DYN-LANDING.md`、`docs/C2RG-E3-r3.md` §1.1/§1.2/§1.4/§4 | — | OK |
| 2 | `grep` | `1/48\|簇展开收敛域\|PROOF-P3` @ `docs/PROOF-P3-UNCONDITIONAL.md`、`docs/C2CLOSE-2-NEIGHBOR-BOUND.md` | 逐字取 `\beta<1/48` 域 | OK |
| 3 | `read` | `docs/INDEX-CANONICAL.md` §3 L86–160 | — | OK：无 `m_A`/`m_L`/`(E3-dyn)` 条目；`#13`/`#32` 不用 |
| 4 | 未使用 | `ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md` 的 `V_G` 顶谱 | — | **未引用** |

**`TOOL-FAIL`：0。**
