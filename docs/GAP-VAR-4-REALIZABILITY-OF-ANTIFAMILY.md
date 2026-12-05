# GAP-VAR-4 · 反族的可实现性：算符级必要条件清单、显式见证、以及「排除一族 ≠ `c` 下界」

> goal `goal-77d839a8` · 第 58 轮（C 链；接 G85）· 2026-11-29
> 状态: **`[T]`**（§1 清单、§2 见证、§3 分层反族、§4 Hankel 判据、§5 酸测）+ **`[U]`**（真模型上的可实现性；C-2 本体）
> 前置: `docs/GAP-VAR-3-ANTIFAMILY-ISOLATION.md` §1–§3、`docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §4、`docs/C2-SHAPE-RESOLVENT-r2.md` §1–§4、`docs/AUDIT-THREEFORM-r1.md` §10.1、`docs/C2R-13-NONSYNC-COUPLING.md` §1.1、`docs/THEOREM-machine-closed.md` §0–§4、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4
> 若本文件推翻了某结论：**不改任何判级**；本轮把 GAP-VAR-3 的空白缩小到**三条**具体结构（§1 的 `O5`–`O7`），并证明其余算符级必要条件**不能**排除双模族（§2 显式见证）。**独立复核准：`docs/AUDIT-THREEFORM-r1.md` §12**（见证 `[T]` 通过；范围更正：见证不满足 `O5`、`O6`、`O7`；分层族 `[T]` 成立）。C-2 仍 `[U]`。

---

## §0 交付（逐条回答 Chief 四问）

1. **必要条件清单（§1）**：给出 12 条算符级/结构级必要条件 `O1`–`O12`，逐条标 `[T]`/`[C]`。其中 **`O1`–`O4`、`O8`–`O12` 是「谱/范数/正性」型**，**`O5`–`O7` 是 4D 模型专属的「乘积结构」型**（`f` 的单项式支撑、`Q_c` 的 plaquette 字符支撑、`T\mathbf1\ne\mathbf1`）。
2. **双模族对清单（§2）**：`O1`–`O4`、`O8`–`O12` **不能排除双模族** —— 给出**显式见证**：`X=Z_2^2`、`f\equiv1`、由四个 Fourier 系数 `(1,e^{-1/L},1/4,1/4)` 定出的 `F>0`，其 `P` 上一个中心向量恰有**两个原子**且**逐位等于** `a\varepsilon`/`\delta` 权与 `e^{-\varepsilon}`/`1/4` 位置。该见证同时满足 `T\succ0`（逐元）、`T\succeq0`、PF 唯一真空、平移不变、`S_k\le0.97`、`K(0)=\chi_{\rm zm}\in[1/4,1/2]`。**但它不满足 `O5`、`O6`、`O7`**（`T\mathbf1=\mathbf1` 是 2D 型；`f\equiv1` 无 plaquette 乘积结构；`v` 的支撑是 `\{\chi_1,\chi_2\}` 两个**单链字符**，不是 `\{\emptyset\}`+轨道 4 个 plaquette 单项式的 5 字符）——这三条是唯一没被见证覆盖的（独立复核准：`docs/AUDIT-THREEFORM-r1.md` §12）。
3. **排除哪一类（§3）**：即便某条不等式排除双模族，也**不是** `c` 的下界。给出**分层反族定理**：对每个固定 `m\ge2`，存在 **`m` 原子**族，`\chi_{\rm zm}\in[1/4,1/2]`、`S_k\le5/6`、`t_Q=1/L`。⇒ 任何「排除固定原子数/固定形状」的论证只排一族；要得到 `c` 的下界必须 **`m`-一致**地排除全部，而那**等价于谱支撑上缘**（`\mu_Q\le e^{-m}`），即 `(SDC_2^*)\iff` C-2（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1）。**故缺的仍是靶本身，不是新引理。**
4. **酸测（§5）**：free/M6 落在 `t_Q\asymp1/L` 一侧（见证族正是这一侧）；2D YM 靠自己的 `[T]` 隙通过；单 plaquette `N/A`。判级不变。

---

## §1 反族可实现的必要条件（算符级/结构级）

设真模型数据：空间链配置空间 `X=\prod_{l\in\text{空间链}}SU(2)`（或 Z₂ 台的 `(Z_2)^{3L^{d_s}}`）、乘积 Haar `\mu_0`、`f=e^{-V/2}>0`（`V` 为空间 plaquette 势）、`K` 为核 `F(u\oplus u')` 的卷积算子、`T=M_fKM_f`、`P=\Omega^{-1}T\Omega`、`v_k`/`Q_c=\Pi v_{k,c}`（`docs/AUDIT-THREEFORM-r1.md` §10.1）。

| # | 必要条件（精确形式） | 判 | 为何必要 |
|---|---|---|---|
| O1 | `T=D_fKD_f`，`f=e^{-V/2}>0`，`F>0`（`K(u,u')=F(u\oplus u')`） | `[T]`（Z₂ 台逐字；SU(2) 同构，[C] 仅指 `\oplus` 的群读法） | 模型定义 |
| O2 | `T` **逐元严格正**：`T(u,u')=f(u)F(u\oplus u')f(u')>0` | `[T]`（由 O1） | 乘积结构 |
| O3 | `K\succeq0\iff\widehat F(\rho)\ge0` 对一切 irrep `\rho`；且 `T\succeq0\iff K\succeq0`（`D_f` 同余） | `[T]`（C-1 给 `T\succeq0`） | 反射正性 |
| O4 | `T\Omega=\Omega`、`\Omega>0`、`\lambda=1` 单重、`0\preceq T\preceq1` | `[T]`（PF + C-1） | Gibbs 归一化 |
| O5 | 4D：`T\mathbf1\ne\mathbf1`（`V-C12-0`） | `[T]`（`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4） | `\Omega\ne\mathbf1` |
| O6 | `f` 的 Fourier 支撑 = 空间 plaquette 生成的单项式代数：Z₂ 上 `f=c\prod_P(1+t_Pq_P)`（`t_P=\tanh(\beta/2)`），**稠密**但系数乘积确定 | `[T]`（Z₂ 逐字）；`[C]`（SU(2) 特征标版） | `V` 是 plaquette 和 |
| O7 | `Q_c=\Pi v_{k,c}`，零空间动量；`\operatorname{supp}\widehat{Q_c}=\{\emptyset\}\cup\{\text{轨道 }4\text{ 个 plaquette 单项式}\}`（Z₂：5 个字符） | `[T]`（Z₂）；`[C]`（SU(2)） | `q_P` 是 4 链乘积 |
| O8 | `[\tau_a,T]=0` ⇒ `Q_c` 的谱测度 = `T` 在零动量扇区的谱测度；**原子数 = `\dim\operatorname{span}\{T^nQ_c\}`** | `[T]` | 平移不变 + 谱定理 |
| O9 | 迹恒等式 `\operatorname{tr}T=|X|F(e)E[f^2]`、`\operatorname{tr}T^2=\sum_{u,u'}f(u)^2F(u\oplus u')^2f(u')^2` | `[T]` | 只约束**全谱**，不约束通道 |
| O10 | `\mu_Q:=\max\operatorname{supp}\nu_\lambda`（**支撑顶**）、`t_Q=-\log\mu_Q` | 定义 / `[T]` | 承 C2-行列式更正 |
| O11 | `K(0)=\chi_{\rm zm}^{(k)}`；`S_k=\sum_tK(t)\le1`；`\chi_{\rm zm}\le S_k` | `[T]`（`docs/THEOREM-machine-closed.md` (2.3)+(3.1)；`docs/CF430-…md` 引理 2.1） | 求和规则 |
| O12 | `F>0` ⇒ `T>0`（算子）⇒ `\lambda_n>0`、无零模 | `[T]` | PF 严格正性 |

**⇒ 关键分栏**：`O1`–`O4`、`O8`–`O12` 全是「正性/范数/谱在 `[0,1]`/原子数=循环维数」型；`O5`–`O7` 是「`f`、`Q_c` 的**乘积支撑**」型。**GAP-VAR-3 的 15 条 K-级表只覆盖了这些必要条件的标量推论**；本文件补齐算符级，并把缺口压到 `O5`–`O7`。

---

## §2 双模族：`O1`–`O4`、`O8`–`O12` 不能排除它（显式见证）

### §2.1 见证的构造（`[T]`，可直接验算）

取 `X=Z_2^2`（两个 Z₂ 链，4 个构型，采用计数内积），`f\equiv1`（故 `\Omega\equiv1`），`\varepsilon=1/L`。用字符 `\chi_S(u)=(-1)^{\sum_{j\in S}u_j}`（`S\subseteq\{1,2\}`）标号 Fourier 系数，取

$$\kappa_\emptyset=1,\qquad \kappa_{\{1\}}=e^{-\varepsilon},\qquad \kappa_{\{2\}}=\kappa_{\{1,2\}}=\tfrac14,$$

即 `K` 为循环算子、`K\chi_S=\kappa_S\chi_S`；令 `T:=K/\kappa_\emptyset=K`（使 `T\mathbf1=\mathbf1`）。逐条验算：

| 项 | 值 | 判定 |
|---|---|---|
| `F(u)=\frac14\sum_S\kappa_S\chi_S(u)` | `F(\emptyset)=\frac{3/2+e^{-\varepsilon}}4`、`F(\{1\})=\frac{1-e^{-\varepsilon}}4`、`F(\{2\})=\frac{1/2+e^{-\varepsilon}}4`、`F(\{12\})=\frac{1-e^{-\varepsilon}}4` | **全 `>0`** ✓（O1 的 `F>0`） |
| `T` 逐元 | `T(u,u')=F(u\oplus u')>0` | ✓（O2） |
| `K\succeq0` | `\kappa_S\ge\tfrac14>0` | ✓（O3） |
| PF 唯一真空 | `\kappa_\emptyset=1>\kappa_S`（`S\ne\emptyset`） | ✓ 顶特征值单重、`\Omega=\mathbf1>0`（O4） |
| `T\mathbf1` | `=\mathbf1` | **✗ O5**（这是 2D 型） |
| `f` 的支撑 | `f\equiv1`（单个字符） | **✗ O6**（无 plaquette 乘积结构） |
| `v` 的 Fourier 支撑 | `\{\chi_1,\chi_2\}`（两个单链字符） | **✗ O7**（应是 `\{\emptyset\}`+轨道 4 个 plaquette 单项式 = 5 字符） |
| 通道向量 | `v=\sqrt{a\varepsilon}\,\chi_{\{1\}}+\sqrt{\delta}\,\chi_{\{2\}}`，`a=\tfrac12,\delta=\tfrac14` | 归一化 `\|v\|^2=a\varepsilon+\delta` |
| 谱测度 | 原子在 `\lambda_1=e^{-\varepsilon}`（权 `a\varepsilon`）与 `\lambda_2=\tfrac14`（权 `\delta`） | **逐位等于双模族** ✓ |
| `K(0)=\chi_{\rm zm}` | `a\varepsilon+\delta\in[\tfrac14,\tfrac12]` | ✓（O10/O11） |
| `S_k` | `a\frac{\varepsilon}{1-e^{-\varepsilon}}+\frac{\delta}{1-\eta}\le0.97`（`L\ge2`） | ✓（O11） |
| `\operatorname{tr}T`、`\operatorname{tr}T^2` | `1+e^{-\varepsilon}+\tfrac12`、`1+e^{-2\varepsilon}+\tfrac18` | ✓（O9；其余谱由 `\kappa` 定死） |
| `\lambda_n>0` | 全部 `>0` | ✓（O12） |

**⇒ 定理 2.1（`[T]`）.** 存在满足 `O1`–`O4`、`O8`–`O12`（**不满足 `O5`、`O6`、`O7`**）的算符数据，使某个零动量中心向量 `v` 的谱测度**恰为**双模族 `K(t)=a\varepsilon e^{-\varepsilon t}+\delta\eta^t`（`\eta=\tfrac14`，`t_Q=\varepsilon=1/L`）。⇒ **这些必要条件不能排除双模族**；不存在形如「`O1`–`O4`、`O8`–`O12` ⇒ 非 2 原子」的定理。范围写死为：**除 `O5`–`O7` 外，已列算符级条件不能排除双模族**（`docs/AUDIT-THREEFORM-r1.md` §12）。

### §2.2 见证的覆盖边界（必须写清，防误引）

- 见证**不满足 `O5`**（`T\mathbf1=\mathbf1`，2D 型）、**`O6`**（`f\equiv1`，无 plaquette 乘积结构）、**`O7`**（`v` 的支撑是 `\{\chi_1,\chi_2\}` 两个单链字符，不是 `\{\emptyset\}`+轨道 4 个 plaquette 单项式的 5 字符）。⇒ 与 §0 第 2 条、定理 2.1 的措辞一致（独立复核：`docs/AUDIT-THREEFORM-r1.md` §12）。
- ⇒ **唯一尚未被排除的是 `O5`–`O7` 的 4D 乘积结构**。它们**不直接约束谱测度**（`O5` 只说 `\Omega\ne\mathbf1`；`O6` 说 `f` 的支撑；`O7` 说 `Q_c` 的支撑），所以「它们能否阻断双模族」是一个**具体的消除问题**，不是本文件能解析判定的。
- **可判定的最小忠实试验台（交 辅助证明bot1，数值，不作 `[T]`）**：2D Z₂、`L=(2,1)` ⇒ `X=Z_2^4`、`|X|=16`、2 个 plaquette（4 条互异链）、`f=e^{-\frac\beta2\sum_P(1-q_P)}` 平移不变非平凡、`Q_c` = 2-plaquette 轨道和。在该 16 维族里问：**是否存在 `\beta` 使 `Q_c` 的两原子 Hankel 判别式（§4）为零**。若存在 ⇒ 连 `O5`–`O7` 也不阻断（隔离彻底完成，只剩靶）；若不存在 ⇒ 阻断不等式是 `O6`+`O7` 的推论，可在 16 维内写出，但它是否等价于 C-2 见 §3。

---

## §3 分层反族（定理 3.1，`[T]`）：排除一族 ≠ `c` 下界

**定理 3.1.** 对每个 `m\ge2` 与每个 `L\ge2`，存在 `m`-原子正测度（`m` 个互异正原子）满足 `O10`–`O12` 的**全部标量内容**，且

$$\chi_{\rm zm}=K(0)\in[\tfrac14,\tfrac12],\qquad S_k=\sum_tK(t)\le\frac56,\qquad t_Q=\frac1L,\qquad c_L=2(\cosh\tfrac1L-1)\to0 .$$

**构造.** 令 `\varepsilon=1/L`、`\lambda_1=e^{-\varepsilon}`、`w_1=\varepsilon/4`；对 `j=2,\dots,m` 令 `\lambda_j=4^{-(j-1)}`、`w_j=\frac{1}{4(m-1)}`。则

$$\chi_{\rm zm}=w_1+\sum_{j\ge2}w_j=\frac\varepsilon4+\frac14\in[\tfrac14,\tfrac12],$$
$$S_k=\frac{\varepsilon/4}{1-e^{-\varepsilon}}+\sum_{j\ge2}\frac{1/(4(m-1))}{1-\lambda_j}\ \le\ \frac12+\frac13=\frac56$$
（用 `1-e^{-x}\ge x/2`（`x\in[0,1]`）⇒ 首项 `\le\tfrac12`；`1-\lambda_j\ge\tfrac34` ⇒ 其余项之和 `\le\frac{1}{4(m-1)}\cdot(m-1)\cdot\frac43=\frac13`）。Hankel 秩 `=m`（原子互异、权重正）。`\mu_Q=e^{-\varepsilon}` ⇒ `t_Q=\varepsilon`。∎

**⇒ 推论 3.2.** 任何「排除某固定形状」（单模、双模、`m`-模、`\log K` 严格凸、Hankel 秩 `\le m`）的论证都**只排一族/一类**，其结论不是 `c` 的下界；要得到 `c\ge c_0` 必须**对一切 `m` 一致**地排除 `\mu_Q>e^{-c_0}` 的测度，而那等价于**

$$\exists m>0\ \forall L:\ \operatorname{supp}\nu_\lambda\subset[0,e^{-m}]\quad(\textbf{支撑上缘})\qquad\Longleftrightarrow\qquad (SDC_2^*)\ \Longleftrightarrow\ \text{C-2}.$$

**⇒ 对 item 3 的回答**：若 §2.2 的 16 维检验给出「无 `\beta` 使 `Q_c` 两原子」，那也只排一族；**缺的是 `m`-一致的支撑上缘**，它又等价于 C-2 本体（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1）——**不是**新引理，也不产生 `c` 下界。

---

## §4 可实现的精确判据（`[T]`）：Hankel 秩

对 `K(t)=\int\lambda^t\,d\nu(\lambda)`、`\nu` 为 `[0,1]` 上有限正测度，令 `H_{ij}=K(i+j)`（`i,j\ge0`）。则

$$\operatorname{rank}H=\#\{\text{原子数（计重数）}\}\le|X|,\qquad K\ \text{是}\ m\text{-原子的}\iff \operatorname{rank}H=m .$$

**⇒ 双模族在真模型上实现的充要条件**（`[T]`，逐字）：`K` 满足二阶线性递推

$$K(t+2)=(e^{-\varepsilon}+\eta)\,K(t+1)-e^{-\varepsilon}\eta\,K(t)\qquad\forall t\ge0,$$

等价于 `3\times3` Hankel 行列式 `=0` 且 `2\times2` 主子式 `>0`（由 `K(0),\dots,K(3)` 即定；`K(4)` 只作核验）。⇒ **一个可数值否证的等式**：真模型 `K(0..3)` 若不满足该递推，双模族在该 `(L,\beta)` 未实现。**但**（§3）：不满足只排一族，**不给** `c` 下界。

---

## §5 四模型酸测（`[T]`）

| 模型 | 精确事实 | 与本文件的关系 | 判定 |
|---|---|---|---|
| 无质量自由场 | `m=0`、`t_Q\asymp1/L` | 见证族/分层族正是这一侧 | 必须失败 ✓（任何 `L`-一致 `c>0` 为假） |
| M6 | `G''>0`、`m=0` | `t_Q=0` 侧 | 必须失败 ✓ |
| 2D YM | `m=3g^2/8>0`、`L`-一致 | 有 `[T]` 隙，不靠矩/秩结构 | 通过 ✓ |
| 单 plaquette | 无标度 | — | `N/A` |
| 正控：有质量自由场 | `m>0` | `t_Q=m` | 通过 ✓ |

**判别力边界**：本文件的两条主结论（见证相容、分层族）都是**关于「可证什么」**的，不是模型判据；四模型表只确认「靶句对 free/M6 失效、对 2D/正控成立」未被本文件动摇。判级不变。

---

## §6 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 12 条算符级必要条件 `O1`–`O12`（含 `O5`–`O7` 的 4D 乘积结构） | **`[T]`**（`O6`/`O7` 的 SU(2) 版 `[C]`） | §1 |
| 见证：`O1`–`O4`、`O8`–`O12` 与双模族相容（**不满足 `O5`/`O6`/`O7`**） | **`[T]`** | §2（定理 2.1） |
| `O5`–`O7` 是唯一尚未排除的结构；16 维判据交给 辅助证明bot1 | **`[U]`**（未判定） | §2.2 |
| 分层反族：每个 `m` 都有 `t_Q=1/L`、`S_k\le5/6`、`\chi_{\rm zm}\in[1/4,1/2]` | **`[T]`** | §3（定理 3.1） |
| Hankel 秩 = 原子数；双模 ⟺ 二阶递推 | **`[T]`** | §4 |
| 排除固定族 ≠ `c` 下界；`c` 下界 ⟺ 支撑上缘 ⟺ C-2 | **`[T]`**（等价）；**`[U]`**（本体） | §3（推论 3.2） |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-14** | 算符级必要条件 12 条；`O1`–`O4`/`O8`–`O12` 是谱-范数型，`O5`–`O7` 是 4D 乘积结构型 | `[T]`（§1） |
| **V-GAPVAR-15** | 显式见证（`X=Z_2^2`、`\kappa=(1,e^{-1/L},1/4,1/4)`）：双模族可由 `F>0`、`T\succ0`、PF 唯一的算符数据实现；满足 `O1`–`O4`、`O8`–`O12`，**不满足 `O5`/`O6`/`O7`** ⇒ 除这三条外已列算符级条件不能排除它 | `[T]`（§2；`docs/AUDIT-THREEFORM-r1.md` §12 复核） |
| **V-GAPVAR-16** | 分层反族：对每个 `m\ge2` 存在 `m`-原子族 `t_Q=1/L`、`S_k\le5/6`、`\chi_{\rm zm}\in[1/4,1/2]` ⇒ 排除固定族不给 `c` 下界 | `[T]`（§3） |
| **V-GAPVAR-17** | 可实现性判据：`\operatorname{rank}H=m`；双模 ⟺ `K(t+2)=(e^{-\varepsilon}+\eta)K(t+1)-e^{-\varepsilon}\eta K(t)` | `[T]`（§4） |

**依赖声明.** `f`/`F`/`V`/PF 口径引自 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1、`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4；`v_k`/`\chi_{\rm zm}^{(k)}` 引自 `docs/AUDIT-THREEFORM-r1.md` §10.1；求和规则与夹链引自 `docs/THEOREM-machine-closed.md` (2.3)/(3.1) 与 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §2/引理 2.1；`(SD_0)\iff(CV)\iff(SDC_2^*)` 与 `\mu_Q=` 支撑顶引自 `docs/GAP-VAR-1-…md` 定理 3.1、`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1、C2-行列式对 `\mu_Q` 的更正。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-4*` → **0** 命中（本轮新建）；`glob docs/GAP-VAR-3*` → 1 命中（在盘）；`grep "反族"` @ `docs/GAP-VAR-3-ANTIFAMILY-ISOLATION.md` → 命中，用于逐字引 `S_k\le0.97`、`\Delta`、`t_Q=1/L`。工具状态 OK；`TOOL-FAIL` 0。
