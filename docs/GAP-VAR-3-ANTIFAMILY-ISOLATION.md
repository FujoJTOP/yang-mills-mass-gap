# GAP-VAR-3 · 反族隔离：真模型 `[T]` 结构逐条对表，以及「唯一能阻断反族的不等式 = 靶」

> goal `goal-77d839a8` · 第 57 轮（C 链；接 G66）· 2026-11-29
> 状态: **`[T]`**（§1 逐条对表、§2 判定、§3 双模反族与单模判别式、§4 四模型酸测）+ **`[U]`**（`c` 的 L-一致正下界 = C-2 本体）
> 前置: `docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §2/§4、`docs/C2-SHAPE-RESOLVENT-r2.md` §2–§4、`docs/AUDIT-THREEFORM-r1.md` §10.1、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §2/§3/§4、`docs/THEOREM-machine-closed.md` §0–§4、`docs/C2R-13-NONSYNC-COUPLING.md` §1.1、`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §1.2/§3.1、`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4
> 若本文件推翻了某结论：**不改任何判级**；本轮把「反族为什么能活」隔离成一条**唯一缺口**——反族满足全部已列 `[T]` 结构，唯一违反的是 `(SD_0)` 型的 **all-`t` 比值界**，而那条界与 `(CV)`/`(SDC_2^*)` 精确等价（§2）⇒ 它不能当新输入，就是靶本身。

---

## §0 交付（逐条回答 Chief 四问）

1. **逐条对表（§1）**：真模型当前 `[T]` 结构 15 条，反族**逐条满足**（含求和规则、`\chi` 夹链、定理 3.1–3.3、Ginibre `\ge0`、完全单调、`\Gamma_P\ge0`+耗散、`P` unital/PF/自伴）。**没有任何一条被违反**——这是本轮的关键读数，不是漏项。
2. **判定（§2）**：反族唯一违反的是**比值/衰减型**陈述：`K(1)/K(0)=e^{-1/L}`，故它违反一切 L-一致的正 `\theta`（`(SD_0)`/`(CV)`/`(SDC_2^*)`/`\theta^*_Q`）。⇒ **能阻断反族、且可能给 `c` 正下界的候选只有一条**：`\forall t\ \forall L:\ K_k(t+1)\le e^{-m}K_k(t)`（`m>0` 不依赖 `L`），它**就是 `(SD_0)`**，与 `(CV)`、`(SDC_2^*)` 精确等价（`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` 定理 3.1、`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1）⇒ **候选 = 靶，不是新输入**。
3. **可实现性（§3）**：单模反族在 Z₂ 台上的可实现性是**一条固定等式**（`K(D_fv_{k,c})=\mu D_f^{-1}v_{k,c}`），对真模型既无实现也无不可能性证明；但它**不是** `c` 下界的候选（§3.3 给出理由）。更强的是**双模反族**（定理 3.1）：它**严格**满足 `K(2)K(0)>K(1)^2`（`\log K` 严格凸）、`S_k\le0.97<1`、`\chi_{\rm zm}\approx1/4`（与真模型同量级）、`\lambda_n>0`（连 `T>0` 也满足），而 `t_Q=1/L\to0` ⇒ **连「严格性与多模性」都不能阻断它**。
4. **酸测（§4）**：free/M6 必须失败且恰好落在反族那一侧（`m\asymp1/L`）；2D YM 通过（它有自己的 `[T]` 隙，不靠矩结构）；单 plaquette `N/A`。判级不变：C-2 仍 `[U]`。

---

## §1 真模型 `[T]` 结构 × 反族逐条对表

**反族（承 `docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §4.2，逐字）**：对 `L\ge2`、`\beta\ge0`，`\varepsilon_L:=1/L`、`\chi(\beta):=e^{-\beta}`，

$$K^{(L)}_\beta(t):=(1-e^{-\varepsilon_L})\,\chi(\beta)\,e^{-\varepsilon_L t},\qquad t=0,1,2,\ldots;\qquad t_Q=\varepsilon_L=\frac1L .$$

| # | 真模型 `[T]` 结构（逐字/出处） | 判 | 反族 | 说明 |
|---|---|---|---|---|
| 1 | `T=M_fKM_f`、`K(u,u')=F(u\oplus u')`、`F>0`（Z₂ 试验台口径，`research/cf/_C2_mbeta_scan.py`） | `[T]`（台）/定义 | **⊘ 未实现** | 反族只给谱测度，不给 `(f,F)`；见 §3 |
| 2 | `T` 于 `L^2(\mu_0)` 自伴、`0\preceq T\preceq1`（C-1，`docs/CF1-…`） | `[T]` | ✓ | 谱 `\subset[0,1]` |
| 3 | `T\Omega=\Omega`、`\Omega>0`、PF 唯一真空（`docs/C2R-13-NONSYNC-COUPLING.md` §1.1） | `[T]` | ✓ | 取 `P\mathbf1=\mathbf1`，`\lambda=1` 单重 |
| 4 | 4D：`T\mathbf1\ne\mathbf1`（`V-C12-0`，`docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4） | `[T]` | ✓ | 与 `Q_c` 通道无关 |
| 5 | `P=\Omega^{-1}T\Omega` unital、保正、`\nu`-自伴、同谱 | `[T]` | ✓ | 构造即此 |
| 6 | `\nu=\Omega^2\mu_0` 为物理切片测度、`\|\Omega\|_{\mu_0}=1` | `[T]` | ✓ | 可配 `\Omega` |
| 7 | `Q_c=\Pi Q`、`K_k(t)=\|P^{t/2}v_{k,c}\|^2_\nu`（引理 1.1） | `[T]` | ✓ | 反族按此定义 |
| 8 | `K` 完全单调、`r(t)\uparrow\mu_Q`、`\log K` 凸（`docs/CF430-…md` 推论 1.1） | `[T]` | ✓ | 单指数；`\log K` 线性（凸的等号） |
| 9 | `\Gamma_P\ge0`（Kadison–Schwarz）+ 耗散恒等式 | `[T]` | ✓ | unital 即得 |
| 10 | Ginibre `M_{AB}\ge0`（`A\ne B`，`docs/THEOREM-machine-closed.md` §3） | `[T]`（外部输入） | ✓ | 取 `M_{AB}=0` 合法（`\ge0`） |
| 11 | `\sum_{t=0}^{L_t-1}K\le1`、`\int_0^\infty M_{A_0A_0}d\beta\le1`（同文件 (2.3)+(3.1)） | `[T]` | ✓ | `S_k=\chi`，`\int\chi d\beta=1`，**饱和** |
| 12 | `\chi_{\rm zm}=K(0)\le S_k\le\|\Gamma^{(k)}\|\le\chi^{({\rm all})}_L\le1`（`docs/CF430-…md` 引理 2.1） | `[T]` | ✓ | 取等 |
| 13 | 定理 3.1 `K(t)\le1/(t+1)`；3.2 低能权 `\le\varepsilon`；3.3 `\operatorname{Var}\le K(0)\le1` | `[T]` | ✓ | 3.2 界紧（至因子 `\chi`，单模在 `E=\varepsilon`） |
| 14 | 单链 vMF 条件律（`S^3`、`3/(2\kappa)`；`docs/C2R-13-…md` 引理 3.1 口径） | `[T]`（单链） | ⊘ 不适用 | 反族不是 Gibbs 测度，无单链条件律可言 |
| 15 | 规范形靶句 `\theta^*_Q=1-e^{-2t_Q}`（定义） | `[T]` | ✓ | `=1-e^{-2/L}` |
| — | **`(SD_0)`/`(CV)`/`(SDC_2^*)` 本体（L-一致正常数）** | **`[U]`** | **✗ 违反** | `K(1)/K(0)=e^{-1/L}\to1` |

**⇒ 读法（本轮核心）**：表中 15 条 `[T]` 结构**全部满足**，唯一空白是最后一行——而最后一行是**靶**，不是结构。⇒ 反族不是「钻了某条被忘掉的 `[T]` 约束的空子」；它是「`[T]` 结构只约束矩、不约束支撑上缘」的精确体现（与 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.2/推论 4.3 同一类别）。

---

## §2 判定：唯一能阻断反族的不等式 = `(SD_0)` = 靶

**命题 2.1（`[T]`）.** 对每个 `m>0` 与每个 `L>1/m`，反族满足

$$\frac{K^{(L)}_\beta(1)}{K^{(L)}_\beta(0)}=e^{-1/L}>e^{-m}
\qquad\Longrightarrow\qquad \text{它违反一切 }L\text{-一致的正 }\theta\ (\theta\le1-e^{-m}).$$

**证明.** `K(1)/K(0)=e^{-\varepsilon_L}`；`L>1/m` ⇒ `1/L<m` ⇒ `e^{-1/L}>e^{-m}`。而 `(SD_0)` 以 `\theta` 成立等价于 `K(t+1)\le(1-\theta)K(t)` 对一切 `t`（`\mu_Q\le1-\theta`，`docs/GAP-VAR-1-…md` §2.1），取 `t=0` 即 `e^{-1/L}\le1-\theta`，不可能对固定 `\theta>0` 与所有 `L` 成立。`(CV)`/`(SDC_2^*)` 由等价性同样失败。∎

**命题 2.2（`[T]`，分类）.** 反族满足下列三类**全部**：(i) 能量门限型 `\sum_{E_n\le e}w_n\le e`（定理 3.2 的类；本族在门限 `e=\varepsilon_L` 处紧至因子 `\chi`）；(ii) `\lambda^t`-可加型 `\sum_tK(t)\le1`、`K(t)\le1/(t+1)`、`\operatorname{Var}\le K(0)\le1`（§1 表逐条）；(iii) `\chi` 夹链与 Ginibre `M_{AB}\ge0`。而它**违反且只违反**形如 `K(t+1)\le c\,K(t)`（`c<1`、`L`-一致）的比值型陈述（命题 2.1）。⇒ **能阻断反族的只有比值/支撑型；其中唯一的 `[T]` 陈述是 `(SD_0)`。**

**⇒ 结论（item 2 的回答）**：候选的精确形式是

$$\boxed{\ \forall\beta\ \exists m(\beta)>0\ \forall L\ \forall t\ge1:\quad K_k^{(L,\beta)}(t+1)\ \le\ e^{-m(\beta)}\,K_k^{(L,\beta)}(t)\ }\qquad\Longleftrightarrow\qquad (SD_0)\ \Longleftrightarrow\ (CV)\ \Longleftrightarrow\ (SDC_2^*)\ \Longleftrightarrow\ \text{C-2}.$$

**它需要的新引理 = `(SD_0)` 的证明**；**它等价于 `(SDC_2^*)` 本身**（`docs/C2-SHAPE-RESOLVENT-r2.md` §4.1），故**不是**「更弱的充分条件」，不能当输入。C-2 仍 `[U]`。

---

## §3 特别核：反族的可实现性与「单模判别式」

### §3.1 Z₂ 台上的精确形状（`[T]`）

`L=(2,2,1)` 的空间链数 `3L^{d_s}=12`，故 `X=(Z_2)^{12}`；`M_f=\operatorname{Diag}(f)`、`f=e^{-V/2}>0`；`K` 是卷积算子（核 `F(u\oplus u')`），被 WHT 对角化。于是

$$T=D_fKD_f,\qquad P=\Omega^{-1}T\Omega .$$

单模条件（即反族在真模型上「实现」的精确含义）是：`v:=v_{k,c}` 满足 `Tv=\mu v`，等价于**一条不含自由参数的等式**

$$K\big(D_f v_{k,c}\big)\ =\ \mu\,D_f^{-1}v_{k,c}\qquad\Big(\mu=e^{-1/L}\text{ 若要对齐反族}\Big).$$

给定 `(f,F)`（由同一 Wilson 作用量与同一 `\beta` 固定），左侧是确定的——**这是可数值否证的命题，不是设计问题**。

### §3.2 单模判别式（`[T]`，一步 Cauchy–Schwarz）

$$\Delta:=\frac{K(2)}{K(0)}-\Big(\frac{K(1)}{K(0)}\Big)^2=\frac{K(2)K(0)-K(1)^2}{K(0)^2}\ \ge\ 0,\qquad \Delta=0\iff\text{谱支撑是单点}.$$

（`\sum w_n\lambda_n^2\sum w_n-\big(\sum w_n\lambda_n\big)^2=\sum_{n<m}w_nw_m(\lambda_n-\lambda_m)^2\ge0`。）⇒ 反族有 `\Delta=0`；真模型若 `\Delta>0` 则**不是**单模。但 `\Delta>0` **不**给 `c` 下界——见下条。

### §3.3 双模反族（定理 3.1，`[T]`）：严格性与多模性都不是阻断点

取 `a=1/2`、`\delta=1/4`、`\eta=1/4`、`\varepsilon_L=1/L`，令（两原子，**均 `>0`**，故连 `T>0`/`\lambda_n>0` 也满足）

$$K^{(L)}(t)=a\varepsilon_L\,e^{-\varepsilon_Lt}+\delta\,\eta^{\,t},\qquad t=0,1,2,\ldots;\qquad t_Q=\varepsilon_L .$$

逐条核验（`\lambda_1=e^{-\varepsilon_L}\in[0.6,0.9]`、`\lambda_2=\eta=1/4`）：

| 性质 | 值 | 判定 |
|---|---|---|
| 完全单调、`\lambda_n>0`（`T>0`/PF 有限性） | 两正原子 | ✓ |
| `S_k=\sum_tK=a\frac{\varepsilon_L}{1-e^{-\varepsilon_L}}+\frac{\delta}{1-\eta}\le0.97`（`L\ge2`） | 求和规则 `\le1` | ✓ **严格** |
| `\chi_{\rm zm}=K(0)=a\varepsilon_L+\delta\in[1/4,1/2]` | 与真模型同量级 | ✓ |
| `\Delta=K(2)K(0)-K(1)^2=a\varepsilon_L\delta(\lambda_1-\lambda_2)^2>0` | `\log K` **严格**凸 | ✓ **严格** |
| `t_Q=\varepsilon_L=1/L\to0`、`c_L=2(\cosh(1/L)-1)\to0` | 靶 | **失败** |
| 定理 3.1（`K\le1/(t+1)`）、3.2（低能权 `\le\varepsilon`）、3.3 | — | ✓（3.2：模态 1 在 `E=\varepsilon_L`，权 `a\varepsilon_L\le\varepsilon_L`） |

**⇒ 定理 3.1（`[T]`）.** 存在**严格**（`\Delta>0`、`S_k<1`）的 L-族满足全部已列 `[T]` 结构与求和规则，而 `t_Q\to0`。⇒ **「真模型不是单模」（`\Delta>0`）与「`\log K` 严格凸」都不足以给 `c` 下界**；阻断必须来自**支撑上缘**（`\mu_Q\le e^{-m}`）。

**⇒ 对 §3.1 的实现性判定**：无论 `Tv=\mu v` 对真模型成立与否，都**不产生** `c` 的下界：若成立，只说明该 `L` 是单模（于是 `t_Q` 恰好等于一个可算数，仍可能 `\asymp1/L`）；若不成立，只排除**这一个**测度，不排除 §3.3 的双模族（`\Delta>0` 的那一侧）。⇒ **可实现性不是 `c` 下界的候选**；候选仍只有 §2 的 `(SD_0)`。

---

## §4 四模型酸测（`[T]`，判据承 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2）

| 模型 | 精确事实 | 反族一侧的读数 | 判定 |
|---|---|---|---|
| 无质量自由场 | `m=0`，`t_Q\asymp1/L`（`docs/AUDIT-THREEFORM-r1.md` §6） | 正是反族形状 | 必须失败 ✓（任何 L-一致 `c>0` 为假） |
| M6 | `G''>0` 而 `m=0` | `t_Q=0` | 必须失败 ✓ |
| 2D YM | `m=3g^2/8>0`、L-一致 | 有自己的 `[T]` 隙，不靠矩结构 | 通过 ✓（反族不覆盖它） |
| 单 plaquette | 无标度 | — | `N/A` |
| 正控：有质量自由场 | `m>0` | `t_Q=m` | 通过 ✓ |

**判别力边界**：酸测只判「靶句是否对、是否对 free/M6 失效」；它**不能**判反族属于哪一侧（反族不是模型）。反族的地位是「与 `[T]` 结构相容的谱测度」，酸测在此处的作用是确认：`m\asymp1/L` 这一侧确实被 free/M6 实现，故矩结构不能排除它。判级不变。

---

## §5 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 15 条 `[T]` 结构 × 反族逐条对表（全部满足） | **`[T]`** | §1 |
| 反族唯一违反 = `(SD_0)` 型 all-`t` 比值 | **`[T]`** | §2（命题 2.1） |
| 候选阻断不等式 = `(SD_0)`，且 ⟺ `(SDC_2^*)` ⟺ C-2 | **`[T]`**（等价）；**`[U]`**（本体） | §2（命题 2.2） |
| 单模判别式 `\Delta=K(2)K(0)-K(1)^2\ge0`，`\Delta=0\iff` 单模 | **`[T]`** | §3.2 |
| 双模反族：严格 `\Delta>0`、`S_k=3/4<1`、`t_Q=1/L\to0` | **`[T]`** | §3.3（定理 3.1） |
| `Tv=\mu v` 的可实现性 | **`[U]`（未判）** | §3.1；不是下界候选（§3.3） |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-10** | 反族隔离表：15 条 `[T]` 结构逐条满足，唯一空白是靶自身；无需再找「被忘掉的约束」 | `[T]`（§1） |
| **V-GAPVAR-11** | 唯一能阻断反族的不等式 = `(SD_0)` 的 all-`t` 比值界 = `(SDC_2^*)` = C-2；不存在更弱的阻断式 | `[T]`（§2） |
| **V-GAPVAR-12** | 单模判别式 `\Delta\ge0`，`\Delta=0\iff` 单模；**严格化不给下界**（双模反族） | `[T]`（§3.2/§3.3） |
| **V-GAPVAR-13** | 双模反族（`a=1/2,\delta=1/4,\eta=1/4`，两正原子）：`S_k\le0.97<1`、`\Delta>0`、`\chi_{\rm zm}\approx1/4`、`t_Q=1/L` | `[T]`（§3.3） |

**依赖声明.** `T=M_fKM_f`/`F>0`/PF 口径引自 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1 与 `docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4；`v_k`/`\chi_{\rm zm}^{(k)}` 引自 `docs/AUDIT-THREEFORM-r1.md` §10.1；求和规则与 `\chi` 夹链引自 `docs/THEOREM-machine-closed.md` (1.1)/(2.3)/(3.1)/(4.1) 与 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §2/§3/§4；`(SD_0)\iff(CV)\iff(SDC_2^*)` 引自 `docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` 定理 3.1 与 `docs/C2-SHAPE-RESOLVENT-r2.md` §4.1；反族首版引自 `docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §4.2。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：工具 `glob`/`grep` 状态 OK；`glob docs/GAP-VAR-3*` → **0** 命中（此前无同名文件，故本轮从零写）；`grep GAP-VAR-3 @ docs/*.md` → 1 命中（仅 `docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §6 的旧计划句，与本文件无关）；`TOOL-FAIL` 0。
