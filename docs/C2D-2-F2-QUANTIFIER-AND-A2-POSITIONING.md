# C2D · 第 2 轮：**F2 更正**（`(★)` 的量词）+ A2 的定位：净增量、卡点、与 A1 的接口

> goal `goal-C2D-A2`（组目标「4D 纯 SU(2) 链收尾」· 阶段 2）· 第 2 轮 · 2026-11-29
> 状态: **`[T]`**（§1 F2 更正、§2 修正后的等价链、§3 逐字比对、§4 A2 净增量）+ **`[U]`**（缺口本身，§5）
> 前置: `C2D-1-FREDHOLM-ZERO-ORDER.md`、`AUDIT-C2-r33.md` §9.5/§10/§11.5、`FORK4-R61-THEOREM-36-ZN-LOWER-BOUND.md`、`C2R-1-RESOLVENT-SELF-CONSISTENCY.md`（只读）、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`INDEX-CANONICAL.md` §11.2
> 若本文件更正某结论：**更正** `C2D-1-FREDHOLM-ZERO-ORDER.md` 的 `(★)` 量词（原写 `\exists R\forall\beta\forall L`，**逻辑上严格强于 C-2**）；依据 `AUDIT-C2-r33.md` §9.5（F2）+ 纯逻辑；否证用 `[C]` 的渐近自由 + 非平凡性上界（**J1 更正后**，不再归给 `INDEX-CANONICAL.md` §11.2 的 `[T]` 墙）。`C2D-1` §1–§5 的定理不受影响。

---

## §0 首答（三句）

1. **F2 已修**：`(★)` 现在是 `\forall\beta>0\ \exists R(\beta)>1\ \forall L:\ \det(1-zT_L(\beta))>0\ \forall z\in(0,R(\beta))`。**旧写法必须改，但不是因为 §11.2 的墙**：它在**逻辑上严格强于** C-2（要求 `\inf_\beta m(\beta)\ge\log R>0`），**并在 C-3b 靶形下为假（`[C]`，J1 更正后）**——由渐近自由 `a(\beta)=C_a e^{-\gamma^*\beta}\beta^{q}\to0` 与非平凡性上界 `m_\text{phys}\le C` 得 `m_L=m_\text{phys}a\le Ca\to0` ⇒ `e^{m_L}\to1`。**⇒ 否证的依据是 `[C]`（C-3b 仍 `[U]`），逻辑上的必要性是 `[T]`；`O(1/(\beta L))` 是 `FORK5-R6` §2 的读法、标 `[C]`，`INDEX-CANONICAL.md` §11.2 原文不含此式。**
2. **A2 的定位（逐字比对后）**：修正后的 `(★)` 与 `FORK4-R61` 的 `\tilde Z_n` 缺口**是同一条估计**；**A2 不是 C-2 的独立第二证明**，它是**等价改写 + 定位 + 排除变体**。若行列式路先成（本轮不成），它也只能作为第二证明；现在它明确写出卡点供 A1 引用（§5）。
3. **A2 不能验证 `(E_\rho)`**：结构性原因——`\det` 只给全谱 `\{E_n\}`（本征值），**不给通道权重 `\{w_n\}`**；而 `(E_\rho)` 是 plaquette 通道测度 `\nu` 的 Stieltjes 对象（`a_0^{(L)}=\int E\,d\nu`、`b_1^2=m_2-a_0^2` 都含 `w_n`）。**⇒ A1 的 `(E_\rho)` 无法由行列式旁证。**

---

## §1 `[T]` F2 更正（逐处，带前后）

| # | 位置（`C2D-1`） | 原文 | 更正后 |
|---|---|---|---|
| 1 | §0 框（旧版 L32 → **本版 L33**） | `\exists R>1:\ \det(\cdot)>0\ \forall z\in(0,R),\ \forall\beta>0,\ \forall L` | `\forall\beta>0\ \exists R(\beta)>1\ \forall L:\ \det(\cdot)>0\ \forall z\in(0,R(\beta))` |
| 2 | §6.4 框（旧版 L209 → **本版 L214**） | 同上（`\quad` 间距版） | 同上 |
| 3 | §7 表（旧版 L230 → **本版 L236**） | 「量词次序 `\exists R\forall\beta\forall L`」 | 「量词次序 `\forall\beta\exists R(\beta)\forall L`（F2 已修）」 |
| 4 | §7.4 第 2 点（旧版 L245 → **本版 L251**） | 「`(\star)` 是 `\exists R\ \forall\beta\ \forall L`：…与墙不冲突」 | 「正确写法 `\forall\beta\exists R(\beta)\forall L`；**『`R` 与 `\beta` 无关』逻辑上过强、在 C-3b 靶形下为假（`[C]`）**」 |
| 5 | §0 L26、§4.2 条件 1（**本版 L143**）、§4.3 框（**本版 L151**）、§8 第 3 条（**本版 L263**） | `\inf_L`、`\exists m>0` 未显式逐 `\beta` | 均补「**固定 `\beta`**」（`m(\beta)`、`R(\beta)=e^{m(\beta)}`、`m'=m'(\beta)`） |
| 6 | 文件头（**本版 L10**） | —— | 追加 F2 更正横幅（指向本文件，含全名与图例） |

**未动**：`C2D-1` §2 的两条恒等式、§3 的零点阶 `=1`、§4 的零点结构、§5 的模态天花板——它们的证明不含 `\beta`-一致的 `R`。（`AUDIT-C2-r33.md` §9.5 也明确：`C2D-1` 定理 0.3 的「固定 `\beta`、`L`-一致」写法本来就是对的。）

---

## §2 `[T]` 修正后的等价链（量词写全，逐 `\beta`）

固定 `\beta>0`。以下等价：

$$\text{(a)}\quad \exists m(\beta)>0\ \ \forall L:\ \ \nu_{\beta,L}\big([0,m(\beta)]\big)=0;$$
$$\text{(b)}\quad \exists R(\beta)>1\ \ \forall L:\ \ \operatorname{Zeros}\big(\det(1-zT_L(\beta))\big)\cap\big(1,R(\beta)\big)=\varnothing;$$
$$\text{(c)}\quad \exists R(\beta)>1\ \ \forall L:\ \ \det\big(1-zT_L(\beta)\big)>0\quad\forall z\in(0,R(\beta));$$
$$\text{(d)}\quad \exists\gamma(\beta)>0\ \ \forall L\ \exists C_{\beta,L}<\infty\ \ \forall n\ge1:\ \ \tilde Z_n(\beta)-1\ \le\ C_{\beta,L}\,e^{-\gamma(\beta)n}.$$

**证明。** (a)⇔(b)：`E_n=\log z_n`、`z_n=1/\lambda_n`，零点全实 `\ge1`（`C2D-1` §4.1）。取 `R(\beta)=e^{m(\beta)}`。 (b)⇔(c)：`D` 在 `(0,1)` 上 `>0`、零点全实，故区间符号 `=` 无零点计数。 (c)⇒(d)：`\tilde Z_n-1=\sum_{k\ge1}e^{-nE_k}\le e^{-(n-1)\gamma}\sum_{k\ge1}e^{-E_k}=e^{\gamma}\operatorname{tr}\tilde T\,e^{-\gamma n}`，取 `C_{\beta,L}=e^{\gamma(\beta)}\operatorname{tr}\tilde T_L(\beta)`（迹类，`C2D-1` 引理 2.0）。 (d)⇒(a)：由 `e^{-nE_1}\le\tilde Z_n-1\le C_{\beta,L}e^{-\gamma n}` 得 `E_1\ge\gamma-\log C_{\beta,L}/n` 对一切 `n` ⇒ `m(\beta)=E_1\ge\gamma(\beta)`。∎

**推论 2.1（全称形式，C-2）。**
$$\text{C-2}\iff \forall\beta>0\ \exists m(\beta)>0\ \forall L:\ \nu_{\beta,L}([0,m(\beta)])=0 .$$
**`m` 与 `L` 无关、允许依赖 `\beta`**——这是 `CF430` §4 定理 4.1 的原义。

**注 2.2（常数不可省，一条精度补注）。** `AUDIT-C2-r33.md` §9.5 写的 `\forall\beta\exists\gamma(\beta)>0:\ \tilde Z_n-1\le e^{-\gamma(\beta)n}` 是**充分条件**、也是**操作靶**（常数取 `1` 最干净）。严格的**等价**写法要保留 `C_{\beta,L}`，或把 `n` 的起点放到 `n\ge n_0(\beta,L)=\log C_{\beta,L}/\gamma(\beta)`。**常数无害**：只要在某一个 `n` 上成立就已给出 `m\ge\gamma`（见 (d)⇒(a) 的第一步），故两种写法在「是否蕴含 C-2」上等价，差别只是记账。**结论不变，不撤回审计。**

**注 2.3（不存在 `\beta`-一致的 `R`）。** `\exists R>1` 与 `\beta` 无关 ⟺ `\inf_\beta m(\beta)\ge\log R>0`，**逻辑上严格强于** C-2（`[T]`）。它在 C-3b 靶形下为假（`[C]`）：`a(\beta)=C_a e^{-\gamma^*\beta}\beta^{q}\to0`、`m_\text{phys}\le C` ⇒ `m_L=m_\text{phys}a\le Ca\to0`，故 `e^{m_L}\to1`，无 `\beta`-一致 `R>1`。**（J1 更正：不再把 `m_L=O(1/(\beta L))` 归给 `INDEX-CANONICAL.md` §11.2——该墙原文只给 `\beta`-整、`\beta_*(L)` 与「环面谱」；`1/(\beta L)` 是 `FORK5-R6-VOTE-VERDICT-C.md` §2 的读法，标 `[C]`。）** 任何把它写成 `\beta`-一致的地方都必须按 F2 改写。

---

## §3 `[T]` 逐字比对：`(★)` 与 `FORK4-R61` 的缺口

| 层次 | 写法 | 出处 | 判 |
|---|---|---|---|
| 谱测度 | `\forall\beta\exists m(\beta)>0\forall L:\ \nu_{\beta,L}([0,m(\beta)])=0` | `CF430` §4 定理 4.1 条件 2 | `[T]`（等价目标） |
| 行列式 | `\forall\beta\exists R(\beta)>1\forall L:\ \operatorname{Zeros}(D_L)\cap(1,R(\beta))=\varnothing` | `C2D-1` §4 定理 4.1 + 本文件 §2 | `[T]`（等价改写） |
| 可和性恒等式 | `m(\beta)=-\lim_{n\to\infty}\frac1n\log\big(\tilde Z_n(\beta)-1\big)`，且 `m\ge-\frac1n\log(\tilde Z_n-1)\ \forall n` | `FORK4-R61` §2（归一化按 `C2D-1` §2.5） | `[T]`（恒等式） |
| 缺口 | `\forall\beta\exists\gamma(\beta)>0\forall L\forall n:\ \tilde Z_n(\beta)-1\le e^{-\gamma(\beta)n}`（或 §2(d) 的常数版） | 本文件 §2、§5 | **`[U]`** |

**逐字比对结论：缺口是同一句。** `\tilde Z_n-1=\sum_{k\ge1}e^{-nE_k}` 与 `FORK4-R61` 的 `Z_n-1` 只差真空因子（`C2D-1` §2.5 的更正）。**⇒ A2 不构成 C-2 的独立第二证明；`(★)` 与 `FORK4-R61` 的缺口是同一个估计，一条成了另一条就成。**

---

## §4 `[T]` A2 的净增量（不是第二证明，但有四件别处没有的东西）

1. **`FORK4-R61` 恒等式的独立第二证明。** `FORK4-R61` 用 `a_n:=\log\operatorname{tr}(T^n)` 的次可加性（Fekete）取极限；A2 用 **Cauchy–Hadamard + Pringsheim**：`-\log G(z)=\sum_{n\ge1}(\tilde Z_n-1)z^n/n` 的系数**全非负** ⇒ 收敛半径 `=e^{m}` 且奇点落在**正实轴** `z=e^{m}`（对数发散），故 `m=-\limsup_n\frac1n\log(\tilde Z_n-1)`。**两条不同机制给出同一恒等式 ⇒ 恒等式过独立核对。**（注意：这只核对**恒等式**，不产生估计。）
2. **零点阶定理（`C2D-1` §3）**：`\operatorname{ord}_{z=1}D=1` 对一切 `\beta>0,L`（正性 + Krein–Rutman）——「零点阶数有限」的**证明**，且为锐值。
3. **模态天花板（`C2D-1` §5）**：任何 `\sup_{|z|=r}|D|` 型估计最好只给 `m\ge\log[r/(\operatorname{tr}T-1)]`，`\operatorname{tr}T>2` 即封死；且它恰是矩型（`e_j=tr∧^jT` ↔ `Z_n`）。**⇒ Cauchy/Jensen/Rouché 变体整体排除，不必再试。**
4. **量词形状（本文件）**：把 C-2 写成逐 `\beta` 的行列式零点间隙，**排除**「`R` 与 `\beta` 无关」的加强版（它是假的）。

**A2 明确不给的三件**：(i) `(E_\rho)` 或任何自能界（见 §5.2）；(ii) 任何矩界（`CF430` 定理 4.2 排除）；(iii) `\beta`-一致的 `R`（注 2.3）。

---

## §5 `[U]` 卡点（供 A1 引用）

### 5.1 精确卡点（一句话，量词写全）

$$\boxed{\ \forall\beta>0\ \ \exists\gamma(\beta)>0\ \ \forall L:\qquad \tilde Z_n(\beta)-1\ \le\ C_{\beta,L}\,e^{-\gamma(\beta)n}\quad\forall n\ge1\ }$$
其中 `\tilde Z_n(\beta)=\operatorname{tr}(T_L(\beta)^n)/\rho(T_L(\beta))^n=Z(\Lambda_n)/\rho^n`（`n` 层 slab 的配分函数除真空因子），`C_{\beta,L}=e^{\gamma}\operatorname{tr}\tilde T_L<\infty`。

**等价的可核形式（本文件 §2(c)，最便于引用）：**
$$\forall\beta>0\ \ \exists R(\beta)>1\ \ \forall L:\quad \det\big(1-zT_L(\beta)\big)>0\quad\forall z\in(0,R(\beta)).$$

### 5.2 为什么 A2 内部产生不了它（三条，均为 `[T]`）

- **有限 `n` = 矩**：`\tilde Z_n-1` 对任何**有限** `n` 都只是谱的矩（Newton 恒等式：`\{Z_n\}\leftrightarrow\{e_j\}`），属 `CF430` 定理 4.2 排除类；且 `C2D-1` §6.3 的体积门槛要求 `n\gtrsim L^3`，短 slab 无信息。
- **模长 = 天花板**：`C2D-1` §5（`\sup_{|z|=r}|D|=D(-r)=\sum_j e_jr^j`）。
- **`\beta`-Taylor = 被墙禁**：`C2D-1` §7.4（固定 `L` 的 `\beta`-幂级数半径 `\le\beta_*(L)`，不可能给 `\beta`-一致结论）。

### 5.3 A1 可以怎么用 A2（两条，非循环）

1. **若 A1 证出 `(E_\rho)`**：由 `C2R-1-RESOLVENT-SELF-CONSISTENCY.md` §4.2 定理 4.2 得 C-2；**A2 可作为独立核对**——在固定 `\beta`、固定 `L` 上，把 `(E_\rho)` 给出的 `m` 与行列式第二零点 `z_2=e^{m}` 对照（数值作业交 `辅助证明bot1`，按 §7.7 打四维闸门）。**这是核对，不是 A2 自己的证明。**
2. **不能反向用**：A2 的 `(★)` 不蕴含 `(E_\rho)`（`(E_\rho)` 需要 `\nu` 的权重 `w_n`，`\det` 不含权重）；反过来 `(E_\rho)` 蕴含 C-2、因而蕴含 `(★)`（§2 的等价）。

---

## §6 状态与依赖声明

**`[T]`（本轮）**：F2 更正（`C2D-1` 六处）；修正后的等价链 §2（含常数精度补注 2.2）；`\beta`-一致 `R` 的不可能性（注 2.3）；`FORK4-R61` 恒等式的第二证明（§4.1）；A2 净增量清单（§4）。
**`[U]`**：§5.1 的缺口本身（= `FORK4-R61` 缺口）。
**依赖声明**：A2 与 A1 互不蕴含；`(E_\rho)` 不能由 `\det` 旁证（`w_n` 盲区）；**C-2 升 `[T]` 只能由 A1 的 a-ii 或另一条非矩、非模长、非 `\beta`-Taylor 的输入触发**，A2 不提供该输入。
**边界**：不碰 C-3b、不碰装配、不碰 A1 的推导；本文件无数值作业（`TOOL-FAIL` 0）。
