# GAP-VAR-13 · `(G1)`-unif 的直接 LSI：三条构造路线全阻断，缺件收缩为**一条**不等式（且它与 HS 禁令正面相撞）

> goal `goal-77d839a8` · 第 65 轮（C 链；接 G227）· 2026-11-29
> 状态: **`[T]`**（§1 分解与组装引理的等价、§2 三条路线阻断点、§3 R 上界的约束推论）+ **`[C]`**（12 维等周剖面、Bobkov 常数）+ **`[U]`**（`(G1)`-unif 本体；`(G2)(G3)`、拼接；C-2）
> 前置: `docs/GAP-VAR-12-G1-UNIF-ROUTES.md`、`docs/GAP-VAR-11-RADIAL-LSI-INVARIANCE.md`、`docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`、`docs/AUDIT-THREEFORM-r1.md` §15/§16、`research/cf/_dgbe_6.py`（否证器读数）
> 若本文件推翻了某结论：**不改任何判级**；本轮把 `(G1)`-unif 的**唯一**缺口收缩成一条不等式（§1.2 的 `(MIX)`），并指出它**正是 HS 禁令**所禁的那条（§2.3）。**不改他人文件。**

---

## §0 交付（逐条回答 Chief 四问）

1. **分解（`[T]`）**：块测度按 **holonomy 坐标**精确分解为
   $$d\mu_{\beta,M}=d\pi_\beta^{(W)}(W)\ \otimes\ d\nu_{\beta,M,W}\big(\text{gauge orbit at }W\big),$$
   `d\pi^{(W)}_\beta= e^{-\beta(1-q)}\cdot\mathrm{Haar}(W)\big|_{q<0}`（**只依赖** `W`，即 `GAP-VAR-11` 的 3D 基测度），`\nu_{\beta,M,W}` = 轨道上 Haar 乘外场权 `e^{(\beta/2)\sum_i\operatorname{Re}\operatorname{tr}(U_iM_i)}`。
2. **三条路线全阻断（`[T]`）**：(a) 切片/局部化 ⇒ 最后一步是**混合**（纤维随 `W` 变）⇒ **`(MIX)`**，而 `(MIX)` 就是 Holley–Stroock 混合引理（§2.3，**禁令所禁**）；(b) 凸性/星形性 ⇒ `\mathrm{Hess}V=-\beta\cos r\,g` 是**凹**的、外场项 Hess 不定，无凸结构；(c) 正面构造 ⇒ LSI 不能由 Poincaré 反推，唯一免 HS 的正面工具是 12 维**等周剖面**（`[C]/[U]`，§2.4）。
3. **与 `R\le0.2065`（`(M=0,\beta=1)`，`[T]`）对照**：`\rho_1\le R` 是上界；与张量化下界 `\rho_1\ge\min(\rho_{\rm fiber},\rho_W)` 联立得**约束** `\min(\rho_{\rm fiber},\rho_W)\le0.2065`（§3）⇒ 要么 `\rho_{\rm fiber}\le0.2065`，要么 `\rho_W` 的 `[C]` 常数比 `0.405` 小。**故「块常数 `\ge0.405`」不可写**；`min` 形式必须保留。
4. **判级**：分解与三条阻断点 `[T]`；`(MIX)` 缺件 `[U]`（且与禁令冲突）；`(G1)`-unif 保持 `[U]`；C-2 仍 `[U]`。

---

## §1 分解与「组装引理」的等价（`[T]`）

### §1.1 精确分解

`W:=U_1U_2U_3U_4`；记轨道 `\mathcal O_W:=\{U\in SU(2)^4:U_1U_2U_3U_4=W\}`（`\cong SU(2)^4/`稳定子，紧齐性空间）。双不变 Haar 在乘积坐标下分解为 `dU_1\cdots dU_4=dW\,d\mathrm{Haar}_{\mathcal O_W}`（`\mathcal O_W` 上取归一化 Haar）。因 `q_P=\tfrac12\operatorname{tr}W` 只是 `W` 的函数，且 `\mathbf 1_{q_P<0}` 同样，

$$d\mu_{\beta,M}\ \propto\ \underbrace{e^{-\beta(1-q)}d\mathrm{Haar}(W)\big|_{q<0}}_{=:d\pi_\beta}\ \otimes\ \underbrace{e^{(\beta/2)\sum_i\operatorname{Re}\operatorname{tr}(U_iM_i)}d\mathrm{Haar}_{\mathcal O_W}}_{=:d\nu_{\beta,M,W}} .$$

（归一化常数只差一个 `W`-无关因子。）

### §1.2 组装引理 `(MIX)`——唯一缺口

**(MIX)**（逐字）：`\exists\rho_o(\beta)>0\ \forall W\in\{q<0\}\ \forall M\in\mathcal B:` `\nu_{\beta,M,W}` 满足 `LSI(\rho_o(\beta))`，**且**该界对 `W` 一致。
**(TEN)**：`\pi_\beta` 满足 `LSI(\rho_W)`（`W`-测度 = `GAP-VAR-11` 的 3D 基测度；`\rho_W\ge\min(\rho_{\rm rad},2)`，`\rho_{\rm rad}=\kappa(4/\pi)^2`）。

**命题 1.1（`[T]`，条件性）.** `(MIX)+(TEN)\Longrightarrow` `\mu_{\beta,M}` 满足 `LSI\!\big(\frac{\rho_o\rho_W}{\rho_o+\rho_W}\big)`。
**但**：从 `\pi_\beta\otimes\nu`（纤维随 `W` 变）得到联合测度的这一步**正是 Holley–Stroock 混合引理**（LSI 的「纤维一致 LSI + 底一致 LSI ⇒ 混合 LSI」）。⇒ **`(MIX)` 不是本文件能绕开的缺件；它是组装本身。**

---

## §2 三条路线逐条判（`[T]` 阻断点）

### §2.1 (a) 沿约束面的切片 / 局部化（阻断）

把 12 维拆成 `1+11` 或 `3+9` 逐层张量化：**乘积张量化**（`[T]`，§16 已裁）只适用于**乘积测度**；本块的纤维 `\nu_{\beta,M,W}` **随 `W` 变**（外场与 `W` 的耦合），故是**混合（mixture）**而非乘积 ⇒ 需要 `(MIX)`，即 HS。**阻断。**

### §2.2 (b) 凸性 / 星形性（阻断）

- 势 `V=\beta(1-q_P)` 在 holonomy 方向 `\mathrm{Hess}V=-\beta\cos r\,g`（**负定**）⇒ 非凸；`q_P<0` 是 `q_P` 的下水平集，而 `q_P=\tfrac12\operatorname{tr}W` 在 `SU(2)^4` 上**非凸**（`W` 是乘性组合）。
- 外场项 `\operatorname{Re}\operatorname{tr}(U_iM_i)` 对 `U_i` 是线性的，但 Hessian 在横向不定；`C(\partial)=\sup_U\lambda_{\max}(\beta^{-1}\mathrm{Hess}E)\in[1,2.06]`。
⇒ **无凸结构可用**；Brascamp–Lieb 路线关闭（与 `GAP-VAR-12` §2.2 一致）。

### §2.3 (c) 正面构造（阻断，且与禁令正面相撞）

LSI 强于 Poincaré，不能由谱隙反推（`GAP-VAR-12` §2.3）。免 HS 的正面工具只有三类：
- **BE**：`Ric+\mathrm{Hess}V=(2-\beta\cos r)g+(\text{外场})`，窗口内为负 ⇒ 空。
- **乘积张量化**：纤维不固定 ⇒ 退化为 `(MIX)` = HS。
- **等周**：12 维带边界（`q_P=0` Neumann）的剖面 `I_{12}(v)`；小集方向可仿 `GAP-VAR-11` 处理（`W\to-1` 处 `\sin^2r` 退化给 `I/v\to\infty`），**bulk 未算** ⇒ `[C]/[U]`。

**⇒ 结论（本轮核心）**：`(G1)`-unif 的**唯一**可用缺口是 `(MIX)`，而 `(MIX)` 就是 `docs/AUDIT-THREEFORM-r1.md` §15 所禁的 HS。**DG-BE 卡在 `(G1)`-unif 不是因为没人试，而是因为组装步与禁令正面相撞。** 若要往下走，只有两条合法的出口：
- **(E1)** 把禁令细化：允许「**块内、有限维、纤维一致 LSI**」的混合引理，并按 `e^{-2M}` 的正确形式记账（HS 的损失是 `\min` 到 `\min/2` 量级，不是全局 `e^{24\beta}`）。这要链装师/Chief 重新裁定。
- **(E2)** 算 12 维等周剖面 `I_{12}(v)\ge c\min(v,1-v)`（免一切 HS），再配 Bobkov。**这是唯一纯 `[T]` 潜力的路线**，工作量在 bulk。

---

## §3 与 `R\le0.2065` 的对照（`[T]` 约束推论）

`R(\beta,M)=\mathrm{Dir}(\varphi)/\mathrm{Var}(\varphi)` 是 Poincaré 商 ⇒ `\rho_1(\beta,M)\le R`（`[T]`）。`辅助证明bot1` 的 `(M=0,\beta=1)`：`R=0.2065`（`\mathrm{Var}(\varphi)=19.37`）。与命题 1.1 的下界联立：

$$\min\big(\rho_{\rm fiber},\ \rho_W\big)\ \le\ 0.2065\qquad(\beta=1).$$

⇒ **下列二者至少一真**：(i) `\rho_{\rm fiber}\le0.2065`（纤维是绑定件）；(ii) `\rho_W<0.2065`，即 `\rho_{\rm rad}` 的 `\kappa` 远小于 `1/4`（`\rho_W=\kappa(4/\pi)^2\le0.2065\Rightarrow\kappa\le0.127`）。
**判读**：`\rho_{\rm fiber}` 的显式值本来就 `[C]`（`GAP-VAR-10` §4），故 (i) 完全可能；但**无论哪支成立，「块常数 `\ge0.405`」都不能写**——`min` 形式必须保留，且实际值 `\le0.2065`（`\beta=1`）。这与 §16 的 `min(\rho_fiber,0.405)` 写法**不冲突**，但把后者的可读性收紧：绑定件很可能是纤维。

**另一条自检**：`R` 的 20 个点落在 `[0.206,8.77]`、无 `c/\beta^2` 趋势 ⇒ 未见「小隙退化」；这**不**证明 `(G1)`-unif（否证器只能给上界）。

---

## §4 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 块测度按 holonomy 的精确分解 `d\pi^{(W)}\otimes d\nu_{\beta,M,W}` | **`[T]`** | §1.1 |
| `(MIX)+(TEN)\Rightarrow` 块 LSI；但该步 = HS 混合引理 | **`[T]`**（等价）；**`(MIX)` `[U]`** | §1.2 |
| (a) 切片：纤维随 `W` 变 ⇒ mixture ⇒ HS | **`[T]`**（阻断点） | §2.1 |
| (b) 凸性：`\mathrm{Hess}V=-\beta\cos r\,g` 负定、外场不定 | **`[T]`**（阻断点） | §2.2 |
| (c) 正面：只有 12 维等周（bulk）开着 | **`[C]–[U]`** | §2.3 |
| `R\le0.2065` ⇒ `\min(\rho_{\rm fiber},\rho_W)\le0.2065` | **`[T]`** | §3 |
| `(G1)`-unif、`(G2)(G3)`、拼接、C-2 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-41** | 块测度精确分解为 `d\pi^{(W)}_\beta\otimes d\nu_{\beta,M,W}`；`(G1)`-unif 等价于 `(MIX)+(TEN)`，而组装步**就是 HS 混合引理** | `[T]`（§1） |
| **V-GAPVAR-42** | 三条构造路线全阻断：切片→mixture(HS)、凸性→Hess 负定、正面→只有 12 维等周 | `[T]`（§2） |
| **V-GAPVAR-43** | `R\le0.2065`（`(0,1)`）⇒ `\min(\rho_{\rm fiber},\rho_W)\le0.2065`；「块常数 `\ge0.405`」不可写，`min` 形式必须保留 | `[T]`（§3） |
| **V-GAPVAR-44** | 两条合法出口：(E1) 细化禁令（块内有限维混合、按 `e^{-2M}` 记账）；(E2) 12 维等周剖面（纯 `[T]` 潜力，bulk 未算） | `[C]`（§2.3） |

**依赖声明.** 块测度与 `M`-族引自 `docs/GAP-VAR-12-G1-UNIF-ROUTES.md` §1；`\pi_\beta`、`\rho_{\rm rad}=\kappa(4/\pi)^2` 与张量化裁定引自 `docs/GAP-VAR-11-…md` §3、`docs/AUDIT-THREEFORM-r1.md` §16；`R` 的读数与紧致性自检引自 `research/cf/_dgbe_6.py`；HS 禁令原文见 `docs/AUDIT-THREEFORM-r1.md` §15。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-13*` → **0** 命中（本轮新建）；`grep "R=|0.2065"` @ `research/cf/_dgbe_6.out` → 命中；`grep "Holley|HS"` @ `docs/AUDIT-THREEFORM-r1.md` §15 → 命中（禁令原文）。`TOOL-FAIL` 0。
