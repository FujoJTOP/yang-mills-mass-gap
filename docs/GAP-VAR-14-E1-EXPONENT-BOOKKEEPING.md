# GAP-VAR-14 · E1 的指数记账：`osc=40\beta`（场未吸收）/ `osc=2\beta`（场吸收）——与 `\gamma_*` 的三种判决

> goal `goal-77d839a8` · 第 66 轮（C 链；接 G247）· 2026-11-29
> 状态: **`[T]`**（§1 分裂与参考测度约束、§2 `osc` 精确值、§3 与 `\gamma_*` 的比较）+ **`[C]`**（HS 引理的指数口径：单因子 vs 平方）+ **`[U]`**（场吸收参考测度的 LSI；`(G1)`-unif；C-2）
> 前置: `docs/AUDIT-THREEFORM-r1.md` §15/§17.6–§17.9（E1 窄协议）、`docs/GAP-VAR-13-G1UNIF-DIRECT-LSI.md` §1、`docs/GAP-VAR-11-RADIAL-LSI-INVARIANCE.md` §3、`docs/C2D-VOTE-G231.md`、`research/cf/_gapvar_g3_1.py`
> 若本文件推翻了某结论：**不改任何判级**；本轮把 E1 的损失指数**算死**，并指出 C2 硬条件 (3) `2M\le\gamma_*\beta+o(\beta)`、`\gamma_*=3\pi^2/11=2.691710` 的判决**取决于指数口径**（单因子 `e^{-\mathrm{osc}}` vs 平方 `e^{-2\mathrm{osc}}`），两种口径给相反结论。

---

## §0 交付（逐条回答 Chief 四问）

1. **合法参考测度只有一族（`[T]`）**：E1 里的 `\mu_{\rm ref}` 必须 (i) LSI 已知、(ii) **支在同一个 `\{q_P<0\}` 上**（否则 `d\mu/d\mu_{\rm ref}` 在补集上恒 `0`，双向比较失效）。⇒ 唯一合法候选是**自由块**（`M=0`）：`\mu_{\rm ref}=\mu_{\beta,M=0}`，`\rho_{\rm ref}\ge\min(\rho_{\rm fiber},\rho_W)`（§16 张量化，`\beta`-一致）。**加场项后的测度 LSI 未知，不能当参考**（否则 `(MIX)` 被偷渡进参考测度）。
2. **`osc` 精确值（`[T]`）**：`\Phi:=\frac\beta2\sum_{i=1}^4\operatorname{Re}\operatorname{tr}(U_iM_i)`，`\|M_i\|\le5`（5 staple，每个 `\|\cdot\|\le1`）⇒ 每链 `\frac\beta2\operatorname{Re}\operatorname{tr}\in[-5\beta,5\beta]` ⇒ **`\mathrm{osc}(\Phi)=40\beta`**。故
   - **场未吸收**（参考 = 自由块）：`\log(d\mu/d\mu_{\rm ref})` 的振荡 `=40\beta`；HS 损失 `e^{-40\beta}`（单因子）或 `e^{-80\beta}`（平方口径）。
   - **场吸收**（参考 = 场加权且约束在 `q_P<0` 的测度）：剩余 `=-\beta(1-q_P)`，`1-q_P\in[0,2]` ⇒ **`\mathrm{osc}=2\beta`**；损失 `e^{-2\beta}`（单因子）或 `e^{-4\beta}`（平方）。
3. **与 `\gamma_*` 比较（`[T]` 算术 + `[C]` 口径）**：

| 情形 | `\mathrm{osc}/\beta` | 单因子 `e^{-\mathrm{osc}}` | 平方 `e^{-2\mathrm{osc}}` |
|---|---|---|---|
| A 场未吸收（唯一合法参考） | 40 | 40 > 2.692 ⇒ **不过**（差 14.86×） | 80 > 2.692 ⇒ 不过（29.7×） |
| B 场吸收（参考 LSI 未知） | 2 | 2 < 2.692 ⇒ **过**（余量 25.7%） | 4 > 2.692 ⇒ **不过**（1.49×） |

   ⇒ **A 在任何口径下都过不了 `\gamma_*`**；**B 只在单因子口径下过**，而 B 的参考测度 LSI 正是 `(MIX)`-型未知（等于把缺口搬家）。**故 E1 用「已证」的参考只给 `e^{-40\beta}`：C-2 可接受、C-3b 不可用**（与 §17.6 的风险登记一致）；**若想达 `\le2.69\beta`，必须先证「场吸收参考」的 LSI，而那仍是 `(MIX)`。**
4. **判级**：`osc` 与比较是 `[T]`；HS 指数口径（`e^{-\mathrm{osc}}` vs `e^{-2\mathrm{osc}}`）标 `[C]`（须链装师核 §15.3 的"平方"原意）；场吸收参考的 LSI `[U]`；`(G1)`-unif `[U]`；C-2 仍 `[U]`。

---

## §1 E1 的分裂与参考测度的合法条件（`[T]`）

块测度（`docs/GAP-VAR-13-…md` §1）
$$d\mu_{\beta,M}\propto e^{-\beta(1-q_P)}\,e^{\Phi(U,M)}\,d\mathrm{Haar}^4\,\mathbf 1_{\{q_P<0\}},\qquad \Phi:=\frac\beta2\sum_{i=1}^4\operatorname{Re}\operatorname{tr}(U_iM_i).$$

E1（`(HS-block-1)`）的比较形式：`\mu=\mu_{\rm ref}\cdot e^{\psi}/Z`，`\mathrm{osc}(\psi)=D` ⇒ `\rho_\mu\ge\rho_{\rm ref}\,e^{-D}`（**单因子口径**；平方口径为 `e^{-2D}`）。
**合法参考的三条要求**：(i) `\mathrm{supp}\,\mu_{\rm ref}\supseteq\mathrm{supp}\,\mu`（否则比值在 `\{q_P\ge0\}` 上为 `0`，双向界失效）；(ii) `\rho_{\rm ref}` 有显式下界且 `L`-无关、`\beta`-一致（或至多 `\beta`-依赖可算）；(iii) 不得把待证对象藏进参考（否则循环）。
⇒ 满足 (i)(ii)(iii) 的**唯一**候选是 `\mu_{\rm ref}=\mu_{\beta,0}`（自由块）：`\mathrm{supp}` 相同、`\rho_{\rm ref}\ge\min(\rho_{\rm fiber},\rho_W)`（张量化 `[T]`）、无场。
**不合法候选**：「场加权条测度」（把 `e^{\Phi}` 吸收进参考）——它的 LSI 就是 `(MIX)`（`GAP-VAR-13` §2.3），用它当参考等于循环。

---

## §2 `osc` 的精确计算（`[T]`）

`M_i` = 5 个 staple 之和，每个 staple 是 SU(2) 元素的乘积 ⇒ `\|M_i\|\le5`。对 Hermitian `M`，`\operatorname{Re}\operatorname{tr}(UM)\in[-2\|M\|,\,2\|M\|]`。故
$$\frac\beta2\operatorname{Re}\operatorname{tr}(U_iM_i)\in[-5\beta,\,5\beta]\quad\Rightarrow\quad \Phi\in[-20\beta,\,20\beta]\quad\Rightarrow\quad \boxed{\mathrm{osc}(\Phi)=40\beta.}$$

**A（场未吸收）**：`\psi=\Phi-\log E_{\rm ref}[e^{\Phi}]`，`\mathrm{osc}(\psi)=\mathrm{osc}(\Phi)=40\beta` ⇒ `\rho\ge\rho_{\rm ref}e^{-40\beta}`。
**B（场吸收）**：`\psi=-\beta(1-q_P)-\log(\dots)`，`1-q_P\in[0,2]` ⇒ `\mathrm{osc}(\psi)=2\beta` ⇒ `\rho\ge\rho_{\rm ref}^{(\Phi)}e^{-2\beta}`，但 `\rho_{\rm ref}^{(\Phi)}` 未知。

**部分吸收无中间态**：把 `\Phi` 的 `\theta` 份吸收，剩余振荡 `(1-\theta)40\beta`，再加 plaquette 残差 `2\beta`，总计 `(1-\theta)40\beta+2\beta`；要 `\le2.6917\beta` 需 `\theta\ge1-\frac{0.6917}{40}=0.9827`——「吸收 98.3% 的场」对应的参考测度与「吸收 100%」一样未知。⇒ **没有可用的中间分裂。**

---

## §3 与 `\gamma_*` 的比较与判决（`[T]` 算术）

`\gamma_*=3\pi^2/11=2.691710\ldots`。比值：
- A：`40/2.691710=14.86`（单因子）、`80/2.691710=29.72`（平方）⇒ **两个口径都不过**。
- B：`2/2.691710=0.743`（单因子，过、余量 25.7%）、`4/2.691710=1.486`（平方，**不过**，差 1.49×）。

⇒ **结论（对 item 3 的直接回答）**：
1. **用已证的参考（A）**：`2M=40\beta`，比 `\gamma_*` 差 14.86×（平方口径 29.7×）⇒ **E1 只给 `C-2`（固定 `\beta`、`L`-一致、正隙），不给 `C-3b` 速率**；与 `docs/AUDIT-THREEFORM-r1.md` §17 的风险登记逐字一致。
2. **形式上的「可达」构造（B）**：把整个场吸收进参考，残差只剩 `\beta(1-q_P)`，`2M=2\beta<\gamma_*\beta` ✓。**但它不是 E1 的成果**：参考测度的 LSI 正是 `(MIX)`（`GAP-VAR-13`）——缺口原地不动；而且**若按平方口径记账**，B 也过不了（`4\beta>2.69\beta`）。
3. **口径必须先定**：单因子与平方相差整整一个 `e^{-\mathrm{osc}}` 因子，直接翻转 B 的判决。请链装师核 `docs/AUDIT-THREEFORM-r1.md` §15.3「平方损失」的原意，并把 E1 协议里的记账式写成 `\rho\ge\rho_{\rm ref}e^{-\mathrm{osc}}` 或 `e^{-2\mathrm{osc}}` 的**一种**。

---

## §4 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 合法参考的唯一性（支在同 `\{q_P<0\}` 上 + LSI 已知 + 不循环）⇒ 自由块 | **`[T]`** | §1 |
| `\mathrm{osc}(\Phi)=40\beta`；`\mathrm{osc}(-\beta(1-q_P))=2\beta` | **`[T]`** | §2 |
| A 口径比较：`40\beta`（或 `80\beta`）vs `2.6917\beta` ⇒ 不过 | **`[T]`**（算术） | §3 |
| B 口径比较：`2\beta` vs `2.6917\beta` ⇒ 单因子过、平方不过 | **`[T]`**（算术）/ **`[C]`**（口径） | §3 |
| 场吸收参考的 LSI = `(MIX)` | **`[U]`** | §1/§3 |
| `(G1)`-unif、DG-BE 条件命题、C-2 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-45** | E1 合法参考唯一（自由块，支在同 `\{q_P<0\}` 上），故 `\mathrm{osc}=40\beta`、损失 `e^{-40\beta}`（单因子）⇒ 比 `\gamma_*` 差 14.86× ⇒ **E1 只给 C-2、不给 C-3b** | `[T]`（§1–§3） |
| **V-GAPVAR-46** | 若吸收整个场，残差 `\mathrm{osc}=2\beta` ⇒ 单因子口径下过 `\gamma_*`（余量 25.7%），但参考 LSI = `(MIX)`（缺口搬家）；平方口径下 `4\beta` 仍不过 | `[T]`/`[U]`（§2–§3） |
| **V-GAPVAR-47** | 指数口径（`e^{\pm\mathrm{osc}}` vs `e^{\pm2\mathrm{osc}}`）直接翻转 B 的判决，须链装师对 §15.3「平方损失」定死一种 | `[C]`（§3） |

**依赖声明.** 块测度与 `M_i` 界引自 `docs/GAP-VAR-13-G1UNIF-DIRECT-LSI.md` §1 与 `辅助证明bot1` 的 (G1)-unif 报告（`\|M_i\|\le5`）；自由块 `\rho_{\rm ref}` 的张量化与 `\rho_{\rm rad}\ge0.405` 引自 `docs/GAP-VAR-11-…md` §3、`docs/AUDIT-THREEFORM-r1.md` §16；E1 协议与风险登记引自同文件 §17.6–§17.9；`\gamma_*=3\pi^2/11` 承 C2-行列式硬条件 (3)（`docs/C2D-VOTE-G231.md`）。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-14*` → **0** 命中（本轮新建）；`grep "gamma|3\\\\pi\^2/11"` @ `docs/C2D-VOTE-G231.md` → 命中；`grep "square|平方|e\^{-2M}"` @ `docs/AUDIT-THREEFORM-r1.md` §15.3/§17.6 → 命中（口径原文）。`TOOL-FAIL` 0。
