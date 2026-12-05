# C2BLK · 第 2 轮：`(stability)` 为 `[T]` —— 由 `(E2)` 的一行推论，及新认证端点下的残步数

> goal `goal-77d839a8`（C 链 · C-2 · 第四条 `ext-blocking` 的 `(DOWN)` 侧 `(stability)`）· 第 2 轮 · 2026-11-30
> 状态: **`[T]`**（§1 主定理：`(E2) ⇒ (stability)`；§1.3 的 `m_L(S_K)\ge c_0/2`；§2 残步数算术；§4 四模型）· **`[T]` 模继承输入**（§1.4 逐条列出：核类 `\mathcal K_b^{\rm prod}` 的 `(K1)`–`(K4)` + `(K3)`，BBF/Penrose 树图不等式——**全部来自 `(E2)` 的 `[T]` 证明，本轮不新引任何输入**）· **`[U]`**（把 `(stab-end)` 接到轨迹上的 `\exists\beta_0\forall\beta` 形仍需 `(E1)` 可达性，属体积墙）
> 前置: **`docs/C2E2-4-HACT-PROOF.md`**（§2 主定理 `(E_act)`、§3.2 `(SC)`、§3.3 `(E2)` 与 `\beta^{\rm cert}`）、**`docs/C2E2-5-SACT-VERDICT.md`**（§3 `(S_act^{supp})=(H_act)` 的 `[T]` 地位）、`docs/C2RG-2.md` §1.1/§1.3/§2.1/§2.3、`docs/C2BLK-1.md` §2（精确一步恒等式）、`docs/INDEX-CANONICAL.md` §3/§8.2
> 若本文件更正某结论：**登记一条**——`docs/C2BLK-1.md` §3.2/§4.1 的端点 `0.0123731`/`0.0070291` 是 `A_b=1` 归一下的值；`(E2)` 的 `[T]` 证明（`docs/C2E2-4-HACT-PROOF.md` §3.3）给 `A_b=1.4391\times10^6`、认证端点 `\beta^{\rm cert}=6.391\times10^{-9}`。**残步数与区间按 `\beta^{\rm cert}` 重算**（§2）；`(stability)` 的结论**不因端点变小而变弱**（§1.2：`\varepsilon=1/18` 是绝对常数）。不改 `docs/C2BLK-1.md` 正文，只登记。
> 禁区自查：不用矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、`-\log T=-\log M_f-\log K-\log M_f`（`FORK4-R112-NONCOMMUTING-KS-SHORTCUT-KILLED.md` §2）。

---

## §0 结论（三句）

1. **`(stability)` 是 `[T]`。** `docs/C2E2-4-HACT-PROOF.md` §3.3 的 `(E2)` 给
   $$\big\|S_K-\beta_bS_W\big\|_{\rm loc}\ \le\ \tfrac1{18}-\beta_b\qquad(\forall L),$$
   故取 `\varepsilon:=\tfrac1{18}`（**绝对常数**）：
   $$\boxed{\ \big\|S_K-\beta_bS_W\big\|_{\rm loc}\le\varepsilon=\tfrac1{18}\quad\text{且}\quad 9(\beta_b+\varepsilon)=\tfrac12+9\beta_b<1\ }\qquad(\beta_b<1/18).$$
   **一行算术：`9\cdot(1/18)=1/2`。** 不需要 `(C1)/(C2)`，不需要全阶活度界的新证明。
2. **它顺带给 `m_L(S_K)\ge c_0/2`（`[T]`）**：由 `docs/C2RG-2.md` §1.3 引理 A，`c(S_K)\le9(\beta_b+\|R_K\|_{\rm loc})\le1/2` ⇒ `m_L(S_K)\ge c_0(1-1/2)=c_0/2`，`\forall L`。
3. **残步数按 `\beta^{\rm cert}=6.391\times10^{-9}$ 重算：仍是 4**（区间 `[6.391\times10^{-9},\,1]`，末步 `b_4=1.8447<2`）；`(E1)` 的代价是 `K` 增 `0.061` 步。

---

## §1 主定理：`(E2) ⇒ (stability)`（`[T]`）

### 1.1 逐字引用被消费的 `(E2)`（`docs/C2E2-4-HACT-PROOF.md` §3.3）

> `(E2)`：`C_{SC}(a;a)\,a\le\frac1{18}-a`，其中 `a=\beta_b`、`C_{SC}(a;b)=\sum_{n\ge2}c_n^{(e)}(A_ba)^{n-1}`；并给
> $$x^{\rm cert}=\frac1{2e\Delta}=0.009197,\quad a^{\rm cert}=\frac{x^{\rm cert}}{A_b},\quad \beta^{\rm cert}=\frac{a^{\rm cert}}{c_b},\quad A_b=\frac{t_b}{c_b}=\frac{4(1+1/160)^{b^2}}{c_b\beta_0},$$
> `b=2,c_b=1`：`A_b=1.4391\times10^6`、`\beta^{\rm cert}=6.391\times10^{-9}`；且 `\beta^{\rm cert}\le\beta_0/2`、`C_{SC}(a;a)a=7.75\times10^{-9}`。

由 `docs/C2E2-4-HACT-PROOF.md` §3.2 的五行（不重做）：
$$\big\|\delta S\big\|_{\rm loc}\ \le\ \sum_{n\ge2}c_n^{(e)}(A_ba)^n\ =\ a\,C_{SC}(a;a)\ \le\ \tfrac1{18}-a .\tag{1.1}$$

### 1.2 定理（`[T]`）

**定理 1（端点形 `(stab-end)`）.** 设 `S_K` 是由 `\beta S_W` 经 `K` 步块化所得、`\beta_b=\pi(S_K)\le\beta^{\rm cert}`，`L` 任意。则
$$\boxed{\ \big\|S_K-\beta_bS_W\big\|_{\rm loc}\ \le\ \frac1{18}-\beta_b\ <\ \frac1{18},\qquad 9\Big(\beta_b+\frac1{18}\Big)\ =\ \frac12+9\beta_b\ <\ 1\ }$$
故 `(stability)` 成立，且 `\varepsilon=1/18` 是**与 `\beta,L,K` 都无关的绝对常数**。

**证明.** (1.1) 即 `\|\delta S\|_{\rm loc}\le1/18-a`；取 `\varepsilon=1/18` 得第一式。`\beta_b\le\beta^{\rm cert}=6.391\times10^{-9}<1/18` 给第二式（`9\beta_b\le5.752\times10^{-8}`，故左端 `=0.5000000575<1`）。∎

### 1.3 推论（`[T]`）：`(DOWN)` 的锚

由 `docs/C2RG-2.md` §1.3 引理 A（`[T]`，`c(S)\le9(\beta_*+\|\delta S\|_{\rm loc})`、Dobrushin）：
$$\boxed{\ c(S_K)\ \le\ 9\big(\beta_b+\tfrac1{18}\big)\ \le\ \tfrac12+5.75\times10^{-8}\ \Longrightarrow\ m_L(S_K)\ \ge\ c_0\Big(1-c(S_K)\Big)\ \ge\ \frac{c_0}{2}\qquad(\forall L)\ }.$$
**这是 `(DOWN)` 要的端点锚，`[T]`。** 它与 `docs/C2E2-4-HACT-PROOF.md` §3.3 的 `(E2)` 消费的是同一条 `\|\cdot\|_{\rm loc}` 界，只是把 `1/18-\beta_b` 换成常数 `1/18`——**`(stability)` 不需要比 `(E2)` 更强的常数。**

### 1.4 继承的输入（逐条，全部来自 `(E2)` 的 `[T]` 证明）

定理 1 的 `[T]` 地位**完全继承** `docs/C2E2-4-HACT-PROOF.md` §2 的定理；本文件不新增任何输入：
1. 核类 `\mathcal K_b^{\rm prod}`：`(K1)` 归一、`(K2)` 链对齐、`(K3)` 线性响应 `c_b>0`、`(K4)` 链分划上的乘积；
2. BBF/Penrose 树图不等式（标准；该文件 §1.3 核到两处一致表述 + 一处独立表述，出版 DOI 未逐字核）；
3. `A_b=t_b/c_b`、`\beta_0=e^{-7}/320`、`\beta^{\rm cert}=1/(2e\Delta A_bc_b)`。

**若核不满足 `(K4)` 或 `c_b=0`：** `(E2)` 不成立（`docs/C2E2-4-HACT-PROOF.md` §4.1/§4.2），故本定理也不成立——这是**继承的条件**，不是新缺口。

### 1.5 轨迹形（`[T]+(E1)`，边界写明）

定理 1 是**端点形**：`\forall\beta_b\le\beta^{\rm cert}\ \forall L`。要写成 `\exists\beta_0\forall\beta\ge\beta_0\forall L`（即 `(stability)` 的 brief 原形），需要「流在有限步内到达 `\beta^{\rm cert}`」——那是 `docs/C2E1-1.md` 的 `(E1)`（`K(\beta)\le\lfloor\log_bL\rfloor`）与 `(M2b)`，属**体积墙**，`[U]`，**本文件不碰**。**接入方式：** `\beta_b:=\beta^{(K(\beta))}`，只要 `\beta^{(K(\beta))}\le\beta^{\rm cert}`，定理 1 逐字适用。

---

## §2 新认证端点下的残步数（`[T]` 算术）

### 2.1 三步公式

`\Delta\beta=8b_0\ln2=0.257511806833171`、`\gamma_*=2.69171029120619`。由 `docs/C2RG-1.md` eq. (1.4)：
$$N_*=\Big\lceil\frac{\beta_0-\beta_b}{\Delta\beta}\Big\rceil,\qquad b_4=e^{\gamma_*(\beta_3-\beta_b)},\qquad \beta_3=1-3\Delta\beta .$$

### 2.2 重算（`\beta_0=1`，`b=2`）

| `\beta_b` | 来源 | `N_*` | 区间 | `\beta_3` | `b_4` |
|---|---|---|---|---|---|
| **`6.391\times10^{-9}`** | `(E2)` 认证（`A_b=1.4391\times10^6`，`docs/C2E2-4-HACT-PROOF.md` §3.3） | **4** | `[6.391\times10^{-9},\,1]` | `0.2274645795` | **`1.84474`** |
| `0.0123731` | `C2BLK-1` §3.2（`A_b=1` 归一，**已被上者取代**） | 4 | `[0.0123731,\,1]` | `0.2274645795` | `1.78419` |
| `0.015712` | 锐端点（未认证） | 4 | `[0.015712,\,1]` | `0.2274645795` | `1.76823` |

**三条读法（`[T]`）：**
1. **步数不变**：新认证端点比 `0.0157` 低 6 个量级，但 `K` 只增 `(0.015712-6.391\times10^{-9})/0.2575118=0.06101` 步——仍在「3 满步 + 1 部分步」内，**`N_*=4`**。
2. **末步更短**：`b_4=1.84474`（旧 `1.78419`）——仍是部分步，仍不能写成「4 个 `b=2` 满步」（4 满步落点 `1-4\Delta\beta=-0.0300<0`）。
3. **`\beta_b` 落在 `a(\beta)` 的非单调支**（`\beta_b<q/\gamma_*=0.1565873`）：步数只能由动力学流定义，不能由 `a(\beta_b)/a(\beta)` 反解（`docs/C2BLK-1.md` §3.3 的边界注记，不重做端点恒等式）。

### 2.3 与 `C2BLK-1` §4.1 预算表的关系（登记）

`C2BLK-1` §4.1 的 `C_9^*=7.98005`、`C_{18}^*=3.49003` 是 `\varepsilon=C\beta_b` 的**线性档**；本轮的 `(E2)` 实际给的是 `\varepsilon=C_{SC}(a;a)a=7.75\times10^{-9}`（**二次档** `O(\beta_b^2)` 量级），远优于线性档。故：
- `C2BLK-1` §4.1 的数值不撤（它们是对 `A_b=1`/`0.0124` 端点算的）；
- **`(stability)` 的判定不需要它们**：定理 1 只用 `\varepsilon=1/18` 的绝对档。

---

## §3 与 `C2BLK-1` §10 的关系（不撤回，降为"关于可推性的陈述"）

`docs/C2BLK-1.md` §10 的命题 10.1（`\pi` 是阶 1、`\|\cdot\|_{\rm loc}` 是全阶；`S_{\lambda,n}` 见证 `\pi` 不控制 `loc`）**仍然成立**，但它的用途现在只是：
- 说明 `(stability)` **不能**由 `\pi(S_K)=\beta_b` 加 `(BLK)/(BAL)/(S_act)` **推出**；
- 一旦 `(E2)` 以 `[T]` 供给**全阶** `\|\cdot\|_{\rm loc}` 界（`docs/C2E2-4-HACT-PROOF.md` §2 + §3.2 的 `(KP)`+树图+Cauchy 链），这个"阶数不足"就被**补上了**——补它的不是 `\pi`，是 `(E2)` 的全阶活度界。
**⇒ `(stability)` 的 `[T]` 不依赖 `(C1)/(C2)`；`C2BLK-1` §5 的 `(C1)/(C2)` 仍 `[U]`，但已不是 `(stability)` 的缺口（它们是 `(stability)` 的**独立第二条路**）。**

---

## §4 四模型试金石（含 M6）

**被测对象 = 定理 1（`(E2) ⇒ (stab)` 的一行算术）+ 引理 A 的消费。** 它是**搬运件**：把 `(E2)` 的全阶界搬成 Dobrushin 区。

| 模型 | 已知精确事实 | 定理 1 的读数 | 判 |
|---|---|---|---|
| **无质量自由场**（4D 高斯） | `m=0`；无紧致链变量、无 `S_W` | `(E2)` 无对象 ⇒ 定理 1 不可实例化 | **`N/A` ⇒ 单件判别力 0**；配对读数：free 上引理 A 的 `c=1` 假设失败 ⇒ 整链正确沉默 ✓ |
| **M6**（谐振子 `\otimes` 自由模） | `G''=2\omega>0` 而 `m=0`；两因子非紧 | 同上；机制不读 `G''` | **`N/A` ⇒ 不误报 ✓**（缺 M6 视为没做，本行即 M6） |
| **2D YM** | `m=3g^2/8>0`、`L`-一致；Migdal 精确闭合 | `S_k=\beta^{(k)}S_W` 逐字 ⇒ `R_K=0`、`\varepsilon=0`；`9\beta^{(k)}<1`（`\beta^{(k)}<1/9`） | **通过 ✓（唯一精确见证）** |
| **单 plaquette**（4 链 1 plaquette） | 0 维、无 `L`、无块化 | 无 `K`、无端点 | **`N/A`（不得记「过」）** |
| 正控：有质量自由场 `M>0` | `m=M>0`；块化精确保质量 | `\varepsilon=0` | **通过 ✓** |

**酸测结论（`[T]` 读数）：** free/M6 双 `N/A` ⇒ 定理 1 作为"机制"判别力为零；它是**搬运件**，判别力来自 `(E2)` 的全阶界与 `(E2)` 自身的强耦合内容（`docs/C2E2-4-HACT-PROOF.md` §5 已给后者过酸测）。2D YM 的 `\varepsilon=0` 是正向见证。**⇒ 过酸测（搬运件口径）。**

---

## §5 检索与算术核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/目标 | 命中/状态 | 判 |
|---|---|---|---|---|
| 1 | `read` | `docs/C2E2-4-HACT-PROOF.md`（全 215 行） | OK | 逐字核 §2 定理、§3.2 `(SC)`、§3.3 `(E2)`/`\beta^{\rm cert}` |
| 2 | `read` | `docs/C2E2-5-SACT-VERDICT.md`（全 128 行） | OK | 逐字核 §3 `(H_act)` 的 `[T]` 地位与 `(T4)` 常数缺口 |
| 3 | `read` | `docs/C2RG-2.md` §1.1/§1.3/§2.1/§2.3（全 275 行） | OK | `\|\cdot\|_{\rm loc}`、引理 A、`(E2)` 形式 |
| 4 | `read` | `docs/INDEX-CANONICAL.md` §3/§8.2 | OK | 不引 `32$`、`#13`、R1–R12、§13 |
| 5 | `glob` | `docs/C2E2*.md` | 6 命中（`C2E2-1`…`C2E2-5`） | OK |
| 6 | `pwsh` | 纯算术（§2；无数组） | OK | `\Delta\beta=0.257511806833171`、`N_*=4`、`b_4=1.84474`、`9(\beta_b+1/18)=0.5000000575`、`K` 增 `0.06101` |

**`TOOL-FAIL`：0。** 未发生 `ENOENT`/`ripgrep provider failure`/超时。**数值为纯算术（无数组、`EST PEAK<1MB`），§7.7 维度闸门 N/A（无格点/转移矩阵对象）。** 独立复跑已派 `辅助证明bot1`。

---

## §6 判级表

| 件 | 判 | 位置 |
|---|---|---|
| `(E2)`（`C_{SC}(a;a)a\le1/18-a`） | **`[T]`**（继承，`docs/C2E2-4-HACT-PROOF.md` §3.3） | §1.1 |
| `(E2) ⇒ (stability)`，`\varepsilon=1/18`、`9(\beta_b+\varepsilon)=1/2+9\beta_b<1` | **`[T]`**（一行算术） | §1.2 定理 1 |
| `c(S_K)\le1/2`、`m_L(S_K)\ge c_0/2`（`\forall L`） | **`[T]`**（引理 A + 定理 1） | §1.3 |
| 新认证端点下 `N_*=4`、区间 `[6.391\times10^{-9},1]`、`b_4=1.84474` | **`[T]`**（算术） | §2.2 |
| `\exists\beta_0\forall\beta\ge\beta_0` 的轨迹形 | **`[T]+(E1)`**（可达性属体积墙，`[U]`） | §1.5 |
| `(C1)/(C2)`（`C2BLK-1` §5 的第二条独立路） | **`[U]`**（不再是 `(stability)` 的缺口） | §3 |
| 四模型（含 M6） | **`[T]`** | §4 |
| C-2 全 `\beta` | **`[U]`**（未变；缺 `(E1)`/`(E3)`/组装） | — |

$$\boxed{\ \textbf{本轮净增： }(stability)\ \text{为 }[T]\ (\varepsilon=1/18,\ 9(\beta_b+\varepsilon)=1/2+9\beta_b<1)\text{，}m_L(S_K)\ge c_0/2\ [T]\text{，残步数按新认证端点重算为 }4.\quad \textbf{C-2 仍 }[U].\ }$$
