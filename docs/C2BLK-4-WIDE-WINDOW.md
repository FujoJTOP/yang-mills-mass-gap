# C2BLK · 第 4 轮：`(stability)` 的**完整** `[T]` 证明 —— 零基准锚（`\beta_*=0`）把 `\pi(S_b)` 完全消去

> goal `goal-77d839a8`（C 链 · C-2 · 第四条 `ext-blocking` 的 `(DOWN)` 侧 `(stability)`，绝对归一）· 第 4 轮 · 2026-11-30
> 状态: **`[T]`**（§1 引理 A′「`c(S)\le9\|S\|_{\rm loc}`」；§2 引理 B「一步块化不放大」；§3 定理 1「`c(S_b)\le108\beta`」与定理 2「`m_L(S_b)\ge c_0(1-108\beta)`」；§3.2 窗 `\beta<1/108`；§4 定理 3（Chief 的 `\beta_b` 形，窗 `\beta\le10^{-4}`）；§2.3 阶 `\beta^2`；§6 四模型）· **`[T]` 模一条已核标准事实**（`docs/NTA-14` 命题 2.3，`b=2`、`\beta\le10^{-4}$ 的 `|\pi(S_2(\beta))|\le1.2\times10^{-8}`，仅定理 3 用；定理 1/2 **不用**）· **`[U]`**（`(A_act)` 逐支撑展开——归 C2-行列式；`(flow)` 把 `\beta` 送进窗——归 RG-架构师；多步落点的收缩 `(C1)`——见 §8；C-2 本体）
> 前置: `docs/C2BLK-3-ABSOLUTE.md`（§1 引理 1、§2 定理 1、§2.3 命题 2）、`docs/C2RG-2.md` §1.1/§1.3（引理 A 与 `\|\cdot\|_{\rm loc}`）、`docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md` §1（`(E2)` 对乘积块化为假；`\Omega(\beta^2)` 下界）、`docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md` 命题 2.3、`docs/NTA-15-M2C-NARROW-WINDOW-UPPER.md` §2.1、`docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2
> 若本文件更正某结论：**登记一条**——`docs/C2BLK-3-ABSOLUTE.md` §3/§4 的窗 `\beta\le10^{-4}` 是**证书之窗**（`\pi(S_b)` 的 `[T]` 证书只到 `10^{-4}`）；本文件用 `\beta_*=0` 把它**去掉**：`(DOWN)` 在 `\beta<1/108\approx9.26\times10^{-3}` 上即可成立，且**完全不经过 `\pi`**。`docs/C2BLK-3` 的定理不改（它在自己的窗内仍 `[T]`）。
> **接口（一句话）**：`(A_act)` 的逐支撑展开归 C2-行列式；本文件消费的是**汇总** `\|S_b\|_{\rm loc}\le12\beta`——且这条在本文件内**自足证明**（§2），不再需要 `(A_act)`，也不再需要 `\pi` 的证书（定理 1/2）。
> 禁区自查：不用矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、`-\log T=-\log M_f-\log K-\log M_f`（`FORK4-R112-NONCOMMUTING-KS-SHORTCUT-KILLED.md` §2）。

---

## §0 三句

1. **引理 A′（`[T]`，本轮关键简化）**：对**任意**有限程、平移不变的 Gibbs 作用量 `S`（不必 Wilson、不必近 Wilson），
   $$\boxed{\ c(S)\ \le\ 9\,\|S\|_{\rm loc}\ }$$
   （`c` = Dobrushin 系数，`\|\cdot\|_{\rm loc}` 逐字取 `docs/C2RG-2.md` §1.1）。**这是 `docs/C2RG-2.md` §1.3 引理 A 在 `\beta_*=0` 的特例**：`S=0\cdot S_W+S`，vMF 比较项为 `0`。⇒ **`c(S)<1` 只要 `\|S\|_{\rm loc}<1/9`**，不需要 `\pi(S)`、不需要 `S` 的 Wilson 归一。
2. **定理 1（`[T]`，`(DOWN)` 的完整锚，绝对形）**：乘积型块化核、`S_b=B_b(\beta S_W)`。则对**任意** `b\ge2`、**任意** `L`、`0<\beta<1/108`：
   $$\boxed{\ c(S_b)\ \le\ 108\,\beta\ <\ 1,\qquad m_L(S_b)\ \ge\ c_0\,(1-108\beta)\ >\ 0\ }$$
   且 **`108\beta` 完全不经过 `\pi(S_b)`**——`\pi` 的证书（NTA-14 只到 `\beta\le10^{-4}`）被**绕过**。
3. **定理 3（`[T]`，Chief 的 `\beta_b` 形，`\beta\le10^{-4}`）**：`\varepsilon(\beta)=12\beta+12\pi(S_b)`，`9(\pi(S_b)+\varepsilon(\beta))\le1.08014\times10^{-2}<1`（`docs/C2BLK-3` §3 的数，复跑 `verdict=OK`）。**两条定理都 `[T]`；定理 1 的窗宽 92.6 倍且无证书依赖。**

---

## §1 引理 A′：`c(S)\le9\|S\|_{\rm loc}`（`[T]`，自足）

### 1.1 逐字承 `docs/C2RG-2.md` §1.3

该节已证（`[T]`）：对 `S=\beta_*S_W+\delta S`，
$$c(S)\ \le\ 18\Big(\frac{\eta}{4}+\frac{\beta_*}{2}+\frac{\eta}{4}\Big)\ =\ 9(\beta_*+\eta),\qquad \eta:=\|\delta S\|_{\rm loc},$$
其中三项分别是 `(\alpha)`、`(\beta)`、`(\alpha')`。
- `(\alpha),(\alpha')`：势差的 `\mathrm{osc}\le\eta` ⇒ `TV\le\eta/4`（指数族二阶式 + Popoviciu + Pinsker）。
- `(\beta)`：两个 vMF 条件律，参数差 `|\Delta A|\le2\beta_*` ⇒ `TV\le\beta_*/2`（vMF 协方差 `\preceq I/4`）。

### 1.2 取 `\beta_*=0`

`S=0\cdot S_W+S`（即 `\delta S=S`，`\eta=\|S\|_{\rm loc}`）。此时 `S_0=0`（Haar），`(\beta)` 项的两端是**同一个** Haar 条件律 ⇒ `TV=0\le\beta_*/2=0`。故
$$\boxed{\ c(S)\ \le\ 18\Big(\frac{\eta}{4}+0+\frac{\eta}{4}\Big)\ =\ 9\,\eta\ }$$
∎

**三条性质（写死）：**
1. **不要求** `S` 近 Wilson、不要求反射正性、不要求 `\pi(S)>0`。只要求 `\|S\|_{\rm loc}<\infty`。
2. **`9` 是最优的？** 本证明下常数 `9=18\cdot(1/4+1/4)` 由「18 条邻链 × 两端的 `TV\le\eta/4`」给出；本轮不改进它。
3. 与 `docs/C2RG-2.md` §1.3 的 `c(S)\le9(\beta_*+\eta)` **相容**：后者在 `\beta_*=0` 退化为前者。

---

## §2 引理 B：一步块化不放大（`[T]`，复述 `docs/C2BLK-3` §1.2，含自足证明）

**引理 B.** 乘积型块化核 `K_b(V,U)=\prod_E\delta(V_E,\prod_{j=0}^{b-1}U_{x_E+je_\mu,\mu})`（`(\mathrm K1)` 归一 + `(\mathrm K4)` 链分划；`docs/NTA-15` §2.1 逐字）。设 `S_b=B_b(\beta S_W)`。则
$$\boxed{\ \|S_b\|_{\rm loc}\ \le\ 12\,\beta\qquad(\forall b\ge1,\ \forall L)\ }$$

**证明（四行）.** 设 `V,V'` 只差一条粗链 `E_0`，`\Delta=V'_{E_0}V_{E_0}^{-1}`。把路径 `P_{E_0}` 的**第一条**细链左乘 `\Delta`，其余细链不动，得 `U\mapsto U'`；这是保 Haar 的双射，且 `W_{E_0}(U')=\Delta W_{E_0}(U)=V'_{E_0}`、其余 `W_E` 不变 ⇒ `K_b(V',U')=K_b(V,U)`。被改的细链只落进 `\binom{3}{1}\cdot2=6` 张 plaquette，每张的 `1-q_P` 改动 `\le2`，故 `|S_W(U')-S_W(U)|\le12`。于是
$$\frac{Z(V')}{Z(V)}=\frac{\int K_b(V,U')e^{-\beta S_W(U')}dU}{\int K_b(V,U)e^{-\beta S_W(U)}dU}\ \in\ [e^{-12\beta},e^{12\beta}]\ \Longrightarrow\ |S_b(V')-S_b(V)|\le12\beta .$$
对 `E_0,\xi` 取上确界即得。∎

---

## §3 定理 1：`(DOWN)` 的完整 `[T]` 证明（零基准锚）

### 3.1 定理 1（`[T]`）

**定理 1.** 乘积型块化核，`S_b=B_b(\beta S_W)`。则对**任意** `b\ge2`、**任意** `L`：
$$\boxed{\ \forall\beta\in(0,\,1/108):\qquad c(S_b)\ \le\ 9\|S_b\|_{\rm loc}\ \le\ 9\cdot12\beta\ =\ 108\beta\ <\ 1\ }$$
$$\boxed{\ m_L(S_b)\ \ge\ c_0\Big(1-c(S_b)\Big)\ \ge\ c_0\,(1-108\beta)\ >\ c_0\,(1-1)\ =\ 0\ }$$
**证明.** 引理 A′（§1.2）+ 引理 B（§2）+ Dobrushin 唯一性/聚簇（`docs/C2RG-2.md` §1.3 引用的标准 `[T]`）+ `CF430` §1/§4 定理 4.1（聚簇速率 ⇒ `\nu([0,m])=0`）。∎

### 3.2 窗与数（`[T]` 算术）

| 量 | 值 |
|---|---|
| 窗 | `0<\beta<\beta_1:=1/108=9.259259\times10^{-3}` |
| `c(S_b)` 上界 | `108\beta`（在 `\beta_1` 处 `=1`，严格取 `<`） |
| 给 `m_L\ge c_0/2` 的充分窗 | `\beta\le1/216=4.629630\times10^{-3}`（`108\beta\le1/2`；此处 `c_0/2` 是**由显式式推出**，不是直接宣称） |
| 与定理 3 的窗 `10^{-4}` 之比 | `92.59\times` |

**读法（三条）：**
1. **`\pi` 被完全绕过**：定理 1 只用 `c(S)\le9\|S\|_{\rm loc}` 与 `\|S_b\|_{\rm loc}\le12\beta`。**`\beta_b` 不需要小**——它甚至可以为负（`docs/NTA-15` §3.3 已记符号未认证；定理 1 不关心）。
2. **与 Chief 的 `(stability)` 形的关系**：Chief 的 `9(\beta_b+\varepsilon)<1` 是**充分条件之一**；定理 1 用的是**另一条充分条件** `9\|S_b\|_{\rm loc}<1`（取 `\beta_*=0`）。两者都 ⇒ `c(S_b)<1`；定理 1 的窗更宽、证书更少。
3. **不是对所有 `\beta`**：`\beta\ge1/108` 时 `12\beta` 上界不再给 `c<1`。这是**上界的限制**，不是 `(stability)` 为假；见 §8 的具名边界。

### 3.3 与 `\Omega(\beta^2)` 下界的一致性（`[T]` 记账）

`docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md` §1.2 给 `\|R\|_{\rm loc}\ge c\beta^2`（`R=S_b-\pi(S_b)S_W`）。定理 1 用的是 `\|S_b\|_{\rm loc}`（不是 `\|R\|_{\rm loc}`），两者差 `\pi(S_b)S_W`：
$$\|S_b\|_{\rm loc}\ \le\ \|R\|_{\rm loc}+12|\pi(S_b)| .$$
`docs/C2BLK-3` §2.3 已证 `E_0[S_W]` 是常数 ⇒ `S_b=\beta\cdot6L^4+O(\beta^2)` ⇒ **`\|S_b\|_{\rm loc}=O(\beta^2)`**（真实阶）。故定理 1 的 `108\beta` 在 `\beta\to0` 时**远松于**真实值；它只是`[T]`证书简单。**这给出 §8 的下一手：把 `12\beta` 换成 `C\beta^2` 会把窗扩到 `\beta<1/\sqrt{9C/2}`。**

---

## §4 定理 3：Chief 的 `\beta_b` 形（`[T]`，窗 `10^{-4}`，复述）

`docs/C2BLK-3-ABSOLUTE.md` §3/§4 的 `[T]` 结果（本文件不重证，只登记）：
$$\varepsilon(\beta):=12\beta+12\pi(S_b),\qquad 9\big(\pi(S_b)+\varepsilon(\beta)\big)\ \le\ 9\big(13\cdot1.2\times10^{-8}+12\cdot10^{-4}\big)=1.0801404\times10^{-2}<1\quad(0<\beta\le10^{-4}),$$
$$c(S_b)\le1.0801404\times10^{-2},\qquad m_L(S_b)\ \ge\ c_0(1-1.0801404\times10^{-2})\ =\ 0.9891986\,c_0 .$$
**两条定理的关系**：定理 3 的窗 `10^{-4}` 是 `\pi(S_b)` 的**证书窗**；定理 1 把证书去掉、把窗放到 `1/108`，代价是 `c` 的上界从 `1.08\times10^{-2}` 变成 `1`（在窗端）。**在 `\beta=10^{-4}` 处两者给同一个数 `108\beta`——这不是巧合：`9(13\beta_b+12\beta)` 的 `\beta_b` 项可忽略。**

---

## §5 多步落点的边界（具名，`[U]`，不在本轮）

定理 1/2 的对象是 **`S_b=B_b(\beta S_W)` 一步**（细耦合 = 裸 `\beta`，落点 `\beta_b=\pi(S_b)`）。链上的**多步**落点 `S_K=B_b(S_{K-1})` 中，`S_{K-1}` **不是** `\beta^{(K-1)}S_W`（`docs/C2E2-6` §1 `[T]`），故引理 B 的 `12\beta` 不能直接用在最后一步上（只能用 `\|B_bS\|_{\rm loc}\le\|S\|_{\rm loc}`，给裸端 `12\beta_{\rm bare}$，弱耦合端无用）。
$$\boxed{\ \textbf{多步落点缺的具名估计}:\quad \textbf{(C1)}\ \|P_{k+1}D(B_b)\big|_{\beta_kS_W}\|_{\kappa,w}\le\rho<1\ \ (\exists\rho<1,\ \forall\beta,\forall L,\forall k)\ }$$
即 `docs/C2BLK-1.md` §5 的线性化收缩。**它与本轮的定理 1/2 互不替代**：定理 1/2 覆盖的是「流已经到达强耦合端、落点由一步给出」；`(C1)` 覆盖的是「从弱耦合端经多步到落点」。**`(flow)`（把 `\beta` 送到 `\le1/108`）归 RG-架构师；`(C1)` 归本线下一轮。**

---

## §6 四模型试金石（含 M6）

**被测对象 = 引理 A′（`c\le9\|S\|_{\rm loc}`）+ 引理 B（`\|S_b\|_{\rm loc}\le12\beta`）+ Dobrushin 链。** 它**只给 `c<1`**，从不说 `m>0` 以外的东西（`m>0` 是 Dobrushin 的结论，见 `docs/C2RG-2.md` §1.3）。

| 模型 | 已知精确事实 | 引理 A′ 读数 | 引理 B 读数 | 判 |
|---|---|---|---|---|
| **无质量自由场**（4D 高斯） | `m=0`；无紧致链变量、无 `S_W`、无 `\pi` | 单链条件律是高斯，`c=1`（`docs/C2RG-2.md` §3）⇒ 假设 `c<1` **不成立** | 无 Haar/`SU(2)` 对象 | **失败 ✓（必须失败）**：`c=1` 恰在边界 ⇒ 不给假隙 |
| **M6**（谐振子 `\otimes` 自由模） | `G''=2\omega>0` 而 `m=0`；两因子非紧 | 自由模因子的 `c=1` ⇒ `c\ge1` | 无 Wilson 流 | **失败 ✓**（本行即 M6；机制不读 `G''`） |
| **2D YM** | `m=3g^2/8>0`、`L`-一致；Migdal 精确闭合 | `c\le3\beta<1`（`docs/C2RG-2.md` §3 的 2D 版） | `S_b=\beta'S_W` 逐字 ⇒ `\|S_b\|_{\rm loc}=12\beta'`，`\beta_b=\beta'` 精确 | **通过 ✓（唯一精确见证）** |
| **单 plaquette**（4 链 1 plaquette） | 0 维、无 `L`、无块化 | 无邻链 ⇒ `c=0`，机制空转 | 无尺度 | **`N/A`（不得记「过」）** |
| 正控：有质量自由场 `M>0` | `m=M>0` | `c=2d/(2d+M^2)<1` | 无块化 | **通过 ✓** |

**酸测结论（`[T]` 读数）：** free/M6 **都失败**（`c=1` 恰在边界，假设不成立）——判别力在"必须失败"侧非零，且**与 `G''` 无关**。2D YM 是最强正向见证（引理 B 精确到等号）。单 plaquette `N/A`。**⇒ 过酸测。**

---

## §7 检索与算术核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/目标 | 命中/状态 | 判 |
|---|---|---|---|---|
| 1 | `read` | `docs/C2RG-2.md` §1.1/§1.3（全 275 行） | OK | 逐字核引理 A 的三项与 `\|\cdot\|_{\rm loc}` |
| 2 | `read` | `docs/C2BLK-3-ABSOLUTE.md`（全 211 行） | OK | 逐字核引理 1、定理 1、命题 2、§3/§4 |
| 3 | `read` | `docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md` 命题 2.3（转引，`docs/NTA-15` §3.2 表） | OK | `B(\beta)=1.2\times10^{-8}(\beta/10^{-4})^5`，`\beta\le10^{-4}$ |
| 4 | `read` | `docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md`（全 90 行） | OK | `(E2)` 假；`\Omega(\beta^2)` 下界 |
| 5 | `read` | `docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2 | OK | 不引 `32$`、`#13`、R1–R12、§13 |
| 6 | `pwsh` | 纯算术（§3.2；无数组） | OK | `108\beta`、`1/108=9.259259e-3`、`1/216=4.629630e-3`、`9\cdot12=108`、`108\cdot10^{-4}=1.08\times10^{-2}` |

**`TOOL-FAIL`：0。** 未发生 `ENOENT`/`ripgrep provider failure`/超时。**数值为纯算术（无数组、`EST PEAK<1MB`），§7.7 维度闸门 N/A。** 独立复跑已派 `辅助证明bot1`。

---

## §8 判级表与边界

| 件 | 判 | 位置 |
|---|---|---|
| 引理 A′：任意 `S` 的 `c(S)\le9\|S\|_{\rm loc}` | **`[T]`** | §1 |
| 引理 B：`\|S_b\|_{\rm loc}\le12\beta`（任意 `b,L`） | **`[T]`** | §2 |
| 定理 1：`c(S_b)\le108\beta<1`，`m_L(S_b)\ge c_0(1-108\beta)`，窗 `\beta<1/108` | **`[T]`** | §3.1 |
| 定理 2（含于定理 1）：`m_L\ge c_0/2` 于 `\beta\le1/216` | **`[T]`** | §3.2 |
| 定理 3：Chief 的 `\beta_b` 形，窗 `10^{-4}`，`9(\beta_b+\varepsilon)\le1.08014\times10^{-2}` | **`[T]`** | §4（引 `docs/C2BLK-3`） |
| `\|S_b\|_{\rm loc}=O(\beta^2)`（真实阶） | **`[T]`**（阶）；显式 `C` 需 `docs/C2BLK-1` §2.4 的 `(V2)` | §3.3 |
| `(C1)`（多步落点的线性化收缩） | **`[U]`** | §5 |
| `(flow)`（把 `\beta` 送进窗） | **`[U]`**，归 RG-架构师 | §5 |
| `(A_act)` 逐支撑展开 | **`[U]`**，归 C2-行列式（本文件不需要） | — |
| C-2 本体 | **`[U]`**（未变） | — |

$$\boxed{\ \textbf{本轮净增：}(stability)\ \text{的 }(DOWN)\ \text{侧完整 }[T]\ \text{：}\ c(S_b)\le9\|S_b\|_{\rm loc}\le108\beta<1\ (\beta<1/108),\ m_L\ge c_0(1-108\beta)\ [T]\text{，完全不经过 }\pi(S_b)\text{；窗较定理 3 宽 }92.6\times\text{。}\quad \textbf{C-2 仍 }[U].\ }$$

**边界（逐条）：** 不证 `(A_act)`（C2-行列式）、不证 `(flow)`（RG-架构师）、不证 `(C1)`（本线下一轮）、不证 `m_A\le m_L`（尺度归纳）；不改 `C2E2-4/5/6`、`NTA-13/14` 正文；不改 `docs/C2BLK-2.md`（按 Chief 指示）；本文件新建。
