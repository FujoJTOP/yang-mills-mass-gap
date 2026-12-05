# C2E2 · 第 6 轮：`(E2)` 在项目乘积块化上**不成立** —— `(K3)` 与 `NTA-14` 的交叉核对

> goal `goal-77d839a8`（C 链 · C-2 攻坚 / `(E2)`）· 第 6 轮 · 2026-11-30
> 状态: **`[T]`**（§1 `(E2)`/`(SC)` 在乘积块化上为假——`NTA-14` 的 `π(S_b)=O(β^{b²})` vs `R=S_b-π(S_b)S_W=Ω(β²)`（`Var_0(S_W)>0`，无条件）；§2 对 `C2E2-4`/`C2BLK-2` 的依赖更正；§4 四模型）· **`[C]`**（§1.3 的"一般局部协变块化也有 `a=O(β^{b²})`"的面积计数推广）· **`[U]`**（`(E2)` 的**正确替代**；C-2）
> 前置: `docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md`（§0 第 2 条、§1.1 的逐步形式）、`docs/C2E2-4-HACT-PROOF.md`（§1.1 的 `(K3)`、§3.1、§4.2）、`docs/C2E2-5-SACT-VERDICT.md`（§2 的 `β_b=O(β²)`、§3）、`docs/C2BLK-2.md`（§1 `(E2)⇒(stability)`）、`docs/C2RG-E3-r3.md` §1.1（乘积块化逐字定义）、`docs/C2RG-2.md` §2.3（`(SC)`/`(E2)`）、`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.2
> 若本文件更正某结论：**登记三条**——(a) `docs/C2E2-4-HACT-PROOF.md` 的 `[T]` 是**条件于 `(K3)`** 的；项目乘积块化**不满足 `(K3)`**（`NTA-14`），故该 `[T]` **不外推到**项目的块化像；(b) `docs/C2BLK-2.md` §1 的 `(stability)` 是**条件于 `(E2)`** 的；其前提在乘积块化上不成立，故 `(stability)` 的 `[T]` **不落在**乘积块化上；(c) `docs/C2E2-5-SACT-VERDICT.md` §4 的「`(T4)`/`(M1'b)`」措辞已改为「`(M1'b)` 字面形 `[T]`、块化应用 `[U]`」。不改任何他人文件；`(E1)`/`(E3)`/`ext-blocking` 未触碰；C-2 仍 `[U]`。
> 正文缩写：`NTA-14`=`docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md`、`C2E2-4`=`docs/C2E2-4-HACT-PROOF.md`、`C2E2-5`=`docs/C2E2-5-SACT-VERDICT.md`、`C2BLK-2`=`docs/C2BLK-2.md`、`C2RG-2`=`docs/C2RG-2.md`。

---

## §0 结论（三句）

1. **`(E2)`/`(SC)` 在项目的乘积块化上是假的**（`[T]`，§1）：`NTA-14` 给出 `π(S_b(β))=2^{-3b²+2b+1}β^{b²}+O(β^{b²+1})`（`b=2`：`β^4/128`），而二阶项
   $$S_b=\beta\langle S_W\rangle_0-\frac{\beta^2}{2}\operatorname{Var}_0(S_W)+O(\beta^3),\qquad \operatorname{Var}_0(S_W)>0\ \text{无条件},$$
   故 `R=S_b-\pi(S_b)S_W=\Omega(\beta^2)`，比值
   $$\frac{\|S_b-\pi(S_b)S_W\|_{\rm loc}}{\pi(S_b)}\ \ge\ c'\,\beta^{\,2-b^2}\ \longrightarrow\ \infty\quad(b\ge2),$$
   `(SC)` 的 `\le C_{SC}` 不可能对任何 `\beta`-无关常数成立 ⇒ `(E2)` 亦假。**无需 fine-tuning 假设。**
2. **`(K3)` 正是隐藏假设**（`[T]` 记账）：`C2E2-4` §1.1 的 `(K3)` `c_b=\inf a(\beta)/\beta>0` 要求 `a=\Theta(\beta)`；乘积块化给 `a=O(\beta^{b²})` ⇒ `c_b=0`。**任何以路径为粗链的规范协变块化都有 `a=O(\beta^{b²})`**（粗 plaquette 圈需 `b\times b` 面的最小细面），故 `(K3)` **不是**"某个核的细节"，而是**路径型块化的结构性性质**。
3. **受影响的三条 `[T]` 必须带条件读**：`C2E2-4` 的 `(H_act)`/`(E2)` `[T]` **条件于 `(K3)`**；`C2BLK-2` 的 `(stability)` **条件于 `(E2)`**；两者都**不**落在项目乘积块化上。**项目的块化路线需要一条新的 `(E2)`**（或换核），不是把已有 `[T]` 直接引用。

---

## §1 `(E2)` 在乘积块化上为假（`[T]` + `[C]`）

### 1.1 两个输入

- **`NTA-14` §0 第 2 条（`[T]`）**：对乘积块化 `V_x=U_xU_{x+1}\cdots U_{x+b-1}`（`docs/C2RG-E3-r3.md` §1.1 的逐字定义），
  $$\pi(S_b(\beta))=2^{-3b^2+2b+1}\beta^{b^2}+O(\beta^{b^2+1})\qquad(\beta\to0),$$
  `b=1` 给 `π=β`（自检），`b=2` 给 `β^4/128`。
- **块化作用量的二阶项**：`S_b=-\ln Z`，`Z=1-\beta\langle S_W\rangle_0+\frac{\beta^2}{2}\langle S_W^2\rangle_0+O(\beta^3)`。由 `\ln(1+x)` 的二阶项，
  $$S_b=\beta\langle S_W\rangle_0-\frac{\beta^2}{2}\Big(\langle S_W^2\rangle_0-\langle S_W\rangle_0^2\Big)+O(\beta^3)=\beta\langle S_W\rangle_0-\frac{\beta^2}{2}\operatorname{Var}_0(S_W)+O(\beta^3).$$

### 1.2 比值发散（`[T]`，无条件）

`\operatorname{Var}_0(S_W)>0` **无条件**：`\mu_0=K(V,\cdot)` 是概率测度；`b\ge2` 时细链数 `4L^4` 严格大于粗链数 `4L^4/b^4`，故 `K` 必有自由细链，`S_W` 在自由链上非常数 ⇒ `\operatorname{Var}_0(S_W)>0`。于是存在与 `\beta,L,V` 无关的 `c>0`：
$$\|R\|_{\rm loc}=\big\|S_b-\pi(S_b)S_W\big\|_{\rm loc}\ \ge\ c\,\beta^2 .$$
与 `\pi(S_b)=2^{-3b^2+2b+1}\beta^{b^2}+O(\beta^{b^2+1})` 相除：
$$\frac{\|R\|_{\rm loc}}{\pi(S_b)}\ \ge\ c'\,\beta^{\,2-b^2}\ \longrightarrow\ \infty\qquad(b\ge2).\tag{1.1}$$
⇒ `(SC)` 的 `\le C_{SC}` **对任何 `\beta`-无关 `C_{SC}` 都不成立**，`(E2)` 亦然。**无需任何 fine-tuning 假设**：二阶项是方差，恒非负；`b\ge2` 给 `2-b^2\le-2`。

### 1.3 `(K3)` 的结构性（乘积型 `[T]`；一般局部协变 `[C]`）

粗 plaquette 圈 `q_{P_c}` 是 `4` 条粗链的积，每条粗链是 `b` 条细链的路径；`q_{P_c}` 在细格上是长度 `4b` 的圈。`\langle q_{P_c}\rangle` 的第一个非零项需要一张**张成该圈的最小细面**，面积 `b^2`，故 `a=\pi(S_b)=O(\beta^{b^2})`。**对乘积型块化这是 `NTA-14` §0 的 `[T]`；对一般局部协变块化，面积计数是 `[C]`**（需把"最小细面"写成对任意核的显式下界——本文件未做）。⇒ `C2E2-4` 的 `(K3)`（`a=\Theta(\beta)`）对乘积型块化（`b\ge2`）**不成立**。

---

## §2 对 `[T]` 资产的依赖更正（记账，不改他人文件）

1. **`C2E2-4`（`(H_act)`/`(E2)`）**：定理**条件于 `(K3)`**，该条件对项目乘积块化**失败**。故 `C2E2-4` 的 `[T]` **不能**被读成"项目块化像满足 `(H_act)`/`(E2)`"。其 §4.1 的"一般非乘积核不在定理内"应补一条："**乘积核（`b\ge2`）也不在**——因 `(K3)` 与 `(K4)` 的路径型实例不相容"。
2. **`C2BLK-2`（`(E2)⇒(stability)`）**：该推导本身是**一行算术**、`[T]`；但它消费的 `(E2)` 前提在乘积块化上不成立（§1）⇒ `(stability)` 的 `[T]` **不落在**项目的块化像上。`m_L(S_K)\ge c_0/2` 的结论**不能**由这条路对乘积块化给出。
3. **`C2E2-5`（`(S_act)`）**：§1 的类反例、§2 的 `\beta_b=O(\beta^2)` 与"cost grading 被 `−ln` 破坏"**与本节一致、并更强**：乘积块化上 `(H_act)` 的 `a^{|X|}` 归一也失败（`\Phi_X=O(\beta^{|X|})`，`a^{|X|}=O(\beta^{b^2|X|})`，`b\ge2` 时后者更快趋零）。**`(H_act)` 对乘积块化也是假的**（不是"未证"）。
4. **`(M1'b)` 的状态**：字面形 `[T]`（`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` 定理 3.1，阈值 `ε=β_*^4/2^{17}`）；**块化应用** `[U]`，因为 `(E2)` 给的 `ε=1/18` 级不满足阈值（`β_b^3` 差）。本文件**不动** `(M1'b)`。

---

## §3 正确的形式（只写形状）

对路径型块化（`a=O(\beta^{b^2})`），**能成立**的界只能是**细耦合 `\beta` 的归一**：
$$\operatorname{osc}(\Phi_X)\ \le\ (t_b\,\beta)^{|X|}\qquad(\text{若真}),$$
而 `(SC)` 的形 `\le C_{SC}\pi(S)` 在 `b\ge2` 时**必假**（§1.2）。⇒ `C2RG-2` §2.3 的 `(SC)`/`(E2)` **不能**在乘积块化上用；要么换一个 `a=\Theta(\beta)` 的核（是否存在满足规范协变 + 路径的，本文件判**否**，见 §1.3），要么把 `(E2)` 重新来源（不用 `\pi(S)` 归一）。**这是 `(E2)` 的具名结构性障碍：`\pi(S)` 归一与路径型块化的面积计数不相容。**

---

## §4 四模型试金石

被测对象 = §1 的比值发散（纯幂次算术）。

| 模型 | 读数 | 判 |
|---|---|---|
| **无质量自由场** | 无 `S_W`、无 `\pi` ⇒ 无对象 | **正确沉默 ✓** |
| **M6** | 同上；不读 `G''` | **正确沉默 ✓** |
| **2D YM** | `S_b=\beta'S_W` 逐字 ⇒ `\pi=\beta'`、`\|δS\|=0`，比值 `=0` | **通过 ✓**（非空条件的正向见证） |
| **单 plaquette** | 无 `L`、无块化 | **`N/A`**（不记"过"） |

---

## §5 检索与证据（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/调用 | 命中 | 判定 |
|---|---|---|---|---|
| 1 | `read` | `docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md` L1–L40、`docs/C2BLK-2.md`（全 144 行）、`docs/C2BLK-1.md` L1–L45、`docs/C2RG-E3-r3.md` §1.1（转引 `NTA-14`） | — | OK |
| 2 | `grep` | `M1'b\|M1b\|tube\|K\(1\)\(S\)` @ `docs/*.md` | 114 | OK |
| 3 | `grep` | `S_act` @ `docs/*.md` | 13 | OK |
| 4 | `pwsh` | 标量算术（`b=2: 2^{-7}=1/128`；`1-b^2=-3`；`2-b^2=-2`） | — | OK |

**`TOOL-FAIL`：0。** 无 `ENOENT`/`ripgrep provider failure`/超时。**无数值作业**（未调 `辅助证明bot1`）。

- **`INDEX-CANONICAL` §3（32 条）/§8.2（R1–R12）**：`NTA-13`/`NTA-14` 已逐条核；本文件不引逐点 `\chi_L\le1`（§3 #32）、不引 `\lambda_2\le1-c`（§3 #13）、不引 `m=-\ln\lambda_2(T)`（§8.2 R4）。
- **未改**：`NTA-13`/`NTA-14`/`C2E2-4`/`C2E2-5`/`C2BLK-2` 全部只读引用；本文件新建。
- **边界**：不碰 `(E1)`/`(E3)`/`ext-blocking`/装配；C-2 仍 `[U]`；不写 Clay 已证。
