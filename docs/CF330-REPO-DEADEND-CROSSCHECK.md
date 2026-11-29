# 构造性场论 · CF330：**库内死路总表（`18` 族、约 `92` 条）** —— 它独立确认本线两条 + 命名缺失的不等式 `(SGL)`

> goal `goal-ccf82ca9` · 新预算第 89 轮 · 2026-11-29
> 状态: **`[T]`**（**对照 + 命名缺失的不等式**）+ **`[NG]`**（**`CF329` 的路线**）· 前置: `CF329`、`CF319`、`CF290`、`YANG-MILLS-CONDITIONAL-REDUCTION.md`
> **若本文件推翻了某结论：`CF329$ §6 的"若能证 `m\ge c\sqrt\sigma$` 则 `C-2$"**是已登记的死路**（`TRANSMUTE-*`，`#18`）**

---

## §0 `[T]$ 检索执行核验（AGENTS.md §1）**

| 项 | 值 |
|---|---|
**工具状态** | 第 1 次 `grep` **TOOL-FAIL**（`ripgrep: unclosed counted repetition`）；第 2 次 **OK**；`read` **OK** |
**检索式** | ①（失败）`弦张量.{0,30}数值\|sigma.{0,10}=...`；②（成功）`弦张量\|string tension\|sigma_3D` |
**命中数** | `12` |
**关键命中** | `YANG-MILLS-CONDITIONAL-REDUCTION.md:589/597`（`TRANSMUTE`）、`:585`（`LOWER`）、`:582`（capacity）、`:575`（finite box） |

---

## §1 ★★★ `[T]$ 库内死路总表**

**`[T]$ `docs/YANG-MILLS-CONDITIONAL-REDUCTION.md` §7.4：`18` 个根族、≈`92` 条独立路线，全部终止于同一命名物种。**

**`[T]$ 其自评："near theorem-grade *exhaustiveness evidence* — not a theorem, and not a proof, but a structural fact about where the difficulty lives."**

---

## §2 ★★★ `[NG]$ `CF329$ 的路线已登记为死路**

**`[T]$ `#18 TRANSMUTE-*`：`\sigma>0\Rightarrow m_{0^{++}}\ge c\sqrt\sigma$ 死于：**

> **"sector (charged 1-form asymptotic vs neutral 0-form short-distance) and scale mismatch; the available inequality points the **wrong way**"**

$$\boxed{\ \textbf{[NG] ⇒ }\sigma>0\ \textbf{不能推出}\ m>0;\quad CF329\ \textbf{只是重述，不是路线}\ }$$

**`[T]$ ⇒ `CF329` 的**等价形式**（`C-2$` ⟺ `m/\sqrt\sigma\ge c_*$`）**仍成立**（纯标度论证），但它**不提供路径**。**

---

## §3 ★★★ `[T]$ 总表独立确认了本线的两条结论**

### 确认 ①：`CF319$ 的方向性（有限体积 = 上界）**

**`[T]$ `#4`（wrong half, UV）："**finite box = upper bound**"。**
**`[T]$ `#14`（`LOWER`）："lower-bound machine, upper-bound target: a lower bound on correlation = lighter mode = **anti-gap**"。**

$$\boxed{\ \textbf{[T] ⇒ }CF319\ \textbf{（}m_\infty\le m^{(L)}\textbf{）被独立确认}\ }$$

### 确认 ②：`CF290$ 的 Poincaré 路线必要不充分**

**`[T]$ `#11`（capacity）："capacity floor is the Poincaré constant of the 1D marginal `=1/\chi=G''=H1`, **necessary not sufficient**"。**

$$\boxed{\ \textbf{[T] ⇒ }CF290\ \textbf{（}C-2$=Poincaré）被确认为**必要不充分**\ }$$

**`[T]$ ⇒ 本线没有遗漏这条；只是它不够。**

---

## §4 ★★★ `[T]$ 缺失的不等式被命名：`(SGL)`**

**`[T]$ `#13`（transport/monotone）：**

> **"every transport is one-sided (upper bounds) or local (a `\beta`-disk); the missing inequality is `(SGL)\ m^4\ge\kappa\langle\frac14\mathrm{tr}F^2\rangle$`; residue positivity ≠ gap positivity."**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{库内的靶}\ =\ (SGL):\quad m^4\ \ge\ \kappa\,\Big\langle\tfrac14\mathrm{tr}F^2\Big\rangle\ }$$

**`[T]$ ⇒ 这是一条**具体命名的**、尚未证明的不等式。**

**`[T]$ ⚠️ 它不是我这条线的产物；是库内（`MS-*` 族）的结论。**

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① 库内死路总表（`[T]`，`18` 族/≈`92` 条）；**
**`[NG]$ ② `CF329$ 的路线死（`[NG]`，`#18`）；**
**`[T]$ ③ 两条本线结论被独立确认（`[T]`，`#4`/`#14`/`#11`）；**
**`[T]$ ④ 缺失不等式 `(SGL)`（`[T]`，`#13`）。**

**`[T]$ ⇒ 本文件**对照**了库内总表，**撤回** `CF329$ 的路线，并**继承**了库内的靶 `(SGL)`。**

---

## §6 `[T]$ 下一个具体靶**

**`[T]$ ① `(SGL)`：`m^4\ge\kappa\langle\frac14\mathrm{tr}F^2\rangle$` —— 库内的命名靶。**

**`[T]$ ② 本线的独立贡献：`CF314$ 的指数订正、`CF315`/`CF325` 的精度方法、`CF319` 的方向性 —— 都可用在 `(SGL)` 上。**

**`[T]$ ③ ⇒ 下一轮从 `(SGL)` 入手。**

**`[U]$ ①②③ 未做。**

---

## §7 状态**

| 件 | 判 |
|---|---|
库内死路总表（`18` 族） | **`[T]`** |
`CF329$ 的路线（`#18`） | **`[NG]`** |
`CF319$` 被独立确认 | **`[T]`** |
`CF290$` 必要不充分 | **`[T]`** |
**`(SGL)$ 命名靶** | **`[T]`（库内）** |
| 后台作业 `pwsh-06960aa545cb4755` | **运行中** |
