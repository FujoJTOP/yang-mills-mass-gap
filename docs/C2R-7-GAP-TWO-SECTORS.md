# 构造性场论 · C2R-7：**(Gap) 的扇区化不可能** —— 对称性不分裂 Krylov 空间

> goal `goal-77d839a8` · C2R 第 7 轮 · 2026-11-29
> 状态: **`[T]`**（§1–§2：扇区化不可能定理、`(Gap)` 的正确形式）+ **`[U]`**（§3：唯一剩余的显式估计，量词已写死）
> 前置: `docs/C2R-6-TWO-STAGE-ATTACK.md` §4（`(Gap)` 的两宇称扇区表述）、`docs/C2R-5-INPUT-SPEC.md`（三等价形式与输入规格）、`docs/C2R-3-THREE-NUMBER-CRITERION.md`（`(S)`、割线界）、`docs/C2R-4-DATA-NECESSARY-CONDITIONS.md` §3
> 若本文件推翻了某结论：**更正自己** `docs/C2R-6-TWO-STAGE-ATTACK.md` §4(2) 的「两宇称扇区 ⇒ 每扇区至多一个低能级、合计至多两个」——该表述**不仅未验证，而是结构性不可能**（§1 定理 1.1）。`C2R-6` 的其余部分（Stage 1 精确式、`b_0^2<a_0a_1`、Stage 1 非判别器）不变。

---

## §0 本轮的三句话

1. **扇区化不可能**（`[T]`，定理 1.1）：任何**固定 `\varphi`** 的对称性都看不见 Krylov 空间——酉对合 `\eta` 给 `\mathcal K\subseteq\mathcal K_+`（**没有** `-` 扇区），反线性对合 `\Theta` 只给实结构。**⇒ `C2R-6` §4 的 `(Gap)` 两扇区表述作废；`(Gap)` 就是 `(I_\lambda)` 本身。**
2. **三条允许结构全部用尽、全部给不出 `(I_\lambda)`**（§2）：乘积核谱只给系数区间（Gershgorin 空）、对称性被定理 1.1 封死、压缩窗口只给夹逼。
3. **唯一剩余的显式估计**（§3，`[U]`）：`(S)` 的两能级形式，量词 `\forall\beta\exists\lambda(\beta)>0\forall L`，只含 `(E_1,E_2,w_1)` 三个数；**且不能再窄**（要 `(S)` 必须控制 `E_1`，§3.2）。

---

## §1 `[T]` 扇区化不可能定理

**设定**：`T` 自伴、`T\succeq0`、`T\Omega=\Omega`；`\varphi=\hat q(0)|\Omega\rangle-\langle q\rangle|\Omega\rangle`，`\mathcal K=\overline{\mathrm{span}}\{T^n\varphi:n\ge0\}`。

**定理 1.1（酉情形，`[T]`）.** 设 `\eta` 酉、`\eta^2=1`、`\eta T\eta^{-1}=T`、`\eta\varphi=\varphi`。则 `T^n\varphi=\varphi` 的 `\eta`-本征值为 `+1` 对所有 `n`，故
$$\boxed{\ \mathcal K\ \subseteq\ \mathcal K_+:=\{\psi:\eta\psi=\psi\}\ } \tag{1.1}$$
于是 `\varphi^\perp\cap\mathcal K\subseteq\mathcal K_+`：**在 Krylov 空间上没有 `-` 扇区，扇区分解是平凡的。**
**证明.** `\eta\varphi=\varphi` ⇒ `\eta(T\varphi)=T(\eta\varphi)=T\varphi`；归纳得 `\eta(T^n\varphi)=T^n\varphi$。取闭包即 `(1.1)`。∎

**定理 1.2（反线性情形，`[T]`）.** 设 `\Theta` 反线性、`\Theta^2=1`、`\Theta T\Theta=T`、`\Theta\varphi=\varphi`（时间反演即此类）。则 `T^n\varphi\in\mathcal K_{\mathbb R}:=\{\psi:\Theta\psi=\psi\}$，且 `\mathcal K=\mathcal K_{\mathbb R}\oplus i\mathcal K_{\mathbb R}`。**反线性算符没有 `\pm1` 本征分解**，故不产生两个 `T`-不变子空间。
**证明.** 同 1.1 的归纳；`\mathcal K_{\mathbb R}` 是实向量空间，`\Theta` 的"本征值"是相位而非 `\pm1`。∎

**推论 1.3（`[T]`，对 `C2R-6` §4 的更正）.** `C2R-6` §4(2) 说"时间反演把 `\varphi^\perp\cap\mathcal K` 分成两宇称扇区 ⇒ 每扇区至多一个低能级 ⇒ 合计至多两个"。**前半句不成立**（定理 1.2），后半句因此**不是**一条可用的必要条件。要扇区必须找**酉** `\eta`，而定理 1.1 说**任何**这样的 `\eta`（只要 `\eta\varphi=\varphi`）都不能分裂 Krylov 空间。

**注 1.4（一般原则，`[T]`）.** 定理 1.1 与 `\eta,T,\varphi` 的具体形式无关：**Krylov 空间的 Jacobi 数据在固定循环向量的任何对称性下不变**。⇒ 对 plaquette 通道，**任何"按对称性分扇区再逐扇区估计"的策略都不可能有内容**。这也解释了 `J` 的系数为何是实的（`\Theta` 给实结构）。

**注 1.5（唯一逃逸口，`[T]`）.** 若 `\eta\varphi\ne\varphi`（即对称性**移动**了 plaquette 算符，例如把 `P_{12}(0)` 送到另一条 plaquette），则 `\mathcal K` 与 `\eta\mathcal K` 是两个不同的循环空间，`\varphi+\eta\varphi` 之类的组合可以给扇区——但那已经不是 `\hat q(0)` 通道的谱测度，**不在 `C-2` 的靶内**（C-2 的 `\nu` 固定为 `\hat q(0)` 的通道）。

---

## §2 `[T]` `(Gap)` 的正确形式与三条允许结构的产出

**`(Gap)` 更正后**：由定理 1.1/1.2，`C2R-6` §4 的两扇区写法作废。`(Gap)` 就是
$$\boxed{\ \textbf{(Gap)}\quad \forall\beta\ \exists\lambda(\beta)>0\ \forall L:\quad \langle\psi,(h-\lambda(\beta))\psi\rangle\ \ge\ 0\quad \forall\psi\in\varphi^\perp\cap\mathcal K\ } \tag{2.1}$$
即 `C2R-5` §2 的 `(I_\lambda)`；**没有扇区化，也没有任何对称性细化**。

**三条允许结构的实际产出（逐条，`[T]` 层面）**：
1. **乘积核谱**（`T=M_fKM_f`，`K` 的核是单 plaquette Boltzmann 因子在积分内的乘积，Peter–Weyl 系数 `\ge0`）：给 `T\succeq0`、`\|T\|\le1`、`a_n\in[0,1]`、`b_n\le\frac12`。Gershgorin 需要 `a_n\ge\lambda+b_{n-1}+b_n$，与 `a_n\le1`、`\lambda>0` 排斥 ⇒ **空**。
2. **对称性**：酉情形被定理 1.1 封死；反线性情形只给实结构 ⇒ **无产出**。
3. **压缩窗口** `\mathrm{spec}(J_1)\subset[t_1,t_2]`：只给夹逼 `t_1\le\delta_1\le t_2`，与 `C2R-3` 的割线界同源 ⇒ **不含新的下界信息**。

**⇒ 三条全部用尽，`(Gap)` 未被证明。** 需要的输入类仍是 `C2R-5` §3 的三条（非矩型、非条件局部、一步余一维非微扰）。

---

## §3 `[U]` 唯一剩余的显式估计

### §3.1 写死的形式

由 `C2R-3` 定理 1.1（割线界）与推论 2.1，`(Gap)` 的**三数充分形式**是
$$\boxed{\ \textbf{(S)}\qquad \forall\beta>0\ \ \exists\lambda(\beta)>0\ \ \forall L:\quad
\big(1-e^{-E_1^{(L)}}\big)\ +\ \frac{w_1^{(L)}}{K(0)^{(L)}}\Big(e^{-E_1^{(L)}}-e^{-E_2^{(L)}}\Big)\ \ge\ \lambda(\beta)\ } \tag{3.1}$$
`E_1,E_2` = `\hat q(0)` 通道内**前两个耦合能级**；`w_1=L_s^3|\langle\Omega|\hat q(0)|1\rangle|^2`；`K(0)=\mathrm{Var}(q_P)`。**这是本轮能写下的最窄形式**：它只需要三个数、不需要 deflated 测度、不需要 Jacobi 全系数。

### §3.2 `[T]` 为什么不能再窄

若只用 `E_1` 的信息，则 `w_1\le E_1`（`CF430` 定理 3.2 取 `\varepsilon=E_1`）代入 `(3.1)` 得
$$(3.1)\ \Longrightarrow\ E_1^{(L)}\ \ge\ c\,\lambda(\beta)\quad(\text{某个 }c>0),$$
即 `(3.1)` **蕴含**一个 level-0 隙（`C2R-3` §3）；`C2R-4` §3 给出不用矩界的第二条独立证明。**⇒ 不存在"绕过 `E_1`"的 `(S)` 变体**；`E_2` 与 `w_1` 只起"在 `E_1` 很小时把左端救回来"的作用，而 `w_1\le E_1` 使这个救援至多到 `E_1(1+1/K(0))$ 的量级。

### §3.3 量词与窗口

- `\forall\beta>0\ \exists\lambda(\beta)>0\ \forall L`；`\lambda` **可依赖 `\beta`、不得依赖 `L`**（`CF430` 定理 4.1 以「固定 `\beta`」开头）。
- `L`-窗口：`\forall L`（量词内建）。`\beta`-窗口：`\lambda(\beta)` 可以随 `\beta` 缩小，**不要求 `\beta`-一致**。
- 禁区：不含矩界（除 §3.2 的**必要条件**用法）、不含条件局部 Poincaré、不含微扰展开、不含 `|z|\lesssim L` 的 `\Gamma(z)`。

---

## §4 四模型试金石（`(S)` 的判别力）

| 模型 | 真隙 | `(S)` | 判 |
|---|---|---|---|
| 自由无质量场 | `0` | `\hat\nu` 绝对连续、无原子 ⇒ `w_1=0`、`t_1=0` ⇒ 左端 `=0<\lambda` ⇒ **失败** | ✓ 正确 |
| `M6` | `0` | 自由模给连续谱到 `0` ⇒ 同上 | ✓ |
| 紧 `U(1)` 4D（Coulomb，`[C]`） | `0` | 同上 | ✓ |
| `2D YM` | `>0` | 应成立（有限原子、`t_1>0`） | 正确 |
| 单 plaquette | `>0` | 成立（原子测度） | 正确 |

**⇒ 与 `C2R-6` §5 一致：判别力在 `(S)`（即 `(I_\lambda)`），不在 Stage 1。** `(S)` 在三个"真隙为 0"的模型上正确失败。

---

## §5 状态与依赖声明

| 件 | 判 |
|---|---|
| 扇区化不可能（酉：`\mathcal K\subseteq\mathcal K_+`；反线性：只有实结构） | **`[T]`**（§1） |
| `C2R-6` §4(2) 两扇区表述作废 | **`[T]`**（推论 1.3） |
| `(Gap)` = `(I_\lambda)`，无对称性细化 | **`[T]`**（§2） |
| 三条允许结构全部用尽 | **`[T]`**（§2） |
| `(S)` 的两能级形式与"不能再窄" | **`[T]`**（§3.1、§3.2） |
| **`(S)` 的 `L`-一致版（= `(Gap)`）** | **`[U]`**（唯一缺口） |
| **C-2 全 `\beta`** | **`[U]`**（未变；链装师核过前不得升 `[T]`） |

**依赖声明**：
- `C2R-6` 的 Stage 1（`a_1` 的显式式、`b_0^2<a_0a_1`、Stage 1 非判别器）**不受本文件影响**；只有 §4(2) 的两扇区表述被推翻。
- `C2R-5` §5(ii) 的"时间反演可把提升化为一维问题"是**待验希望**，本文件 §1 否定其可行性（任何固定 `\varphi` 的（反）酉对称都不分裂 Krylov 空间）；该句已在 `C2R-5` 内标为待验。
- `(S)` 与 `C2R-R2` 的 `(T_\lambda)`/`b_0^2<a_0\delta_1`：`(T_\lambda)⇒(I_{\lambda'})` 对 `\lambda'\le\lambda`；`(S)` 是 `(I_\lambda)` 的**三数充分**形式（`C2R-3` 推论 2.1），**当且仅当**在 `t_2\to1$ 的退化情形与 `(2.2)` 夹逼。二者互不替代。
- 未改他人文件；本轮无数值作业（数值仍交 `辅助证明bot1`，规格见 `C2R-6` §6 与 `C2R-4` §5）。
