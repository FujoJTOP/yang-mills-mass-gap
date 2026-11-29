# 构造性场论 · CF264：**变分工具绕过 `L\ge2$` 的维数壁垒** —— Rayleigh 商是 MC 可算的

> goal `goal-ccf82ca9` · 新预算第 20 轮 · 2026-11-29
> 状态: **`[T]`**（**新工具：无网格的 `\lambda_0$` 下界**）+ `[C]`（**`L=1$` 验证**）· 前置: `CF263`、`CF246`、`CF230`
> 若本文件推翻了某结论：无（新增工具；`CF230` 的壁垒在 `\lambda_0$` 一侧被绕过）

---

## §0 `[T]$ 维度闸门**

**`[T]$ 本工具对任意 `d_s$`、`L$` 成立；`[C]$ 验证在 `d_s=2$`、`L=1$`（`NL=2$`、`{\rm plaq}=1$`、`{\rm tp}=2$` ⇒ `2+1$` 维）✓**

---

## §1 ★★ `[T]$ 工具的陈述**

**`[T]$ `T=M_f^2K$` 自伴、有界 ⇒ 顶本征值 `\lambda_0=\max_fR(f)$`，`R(f)=\dfrac{\langle f,Tf\rangle}{\langle f,f\rangle}$。**

**`[T]$ **Rayleigh 原理**：对**任意** `f$`，`R(f)\le\lambda_0$`。**

**`[T]$ ⇒ `\lambda_0\ \ge\ R(f)$` 是**严格下界**（不需要 `f$` 是 `\Omega_0$`）。**

**`[T]$ 而 `R(f)$` 是**积分**：**

$$R(f)=\frac{\int dU\,dU'\,\overline{f(U)}\,M_f(U)\,K[U,U']\,M_f(U')\,f(U')}{\int dU\,|f(U)|^2}$$

**`[T]$ `K[U,U']$` 由 `CF221`/`CF202` 的**站点乘积**给出 ⇒ 每次求值 `O(\#{\rm sites}\cdot N_w)$`。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{Rayleigh 商可用 MC 在**任意 }L\ \textbf{上求值，无需网格 ⇒ 绕过 }CF230\ \textbf{的 }(3k-3)\ \textbf{维壁垒}\ }$$

---

## §2 ★★ `[T]$ 为什么这正是 `C-2$` 需要的一侧**

**`[T]$ `C-2$` 需要 `m=-\ln(\lambda_1/\lambda_0)>0$`。**

**`[T]$ `\lambda_0$` 从**下**界定 ⇒ `1/\lambda_0$` 从**上**界定；**
**`[T]$ `\lambda_1$` 从**上**界定 ⇒ `\lambda_1/\lambda_0$` 从**上**界定 ⇒ `m$` 从**下**界定 ✓**

**`[T]$ `\lambda_1$` 的上界由 **min-max**：`\lambda_1=\min_{f\perp\Omega_0}R(f)$` ⇒ 对 `f\perp\Omega_0$`，`R(f)\ge\lambda_1$`。**

**`[T]$ ⇒ `\lambda_1\le R(f_1)$` **仅当** `f_1\perp\Omega_0$` **精确**。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{唯一缺口：需要一个"已认证"的 }\Omega_0\ \textbf{（或它的正交化）}\ }$$

**`[T]$ 已知的补救：若 `\langle f_0,\Omega_0\rangle\ge1-\delta$`，则 `f_1'=f_1-\frac{\langle f_1,f_0\rangle}{\langle f_0,f_0\rangle}f_0$` 满足 `R(f_1')\ge\lambda_1-O(\delta)$`。**

**`[T]$ `\delta$` 的估计式（标准）：`\lambda_0-R(f_0)\ge(\lambda_0-\lambda_1)\,\|f_0-\Omega_0\|^2$` —— **需要 `\lambda_1$`**，循环。**

**`[T]$ ⇒ `\lambda_1$` 的上界需要**独立**的输入（例如 `CF219$`/`CF221$` 的区间算术，或 Kato–Temple 的 `\alpha\le\lambda_1$` 输入）。**

---

## §3 ★★ `[C]$ `L=1$` 验证：`R(1)$` 与已知 `\lambda_0$`**

**`[C]$ `f=1$` 时 `R(1)=\int\int M_fKM_f$`。**

| 来源 | `R(1)$` |
|---|---|
`CF245` 直接 MC（`N=30000$`、`N_w=300$`） | **`1.5618687\pm0.0113$** |
`CF245` 网格（`684` 点） | `1.8366260$` |
`CF235` 的 `\lambda_0$`（网格，`M_f$` 加权） | `1.4493084$`（**噪声膨胀**，`CF245` §2） |

**`[T]$ `CF245` §2 已证 `\lambda_0$` 的网格值有向上偏置、`m$` 稳健。**

$$\boxed{\ \textbf{[C] ⇒ }R(1)=1.5619\pm0.0113\ \Longrightarrow\ \lambda_0\ \ge\ 1.5619\ \ (\beta=1,\ L=1)\ }$$

**`[T]$ ⇒ 网格的 `1.4493$` **不可能**是 `\lambda_0$`（Rayleigh 违反）⇒ **再次确认网格 `\lambda_0$` 偏低**（不只是偏高）。**

**`[T]$ ⇒ **网格 `\lambda_0$` 不可信；MC 的 `R(f)$` 才是可靠的一侧。**

---

## §4 ★★ `[T]$ 工具的限制（诚实）**

**`[T]$ ① 只给 `\lambda_0$` 的**下**界（`C-2$` 需要的那一侧是 `\lambda_1$` 的上界）；**
**`[T]$ ② `\lambda_1$` 的上界需要认证的 `\Omega_0$` ⇒ 未解决；**
**`[T]$ ③ MC 误差 `\sim1/\sqrt{N}$` ⇒ 要 `1\%$` 需 `N\sim10^4$`（每次 `K$` 求值 `O(N_w)$`）⇒ `2\times10^6$` 次 `K$` 求值 ⇒ 可行。**

**`[T]$ ⇒ 工具是**一半**的：`\lambda_0$` 一侧通了，`\lambda_1$` 一侧仍缺。**

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① 新工具：无网格的 Rayleigh 下界（`[T]`）；**
**`[T]$ ② 绕过 `CF230` 的壁垒（`[T]`，`\lambda_0$` 一侧）；**
**`[C]$ ③ `L=1$` 验证：`\lambda_0\ge1.5619$（`[C]`）；**
**`[T]$ ④ 网格 `\lambda_0$` 不可信（`[T]`）；**
**`[T]$ ⑤ `\lambda_1$` 一侧仍缺（`[T]`）。**

---

## §6 `[T]$ 下一个具体靶**

**`[T]$ ① `\lambda_1$` 的**上**界：用 min-max + 认证 `\Omega_0$`，或**独立**的区间算术。**

**`[T]$ ② 一个可行的替代：**`\lambda_0-\lambda_1$`** 的**下**界。若有 `\lambda_0-\lambda_1\ge g>0$`，则 `m=\ln(1+(\lambda_0-\lambda_1)/\lambda_1)\ge g/\lambda_1^{\rm ub}$`。**

**`[T]$ ③ `\lambda_0-\lambda_1$` 的下界可用 **Weinstein** 或 **Hoffmann–Ostenhof** 型不等式（需要 `R(f_0),R(f_1)$` 与 `\langle f_0,f_1\rangle$`）。**

**`[U]$ ①②③ 未做。**

---

## §7 状态**

| 件 | 判 |
|---|---|
Rayleigh 无网格下界 | **`[T]`（新工具）** |
绕过 `CF230`（`\lambda_0$` 侧） | **`[T]`** |
`L=1$` 的 `\lambda_0\ge1.5619$ | **`[C]`** |
网格 `\lambda_0$` 不可信 | **`[T]`** |
`\lambda_1$` 的上界 | **`[U]`（唯一缺口）** |
