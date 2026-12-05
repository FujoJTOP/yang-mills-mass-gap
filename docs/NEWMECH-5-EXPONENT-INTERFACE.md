# 构造性场论 · NEWMECH-5：指数接口 —— C-2 向 RG/blocking 要什么，以及它为什么给不出 `L`-一致

> goal `goal-77d839a8` · 第 23 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变。本文件只写**接口**：C-2 侧要什么、量词、常数与窗口；与 C-3b 的边界；以及"RG/blocking 为什么只给 power-law `L`-损失"。不宣称 `[T]` 机制）
> 前置: `docs/NEWMECH-4-P-PAIRING.md`（`(P)` 必要项、配对为假）、`docs/NEWMECH-3-M-WINDOW-MECHANISMS.md` §7（`D_L<0` 作废、`(P)` 广延杀）、`docs/NEWMECH-D-4-NONDET-CANDIDATES-AND-RATE-FILTER.md`（筛子 S、非-det 候选）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §3/§4.3/§9/§11
> 输入类核查: 本文件只引入 `\gamma_*=3\pi^2/11`（裁定为 `[T]` 运动学输入，C-2/C-3b **可共用指数**）；不引入任何被排除类。
> 若本文件推翻了某结论：无（本文件是接口规格；对 `NEWMECH-3` §1 的更正已在 `NEWMECH-3` §7 落地）。

---

## §0 三句结论

1. **C-2 侧要的东西（接口 `(RG-1)`）**：`\forall\beta\ \exists c\in(0,m_{\rm phys}]\ \forall L:\ t_1(L,\beta)\ \ge\ c\,a(\beta)`，其中 `c` **与 `\beta`、与 `L` 都无关**，`a(\beta)=e^{-\gamma_*\beta}\beta^{q}`（`\gamma_*=3\pi^2/11`、`q=51/121`，`[T]` 运动学输入）。等价（operator-form，见 `AUDIT` §11）：`\big\|P\big|_{\varphi^\perp\cap\mathcal K}\big\|\le 1-c\,a(\beta)`。窗口：`z\in(1,1+ca]`。**`c` 的取值策略：取小（例如 `10^{-3}`），因为 `c\le m_{\rm phys}` 里的 `m_{\rm phys}` 未知（`[U]`）；`c` 取小则一致性几乎自动成立，取 1 则可能在物理上为假。**
2. **指数接口是合法的**：`\gamma_*` 是 `[T]` 运动学输入，C-2 与 C-3b **共用指数**（裁定）；"互不抄写"只约束**估计**。⇒ C-2 可以正当地用 `a(\beta)` 的**定义**，但不能用 C-3b 的**估计**（`m_L` 的一致性、`\beta(a)` 的收敛）。
3. **但 RG/blocking 不能把 `L`-一致性送进来**：任何逐尺度 blocking 给的是**乘性损失**；沿流 `\beta_0=\beta\to\beta_{n+1}`、`N=\log_2L` 步，乘积 `\asymp a(\beta)/a(\beta_N)\approx L^{-1}`（此记账下）⇒ `t_1\gtrsim ca(\beta)L^{-1}` — **power-law `L`-损失**，不是 `L`-一致。**缺的那一条就是"blocking 在不动点处精确"（等价于 `L`-一致性），它是 C-3b 的内容，不能从 C-3b 借。**

---

## §1 接口 `(RG-1)` 与量词

### §1.1 陈述

$$\textbf{(RG-1)}\qquad \forall\beta>0\ \exists c\in(0,m_{\rm phys}]\ \forall L\ge2:\quad t_1(L,\beta)\ \ge\ c\,a(\beta).$$

**量词要点**：
- `c` **不依赖 `\beta`**（若依赖，就退化成"每 `\beta` 一个常数"，与 `(I^a_\lambda)` 的速率条不符——`AUDIT` §4.3）；
- `c` **不依赖 `L`**（这是 `L`-一致性的全部内容）；
- `c\le m_{\rm phys}`（D1 的上界，`[T]` 条件于标度识别）；`m_{\rm phys}` 未知 ⇒ 只能**取小** `c` 保证一致。

### §1.2 与算子形式、窗口的对应

`t_1\ge ca\iff\lambda_2\le1-ca`（`t_1=1-\lambda_2`）。算子形式（`AUDIT` §11 的正确靶）：
$$\langle\psi,T\psi\rangle\ \le\ \frac{\|\psi\|^2}{1+ca}\qquad\forall\psi\in1^\perp,\qquad\text{即}\qquad 1-zT\ \succeq\ 0\ \text{于}\ 1^\perp,\ z\le1+ca .$$
二阶修正：`t_1\ge ca` 与 `\lambda_2\le1/(1+ca)` 差 `O((ca)^2)`，被 `c` 的常数吸收 ⇒ 两种写法等价到常数。窗口 `z\in(1,1+ca]` ✓。

### §1.3 为什么不能写成 `c\cdot a` 之外的形状

D1（`[T]` 条件于标度识别）：`c(\beta)\le m_L=m_{\rm phys}a(\beta)`。任何 `c(\beta)=\Omega(1)` 或 `\Omega(\beta^p)`（`p>0`）都与 `a(\beta)\downarrow0` 矛盾 ⇒ **必假/不可达**（筛子 S，`NEWMECH-D-4`）。`c(\beta)=c\,a(\beta)` 是唯一形状；更**快**的衰减（如 `a^2`）也合法（界只需不超过真隙），但**没有动机**。

---

## §2 与 C-3b 的边界

| 项 | 归属 | 判 |
|---|---|---|
| `\gamma_*=3\pi^2/11`、`q=51/121`、`a(\beta)` 的**定义** | **共用**（`[T]` 运动学输入，裁定） | 可引用 |
| `\beta(a)` 选取、连续极限存在、`m_L` 的 `L`-一致识别 | **C-3b** | C-2 **不得**引用 |
| `L`-一致性本身（`\sup_L t_1/a>0`） | **C-2 自证** | 本文件 §3 的缺口 |
| `c` 的常数、窗口、酸测 | **C-2 自证** | 本文件 §1 |

**"互不抄写"收窄为**：**估计**互不抄写；**指数**可共用（裁定）。⇒ C-2 侧可以写 `a(\beta)`，但不能写"由 C-3b 的 `m_L` 一致性得…"。

---

## §3 缺口：blocking 只给 power-law `L`-损失

### §3.1 逐尺度记账（`[T]` 形式）

blocking 把 `(L,\beta)` 映到 `(L/2,\beta')`，格距翻倍 `a(\beta')=2a(\beta)`。物理质量 `m_phys=t_1/a` 是 RG 不变量 ⇒ 无量纲隙满足 `t_1(L/2,\beta')=2t_1(L,\beta)`。设每步有乘性误差
$$\textbf{(BL)}\qquad t_1(L,\beta)\ \ge\ (1-\eta(\beta))\,\frac{t_1(L/2,\beta')}{2},$$
迭代 `N=\log_2L` 步（到底格 `L=2`、耦合 `\beta_N`）：
$$t_1(L,\beta)\ \ge\ \Big[\prod_{n<N}\big(1-\eta(\beta_n)\big)\Big]\,2^{-N}\,t_1(2,\beta_N)\ =\ \Big[\prod\big(1-\eta\big)\Big]L^{-1}t_1(2,\beta_N).$$
底格再用 `(RG-1)`：`t_1(2,\beta_N)\ge c\,a(\beta_N)=c\,2^Na(\beta)=c\,L\,a(\beta)`。⇒
$$\boxed{\ t_1(L,\beta)\ \ge\ c\,a(\beta)\prod_{n<N}\big(1-\eta(\beta_n)\big)\ }$$

### §3.2 缺的那一条：`\eta` 沿流**可和**

- 若 `\sum_n\eta(\beta_n)<\infty`：乘积 `\ge e^{-\sum\eta}>0`（`L`-无关）⇒ `(RG-1)` 成立（`c` 重定义）✓；
- 若 `\eta` 沿流向强耦合**增长**（不可和）：`\prod(1-\eta)\asymp e^{-N\bar\eta}=L^{-\bar\eta/\log2}` ⇒ `t_1\gtrsim ca(\beta)L^{-p}`——**power-law `L`-损失** ⇒ **不是 `L`-一致**。

**⇒ 缺口 = `\sum_n\eta(\beta_n)<\infty`（blocking 在不动点处精确）。** 这不是"再估一个常数"，而是要求 blocking 的**每一步误差可和**；等价于 C-3b 的核心（`\beta(a)` 收敛 + 不动点）。**⇒ 接口给不出 `L`-一致；C-2 侧必须自证可和性（或等价的 `L`-一致估计）。**

### §3.3 接口结论

**`(U)`**：`\sup_{L}t_1(L,\beta)/a(\beta)>0`（`L`-一致的比值）。由 §3.2，它**等价于** `\sum_n\eta(\beta_n)<\infty`（blocking 在不动点处精确），即 C-3b 的核心。**⇒ 逐尺度 blocking + 指数接口给不出 `(RG-1)`；C-2 侧必须自证 `L`-一致性，不能外包给 RG。**

---

## §4 酸测（接口层）

| 模型 | 接口读数 | 判 |
|---|---|---|
| 无质量自由场 | 无维度嬗变 ⇒ `a(\beta)` 无定义（`m=0`）⇒ `(RG-1)` **无法陈述** | ✓ 必须失败（接口在 free 上不成立） |
| M6 | 同 free（`m=0`）⇒ 接口无法陈述 | ✓ |
| 2D YM | 可解；`\gamma_*` 不适用（2D 无渐近自由同一形式）⇒ 接口不适用 | 不适用（非 `4D` 靶） |
| 单 plaquette | 同上 | 不适用 |

**注 4.1**：接口层的"酸测"不是数值通过/失败，而是**接口能否陈述**：`(RG-1)` 需要 `a(\beta)`（维度嬗变），free/M6 没有 ⇒ 接口**空**；这正是"free/M6 必须失败"的接口版。

---

## §5 状态、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| `(RG-1)` 的陈述与量词（`c` 不依赖 `\beta,L`；`c\le m_{\rm phys}`） | **`[T]`**（规格层） | §1 |
| 算子形式与窗口 `z\in(1,1+ca]` | **`[T]`** | §1.2 |
| `c(\beta)=c\,a(\beta)` 是唯一形状（筛子 S） | **`[T]`** | §1.3 |
| 指数 `\gamma_*` 可共用、估计不可 | **`[T]`**（裁定） | §2 |
| 逐尺度 blocking 只给幂次 `L^{\pm p}`（非 `L`-一致） | **`[T]`**（记账形式） | §3.1 |
| `\sup_L t_1/a>0`（`L`-一致性） | **`[U]`**（= C-3b 核心，不可借） | §3.2 |
| **C-2 全 `\beta`** | **`[U]`**（未变） | — |

**依赖声明**

- 本文件**不产生** `[T]` 机制；C-2 仍 `[U]`。
- `\gamma_*` 按裁定可作 `[T]` 运动学输入引用；**但不得引用 C-3b 的估计**（`\beta(a)`、连续极限、`m_L` 一致性）。
- `(RG-1)` 的 `c` 取小（`10^{-3}` 量级）以免与未知 `m_{\rm phys}` 冲突。
- 数值（`a(\beta)` 的标定、`t_1` 的窗口值）交 `辅助证明bot1`（`AGENTS.md` §7/§7.5/§7.7）；本文件不派工、不跑作业。
- 未改他人文件；本轮无数值作业。
