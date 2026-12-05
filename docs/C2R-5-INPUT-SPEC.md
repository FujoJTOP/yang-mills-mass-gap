V-C10-1 OK # 构造性场论 · C2R-5：**输入规格** —— 剩余缺口需要什么样的那一条不等式

> goal `goal-77d839a8` · C2R 第 5 轮 · 2026-11-29
> 状态: **`[U]`**（本文件只写**规格与判据**，不含任何 `[T]`；不宣称 C-2）
> 前置: `docs/C2R-3-THREE-NUMBER-CRITERION.md`（`(S)`）、`docs/C2R-R2-TAIL-STURM-BRIDGE.md`（尾 Sturm `(T_\lambda)`、`\rho_*` 闭式）、`docs/C2R-4-DATA-NECESSARY-CONDITIONS.md`（数据型必要条件、§4 工具边界）、`docs/AUDIT-C2-r33.md` §15
> 若本文件推翻了某结论：无。本文件不重新引入任何被 `CF430` 定理 4.2、`CF413`、`CF425`、`CF418`、`CF430` §5 排除的输入类。

---

## §0 定位

阶段 2 的唯一 `[U]` 已被逐步逼成**一条算子不等式**。本文件把它写成可交付的**输入规格**：要证什么、量词怎么写、需要哪一类输入、语料里哪些原料落在允许类之外、以及是否需要造新工具。

**不写**：no-go 清单、距离、进度百分比。

---

## §1 目标 (A)、等价形式 (C)（须加算术）、充分证书 (B)

固定 `\beta`。记 `\hat\nu=\hat\nu_h/K(0)`、原子 `t_n=1-\lambda_n`（`w_n>0` 的通道耦合能级）、Jacobi 系数 `(a_n,b_n)`、`\delta_1=\min\operatorname{spec}(J_1)`、`\rho_*` 为 `C2R-R2` 的闭式认证隙。

| 形式 | 陈述 | 等价/蕴含 |
|---|---|---|
| **(A) level-0** | `\forall\beta\ \exists\rho(\beta)>0\ \forall L:\ t_1^{(L)}\ge\rho(\beta)` | **就是 C-2**（经 `CF430` 定理 4.1） |
| **(B) 尾 Sturm** | `\forall\beta\ \exists\lambda(\beta)>0\ \forall L:\ a_n-b_n-b_{n+1}\ge\lambda\ \ \forall n\ge1` | `(T_\lambda)`；`(T_\lambda)\Rightarrow\delta_1\ge\lambda`（**充分非等价**，`C2R-R2` 引理 3.1） |
| **(C) 余一维收缩** | `\forall\beta\ \exists\lambda(\beta)>0\ \forall L:\ \langle\psi,(h-\lambda)\psi\rangle\ge0\ \ \forall\psi\in\varphi^\perp\cap\mathcal K` | `(L1_\lambda)`；**`(B)\Rightarrow(C)`**（反向不成立：`docs/C2R-R2-TAIL-STURM-BRIDGE.md` §5 的 B3s 是有隙而截面 Sturm 界 `\to1` 的见证） |

**链条**：`(B)⇒(C)` ⇒ `\delta_1\ge\lambda`；再加**算术** `b_0^2<a_0\lambda`（`K(0..2)`，`C2R-R2` 的 `(E*)` 坍缩）⇒ `t_1\ge\rho_*>0` ⇒ `(A)`。**⇒ 这条路线严格强于 C-2：C-2 反推不出算术条件（某 `\beta` 上算术 `b_0^2<a_0\delta_1` 失败则该路线死，即使 C-2 真）。**

$$\boxed{\ \textbf{所需输入}:\quad \forall\beta\ \exists\lambda(\beta)>0\ \forall L:\ \textbf{(C)}\ \text{成立，且}\ b_0^{2}<a_0\lambda\ }$$

`\lambda` **可依赖 `\beta`、不得依赖 `L`**（C-2 的 `m` 允许依赖 `\beta`；`CF430` 定理 4.1 以「固定 `\beta`」开头）。

---

## §2 那一条充分不等式的精确形式（可写成一行）

$$\boxed{\ \textbf{(I}_\lambda)\qquad \sup_{\substack{\psi\in\varphi^\perp\cap\mathcal K\\ \|\psi\|=1}}\ \big\langle\psi,\,T\,\psi\big\rangle\ \le\ 1-\lambda\ }$$

等价写法（三者互推）：
- **算子型**：`P_{\varphi^\perp}\,T\,P_{\varphi^\perp}\preceq(1-\lambda)P_{\varphi^\perp}`（`P` 为 `\mathcal K` 内投影）；
- **系数型**：`J_1=P_{\ge1}JP_{\ge1}\succeq\lambda`，等价于尾 Sturm `a_n-b_n-b_{n+1}\ge\lambda\ (n\ge1)`；
- **谱型**：`\delta_1\ge\lambda`。

**量词**：`\forall\beta>0\ \exists\lambda(\beta)\in(0,1)\ \forall L:\ (I_{\lambda(\beta)})`。这是**一步**（非指数）、**余一维**（只要求 `\varphi^\perp`）的陈述。

---

## §3 需要的是哪一类输入（正面规格）

一条可用输入必须同时满足三条（**闭合用的那一条**不能只属于这些类；被排除类可作辅助推必要条件 —— `C2R-3` §3、`C2R-4` §2 正是这么用的；每条对应语料里一条 `[T]` 判死记录）：

1. **非矩型**：不能是 `\int E^{-p}d\nu\le C_p`（`p\ge1`）或由它导出的不等式 —— `CF430` 定理 4.2 + 尖锐性例（`K(t)=\frac{6}{\pi^2}(1+t)^{-2}` 满足全部矩约束、无隙）。
2. **非条件局部**：不能是"给定其余变量"的单链/单点条件 Poincaré 常数 —— `CF430` §5 的无质量 Gauss 反例（单点条件常数 `=1`、与 `\beta,L` 无关，却 `\mathrm{Cov}(\phi_0,\phi_x)\sim|x|^{2-d}`）；也不能升级成区域版 —— `CF413` 判该升级循环。
3. **一步、余一维、非微扰**：只需在 `\varphi^\perp` 上一步收缩（`(I_\lambda)`），不需指数衰减；且 `CF428` 的一阶消去（`\mathrm{Cov}_0(\partial_\theta q_P,q_P)=0` 精确）说明 `1-\lambda` 差**没有一阶项**，任何小 `\beta` 展开拿不到它。

$$\textbf{⇒ 规格：一条\textbf{非局部}的、关于\textbf{时间方向一步}的、\textbf{余一维}算子不等式。}$$

---

## §4 语料原料逐条对表（只写"能不能用"，不写"为什么不行"以外的清单）

| 原料 | 出处（连文件名） | 供什么 | 是否落在 §3 的允许类 |
|---|---|---|---|
| `T=M_fKM_f\succeq0`、`K` 的正核（Peter–Weyl 系数 `\ge0`） | `CF393`、`CF426-TOTAL-ACCOUNT.md` | `J` 的正性、`\mathrm{supp}\,\hat\nu\subset[0,1]`、`a_n\in[0,1]`、`b_n\le\frac12` | **允许**（结构），但**不足以**给 `(I_\lambda)` |
| 求和规则 `\sum_tK(t)=\int E^{-1}d\nu\le1` | `CF402-C2-PROVED.md`、`CF403-AUDIT-PASSED.md` | 必要条件（`C2R-4` §2–§3） | ✗（矩型，第 1 条） |
| 低能谱权 `\sum_{E_n\le\varepsilon}w_n\le\varepsilon` | `CF430` 定理 3.2 | 必要条件（`C2R-3` §3） | ✗（矩型，第 1 条） |
| IBP + species 符号（`\mathrm{Cov}(\Phi',q_P)\le0`、`1/\beta` 界） | `CF395-IBP-RESPONSE-BOUND.md`、`CF396-DELTA-FROM-SPECIES.md` | 单链条件协方差 | ✗（条件局部，第 2 条；`CF429` 亦判其不蕴含 C-2） |
| `\mathrm{Hess}V=H^++H^-`、`H^-\succeq-6\beta\#\{q_P<0\}g`、负 plaquette 密度 `\le e^{-\beta}` | `CF421-EXACT-DECOMPOSITION.md`、`CF416` | 局部二次型正性（以概率 `\ge1-e^{-\beta}`） | ✗（条件局部，第 2 条） |
| 一阶消去 `\mathrm{Cov}_0(\partial_\theta q_P,q_P)=0` | `CF428-A-IS-SECOND-ORDER.md` | 排除微扰路线 | （约束，不作为输入） |
| `\chi_L\le1`、BE `\beta<1/12`、Dobrushin `2/15` | `CF430` §2、`CF415`、`CF407` | 小 `\beta` 窗的隙 | ✗（窗口，不覆盖全 `\beta`；`CF402` 的 `e^{24\beta}` 路线同属此类） |
| FKG / Chebyshev 单调耦合 | `CF425-MONOTONICITY-FAILS.md` | 乘积序 | ✗（SU(2) 无乘积序，第 2 条） |
| Holley–Stroock 扰动拼接 | `CF418-GAP-A-SHAPE.md` | LSI 拼接 | ✗（`\mathrm{osc}\sim\beta|P|e^{-\beta}\to\infty`，第 2 条） |

**⇒ 现有 `[T]` 原料里没有任何一条同时满足 §3 的三条。** 这不是结论，是**规格的空位**：下表就是需要造的那一件。

---

## §5 需要造的新工具：最小形状（规格，不是承诺）

**目标形式**：**余一维一步收缩的"单态 + 提升"两段式证书**。

- **第 1 段（单态界，可算）**：取一个**显式**的 `e_1\propto(h-a_0)\varphi\in\varphi^\perp\cap\mathcal K`，证
  $$\langle e_1,\,T\,e_1\rangle\ \le\ 1-\lambda .$$
  这是**一个**态的 Rayleigh 商：`a_1=(m_3-2a_0m_2+a_0^2m_1)/(m_2-a_0^2m_0)`、`m_k=\sum_j\binom kj(-1)^jK(j)`，**恰好只需 `K(0),K(1),K(2),K(3)`**（`docs/C2R-6-TWO-STAGE-ATTACK.md` §1）。**注意：单态界只是 `(I_\lambda)` 的必要条件（`\lambda\le a_1`），是快速否证，不是证明的一半。**
- **第 2 段（提升步，本轮的缺口）**：把单态界提升为 `\varphi^\perp\cap\mathcal K` 上的**一致**界。若 `\{e_1,e_2,\ldots\}` 是 Lanczos 基，则 `(I_\lambda)` 等价于尾 Sturm `(B)`；**提升步就是尾 Sturm 的系数证明**。
- **第 2 段允许用的结构（规格里点名）**：
  (i) `K` 的正性：`T=M_fKM_f` 中的 `K` 是**单 plaquette Boltzmann 因子在积分核内的乘积**（逐点相乘的是被积函数，不是算子本体 —— 以避开 `INDEX-CANONICAL.md` §13 #1 的 `K_{\rm overlap}` 截断陷阱）；**但 `K` 不是张量积**（相邻空间 plaquette 在链变量上重叠）⇒ **`K` 的谱不是乘积、不显式**，可用的只有 `K\succeq0`（Peter–Weyl `c_r\ge0`）与保正性（见 `docs/C2R-10-PRODUCT-KERNEL-TAIL.md` §1）；
  (ii) `T` 与时间反演/反射的交换性（**希望，未证**；`docs/C2R-7-GAP-TWO-SECTORS.md` §1 已否定"靠对称性分扇区"的可行性：任何固定 `\varphi` 的（反）酉对称都不分裂 Krylov 空间）；
  (iii) `J_1=P_{\ge1}JP_{\ge1}` 的**压缩**结构（`\mathrm{spec}(J_1)\subset[t_1,t_2]`，`C2R-2` 定理 5.1）——它给的是**窗口**，不是下界，只能用来排除过度乐观的 `\lambda`。
- **明确不许用**：§3 的第 1、2 条；`CF430` §5 / `CF413` 的两个排除类；`CF425`（FKG/Chebyshev）、`CF418`（Holley–Stroock）、`CF402` 的 `e^{24\beta}` 路线；`CF428` 的微扰展开（一阶为零）。

**⇒ 若第 2 段只能用 §3 排除的输入，则 `(I_\lambda)` 的 `L`-一致版仍未证 —— 这就是当前 `[U]` 的确切位置。**

---

## §6 判据清单（何时可把 C-2 升 `[T]`）

1. `(I_{\lambda(\beta)})`（或尾 Sturm 全 `n`）对所有 `L` 证完；
2. 算术 `b_0^2<a_0\lambda` 对同一 `\beta` 成立（只需 `K(0),K(1),K(2)`）；
3. `\lambda(\beta)` 的 `\beta`-依赖写清，且**与 `L` 无关**；
4. 升 `[T]` 前须对 **`(I_\lambda)`（或 C-2）本身**另开独立路窗口核对 —— `C2R-3` §3 与 `C2R-4` §3 两条只是它的**弱推论**（必要条件），**不算** `AGENTS.md` §2.1 的独立路；
5. 过 `CLAUDE.md` §1.1 四模型试金石：自由场与 `M6` 上 `(I_\lambda)` **必须失败**（否则假阳性）。`C2R-2` §7 的表已给判据的正确读法。

**任一条不过 ⇒ C-2 不升 `[T]`。**

---

## §7 数值可判据（已派给 `辅助证明bot1`，本文件不重复派工）

同一批输出可判：`(N1)` `b_0^2/a_0^2<1/4`；`(N2)` 在 `\rho'=2\rho` 网格上 `t_1\ge2\rho` 或 `(a_0-t_1)^2\le b_0^2(1-2\rho)/(2\rho-t_1)`；`t_1=1-\lambda_1`（`\lambda_1` = `\hat q(0)` 通道内最高耦合特征值，**不是**真空 `\lambda_0=1`）；以及**有限截面**的尾 Sturm `a_n-b_n-b_{n+1}\ge\lambda`（`n=1..N`）——这是 `(B)` 的可认证截面形式（`docs/AUDIT-C2-r33.md` §15 的"可认证形式"）。若某 `\beta` 上 `(N1)(N2)` 同时失败，`(E*)` 在该 `\beta` 上死，比等证明更快。

---

## §8 状态与依赖声明

| 件 | 判 |
|---|---|
| 目标 (A)、等价形式 (C)（须加算术）、充分证书 (B) 的互推（`(B)⇒(C)`，反向不成立） | **`[T]`**（§1，承 `C2R-R2`/`C2R-2`） |
| 输入规格 §3（三条必要特征） | **`[U]`**（规格不是定理） |
| 原料对表 §4 | **`[T]`**（引用层面） |
| 新工具的最小形状 §5 | **`[U]`** |
| **C-2 全 `\beta`** | **`[U]`**（未变） |

**依赖声明**：
- 本文件不产生 `[T]`；所有 `[T]` 引用照 `docs/AUDIT-C2-r33.md` §15 与各前置文件。
- `(B)/(C)` 的等价与 `\rho_*` 闭式以 `docs/C2R-R2-TAIL-STURM-BRIDGE.md` 为准；`(S)` 的三数形式以 `docs/C2R-3-THREE-NUMBER-CRITERION.md` 为准；本文件只给**输入侧的规格**。
- 不引入 `CF430` 定理 4.2 排除的矩型输入、`CF425`/`CF418`/`CF413`/`CF430` §5 的排除类；不碰 C-3b；不动装配。
- 未改他人文件；本轮无数值作业。
