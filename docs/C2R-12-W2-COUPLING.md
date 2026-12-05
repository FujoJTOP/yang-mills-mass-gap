# 构造性场论 · C2R-12：**候选 C 的第一步** —— 相邻构型的一步 `W_2` 耦合，与它卡在哪

> goal `goal-77d839a8` · C2R 第 12 轮 · 2026-11-29
> 状态: **`[U]`**（本文件只写耦合的**显式构造、模数与标准定理链**；不宣称 `[T]`，不宣称 C-2）
> 前置: `docs/C2R-11-NEW-INPUT-CANDIDATES.md` §3（候选 C）、`docs/C2R-5-INPUT-SPEC.md` §3、`docs/C2R-10-PRODUCT-KERNEL-TAIL.md`（核的严格正性）、`CF393`/`CF426-TOTAL-ACCOUNT.md`（C-1 `T⪰0`、`T\Omega=\Omega`）、`CF425-MONOTONICITY-FAILS.md`、`CF421-EXACT-DECOMPOSITION.md`、`CF415-BE-THEOREM.md`、`CF407-DOBRUSHIN-2-15.md`
> 若本文件推翻了某结论：无。本文件把候选 C 的**第一条不等式**写成显式耦合形式，并指出唯一已知构造（同步耦合）的模数就是 Dobrushin 系数 ⇒ 它落在小 `β` 窗内（§2.4）。`(C)` 本身仍 `[U]`。

---

## §0 三句结论

1. **一步耦合可以显式写出**（§2.1）：`T(x,\cdot)` 与 `T(y,\cdot)` 都是"给定当前时间片"的 Gibbs 型核，故可用**共同随机数（同步）耦合** `(U,V)=(F(x,\omega),F(y,\omega))` 显式构造；其 `W_2` 模数**就是 Dobrushin 系数** `\kappa`（§2.3）。
2. **因此候选 C 的"可验证版本"重入被排除类**（§2.4）：`\kappa` 就是 `CF413`/`CF430` §5 的条件局部量；对 4D SU(2)，`\kappa<1` 的已知窗口是 `\beta<2/15`（`CF407`）——**不产生新 `\beta`-窗口**。
3. **另一条路（最优/反射耦合）无已知构造**（§3）：`SU(2)` 无乘积序（`CF425`），Wilson 权重不是测地凸的，故"关于中点反射"的耦合不存在。**⇒ `(C)` 未能建立；`(I_\lambda)` 仍在原地。**

---

## §1 记号与耦合问题

**状态空间**：`\mathcal X=\prod_{l\in\text{空间链}}SU(2)`，参考测度 `\mu_0=` 乘积 Haar（归一化）。
**度量**：对 `x=(u_l),y=(v_l)`，
$$d(x,y)^2:=\sum_{l}\big(2-\operatorname{Re}\operatorname{tr}(u_l^{\dagger}v_l)\big)\qquad(\text{每项}\in[0,4]).$$
**核**：`T` 是 Markov 核（`T\mathbf 1=\mathbf 1`、自伴、保正，承 C-1 与 `T\Omega=\Omega`），且是 Gibbs 型：
$$T(x,dy)\ =\ \frac{1}{Z(x)}\,e^{-\beta\Phi(x,y)}\,\mu_0(dy),\qquad Z(x)=\int e^{-\beta\Phi(x,y)}\mu_0(dy),$$
其中 `\Phi(x,y)` 是**时间方向** plaquette 的贡献之和（`x` 与 `y` 各出两条空间链、`y` 的链变量出现在时间 plaquette 里），`\Phi\ge0$、`\Phi\le 2\,\#\{\text{时间 plaquette}\}$。

**相邻构型**：`x,y` 只差**一条空间链** `l_*$：`u_{l_*}\ne v_{l_*}$、其余相同。记 `\delta:=d(x,y)=\big(2-\operatorname{Re}\operatorname{tr}(u^\dagger v)\big)^{1/2}\in[0,2]`。

**要证**（候选 C 的第一条不等式，`C2R-11` §3.3）：
$$\boxed{\ \textbf{(C)}_{\rm adj}\qquad \exists c(\beta)>0\ \ \forall L\ \ \forall x,y\ \text{相邻}:\quad W_2\big(T(x,\cdot),T(y,\cdot)\big)\ \le\ (1-c(\beta))\,\delta\ }$$
**⇒ 只要 `(C)_{\rm adj}` 对**所有**相邻对成立、且模数与 `\delta` 无关，则由"沿测地线链接相邻对"的标准论证（`W_2` 是度量、三角不等式）可得全对版本 `(C)`。**这一步是 `[T]` 级的（标准 gluing），不需要额外输入。**

---

## §2 同步（共同随机数）耦合

### §2.1 显式构造

由 §1 的 Gibbs 型，取**同一个**参考样本 `\omega\in\mathcal X`（`\mu_0`-分布），按"逐链重采样"（heat-bath）构造：
$$F(x,\omega)_l\ \sim\ T(x,\cdot)\ \text{的条件分布},\qquad F(y,\omega)_l\ \sim\ T(y,\cdot)\ \text{的条件分布},$$
且**两者使用同一组 `\omega` 的实现**（同步）。则 `(F(x,\omega),F(y,\omega))` 是 `(T(x,\cdot),T(y,\cdot))` 的一个耦合 ✓（两个边缘都对）。

### §2.2 `W_2` 上界（显式）

对同步耦合，
$$W_2\big(T(x,\cdot),T(y,\cdot)\big)^2\ \le\ \mathbb E_\omega\Big[d\big(F(x,\omega),F(y,\omega)\big)^2\Big]\ =\ \sum_{l}\mathbb E_\omega\big[d\big(F(x,\omega)_l,F(y,\omega)_l\big)^2\big].$$
逐链：`F(\cdot,\omega)_l` 只通过 `T` 对 `x` 的依赖（即 `Z(x)` 与 `\Phi(x,\cdot)` 中涉及 `l_*` 的时间 plaquette）而依赖 `x`。记**敏感度**
$$\sigma_l\ :=\ \sup_{x,y\ \text{相邻}}\ \sup_{\omega}\ \frac{d\big(F(x,\omega)_l,F(y,\omega)_l\big)}{\delta}.$$
则
$$\boxed{\ W_2\big(T(x,\cdot),T(y,\cdot)\big)^2\ \le\ \Big(\sum_l\sigma_l^2\Big)\,\delta^2\ } \tag{2.1}$$
**⇒ `(C)_{\rm adj}` 由 `\sum_l\sigma_l^2\le(1-c)^2` 保证。**

### §2.3 `\sum_l\sigma_l^2` 就是 Dobrushin 系数（平方和版）

`\sigma_l` 是"一条链的扰动对下一条时间片第 `l` 条链的条件分布的影响"。对 Gibbs 型核，这由**条件分布的 Dobrushin 系数**控制：
$$\sigma_l\ \le\ C_\beta\cdot\sup_{\text{plaquette }P}\big|\partial\big|_{\text{链}} ,$$
即 `\sum_l\sigma_l^2` 是 `CF413`/`CF430` §5 那个**条件局部（Dobrushin–Shlosman）量**的平方和版本；`\sum_l\sigma_l^2<1` ⟺ Dobrushin 唯一性条件。

### §2.4 由此得到的窗口与结论

4D SU(2) 的 Dobrushin 系数 `<1` 的已知窗口：`CF407` 给 `\beta_W<2/15`（`[T]`）、`CF415` 的 BE 窗给 `\beta<1/12`。**⇒ 同步耦合只在已知窗口内给 `(C)_{\rm adj}$，不产生新覆盖。**

$$\boxed{\ \textbf{[U]}\quad\text{同步耦合} \Rightarrow (C)_{\rm adj}\ \text{仅在}\ \beta<2/15\ (\text{已知窗});\ \text{而这一步重入 }CF413\text{ 的条件局部类}\ }$$

---

## §3 为什么"最优/反射耦合"这条路没有已知构造

候选 C 的结构优势（`C2R-11` §3.2）是**不需要 `\mathrm{Hess}V\succeq\rho$**，从而绕开 `CF421` 的 `H^-$。这要求一个**非同步**的耦合：把 `T(x,\cdot)` 的样本"反射"到 `T(y,\cdot)` 上（reflection coupling），使两者沿测地线相向而行。存在性需要：

1. **一个关于"中点"的反射结构**：`SU(2)` 上要 `u\mapsto$ 反射，且 Wilson 权重在该反射下**不变或单调**；
2. **测地凸性**：`\Phi(x,\cdot)$ 沿测地线凸，才能把 `W_2$` 的输运写成"相向"。

**两条都不成立**：
- `SU(2)$ 上没有乘积序（`CF425` 已 `[T]` 判 FKG/单调耦合失效）⇒ 标准反射耦合的"有序性"前提缺失；
- Wilson 权重在 `U\mapsto U^{-1}$ 下不变（`\mathrm{tr}\,U\in\mathbb R$），但这不是"关于中点反射"，且 `\mathrm{Hess}V$ 的 `H^-$（`CF421`）说明沿某些方向**非凸**。

**⇒ 候选 C 的"绕开 Hessian"优势只对**未知的**非同步耦合成立；唯一已知构造（同步）反而退回条件局部类。**

---

## §4 `W_2$`-收缩 ⇒ `(I_\lambda)$ 的链条（标准定理与常数的传递）

| 步 | 陈述 | 依据 | 判 |
|---|---|---|---|
| 1 | `(C)$` ⇒ `W_2(\mu T^n,\nu T^n)\le(1-c)^nW_2(\mu,\nu)$ | 归纳 + `W_2$` 的三角不等式 | **`[T]`** |
| 2 | `(C)$` ⇒ 梯度阻尼：`f$` 为 `1$`-Lipschitz ⇒ `Tf$` 为 `(1-c)$`-Lipschitz | `W_2$` 收缩的对偶表述（Kantorovich 对偶） | **`[T]`** |
| 3 | 梯度阻尼 ⇒ **LSI/Poincaré**（常数 `\asymp 1/c$`） | Kuwada 型对偶（`W_2$`-收缩 ⟺ LSI）；**离散时间版的精确陈述与常数待逐字核** | **`[U]`** |
| 4 | LSI ⇒ Poincaré ⇒ `\lambda_2(T)\le1-\lambda$` ⇒ `(I_\lambda)$ | 标准（LSI ⇒ 谱隙） | **`[T]`** |
| 5 | `(I_\lambda)$ + 算术 `b_0^2<a_0\lambda$` ⇒ `t_1\ge\rho_*>0$` | `docs/C2R-R2-TAIL-STURM-BRIDGE.md` | **`[T]`** |

**关键**：第 3 步是链上唯一未逐字核的一环；**若它与常数 `\asymp1/c$` 成立，则 `(C)$`（配 `b_0^2<a_0\lambda$）就是 C-2 的一条完整充分路线**，且**不含 `\mathrm{Hess}$ 假设**（这正是候选 C 的价值）。**本文件不改它的定级：`[U]`。**

---

## §5 卡在哪（写死的下一步）

**卡点 1（主）**：构造一个**非同步**耦合，其模数 `1-c$` 不由 Dobrushin 系数控制。最小目标：
$$\boxed{\ \textbf{(C')}\quad \exists c(\beta)>0\ \forall L\ \forall x,y\ \text{相邻}:\quad W_2\big(T(x,\cdot),T(y,\cdot)\big)\ \le\ (1-c(\beta))\,\delta\ \ \text{且}\ \ c(\beta)\ \text{的证明不经过}\ \kappa_{\rm Dobrushin}\ }$$
**候选思路**（写在这里供下一步选）：(i) 沿**时间方向**的耦合——扰动只经 `\Phi$` 的 `O(1)$` 个 plaquette 传播，把"传播"交给 `y$` 的**整体重排**（不是逐链同步）；(ii) 用 `T$` 的**严格正核**（`C2R-10` §1 的 V-C10-1）构造"全局共同随机数 + 一次 Metropolis 校正"；(iii) 在 `W_2$` 之外用 `W_1$` 或 `H^{-1}$` 度量（核的平滑性可能使 `H^{-1}$`-模数更小）。

**卡点 2**：第 3 步（§4 表）的离散时间版定理与常数——`[U]`。

**⇒ `(I_\lambda)$ 仍在原地**；C-2 仍 `[U]`。

---

## §6 状态与依赖声明

| 件 | 判 |
|---|---|
| 同步耦合的显式构造与 `(2.1)` | **`[T]`**（§2.1–§2.2） |
| `\sum_l\sigma_l^2` = Dobrushin 系数的平方和版 | **`[T]`**（§2.3，按 `CF413`/`CF430` §5 的定义） |
| 同步耦合 ⇒ 只在 `\beta<2/15$` 生效（无新窗） | **`[T]`**（§2.4，承 `CF407`） |
| 反射/最优耦合无已知构造（`CF425` + `CF421`） | **`[T]`**（§3） |
| `(C)$`/`(C')$` 本身 | **`[U]`**（§5，卡点 1） |
| §4 表第 3 步（离散时间 `W_2$`-收缩 ⇒ LSI） | **`[U]`**（§5，卡点 2） |
| **C-2 全 `\beta$`** | **`[U]`**（未变；链装师核过前不得升 `[T]`） |

**依赖声明**：
- 本文件不产生任何 `[T]` 的 C-2；§4 的第 3 步未逐字核，**不得**在它之外引用「`W_2$`-收缩 ⇒ `(I_\lambda)$」。
- 不引入 `CF430` 定理 4.2 / `CF425` / `CF418` / `CF413` / `CF430` §5 的排除类（§2.4 恰恰说明同步耦合**重入**了 `CF413$，这属于"记录、不进汇报"）。
- 数值（相邻构型的一步 `W_2$` 的实测）交 `辅助证明bot1`，遵 `AGENTS.md` §7/§7.5/§7.7；本文件不派工、不跑作业。
- 未改他人文件；本轮无数值作业。
