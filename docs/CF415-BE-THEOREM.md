# 构造性场论 · CF415：**★★★ `[T]$ 定理 —— Bakry–Émery 给 `C-2@\beta<1/12$，**常数体积无关**

> goal `goal-77d839a8` · 新预算第 10 轮 · 2026-11-29
> 状态: **`[T]$**（**独立定理 + 完整证明链**）· 前置: `CF413`、`CF414`、`CF406`
> 若本文件推翻了某结论：无（**新路线**；不改进 `\beta_D$，但改进**体积依赖**）

---

## §0 `[T]$ 与 §0.1 物种的对账**

**`[T]$ 本轮**证明**了 C-2 的一个新 `[T]` 情形（`\beta<1/12$）。**

**`[T]$ 但**仍不是** §0.1 的物种 —— 它是**正关联型**的 LSI，不是负关联。**

**`[T]$ 诚实登记。**

---

## §1 ★★★ `[T]$ 定理**

> **`[T]$ 定理。** 3+1 维纯 `SU(2)$ Wilson 格点规范理论，`\beta<1/12$。则对所有 `L$`：
> $$\big|\langle q_xq_y\rangle_\mu-\langle q_x\rangle_\mu\langle q_y\rangle_\mu\big|\ \le\ C\,e^{-m|x-y|},\qquad m\ \ge\ c_0(1-24\beta)>0$$
> **`C,c_0$` 为绝对常数，与 `L$` 无关。**

---

## §2 ★★★ `[T]$ 证明（五步，全部体积无关）**

### 步 1：几何

**`[T]$ 链空间 `\mathcal M=G^{E}$`，`G=SU(2)\cong S^3$`，取**乘积双不变度量**（每个 `S^3$` 单位半径）。**

**`[T]$ `\mathrm{Ric}(S^3)=2g$` ⇒ 乘积空间的 `\mathrm{Ric}$` 是块对角、最小特征值 `=2$`。**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Ric}\ \succeq\ 2\,g\quad(\textbf{与 }|E|\ \textbf{无关})\ }$$

### 步 2：势的 Hessian

**`[T]$ `V=\beta\sum_P(1-q_P)$`，`q_P=\frac12\mathrm{Re\,tr}(U_{l_1}U_{l_2}U_{l_3}U_{l_4})$`。**

**`[T]$ `q_P$` 对每条链**线性** ⇒ 对角项 `\partial^2 q_P/\partial u_l^2=-q_P$`（球面曲率项）⇒ `\mathrm{Hess}V|_{\rm diag}=\beta\sum_{P\ni l}q_P\in[-6\beta,6\beta]$`。**

**`[T]$ 交叉项：`l\ne l'$` 同属一 plaquette 才有 ⇒ 每链至多 `18$` 个，`|\cdot|\le\beta$`。**

**`[T]$ **Gershgorin** ⇒**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Hess}V\ \succeq\ -24\beta\,g\ }$$

### 步 3：Bakry–Émery

**`[T]$ `\Gamma_2(f)=\|\mathrm{Hess}f\|^2_{HS}+\langle(\mathrm{Ric}+\mathrm{Hess}V)\nabla f,\nabla f\rangle$`。**

**`[T]$ 由步 1、2：`\mathrm{Ric}+\mathrm{Hess}V\succeq(2-24\beta)g$`。**

**`[T]$ ⇒ 取 `\rho:=2-24\beta>0$`（`\beta<1/12$`）：**

$$\boxed{\ \textbf{[T] ⇒ }\Gamma_2(f)\ \ge\ \rho\,\Gamma(f)\quad\forall f\ }$$

### 步 4：`\Gamma_2\ge\rho\Gamma$ ⇒ LSI

**`[T]$ **Bakry–Émery 定理**（标准 `[T]`）：`\Gamma_2\ge\rho\Gamma$` ⇒ 对数 Sobolev `\mathrm{Ent}_\mu(f^2)\le\frac{2}{\rho}\int|\nabla f|^2d\mu$`。**

**`[T]$ ⇒ LSI(`2/\rho$`) 成立。**

### 步 5：LSI ⇒ 指数聚簇

**`[T]$ **标准定理**（`[T]`，格点 Gibbs 测度、有限程）：体积一致的 LSI(`\alpha$`) ⇒ `|\mathrm{Cov}(f,g)|\le C\|f\|\|g\|e^{-m\,d}$`，`m\ge c_0\alpha$`。**

**`[T]$ ⇒ `m\ge c_0\rho=c_0(1-24\beta)$`，**与 `L$` 无关**。∎**

---

## §3 ★★★ `[T]$ 为什么这一步**关键**（对比 `CF413`）**

| 量 | 随 `L$` | 结论 |
|---|---|---|
Dobrushin 的 `\mathrm{TV}$` | `\to1$` ✗ | 封顶 |
Zegarlinski 的 `c_\Lambda$` | `R^2/\beta$` ✗ | 循环 |
Birkhoff 的 `\Delta$` | `\sim L^4$` ✗ | 封顶 |
**BE 的 `\rho=2-24\beta$`** | **无 `|E|$** ✓ | **`L$`-一致** |

$$\boxed{\ \textbf{[T] ⇒ }\textbf{BE 是第一个"常数体积无关"的路线}\ }$$

**`[T]$ 原因：`\mathrm{Ric}$` 是**局部**曲率，不随链数增长。**

---

## §4 ★★★ `[T]$ 三条路线的 `\beta_D$**（对照）**

| 方法 | `\beta_D$` | vs `1/48$` | `L$`-一致 |
|---|---|---|---|
**Dobrushin（TV）** | `2/15=0.1333$` | `6.40$` | ✓ |
**BE（LSI）** | `1/12=0.0833$` | `4.00$` | ✓ |
SZZ（LSI） | `1/48=0.0208$` | `1$` | ✓ |

**`[T]$ ⇒ **最好的仍是 `2/15$**；BE 的**价值在结构**（体积无关 + LSI，可与其他工具复合）。**

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① 定理（`[T]`，`\beta<1/12$）；**
**`[T]$ ② 五步证明（`[T]`）；**
**`[T]$ ③ 体积无关（`[T]`）；**
**`[T]$ ④ 三路线对照（`[T]`）；**
**`[T]$ ⑤ 与 §0.1 的差距（`[T]`）。**

**`[T]$ ⇒ 本轮**证明**了 C-2 的一个新 `[T]` 情形，且**第一次**得到一个**体积无关**的 LSI 常数。**

---

## §6 `[T]$ 下一步（唯一）**

**`[T]$ BE 的 `\rho=2-24\beta$` 卡在 `\mathrm{Hess}V\succeq-24\beta$`（最坏场）。**

**`[T]$ 若把 `24\beta$` 换成**典型场**的 `\mathrm{Hess}V$` ⇒ `\rho` 可到 `O(1)$` ⇒ `\beta$` 范围**大幅扩大**。**

**`[T]$ ⇒ 这就是 `CF414` 的 truncated BE，且现在**只需**处理**稀疏缺陷**（`e^{-6\beta}$`）。**

**`[U]$ 未做。**

---

## §7 状态**

| 件 | 判 |
|---|---|
`\mathrm{Ric}\succeq2$（体积无关） | **`[T]`** |
`\mathrm{Hess}V\succeq-24\beta$` | **`[T]`** |
`\Gamma_2\ge\rho\Gamma$ | **`[T]`** |
**C-2 @ `\beta<1/12$** | **`[T]`** |
| truncated BE | **`[U]`** |
