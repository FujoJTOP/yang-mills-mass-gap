# 分叉4 · R174（隔离解除后第 1 轮）：`(H-1)$` 的**量纲分析**（严格）；`\kappa$` 的数值**未完成**

> 隔离已由用户解除（2026-11-28），本轮起可触碰分叉3 的 `(H-UV)$`。
> 状态: `[T]`（**量纲分析**）+ `[U]`（`\kappa$` 的值）· 前置: `FORK3-R9-FINITE-STEP-BALABAN.md`、`FORK3-DELIVERABLE-UV-COMPACTNESS.md` §F.5
> 若推翻某结论：无（新增；**未**推翻 `(H-1)`）

---

## §1 我读到的 `(H-1)$`

**`FORK3-R9` §2.1：**

$$\textbf{(H-1)}\quad\big\lvert\delta_1(a)\big\rvert\ \le\ \kappa\,g(a)^2\,\big\lvert c_{\rm art}(a)\big\rvert\qquad(\kappa\ \textbf{显式常数})$$

**`R9` §2.2：`(H-1)\ \Longrightarrow\ \sup_a\lvert c_{\rm art}\rvert\le1/6\lt\infty` ⇒ `(H-UV)_1$`。**

**`R9` §5 给了四步算法（blocking / 积掉 fast / 取 `\sum p_\mu^4$` 系数 / 求 `\kappa$`），并注明单圈 Gaussian 积分**可算**。**

---

## §2 `[T]$ 量纲分析：`(H-1)` 在量纲上是**自洽**的

**`[T]$` 在格点单位（`a=1$`）下，单圈自能展开为**

$$\Pi_{\rm latt}(p)\ =\ c_0\ +\ c_2\,(\hat p)^2\ +\ c_4\,(\hat p)^4\ +\ \cdots$$

**`[T]$` 恢复 `a$`：`\Pi_{\rm phys}=(1/a^2)\Pi_{\rm latt}(ap)$` ⇒**

$$\Pi_{\rm phys}\ =\ \frac{c_0}{a^{2}}\ +\ c_2\,p^{2}\ +\ c_4\,a^{2}p^{4}\ +\ \cdots$$

$$\boxed{\ \textbf{⇒ }p^{4}\ \textbf{的系数是 } c_4\,a^{2}\ (\textbf{不是 }c_4/a^{2})\ }$$

**`[T]$` 而 artifact 系数定义为 `(p^2-\hat p^2)=\frac{a^2}{12}\sum p_\mu^4\cdot c_{\rm art}$ ⇒**

$$\boxed{\ \delta_1\ =\ \frac{c_4}{-1/12}\ =\ -12\,c_4\qquad\Longrightarrow\qquad \kappa\ =\ \frac{12\,\lvert c_4\rvert}{\lvert c_{\rm art}\rvert}\ =\ O(1)\ }$$

**`[T]$` **这就是本轮的第一个实质贡献**：它排除了一个我一开始担心的可能性 —— 即 `\delta_1$` 会因幂次计数而 `\sim g^2/a^4$` 发散。**

**`[T]$` 排除的理由：`c_4$` 是**纯数**（格点单位下无量纲）⇒ `\delta_1$` 无量纲 ⇒ `(H-1)$` 的两边同为 `O(g^2)$` ⇒ **量纲自洽**。**

**`[T]$`（我最初误算成 `c_4\sim g^2/a^2$`，是因为把 `\Pi$` 的 Taylor 展开写成连续单位下的形式；在格点单位下 `c_4$` 无 `a$` 依赖。）**

---

## §3 `[T]$ 一条**方向**核查（与 `(I3f)$` 的关系）

**`[T]$` `FORK3-DELIVERABLE-UV-COMPACTNESS.md` §F.4 的第 213 行：**

$$W_{\le\varepsilon/a}\gt0\ \Longrightarrow\ a\Delta_a\le\varepsilon$$

**`[T]$` 这是格点隙的**上界**；而 `(I3f)$` 要 `m\ge c\,a$`（**下界**）。**

$$\boxed{\ \textbf{⇒ }(H\text{-UV})\ \textbf{的 7.3 与 }(I3f)\ \textbf{方向相反、互不蕴含}\ }$$

**`[T]$` **但**这**不**破坏分解 `\textbf{Clay}\Longleftarrow(H\text{-UV})\wedge(I3f)$`**：**

**`[T]$` `(H-UV)$` 的职责是 **UV 稳定性**（`c_art$` 有界 ⇒ 连续极限存在 + `(H-rot)$`），7.3 是**独立的**「谱不塌缩」项，**不是** `(I3f)$` 的输入。**

**`[T]$` 所以两个输入是**正交的**（一个 UV、一个 IR），分解本身无误。**

---

## §4 `[U]$ `\kappa$` 的数值：**未完成**

**我尝试了 `R9` §5 的单圈计算（在 `L^4$` 环面上建二阶变分矩阵、算 `\Gamma_1=\frac12\log\det M[A]/M[0]$`、拟合 `\varepsilon^2$` 系数、取 `p^4$` 项）。**

**`[T]$` 已验证的部分：curl 构造正确 —— 横向极化的平面波给 `|{\rm curl}|^2/N=\hat p^2$` **精确**（`L=4,6,8$` 上 8 位吻合）。**

**`[T]$` 失败的部分：二阶变分矩阵 `M_0$` 的谱与预测不符：**

| `L$` | 实测 `\max{\rm eig}(M_0)$` | 预测（含规范固定） |
|---|---|---|
`2$` | `16$` | `32$` |
`3$` | `12$` | `24$` |

**`[T]$` ⇒ 规范固定项**没有生效**（或我的预测式错了）⇒ `\Gamma_1$` 的 `\varepsilon$`-标度混乱（`-92.5,\ -5.2,\ -23.7$`）⇒ **数值结果不可用。**

$$\boxed{\ \textbf{⇒ }\kappa\ \textbf{的值本轮}\textbf{未得};\quad \textbf{下一步是修 }M_0\ \textbf{的构造（或改用标准 Feynman 规则）}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§2 `(H-1)$` 的量纲分析（`\delta_1=-12c_4$`、`\kappa=12\lvert c_4\rvert/\lvert c_{\rm art}\rvert`）** | **`[T]$`** |
**§2 排除 `\delta_1\sim g^2/a^4$` 的幂次发散** | **`[T]$`** |
**§3 `(H-UV)$` 的 7.3 与 `(I3f)$` 方向相反、互不蕴含** | **`[T]$`** |
**§3 两输入正交（一个 UV、一个 IR）⇒ 分解无误** | **`[T]$`** |
**§4 curl 构造** | **`[T]$`（已验证）** |
**§4 `M_0$` 的谱 / 规范固定** | **`[T]$`（与预测不符）** |
**`\kappa$` 的值** | **`[U]$`** |
**(H-1) 的非微扰版本** | **`[U]$`** |

---

## §6 下一手

**`[T]$` 修 `M_0$`：正确加规范固定 `\frac{1}{2\xi}\sum_x(\sum_\mu(a_\mu(x)-a_\mu(x-\hat\mu)))^2$`，并验证 `{\rm spec}(M_0)=\{\hat p^2\ (\times2),\ (1+1/\xi)\hat p^2\ (\times2)\}$`。**

**`[T]$` 或改用标准格点 Feynman 规则（胶子自能的两条单圈图）直接算 `c_4$` —— 那需要 Wilson 作用量的三点/四点顶点。**

**`[T]$` 两条路都**可算**；本轮的失败是**实现**问题，不是原理问题。**

---

## §7 距离 Clay

$$\boxed{\ (H-1)\ \textbf{量纲自洽、}\kappa\ \textbf{待算};\quad (H\text{-UV})\ \textbf{的 7.3 与 }(I3f)\ \textbf{正交}\ }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
