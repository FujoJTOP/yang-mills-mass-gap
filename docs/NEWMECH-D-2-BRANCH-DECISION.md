# NEWMECH-D · 第 2 轮：**分支裁决** —— D-a / D-b 的第一条可核不等式，以及它们能否产生指数率

> goal `goal-77d839a8`（组目标「4D 纯 SU(2) 链收尾」· 阶段 2 · 自主创造）· 装配线 C 链 · 第 2 轮（本线）· 2026-11-29
> 状态: **`[T]`**（T1 单-`n` 门槛、T2 位移系数第一条=奇偶、根界方向、$G=\det(h-caT)$ 恒等式）+ **`[C]`**（$N_{\text{low}}\gtrsim L^3$ 的动力学输入）+ **`[U]`**（机制本身）
> 前置: `NEWMECH-D-1-RATE-MATCHING-AND-SIGN-CRITERION.md`（D1/D2）、`C2D-1-FREDHOLM-ZERO-ORDER.md` §2/§5/§6.3、`FORK4-R61-THEOREM-36-ZN-LOWER-BOUND.md`、`FORK4-R63-VOLUME-CORRECTION.md`、`AUDIT-NEWMECH-ACID-TEST.md` §1/§4
> 若本文件更正某结论：**自纠** `NEWMECH-D-1-RATE-MATCHING-AND-SIGN-CRITERION.md` §4.2 候选 D-a 的提法——「缺陷压强 + **体积**次可加性」是**错变量**：正确的次可加性在 `n` 上（给恒等式、不给估计），体积语言与本判据无关（§1.2）。

---

## §0 三句结论（裁决）

1. **D-a 不能产生指数率。** 正确的次可加性在 `n` 上：`\tilde Z_{n+m}-1\le(\tilde Z_n-1)(\tilde Z_m-1)` ⇒ `\log(\tilde Z_n-1)` 次可加 ⇒ Fekete 给 `m=\lim-\frac1n\log(\tilde Z_n-1)`——这是**恒等式**（`FORK4-R61` 的同一结论），不产生估计。而**单-`n` 判据有门槛（T1）**：`(\star_n)` 型要 `L`-一致，必须 `n\ge\log N_{\le1}/(1-\gamma)`，其中 `N_{\le1}=\#\{k:E_k\le1\}`；一旦低谱有单粒子连续谱（`N_{\le1}\gtrsim L^3`，`[C]`），**固定 `n` 的判据在 `L\to\infty` 失败**。⇒ D-a 在物理尺度上不可执行。

2. **D-b 不能产生指数率。** 位移系数判据的第一条（`j=0`）**就是奇偶式**（`=1/(e^m)` 的计数的奇偶，不是间隙）；`j\ge1` 的族与 `(I^a_\lambda)` **等价**（`C2D-2` §6），故没有更弱的成员可用；而由系数到根的界（Maclaurin / Fujiwara / Cauchy）**全是上界**，给不了 `e^m` 的**下界**（方向反）。

3. **主攻选定：`NEWMECH-D-1` 的 D2 实区间上确界判据** `\Delta_L(\beta)=\sup_{z\in(1,1+ca]}D_L(z)<0`。它需要的输入是一条**乘性/正性**估计（§3.2），**不是**模长（撞 `C2D-1` §5 天花板）、不是矩（`CF430` 4.2）、不是 `\beta`-Taylor（墙）。四模型预期：自由场/`M6` **不可实例化**（`T` 非迹类）⇒ 正确失败；2D YM/单 plaquette 通过。**机制仍 `[U]`，本轮不宣称 `[T]`。**

---

## §1 `[T]` T1：单-`n` 判据的门槛（D-a 的裁决依据）

### 1.1 陈述与证明

记 `N(\Delta):=\#\{k\ge1:E_k\le\Delta\}`（`E_k=-\log(\lambda_k/\lambda_0)`），`\tilde Z_n-1=\sum_{k\ge1}e^{-nE_k}`。

**定理 T1.** 对任意 `n\ge1`、`\Delta>0`：`\tilde Z_n-1\ \ge\ N(\Delta)\,e^{-n\Delta}`。故若
$$(\star_n)\qquad \tilde Z_n(\beta)-1\ \le\ e^{-\gamma n}\qquad(\gamma>0\ \text{与 }L\text{ 无关})$$
则
$$\boxed{\ N(\Delta)\ \le\ e^{n(\Delta-\gamma)}\qquad\forall\Delta>\gamma\ }$$
特别 `\Delta=1`：`N(1)\le e^{n(1-\gamma)}`。**⇒ `(\star_n)` 要 `L`-一致，必须 `\sup_L N(1;L)<\infty`（若 `\gamma<1`）；否则需要 `n\ge\log N(1)/(1-\gamma)`，即 `n` 随 `L` 增长。**

**证明.** 只数 `E_k\le\Delta` 的项：`\sum_{k\ge1}e^{-nE_k}\ge\sum_{k:E_k\le\Delta}e^{-n\Delta}=N(\Delta)e^{-n\Delta}`；代入 `(\star_n)` 并取对数。∎

**注 1.1（与 `C2D-1` §6.3 的关系）.** `C2D-1` §6.3 给的是同一条估计的「`n\gtrsim L^3`」读数；本轮把它写成**严格的必要条件**并对 `(\star_n)` 全体成立——即 `FORK4-R61` 定理 36 的**有限-`n` 版**只在多重数有界时可 `L`-一致，这正是 `FORK4-R63` 的「广延性」问题的精确化。

**注 1.2（动力学输入，`[C]`）.** `N(1)\gtrsim L^3` 的物理依据：低谱含单粒子连续谱，`p`-格点间距 `2\pi/L`、`E(p)\le1` 的模数 `\sim L^3`。**⇒ T1 的裁决是 `[T]`（条件于 `N(1)\to\infty` 这一 `[C]` 输入）。** 若某模型 `N(1)=O(1)`（如单 plaquette 子模型），单-`n` 判据可以 `L`-一致——与酸测表不冲突。

### 1.2 自纠：D-a 的「体积次可加性」是错变量

`\frac1{L^3}\log G_L(z)` 的**体积**次可加性控制不了 `z`-半径：判据是 `\sum_n\frac{z^n}{n}(\tilde Z_n-1)` 的**收敛半径**，即 `n`-方向的指数率。**正确的次可加性在 `n` 上**：
$$\tilde Z_{n+m}-1=\sum_{k\ge1}e^{-(n+m)E_k}\ \le\ \Big(\sum_{k\ge1}e^{-nE_k}\Big)\Big(\sum_{j\ge1}e^{-mE_j}\Big)=(\tilde Z_n-1)(\tilde Z_m-1)$$
（左端每项是右端 `k=j` 的一项，全正）。⇒ `a_n:=\log(\tilde Z_n-1)` 次可加 ⇒ `\lim a_n/n=\inf a_n/n` 存在 `=-m`（Fekete）。**这给出 `FORK4-R61` 恒等式的第二个证明，但不给估计。** ∎

---

## §2 `[T]` T2：D-b 的第一条不等式就是奇偶，且根界方向反

### 2.1 位移系数判据（复述 `C2D-2` §6）

`E_L(z)=G_L(z)=\prod_{k\ge1}(1-z\lambda_k)` 实根、全 `\ge e^{m}`。`R>1` 时
$$E_L\ \text{的根全}\ \ge R\iff \gamma_j(R):=(-1)^{N_L-j}\frac{E_L^{(j)}(R)}{j!}\ \ge0\quad(j=0,\ldots,N_L).$$

### 2.2 `j=0` 是奇偶式

`\gamma_0(R)=(-1)^{N_L}E_L(R)`；而由零点全实 `\ge1`：
$$\operatorname{sign}E_L(R)=(-1)^{N(R)},\qquad N(R):=\#\{k\ge1:\lambda_k>1/R\}.$$
**⇒ `\gamma_0(R)\ge0` 只等价于 `N(R)\equiv N_L \pmod 2`——一个奇偶计数，不是「`N(R)=0`」。** 要得到 `N(R)=0` 必须用 `j\ge1` 的项，而整族与 `(I^a_\lambda)` **等价**（`C2D-2` §6 已证），故**没有更弱的成员**。∎

### 2.3 `[T]` 根界方向（为什么 D-b 注定给不出 `e^m` 的下界）

由系数到根的标准界全部是**上界**：Maclaurin（`S_j^{1/j}` 递减，`S_j=e_j/\binom Nj`）、Fujiwara（`|z|\le2\max_{j\ge1}|a_j/a_0|^{1/j}`）、Cauchy（`|z|\le1+\max|a_j/a_0|`）。它们给的是 `|z_k|\le\cdot`，即 `\lambda_k\ge\cdot` ⇒ **`m=-\log\lambda_1` 的上界**。**要 C-2 的是 `m` 的下界，方向相反。** ∎
（这与 `FORK4-R60` 的「系数即谱 ⇒ 循环」不同：那说的是信息量；本节点说的是**不等号方向**，更强。）

---

## §3 主攻：D2 的实区间上确界

### 3.1 判据（引 `NEWMECH-D-1` D2，形状按 D1 修正）

$$\boxed{\ (I^a_\lambda):\ \forall\beta>0\ \exists c>0\ \forall L:\quad \Delta_L(\beta):=\sup_{z\in(1,\,1+c\,a(\beta)]}D_L(z)\ <\ 0\ }$$
等价写法（`[T]`，本轮补充的恒等式）：令 `h_L:=1-T_L`（`\succeq0`，`1^\perp` 上无零本征值 ⟺ 隙），则
$$\boxed{\ D_L(z)\big|_{1^\perp}=\det\big(h_L-(z-1)T_L\big)_{\,1^\perp}\ }$$
（因 `1-zT=(1-T)-(z-1)T`）。⇒ `(I^a_\lambda)` ⟺ 相对形式界
$$\langle\psi,T_L\psi\rangle\ \le\ \frac{1}{1+c\,a(\beta)}\,\|\psi\|^2\qquad\forall\psi\in1^\perp .$$
**这是本线能给的最干净的形状：一条 Hardy 型相对界**（`T` 相对 `h=1-T`）。它仍是靶本身，不是输入——本轮不假装它是估计。

### 3.2 它需要的输入（规格）

**(M) 乘性/正性输入（`[U]`）**：存在 `C<\infty` 与 `\beta`-无关，使
$$\big|\log G_L(z)\big|\ \le\ C\,L^3\,\frac{(z-1)^2}{a(\beta)}\qquad\forall z\in(1,1+ca(\beta)],\ \forall L .$$
**理由**：`G_L(z)>0` 对 `z<e^m` 恒成立；判据的真内容是 `\log G_L` 在 `z=1+ca` 处**有限**。若 `\log G_L` 的增长被 `L^3\cdot(z-1)^2/a` 控制，则 `z=1+ca` 处有限且 `G>0`。**这不是模长界**（`\log G` 不是 `|D|`；`C2D-1` §5 的天花板不适用）、**不是矩**（不经过 `\{e_j\}` 或有限个 `Z_n`）、**不是 `\beta`-Taylor**（对每个 `\beta` 独立）。
**窗口与量词**：`\beta` 全开、`L` 全称、`c\le m_\text{phys}`（D1 锐性）；`a(\beta)` 取 C-3b 靶形。
**为什么它不是 `Z_n` 型**：`(M)` 约束的是 `z`-方向**二次消失**（整体的、非逐项），而 `(\star_n)` 约束的是 `n`-方向指数衰减（逐项、且被 T1 判死）。两者不等价；`(M)` 不需要任何单-`n` 界。

### 3.3 四模型酸测的预期读数

| 模型 | 精确事实 | `(M)`/D2 的预期 | 判 |
|---|---|---|---|
| 无质量自由场 | `m=0`、连续谱 | `T` 非迹类 ⇒ `D`/`G` 无定义 ⇒ **不可实例化** | 失败 ✓ |
| `M6`（谐振子⊗自由模） | `G''=2\omega>0`、`m=0` | 同上（自由模连续谱） | 失败 ✓ |
| 2D YM | `m=3g^2/8` | 单链热核积 ⇒ `G` 因子化；取 `a:=3g^2/8`、`c=1` 时 `(M)` 成立（`\log G` 在 `z=1+a` 处有限） | 通过 |
| 单 plaquette | `\Delta_0=-0.0691`、2-链速率 `\approx0.340` | 有限维、`\lambda_1<1` ⇒ 存在 `c` 使命题成立 | 通过 |

**诚实说明**：`(M)` 是**充分条件**（不是等价式），所以四模型酸测在这里**有**判别力（与 `NEWMECH-D-1` §5 对**等价式**的注不同）；但它在本轮**未被证明**，上表是**预期**，不是读数。

---

## §4 状态与下一手

**`[T]`（本轮）**：T1（单-`n` 门槛，含 `N(\Delta)\le e^{n(\Delta-\gamma)}`）；T2（`j=0` = 奇偶 + 根界方向）；§1.2 次可加性在 `n` 上的正确形式（`FORK4-R61` 恒等式的第二证明）；§3.1 的 `D|_{1^\perp}=\det(h-(z-1)T)` 恒等式与相对形式界。
**`[C]`**：`N(1;L)\gtrsim L^3`（低谱单粒子连续谱）。
**`[U]`**：`(M)`，即 §3.2 的乘性输入；以及它 ⇒ `(I^a_\lambda)` ⇒ C-2 的链条（`(M)⇒(I^a_\lambda)` 本身是 `[T]`，逆不成立）。

**裁决（回答任务第 1 条）：D-a 与 D-b 都产生不了指数率**——D-a 被 T1 的 `L`-门槛挡住，D-b 的第一条是奇偶、整族是等价式、根界方向反。**主攻换成 D2 + `(M)`。** 两形状的逐行写法见 §5。

---

## §5 两形状的一行写法与收条（按 `Chief` 的分工：δ₁-半证书 vs genuine contraction）

**形状 A（δ₁-半证书）**：判据只给 `(I_\lambda)` 的**隐式** `\lambda`（如 `\delta_1>0`），要进阶到 C-2 必须过算术 `b_0^2<a_0\lambda`（`V-C13-6`）⇒ 只覆盖有界 `\beta`（`\beta=4` 差 207 倍），且 `\lambda(\beta)` 的**增长速率**必须追上 `b_0^2/a_0`。
**形状 B（genuine contraction / 直接 `\nu([0,m])=0`）**：判据**直接**给 `\lambda_1\le1-c\,a(\beta)`（或直接 `\nu([0,m])=0`）⇒ 算术**不需要**（`Chief` 转 `NEWMECH-2` 的这一点，从本线看成立：算术只是"隐式 `\lambda`"的换算代价）。

| 候选 | 形状 A（经算术） | 形状 B（genuine / 直接） |
|---|---|---|
| **D-a**（缺陷压强 / `Z_n`） | `\tilde Z_n-1\le e^{-\gamma n}` ⇒ `\lambda_1\le1-\gamma` + 算术。**撞双墙**：`V-C13-6`（`b_0^2/a_0=O(a)` 只覆盖有界 `\beta`）+ **T1**（`n\ge\log N_{\le1}/(1-\gamma)`，固定 `n` 在 `L` 大时失败） | `\tilde Z_n-1\le e^{-c\,a(\beta)n}`（无算术）。**T1 仍杀**：`n\ge\log N_{\le1}/(1-ca)`，即 `n\gtrsim L^3/(1-ca)` |
| **D-b**（位移系数） | `\gamma_j(R)\ge0` 族 ⇒ `\delta_1>0` + 算术。**撞 `V-C13-6` + T2**：`j=0` 是奇偶（`E(R)` 的符号 = `(-1)^{N(R)}`），`j\ge1` 族与 `(I^a_\lambda)` 等价；根界（Maclaurin/Fujiwara/Cauchy）只给**上界**（方向反） | `\Delta_L(\beta)=\sup_{(1,1+ca]}D_L<0`：**无算术**，且**就是** `(I^a_\lambda)`，也是直接 `\nu([0,m])=0` 的实形式。**但它不给输入，只给编码**——输入仍须 `(M)`（§3.2） |

**⇒ 收条：**
1. **形状 A 下两条全灭**（D-a 撞 T1、D-b 撞 T2；都与 `V-C13-6` 的 β 窗独立地死）。
2. **形状 B 下只剩 D-b 的等价形式**（即 §3.1 的 D2/`(I^a_\lambda)`）；D-a 仍被 T1 杀（T1 与算术无关，是 `n`-方向的）。
3. **最终收一条：`(I^a_\lambda)`（D2，纯形状 B，无算术）+ `(M)`（乘性输入，§3.2）。** `(M)` 若成立，不经过 `b_0^2/a_0`，不受 `V-C13-6` 约束；`c` 由 D1 钉为 `\le m_\text{phys}`。
4. **对 `NEWMECH-2` 的依赖声明**：从本线看，「genuine contraction 不需要算术」成立，但**必须带速率**——`\lambda_1\le1-c\,a(\beta)` 而非 `\lambda_1\le1-c`（否则由 D1 在 `\beta\to\infty` 自相矛盾）。`c` 的锐上界是 `m_\text{phys}`。
## §6 下一手与依赖声明

**下一手**：`(M)` 的第一次可核尝试——在 P3 单 plaquette 子模型与 2D YM 上验证 `(M)` 的常数结构（可交 `辅助证明bot1` 算 `\log G_L(z)` 随 `z-1` 的二次率）；若 `(M)` 在任一模型上不成立，说明该形状错，立即换形状（不修补）。
**依赖声明**：D1 的速率形状 `c(\beta)=c\,a(\beta)`（`c\le m_\text{phys}`）是本轮与上轮的共同前提；D-a/D-b 不再投入。C-2 仍 `[U]`。
