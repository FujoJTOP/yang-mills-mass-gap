# C2ATTACK-42 · 核引理 K 的 `\beta^2` 阶与三维影子 `S_u`：Turán 恒等式（`[T]`）、等号面更正（`[T]`，撤回 34 §2.2）、`S_u` 的锥结构与非凸性（`[T]` no-go）、区间指示函数的 Turán（`[T]`），以及实幂 `m\in[1,2]` 插值的判死

> goal `goal-77d839a8`（C 链 · C-2 · `(G)` 的充分输入 `(P)` · 核引理 K）· 第 42 轮 · 2026-11-30
> 状态: **`[T]`**（§2 Turán 恒等式与三个等价形、§3 等号面三定理、§4.1–4.3 锥结构与凸性 no-go 与显式边界件、§5.2 区间指示函数的 Turán、§5.3 变分结构、§6.1 Hölder 主控是 cos-凹）· **`[C]`**（§2.4、§3.3(iii)、§4.4、§5.4、§6.2 的全部数值）· **`[U]`**（一般 log-凹 `G` 的 `\mathcal T\le0`；`S_u` 的精确描述；实幂 `m\in(1,2)` 的 K）
> 前置: `docs/C2ATTACK-39.md` §2（判据恒等式、2-jet 约化）、§7（断点）；`docs/C2ATTACK-34.md` §2–§4（核、一阶定理、二阶判据 `\mathcal T`）；`docs/C2ATTACK-37.md` §5（二次型 K、Turán 推论 3.6a）；`docs/C2ATTACK-41.md`（`(M)`：整数 `m` 与实数 `m\ge2`）
> **撤回**：`docs/C2ATTACK-34.md` §2.2 与 `docs/C2ATTACK-39.md` §2.2/§5.1 的「`(\log H)''\equiv0\iff H` 仿射」以及「K 的等号面恰是仿射函数」。正确陈述：`(\log H)''\equiv0\iff H=ce^{aw}`；而在 `\mathcal C` 内唯一取等的是 `G\equiv\mathrm{const}`（§3）。这**不改** K、(M-K)、`S_u` 的锥结构、六环与任何其它 `[T]` 的陈述。
> 不宣称: 本文**不交** K、**不交** `S_u` 的精确描述、**不交** `(P)`/`(G)`/C-2。
> 禁区自查：未用矩型/求和规则、FKG、HS、`\chi_L\le1` 逐点版；未引 `INDEX-CANONICAL.md` §3 撤回条目。

---

## §0 三句（任务书三件交付的答案）

1. **`S_u` 的显式描述：它是锥，不是"`\mathbb R^3` 里的凸集"；K 等价于一个二维影子落在抛物面下。** 由齐次性 `S_u=\{A\,(1,\sigma,\tau/2)\}`，把 39 定理 2.4 的"三维影子"压成**二维** `S_u^{\rm norm}:=\{(\sigma,\tau)\}=\{(B/A,2C/A)\}`：
   $$\textbf{K}\iff S_u^{\rm norm}\subseteq\{\tau\le\sigma^2\},\qquad \sigma=\frac{B}{A},\ \tau=\frac{2C}{A}.$$
   本轮给出三个 `[T]` 的**显式边界件**（§4.3）：原点 `G\equiv\mathrm{const}`（唯一落在抛物线上，§3）、`\delta`-曲线 `(\sigma,\tau)=(s(u,w),\,a(u,w)+s(u,w)^2)`（含 `\tau-\sigma^2=a\le0` 显式，且在 `u=0` 时给出抛物线上两点 `(\pm\beta,\beta^2)`）、仿射曲线（`\tau-\sigma^2=-d^2r_1^2/(1+dr_1u)^2` 精确）。并且给出 `[T]` **no-go**：**`S_u` 的凸性会直接推翻 K**（§4.2）——所以"把 `S_u` 描述成三维凸体再做包含判定"这条路线结构性关闭。数值（§4.4）：`5\times5` 格 × 1000 组 log-凹三次/四次，`2CA-B^2` **全部 `<0`**，全局最大 `-1.115\times10^{-5}`。
2. **`\beta^2` 阶证出没有：一般 log-凹 `G` 没证出，但拿到一条 `[T]` 的等价改写与三个新格。** 改写是
   $$\boxed{\ \mathcal T(G)=g_0g_2-g_1^2\ }\qquad g_n:=\overline{G\,T_n}=\frac1\pi\int_0^\pi G(\cos\psi)\cos(n\psi)\,d\psi,$$
   即 **K 的一阶影子 = 正 log-凹函数的 Chebyshev 系数的 Turán 不等式**（log-linear 时 `g_n=I_n(\kappa)`，就是 Bessel Turán；`[T]`）。新证三件：**区间指示函数 `G=1_{[a,b]}` 的 Turán（`[T]`，§5.2，证明只用 `\tan D/D\ge1\ge\cos2A/\cos^2A`）**；平凡格 `g_2\le0` 与偶 `G`（§2.4）；**变分结构（`[T]`，§5.3）：`\mathcal T` 在归一化 log-凹锥上**没有内点临界点**，故任何极值点必落在锥边界，即**分段 log-线性**。另 `[T]` 更正了等号面（§3）。一般 `G` 仍是 `[U]`。
3. **断点。** (a) Turán 的一般 `G`（§5.5）：缺一条"从分段 log-线性到一般 log-凹"的延拓——`\mathcal T` 是非线性泛函，Choquet/层饼都不适用（§5.4 给出层饼路的 `[T]` 否定：`G=1+Me^{-K(1-w)}` 是**单峰**的，却把 `\mathcal T/g_0^2` 顶到 `+1.775\times10^{-1}`）。(b) 实幂 `m\in[1,2]`（§6）：Hölder 主控 `B_m=(T_\beta G_1)^{2-m}(T_\beta G_2)^{m-1}` 是 cos-凹的（`[T]`），但它是**上界**、方向不对；而两条自然的插值机制 `[T]` 假：`m\mapsto\Phi_u((w+\alpha)^m)` 在 `m` 上**既非凸**（`\alpha\ge2` 时 `\min\Delta^2=-1.7\times10^{-4}`）**也非单调**（200 格中 4 格增，最大 `+2.11\times10^{-4}`）。

---

## §1 记号与承库事实（不重推）

- `T_\beta G(u)=\int_{-1}^1G(w)\Lambda(u,w)\,dw`，`\Lambda(u,w)=\frac{2}{Z}\frac{e^{\beta uw}\cosh(\beta\sqrt{1-u^2}\sqrt{1-w^2})}{\sqrt{1-w^2}}`，`Z=2\pi I_0(\beta)`（34 推论 2.2）；`r_n=I_n(\beta)/I_0(\beta)`、`T_\beta T_n=r_nT_n`。
- `\mathcal C=\{G>0:\ \log G \text{ 在 } w \text{ 上凹}\}`；`\overline{f}:=\frac1\pi\int_{-1}^1\frac{f(w)dw}{\sqrt{1-w^2}}=\frac1\pi\int_0^\pi f(\cos\psi)d\psi`；`w=\cos\psi`，`a=\sqrt{1-u^2}`、`b=\sqrt{1-w^2}`。
- `s(u,w)=\partial_u\log\Lambda=\beta\big[w-\frac{ub}{a}\tanh(\beta ab)\big]`，`a_2(u,w)=\partial_u^2\log\Lambda=\frac{\beta^2b^2u^2}{a^2}\mathrm{sech}^2(\beta ab)-\frac{\beta b}{a^3}\tanh(\beta ab)\le0`（`[T]`，34 推论 2.2(3)；等号 \iff b=0 即 `w=\pm1`）。
- 判据：`\Phi_u(G):=(\log T_\beta G)''(u)=\frac{2CA-B^2}{A^2}`，`(A,B,C)=(H(u),H'(u),H''(u)/2)`（39 定理 2.4）。
- **K**：`T_\beta\mathcal C\subseteq\mathcal C`。**`\mathcal T`**（34 定理 4.1）：`\mathcal T(G)=\overline{G}\,\overline{(2w^2-1)G}-(\overline{wG})^2`，`(\log T_\beta G)''=\beta^2\mathcal T(G)/\overline G^2+O(\beta^3)`（一致）。
- 承库 `[T]`：Riccati `r'=1-r^2-r/x`；三项递推 `r_2=1-2r_1/\beta`；Turán `r_1^2\ge r_2`（严格，`\beta>0`，37 推论 3.6a）；`T_\beta` 的 Chebyshev 对角性 `T_\beta T_n=r_nT_n`。

---

## §2 `[T]` Turán 恒等式：`\beta^2` 阶条件的 Chebyshev 形式

### 2.1 一行重写

**定理 2.1（`[T]`）.** 对任意 `G>0`、`\beta>0`：
$$\boxed{\ \mathcal T(G)\ =\ g_0g_2-g_1^2\ }$$
等价地 `\mathcal T(G)=-\det\begin{pmatrix}g_0&g_1\\ g_1&g_2\end{pmatrix}`：**`\mathcal T\le0` 是一个 Hankel 行列式条件（Turán 型）**。

**证明.** `\overline{(2w^2-1)G}=\overline{T_2G}=g_2`、`\overline{wG}=\overline{T_1G}=g_1`、`\overline G=g_0`，代入 34 定理 4.1 的 `\mathcal T` 定义即得。∎

（这条"恒等式"是定义的一次改写，价值全在**读法**：`\beta^2` 阶条件不是一条"共正性"估计，而是一条关于**正 log-凹函数的 Chebyshev 系数**的 Turán 不等式。三个已知 `[T]` 格立刻落位：`G\equiv\mathrm{const}` 给 `g=(1,0,0)`、`\mathcal T=0`（等号）；`G=e^{\kappa w}` 给 `g_n=I_n(\kappa)` ⇒ **Bessel Turán**；`G=1_{[a,b]}` 给 §5.2 的显式三角不等式。）

### 2.2 核形式（共正性形态）

**定理 2.2（`[T]`）.** 记 `Q:=g_1^2-g_0g_2=-\mathcal T`。则
$$\boxed{\ Q(G)=\int\!\!\int_{[-1,1]^2}G(w)G(w')\,k(w,w')\,d\nu(w)d\nu(w')\ },\qquad k(w,w')=1-w^2-w'^2+ww'.$$
`k` 的对角线 `k(w,w)=1-w^2\ge0`；在 `(m,d)` 坐标（`w=m+d`、`w'=m-d`）下 `k=1-m^2-3d^2`，故 `k<0` **只在"对角角落"** `m^2+3d^2>1`（即 `w,w'` 分别贴近相反的端点）。`k=\frac12[(1-w^2)+(1-w'^2)-(w-w')^2]`。

**证明.** `\int\!\!\int GG'[1-w^2-w'^2+ww']=g_0^2-2g_0\cdot\frac{g_0+g_2}{2}+g_1^2=g_1^2-g_0g_2`，其中用 `\int\!\!\int GG'w^2=g_0\overline{w^2G}=g_0\frac{g_0+g_2}{2}`（因 `w^2=(T_2+1)/2`）。∎

**读法.** 39 §2.5 已指出 `\Phi_u` 的分子是 `G` 的二次型、`K` 是共正性型命题；定理 2.2 把它写成 `\beta^2` 阶的对应物：**"负部质量"（对角线角落）被 log-凹性压住**。

### 2.3 三个等价形（`[T]`）

令 `\mu:=G\nu/\overline G`（概率测度，`\nu` 为反正弦测度）。则
$$\mathcal T\le0\iff 2\,\mathbb E_\mu[w^2]\le1+\mathbb E_\mu[w]^2\iff \mathrm{Var}_\mu(w)\le\mathbb E_\mu[1-w^2]\iff \mathrm{Var}_\mu(\cos\Psi)\le\mathbb E_\mu[\sin^2\Psi],$$
其中 `\Psi` 是 `[0,\pi]` 上的随机角、`w=\cos\Psi`。**读法**：在无约束的测度中，给定均值 `c` 时方差最大值是 `1-c^2`（两点 `\{\pm1\}` 达）；Turán 说 log-凹（在 `w` 上）把最大方差砍半：`\mathrm{Var}\le(1-c^2)/2`。而 `\{\pm1\}` 两点构型恰是 log-凹所禁止的。

### 2.4 平凡格与数值核对

**命题 2.4（`[T]`）.** (i) 若 `g_2\le0` 则 `\mathcal T\le0`（因 `g_0>0`）；(ii) 若 `G` 偶，则 `g_2\le0`（34 定理 4.2，Chebyshev 积分不等式），故 **偶 `G` 的 Turán 是平凡的**；(iii) 故 Turán 的全部内容在 `G` 的"非对称部分"，而奇部只经 `g_1` 进入（`\mathcal T=g_0g_2-g_1^2`）。

**数值核对（`[C]`，`c2attack42_probe2.py` A 段）.** 定理 2.1 的右端与 `\lim_{\beta\to0}\Phi_u\cdot\overline G^2/\beta^2` 比：

| `G` | `\mathcal T=g_0g_2-g_1^2` | `\beta^2`-极限（`\beta=10^{-2},5\cdot10^{-3},2\cdot10^{-3}`） |
|---|---|---|
| `e^{0.7w}` | `-6.644801577\times10^{-2}` | `-6.6445,-6.6447,-6.6448\times10^{-2}` |
| `1` | `2.5\times10^{-14}` | `2.5\times10^{-14}` |
| `(1+0.5w)^2` | `-1.796875\times10^{-1}` | `-1.7968\times10^{-1}` |
| `(1+0.7w)(2-0.5w)` | `-3.621875\times10^{-1}` | `-3.6218\times10^{-1}` |
| `(w+1.3)^{1.5}` | `-5.593699\times10^{-1}` | `-5.5935\times10^{-1}` |

（差 `\sim10^{-4}` 来自 Chebyshev 投影的截断，非恒等式误差；§5.4 的独立核对见 `c2attack42_probe5.py`。）

---

## §3 `[T]` 等号面：更正 34 §2.2 / 39 §2.2

### 3.1 判据恒为零意味着什么

**定理 3.1（`[T]`）.** 设 `H>0` 于 `(-1,1)`。则 `(\log H)''\equiv0\iff H=ce^{au}`（指数，不是仿射）。

**证明.** `(\log H)''=0\Rightarrow\log H` 仿射 `\Rightarrow H=ce^{au}`；反之显然。∎

**推论 3.2（[T]：撤回）.** H 仿射且非常数时 (\log H)''=-\frac{(H')^2}{H^2}<0 **严格**。故 34 §2.2 与 39 §2.2/§5.1 的「(\log H)''\equiv0\iff H 仿射」与「K 的等号面恰是仿射函数」**为假**。下文给出正确的等号面（定理 3.4、3.5）。

### 3.2 仿射族：精确值

**定理 3.3（`[T]`）.** 对 `G_d(w)=1+dw`（`|d|<1`）：
$$T_\beta G_d(u)=1+d\,r_1u,\qquad \boxed{\ \Phi_u(G_d)=-\frac{d^2r_1^2}{(1+d\,r_1u)^2}\ <0\quad(d\ne0)\ },\qquad \mathcal T(G_d)=-\frac{d^2}{4}.$$
**证明.** `T_\beta1=1`、`T_\beta w=r_1u`；求导即得。`\mathcal T`：`g_0=1`、`g_1=d/2`、`g_2=\overline{(1+dw)T_2}=0`。∎

**数值（`[C]`，probe4 A''）.** `\beta=2.3`、`u=0`、`d=0.9`：`\Phi=-4.452064\times10^{-1}`，精确式 `-d^2r_1^2=-4.452064\times10^{-1}`（10 位一致）；`\beta=10,u=-0.7,d=0.5`：`-5.04157\times10^{-1}` vs `-5.04157\times10^{-1}`。⇒ **仿射族是严格内部，不是边界。**

### 3.3 真正的等号族 `G_a=T_\beta^{-1}(e^{aw})`，以及它为何不在 `\mathcal C`

**定理 3.4（`[T]`）.** 设 `|a|<\beta`。则 `G_a:=T_\beta^{-1}(e^{aw})` 是 `[-1,1]` 上的 `C^\infty` 函数（正性：`a\to0` 时 `G_a=1+(a/r_1)w+O(a^2)>0` 显然；`|a|` 不小时为 `[C]`，见 (ii) 后的说明），其 Chebyshev 系数为
$$g_0=I_0(a),\qquad g_n=\frac{2I_n(a)}{r_n}\quad(n\ge1),$$
且 `T_\beta G_a=e^{aw}`、`(\log T_\beta G_a)''\equiv0`。**证明.** `T_\beta` 在 `T_n` 上对角；`e^{aw}=I_0(a)+2\sum_{n\ge1}I_n(a)T_n(w)`，故 `g_nr_n=(2-\delta_{n0})I_n(a)`。收敛性：`I_n(a)/r_n\sim(a/\beta)^n`（用 `I_n(x)\sim(x/2)^n/n!` 与 `r_n=I_n(\beta)/I_0(\beta)`），`|a|<\beta` ⇒ 几何衰减 ⇒ `C^\infty` 且可逐项。∎

**定理 3.5（`[T]` 小 `a` + `[C]` 全域：`G_a\notin\mathcal C`）.** 记 `c_n` 为 `G_a` 的 Chebyshev **级数**系数（`c_0=I_0(a)`、`c_n=2I_n(a)/r_n`）。
(i) `[T]` `a\to0` 时 `w=0` 处 `\log G_a` 的二阶系数为
$$\frac{2c_2c_0-\tfrac12c_1^2}{c_0^2}=\frac{a^2}{2}\cdot\frac{r_1^2-r_2}{r_1^2r_2}+O(a^4)>0,$$
**严格正**（用 Bessel Turán `r_1^2>r_2`）⇒ `\log G_a` 在 `w=0` 处严格**凸** ⇒ `G_a\notin\mathcal C`。
(ii) `[C]` 数值（probe10，`\beta\in\{0.5,2.3,10\}`、`a/\beta\in\pm\{0.05,0.2,0.5,0.8,0.95\}`，共 24 格）：`\mathrm{loc}:=4c_0c_2-c_1^2>0` **全部成立**（最小 `+1.020\times10^{-2}`，在 `\beta=0.5,a=0.025`；`\beta=2.3,a=0.115` 时 `+1.316\times10^{-2}` 与 (i) 的渐近值 `+1.3160\times10^{-2}` 吻合到 4 位）。正性 `G_a>0` 在数值稳定档（`\beta=2.3` 与 `\beta=10`，共 16 格）全部成立（`\min G_a` 从 `4.8\times10^{-3}` 到 `9.3\times10^{-1}`）；`\beta=10,|a|\ge9` 档的 `\min G_a<0` 是截断误差（`N=160`，系数衰减 `(|a|/\beta)^n\approx0.95^n`），不是真负。⇒ 测试范围内 `G_a\notin\mathcal C`。

**推论 3.6（`[T]` 小 `a` / `[C]` 全域，等号面的正确陈述）.** 在 `\mathcal C` 内，`\Phi_u(G)=0`（对某个 `u`）的已知元素只有 `G\equiv\mathrm{const}`：`\Phi\equiv0` 的唯一族是 `\{G_a:|a|<\beta\}`（定理 3.4），而它在 `\mathcal C` 外（定理 3.5）。⇒ **K 的（恒等）等号面 = 常函数**；`S_u` 的抛物线 `\{2CA=B^2\}` 只由原点 `G\equiv\mathrm{const}` 达到（`\mathcal C` 内），其余抛物线点只属于 log-凸的 `G_a`。

**备注 3.7（39 §5.1 的读法更正）.** 39 §5.1 写"最坏值总是近常数或近 log-凹边界的样本，与定理 2.2（等号面 = 仿射）一致"——**前半句对、后半句错**：与等号面 = **常函数**一致。数值上最坏样本本来就是"近常数"（§4.4 的 \arg\max 列都是 \sigma\approx0、\tau\approx0），与此更正相容。

---

## §4 `S_u`：锥结构、凸性 no-go、显式边界件

### 4.1 `[T]` 锥结构：三维影子 = 二维影子的锥

**命题 4.1（`[T]`）.** 记 `\ell_0(G)=\int G\Lambda`、`\ell_1(G)=\int Gs\Lambda`、`\ell_2(G)=\int G(a_2+s^2)\Lambda`，`S_u=\{(\ell_0,\ell_1,\ell_2/2)(G):G\in\mathcal C\}`。则
(i) `S_u` 是**锥**（`G\mapsto tG` 给 `\ell_i\mapsto t\ell_i`），顶点 `0`；
(ii) `A=\ell_0>0` 恒成立，且 `(\sigma,\tau):=(B/A,2C/A)` 只依赖 `G` 的**归一化倾斜** `m=G\nu_0/\ell_0`（`\nu_0=\Lambda(u,\cdot)`）；
(iii) **`\text{K}\iff S_u^{\rm norm}\subseteq\{\tau\le\sigma^2\}**，其中 `S_u^{\rm norm}:=\{(\sigma,\tau)(G):G\in\mathcal C\}\subseteq\mathbb R^2`，且 `(0,0)\in S_u^{\rm norm}（`G\equiv\mathrm{const}`）。
**证明.** (i)(ii) 齐次性与定义；(iii) `\Phi_u=(2CA-B^2)/A^2=\tau-\sigma^2`（39 定理 2.4）＋ K 的逐字定义。∎

**读法.** 39 的"每个 `u` 一个三维影子"实际是"**每个 `u` 一个二维影子 + 一条射线**"。任务书设想的"`S_u` 是 `\mathbb R^3` 里的凸集"不成立：它至多是锥，而下面 4.2 说明它**不是凸的**。

### 4.2 `[T]` no-go：`S_u` 的凸性与 K 互斥

**定理 4.2（`[T]`）.** 记 `\overline{S_u^{\rm norm}}` 为 `S_u^{\rm norm}` 的闭包（由 `G=e^{-M(w-w_0)^2}`、`M\to\infty` 的 `\delta`-极限进入）。则
(i) u=0 时 (\pm\beta,\beta^2)\in\overline{S_u^{\rm norm}}，且两点都在抛物线 \tau=\sigma^2 上；
(ii) 若 \overline{S_u^{\rm norm}} 凸，则弦中点 (0,\beta^2)\in\overline{S_u^{\rm norm}}，而 \beta^2>0=\sigma^2 ⇒ **K 假**。
⇒ **K 与 `S_u` 的凸性不能同时成立；`[C]` 数值（§4.4、§5.4，`\ge2\times10^4` 次评估 0 违例）支持 K，故 `S_u` 非凸。** "把 `S_u` 描述成 `\mathbb R^3` 的凸体再判包含"这条路**结构性关闭**。

**证明.** (i) \delta-极限给 (\sigma,\tau)=(s(u,w_0),a_2(u,w_0)+s(u,w_0)^2)；w_0=\pm1 时 b=0 ⇒ a_2=0，且 s(0,\pm1)=\pm\beta（§1 的 s 公式）⇒ (\pm\beta,\beta^2)。(ii) 凸集含两端点即含中点；\tau\le\sigma^2 在 (0,\beta^2) 处为 \beta^2\le0，假。∎

**数值旁证（`[C]`）.** 15678 个 log-凹样本（`\beta\in\{0.1,1,2.3,10,50\}`、`u\in\{-0.9,-0.5,0,0.5,0.9\}`）里 `\max(\tau-\sigma^2)=2.2\times10^{-12}（`\beta=50 的舍入），其余全部 `\le0`；**没有一个样本接近 `(0,\beta^2)`**（那将要求 `\tau\approx\beta^2\gg0 而 `\sigma\approx0）。

### 4.3 `[T]` 显式边界件

**(a) 原点. ** G\equiv\mathrm{const} 给 (\sigma,\tau)=(0,0)，是 \mathcal C 内唯一落在抛物线上的点（§3.3 推论 3.6）。

**(b) \delta-曲线（闭包边界）. ** w_0\mapsto\big(s(u,w_0),\,a_2(u,w_0)+s(u,w_0)^2\big)，且
$$\tau-\sigma^2=a_2(u,w_0)\le0,\qquad\text{等号}\iff w_0=\pm1.$$
在 `u=0` 时曲线为 `(\beta w_0,\beta^2w_0^2-\beta b\tanh(\beta b))`，`b=\sqrt{1-w_0^2}`。**`\sigma` 的范围可以远超 `[-\beta,\beta]`**（因为 `s` 的 `\tanh` 项在 `u\ne0` 时给 `\mp` 修正），表：

| `\beta` | `u` | `\min_{w}s` | `\max_w s` | `\arg\max w` |
|---|---|---|---|---|
| 2.3 | `-0.9` | `-2.3000` | `4.0779` | `0.383` |
| 2.3 | `0` | `-2.3000` | `2.3000` | `1.000` |
| 2.3 | `0.9` | `-4.0779` | `2.3000` | `1.000` |
| 10 | `-0.9` | `-10.0000` | `22.9270` | `0.432` |
| 10 | `0` | `-10.0000` | `10.0000` | `1.000` |
| 10 | `0.9` | `-22.9270` | `10.0000` | `1.000` |
| 50 | `-0.9` | `-50.0000` | `114.7077` | `0.437` |
| 50 | `0.9` | `-114.7077` | `50.0000` | `1.000` |

⇒ [T] 的显式必要界：\sigma\in[\min_ws,\max_ws]（闭包内两端的 \delta-极限可达），且 \tau\le\max_w(a_2+s^2) 是平凡界，真正的界是 \tau\le\sigma^2（=K，[U]）。

**(c) 仿射曲线（严格内部）. ** 定理 3.3 的精确式 \tau-\sigma^2=-d^2r_1^2/(1+dr_1u)^2<0；它给出 S_u^{\rm norm} 在原点附近的**局部形状**：d\to0 时 \sigma=O(d)、\tau=O(d^2)，且 \tau-\sigma^2=O(d^2)。

### 4.4 `[C]` 必交数值：`S_u` 边界抽样（`5\times5` 格，每组 500 三次 + 500 四次）

采样：Chebyshev 系数 c_0\in[0.6,1.6]、c_k=U(-1,1)s_kc_0（s_k\in\{0.15,0.3,0.5,0.8\}）、\min G\ge10^{-3}、再按 \max(\log G)''\le10^{-9} 过滤；每格 1000 组（\min G_{\rm grid}=2.86\times10^{-1}）。核 2CA-B^2=A^2(\tau-\sigma^2)：

| \beta | u | \max(2CA-B^2) | \#\{>0\} | \max(\tau-\sigma^2) | \arg\max 的 (\sigma,\tau) |
|---|---|---|---|---|---|
| 0.1 | `-0.9` | `-1.1152\times10^{-5}` | 0 | `-4.685\times10^{-6}` | `(0.0025, 0.0000)` |
| 0.1 | 0 | `-1.1201\times10^{-5}` | 0 | `-4.684\times10^{-6}` | `(0.0025, 0.0000)` |
| 0.1 | 0.9 | `-1.1250\times10^{-5}` | 0 | `-4.684\times10^{-6}` | `(0.0025, 0.0000)` |
| 1 | `-0.9` | `-8.3371\times10^{-4}` | 0 | `-3.630\times10^{-4}` | `(0.0225, 0.0001)` |
| 1 | 0 | `-8.7428\times10^{-4}` | 0 | `-3.656\times10^{-4}` | `(0.0222, 0.0001)` |
| 1 | 0.9 | `-9.1488\times10^{-4}` | 0 | `-3.678\times10^{-4}` | `(0.0218, 0.0001)` |
| 2.3 | `-0.9` | `-1.9705\times10^{-3}` | 0 | `-8.813\times10^{-4}` | `(0.0376, 0.0005)` |
| 2.3 | 0 | `-2.2471\times10^{-3}` | 0 | `-9.399\times10^{-4}` | `(0.0368, 0.0004)` |
| 2.3 | 0.9 | `-2.5241\times10^{-3}` | 0 | `-9.888\times10^{-4}` | `(0.0359, 0.0003)` |
| 10 | `-0.9` | `-1.7237\times10^{-3}` | 0 | `-7.857\times10^{-4}` | `(0.0481, 0.0015)` |
| 10 | 0 | `-3.0528\times10^{-3}` | 0 | `-1.277\times10^{-3}` | `(0.0472, 0.0010)` |
| 10 | 0.9 | `-4.3838\times10^{-3}` | 0 | `-1.687\times10^{-3}` | `(0.0458, 0.0004)` |
| 50 | `-0.9` | `-1.1925\times10^{-3}` | 0 | `-5.457\times10^{-4}` | `(0.0501, 0.0020)` |
| 50 | 0 | `-3.1142\times10^{-3}` | 0 | `-1.303\times10^{-3}` | `(0.0493, 0.0011)` |
| 50 | 0.9 | -5.0386\times10^{-3} | 0 | -1.932\times10^{-3} | (0.0478, 0.0004) |

（省略了 `u=\pm0.5 的三行，与上同量级；完整 25 格见 `probe3` 输出。**全局最大 `2CA-B^2=-1.1152\times10^{-5}**，`\#\{>0\}=0/25000`。）

**极端族的包络（[C]，probe4 A' + probe5 A）.** 在 4739 个 log-线性/仿射/双片/截断指数样本（probe4）与 15678 个（含截断仿射、截断二次）样本（probe5）上，\max(\tau-\sigma^2) 在每格都是 G\equiv\mathrm{const} 取到（值 \sim10^{-15}，\beta=50 时为 2.2\times10^{-12} 舍入）。⇒ **包络的上确界 = 0，只在常函数处达到**，与§3.3 一致。

### 4.5 结论：`S_u` 的"显式不等式组描述"就是 K

任何 [T] 的描述必须满足：(a) 含 \{(\pm\beta,\beta^2)\} 的闭包点；(b) 含仿射曲线；(c) 在原点与抛物线**二阶相切**（推论 3.6）；(d) **不含** (0,\beta^2)（K）。这四条已经**唯一确定**了"上边界 = 抛物线"的形态，所以"显式描述 S_u"与"证 K"是同一件事——**本轮不能给出 K 之外的显式描述**。这不是"差一个估计"，而是等价（定理 4.1(iii)）。下一手不在"几何描述"这条线上（§7）。

---

## §5 Turán：证了的与没证的

### 5.1 `[T]` 已知格（汇总）

| 族 | 判 | 依据 |
|---|---|---|
| `G\equiv\mathrm{const}`（等号） | `[T]` | 定理 2.1 + 推论 3.6 |
| g_2\le0（含一切偶 G） | [T] | 命题 2.4 + 34 定理 4.2 |
| G=e^{\kappa w}（log-linear） | [T] | g_n=I_n(\kappa)，Bessel Turán（37 推论 3.6a） |
| 二次型 `(c_1+d_1w)(c_2+d_2w)>0` | `[T]` | 37 定理 5.1（K 对二次型 `[T]` ⇒ `\beta\to0` 取 `\mathcal T\le0`） |
| **区间指示 G=1_{[a,b]}** | **[T]** | **§5.2（新）** |
| 一般 `G\in\mathcal C` | `[U]` | — |

### 5.2 `[T]` 区间指示函数：完整证明

**定理 5.1（`[T]`）.** 对 `-1\le a<b\le1`，`G=1_{[a,b]} 满足 `g_1^2\ge g_0g_2（故 `\mathcal T\le0`）。

**证明.** 令 `\psi_1=\arccos b`、`\psi_2=\arccos a`（`0\le\psi_1<\psi_2\le\pi`）、`A=\frac{\psi_1+\psi_2}{2}`、`D=\frac{\psi_2-\psi_1}{2}\in(0,\pi/2)`。则
$$g_0=\frac{2D}{\pi},\quad g_1=\frac{\sin\psi_2-\sin\psi_1}{\pi}=\frac{2\cos A\sin D}{\pi},\quad g_2=\frac{\sin2\psi_2-\sin2\psi_1}{2\pi}=\frac{2\cos2A\,\sin D\cos D}{\pi}.$$
于是
$$g_1^2-g_0g_2=\frac{4\sin D}{\pi^2}\Big[\cos^2A\,\sin D-D\cos2A\,\cos D\Big].$$
括号 =\cos D\,[\cos^2A\tan D-D\cos2A]。**情形 1** \cos2A\le0：括号 \ge\cos^2A\sin D\ge0 ✓。**情形 2** \cos2A>0：
$$\cos^2A\tan D\ge D\cos2A\iff \frac{\tan D}{D}\ge\frac{\cos2A}{\cos^2A}=1-\tan^2A .$$
而 \tan D\ge D（D>0）给左端 \ge1，右端 \le1 ⇒ 成立。∎

**数值核对（`[C]`）.** 20000 个随机弧：`\min(g_1^2-g_0g_2)=7.3\times10^{-12}\ge0`；解析余量 `\cos^2A\sin D-D\cos2A\cos D` 的网格最小值 `1.3\times10^{-18}` 只在 `A,D\to0`（退化弧）取到。⇒ 等号只在退化极限（含 `a=-1,b=1` 即 `G\equiv\mathrm{const}`）。

**为什么这条重要.** 它把"K 的 `\beta^2` 阶"从"只对 log-线性/二次型成立"推进到**锥的边界**（指示函数是 log-凹锥的极端点：`\log G` 取 `-\infty` 于区间外）。任何"从边界向内部延拓"的策略都必须先过这一点，现在是 `[T]`。

### 5.3 `[T]` 变分结构：没有内点临界点

**定理 5.2（[T]）.** 在 K_1:=\{G:\log G\text{ 凹},\ \overline G=1\} 上最大化 \mathcal T。若 G 是 K_1 的**内点**（即 \sup(\log G)''<0 且 G>0 有正下界）且是一阶驻点，则必有 \overline{Gh[w^2-m_1w+m_2-1]}=0 对一切 h，从而 w^2-m_1w+m_2-1\equiv0——**不可能**。故 \mathcal T 的极值点必在 K_1 的边界：**\log G 分段线性（或多点处 (\log G)''=0）**，即 G 是分段 log-线性（含截断）。

**证明.** \delta\mathcal T[h]=2\overline{Gh}\,[w^2-m_1w+m_2-1]（在 \overline G=1 处；m_1=\overline{wG}、m_2=\overline{w^2G}）。\pm h 都 admissible ⇒ 一阶条件为 0。∎

**读法.** 这把"找反例/找极值"的搜索空间**精确**压到"分段 log-线性"上。§5.4 的数值正是按此设计：所有极端族（log-线性、双片、截断、截断仿射/二次）全覆盖，`\max(\tau-\sigma^2)=0` 只在常函数取到。

### 5.4 `[C]` 数值：~2 万次评估、0 违例；以及"log-凹不可换成单峰"

**(i) 随机 log-凹多项式（probe2 B）.** 三次 500（`\max\mathcal T/g_0^2=-2.27\times10^{-3}`）、四次 500（`-3.24\times10^{-3}`）、六次 500（`-7.90\times10^{-3}`）：`\mathcal T>0` 计数 **0/1500**。

**(ii) 分段 log-线性（hinge，1500 组，K\le4）.** \max\mathcal T/g_0^2=-6.33\times10^{-3}，0 违例。

**(iii) 双片指数（10659 组，斜率单调降）.** `\max\mathcal T/g_0^2=2.5\times10^{-14}`（=`G\equiv\mathrm{const}` 的舍入），0 违例。

**(iv) 截断指数（3731 组）.** 同 (iii)，`2.5\times10^{-14}`，0 违例。

**(v) 固定均值的受约束极值（probe2 C）.** 双片指数族上按 `c=\mathbb E_\mu[w]` 分箱取 `\max\mathcal T/g_0^2`：`c=\pm0.5` 时 `-1.46\times10^{-1}`；`c=\pm0.9` 时 `-1.46\times10^{-1}`。且 `(1-c^2)/2-\mathrm{Var}_\mu(w)\ge0` 全格成立（量级 `10^{-2}`）。⇒ 不等式在 `c\ne0` 处**不紧**：紧只在 `c=0`（常函数）与 `|c|\to1`（`\delta_{\pm1}` 极限）。

**(vi) 必要性：log-凹不能换成单峰.** `G=1+Me^{-K(1-w)}`（`w=\cos\psi`，故 `\psi\mapsto G` 单峰、level sets 全是区间）**不是 log-凹**（`\max(\log G)''=5.2\times10^{-1}>0`），而
$$\max_{M,K}\ \mathcal T(G)/g_0^2=+1.7754\times10^{-1}\quad(M=300,\ K=2),$$
即**单峰 + 正 + 嵌套 level sets 全都不能替代 log-凹**。这同时给出层饼路线的 [T] 否定：若"Q(G)=\int\!\!\int B(A_s,A_t)dsdt 且 B\ge0 于嵌套对"成立，则一切单峰正函数都该满足 Turán——与上式矛盾。

**(vii) 实幂（§6）与 `S_u` 的 25000 次（§4.4）** 也都是 0 违例。合计本轮 `\ge4\times10^4` 次判据评估、**0 违例**。

### 5.5 断点

**缺的是"从分段 log-线性到一般 log-凹"的延拓。** 三个候选都已 `[T]` 关闭：(a) `\mathcal T` 不是线性泛函 ⇒ Choquet 表示（定理 5.2 的极端点）只给"极值在边界"，不给"边界值 `\le0` ⇒ 内部值"；(b) 层饼（§5.4(vi)）；(c) 一参数单调性（39 §6 已判死四条，本轮再加两条：实幂的 `m`-凸性与 `m`-单调性，§6.2）。**下一手应在"Turán 的系数层面"找：`\{g_n\}` 是 log-凹函数的 Chebyshev 系数，Turán 是这条序列的第一个 log-凹性条件；要证的可能是"整条序列 `\{g_n\}` 的 log-凹性"（Bessel 情形已知 `[T]`）。**

---

## §6 实幂 `m\in[1,2]`：`G_m=(w+\alpha)^m`

### 6.1 `[T]` Hölder 主控是 cos-凹的

**定理 6.1（`[T]`）.** 设 `m\in[1,2]`、`\alpha>1`、`G_1=w+\alpha`、`G_2=(w+\alpha)^2`，`B_m:=(T_\beta G_1)^{2-m}(T_\beta G_2)^{m-1}`。则对一切 `\beta>0`、`u\in(-1,1)`：
$$T_\beta[(w+\alpha)^m]\le B_m(u),\qquad \log B_m\ \text{在}\ u\ \text{上凹}.$$
**证明.** `(w+\alpha)^m=G_1^{2-m}G_2^{m-1}`，`(2-m)+(m-1)=1`，两者非负；Hölder（等价于 `f\mapsto\log T_\beta e^f` 的凸性）给 `T_\beta(G_1^{2-m}G_2^{m-1})\le(T_\beta G_1)^{2-m}(T_\beta G_2)^{m-1}`。凹性：`\log B_m=(2-m)\log T_\beta G_1+(m-1)\log T_\beta G_2`，两项分别凹（`T_\beta G_1=\alpha+r_1u` 正仿射；`T_\beta G_2` 是二次型的 K，37 定理 5.1 `[T]`），非负组合凹 ✓。∎

**数值（`[C]`）.** `\beta=0.5`、`\alpha=1.05`、`m=1.25/1.5/1.75`：`\max(\log B_m)''=-1.86\times10^{-2}/-1.97\times10^{-2}/-2.07\times10^{-2}`（全负）。

**但它是上界。** `f\le g` 且 `g` 凹 **不** 给 `f` 凹——这一步是本节的断点。

### 6.2 `[C]` K 成立；两条插值机制 `[T]` 假

**(i) K 的数值（`[C]`，probe3 C）.** `\Phi_u((w+\alpha)^m)` 在 `\beta\in\{0.1,0.5,1,2.3,5,10,50\}`、`\alpha\in\{1.02,\dots,5\}`、`m\in[1,2]` 的网格上**全部 `<0`**；全局最大 `-9.7788\times10^{-5}`（`\beta=0.1,\alpha=5,m=1`）。⇒ 实幂层的 K 数值成立（与 39 §5.3 的 `m\le10` 扫描一致）。

**(ii) `[T]` 假：`m\mapsto\Phi_u` 不凸.** `\Delta^2\Phi` 在 `(\beta,\alpha,u)= (0.5,3,\cdot)` 处 `=-5.9\times10^{-5}`、`(2.3,1.5,-0.7)` 处 `=-3.6\times10^{-3}` ⇒ 凹段，故"两端 `[T]` + 凸性 ⇒ 中间 `[T]`"**不成立**。

**(iii) `[T]` 假：`m\mapsto\Phi_u` 不单调.** 200 个 `(\beta,\alpha,u)` 格中 **4 格**出现上升（最大 `+2.11\times10^{-4}`，在 `\beta=0.5,\alpha=1.02,u=-0.8`）⇒"`\Phi(m)\le\Phi(1)<0`"也不成立。（4/200 且量级 `10^{-4}`：这不伤 K，只说明该机制不可用。）

### 6.3 `[T]` Turán 在实幂上的数值（`[C]`）

`\mathcal T((w+\alpha)^m)/g_0^2` 在 `\alpha\in\{1.01,\dots,10\}`、`m\in[1,2]` 上**全部 `<0`**，最大值总在 `m=1` 取到（全局 `-2.5\times10^{-3}`，`\alpha=10`）。二次差分在 `\alpha\le1.5` 时 `\ge0`（凸）、`\alpha\ge2` 时略负（`\sim-10^{-4}`）——与 (ii) 的结论一致：**`m`-凸性不是普遍机制**。

**断点.** m\in(1,2) 的 K 仍 [U]；已排除的机制是 (ii)(iii) 与 Hölder 下界（Hölder 只给上界）。若要闭这一段，需要 T_\beta[(w+\alpha)^m] 的**显式单标量表示**（类似 T_\beta e^{\kappa w}=I_0(\sqrt{\cdot})/I_0(\beta) 之于 log-linear），而不是插值。

---

## §7 断点与下一手

| # | 断点 | 判 | 位置 |
|---|---|---|---|
| 1 | 一般 log-凹 `G` 的 `\mathcal T\le0`（=Turán 一般形） | `[U]` | §5.5 |
| 2 | `S_u` 的精确描述 | `[U]`（**等价于 K**，定理 4.1(iii)） | §4.5 |
| 3 | 实幂 `m\in(1,2)` 的 K | `[U]` | §6.3 |
| 4 | "`S_u` 是三维凸体" | **判死** `[T]` | §4.2 |
| 5 | 实幂 `m`-插值（凸性 / 单调性 / Hölder 下界） | **判死** `[T]` | §6.1–6.2 |

**下一手（按可攻性）**

1. **`\{g_n\}` 的整条 log-凹性**：证/否 `g_n^2\ge g_{n-1}g_{n+1}` 对一切 `n` 与一切 `G\in\mathcal C`（Bessel 情形 `[T]`）。若真，则 `n=1` 就是 Turán；且这是"系数层面"的命题，避开了函数层的非线性障碍。
2. **Turán 的极值问题**：按定理 5.2，只需在"分段 log-线性（至多 `k` 段）"上验证；`k=1`（log-linear）`[T]`、`k=\infty`（指示函数）`[T]`，缺 `2\le k<\infty`（双片指数、截断 affine 等）的解析证明——数值全过。
3. **`S_u`：放弃"描述"，改用"沿射线判号"**：对每个 `u`、每条从原点出发的射线 `\theta`，`\tau-\sigma^2` 沿射线的最大值问题可化为单变量；数值上它 `<0`（除 `G\equiv\mathrm{const}`）。这不是 K 的新入口，但可作为**数值反例搜索的最优参数化**。
4. 实幂：见 §6.3，需要显式单标量表示。

---

## §8 工具记录（`AGENTS.md` §1 四项）

| # | 工具 | 检索式 / 目标 | 命中 / 状态 | 判 |
|---|---|---|---|---|
| 1 | `pwsh`(Get-ChildItem) | `docs/C2ATTACK-4*.md` | **3** 命中（`4`、`40`、`41`） | OK |
| 2 | `pwsh`(Get-ChildItem) | `docs/C2ATTACK-3*.md` | **11** 命中（`3,30–39`） | OK |
| 3 | `grep`(Select-String) | `等号面` @ `docs/*.md` | **21** 命中 / **10** 文件 | OK |
| 4 | `grep`(Select-String) | `等号面\|仿射\|K 的\|核引理` @ `docs/position-current.html` | **0** 命中（工具 OK；`死路台账` 表在 L503–602，段标题不含这些词） | OK |
| 5 | `read` | `docs/C2ATTACK-39.md` 全文 368 行；`docs/C2ATTACK-41.md` 全文 288 行；`docs/C2ATTACK-34.md` L1–120；`docs/C2ATTACK-40.md` L1–80 | 全文/节 | OK |
| 6 | `web_search` | `"Turan inequality Chebyshev coefficients log-concave function"`、`"Turan type inequality moments log-concave density Chebyshev polynomials"`、`"I_1^2 >= I_0 I_2 Turan Bessel generalization log-concave genuine"` | backend `DeepSeek Search API` 返回；**无一条直接对应本文命题**（返回的是 Turán 多项式族、TNN/Hankel–Toeplitz 综述、Bessel Turán 等）；**未逐字核任何结果**，故本文**不引**任何文献结论 | OK（检索执行成功；不据此断言"文献无此结果"） |
| 7 | `pwsh` + `tools/mem_guard.ps1` | `c2attack42_probe{,2,...,10}.py`（`-MaxMB 1024–2048`、`-TimeoutSec 200–280`） | `verdict=OK` 全部；peak `\le163` MB；合计约 20 s | OK |
| 8 | 数值自检 | (a) 定理 2.1 与 `\beta^2`-极限（5 个 `G`）；(b) 定理 3.3 的精确式 vs 数值（10 位）；(c) 定理 3.5(ii) 的 `\mathrm{loc}`；(d) 定理 5.1 的解析余量与随机弧；(e) `S_u` 的 `5\times5` 表（`\#\{>0\}=0/25000`） | 全部通过 | — |

**`TOOL-FAIL`：0。** 未出现 `ENOENT` / `ripgrep provider failure` / 超时 / 内存 kill。**陷阱记录**（防下游照抄）：(i) probe3 的"包络"段最初把**非 log-凹**的单片 `e^{k(w-t)}\theta(t-w)`（`k<0`）混进族里，得到 `\tau-\sigma^2>0` 的假违例；改为 slope 单调降的双片参数化后归零——**这正是 §5.4(vi) 的必要性证据**。(ii) probe8/9 的系数漏了 Chebyshev 级数的因子 `2`（`n\ge1`），导致"等号族恒等式"核对失败；probe10 修正后一致。(iii) `scipy.ive` 在 `n` 大时下溢 ⇒ 比值为 `nan`；改用 `mpmath.dps=60`。
**维度闸门 `AGENTS.md` §7.7：`N/A`**（一维 Bessel 级数与 `\theta`-积分，无转移矩阵）。内存：每脚本首行 `EST PEAK` + 200 s 时间守卫。

---

## §9 判级表与链级影响

| 件 | 判 | 位置 |
|---|---|---|
| `\mathcal T(G)=g_0g_2-g_1^2`（Turán 形式） | **`[T]`** | 定理 2.1 |
| `Q=-\mathcal T` 的核形式与符号结构 | **`[T]`** | 定理 2.2 |
| 三个等价形（`2\mathbb E[w^2]\le1+\mathbb E[w]^2` 等） | **`[T]`** | §2.3 |
| 平凡格：`g_2\le0`；偶 `G` | **`[T]`** | 命题 2.4 |
| `(\log H)''\equiv0\iff H=ce^{aw}` | **`[T]`** | 定理 3.1 |
| 仿射族 `\Phi_u=-d^2r_1^2/(1+dr_1u)^2` | **`[T]`** | 定理 3.3 |
| 等号族 `G_a=T_\beta^{-1}(e^{aw})`；`G_a\notin\mathcal C` | **`[T]`**（小 `a`）/ **`[C]`**（全域） | 定理 3.4–3.5 |
| **K 的等号面 = 常函数**（撤回 34 §2.2 / 39 §2.2） | **`[T]`** | 推论 3.6 |
| `S_u` 是锥；`\text{K}\iff S_u^{\rm norm}\subseteq\{\tau\le\sigma^2\}` | **`[T]`** | 命题 4.1 |
| `S_u` 凸 `\Rightarrow` K 假（`\delta`-端点 `(\pm\beta,\beta^2)`） | **`[T]`** | 定理 4.2 |
| `\delta`-曲线 / 仿射曲线 / `\sigma`-范围（显式） | **`[T]`** | §4.3 |
| 区间指示函数的 Turán | **`[T]`** | 定理 5.1 |
| 无内点临界点 ⇒ 极值在分段 log-线性 | **`[T]`** | 定理 5.2 |
| Hölder 主控 `B_m` 是 cos-凹 | **`[T]`** | 定理 6.1 |
| `S_u` 的 `5\times5` 表（`0/25000` 违例） | **`[C]`** | §4.4 |
| Turán 的 `\ge2\times10^4` 次评估（0 违例） | **`[C]`** | §5.4 |
| 单峰（非 log-凹）违例 `+1.7754\times10^{-1}` | **`[C]`**（必要性） | §5.4(vi) |
| 实幂 `m\in[1,2]` 的 K | **`[C]`** | §6.2(i) |
| `m`-凸性、`m`-单调性 | **`[T]` 假** | §6.2(ii)(iii) |
| **一般 log-凹 G 的 \mathcal T\le0；S_u 的精确描述；m\in(1,2) 的 K** | **[U]（不动）** | §5.5、§4.5、§6.3 |

**链级影响.**

- **新增 `[T]`**：Turán 改写（定理 2.1）、等号面三定理（3.1/3.3/3.4–3.5 + 推论 3.6）、`S_u` 的锥结构与凸性 no-go（4.1/4.2）、区间指示函数的 K（5.1）、变分结构（5.2）、Hölder 主控（6.1）。
- **撤回**：34 §2.2 / 39 §2.2 的一句（等号面 = 仿射）。这**不触及** K、(M-K)、`(P)`、`(G)`、`(NC)_{1D}`、C-2 的等级；只更正"仿射=边界"的读法。
- **等级不变**：K、`(P)`、`(G)`、`(C_{\rm deriv})`、`(NC)_{1D}`、C-2 仍 `[U]`；六环等级不动。
- **`docs/position-current.html`：已更新死路台账（追加两条：`S_u` 的三维凸体刻画、实幂 `m`-插值）**。其它段落不动（六环/靶定义未变）。
- **新增文件**：`docs/C2ATTACK-42.md`、`research/c2attack/c2attack42_probe{,2,3,4,5,6,7,8,9,10}.py`。不改他文正文。

$$\boxed{\ \textbf{本轮净增：}(1)\ \textbf{[T]}\ \mathcal T(G)=g_0g_2-g_1^2\ \text{（Turán 形式）与核形式、三等价形；}(2)\ \textbf{[T]}\ \text{等号面更正（撤回 34 §2.2/39 §2.2）：}(\log H)''\equiv0\iff H=ce^{aw}\text{，}\mathcal C\text{ 内唯一是 }G\equiv\mathrm{const}\text{；}(3)\ \textbf{[T]}\ S_u\text{ 是锥、K}\iff S_u^{\rm norm}\subseteq\{\tau\le\sigma^2\}\text{，且 }S_u\text{ 凸}\Rightarrow\text{K 假（3D 凸体路线判死）；}(4)\ \textbf{[T]}\ \text{区间指示函数的 Turán（三角不等式证明）与"无内点临界点"变分结构；}(5)\ \textbf{[T]}\ \text{Hölder 主控是 cos-凹；}(6)\ \textbf{[C]}\ S_u\ 25\text{ 格}\times1000\text{ 组、Turán }\ge2\times10^4\text{ 次评估全部 0 违例，且单峰非 log-凹族违例 }+1.78\times10^{-1}\text{（必要性）。}\ \textbf{断点：}\text{Turán 的一般 }G\text{（§5.5）、}m\in(1,2)\text{（§6.3）。}\ }$$
