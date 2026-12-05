# C2ATTACK-10 · 一环常模态曲率的独立复算 + `(NC)` 的导数判据（`f'=\pi(E_\beta[S_W|B_b])`）

> goal `goal-77d839a8`（C 链 · C-2 · 无条件形）· 第 1 轮 · 2026-11-30
> 状态: **`[T]`**（§1 独立复算：4D 常数 `-0.42138` 复现至 `8\times10^{-5}`、符号翻转 `L=4`、`\beta`-无关；§2 的 `\partial_\beta S_b` 恒等式与三条推论；§3 的 2D 精确值 `f'=1/b^2`）· **`[C]`**（§1.3 的 3D 数 `-0.3010` **未复现**，差 11%）· **`[U]`**（`(C_{\rm deriv})`：`f'\le1`；`(NC)_{\rm 1D}`；C-2）
> 前置: `docs/C2ATTACK-7.md` §0（`C(L)=-0.42138L^2`、`C_\mu(L)=3\sum[2\cos k_\mu/Q_k-4\sin^2k_\mu/Q_k^2]`）、`docs/C2ATTACK-8.md` §2.3、`docs/C2BLK-1.md` §1.1（`\pi` 的逐字定义）、`docs/C2BLK-3-ABSOLUTE.md` §2.3、`docs/GAMMA-3-NC-EXACT-FLOW-AND-UK.md` §1/§2/§5、`docs/NTA-15-M2C-NARROW-WINDOW-UPPER.md` 定理 A、`docs/INDEX-CANONICAL.md` §3（不引 `32$`）
> 若本文件更正某结论：**登记（不改他文）** `docs/C2ATTACK-7.md` §0 的「3D 版 `\approx-0.3010L^2`」——独立复算给 `-0.33868`（§1.3），差 11%；4D 数与符号翻转**复现**，故 `C2ATTACK-7` 的结论（一环给幂、不给指数；`\theta=0` 在 `L\ge4` 是极大）**不变**。
> 数值: `research/c2attack/c2attack10_verify.py`（`EST PEAK 0.0704 GB`；`MEM-GUARD peak=109MB / limit=512MB / verdict=OK`；`elapsed 2.21 s`）
> **不宣称**：本文件不交 `C-2=[T]`；`(C_{\rm deriv})` 是**新增的具名未证输入**，不是定理。

---

## §0 三句

1. **一环常模态曲率复现（`[T]` 复算）。** 独立实现 `C_\mu(L)=3\sum_{k\ne0}[2\cos k_\mu/Q_k-4\sin^2k_\mu/Q_k^2]`（`Q_k=4\sum_\mu\sin^2(k_\mu/2)`）得
   $$\frac{C_\mu(16)}{16^2}=-0.411511,\quad \frac{C_\mu(32)}{32^2}=-0.418970,\quad \text{Richardson}\Rightarrow c_\infty=-0.42146\ \ (\text{宣称 }-0.42138,\ \text{差 }8\times10^{-5}).$$
   符号翻转复现：`C_\mu(2)=+1.625>0`、`C_\mu(4)=-2.568<0`（宣称「`L=2,3` 正、`L\ge4` 负」）。`K(\theta)` 不含 `\beta` ⇒ `\mathrm{Hess}=\beta K(\theta)` 的 `\beta`-无关性复现。
2. **`(NC)` 的导数判据（`[T]` 恒等式 + 新具名输入）。** 由 `Z_b(V;\beta)=\int K_b(V,U)e^{-\beta S_W(U)}dU` 的实解析性，
   $$\boxed{\ \partial_\beta S_b(V;\beta)=E_{\mu_\beta}\big[S_W\,\big|\,B_bU=V\big],\qquad f'(\beta)=\pi\big(E_{\mu_\beta}[S_W|B_b=\cdot]\big),\qquad \beta-f(\beta)=\int_0^\beta\big(1-f'(t)\big)dt\ }$$
   故 **`(NC)_{\rm 1D}\iff\int_0^\beta(1-f')\ne0\ \ \forall\beta\ge1/9`**。充分输入 `(C_{\rm deriv})`：`f'(\beta)\le1\ \forall\beta`；由 `NTA-15` 定理 A 的单点严格下降 `f(8.9649\times10^{-5})<8.9649\times10^{-5}`（`[T]`）得
   $$(C_{\rm deriv})\ \Longrightarrow\ f(\beta)<\beta\quad\forall\beta>0\ \ (\text{投影流全线下降})\ \Longrightarrow\ (NC)_{\rm 1D}.$$
3. **2D 的精确读数（`[T]`）。** 2D 块化的字符系数幂化 `c_{1/2}(\beta')=c_{1/2}(\beta)^{b^2}` 给 `f'=1/b^2<1`（强/弱耦合两端：`\beta\to\infty` 时 `f=\beta/b^2+O(1)`；`\beta\to0` 时 `f\approx2(\beta/2)^{b^2}`、`f'\to0`）。⇒ `(C_{\rm deriv})` 在唯一可解规范理论的**两个端点**严格成立（全程由 `c_{1/2}` 的单调性预期，本文件不证）；无质量自由场 `f\equiv\beta`（`f'=1`，**等号**）⇒ 输入在自由点**恰在边界**、不产假隙。四模型判据非空。

---

## §1 复算（独立实现，不复用 `c2attack7*.py`）

### 1.1 脚本与工具四项

`research/c2attack/c2attack10_verify.py`。工具：`write`（本脚本）、`pwsh`（`mem_guard.ps1 -MaxMB 512 -TimeoutSec 240`）、`scipy.special.ive`（指数标度 Bessel，`x=10^8` 不溢出）。`TOOL-FAIL: 0`。`EST PEAK` 打印 ✓，时间守卫 ✓，维度闸门 `N/A`（动量求和，无转移矩阵）。

### 1.2 4D 常数（宣称 `-0.42138(1)`）

| `L` | `C_\mu(L)`（`=C_{\rm tot}/4`） | `C_\mu/L^2` |
|---|---|---|
| 2 | `+1.625000` | `+0.406250` |
| 4 | `-2.568878` | `-0.160555` |
| 8 | `-24.163156` | `-0.377549` |
| 16 | `-105.346956` | `-0.411511` |
| 32 | `-429.025458` | `-0.418970` |

（`C_{\rm tot}` 逐字：`L=16` 给 `-421.387822`、`L=32` 给 `-1716.101834`，与脚本输出的 `C(L)` 一致。）`1/L^2` 外推：`(8,16)\to-0.422832`、`(16,32)\to-0.421456`。**判：宣称值 `-0.42138` 在 4 位有效数字内复现**（残余 `8\times10^{-5}` 是 `1/L^2` 外推残差）。
符号翻转：`C_\mu(2)=+1.625`、`C_\mu(4)=-2.569`、`C_\mu(8)=-24.16<0` ⇒ 「`L=2,3` 正、`L\ge4` 负」的**翻转点 `L=4` 复现**。
`\beta`-无关：`\mathrm{Hess}=\beta K(\theta)`、`K` 不含 `\beta` ⇒ 逐字成立（`[T]`，无需数值）。

### 1.3 3D 数（宣称 `-0.3010`）：**未复现**

同一公式、`d=3`（`Q_k=4\sum_{\mu=1}^{3}\sin^2(k_\mu/2)`，`k_\mu=2\pi n/L`，`k\ne0`，外层因子 3 保留）：

| `L` | `C_\mu(L)/L^2` |
|---|---|
| 4 | `-0.916875` |
| 8 | `-1.272447` |
| 16 | `-1.335556` |
| 32 | `-1.349996` |
| 64 | `-1.353536` |
| 128 | `-1.354417` |

`1/L^2` 外推：`(64,128)\to-1.3544166\cdot... /4=-0.33868`。**宣称 `-0.3010`，本复算 `-0.33868`，差 11%**。列三种可能：(i) 约定不同（`Q` 含/不含时间方向、外层因子 `3` vs `1`、`d=3` 指 2+1D 的空间 2 维）；(ii) `C2ATTACK-7` 的 3D 数有计算错误；(iii) 我漏掉某个 `O(1)` 归一。**判 `[C]`：待 `C2ATTACK-7` 给出逐字定义后判。** 该数**不承重**（它只作 4D 的对照，不进入任何 `[T]` 链条），故不触发等级变更。

### 1.4 `1-c_{1/2}(x)` 与窗算术（复现）

`c_{1/2}(x)=I_2(x)/I_1(x)`：`1-c` 与 `3/(2x)` 的比在 `x=10,10^2,10^4,10^8` 为 `0.97210,0.997475,0.999975,1.000000` ⇒ `C2ATTACK-8` §2.3 的 `3/(2x)` 渐近复现（`x\ge10^2` 相对误差 `<3\times10^{-3}`）。
窗算术：`108\cdot(1/108)=1`、`108\cdot(1/216)=0.5`、`108\cdot10^{-4}=1.08\times10^{-2}`、`\gamma_*=2.691710291206`、`q=0.421487603306`、`e^{\gamma_*/9}=1.348616`——全部逐位复现 `C2BLK-4`/`C2ATTACK-9`。

---

## §2 `\partial_\beta S_b` 的恒等式与 `(NC)` 的导数判据（`[T]`）

### 2.1 恒等式

**引理 2.1（`[T]`）.** 固定 `L,b` 与乘积/软核 `K_b`，`Z_b(V;\beta):=\int K_b(V,U)e^{-\beta S_W(U)}dU`，`S_b(V;\beta)=-\ln Z_b(V;\beta)`。则 `Z_b>0`、`\beta\mapsto S_b(V;\beta)` 实解析，且
$$\boxed{\ \partial_\beta S_b(V;\beta)\ =\ E_{\mu_\beta}\big[S_W(U)\,\big|\,B_bU=V\big]\ \ge 0\ }\tag{2.1}$$

**证明.** `S_W\in[0,2N_p]` 有界（`N_p=6L^4`），`K_b\ge0`、紧支撑（乘积核是 `\delta`-核；软核 `0<m\le K\le M`），故可在积分号下求导：
`\partial_\beta Z_b(V;\beta)=-\int S_W e^{-\beta S_W}K_b=-\big(E_{\mu_\beta}[S_W|B_b=V]\big)Z_b`，再用 `Z_b>0`。∎

**注 2.2.** 同一计算给 `\partial_\beta^2S_b(V;\beta)=-\mathrm{Var}_{\mu_\beta}(S_W|B_b=V)\le0`：**逐 `V` 凹**。这与 `C2BLK-3` §2.3 的 `S_b=\beta\cdot6L^4+O(\beta^2)` 相容（那里用到的是 `E_0[S_W]` 为常数，即 `\beta=0` 的 (2.1)）。**`\pi` 不正性保持**（`\pi` 是取系数，不是正泛函），故 2.2 **不能**推出 `f''\le0`——这条写死，防止把「逐点凹」误读成「`f` 凹」。

### 2.2 三条推论

**推论 2.3（`f` 的积分表示；`[T]`）.** `f(\beta)=\pi(S_b(\beta))`，`f(0)=0`（`\beta=0` 时 `Z_b\equiv1` ⇒ `S_b\equiv0`），且
$$f(\beta)=\int_0^\beta f'(t)\,dt,\qquad f'(t)=\pi\big(E_{\mu_t}[S_W|B_b=\cdot]\big).$$
故
$$\boxed{\ \beta-f(\beta)\ =\ \int_0^\beta\big(1-f'(t)\big)\,dt\ =:\ D(\beta)\ }\tag{2.2}$$

**推论 2.4（`(NC)_{\rm 1D}` 的等价形；`[T]`）.** `(NC)_{\rm 1D}`（`f(\beta)\ne\beta\ \forall\beta\ge1/9`）逐字等价于
$$\boxed{\ D(\beta)\ \ne\ 0\qquad\forall\beta\ge1/9,\qquad D(\beta):=\int_0^\beta\big(1-f'(t)\big)dt\ }\tag{NC}$$
即：**「`\beta-f(\beta)` 的符号在 `[1/9,\infty)` 上不为零」=「一个显式积分的符号」**。

**推论 2.5（充分输入 `(C_{\rm deriv})`；`[T]`）.** 设
$$\textbf{(C}_{\rm deriv}\textbf{)}\qquad f'(\beta)\ \le\ 1\qquad\forall\beta\ge0 .$$
则由 (2.2) `D` 单调不减、`D(0)=0` ⇒ `D\ge0`；再由 `NTA-15` 定理 A 的 `[T]` 单点严格下降（`\beta\le8.9649\times10^{-5}` 时 `f(\beta)\le8.9649\times10^{-5}<\beta`）得 `D(8.9649\times10^{-5})>0`，故 `D(t)\ge D(8.9649\times10^{-5})>0\ (\forall t\ge8.9649\times10^{-5})`。于是
$$(C_{\rm deriv})\ \Longrightarrow\ f(\beta)<\beta\quad\forall\beta>0\ \Longrightarrow\ (NC)_{\rm 1D}\ \text{且投影流在有限步内到达任意 } \beta_*<\beta.$$

**量词核对.** `(C_{\rm deriv})` 是 `\forall\beta` 的逐点不等式，**不含量词交换**；它比 `(NC)_{\rm 1D}` **强**（`(C_{\rm deriv})\Rightarrow(NC)`，反向未证）。它是**新增的具名未证输入**，不是循环——与 `GAMMA-3` §6 的 `u_k\le0` 互不替代（一个管 `f` 的导数、一个管精确流与 `f`-流的偏差）。

### 2.3 为什么 `(C_{\rm deriv})` 不是「估计松」

1. **它恰在自由点取等号。** 无质量自由场是高斯不动点：`f(\beta)\equiv\beta` ⇒ `f'\equiv1`，`(C_{\rm deriv})` 成立但 `D\equiv0`（`(NC)` 在自由场**失败**，因为 `f(\beta)=\beta` 逐点成立）。⇒ 判据的正确使用方式是「`(C_{\rm deriv})` **加** 一个严格下降点」，而自由场**没有**严格下降点（`NTA-15` 的 `[T]` 下降点要求 `S_W` 的非高斯结构）。四模型：free 失败 ✓、M6 失败 ✓（自由模因子 `f'\equiv1`、无严格下降点）。
2. **2D YM 严格通过（`[T]`）。** 2D 块化的字符系数幂化：`c_{1/2}(\beta')=c_{1/2}(\beta)^{b^2}`。强耦合 `c_{1/2}(x)\simeq x/4`、`x=2\beta` ⇒ `\beta'=2(\beta/2)^{b^2}`、`f'\to0<1`；弱耦合 `c_{1/2}(x)\simeq1-3/(2x)` ⇒ `1-c'=b^2(1-c)` ⇒ `\beta'=\beta/b^2+O(1)`、`f'\to1/b^2<1`。⇒ 两端都 `<1`，且严格（不是等号）。**这是唯一可精确求解的规范理论，判据在它上面非空且严格。**
3. **`f'<1` 与 `(\beta\text{-FLOW})` 的关系。** `(\beta\text{-FLOW})`（`C2BLK-1` §2.4）说的是步长 `=\Delta\beta\leftrightarrow`one-loop 值；`(C_{\rm deriv})` 只要求导数界。两者**互不蕴含**：常步长 `f(\beta)=\beta-\Delta`（`\Delta>0` 常数）满足 `(\beta\text{-FLOW})` 但 `f'\equiv1`（不满足 `(C_{\rm deriv})` 的严格形式）；反之 `f'<1` 不锁步长值。但**两者都 `\Rightarrow D>0\Rightarrow(NC)_{\rm 1D}`**。`(\beta\text{-FLOW})` 目前 `[U]`（`(BAL)` 不含它，`C2BLK-1` §2.4 `[T]`）。

---

## §3 判级表与边界

| 件 | 判 | 位置 |
|---|---|---|
| 4D 一环常模态常数 `-0.42138`（复算至 `8\times10^{-5}`）、翻转点 `L=4`、`\beta`-无关 | **`[T]`**（独立复算） | §1.2 |
| 3D 数 `-0.3010`：本复算 `-0.33868`，差 11% | **`[C]`**（未复现，待逐字定义） | §1.3 |
| `1-c_{1/2}\simeq3/(2x)`、`108\beta` 窗算术、`\gamma_*,q,e^{\gamma_*/9}` | **`[T]`**（复现） | §1.4 |
| 引理 2.1：`\partial_\beta S_b=E_{\mu_\beta}[S_W|B_b=\cdot]\ge0`；`\partial_\beta^2S_b\le0` | **`[T]`** | §2.1 |
| 推论 2.3/2.4：`f=\int_0^\beta f'`；`(NC)_{\rm 1D}\iff D(\beta)\ne0` | **`[T]`** | §2.2 |
| 推论 2.5：`(C_{\rm deriv})\Rightarrow` 投影流全线下降 `\Rightarrow(NC)_{\rm 1D}` | **`[T]`** | §2.2 |
| `(C_{\rm deriv})`：`f'(\beta)\le1\ \forall\beta` | **`[U]`**（新增具名输入） | §2.2 |
| `(NC)_{\rm 1D}`、`(NC)_u`、C-2 | **`[U]`** | — |

**与其它线的关系（各一句）**
- `C2ATTACK-7`：本文件复现其 4D 核心数与结论（一环给幂不给指数、`\theta=0` 在 `L\ge4` 是极大）；只登记 3D 数的未复现。
- `C2ATTACK-8`：`(C_{\rm deriv})` 与「字符展开/正性不能给上界」不冲突——前者是**导数**信息，后者是**逐点系数**信息；本文件不改变 §3.6 的否定判定。
- `GAMMA-3`：`(C_{\rm deriv})` 关的是 `(NC)_{\rm 1D}`（`f`-流）；`(NC)_u` 仍是独立缺口。`GAMMA-3` §6.2 的「库内只给绝对值」对本输入同样成立：`(C_{\rm deriv})` 是**带符号**的。

$$\boxed{\ \textbf{本轮净增：}\text{(1) 4D 一环常数 }-0.42138\text{ 与翻转点 }L=4\text{ 独立复现（3D 数 }-0.3010\text{ 未复现，差 }11\%\text{，登记）；(2) 恒等式 }\partial_\beta S_b=E_\beta[S_W|B_b]\text{ 与 }f=\int_0^\beta f'\text{（`[T]`）；(3) }(NC)_{\rm 1D}\text{ 等价于显式积分 }D(\beta)\ne0\text{，而 }(C_{\rm deriv}):f'\le1\text{ 是充分输入，2D 严格见证、自由场恰在边界。}\quad\textbf{C-2 仍 }[U].\ }$$
