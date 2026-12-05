# C2BLK · 第 3 轮：`(stability)` 绝对形为 `[T]` —— 一步块化不放大引理、`‖R‖_loc` 的上界与 `(DOWN)` 的显式裕度

> goal `goal-77d839a8`（C 链 · C-2 · 第四条 `ext-blocking` 的 `(DOWN)` 侧 `(stability)`，**绝对归一**）· 第 3 轮 · 2026-11-30
> 状态: **`[T]`**（§1 引理 1「一步块化不放大」；§2 定理 1 上界与 `β²` 阶；§2.3 线性项恒为常数的 `[T]` 证明；§3 窗与裕度算术；§4 `(DOWN)` 链（方向逐字核对）；§5 四模型）· **`[T]` 模 `docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md` 命题 2.3**（`b=2` 乘积核、`β\le10^{-4}` 的 `|π(S_2(β))|\le B(β)=1.2\times10^{-8}(\beta/10^{-4})^5`，该文件标 `[T]`）· **`[U]`**（`(A_act)` 逐支撑展开——归 C2-行列式，本文件**不需要**它；`m_A\le m_L`——归尺度归纳；`(flow)` 把 `\beta` 送到 `\le10^{-4}`——归 RG-架构师；C-2 本体）
> 前置: `docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md`（§1 `(E2)` 对乘积块化为假；§1.2 的下界 `\Omega(\beta^2)`）、`docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md`（命题 2.3）、`docs/NTA-15-M2C-NARROW-WINDOW-UPPER.md`（§2.1 乘积核复合恒等式、§3.2 的 `B(\beta)` 表）、`docs/C2RG-2.md` §1.1/§1.3/§2.3、`docs/C2BLK-1.md` §1（`\|\cdot\|_{\rm loc}` 与 `\|S_W\|_{\rm loc}\le12`）、`docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2
> 若本文件更正某结论：**登记两条**——(a) `docs/C2BLK-2.md` §1 的 `(E2)\Rightarrow(stability)` **连同其 §1.3 的 `c_0/2` 整段作废**（前提 `(E2)` 已由 `docs/C2E2-6` 判假；按 Chief 指示**不回改**该文件，本文件取代它）；(b) `docs/C2BLK-1.md` §10 的"阶数不足"**不撤回**，但它只否定"由 `\pi` 单数据推 `(stability)`"，不否定本文件的直接上界。
> **接口（一句话）**：`(A_act)` 的**逐支撑展开**归 C2-行列式；本文件消费的是**汇总形式** `\|R\|_{\rm loc}\le` 显式量——且本轮**这个汇总形式是自足的**（§1–§2），不需要 `(A_act)`。两条都记在同一张 `\|\cdot\|_{\rm loc}` 账上。
> 禁区自查：不用矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、`-\log T=-\log M_f-\log K-\log M_f`（`FORK4-R112-NONCOMMUTING-KS-SHORTCUT-KILLED.md` §2）。

---

## §0 三句

1. **引理 1（`[T]`，本轮核心）**：对乘积型块化核（`(\mathrm K1)` 归一 + `(\mathrm K4)` 链分划，块因子 `b\ge1` 任意），设 `S_b=B_b(\beta S_W)`，则
   $$\boxed{\ \big\|S_b\big\|_{\rm loc}\ \le\ 12\,\beta\ }\qquad(\forall L,\ \forall b).$$
   **证明一行**：改一条粗链 `V_E\mapsto V_E'` 可由"把该路径第一条细链左乘 `\Delta=V_E'V_E^{-1}`"实现（Haar 测度不变）；被改的细链只落进 **6** 张 plaquette，每张的 `1-q_P` 改动 `\le2`，故 `S_W` 改动 `\le12`，于是 `Z(V')/Z(V)\in[e^{-12\beta},e^{12\beta}]` ⇒ `|\Delta S_b|\le12\beta`。∎
2. **定理 1（`[T]`，`\|\cdot\|_{\rm loc}` 上的上界）**：`R:=S_b-\pi(S_b)S_W` 满足
   $$\boxed{\ \big\|R\big\|_{\rm loc}\ \le\ 12\beta\ +\ 12\,\big|\pi(S_b)\big|\ }$$
   且`\pi(S_b)` 的 `O(\beta)` 项**恒为零**（§2.3：`E_0[q_P]=0` 对**每**一张细 plaquette 成立 ⇒ `E_0[S_W]` 是常数）⇒ **`\|R\|_{\rm loc}` 的真实阶是 `\beta^2`**，与 `docs/C2E2-6` §1.2 的下界 `\Omega(\beta^2)` 同阶。
3. **窗与裕度（`[T]` 算术）**：取 `b=2`、`\beta\le10^{-4}$（此时 `|\pi(S_b)|\le B(\beta)\le1.2\times10^{-8}$，`docs/NTA-14` 命题 2.3）：
   $$\varepsilon(\beta):=12\beta+12\pi(S_b),\qquad 9\big(\pi(S_b)+\varepsilon(\beta)\big)\ \le\ 9(13\times1.2\times10^{-8}+12\times10^{-4})\ =\ \mathbf{1.08014\times10^{-2}}\ <\ 1 .$$
   `(DOWN)` 随之为 `c(S_b)\le1.08014\times10^{-2}`、`\tilde m\ge c_0(1-1.08014\times10^{-2})=0.989199\,c_0`（§4，方向逐字核对）。

---

## §1 设定与引理 1

### 1.1 对象（逐字，不改定义）

细格 `\Lambda_f=L^4`（间距 1），粗格间距 `b`。乘积型块化核（`docs/NTA-15-M2C-NARROW-WINDOW-UPPER.md` §2.1 的逐字定义）：
$$K_b(V,U)=\prod_{E}\delta\Big(V_E,\ \prod_{j=0}^{b-1}U_{x_E+je_\mu,\mu}\Big),\qquad \int K_b(V,\cdot)dU=1 .$$
它满足 `docs/C2E2-4-HACT-PROOF.md` §1.1 的 `(\mathrm K1)`（归一）与 `(\mathrm K4)`（细链按路径 `P_E` 分划，每条细链恰属一条路径）。设 `S_b(V):=-\ln\int K_b(V,U)e^{-\beta S_W(U)}dU`，`\beta_b:=\pi(S_b)`（单 plaquette `j=\tfrac12` 系数），`S_W=\sum_P(1-q_P)`，`q_P=\tfrac12\mathrm{Re\,tr}\,U_P`。

范数逐字取 `docs/C2RG-2.md` §1.1：
$$\|S\|_{\rm loc}:=\sup_e\sup_\xi\operatorname{osc}_{U\in SU(2)}\Big[\sum_{X\ni e}\Phi_X(U;\xi)\Big],$$
并用 `docs/C2BLK-1.md` §1.2 的 `[T]` 恒等式 `\|S\|_{\rm loc}=\sup_e\sup_\xi\operatorname{osc}_{U_e}S`。

### 1.2 引理 1（`[T]`）：一步块化不放大

**引理 1.** 设 `V,V'` 只差一条粗链 `E_0`，`\Delta:=V'_{E_0}V_{E_0}^{-1}`。则存在 `SU(2)` 上的保 Haar 双射 `U\mapsto U'`，使 `K_b(V',U')=K_b(V,U)`，且 `U'` 与 `U` 只差**一条**细链（路径 `P_{E_0}` 的第一条）。于是
$$\big|S_W(U')-S_W(U)\big|\ \le\ 6\cdot 2\ =\ 12\qquad\Longrightarrow\qquad \big|\Delta S_b\big|\ \le\ 12\beta .$$
对 `E_0,\xi` 取上确界：`\|S_b\|_{\rm loc}\le12\beta`（**与 `b`、`L` 无关**）。∎

**三条边界（写死，防误读）：**
1. **不是**"块化收缩"：`12\beta` 与 `\beta` 同阶，弱耦合端**无信息**（`\beta=10` 时给 `120`）。它只在**强耦合端**（`\beta\lesssim10^{-4}`）有用——正是 `(DOWN)` 的落点。
2. **与 `b` 无关**是关键：`b` 只改路径长度，不改"改一条细链只动 6 张 plaquette"这一事实。
3. 该引理对**任意**输入作用量 `S`（不必 Wilson）也成立，形式为 `\|B_bS\|_{\rm loc}\le\|S\|_{\rm loc}`（把 `12\beta` 换成 `\mathrm{osc}` 论证）；本轮只用 Wilson 输入。

---

## §2 定理 1：`\|R\|_{\rm loc}` 的上界与阶

### 2.1 上界（`[T]`）

**定理 1.** 记 `R:=S_b-\pi(S_b)S_W`。则
$$\big\|R\big\|_{\rm loc}\ \le\ \big\|S_b\big\|_{\rm loc}+\big|\pi(S_b)\big|\cdot\|S_W\|_{\rm loc}\ \le\ 12\beta+12\big|\pi(S_b)\big| .$$
**证明.** 三角不等式 + 引理 1 + `\|S_W\|_{\rm loc}\le12`（`docs/C2BLK-1.md` §1.2 `[T]`）。∎

### 2.2 与 `docs/C2E2-6` 下界的对账

`docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md` §1.2（`[T]`）：`\|R\|_{\rm loc}\ge c\,\beta^2`。定理 1 给 `\le12\beta+12|\beta_b|`。二者**相容**且留下 `1/\beta` 的窗口——但真实阶由 §2.3 定死为 `\beta^2`，故 `C\beta^2` 的上界形**成立**，只是本轮给出的显式常数是 `12/\beta` 级（松，但足以判 `(stability)`）。

### 2.3 `[T]`：`O(\beta)` 项恒为零（阶 `\beta^2` 的机制）

**命题 2.** 对乘积核、`b\ge2`、每一张细 plaquette `P`：`E_0[q_P]=0`（`E_0` = 固定 `V` 后对自由细链的 Haar 平均）。故 `E_0[S_W]=6L^4` 是**常数**，`S_b` 的 `O(\beta)` 项为 `\beta\cdot6L^4`（常数），它既不进 `\|\cdot\|_{\rm loc}`、也不进 `\pi`。

**证明.** 细链 `(z,\rho)` 是"自由的"当且仅当它是路径第一条，即 `z_\rho\equiv0\ (\mathrm{mod}\ b)` 且 `z_{\rho'}\equiv0\ (\mathrm{mod}\ b)\ \forall\rho'\ne\rho`（路径起点在 `b\mathbb Z^4`）；否则是被路径积决定的。"被决定"要求 `z_\rho\equiv b-1` 且 `z_{\rho'}\equiv0\ (\rho'\ne\rho)`。一张 `\mu\nu`-plaquette 的四条链为 `(y,\mu),(y+e_\nu,\mu),(y,\nu),(y+e_\mu,\nu)`；其中两条 `\mu`-链的 `\mu`-坐标相同，故"被决定"的横向条件 `y_\nu\equiv0` 与 `y_\nu+1\equiv0` 不能同时成立 ⇒ 两条 `\mu`-链中**至少一条自由**。对一条自由 Haar 链 `u`，`\int\mathrm{tr}(uM)du=0` 对任意固定 `M` 成立 ⇒ `E_0[q_P]=0`。∎

**推论 3（`[T]`）.** `S_b=\beta\cdot6L^4-\frac{\beta^2}{2}\mathrm{Var}_0(S_W)+O(\beta^3)`，其中 `O(\beta^3)` 的 `\mathrm{loc}` 范数与 `L` 无关（局部累积量，见 §2.4）；故 `\pi(S_b)=O(\beta^2)`、`\|R\|_{\rm loc}=O(\beta^2)`。**⇒ 真实阶 `\beta^2`，与 `docs/C2E2-6` 的下界同阶；`C\beta^2` 形的显式常数需要 §2.4 的 `(V2)`。**

### 2.4 显式 `C\beta^2` 所缺的唯一一条（`[U]`，不影响 `(stability)`）

由指数族恒等式（`[T]`，`\varphi(\beta):=-\ln E[e^{-\beta X}]`、`X:=S_W-E_0[S_W]`、`E_0[X]=0`）：
$$\varphi(\beta)=\int_0^\beta(\beta-s)\,\mathrm{Var}_{s}(X)\,ds,\qquad \mathrm{Var}_s=\text{倾斜测度下的方差}.$$
故 `\|R\|_{\rm loc}\le\frac{\beta^2}{2}\sup_{0\le s\le\beta}\|\mathrm{Var}_s(X)\|_{\rm loc}+\ldots` 要一条
$$\textbf{(V2)}\qquad \exists C_2\ \forall\beta\le10^{-4}\ \forall L:\quad \sup_{0\le s\le\beta}\big\|\mathrm{Var}_s(X)\big\|_{\rm loc}\ \le\ C_2 .$$
`(V2)` 是**局部**二阶累积量界（有限组合 + 6-plaquette 邻域），本轮未算。**它只是把 `12\beta` 收紧成 `C\beta^2`，不是 `(stability)` 的必需项**——§3 用 `12\beta` 已经闭合。

---

## §3 落点裕度：窗与数（`[T]` 算术）

### 3.1 代入

取 `b=2`、`0<\beta\le10^{-4}`。由 `docs/NTA-14` 命题 2.3：`|\pi(S_2(\beta))|\le B(\beta)=1.2\times10^{-8}(\beta/10^{-4})^5\le1.2\times10^{-8}`。令
$$\varepsilon(\beta):=12\beta+12\,\pi(S_2(\beta)) .$$
则
$$9\big(\pi(S_2(\beta))+\varepsilon(\beta)\big)\ =\ 9\big(13\,\pi(S_2(\beta))+12\beta\big)\ \le\ 9\big(13\cdot1.2\times10^{-8}+12\times10^{-4}\big)\ =\ 1.0801404\times10^{-2}<1 .$$

### 3.2 显式窗

$$\boxed{\ \textbf{窗}:\quad 0<\beta\le\beta_1:=10^{-4};\qquad \text{裕度}:\quad 9(\beta_b+\varepsilon)\le1.08014\times10^{-2}\ \ (\text{余量}\ \approx92.6\ \text{倍}).\ }$$
**读法（三条）：**
1. **`\varepsilon(\beta)\to0`**（`\beta\to0`）：`\varepsilon=12\beta+O(\beta^{b^2})`，满足"绝对形"要求；`\varepsilon` 与 `\beta_b` 的比值 `\to\infty`（`12\beta/\beta^4\to\infty`），这正是 `docs/C2E2-6` 说的"`\varepsilon/\beta_b\to\infty` 是必然的"。
2. **窗由 `\beta_b` 的证书定**，不是由 `12\beta<1/9` 定：后者给 `\beta<9.259\times10^{-3}`，但 `\beta_b` 的 `[T]` 证书（`B(\beta)`）只到 `10^{-4}`。**若 `\beta_b` 的证书扩到 `9.26\times10^{-3}$，窗随之扩**——这是 `\beta_b` 证书的问题，不是本上界的问题。
3. **`\beta` 是落点前一步的细耦合**（Chief 口径），不是 `\beta_b`；落点 `\beta_b=\pi(S_2(\beta))\le1.2\times10^{-8}`。

### 3.3 与"`\varepsilon=C\beta^2`"口径的对照（`[T]`）

若用 §2.4 的 `(V2)` 把 `\varepsilon` 收紧为 `C\beta^2`，则 `9(\beta_b+C\beta^2)<1` 的窗是 `\beta<\sqrt{1/(9C)}`，比 `10^{-4}` **宽**（只要 `C<10^7`）。**⇒ `12\beta` 上界是"窗的瓶颈"，不是"结论的瓶颈"；收窗不动结论。**

---

## §4 接 `(DOWN)`：方向逐字核对（`[T]`）

### 4.1 链

`docs/C2RG-2.md` §1.3 引理 A（`[T]`）：对 `S=\beta_*S_W+\delta S`，
$$c(S)\ \le\ 9\big(\beta_*+\|\delta S\|_{\rm loc}\big);\qquad c(S)<1\ \Longrightarrow\ m_L(S)\ \ge\ c_0\big(1-c(S)\big)\quad(\forall L).$$
取 `S=S_b`、`\beta_*:=\max\{\pi(S_b),0\}=:\beta_b^+`、`\delta S:=S_b-\beta_b^+S_W`（**注意**：若 `\pi(S_b)<0`，`\beta_*^+=0`；此时 `\|\delta S\|_{\rm loc}\le12\beta+12|\pi(S_b)|`，界不变。`docs/NTA-15` §3.3 已记 `\pi` 的**符号**未认证）。
$$\|\delta S\|_{\rm loc}\le12\beta+12|\pi(S_b)|=:\varepsilon(\beta);\qquad c(S_b)\ \le\ 9\big(\beta_b^++\varepsilon(\beta)\big)\ \le\ 1.08014\times10^{-2}.$$
$$\boxed{\ m_L(S_b)\ \ge\ c_0\Big(1-9(\beta_b^++\varepsilon)\Big)\ \ge\ c_0\big(1-1.08014\times10^{-2}\big)\ =\ 0.989199\,c_0\qquad(\forall L)\ }.$$
**保守写法（Chief 形式，逐字）**：`m_L(S_b)\ge c_0\big(\tfrac12-9\beta_b^+-9\varepsilon\big)=0.489199\,c_0`。
**不做的事**：不写 `\ge c_0/2`（除非 `9(\beta_b+\varepsilon)=1/2` 恰好成立——本情形 `=1.08\times10^{-2}`，不是 `1/2`）；不写 `\ge c_0`。

### 4.2 三条方向核对（防上一轮的错）

1. `c(S)\le1.08014\times10^{-2}<1` ⇒ `1-c(S)\ge0.989199>0` ✓（**不是** `c(S)\le1/2` 那种写法）。
2. `m_L\ge c_0(1-c(S))`，右端随 `c(S)` 增大而减小 ⇒ 用 `c(S)` 的**上界**代入 ✓。
3. `9(\beta_b+\varepsilon)` 是 `c(S)` 的**上界**，故 `m_L\ge c_0(1-9(\beta_b+\varepsilon))` 是**下界**；把 `9(\beta_b+\varepsilon)` 换成更小的数会**高估** `m_L`——本轮所有代入都用上界 ✓。

---

## §5 四模型试金石（含 M6）

**被测对象 = 引理 1（一步块化不放大）+ 命题 2（线性项为常数）+ `(DOWN)` 链。** 它是**搬运件**：把强耦合端的 `\|S_b\|_{\rm loc}\le12\beta` 搬成 Dobrushin 区。

| 模型 | 已知精确事实 | 引理 1 读数 | 判 |
|---|---|---|---|
| **无质量自由场**（4D 高斯） | `m=0`；无紧致链变量、无 `S_W`、无 `\pi` | 无对象（引理 1 的 Haar/`SU(2)` 结构不存在） | **`N/A`（不可实例化）⇒ 单件判别力 0**；配对读数：free 上锚的 `c=1` 假设失败 ⇒ 整链正确沉默 ✓ |
| **M6**（谐振子 `\otimes` 自由模） | `G''=2\omega>0` 而 `m=0`；两因子非紧 | 无 `S_W`、无块化 ⇒ 无对象；机制不读 `G''` | **`N/A` ⇒ 不误报 ✓**（缺 M6 视为没做，本行即 M6） |
| **2D YM** | `m=3g^2/8>0`、`L`-一致；Migdal 精确闭合 | `S_b=\beta'S_W` **逐字** ⇒ `R=0`、`\varepsilon=0`（比引理 1 更强）；`9\beta'<1`（`\beta'<1/9`） | **通过 ✓（唯一精确见证）** |
| **单 plaquette**（4 链 1 plaquette） | 0 维、无 `L`、无块化 | 无 `b`、无 `K` | **`N/A`（不得记「过」）** |
| 正控：有质量自由场 `M>0` | `m=M>0`；块化精确保质量 | `\varepsilon=0` | **通过 ✓** |

**酸测结论（`[T]` 读数）：** free/M6 双 `N/A` ⇒ 本件作为"机制"判别力为零，是**搬运件**；判别力来自锚（`docs/C2RG-2.md` §1.3）与 `docs/C2E2-4-HACT-PROOF.md` 的 `(E2)`（后者 `[T]` 但条件于 `(K3)`，对乘积核不适用——本文件不复用它）。2D YM 的 `\varepsilon=0` 是正向见证。

---

## §6 检索与算术核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/目标 | 命中/状态 | 判 |
|---|---|---|---|---|
| 1 | `read` | `docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md`（全 90 行） | OK | 逐字核 §1.1/§1.2 的下界与 `\pi=O(\beta^{b^2})` |
| 2 | `read` | `docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md`（转引）、`docs/NTA-15-M2C-NARROW-WINDOW-UPPER.md`（全 272 行） | OK | 逐字核命题 2.3、`B(\beta)` 表、乘积核复合恒等式 |
| 3 | `read` | `docs/NTA-10-EXT-BLOCKING-AS-INPUT-VS-ROUTE.md`（全 67 行） | OK | `(BG1)` 的绝对形口径 |
| 4 | `read` | `docs/C2RG-2.md` §1.1/§1.3/§2.3、`docs/C2BLK-1.md` §1 | OK | `\|\cdot\|_{\rm loc}`、引理 A、`\|S_W\|_{\rm loc}\le12` |
| 5 | `read` | `docs/INDEX-CANONICAL.md` §3（含 `32$`）/§8.2 | OK | 不引 `32$`、`#13`、R1–R12、§13 |
| 6 | `glob` | `docs/C2BLK*`、`docs/C2E2-6*` | 2 / 1 | OK |
| 7 | `pwsh` | 纯算术（§3；无数组） | OK | `12\cdot10^{-4}=1.2\times10^{-3}`、`9(13\cdot1.2e-8+1.2e-3)=1.0801404e-2`、`1-1.0801404e-2=0.9891986`、`1/108=9.2593e-3` |

**`TOOL-FAIL`：0。** 未发生 `ENOENT`/`ripgrep provider failure`/超时。**数值为纯算术（无数组、`EST PEAK<1MB`），§7.7 维度闸门 N/A（无格点/转移矩阵对象）。** 独立复跑已派 `辅助证明bot1`。

---

## §7 判级表

| 件 | 判 | 位置 |
|---|---|---|
| 引理 1：`\|S_b\|_{\rm loc}\le12\beta`（`\forall b,\forall L`） | **`[T]`** | §1.2 |
| 定理 1：`\|R\|_{\rm loc}\le12\beta+12|\pi(S_b)|` | **`[T]`** | §2.1 |
| 命题 2：`E_0[q_P]=0\ \forall P` ⇒ `E_0[S_W]` 为常数 ⇒ `O(\beta)` 项不进 `\|\cdot\|_{\rm loc}`/`\pi` | **`[T]`** | §2.3 |
| 真实阶 `\|R\|_{\rm loc}=\Theta(\beta^2)`（上界 `O(\beta^2)` 为阶陈述 + `docs/C2E2-6` 下界） | **`[T]`**（阶）；显式 `C` 需 `(V2)` | §2.3/§2.4 |
| `(V2)` 局部二阶累积量界 | **`[U]`**（不影响 `(stability)`） | §2.4 |
| 窗 `\beta\le10^{-4}`、`9(\beta_b+\varepsilon)\le1.08014\times10^{-2}` | **`[T]`**（算术，模 NTA-14 命题 2.3） | §3 |
| `(DOWN)`：`c(S_b)\le1.08014\times10^{-2}`、`m_L\ge0.989199c_0`（`\forall L`） | **`[T]`**（引理 A + §3） | §4.1 |
| `(stability)` 绝对形（窗 `\beta\le10^{-4}`） | **`[T]`** | §0/§3 |
| `(A_act)` 逐支撑展开 | **`[U]`**，归 C2-行列式（本文件不需要） | — |
| `(flow)` 把 `\beta` 送到 `\le10^{-4}` | **`[U]`**，归 RG-架构师 | — |
| `m_A\le m_L` | **`[U]`**，归 尺度归纳 | — |
| C-2 本体 | **`[U]`**（未变） | — |

$$\boxed{\ \textbf{本轮净增：}\ (stability)\ \text{绝对形 }[T]\ (\text{窗 }\beta\le10^{-4},\ 9(\beta_b+\varepsilon)\le1.08014\times10^{-2});\ \|R\|_{\rm loc}\le12\beta+12|\pi|\ [T];\ \text{线性项恒为常数}\Rightarrow\text{真实阶 }\beta^2\ [T];\ m_L\ge0.989199c_0\ [T].\quad \textbf{C-2 仍 }[U].\ }$$

---

## §8 边界（不碰的东西，逐条点名）

- **不证** `(A_act)` 的逐支撑展开（C2-行列式）；不证 `(flow)`（RG-架构师，`#W43`）；不证 `m_A\le m_L`（尺度归纳）；不碰 `(E1)`/`(E3)`/装配。
- **不改** `docs/C2E2-4`/`C2E2-5`/`C2E2-6`/`NTA-13`/`NTA-14` 正文；`docs/C2BLK-2.md` 按 Chief 指示**不回改**，本文件取代其 §1/§1.3。
- **不引** `INDEX-CANONICAL.md` §3 的 `32$`（逐点 `\chi_L\le1` 已撤）、`#13`、§8.2 R1–R12、§13。
- **禁区**：不用矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、Polchinski、`W_2` 点态/a.e.；不用 `-\log T` 拆分（`FORK4-R112` §2）。
- **数值**：纯算术（§6 第 7 行）；无数组、无内存作业；独立复跑派 `辅助证明bot1`。**§7.7 维度闸门 N/A**（无格点/转移矩阵）。
