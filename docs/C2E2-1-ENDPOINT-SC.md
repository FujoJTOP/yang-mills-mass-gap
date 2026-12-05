# C2E2 · 第 1 轮：`(E2)` 端点强耦合邻域 —— `(SC)`、`C_{SC}` 的连通计数与 `β_c^{SC}`

> goal `goal-77d839a8`（C 链 · C-2 三线 · `(E2)` 端点强耦合）· C2E2 第 1 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的 `(SC)`/`(E2)` 定义与范数；§2 的 `n\le5` 精确整数计数与 `c_n^{(P)}=nT_n/6` 自检；§4 的 `(E2)` 最终形式与 `(E1)` 接口）· **`[C]`**（§2 的 `n=6` 上界与 §3 的根算术）· **`[U]`**（`C_{SC}` 的活度归一化、`n\ge7` 尾、`(SC)`/`(E2)` 本体）
> 前置: `docs/C2RG-2.md` §2.3/§2.4/§3/§6、`docs/C2RG-1.md` §1–§3、`docs/CF407-DOBRUSHIN-2-15.md` §1/§2/§5、`docs/AUDIT-CF407-NADJ.md` §3/§5.2、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`research/cf/_csc_connected.py`（W26 计数）、`research/cf/_w26_counts.out`、`research/cf/_c2e2_root.py`（本轮根算术）、`docs/INDEX-CANONICAL.md` §3（含 `32$` 逐点 `\chi_L\le1` 撤回）/§8.2
> 若本文件推翻了某结论：不改任何判级；本文件只把 `(E2)`/`(SC)` 写死、接入 W26 计数并给出 `β_c` 的算术，不宣称 `(E2)` 成立、不宣称 C-2。**未改他人文件。**

---

## §0 三句结论

1. **`(SC)`/`(E2)` 已写死**（§1）：`\|\delta S\|_{\rm loc}=\sup_e\sup_\xi\operatorname{osc}_U[\sum_{X\ni e}\delta\Phi_X(U;\xi)]`；`(SC)` 是端点命题，`(E2)` 是它的定量消费形式。`C_{SC}` 只经**含固定链 `e` 的连通 n-plaquette 簇计数** `c_n^{(e)}` 出现。
2. **W26 计数与根（§2–§3）**：`c_n^{(e)}=6,105,2282,53928,1333620`（`n\le5`，精确）；`n=6` 的 `T_6=7\,218\,768` 已枚举、`c_6^{(e)}` 的逐形状 tally 在 200 s 被 `mem_guard` 超时杀掉，用严格上界 `c_6^{(e)}\le19T_6/4=34\,289\,148`。非 Wilson 级数 `C_{SC}^{\rm rel}(\beta)=\sum_{n\ge2}c_n^{(e)}\beta^{n-1}`：
   - `\beta C_{SC}^{\rm rel}(\beta)=1` 的根（`n\le6`，上界）`\beta_c^{SC,\rm rel}=0.0432929\ldots`；`n\le5` 截断根 `0.0465188\ldots`（截断根是**上界**）。
   - `(E2)` 的真正窗口由 `18(1+C_{SC}^{\rm rel}(\beta))\beta=1` 定：`\beta_c^{E2}=0.0157109\ldots\approx1/63.65`，`C_{SC}^{\rm rel}(\beta_c^{E2})=2.5361\ldots`。⇒ **`C2RG-2` 的 `C_{SC}=1\Rightarrow\beta_c=1/36` 不被计数支持；`C_{SC}=3\Rightarrow1/72` 是保守形式；计数版给 `1/63.65`（略好于 `1/72`）。**
3. **`(E2)` 最终形式见 §4**：`\beta^{(K)}\le\beta_c^{E2}` 且 `\|S_K-\beta^{(K)}S_W\|_{\rm loc}\le C_{SC}^{\max}\beta^{(K)}`（`C_{SC}^{\max}=C_{SC}^{\rm rel}(\beta_c^{E2})`）⇒ 由引理 A `m_L(S_K)\ge c_0/2`；再由引理 C 与 `(E1)` 得**轨迹形** `m_L(\beta)\ge(a(\beta)/a_{\max})\,c_0/2`（`L\ge L_0(\beta)`）。**`(E2)` 本身仍 `[U]`**：缺 `C_{SC}` 的活度归一化与 `n\ge7` 尾的有限 `\kappa` majorant；`|X|\le6` 对**数值定位**够，对**证明**不够（§3.4）。

---

## §1 `(SC)` 与 `(E2)` 的逐字形式 `[T]`

### 1.1 范数与簇计数（承 `C2RG-2` §1.1/§2.1）

`\Lambda=L^4` 环面、链集 `\mathcal E`。作用量 `S=\sum_X\Phi_X`，`X` 跑**连通链集**（`|X|=4` 为 plaquette；`|X|=n` 在此指**簇内 plaquette 数**，与 `C2RG-2` 的 `|X|` 链口径区分）。对链 `e`：
$$S_e(U;\xi):=\sum_{X\ni e}\Phi_X(U_e{=}U;\ \text{其余链}{=}\xi),\qquad \|\delta S\|_{\rm loc}:=\sup_e\sup_\xi\operatorname{osc}_U\big[\delta S_e(U;\xi)\big].$$
`\pi(S)` 是 `S` 的 plaquette 系数（`S=\pi(S)S_W+\text{非 Wilson 部分}`）。`\beta^{(K)}:=\pi(S_K)`。

### 1.2 `(SC)` 与 `(E2)`

$$\textbf{(SC)}\quad \exists\beta_c^{\rm SC}>0\ \exists C_{SC}<\infty\ \forall S\in B_b(\mathcal A_{\rm Wilson}):\ \pi(S)\le\beta_c^{\rm SC}\ \Longrightarrow\ \big\|S-\pi(S)S_W\big\|_{\rm loc}\le C_{SC}\,\pi(S).$$
$$\textbf{(E2)}\quad \|S_K-\beta^{(K)}S_W\|_{\rm loc}\ \le\ C_{SC}\,\beta^{(K)}\quad(\beta^{(K)}\le\beta_c),\qquad 18(1+C_{SC})\beta_c\le1.$$
`(E2)` 与角色定义的 `\le1/18-\beta^{(K)}` 等价：`C_{SC}\beta\le1/18-\beta\iff(1+C_{SC})\beta\le1/18`。`(SC)` 的右端是**端点**命题；`S_K` 由 `\beta S_W` 经 `K` 步精确块化得到（`B_b`，`b` 为块因子）。

---

## §2 W26 连通计数 `[T]`（`n\le5`）/ `[C]`（`n=6` 上界）

### 2.1 精确整数（`research/cf/_csc_connected.py`，`research/cf/_w26_counts.out` 交叉核）

`T_n` = 连通 n-plaquette 簇的平移类数；`c_n^{(e)}` = 含固定链 `e` 的连通 n-簇数（对平移类求和；`c_n^{(e)}=c_l[n]/4`）；`c_n^{(P)}=nT_n/6`（脚本自检残差 0）。`d=4`，plaquette 过固定链 `2(d-1)=6` 张、每 plaquette 的链邻居 20。

| n | `T_n` | `c_n^{(e)}` | `c_n^{(s)}` | `c_n^{(P)}` | 判 |
|---|---|---|---|---|---|
| 1 | 6 | 6 | 24 | 1 | `[T]`（`c_1^{(e)}=6` = 过固定链的 plaquette 数） |
| 2 | 60 | 105 | 360 | 20 | `[T]` |
| 3 | 916 | 2282 | 7296 | 458 | `[T]` |
| 4 | 16698 | 53928 | 165606 | 11132 | `[T]` |
| 5 | 336210 | 1333620 | 3987720 | 280175 | `[T]` |
| 6 | 7218768 | **`[U]`（tally 超时；`\le34289148`）** | — | `[T]`：`c_6^{(P)}=T_6`（由 `nT_n/6`） | `[C]` 上界 |

**自检**：`n=1` 的 `c_1^{(e)}=6`、`c_1^{(s)}=24`（一个 plaquette 4 个 site × 6 取向）；`c_n^{(P)}=nT_n/6` 对 `n\le5` 残差 0；平移不变性与独立 link-rooted BFS（脚本自检 (B)(D)）通过。

### 2.2 `n=6` 的严格上界与超时记录

`T_6=7\,218\,768` 已枚举（47.84 s）；`c_6^{(e)}` 的逐形状 tally 在 200 s 被 `mem_guard` **`TIMEOUT-KILL`**（不是 TOOL-FAIL；未原样重试）。每个 6-簇最多 `3n+1=19` 条链（每加一张 plaquette 最多加 3 条新链），且 `c_n^{(e)}=c_l[n]/4`，故
$$\boxed{\ c_6^{(e)}\ \le\ \frac{19\,T_6}{4}\ =\ 34\,289\,148\ }$$
（`[T]` 的几何界；`c_6^{(e)}` 精确值 `[U]`）。若后续只数链数（不做 set 构造），可把精确 tally 降下来；本文件用上界，结论是保守的。

### 2.3 级数

非 Wilson 部分从 `n=2` 起（`n=1` 是 `\pi(S)S_W` 本身）：
$$\boxed{\ C_{SC}^{\rm rel}(\beta):=\sum_{n\ge2}c_n^{(e)}\beta^{n-1}\ },\qquad \beta C_{SC}^{\rm rel}(\beta)=\sum_{n\ge2}c_n^{(e)}\beta^n .$$
**活度归一化（`[U]`）**：这里把每个连通覆盖的系数取为 `1`（最坏情况几何 majorant）；若实际单簇系数为 `K`，则 `C_{SC}^{\rm rel}\to K\,C_{SC}^{\rm rel}`，根与 `\beta_c` 按 `K` 缩放。`K` 的界是 `(SC)` 真正缺的另一半（§4.3）。

---

## §3 根与截断 `[C]`

### 3.1 `\beta C_{SC}^{\rm rel}=1` 的根（`n\le6` 上界）

| 对象 | 根 |
|---|---|
| `n\le5` 截断（`c_6=0`，根是**上界**） | `\beta=0.0465188118\ldots`（`1/\beta=21.497`） |
| `n\le6`，`c_6` 取 2.2 的上界 | `\beta=0.0432929198\ldots`（`1/\beta=23.098`） |
| 全级数（含 `n=1`，仅记账，不作 `(SC)`） | `n\le5`: `0.0427916564`；`n\le6` 上界: `0.0403933680` |

⇒ `\beta_c^{SC,\rm rel}=0.04329\ldots`（在 `c_6` 上界下；精确 `c_6` 只会使它略大，但 `n\le5` 截断给上界 `0.04652`）。尾部 `n\ge7` 只会使根变小；若 `c_n` 的增长比 `\asymp25`，`\beta_c^{SC}` 可能降到 `\sim0.04` 量级（§3.4）。

### 3.2 `(E2)` 窗口：`18(1+C_{SC}^{\rm rel}(\beta))\beta=1`

`C_{SC}^{\rm rel}` 在 `\beta=1/36,1/48,1/60,1/72` 的值：

| `\beta` | `C_{SC}^{\rm rel}`（`n\le6` 上界） | `18(1+C)\beta` |
|---|---|---|
| `1/36=0.027778` | 7.1944 | **4.097** > 1 |
| `1/48=0.020833` | 4.0514 | **1.894** > 1 |
| `1/60=0.016667` | 2.7806 | **1.134** > 1 |
| `1/72=0.013889` | 2.1104 | 0.778 < 1 |

固定点：
$$\boxed{\ \beta_c^{E2}=0.0157108887\ldots\ \approx\ 1/63.65,\qquad C_{SC}^{\rm rel}(\beta_c^{E2})=2.5361179\ldots\ }$$
`n\le5` 截断给 `\beta_c^{E2}=0.01578195`、`C=2.52020`（差 0.45%）。**⇒ 计数版 `(E2)` 窗口是 `\beta^{(K)}\le1/63.65`，不是 `1/36`；`C2RG-2` 的 `C_{SC}=3\Rightarrow1/72` 是保守可用形式，`C_{SC}=1\Rightarrow1/36` 不被计数支持。**

### 3.3 `(SC)` 的常数形式

取
$$\beta_c^{SC}:=\beta_c^{E2}=0.0157109,\qquad C_{SC}^{\max}:=C_{SC}^{\rm rel}(\beta_c^{E2})=2.53612,$$
则 `18(1+C_{SC}^{\max})\beta_c^{SC}=1`，且对 `\pi(S)\le\beta_c^{SC}` 的 `S`（在 §4.3 的活度归一化与尾 majorant 下）
$$\big\|S-\pi(S)S_W\big\|_{\rm loc}\ \le\ C_{SC}^{\max}\,\pi(S)\ \le\ \frac1{18}-\pi(S).$$
**这就是 `(SC)` 的计数版形式**；`[U]` 只在两处：单簇系数归一化 `K`、`n\ge7` 尾。

### 3.4 6 阶够不够？（判）

- **对数值定位够**：`n=5`→`n=6`（上界）只把 `\beta_c^{E2}` 挪 `0.45%`、把 `\beta_c^{SC,\rm rel}` 挪 `6.9%`；`(E2)` 窗口由 `n=2,3,4` 主导（`\beta_c^{E2}` 处 `n=2` 项 `1.653`、`n=3` 项 `0.562`、`n=4` 项 `0.211`、`n=5` 项 `0.079`、`n=6` 项 `0.033`）。
- **对证明不够**：`n\ge7` 尾在 `\beta_c^{E2}` 处约为 `n=6` 项的 `\kappa\beta/(1-\kappa\beta)` 倍（`\kappa` = `c_n^{(e)}` 的增长常数）。若取 `\kappa\approx26`（由 `c_5/c_4=24.7`、`c_6^{\rm UB}/c_5=25.7` 读出，非证明），`\kappa\beta_c^{E2}\approx0.408`，尾约为 `n=6` 项的 `0.69` 倍（对 `C_{SC}^{\rm rel}` 的贡献 `\sim0.023`，`<1\%`）。**⇒ 6 阶 + 一个有限 `\kappa` 的几何 majorant 足够；单靠 6 阶枚举不够。** 树界 `20^{n-1}(n-1)!` 是超指数的，在 `\beta_c^{E2}` 处发散，**不能用作尾界**（这正是 `C2CLOSE`/DG-BE 已记录的“树数≠动物增长”）。
- **缺的尾 majorant 逐字**：`\exists\kappa<\infty\ \exists A\ \forall n\ge7:\ c_n^{(e)}\le A\kappa^n`（plaquette-rooted，不是 site-rooted；`C2R-R10` 的 `\lambda_\tau\le400` 是另一对象，不能直接搬）。有了它，`\sum_{n\ge7}c_n\beta^{n-1}\le A\kappa^7\beta^6/(1-\kappa\beta)`，在 `\beta_c^{E2}` 处可核。

---

## §4 `(E2)` 的最终形式与 `(E1)`/`b` 的接口 `[T]`

### 4.1 最终充分条件（可抄进 ASSEMBLY）

**`(E2)`（计数版）.** 设 `\beta_c^{E2}=0.0157109`、`C_{SC}^{\max}=2.53612`（§3.2–§3.3），并设 §4.3 的活度归一化与尾 majorant 成立。则对由 `\beta S_W` 经 `K` 步精确块化所得、且 `\beta^{(K)}=\pi(S_K)\le\beta_c^{E2}` 的 `S_K`：
$$\boxed{\ \|S_K-\beta^{(K)}S_W\|_{\rm loc}\ \le\ C_{SC}^{\max}\,\beta^{(K)}\ \le\ \frac1{18}-\beta^{(K)}\ }$$
由 `C2RG-2` 引理 A（`c(S)\le9(\beta^{(K)}+\|\delta S\|_{\rm loc})\le9(1+C_{SC}^{\max})\beta^{(K)}\le1/2`）得
$$\boxed{\ m_L(S_K)\ \ge\ \frac{c_0}{2}\qquad(\forall L)\ }.$$
再由引理 C
$$\boxed{\ m_L(\beta)\ \ge\ \frac{a(\beta)}{a_{\max}}\cdot\frac{c_0}{2}\qquad(\forall L)\ }$$
（在 `(E3)` 的通道恒等 `[C]` 下），其中 `a_{\max}=0.300296\,\Lambda^{-1}`。**C-2 的轨迹形**：`\forall\beta\ \exists L_0(\beta)\ \forall L\ge L_0(\beta): m_L(\beta)\ge c\,a(\beta)`，`c=c_0/(2a_{\max})`；`L_0(\beta)=b^{K(\beta)}` 由 `(E1)` 给，**本文件不碰 `(E1)`**。

### 4.2 `b` 依赖

`(E2)` 本身与 `b` 无关：`(SC)` 的常数只来自 4D plaquette 簇计数（`c_n^{(e)}`），与块因子无关；`b` 只通过（i）块化类 `B_b(\mathcal A_{\rm Wilson})` 的端点 `\beta^{(K)}`、（ii）`(E1)` 的 `K(\beta)`/`L_0(\beta)=b^{K(\beta)}` 进入。⇒ **`(E2)` 给端点锚，`(E1)` 给可达性；两者不互相替代**（与 `C2RG-2` §2.3 的分工逐字一致）。

### 4.3 `(SC)`/`(E2)` 仍缺的两条 `[U]`

1. **活度归一化 `K`**：§2.3 的 `c_n^{(e)}` 是几何计数；若单簇系数 `\|\Phi_X\|_\infty\le K^{|X|}` 且 `K\ne1`，则 `C_{SC}^{\rm rel}` 乘 `K`，`\beta_c` 按 `K` 缩放。`K` 的界（强耦合 character/聚合物系数）是本轮没有证的；`K=1` 是乐观归一化，必须核。
2. **尾 majorant** §3.4：`\exists\kappa<\infty` 的 plaquette-rooted animal 增长界；树界 `20^{n-1}(n-1)!` 不够。**⇒ `(SC)` 与 `(E2)` 仍 `[U]`；本文件的净增量是“把端点常数化成一个 4D 组合数 + 一个固定点方程”，不是证明 `(SC)`。**

---

## §5 四模型试金石（含 M6）

**本候选是 `(E2)`/`(SC)` 端点估计，不产隙**；按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 三态口径判“是否在无隙模型上误报隙”。表与 `docs/C2RG-2.md` §3 逐字一致：

| 模型 | `(E2)`/`(SC)` 的前提 | 读数 | 判 |
|---|---|---|---|
| **无质量自由场** | 非紧、无 SU(2) character 展开；Dobrushin `c=1` 在边界 | `(SC)` 不可实例化；不给假隙 | **失败 ✓（必须失败）** |
| **M6**（谐振子⊗自由模） | 两因子非紧；自由模 `c=1` | `(SC)` 无定义；`G''>0` 不被读成隙 | **失败 ✓（必须失败；缺 M6 视为没做）** |
| **2D YM** | SU(2) Haar，2D Migdal 精确解 | `S_k=\beta^{(k)}S_W` 逐字 ⇒ `C_{SC}=0`，`(SC)` 精确成立 | **通过 ✓**（模型适配标度） |
| **单 plaquette** | 0 维、无邻链 | 无 `L`、无流，`(E2)` 不适用 | **`N/A`（不得记“过”）** |
| **正控：有质量自由场** | 非紧；高斯基准 `m=M>0` | 无 Wilson 流，`(E2)` 的类比可控 | **通过 ✓** |

---

## §6 窗口、自查、检索记录

**窗口.** `(SC)`/`(E2)` 是端点命题：`\beta^{(K)}\le\beta_c^{E2}=0.01571`（计数上界版；若 `K>1` 或尾更大，窗口更小）。`L` 无限制（`(E2)` 对 `\forall L` 成立，因为 `S_K` 的端点估计是局部/组合的）；C-2 的轨迹形 `L\ge L_0(\beta)` 由 `(E1)` 给，不在此文件。

**禁区自查.** 只用到：连通簇计数、`\|\cdot\|_{\rm loc}` 定义、`(M1'b)` 的 Dobrushin 稳定性、引理 C 的记账。**未用**：矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`、Polchinski、`W_2` 点态/a.e.、`-\log T` 拆分（`FORK4-R112` §2 已否证）；未用逐点 `\chi_L\le1`（`INDEX` §3 `32$` 已撤回该 `[T]` 级；本文件不引 `\chi`）。

**检索/工具记录（`AGENTS.md` §1 四项）.**
- `glob docs/C2RG*.md` → 2 命中（`C2RG-1`、`C2RG-2`）；`glob docs/C2E2*.md` → 0 命中（本文件新建）；`glob docs/C2SC*.md` → 0 命中。
- `read docs/C2RG-2.md`（275 行全读）、`docs/INDEX-CANONICAL.md` §3（含 `32$`）→ 工具 OK。
- `grep "C_\{SC\}|C_SC|S_K|M1'b" docs/*.md` → 50 命中；`grep "W26" research` → 命中 `_csc_connected.py`、`_w26_counts.py`；`read research/cf/_csc_connected.py`（328 行）、`_w26_counts.out` → 工具 OK。
- `pwsh`（`mem_guard.ps1`）：`_csc_connected.py` 的 `n\le5` 精确计数成功；`n=6` 的 `T_6` 枚举成功（47.84 s），`c_6^{(e)}` 的 tally **`TIMEOUT-KILL(200s)`**（按协议未原样重试；改用 §2.2 上界）。`_c2e2_root.py`（纯算术）`MEM-GUARD: peak=0MB, verdict=OK`。
- **`TOOL-FAIL` 0**；`TIMEOUT-KILL` 1（记录在 §2.2，不是“未查到”）。

**判级.** `(SC)`/`(E2)` `[U]`；`n\le5` 计数、`c_n^{(P)}=nT_n/6`、`(E2)` 最终形式 `[T]`；`n=6` 上界、根算术 `[C]`。C-2 仍 `[U]`（轨迹形；强形 `\forall L` 已由体积墙判假，不写）。
