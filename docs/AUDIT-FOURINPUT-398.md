# AUDIT-FOURINPUT-398：NT 证书 B 单条判级 + 四族 C-2 新输入待审表

> goal `goal-77d839a8` · 第 398 轮（Chief 交付名；装配/审计线）· 2026-11-29
> 状态: **`[T]`**（`\lambda_*` 口径更正：`T|_{K_Q}` 而非 `T|_{\Omega^\perp}`）· **`[C]`**（`docs/C3B-NTB-r1.md` 按字面）· **`[U]`**（T0：trial state 属通道）· **判死**（B 的**当前唯一构造**，四条独立阻塞）· **待审**（四族 `#W4`–`#W7` work 进行中）
> 前置: `docs/C3B-NTB-r1.md`、`docs/AUDIT-C3B-INTERFACE.md` §19（`V-C3B-21`，并行审计）、`docs/REFS-FOURINPUT.md`、`docs/C3B-NT-TRIVIALITY-UPPER.md`、`docs/AUDIT-NEWMECH-ACID-TEST.md` §2/§3、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`docs/CF44`/`docs/CF74`（toron）、`INDEX-CANONICAL.md` §3/§8.2
> 若本文件推翻了某结论：**更正** `docs/C3B-NTB-r1.md` §1/§4 与 `docs/AUDIT-C3B-INTERFACE.md` §19 行 2 的 `\lambda_*=\max\mathrm{spec}(T|_{\Omega^\perp})`——应为 `\max\mathrm{spec}(T|_{K_Q})`（`K_Q=\overline{\mathrm{span}}\{T^kQ_c\}`）；**不改他人文件**（`CLAUDE.md` §6.1.2）。

---

## §0 结论（四行）

1. **`V-FI-1`（对象，`[T]`）**：`\lambda_*=e^{-m_L}` 只能在 `K_Q`（`Q_c` 的循环子空间）上读，**不能**在 `\Omega^\perp` 上读。`\Omega^\perp` 上最大特征值是 `e^{-t_1}`（全隙，且 finite-`L` 的 toron 使 `t_1\to0`、`\max\mathrm{spec}\to1`），而 `m_L=\inf\mathrm{supp}\,\nu\ge t_1` ⇒ 「`RQ\ge e^{-Ca}\Rightarrow m_L\le Ca`」在 `\Omega^\perp` 口径下**断裂甚至 vacuous**。这一条**更正 `AUDIT-C3B-INTERFACE.md` §19 行 2 的 `[T] ✓`**。
2. **`V-FI-2`（缺口 T0，`[U]`）**：`§3.1` 的 `\varphi_R`（空间 Wilson 圈）未证属 `K_Q`（或 `\hat q(0)` 在其上有正权）；「与能量 `\le V(R)` 的态有非零耦合」不替代 T0。⇒ B 第二件的缺口 = `(T0)+(T1)+(T2)+(T3)`。
3. **合并结论：B 的当前唯一构造判死（四条独立阻塞）**：①`RQ` 方向反（`V-C3B-21-a`：`V(R)` 是**最低**耦合能 ⇒ `RQ\le e^{-V(R)}`）；②自能常数 `c=O(1)`（`V-C3B-21-b`：`V(R)=c+\sigma_{\rm lat}R+o(1)` ⇒ `V(R_*)=c+\sqrt{\sigma}\not\le C\sqrt\sigma`）；③`\Omega^\perp\ne K_Q`（本文件 V-FI-1）；④缺 T0（V-FI-2）。⇒ 按用户裁定「B 判死 → A」**已具备审计依据**（宣布权在 Chief/用户）。
4. **四族（`#W4`–`#W7`）待审**：`docs/C2RIGID-*.md`、`docs/C2CHI-*.md`、`docs/C2HESS-*.md`、`docs/C2CLOSE-*.md` 在 `docs/` 下 glob 命中 **0**（工具 OK）；按 Chief 指示记「**待审（work 进行中）**」，不记「未交付」、不记「未查到」。

---

## §1 工具状态（`AGENTS.md` §1 四项）

| # | 工具 | 实际调用 / 检索式 | 命中 | 判定 |
|---|---|---|---|---|
| 1 | `glob` | `docs/C2RIGID-*.md` | **0** | OK（work `#W4` 进行中） |
| 2 | `glob` | `docs/C2CHI-*.md` | **0** | OK（work `#W5` 进行中） |
| 3 | `glob` | `docs/C2HESS-*.md` | **0** | OK（work `#W6` 进行中） |
| 4 | `glob` | `docs/C2CLOSE-*.md` | **0** | OK（work `#W7` 进行中） |
| 5 | `glob` | `docs/C3B-NTB-*.md` | **1**（`C3B-NTB-r1.md`，10,402 B / 144 行） | OK（已审） |
| 6 | `read` | `C3B-NTB-r1.md` 全读；`AUDIT-C3B-INTERFACE.md` §19（830–868 行）全读；`C3B-NT-TRIVIALITY-UPPER.md` §0–§3（1–95 行）；`REFS-FOURINPUT.md` 171 行全读；`AUDIT-NEWMECH-ACID-TEST.md` §1–§3（1–70 行） | — | OK |
| 7 | `pwsh` | `Get-ChildItem docs\*.md` 按 mtime 倒序；`Select-String` 内容标记 `闭合子扇区`/`零模刚性`/`β-线解析性`/`H⁺` | 见 §5 | OK |
| 8 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26）、§8.2（R11）、§13（#1）逐条对表 | 逐条 | OK（无与本审计冲突条目） |

**`TOOL-FAIL`：0。** 四族的 0 命中是**缺件（work 进行中）**，不是工具失败，也不是「未查到」结论。

---

## §2 NT-B 五查（逐条 `[T]/[C]/[U]`）

### 2.1 §8.3 元数据头与 `goal`

**判：格式缺陷（`[C]` 级，不影响数学）。** 四件齐（`goal` 行、轮次、状态、前置），但 `goal` 写的是组目标名 `YM-4D-SU2-C-CHAIN` 并自注「无数字 goal-id」。库内惯例是数字 `goal-*`（如 `goal-77d839a8`）；**不是缺头**，是 `goal` 字段不可机读。建议补数字 id 或写「组目标（无数字 id）」。

### 2.2 是否引入已排除类（矩型/求和规则、FKG/Chebyshev、HS、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`）

**判：无重入（`[T]`）。** `§7` 声明与逐条核对一致：面积律/弦张力是**独立可观测量**的外部输入，不在禁区清单；未用矩/求和规则推 `\nu(\{0\})=0`、未用 FKG、未用 HS、未用区域/单点 Poincaré、无 `e^{24\beta}`。
**一处可核性缺陷（`[C]` 级）：** `§2.1` 的强耦合 Wilson 面积律写「Osterwalder–Seiler 型标准外部定理」**未给 arXiv/DOI**；按 `AUDIT-NEWMECH-ACID-TEST.md` §1.3「外部输入逐个列定理名 + 文件/arXiv 号」应补（`REFS-FOURINPUT.md` §2 也只写「OS1978 类」）。

### 2.3 四模型酸测是否真做

**判：不全（缺 M6 一格）⇒ 不能算「真做」。** `§5` 表只有「自由场 / 2D YM / 单 plaquette / 4D 强耦合」：
- 自由场：B 依赖 `\sigma>0`、自由场 `\sigma=0` ⇒ **失败** ✓（这条使 B **不是 vacuous**）；
- 2D YM：精确面积律 ⇒ 通过 ✓；
- 单 plaquette：`N/A`（证书不适用）——按 `AUDIT-NEWMECH-ACID-TEST.md` §2 三态规则合法（`N/A` 不得记「过」）✓；
- **M6（谐振子 ⊗ 自由模；`G''=2\omega>0` 而 `m=0`）缺格。** 按 §2 规则 M6 **必须失败**（或明确记 `N/A` 并给理由）；「4D 强耦合」是旁证行，不能顶替四模型之一。
⇒ **补 M6 一格**。（另：`§19` 行 8 判「酸测语义 `[T] ✓`」，但未发现缺 M6——本条是对 `§19` 的补充，不是重复。）

### 2.4 有没有偷换对象

**判：有（`V-FI-1`，本轮主结果之一）。** `§1` L30/L32 与 `§4` 写 `\lambda_*=e^{-m_L}=\max\mathrm{spec}(T|_{\Omega^\perp})`。但：
- `m_L:=\inf\mathrm{supp}\,\nu`（`CF430` §1/§4；`\nu=\sum_n w_n\delta_{E_n}` 是 `\hat q(0)` 在真空上的谱测度）；
- `\max\mathrm{spec}(T|_{\Omega^\perp})=e^{-t_1}`，`t_1=\inf\mathrm{spec}(H|_{\Omega^\perp})`（**全隙**）；`finite\ L` 时 toron 使 `t_1\to0`（`CF44` §3、`CF74` §1：q̂ 对 toron 不敏感，全隙在通道之外且趋于 0）；
- 只有 plaquette 通道最轻时才有 `t_1=m_L`；一般 `t_1\le m_L` ⇒ `e^{-t_1}\ge e^{-m_L}`。
⇒ 按字面：`RQ\le e^{-t_1}`，`RQ\ge e^{-Ca}` 只给 `t_1\le Ca`（全隙上界），**给不出** `m_L\le Ca`；且因 `t_1\to0`，「`t_1\le Ca`」**近乎自动成立**（vacuous），不是 `(NT)`。
**另（`V-C3B-21-a`，`§19` 已判，本文件接受）**：`§3.1` 的 `RQ\ge e^{-V(R)}` 方向也反了——`V(R)` 是最低耦合能 ⇒ `RQ\le e^{-V(R)}`；且空间闭圈 ≠ 矩形圈固定时间算子（开弦+静态源）。

### 2.5 方向有没有反

**判：两处方向问题 + 一处未验对象。**
- `\lambda_*` 口径：在 `K_Q` 下方向正确（`[T]`），在 `\Omega^\perp` 下断裂（`V-FI-1`，同 §2.4）；
- `RQ\ge e^{-V(R)}`：**反**（`V-C3B-21-a`；本文件接受并登记）；
- trial state 属通道：**未验**（`V-FI-2`，T0）——方向对但对象未验，与「方向反」分开记。

**修法（二选一）**：① 取 `\varphi_R\in K_Q`（用 `\hat q(0)` 涂抹的 flux-tube 态，证其 RQ 下界）；② 证 `\hat q(0)` 在 flux-tube 基态上有正权（plaquette 算符不湮灭该态）。

---

## §3 `\lambda_*` 的口径：错在哪、怎么改（`[T]`）

**正确对象。** 令 `Q_c=\hat q(0)\Omega-\langle\hat q(0)\rangle\Omega`（物理、中心化），`K_Q:=\overline{\mathrm{span}}\{T^kQ_c:k\ge0\}\subset\Omega^\perp`（plaquette 通道，即 `CF430` §1 谱表示所在子空间）。则 `\lambda_*:=\max\mathrm{spec}(T|_{K_Q})=e^{-m_L}`（`\mathrm{supp}\,\nu` 闭、下确界在支撑内取得）。

**两条不等式（缺一不可）：**
1. `\varphi\in K_Q`、`\|\varphi\|=1` ⇒ 谱权全在 `E\ge m_L` ⇒ `RQ_T(\varphi)=\int e^{-E}d\nu_\varphi\le e^{-m_L}=\lambda_*`；
2. 若能造 `\varphi\in K_Q` 使 `RQ_T(\varphi)\ge e^{-Ca}`，则 `e^{-m_L}\ge e^{-Ca}` ⇒ `m_L\le Ca` = **(NT)** ✓。

**字面断裂的定量后果。** 取 `T|_{\Omega^\perp}`：`RQ\ge e^{-Ca}\Rightarrow e^{-t_1}\ge e^{-Ca}\Rightarrow t_1\le Ca`；而 `m_L\ge t_1` ⇒ `m_L` 可任意大；又 `t_1\to0`（toron）⇒ 该结论近乎自动、无信息。

**继承性（登记 only）。** `docs/C3B-NT-TRIVIALITY-UPPER.md` §1.2 L34/§1.3 L47 也写 `\lambda_*:=\max\mathrm{spec}(T|_{\Omega^\perp})`，与其 L13「不能用全 `T` 第二特征值」自相矛盾；`docs/AUDIT-C3B-INTERFACE.md` §19 行 2 亦按 `\Omega^\perp` 判 `[T] ✓`。**同一记号需一并更正**（不改他人文件，登记在 `FORK-COORDINATION.md`）。

---

## §4 W10 文献结论 → 核查清单 + 六环表限定列（已落 `ASSEMBLY`）

| # | 文献裁定（`REFS-FOURINPUT.md`） | 进六环表 / 核查清单的写法 |
|---|---|---|
| 1 | NT-B 两成分均未证：`\sigma>0\Rightarrow m\le C\sqrt\sigma` **无定理级**；4D 全 `\beta` `\sigma>0` 未证（强耦合 OS1978、large `\beta` 仅 Kovács–Tomboulis **条件**界）；严格方向只有「质量隙 ⇒ 面积律」 | C-3b 行加：**B 目前不便宜于 `(NT)`**，不得把 `(NT)` 写成快好了 |
| 2 | **无「`\chi` 有界 ⇒ 隙」定理**；反向需额外空间混合（Penrose–Lebowitz DOI `10.1007/BF01614239`；`arXiv:2609.25348` 作者逐字「不 follow from two-point bound alone」） | 若 C2CHI 写「`\chi` 有界 ⇒ 隙」⇒ 判 `[C]` 并注明**缺空间混合** |
| 3 | 有限 `N` 4D **无精确闭合**；最强是 bootstrap 两侧界（`arXiv:2404.17071`） | 若 C2CLOSE 写「找到闭合」⇒ 两侧界 ≠ 精确闭合 |
| 4 | BE 常数 `\le2/\rho`；`\rho=O(a)` ⇒ `O(1/a)`（C-2 无碍、C-3b 是障碍） | 若 C2HESS 把 `O(1)` 与 `O(a(\beta))` 混写 ⇒ 判 `[C]` |

**已落盘：** `docs/ASSEMBLY-SIX-RING.md` C-3b 行（第 398 轮：B 现状 + 不便宜于 `(NT)`）。

---

## §5 四族待审表（`#W4`–`#W7`；work 进行中）

| 族 | work | 负责 | 期望路径 | 当前状态 | 落盘后先查 |
|---|---|---|---|---|---|
| 零模刚性 | `#W4` | 隙-变分 | `docs/C2RIGID-*.md` | **待审（work 进行中）**；glob 0 命中，工具 OK | §8.3 头；是否把「零模不存在」当隙（刚性 ⇒ 隙 需 `[T]` 桥）；离散 UCP 逐算子证否（`REFS-FOURINPUT` 裁定 4：不自动）；酸测含 M6 |
| `\beta`-线解析性 / `\chi` 判别 | `#W5` | 隙-概率 | `docs/C2CHI-*.md` | **待审（work 进行中）** | 主查方向：**不得**写「`\chi` 有界 ⇒ 隙」（§4 第 2 条，缺空间混合）；`\chi` 有界只作否定式（`\chi\to\infty` ⇒ 隙关闭）；酸测 |
| 曲率 `Hess V=H^++H^-` | `#W6` | C2-行列式 | `docs/C2HESS-*.md` | **待审（work 进行中）** | 主查：只有 `H^+\ge0` 对 `\Gamma_2\ge\rho\Gamma` **无用**（需 `H^-` 下界）；`\rho` 的 `L`-一致性；`O(1)` vs `O(a)` 混写（§4 第 4 条）；酸测 |
| 闭合子扇区 | `#W7` | IR-猎手 | `docs/C2CLOSE-*.md` | **待审（work 进行中）** | 主查：有限 `N` 4D 无精确闭合（§4 第 3 条）；「有限截断两侧界」≠「精确闭合」；子扇区是否真闭（算子代数级）；酸测 |

**补审状态（第 398 轮）**：`C2CLOSE`、`C2HESS`、`C2RIGID` 三件已落盘并已审（§8.1–§8.3）；`C2CHI` 仍待审。

**补审触发：** 四族任一落盘 ⇒ 追加 §7+ 到本文件并注明轮次（**不必等第二次指令**）；`§8.3` 头缺失的件按「格式退回」记，不因头缺而废数学。

---

## §6 判级汇总

| 件 | 判 | 一句 |
|---|---|---|
| `C3B-NTB-r1.md` §1/§4 的 `\lambda_*` 口径 | **`[T]`（限 `T\|_{K_Q}`）/ `[C]`（按字面）** | `\Omega^\perp` 版断裂甚至 vacuous；改 `K_Q` 后方向正确 |
| 同上 §3.1 `RQ\ge e^{-V(R)}` | **错误（`V-C3B-21-a`）** | 方向反：`RQ\le e^{-V(R)}`；且闭圈 ≠ 开弦+静态源 |
| 同上 §3.2 自能常数 | **错误（`V-C3B-21-b`）** | `V(R_*)=c+\sqrt{\sigma}$、`c=O(1)` ⇒ 只能到 `O(1)`，到不了 `Ca` |
| 同上 §3.1 trial state 属通道（T0） | **`[U]`** | 本文件 V-FI-2；比文件自述多一条缺口 |
| 同上 §5 酸测 | **`[C]`** | 缺 M6 一格；free 失败 ⇒ 非 vacuous |
| 同上 §2/§4 外部输入 | **`[C]`** | 强耦合面积律未给 ID；全 `\beta` `\sigma>0` 未证 ✓ |
| **B 的当前唯一构造** | **判死** | 四条独立阻塞（§0 第 3 条）；宣布转 A 在 Chief/用户 |
| `(NT)` / C-3b | **`[U]`**（不变） | B 不便宜于 `(NT)`；「先 B 后 A、不走 C」裁定不变 |
| 四族 | **待审** | `#W4`–`#W7` 进行中 |

---

## §7 下一轮压在哪一条（一句）

**压 `C2HESS`（曲率）**：四族里只有它直接对准「`L`-一致的 `\rho`/LSI 常数」这一 C-2 缺口，且能与 `CF415` 的 `\rho=2-24\beta` 逐项对表；另三族按文献只能作诊断（`\chi` 缺空间混合、闭合仅 2D/large-`N`、刚性无格点规范先例）——但须先看它给的是 `H^-` 的下界还是仅 `H^+\ge0`（后者对 `\Gamma_2` 无用），到件即判。**NT 侧**：B 判死后按裁定转 A，A 的第一条可核步骤已被 B 的失败定位为「`K_Q` 内的 trial state」（不是重跑 B）。

---

## §8 四族第一轮补审（第 398 轮 · 三件已落盘；`C2CHI` 仍待审）

### 8.1 `docs/C2CLOSE-1-CLOSED-SUBSECTOR.md`（IR-猎手，176 行 / 19,501 B）

| # | 查 | 判 | 依据 |
|---|---|---|---|
| 1 | §8.3 头 | **`[T]`** | `goal goal-77d839a8` + 轮次 + 状态 + 前置 + 撤回行齐 |
| 2 | 禁区 | **无重入**（`[C]` 一处提示） | `\chi\le1` 只作邻项的界、不作隙源，文件自述 ✓；但「值级下一轮」是 `\chi`-型输入 ⇒ 须写明「`\chi` 只能作筛选，不得单独闭合」（`CF430` 定理 4.2） |
| 3 | 四模型酸测 | **`[T]` 真做** | free 闭合但 `t_1=0` ⇒ 正确失败；M6 正确失败；2D 通过；单 plaquette `N/A`；正控通过 |
| 4 | 对象 | **有替换（本轮更正）** | §3.3 界 3.2 把 `W(C_6)` 关联（§3.2 自己说「不由 `q_{P_0}q_{P'}` 乘积决定」）换成了 `q_{P_0}q_{P'}` 的连通和 `\beta\chi_{12}\le\beta` ⇒ **`6\beta` 未证**；`[T]` 的只有逐项 `10\beta` |
| 5 | 方向 | **正确** | 「闭合 ⇒ 隙」被 free/M6 正确否证；不主张闭合给隙 |

**判**：`[T]` = SD 恒等式 / 长度分层 / `[NG]` 4D 有限 `N` 无有限值闭合 / 第一不闭合项 = `W(C_6)`；`[C]` = `6\beta` 零动量界、截断误差。**副线可用，但「压到 `<6\beta`」这一靶须先补 `6\beta` 本身，或改写成对 6-环关联的陈述。**

**第 406 轮更正（`V-FI-5`）**：上面「`[T]` 的只有逐项 `10\beta`」与「副线可用」**均作废**——`docs/C2CLOSE-3-SELFENERGY-ZERO.md` §1（`[T]`，整体色对称性）证明 `\mathcal N^a_l\equiv c_{\rm self}\equiv0`（全 `\beta`、全 `L`）⇒ `10\beta`、`6\beta` 与第 2 轮的 `3\beta` **全是给零的估值**，不是有效界；正确对象是 Fierz 收缩后的色单态**四点**自能 `\tilde{\mathcal N}=O(\beta^2)`，截断相对误差仍 `O(\beta)` ⇒ **副线判停（四点层结构障碍）**。

### 8.2 `docs/C2HESS-1-EFFECTIVE-CURVATURE.md`（C2-行列式，194 行 / 21,850 B）

| # | 查 | 判 | 依据 |
|---|---|---|---|
| 1 | §8.3 头 | **`[T]`** | `goal goal-77d839a8` + 轮次 + 状态 + 前置 + 更正行齐 |
| 2 | 禁区 | **无重入** | 不用矩/求和、FKG、HS、区域/单点 Poincaré、`e^{24\beta}`；密度界 `\mu(q_P<0)\le e^{-\beta}` 已按 `[C]` 用并指明其成立需 FKG 型邻域抑制（禁区）⇒ 不用；§1.3 明确**不**把 `W_2` 点态/a.e. 当输入 |
| 3 | 四模型酸测 | **`[T]` 真做** | free 失败、M6 失败、2D 通过（并注明 `Ric=2` 维数无关、非 4D 证据）、单 plaquette `N/A`、正控通过 |
| 4 | 对象 | **无替换** | 明确区分 4D 全链 Gibbs 的 BE 曲率 与 3D 时间片转移矩阵的 `W_2` 曲率；**逐点 `ess inf` vs 平均** 也已分开（引 `AUDIT-THREEFORM-r1` §14.2）——四件里唯一无对象问题的一件 |
| 5 | 方向 | **正确** | 曲率下界 ⇒ 质量**下**界（隙侧），是 C-2 方向，未误用于 (NT) |

**判**：`[T]` = 主结论（§3.3）**`\rho` 的 `\beta`-标度是 `O(1)`**（缺陷点 `\kappa\le2-\beta<0`；好集 `\kappa\ge2`；无 `e^{-\gamma_*\beta}`）；`[C]` = Hessian 度量 / 一步 RG 的标度论证、密度界；`[U]` = `(GLUE)`。**对攻坚决策的判决点：答 `O(1)` ⇒ 按已定规则只给 C-2 存在性（还需 `(GLUE)`）、给不出率。**

### 8.3 `docs/C2RIGID-1.md`（隙-变分，266 行 / 24,507 B）

| # | 查 | 判 | 依据 |
|---|---|---|---|
| 1 | §8.3 头 | **`[T]`** | `goal goal-77d839a8` + 轮次 + 状态 + 前置 + 撤回行齐 |
| 2 | 禁区 | **无重入** | 不用矩/求和、FKG、HS、区域/单点 Poincaré、`e^{24\beta}`、Polchinski、`W_2` 点态/a.e.；唯一外部工具 Birkhoff–Hilbert 桥（`NEWMECH-1` 定理 1.1 `[T]`），其输入类不在排除表内 |
| 3 | 四模型酸测 | **`[T]` 真做（两版分开）** | 表 A：`\lambda=1` 刚性在 free 上逐字成立 ⇒ **正确判「空句/判据失败」**；表 B：Birkhoff 定量版 free 失败 ✓、M6 `N/A`、2D `\Delta\le8\beta` 通过 ✓、单 plaquette `N/A`、4D 靶上定量死 |
| 4 | 对象 | **无替换** | 明确 `\lambda=1` 刚性 = `\nu(\{0\})=0` **≠** C-2（引 `AUDIT-C2-r33` §4-C1 的 `\nu^{(N)}` 反例）；`\Delta(p)=\Delta(K)`（权成对抵消）已证 |
| 5 | 方向 | **正确** | 不给假隙；全谱隙不是 C-2 充分形式（引 `CF12`/`CF13`、`ASSEMBLY` §5 F3） |

**判**：`[T]` = 零模方程 (2.1)/(2.2)/(2.3)、`\Delta(K)\le6\beta_tL^3` ⇒ `1-\lambda_2\ge2e^{-3\beta_tL^3}`、失效点锁定（`(SC)_\Delta` 的跨 site 抵消；`\beta_t=0` 时 `K_+` 秩 1 ⇒ 正性不能给单射）；**按 Chief 裁定判停、降为「诊断」**（与审计一致）。**本项目第一条「过酸测 ≠ 可用」记录**（表 B）。**更正登记（`[T]`）**：`-\log T=-\log M_f-\log K-\log M_f` **不是**算子恒等式（`FORK4-R112` §2，数值 `0.747404`）；正确为合同 `M_f^{-1}TM_f^{-1}=K` 与相似 `M_f^{1/2}KM_f^{1/2}=M_f^{-1/2}TM_f^{-1/2}`。**核查**：`ASSEMBLY-SIX-RING.md` 与 `position-current.html` 检索该式 **0 命中**（只有 `T=M_fKM_f` 出现，正确）⇒ 无需改任何文件，只登记。

### 8.4 `docs/C2CHI-*.md`

**仍待审**（glob 0，工具 OK；work `#W5` 进行中）。落盘后按 §5 的「先查」补审，追加本文件 §9+。

### 8.5 与攻坚决策的对账（一句话）

四类里目前**没有任何一类**给出「C-2 全 `\beta` 的 `L`-一致正隙」的 `[T]`：主线判决点答 `O(1)`（只到 C-2 存在性、且需 `(GLUE)`）、**副线判停（四点层：三点恒零、正确对象是四点 `O(\beta^2)`，见 §8.1 的 `V-FI-5`）**、`\chi` 只能作必要性检测、刚性判停 ⇒ **C-2 仍 `[U]`**。

---

## §9 旗舰级更正：`\chi_L\le1` 的**逐点**版不是 `[T]`（`V-FI-4`）

> 来源：`docs/C2CHI-406-CHI-MIXING-AND-ALPHA.md` §2.1–§2.2（`#W5`）。本审计**独立复核并确认**，并查明影响面（只登记，不改他人文件）。

### 9.1 命题（逐字）

- **`[T]`（恒等式）**：`\int_0^\infty\sum_{B}M_{A_0B}(\beta)\,d\beta=1`（`THEOREM-machine-closed.md` (2.3)）。
- **`[T]`（积分不等式）**：`M_{AB}\ge0`（Ginibre）⇒ `\int_0^\infty\chi_L\,d\beta=\int_0^\infty M_{A_0A_0}\,d\beta\le1`，且由 `M_{A_0B}>0`（`B\ne A_0`）**严格** `<1`（`CF79-SUMRULE-MISSTATED.md` §2）。
- **不是 `[T]`**：逐点 `\chi_L(\beta)\le1\ \forall\beta`。`THEOREM-machine-closed.md` L107–113 的最后一步是「`\int M_{A_0A_0}d\beta\le1` 且 `M_{A_0A_0}\ge0` ⇒ `M_{A_0A_0}(\beta)\le1`」——**非负函数积分 `\le1` 可以有任意窄的尖峰**，这一步无效（与 `WORK-B-sumrule-monotonicity.md` §A–D「求和型/积分型 → 逐点界必须插结构输入」同源）。
- **条件版 `(P)`**：`\chi_L(\beta)\le1\ \forall\beta` 需另加结构输入（`\chi` 关于 `\beta` 单调不增 `[U]` 且数值不支持；或非 Abel GKS `[U]`）⇒ 记 **`[C]`（数值支持）/ `[U]`（证明）**，不是 `[T]`。

### 9.2 命中清单（文件 / 行 / 原文 / 应改为 / 依据）

| # | 文件 | 行 | 原文（摘） | 应改为 | 依据 |
|---|---|---|---|---|---|
| 1 | `docs/THEOREM-machine-closed.md` | 107–109 | 「`M_{A_0A_0}=\chi_L\ge0`，故 `\chi_L(\beta)\le1`」（(4.1)） | 删该步；只留 `\int\chi_Ld\beta<1` | §9.1 |
| 2 | 同上 | 113 | boxed `\|\Gamma_L\|_{2\to2}=\chi_L\le1\ \forall L,\forall\beta` | 「`\int\chi_Ld\beta<1` `[T]`；`\chi_L(\beta)\le1$` 条件于 `(P)`」 | §9.1 |
| 3 | 同上 | 170 | 状态表「`\|\Gamma_L\|_{2\to2}\le1` \| `[T]`（条件于 Ginibre）」 | 加「+ 条件于 `(P)`」 | §9.1 |
| 4 | 同上 | 156/162/171 | 「`\int\chi d\beta=1` 是恒等式」 | 恒等式属于 `\sum_BM_{A_0B}`；`\int\chi_Ld\beta<1` | `CF79` §3 |
| 5 | 同上 | 160 | `\chi_L=-\frac1{L^4}\frac{d\langle Q\rangle}{d\beta}` | 符号应为 `+`（`=\sum_BM_{AB}`） | `CF58`/`CF79` §3 |
| 6 | 同上 | 128 | 「`\int_0^\infty\chi^{\rm clover}d\beta=1/6`」 | 写明恒等式对象是 `\sum_BM^{\rm clover}_{A_0B}`；数值核验只作 `[C]` | `CF79` §3 |
| 7 | `docs/CF79-SUMRULE-MISSTATED.md` | 21 | 「第 109/113 行：`\chi_L\le1$`。✓」 | 逐点版**不成立**；只 `\int<1` | `V-FI-4` |
| 8 | 同上 | 57/59/96 | 「由第 105 行直接得到」「定理仍是 `[T]`」「核心不等式不受影响」 | 同 #7：`[T]` 只在积分版 | `V-FI-4` |
| 9 | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` | 4 | 「全部条目 `[T]`…输入只有 C-1 与已闭合的求和规则」 | 加「求和规则的**逐点**版条件于 `(P)`」 | §9.1 |
| 10 | 同上 | 50–51 | 「输入 2：`\chi_L:=\|\Gamma_L\|_{2\to2}\le1` `[T]`」 | 拆为：`\int\chi_Ld\beta<1` `[T]`；逐点条件 | §9.1 |
| 11 | 同上 | 54 | 引理 2.1 链末「`\le\chi_L\le1`」 | 末项改条件 | §9.1 |
| 12 | 同上 | 58–59 / 62 | 推论 2.2（`\sum_tK_L(t)\le1`）/ 推论 2.3（`\sum_tK(t)\le1`） | 标「条件于 `(P)`」 | 依赖 #11 |
| 13 | 同上 | 68–70 / 72–74 / 76–77 | 定理 3.1（`K(t)\le1/(t+1)`）/ 3.2（`\sum_{E\le\varepsilon}w_n\le\varepsilon`）/ 3.3（`K(0)\le1`） | 标「条件于 `(P)`」 | 依赖 #12 |
| 14 | 同上 | 145 | 「求和规则（旗舰 `[T]`）的第一次直接数值审计通过」 | 该数值对象是 `\mathrm{Var}(\sum q_P)/N_P\le1`（**另一个量**），标 `[C]` | 对象不同 |
| 15 | `docs/position-current.html` | 188 | 链「`\chi_{\rm zm}\le S_k=M_{kk}\le\|\Gamma^{(k)}\|\le\chi_L^{({\rm all})}\le1`」标 `[T]` | 末项加「积分版 `[T]`；逐点条件 `(P)`」 | §9.1 |
| 16 | `docs/C2CLOSE-1-CLOSED-SUBSECTOR.md` | 79 | `6\beta` 用引理 2.1/推论 2.2 的 `[T]` | 已被 §8.1 判 `[C]`（对象替换）；此处再叠一条条件 | §8.1 + §9.1 |
| 17 | `docs/C3B-NT-TRIVIALITY-UPPER.md` | 265 | 「`\chi_L\le1`（机器闭合 `[T]`）是**上界**」 | 加「逐点条件 `(P)`」 | §9.1 |

**命中：6 个文件、17 处**（核心 4 文件 = `THEOREM` 6 + `CF79` 2 + `CF430` 6 + `position` 1；下游引用 2 = `C2CLOSE` 1 + `C3B-NT` 1）。其中「逐点 `\chi_L\le1`/`\|\Gamma_L\|\le1` 当 `[T]`」11 处、「`\int\chi d\beta=1`」型误述 5 处（`CF79` §3 已登记但未回改原文）、「条件性未标注」1 处（`CF430` L145 的数值对象不同）。

### 9.3 依赖面（C-2 / C-3b 的引理，只列不改）

| # | 引理 / 结论 | 位置 | 依赖 | 现判 | 应判 |
|---|---|---|---|---|---|
| 1 | `CF430` 引理 2.1（单取向块求和界） | L53–56 | 逐点 `\chi_L\le1` | `[T]` | 积分版 `[T]` + 逐点条件 |
| 2 | `CF430` 推论 2.2（`\sum_tK_L(t)\le1`） | L58–59 | #1 | `[T]` | 条件 |
| 3 | `CF430` 推论 2.3（`\sum_tK(t)\le1`，`L\to\infty`） | L61–62 | #2 + Fatou | `[T]` | 条件 |
| 4 | `CF430` 定理 3.1（`K(t)\le1/(t+1)`） | L68–70 | #3 | `[T]` | 条件 |
| 5 | `CF430` 定理 3.2（`\sum_{E\le\varepsilon}w_n\le\varepsilon`） | L72–74 | #3 | `[T]` | 条件 |
| 6 | `CF430` 定理 3.3（`K(0)\le1`） | L76–77 | `\chi_{\rm zm}\le\chi_L\le1` | `[T]` | 条件 |
| 7 | `THEOREM-machine-closed` (4.1)/boxed 定理 | L109/113 | L105 | `[T]`（条件于 Ginibre） | 积分版 `[T]` + `(P)` |
| 8 | `C2CLOSE-1` §3.3 的 `6\beta` | L74–79 | #1 | `[T]` | `[C]`（另加对象替换，见 §8.1） |
| 9 | `C3B-NT` §9 的 `K(0)\le1\Rightarrow\rho\ge\beta^4/1024` | §9 | 定理 3.3 | 「`[T]` 模 K–P」 | 条件（`(M3-up)` 本已 `[U]`，等级不变） |

**另有 3 处路线图/清单需加限定（非引理）**：`C2R-R1-RESOLVENT-SELF-CONSISTENCY.md` L175/L198（把 `K\le1/(t+1)`、`\sum K\le1`、`K(0)\le1` 当输入）、`C2R-3-THREE-NUMBER-CRITERION.md` §3.2（定理 3.2 作矩输入）、`C2R-R12-MIDWINDOW-SCOPING.md` L27/L60 与 `C2R-R6-GLUE-AND-WINDOW.md` L57/L58（把这两条列为「全 `\beta` `[T]`」）。

### 9.4 六环等级的判定（一句）

**不需要动六环等级。** 理由：C-2 行只引 `CF430` 定理 4.1 的**等价形式**，其证明只需 `K(0)<\infty` 的**有限性**（不需要 `\le1`）；C-1/C-3a/C-4 不用 `\chi`；C-3b 已 `[U]`（`(M3-up)` 多一个条件不改变等级）。**降级的是六环之外的两件资产**：① `THEOREM-machine-closed` 的 `\|\Gamma_L\|_{2\to2}\le1`（从 `[T]` 降为「积分版 `[T]` + 逐点条件于 `(P)`」）；② `CF430` §3 的全 `\beta` 衰减包（定理 3.1/3.2/3.3）。这两件目前都不在六环表的任何 cell 里出现（`grep` 核过）。

### 9.5 与 `C2CHI-406` 的关系

`C2CHI-406` §2.2 是本次更正的来源，其 `\alpha` 判定（§3）我逐条复核：`\alpha\ge0` 依赖 `K\le1/(t+1)` ⇒ 在审计口径下同为**条件**（文件 §3.2 已自述，我确认）；`\alpha>0\iff` 逐点 `\chi<\infty`（§3.3）是纯测度论 `[T]`，不依赖此条件；必要性方向的 `[T]` 反例（`\nu_*`：`m=0,\chi=1,\alpha=1`）成立 ⇒ `(B)` 只能作逆否（`\chi=\infty\Rightarrow m=0`），**只是无隙检测器**。⇒ C-2 行按 Chief 裁定记「**检测器（停）**」。
