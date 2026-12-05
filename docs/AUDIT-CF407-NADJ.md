# AUDIT · `CF407` 的 `N_adj`：15 → 18，Dobrushin 窗 `2/15 → 1/9`

> goal `goal-77d839a8` · 第 397 轮（C 链第 66 轮，position 序列 `r397`）· 2026-11-29
> 状态: **`[T]`**（邻链计数 + 修正式 + 修正阈值 `\beta<1/9`）· **`[C]`**（精确数值 `\beta_D=0.111131`）
> 前置: `docs/CF407-DOBRUSHIN-2-15.md`、`docs/CF415-BE-THEOREM.md`、`docs/CF408-SHARP-BETA-D.md`、`docs/REFS-C2-1970-2026.md` §5 裁定 2、`docs/AUDIT-C3B-INTERFACE.md` §15（`V-C3B-16`）
> 若本文件推翻了某结论：**撤回** `docs/CF407-DOBRUSHIN-2-15.md` §1/§2/§4/§5/§7 的 `N_{\rm adj}=15` 及由它推出的「`\beta<2/15`」——正确为 `N_{\rm adj}=18`、`\beta<1/9`。**不改 `CF407` 正文**（`CLAUDE.md` §6.1.2）；同一结论已由 `docs/AUDIT-C3B-INTERFACE.md` §15（`V-C3B-16`）登记，本文件是**第二条独立路**（组合证明 + 可复跑脚本 + 精确数值），不重复、不竞争权威。

---

## §0 结论（一行）

`N_{\rm adj}=18`（`CF407` 在每个横方向少算 1 条）⇒ `c(\beta)\le18\sqrt{H_{\max}/2}\le9\beta` ⇒ **`[T]` 窗从 `\beta<2/15=0.13333` 收到 `\beta<1/9=0.111111`**；精确数值 **`\beta_D=0.111131`**。按 `\beta_W=4\beta_{SZZ}`（`REFS-C2C3B.md` §2 裁定 1），`1/9` 是 SZZ 窗 `1/12` 的 **`4/3\approx1.333\times`**（原 `1.60\times` 作废）。`CF415` 的 `\beta<1/12` **不受影响**。

---

## §1 工具状态（`AGENTS.md` §1 四项，缺一不可）

| # | 工具 | 实际调用 / 检索式 | 命中 | 判定 |
|---|---|---|---|---|
| 1 | `grep` | `2/15\|0.13333\|0.13343\|N_?adj`，路径 `docs/` | **302**（前 250 条显示，余落溢出文件） | OK |
| 2 | `grep` | `CF407\|2/15\|N_adj\|Dobrushin`，路径 `docs/INDEX-CANONICAL.md` | **0** | OK（撤回台账**无** `CF407` 条目 ⇒ 本更正属新增登记，不是撤销旧条目） |
| 3 | `read` | `CF407-DOBRUSHIN-2-15.md`（150 行全读）、`CF408-SHARP-BETA-D.md`（118 行全读）、`CF415-BE-THEOREM.md`（132 行全读） | — | OK |
| 4 | `read` | `REFS-C2-1970-2026.md` §5 裁定 2（`grep` 命中 34 行，逐行读） | 34 | OK |
| 5 | `pwsh` | `tools/mem_guard.ps1 -Script research/cf/_nadj18.py -MaxMB 512 -TimeoutSec 150` | exit 0，`peak=90MB`，`4.5 s`，`verdict=OK` | OK |
| 6 | `glob` | `docs/CF41*.md`（定位 `CF415`） | 10 | OK |
| 7 | 派工 | `辅助证明bot1`（`#W3`）第三路执行 `research/cf/_nadj18.py` | 六量**逐字一致** | OK |

**`TOOL-FAIL`：0。** 未发生 `ENOENT` / `ripgrep provider failure` / 超时。

---

## §2 待核命题（逐字）

**`CF407` §1（L27）逐字：**「`d_s=3$` ⇒ `2(d_s-1)=6$` 个 plaquette ⇒ `|A|\le6\beta$`；**精确邻数** `N_{\rm adj}=15$`（每 `\nu$` 5 个、`\nu$` 有 3 个）。」

**推导链（`CF407` §2/§4）：** `c(\beta)\le15\sqrt{H_{\max}/2}`；小 `\kappa` 时 `H\approx\delta^2/8`、`\delta=|\Delta A|\le2\beta` ⇒ `\sqrt{H/2}=\beta/2` ⇒ `c\approx7.5\beta` ⇒ `\beta_D=2/15`。

**`REFS-C2-1970-2026.md` §5 裁定 2 的主张：** 含 `e` 的 plaquette 6 个；与 `e` 共 plaquette 的**不同**邻链 **18** 条；每条恰好共 1 个 plaquette ⇒ `CF407` 的 15 少算 3 条，同一步骤给 `\beta<1/9`。

---

## §3 独立组合证明（不依赖任何脚本、不依赖文献官枚举）

**设定。** 4D 超立方格点（环面 `L\ge3`，使 `e` 的 6 个 plaquette 互不缠绕）。固定链 `e=e_\mu(x)`。

**引理 3.1（6 个 plaquette）。** 含 `e` 的 plaquette 由「另一方向 `\nu\ne\mu`」与「`e` 是底边还是顶边」唯一确定 ⇒ `2(d-1)=6`。∎

**引理 3.2（18 条，互不相同）。** 对每个 `\nu\ne\mu` 记两张：`P_\nu^+=\{e_\mu(x),e_\nu(x),e_\mu(x+\hat\nu),e_\nu(x+\hat\mu)\}`、`P_\nu^-=\{e_\mu(x-\hat\nu),e_\nu(x-\hat\nu),e_\mu(x),e_\nu(x-\hat\nu+\hat\mu)\}`。各去掉 `e` 后 3 条，合计 `6\times3=18` 条候选。**互不相同：**

- 同 `\nu` 内：4 条 `\nu`-向链落在互不相同的位点 `x,\ x+\hat\mu,\ x-\hat\nu,\ x-\hat\nu+\hat\mu`；2 条 `\mu`-向链在 `x\pm\hat\nu`，且都不是 `e`。⇒ 6 条全异。
- 不同 `\nu\ne\nu'` 间：`\nu`-向链与 `\nu'`-向链方向不同 ⇒ 必异；`\mu`-向的 `e_\mu(x+\hat\nu),e_\mu(x-\hat\nu)` 与 `e_\mu(x+\hat\nu'),e_\mu(x-\hat\nu')` 之间的重合需要 `\hat\nu=\pm\hat\nu'`，在正交方向集中只有 `\nu=\nu'` 才可能；且均 `\ne e_\mu(x)`。⇒ 18 条全异。∎

**引理 3.3（每条恰共 1 个 plaquette ⇒ `|\Delta A|\le2\beta` 统一成立）。** 设 `\ell'\ne e` 与 `e` 同属两张不同 plaquette `P_1,P_2`。两条链在 `P_i` 中或相邻（共顶点）或对边（平行平移）。若 `P_1\ne P_2` 都含 `(e,\ell')`，则由 `(e,\ell')` 的相邻/对边关系唯一确定平面与底点 ⇒ `P_1=P_2`，矛盾。⇒ 18 条中每条恰与 `e` 共 1 个 plaquette。于是改变 `U_e` 只改变该单张 plaquette 的 `m_P`，`|\Delta A_{\ell'}|=\beta|\Delta m_P|\le2\beta`（`S^3` 单位向量最大弦 `=2`）。∎

**`15` 的来源诊断（最可能）。** `15=3\times5`：把同一方向对 `(\mu,\nu)` 的 `P_\nu^+` 与 `P_\nu^-` 误当作「除 `e` 之外还共享一条链」，于是每个 `\nu` 少记 1 条。引理 3.2 的同-`\nu` 一节（以及脚本的 `assert not (o1 & o2)`）否证这一点：两张只共享 `e`。**未找到任何去重/等价类/「只数不同平面」的合法约定能给出 15**——15 不是另一种计数口径，是少算。

---

## §4 独立枚举（可复跑；`research/cf/_nadj18.py`）

**实现：** 自建 `3^4` 环面的链表与 plaquette 表（不用文献官脚本；`§7.7` 维度闸门：`n_{\rm links}=4L^4=324`、`n_{\rm plaq}=6L^4=486`、每链 6 张，全部 `assert`；`§7.1` `EST PEAK=0.0004 GB`）。输出（节选，逐字）：

```
plaquettes containing e = 6
DISTINCT neighbour links sharing a plaquette with e = 18
multiplicity histogram (plaquettes shared with e) = {1: 18}
neighbours by direction = {0: 6, 1: 4, 2: 4, 3: 4}   (dir 0 = parallel to e)
=> N_adj = 18   (CF407 writes 15, residual 3)
nu=1: forward 3 + backward 3 = 6, no overlap
nu=2: forward 3 + backward 3 = 6, no overlap
nu=3: forward 3 + backward 3 = 6, no overlap
```

**三条独立一致：**（i）本文件的组合证明；（ii）`REFS-C2-1970-2026.md` §5 的 `L=4` 枚举（残差 3，作者不同、脚本不同）；（iii）`CF415-BE-THEOREM.md` §2 步 2 **同几何已用 18**（「交叉项：`l\ne l'` 同属一 plaquette 才有 ⇒ 每链至多 `18` 个」，并据此给 `\mathrm{Hess}V\succeq-24\beta g=(6+18)\beta`）——即仓库内另一条路线早已隐含 18。（C1/Zenodo 的 `6(d-1)=18` 只是第四份旁证，其自评 `[C]`，不作依据。）

**§4bis 第三路执行确认（`辅助证明bot1`，`#W3`）与两条 flag 的裁定**

第三路（另一 Bot、另一进程、同一脚本）逐字复现：`N_adj=18`、`{1:18}`、`{0:6,1:4,2:4,3:4}`、`beta_D(15)=0.133367`、`beta_D(18)=0.111131`、`c18(1/9)=0.999829`、`max[lnZ−k²/8]=5.530e-16`、`max_{k≥0.05}A''=0.249922`；`verdict=OK`、`peak=93MB`、`5.4 s`、残差 0、`TOOL-FAIL` 0。它还报了三条恒等式自检（`18=6+3×[3+3]`、`Σk·n_k=18`、324 条链每链 6 张）全过。**六量与三路一致 ⇒ 计数裁定不变。**

它提的两条 flag，逐条裁定：

1. **`§7.7` 维度闸门（不是违例）。** 脚本是 **4D 超立方格点的几何枚举**，对象是 Dobrushin 系数所在的**四维 Gibbs 测度**的链-面关联表——不是 `(3+1)` 转移矩阵，也不构造 `M_f`。故 `len(plaq)=6L^4=486` 正是**全时空**（含时间 plaquette）的正确计数；`§7.7` 的「`len(plaq)=6L^4` ⇒ 拒绝」针对的是**转移矩阵**构造（会误把时间面并入 `M_f`），对本脚本不适用。脚本首行已打印该定位，`len(tp)` 一行按原意不出现。
2. **端点舍入不是违例。** `max[m(k)−k/4]=+1.661e-11`、`max m(k)/k=0.250001`（`c_{18}(1/9)<1` 也依赖这个端点）都出现在 `k\to0`：解析上 `m(\kappa)=\kappa/4-\kappa^3/96+O(\kappa^5)`、`m(\kappa)/\kappa=1/4-\kappa^2/96+O(\kappa^4)`，故 `\kappa>0` 严格 `<1/4`，等号只在 `\kappa=0` 极限取到；`+1.7e-11`/`+1e-6` 是 `i_0/i_1` 在 `\kappa\lesssim10^{-3}` 的相对舍入。**裁定：非违例；严格陈述是「`\mathrm{Cov}_A\preceq\frac14I`，端点等号」，数值列只作旁证。** 并且——**本审计的裁定不依赖这条辅助引理的证法**：`15\to18` 的替换对「数值 `H_{\max}`」与「闭式 `9\beta`」两条版本**同等适用**，`2/15\to1/9` 的比值恒为 `15/18`。

---

## §5 重走推导（原式 / 修正式 / 修正阈值）

**§5.1 原式（`CF407`）。** `c(\beta)\le15\sqrt{H_{\max}/2}`，`H_{\max}=\max_{|A|\le6\beta,|A-B|\le2\beta}H`。

**§5.2 修正式。**
$$\boxed{\ c(\beta)\ \le\ 18\,\sqrt{H_{\max}/2}\ }\qquad\Longrightarrow\qquad c(\beta)\le 9\beta$$

**严格步（`[T]`）：** `H` 是 `\psi(A)=\ln Z(|A|)` 的 Bregman 散度，`H=\int_0^1(1-t)\,\delta^{\!\top}\mathrm{Cov}_{A+t\delta}\,\delta\,dt`；vMF 的协方差两项为 `m(\kappa)/\kappa`（横）与 `A''(\kappa)=m'(\kappa)`（纵），可核（脚本 §C；端点舍入见 §4bis-2）`\le1/4`（`\kappa\to0` 极限恰 `1/4`）⇒ `\mathrm{Cov}\preceq\frac14 I` ⇒ `H\le\delta^2/8\le\beta^2/2` ⇒ `\sqrt{H/2}\le\beta/2` ⇒ `c\le9\beta`。数值上 `H_{\max}` 在 `|A|\to0` 处取得、等于 `\ln Z(2\beta)`（`\arg\max` 落在 `r=0` 的平台上，值一致到 8 位）。

**§5.3 精确数值（`[C]`；`Z=2I_1/\kappa`、`m=I_0/I_1-2/\kappa` 的精确 vMF，`801^2` 网格 + 二分）**

| `\beta` | `c=15\sqrt{H_{\max}/2}` | `c=18\sqrt{H_{\max}/2}` | `CF407` §3 的 15-表 |
|---|---|---|---|
| 0.02 | 0.15000 | 0.18000 | 0.15000 ✓ |
| 0.05 | 0.37499 | 0.44998 | 0.37496 ✓ |
| 0.10 | 0.74990 | 0.89988 | 0.74969 ✓ |
| 0.13 | 0.97477 | 1.16973 | 0.97460 ✓ |
| 0.15 | 1.12465 | 1.34958 | 1.12395 ✓ |

**自检：** 15-列把 `CF407` §3 复现到 4 位（最大相对差 `6.2\times10^{-4}`，在 `\beta=0.15`）⇒ 同一算式上换 18 是合法替换。

$$\boxed{\ \textbf{[C] ⇒ }\beta_D^{(15)}=0.133367\ (\text{原文 }0.13343),\qquad \beta_D^{(18)}=\mathbf{0.111131}\ (\text{对照 }1/9=0.111111)\ }$$

**`\beta=1/9` 处：** `c_{18}=0.999829<1` ⇒ 严格窗 `\beta<1/9` 不是边界伪影。

**§5.4 Fisher 因子的笔误（`CF407` §4）。** 原文「`\mathrm{Var}_{\rm Haar}(u_0)=1/4` ⇒ Fisher 信息 `=4` ⇒ `H\approx\frac12\delta^2\cdot4\cdot\frac14=\frac{\delta^2}{8}`」——中间的 `4` 使该式实际给 `\delta^2/2`。**正确写法：** 指数族的 Fisher 信息矩阵就是 `\mathrm{Cov}_A(u)`，`A=0` 时为 `\frac14 I`；`H\approx\frac12\delta^{\!\top}\mathrm{Cov}\,\delta=\frac{\delta^2}{8}`。**终值 `\delta^2/8` 不变 ⇒ 阈值不变**（`V-C3B-16-a` 已登记，本文件独立复核同意）。

---

## §6 除 `15\to18` 外还有没有别的因子问题（逐项核）

| # | 可能的因子 | 核对 | 判 |
|---|---|---|---|
| 1 | `\beta` 归一化（Wilson `\exp(\frac{\beta}{2}\mathrm{Re\,tr})`） | `\frac12\mathrm{Re\,tr}(UM)=\langle u,m\rangle`（`u,m` 单位四元数）⇒ 指数恰为 `u\cdot A`，`A=\beta\sum_P m_P` | 无额外因子 ✓ |
| 2 | `\|A\|\le6\beta` | 6 张 plaquette × `\|m_P\|=1` | ✓ |
| 3 | `\|\Delta A\|\le2\beta` | 引理 3.3（每条恰 1 张）+ `\|\Delta m\|\le2` | ✓（C1 的 `2/9` 恰因取 `\|\Delta m\|\le1` 而乐观一倍，见 §15 ①-3） |
| 4 | Pinsker `\mathrm{TV}\le\sqrt{H/2}` | 标准 `[T]` | ✓ |
| 5 | `SU(2)` 的 `N=2` 因子 | 已由 `\frac12\mathrm{Re\,tr}` 吸收（若改用 `\mathrm{Re\,tr}`，`\|A\|\le12\beta`、`\|\Delta A\|\le4\beta`，窗会翻倍——`CF407` 用的是一致约定，无此错） | 无 ✓ |
| 6 | `H_{\max}` 的定义域 | `|A|\le6\beta`、`|B|\le6\beta`、`|A-B|\le2\beta`，紧集上取到；数值 `\arg\max` 在 `|A|=0`、`|B|=2\beta`（域内） | ✓ |
| 7 | Dobrushin 行和 | `c=\sup_e\sum_{\ell'\ne e}\sup_{\rm bc\sim bc'}\mathrm{TV}`，18 项同界 | ✓ |

**⇒ 唯一错误是 `N_{\rm adj}`；没有第二个隐藏因子。**

---

## §7 `CF415` 与其余环是否受影响

- **`CF415-BE-THEOREM.md`（`\beta<1/12`）不受影响。** 它的链是 `\mathrm{Hess}V`：对角 `6\beta` + 18 个交叉项 `\beta` ⇒ Gershgorin `-24\beta g`，**本来就用 18**。改成 15 反而会给 `-21\beta`（`\beta<2/21`），与它现在的 `1/12` 冲突 ⇒ `CF415` 反而是 18 的仓库内旁证。`1/12<1/9`，故 Dobrushin 仍是最优强耦合窗，等级 `[T]` 与常数都不变。
- **C-1 / C-3a / C-4a-i / C-4a-ii / C-4b 不受影响**（不引用 `N_{\rm adj}`）。
- **C-3b 不受影响**（`\gamma^*=3\pi^2/11`、`q=51/121`、`\beta(a)` 与邻链数无关）；只影响 `(M3)` 的强耦合锚半径上端（`2/15\to1/9`，见 §8 第 14 行）。
- **六环等级不变：** C-2 仍 `[U]`（全 `\beta`），部分 `[T]` 改为 `\beta<1/9`（Dobrushin）与 `\beta<1/12`（LSI）。

---

## §8 影响面（**登记 only；本文件不改任何他人文件**）

| # | 文件（全称） | 现文 | 应改为 |
|---|---|---|---|
| 1 | `docs/CF407-DOBRUSHIN-2-15.md` §1 L27 | `N_{\rm adj}=15`（每 `\nu` 5） | `18`（每 `\nu` 6） |
| 2 | 同上 §2 boxed | `c\le15\sqrt{H_{\max}/2}` | `18\sqrt{H_{\max}/2}` |
| 3 | 同上 §3 / §8③ | `\beta_D=0.13343` | `0.111131` |
| 4 | 同上 §4 | `c\approx7.5\beta`、`\beta_D=2/15`；Fisher`=4` | `9\beta`、`1/9`；Fisher`=\mathrm{Cov}=1/4` |
| 5 | 同上 §5/§7/§10/标题 | `\beta<2/15`；`c\to15`；「比 SZZ `1/48` 大 `6.4\times`」 | `\beta<1/9`；`c\to18`；`4/3\times`（`\beta_W` 口径，见 #11） |
| 6 | `docs/CF408-SHARP-BETA-D.md` §2/§3/§4 | `c=15\sup\mathrm{TV}`、`0.155`、`\pi/20`、`7.44\times` | `18\sup\mathrm{TV}`、`\approx0.129`（按 `15/18` 等比）、`\pi/24=0.13090`、按 `\beta_W` 口径 `\approx1.55\times`（`0.155/(1/48)=7.44` 属**同一跨规范错误类**，应 `\div4`） |
| 7 | `docs/CF415-BE-THEOREM.md` §4 表 | Dobrushin `2/15=0.1333`、`6.40` | `1/9=0.1111`、`4/3`；BE 行 `1/12`、`1.00` 不变 |
| 8 | `docs/CF426-TOTAL-ACCOUNT.md` §1 L14/L68/L79 | `\beta<2/15`、`m\ge c_0(1-7.5\beta)`、`6.4\times` | `\beta<1/9`、`c_0(1-9\beta)`、`4/3\times` |
| 9 | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1 L21、§79 注 3.4 | 「此前只对 `\beta<2/15`」「第一次在 `\beta>2/15`」 | `\beta<1/9`；`\beta>1/9` |
| 10 | `docs/CF412-CORRECT-TARGET.md` L55 | `\beta` 范围「从 `<2/15` 扩到全部」、`c_0(1-7.5\beta)` | 从 `<1/9`；`c_0(1-9\beta)` |
| 11 | `docs/CF417-REMAINING.md` L14 | `\beta<2/15`、`c_0(1-7.5\beta)` | `\beta<1/9`、`c_0(1-9\beta)` |
| 12 | `docs/C2R-R2-TAIL-STURM-BRIDGE.md` L128/L140；`docs/C2R-5-INPUT-SPEC.md` L71；`docs/C2R-12-W2-COUPLING.md` §2.4/L61/L63/L114 | 已知窗 `2/15`、`c_0(1-7.5\beta)`、「不产生新 `\beta`-窗口」 | `1/9`、`c_0(1-9\beta)`；「无新窗」结论不变（窗更小 ⇒ 更强） |
| 13 | `docs/C2R-R6-GLUE-AND-WINDOW.md` L14/L45/L49/L53/L61/L83 | 中间窗 `[2/15,\beta_0)` | `[1/9,\beta_0)`；「无 `[T]` 覆盖」结论**加强**（空窗更大） |
| 14 | `docs/C3B-NT-TRIVIALITY-UPPER.md` §3.1/§4.2/§7；`docs/C3B-GAMMA24-LEDGER.md` L16；`docs/GAMMA-1-EXPLICIT-GAMMA-AND-UNIQUE-WINDOW.md` L178 | 强耦合锚 `\beta<2/15`、「锚半径 `\lesssim0.13`」 | `\beta<1/9`、`\lesssim0.111`；`(M2c')` 风险加剧（`0.2575` 的单圈步长 vs 更小锚半径），结论（风险存在）不变 |
| 15 | `docs/AUDIT-C2-r33.md` L230；`docs/AUDIT-THREEFORM-r1.md` L177；`docs/AUDIT-C3B-GAMMA-r33.md` L145；`docs/AUDIT-NEWMECH-ACID-TEST.md` L405/L459 | 审计内部引用的 `2/15`、`1.6000` 表、「`0.09<2/15`」 | `1/9`；`4/3`；`0.09<1/9` **仍成立**（结论不变） |
| 16 | `docs/REFS-C2-1970-2026.md` §5 裁定 2 | 「疑为低估，待链装师复核」 | **结案：18 成立**（本文件 §3/§4），`2/15` 判高估 |
| 17 | `docs/position-r331.html` … `position-r396.html`（历史快照） | 含 `2/15` | **不改**（历史）；`position-r397.html`=`position-current.html` 已含更正（`V-C3B-16`） |
| 18 | `docs/ASSEMBLY-SIX-RING.md` §1/§4 | — | **已由 `V-C3B-16` 改**（`1/9`、`4/3\times`）；本轮只加指针（见文末登记） |

**`INDEX-CANONICAL.md` §3 撤回台账：** 检索 `CF407|2/15|N_adj|Dobrushin` 命中 **0** ⇒ 台账无该条；本更正不是撤销旧条目，是收紧区间，故不新增撤回项（也无需引用旧条目）。

---

## §9 判定与登记

1. **裁定：文献官正确，`CF407` 的 `N_{\rm adj}=15` 少算 3 条。** 组合证明（§3）+ 独立枚举（§4）+ 精确数值复现（§5.3）三路一致；`15` 无任何合法计数口径可支撑（§3 末）。
2. **修正阈值：`[T]` `\beta<1/9`；`[C]` `\beta_D=0.111131`。** 倍数（`\beta_W=4\beta_{SZZ}`）`4/3\times`，不留 `1.60\times` 版本。
3. **登记方式：** 已在册（同日、`V-C3B-16`）——`docs/AUDIT-C3B-INTERFACE.md` §15、`docs/ASSEMBLY-SIX-RING.md` §1/§4、`docs/FORK-COORDINATION.md` 追加、`position-r397.html`。本文件**新增**：独立组合证明、可复跑脚本、精确 `\beta_D`（原文只有 `0.13343\times15/18` 的等比缩放）、`CF408` 的 `7.44\times` 跨规范错误、`CF415` §4 表与 `CF430` 注 3.4 等 §8 的 18 行清单。
4. **未改他人文件**（`CF407`/`CF408`/`CF415`/`CF426`/`CF430`/`C2R-*`/`C3B-*` 正文一律未动）；`ASSEMBLY` 只加指针；六环等级不变。

---

## §10 复跑

```powershell
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/cf/_nadj18.py -MaxMB 512 -TimeoutSec 150
```

预期：`N_adj = 18`、`{1: 18}`、`{0:6,1:4,2:4,3:4}`、`beta_D(15)=0.1334`、`beta_D(18)=0.111131`、`c18(1/9)=0.999829`、`max[lnZ-k^2/8]<=6e-16`、`verdict=OK`（`<5 s`、`<100 MB`）。
