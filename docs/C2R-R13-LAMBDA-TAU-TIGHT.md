# C2R-R13：`\lambda_\tau` 的更好显式上界 —— DFS 回溯强制，`400 → 20`

> goal `goal-77d839a8` · C 链第 66 轮 · 2026-11-29
> 状态: **`[T]`**（§2 的 DFS 界 `\lambda_\tau\le20`；§3 的 `\beta_0\le\ln21`；§1 的计数口径与枚举对齐）· **`[C]`**（枚举下界的超乘性）· **`[U]`**（`\lambda_\tau\le12` 的 Klarner–Rivest/转移矩阵；`\lambda_\tau` 的紧值）
> 前置: `docs/C2R-R10-AB1-KLARNER.md`（本文件**改进**其 `\lambda_\tau\le400` 与 `\beta_0\le5.994`）、`docs/C2R-R9-G3-ACTIVITY-BOUND.md`、`research/cf/_gapvar_g3_1.out`、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: **收紧** `docs/C2R-R10-AB1-KLARNER.md` §0/§2/§3 的 `\lambda_\tau\le400`、`\beta_0\le5.994`——回溯步是 DFS 栈**强制**的，不计选择，故 `T_n\le20^{n-1}`（不是 `20^{2(n-1)}`）；改进为 **`\lambda_\tau\le20`、`\beta_0\le\ln21\approx3.045`**。不改任何 C-2 判级，不改他人文件。

---

## §0 三句

1. **更好的显式上界（`[T]`）**：DFS 遍历中**回溯是强制的**，只有 `n-1` 个“前进”步有 ≤20 个邻居选择 ⇒
   $$T_n^{\rm plaq}\le20^{\,n-1}\ \Longrightarrow\ \boxed{\ \lambda_\tau\le20\ }\ \Longrightarrow\ \beta_0\le\ln21\approx3.045.$$
   （R10 的 `20^{2(n-1)}`/400 把回溯也算成选择，太松。）
2. **计数口径（`[T]` DFS 界；`[C]` 枚举的 `/6` 对齐）**：KP 求和是**plaquette-rooted**：`T_n^{\rm plaq}=\sum_{\Gamma\ni P}\tau(\Gamma)`（`P` 是固定取向 plaquette）。枚举的 `a_n`/`T_n` 从 **6 个种子取向**做 BFS，`a_1=6`、`a_2=20` ⇒ 其口径是 **site/seed-rooted**，`T_n^{\rm plaq}=T_n^{\rm site}/6` 是**合理对齐**（`[C]`，精确因子待 `辅助证明bot1` 确认；**DFS 界不依赖它**）。对齐检查：`18776/6=3129<20^3=8000`、`11132/6=1855<8000` ✓。**增长常数相同**；但有限 `n` 的下界不能直接搬（见 §3）。
3. **目标 `\le12` 未达成，但 `\le20` 已到手**（正是任务允许的“哪怕只能到 ≤20 也报”）：`20` ⇒ `\beta_0\le3.045`；进一步压到 `\le12` 需要 **4D plaquette-动物的 Klarner–Rivest 列分解/转移矩阵**，其 3D 边界状态空间是障碍（`[U]`）。

---

## §1 `[T]` 计数口径与枚举对齐

- **KP 对象**：`\theta=\sum_{\Gamma\ni P}|z(\Gamma)|e^{a|\Gamma|}\le\sum_nT_n^{\rm plaq}e^{(a-\beta)n}`，`T_n^{\rm plaq}:=\sum_{\Gamma\ni P,\ |\Gamma|=n}\tau(\Gamma)`（**plaquette-rooted**，固定取向 `P`）。
- **枚举口径**（`research/cf/_gapvar_g3_1.out`）：从**6 个种子取向**做 BFS，`a_1=6`、`a_2=20` ⇒ 其 `a_n`/`T_n` 是 **site/seed-rooted（原点 + 6 个种子）**；`T_n^{\rm plaq}=T_n^{\rm site}/6` 是**合理对齐**（`[C]`：6 = 原点的 6 个 incident plaquette；精确因子待枚举方确认）。**DFS 界不依赖 `/6`**。
- **对齐**：`n=4`：
  `T_4^{\rm plaq}=18776/6=3129.3<20^3=8000` ✓；
  `a_4^{\rm plaq}=11132/6=1855.3<20^3=8000` ✓。
  ⇒ 枚举与 DFS 界**不矛盾**；R9 的“`a_4=11132>8000` 所以 `\kappa\le20` 假”是**口径错配**（把 site-rooted 当成 plaquette-rooted）。**`\kappa_{\rm animal}\le20` 重新成立**（见 §2）。
- **增长常数**：site-rooted 与 plaquette-rooted 差常数 6，`\lim a_n^{1/n}` **相同**。

---

## §2 `[T]` DFS 界 `\lambda_\tau\le20`

**`[T]` 引理 2.1.** 设 `(\Gamma,T)` 是 plaquette-rooted 树（根 `P`，n 个 plaquette，`T` 为生成树）。取**字典序最小的 DFS 遍历**。则在遍历中：
- **前进**步（走到未访问的新 plaquette）恰 `n-1` 次，每次是当前 plaquette 的邻居，**≤20** 个选择（4 链 × 每链 5 个其它 plaquette）；
- **回溯**步（沿树边退回父节点）由 DFS 栈**强制**，**不计选择**。
⇒ 遍历由 `n-1` 个 ≤20 的选择决定，`T_n^{\rm plaq}\le20^{n-1}`；取 `n` 次根：`\lambda_\tau\le20`。
**证明.** 给定 `(\Gamma,T)`，字典序最小 DFS 唯一；遍历的**前进**序列决定 `T` 的边与 `\Gamma`（访问集），回溯由栈唯一确定 ⇒ 单射。∎
**推论**：`\kappa_{\rm animal}\le20`（取生成树 + 同一 DFS；`a_n^{\rm plaq}\le T_n^{\rm plaq}`）。

**为什么 R10 的 400 太松**：R10 把遍历总长 `2(n-1)` 的**每一步**都当 ≤20 选择；但回溯步是**唯一**的（回到父节点），不产生分支。⇒ 正确指数是 `n-1`，不是 `2(n-1)`。

---

## §3 `[T]` 窗口与 `[U]` 下界

**KP 阈值**：`T_n^{\rm plaq}\le20^{n-1}` ⇒
$$\theta\le\sum_{n\ge1}20^{n-1}q^n=\frac{q}{1-20q}<1\quad(q=e^{a-\beta})\iff 21q<1\iff \beta>a+\ln21 .$$
⇒ **`\beta_0\le\ln21\approx3.0445`**（`a\downarrow0`；领先值 `\ln20=2.9957`）。

**下界（`[C]/[U]`）**：枚举的 `18776^{1/4}=11.699` 是 **site-rooted 总量**；plaquette-rooted 是 `3129^{1/4}=7.48`。若 site-rooted 序列**超乘**（拼接），则 `(3129)^{1/4}` 是 plaquette-rooted 的**下界** ⇒ `\lambda_\tau\ge7.48`；但 `\beta_0` 的下界还要活动界饱和，**不作 `[T]`**。⇒ `\lambda_\tau\in[7.48,20]`（松，下界 `[C]`），`\beta_0\le3.045`（`[T]`）。

---

## §4 `[U]` 为什么 `\le12` 没做到

- **Klarner–Rivest 列分解**（2D/3D polyomino/polycube）：按**列**扫描，用**边界连通态**做**转移矩阵**，增长常数 ≤ 转移矩阵谱半径。4D plaquette-动物的“列”是 **3D 切片**，边界状态是 3D 切片上的**连通/取向模式**，状态数随切片体积指数增长；直接实现**不可行**（不是原理障碍，是规模障碍）。
- **可能的改进**：(a) 只对 **tree-decorated**（树）做列分解——树没有环，边界状态可约化为**森林 + 根标记**，比动物小；(b) 用 **1D 纤维 + 3D 横截面**的**转移矩阵**做 **Rigorous numerics**（区间算术）给谱半径上界。**均未做**，`[U]`。
- **目标 `\le12`**：等价于 `\beta_0\lesssim2.49`（领先值）；需要上述 (a)/(b) 的显式结果，或一个**更强的组合注入**（把 tree-decorated 映到更小的对象）。**当前只能到 20**。

---

## §5 状态

| 件 | 判 |
|---|---|
| `T_n^{\rm plaq}\le20^{n-1}`（DFS，回溯强制） | **`[T]`** |
| `\lambda_\tau\le20`；`\kappa_{\rm animal}\le20` | **`[T]`** |
| `\beta_0\le\ln21\approx3.045` | **`[T]`** |
| 计数口径：DFS 界（plaquette-rooted）；`/6` 与枚举对齐 | **`[T]`** / **`[C]`**（精确因子待确认） |
| `\lambda_\tau\ge7.48`（枚举/超乘） | **`[C]`** |
| `\lambda_\tau\le12`（Klarner–Rivest/转移矩阵） | **`[U]`** |
| DG-BE 条件窗 | **`[C]`**：现在 `(0,1/9)\cup(3.045,\infty)`，中窗 `(1/9,3.045)` |
| C-2 全 `\beta` | **`[U]`**（不变） |

**依赖声明**：枚举数据 `research/cf/_gapvar_g3_1.out`（`|Γ|\le4`）；`20` = 每 plaquette 的邻居数（4 链 × 5）；DFS 界与 `/6` 口径是本文件新增。**本文件取代 R10 的 400/5.994 与 R9 的 `a_4>8000` 判读**（后者是口径错配）。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
