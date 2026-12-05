# NEWMECH-10 · `(RES)` 的精确形式：截断阶随 `t` 增长，与由此得到的窗口锁定

> goal `goal-77d839a8` · 第 28 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变）。本文件：① 把 `(RES)` 写成**精确形式**（截断阶 `N=N(t)`、误差的 `t`-依赖、第一条可核不等式）；② 三条引理：最小面积（`N(t)\ge4t`，`[T]`）、正性（截断是下界，`[T]`）、**窗口锁定**（`(RES)` 只在 `\kappa(\beta)=(\lambda_su(\beta))^4<1` 内有对象，窗外没有任何不等式，`[T]` 条件于 `[C]` 标准曲面展开）；③ 副产品：plaquette 通道隙在窗内的**双侧夹逼**；④ 更正 `NEWMECH-9` §3.1/§3.2。**不宣称全 `\beta` 机制。**
> 前置: `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4（`K(t)` 定义、定理 3.1、定理 4.1）、`docs/NEWMECH-9-MODEL-SPECIFIC-STRUCTURES.md`（`(RES)` 原形与二分）、`docs/NEWMECH-3-M-WINDOW-MECHANISMS.md`（幂次规则）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §3.5（G1′）
> 若本文件推翻了某结论：**撤回** `docs/NEWMECH-9-MODEL-SPECIFIC-STRUCTURES.md` 的两条判断——§3.1 的 `(RES)` 形状（`N` 固定 + 误差 `\le C_Na^p`：`N` 固定时该式在 `t>N/4` 上两边都等于 `K(t)`，不是误差界）与 §3.2 的 G1′ 判定（`t`-一致**不是**隙输入；真实死因是窗口锁定）。依据 §2–§6。

---

## §0 三句结论

1. **精确形式**：截断阶必须写成 `N=N(t)`，且 `N(t)\ge4t`（§2）。窗内第一条可核不等式是
   $$ 0\ \le\ K(t)-K_{4(t+\Delta)}(t)\ \le\ \frac{\lambda_s u(\beta)}{\,1-\lambda_s u(\beta)\,}\ \kappa(\beta)^{\,t+\Delta},\qquad \kappa(\beta):=(\lambda_s\,u(\beta))^{4}, $$
   其中 `\lambda_s<\infty` 是曲面计数增长率（`\beta` 无关），`u(\beta)=I_2(2\beta)/I_1(2\beta)`，`K_N(t)` 是面积 `\le N` 的曲面和。
2. **`(RES)` 不是跨二分的桥**：`\kappa` 严格增、`\kappa(\beta)\to\lambda_s^4>1`（`\beta\to\infty`）⇒ `\{\kappa<1\}=[0,\beta_0)` 是**有界窗**。窗外曲面级数发散、恒等式失效，`K(t)` 与部分和**无任何不等式关系** ⇒ 既没有 `t`-一致版、也没有"误差随 `t` 增长"版：**无对象**。不是"没证出来"，是**没有可陈述的东西**。
3. **G1′ 更正 + 筛子 R**：`t`-一致本身不是隙输入（它是窗内已知定理的结论形态）；`(RES)` 的真实死因是**窗口锁定**。由此立**筛子 R**：凡只能以"收敛幂级数截断"表述的候选，直接拒、不进酸测（与筛子 S 并列）。

---

## §1 约定（全部取自 `CF430`，不新造）

- `K(t):=\sum_{\vec y}\mathrm{Cov}_\mu(q_{(0,\vec 0)},q_{(t,\vec y)})`，`t=0,1,2,\ldots`（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` L15）。`[T]`：`0\le K(t)\le\frac{1}{t+1}`（定理 3.1，L68）、`K(t)=\sum_{n\ge1}w_n\lambda_n^t`（`w_n\ge0`、`\lambda_n=e^{-E_n}\in[0,1)`）、`\sum_{t\ge0}K(t)\le1`（L18/L62）、`K(0)\le1`（L77）。
- `[T]`（定理 4.1，L87–93）：固定 `\beta`，C-2 ⟺ `\exists m>0,C<\infty\ \forall t\ \forall L:\ |K(t)|\le Ce^{-mt}` ⟺ `\nu` 在 `0` 处无原子且 `L`-一致。
- 字符展开（`[C]` 标准）：`e^{\beta\operatorname{Re\,tr}U}=\sum_r c_r(\beta)\chi_r(U)`，`c_r\ge0`；**带简并因子的正确形式 `c_j=2(2j+1)I_{2j+1}(2\beta)/\beta`**（本文件原式缺 `(2j+1)`，V-NM10-4）。故 `c_{1/2}/c_0` **不是** `u`，而是 `u` 的常数倍（约定相关：按此式算为 `2u`；按 V-NM10-4 记 `4u`，差在 `\beta`/`2\beta` 归一化）。本文件只用 `u:=I_2(2\beta)/I_1(2\beta)` 作**活性**、不用于任何定量结论 ⇒ 以下全部结论逐字不变。
  $$ u(\beta):=\frac{c_{1/2}}{c_0}=\frac{I_2(2\beta)}{I_1(2\beta)},\qquad u\ \text{严格增},\quad u(0^+)=0,\quad u=\frac{\beta}{2}+O(\beta^3),\quad u\to1,\quad 1-u\sim\frac{3}{4\beta}. $$
- 曲面展开（`[C]` 标准强耦合展开，未逐字核）：存在**`\beta` 无关**系数 `a_n(t)\ge0`，使在收敛域内
  $$ K(t)\ =\ \sum_{n\ge0} a_n(t)\,u(\beta)^{n}, $$
  `a_n(t)` 是"以 `P_{(0,\vec 0)}` 与 `P_{(t,\vec y)}` 为边界、面积 `n` 的连通 2-链"的权和。窗内正系数保证截断是**下界**（§3）。
- **`\lambda_s` 的定义**：曲面计数增长率
  $$ \lambda_s:=\sup_{n\ge1}\Big(\sup_t a_n(t)\Big)^{1/n}<\infty\qquad(\text{最大度 }8\text{ 的连通动物计数，}\ [C]\ \text{标准}), $$
  且 `[T]` `\lambda_s\ge2^{1/6}>1`：每个面积为 `n` 的曲面可在 `\lfloor n/6\rfloor` 个位置各插入一个立方体边界面（6 个 plaquette，公共面在 `\mathbb Z_2` 链和中抵消），故 `a_n(t)\ge2^{\lfloor n/6\rfloor}`。

---

## §2 引理 1（最小面积：`N(t)\ge4t`）`[T]`

**陈述.** 对任意 `t\ge1`、任意 `\vec y` 与任意连通 2-链 `\Sigma`，若 `\partial\Sigma=P_{(0,\vec 0)}+P_{(t,\vec y)}`，则 `|\Sigma|\ge4t`。因此
$$ a_n(t)=0\quad(n<4t),\qquad\text{特别地}\quad K_N(t)\equiv0\quad(N<4t). $$

**证明（V-NM10-3 口径；不引最小性）.** 取半整数片 `H_\tau:=\{t'=\tau+\tfrac12\}`（`\tau=0,\ldots,t-1`），令 `c_\tau:=\Sigma\cap H_\tau` 是 `H_\tau` 上的 1-链。① **闭**：`\partial\Sigma` 全落在 `t'=0` 与 `t'=t` 两片上，不含 `H_\tau` 的边 ⇒ `\partial c_\tau=\emptyset`。② **非空**：若 `c_\tau=\emptyset`，则 `\Sigma` 的面全在片的一侧（否则横截非空），与 `\Sigma` 连通且两端分别在 `t'=0` 与 `t'=t` 矛盾。闭 1-链每个分支含圈，空间最短圈周长为 4 ⇒ `|c_\tau|\ge4`。③ 板 `[\tau,\tau+1]` 内的每个面横截该半整数片恰于一条边 ⇒ 板内面数与 `|c_\tau|` 一一对应 ⇒ `|\Sigma|\ge\sum_{\tau=0}^{t-1}|c_\tau|\ge4t`。`\vec y\ne0` 同证（横截仍非空）。∎

**推论 1.1（对 `NEWMECH-9` §3.1 的更正，V-NM10-1）.** 固定 `N` 的截断在 `t>N/4` 上**恒为零**，于是"`|K(t)-\sum_{|\Sigma|\le N}w(\Sigma)|\le C_Na(\beta)^p`"在 `t>N/4` 上**两边都等于 `K(t)`**——它不是误差界，是恒等式。⇒ `(RES)` 必须写 `N=N(t)`，且 `N(t)\ge4t`。

---

## §3 引理 2（正性：截断是下界）`[T]`（收敛域内）

窗内 `a_n(t)\ge0` 且级数收敛 ⇒ 对任意 `N`：
$$ 0\ \le\ K(t)-K_N(t)\ =\ \sum_{n>N}a_n(t)u^n . $$
两侧都是 `[T]`：左边由逐项非负，右边由收敛性。这正是字符/曲面展开唯一能给的**方向**：`K(t)` 的**下界**。而 C-2（定理 4.1）要的是**上界** `K(t)\le Ce^{-mt}`；窗内两个方向都有（正性给下界、绝对收敛给上界，§4），窗外两个方向都没有（§5）。

---

## §4 `(RES)` 的精确形式与第一条可核不等式

### §4.1 精确形式

$$ \textbf{(RES)}\qquad \forall\beta<\beta_0\ \exists C_s(\beta)\ \forall L\ \forall t\ \forall\Delta\ge0:\quad 0\ \le\ K(t)-K_{4(t+\Delta)}(t)\ \le\ C_s(\beta)\,\kappa(\beta)^{\,t+\Delta}, $$
$$ \kappa(\beta):=(\lambda_s u(\beta))^4,\qquad C_s(\beta):=\frac{\lambda_s u(\beta)}{\,1-\lambda_s u(\beta)\,},\qquad \beta_0:=\sup\{\beta:\lambda_s u(\beta)<1\}. $$

**推导.** 由 §2，`N=4(t+\Delta)` 之后只剩 `n>4(t+\Delta)`；由 §1 的 `a_n(t)\le\lambda_s^n` 与 `u<1`，
$$ K(t)-K_{4(t+\Delta)}(t)\ \le\ \sum_{n>4(t+\Delta)}\lambda_s^{\,n}u^{\,n}\ =\ \frac{(\lambda_s u)^{4(t+\Delta)+1}}{1-\lambda_s u}\ =\ C_s\,\kappa^{\,t+\Delta}. \qquad\blacksquare $$

**推论 4.0（上界，§5 要用）.** 同一估计给
$$ K(t)\ \le\ \sum_{n\le4(t+\Delta)}\lambda_s^{\,n}u^{\,n}+C_s\kappa^{\,t+\Delta}\ \le\ 2C_s\,\kappa^{\,t}, $$
（`\lambda_su<1` 时 `\sum_{n\ge4t}(\lambda_su)^n` 由首项控制，`\kappa^\Delta\le1`，常数可吸收）⇒ 在窗内，正性（§3）与 `(RES)` 合起来**双向**控住 `K(t)`：`K(t)\asymp\kappa^{t}`。

**第一条可核不等式（唯一要核的）**：
$$ \boxed{\ \lambda_s\,u(\beta)\ <\ 1\ }\qquad\Longleftrightarrow\qquad \beta<\beta_0 . $$
`\lambda_s` 是纯组合常数（`\beta`、`L` 无关），`u(\beta)` 是显式 Bessel 比 ⇒ **显式、可判定、只含 `\beta`**。粗界 `\lambda_s\le e\cdot8`（最大度 8，`[C]` 标准）只影响 `\beta_0` 的数值，不影响任何结构结论。

### §4.2 两个版本的判定（回答"`t`-一致 还是 `t`-增长"）

| 版本 | 陈述 | 判定 |
|---|---|---|
| `t`-一致 | 误差 `\le C\kappa^t`，`C,\kappa` 与 `t,L` 无关 | **窗内 `[T]`**（§4.1 右边），`\kappa<1` |
| `t`-增长 | 误差 `\le C(1+t)^p\kappa^t`，允许 `\kappa\ge1` | **窗外无对象**：恒等式失效，`K(t)` 与部分和无关系 ⇒ 不能陈述 |
| 只对 `t\le t_0` | 同 `t`-一致但限制 `t` | 窗内**不必要**（已对所有 `t` 成立）；窗外仍是"无对象" |

⇒ 两版差别不是"能不能让误差长大"，而是**有没有对象**。`t`-增长在窗内**免费**（`(1+t)^p` 可吸收进 `C_s`），在窗外**没有**。

---

## §5 定理 3（窗口锁定）`[T]`（条件于 §1 的标准曲面展开）

**(i)** `\kappa(\beta)=(\lambda_s u(\beta))^4` 严格增，`\kappa(0^+)=0`，`\kappa(\beta)\to\lambda_s^4>1` ⇒ `\beta_0\in(0,\infty)` 且 `\{\beta:\kappa<1\}=[0,\beta_0)`。
**(ii)** `\beta<\beta_0` 时 `(RES)` 成立 ⇒ 由定理 4.1，C-2 在该窗成立（即强耦合隙；`[T]`）。
**(iii)（V-NM10-3：窗口锁定是三段，不是两段）** 发散侧需要系数 `a_n` 的**下界**，本文件只有气泡插入给的 `a_n(t)\ge2^{\lfloor n/6\rfloor}`（`[C]` 簿记，且只对 `n\ge4t+6`）⇒ 级数 `\sum_na_nu^n` 的发散只对 `u>2^{-1/6}` 有证。记 `\beta_{\rm div}` 由 `u(\beta_{\rm div})=2^{-1/6}` 定义；由 `\lambda_s\ge2^{1/6}` 得 `1/\lambda_s\le2^{-1/6}` ⇒ `\beta_0\le\beta_{\rm div}`，中间带 `[\beta_0,\beta_{\rm div})` 的收敛性**未定**。正确写法：`[0,\beta_0)` 成立且 `(RES)` 有对象 / `(\beta_{\rm div},\infty)` 发散、无对象 / 中间**未定**。**结论不变**（`u\to1`、`\beta_{\rm div}<\infty` ⇒ 靶区落在发散段、无全 `\beta` 桥），但"`\beta>\beta_0` 必发散"过强，已撤回该表述（V-NM10-3）。另：粗界 `\beta_0\approx2/\lambda_s\approx0.09<2/15` ⇒ **连"把窗从 `2/15` 扩到更大"都不保证**。
**(iv)（副产品：窗内双侧夹逼）** 令 `E_1:=\inf\mathrm{supp}\,\nu=\inf\{E_n:w_n>0\}`。由 §3 的下界、§4.1 的上界与 `K(0)\le1`：
$$ 4\log\frac{1}{\lambda_s u(\beta)}\ \le\ E_1(\beta)\ \le\ 4\log\frac{1}{u(\beta)},\qquad \beta<\beta_0, $$
两端 `t\to\infty` 成立（`K(0)` 与棱柱权的纯数因子只给 `O(1/t)` 修正）。上界：`K(t)\ge a_{4t}(t)u^{4t}\ge u^{4t}` 与 `K(t)\le K(0)e^{-tE_1}`；下界：`K(t)\le C_s\kappa^t` 与 `K(t)\ge w_ke^{-tE_k}`（`E_k<E_1+\varepsilon`）。这与强耦合展开的标准首项 `-4\log u` 一致（`[C]` 标准，未逐字核文献）。**这是本文件唯一的正面定量产出。**

---

## §6 G1′ 判定与对 `NEWMECH-9` §3.2 的更正（V-NM10-2）

- **`NEWMECH-9` §3.2 判错了对象**：它说"误差若对 `t` 一致 ⇒ 给 `L`-无关关联长度 ⇒ G1′ 当隙输入"。实际上 `t`-一致**不是隙输入**，而是**窗内定理的结论**：`(RES)` 的前提 `\lambda_su<1` 是 `\beta`-窗条件，窗外**不成立**（不是"更强"，是"无定义"）。G1′ 要求"输入连同 RP/各向同性蕴含 `L`-无关正相关长度"；`(RES)` 在 `\beta>\beta_0` 上连陈述都没有 ⇒ **G1′ 不适用**（既非"过"也非"不过"）。
- **正确的死因**：**窗口锁定**（定理 3(i)(iii)）——有效性区域 `[0,\beta_0)` 与强耦合窗重合，与大 `\beta` 不相交。不是"输入缺口"，是**工具定义域缺口**。
- **由此立筛子 R（新增，与筛子 S 并列）**：候选若把"收敛幂级数（`u` 的、或任何窗内收敛的级数）的截断"当唯一工具，**直接拒、不进酸测**——其定义域必然是某个 `\beta`-窗，不可能覆盖全 `\beta`。判据：第一条不等式里出现"收敛半径/窗内/小参数"任一 ⇒ 拒。

---

## §7 与 RG/renormalon 的边界

1. **救 `(RES)` 的两条已知路，都在界外**：
   - **让 `u` 随尺度跑**（blocking/RG）：`\Sigma\eta(\beta_n)<\infty` 属 C-3b 核心估计，协议 §3.4 已裁 **C-2 不得引用**；
   - **Borel 化**（renormalon）：渐近级数的 Borel 奇点给 `e^{-c\beta}` 型歧义。幂次规则 `S/\beta\ge\gamma_*=3\pi^2/11`（`docs/NEWMECH-3-M-WINDOW-MECHANISMS.md`）：`u=1/2` 的 renormalon 给 `\pi^2=9.87` ✓、瞬子 `2\pi^2=19.74` ✓——**量级够，符号不受控**。`(RES)` 要单侧（上界）不等式，Borel 化后各项异号 ⇒ 不能作 `[T]` 输入。
2. **可共用/不可借**：`\gamma_*=3\pi^2/11` 可共用（协议 §3.4 裁定）；`\beta(a)`、`\Sigma\eta`、Borel 参数属 C-3b，**不借**。
3. **方向性**：本文件不产生新指数，只把 `(RES)` 的**定义域**钉死为 `[0,\beta_0)`。

---

## §8 状态、酸测、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| 最小面积 `N(t)\ge4t` | **`[T]`** | §2 |
| 正性 / 截断是下界 | **`[T]`**（收敛域内） | §3 |
| `(RES)` 精确形式 + 判据 `\lambda_su<1` | **`[T]`**（条件于 `[C]` 标准曲面展开） | §4 |
| 窗口锁定 `\{\kappa<1\}=[0,\beta_0)` | **`[T]`** | §5 |
| 窗内夹逼 `4\log(1/(\lambda_su))\le E_1\le4\log(1/u)` | **`[T]`**（同条件） | §5(iv) |
| `(RES)` 作全 `\beta` 桥 | **`[T]` 否定**（窗口锁定） | §5、§7 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**酸测.** free（非紧，无字符展开）⇒ `N/A`（"必须失败"以**不可陈述**达成，判别力为零，不计分）；M6（紧、`m=0`）⇒ 必须有 `\lambda_su_{\rm M6}\ge1`，否则 `(RES)` 会给出假隙——此项 **`[U]`**（未核）；2D YM（自然标度 `m=3g^2/8`）与单 plaquette（无标度）⇒ 按 V-NM6-2 记 `N/A`，不计分。

**依赖声明.** 本文件**不产生** `[T]` 机制；C-2 仍 `[U]`。§1 的曲面展开是 `[C]`（标准强耦合展开，未逐字核），§2–§5 的全部 `[T]` 均**条件**于它。`\lambda_s` 的数值不给（属标准计数）。未改他人文件；本轮无数值作业。

**下一手（具体，两条）**
1. **筛子 R 立刻可用来筛下一批候选**：任何"截断/展开/小参数"形态的候选先过筛子 R，再进酸测——省掉的是整类，不是一个候选。
2. **机制的必要形状（由 §5 反推）**：所需下界 `c\,a(\beta)=c\,e^{-\gamma_*\beta}` 是**非微扰**形状，而任何窗内收敛幂级数只能给 `\beta<\beta_0` 的结果 ⇒ 全 `\beta` 机制必须在**曲面级数收敛域外仍有定义**。具体可攻对象：**瞬子/缺陷气体的单侧（上界或下界）估计**——天然定义在弱耦合、天然非解析、幂次规则已验证 `S/\beta=2\pi^2\ge\gamma_*`。这是下一轮第一候选，缺的是它的**单侧性**（现在只给双向的 `e^{-S}` 量级）。
