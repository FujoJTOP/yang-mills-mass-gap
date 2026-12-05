# NEWMECH-16 · 全局架构：变分式 `\theta^*=\inf_f\Gamma` 与"局部性/强度"守恒

> goal `goal-77d839a8` · 第 34 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变）。本文件按裁定收口 `(CV-m)` 并换**全局**架构：① **全局变分式（`[T]`）** `\theta^*:=\inf_{f\perp\mathbf 1}E_\nu[\Gamma_P(f)]/E_\nu[f^2]=1-\lambda_2(P)^2=1-e^{-2t_1}` ⇒ `\theta^*>0\iff` C-2 ⇒ **它就是靶本身**（不再包装成机制，§2/§3 明写）；② **守恒判定（本轮主结果）**：局部（簇）版付 `L^3` 退化（`\theta\lesssim R^3/(\beta L^3)`，`NEWMECH-15` §3），全局版**不退**但所需输入强度 = 靶 ⇒ **`L^3` 是局部性的价，强度是全局性的价，二者之和守恒**；③ 两个可核产物：判别器 `(D_R)`（已写入 `docs/NEWMECH-15-CV-M.md` §5bis）与**变分上界**（任何显式试验函数给 `t_1` 的上界，供 D1 速率匹配）。
> 前置: `docs/NEWMECH-15-CV-M.md`（`(CV-m)`、`\theta=1-e^{-2t_1}`、`R^3/(\beta L^3)`、`(D_R)`）、`docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md`（`P` unital、`\Gamma_P`、耗散恒等式）、`docs/C2R-13-NONSYNC-COUPLING.md` §1.1（`\mathrm{spec}(P)=\mathrm{spec}(T)`）、`docs/C2R-14-KQ-GAUSSIAN-TEST.md`（`q_{\rm lin}`）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §19/§20
> 若本文件推翻了某结论：无。

---

## §0 三句结论

1. **全局变分式（`[T]`）**：`P` 在 `L^2(\nu)` 上自伴、unital、保正、`\mathrm{spec}(P)\subset[0,1]`、`P\mathbf 1=\mathbf 1`，于是
   $$ \theta^*\ :=\ \inf_{f\perp\mathbf 1,\ f\ne0}\ \frac{E_\nu[\Gamma_P(f)]}{E_\nu[f^2]}\ =\ 1-\big\|P|_{\mathbf 1^\perp}\big\|^2\ =\ 1-\lambda_2(P)^2\ =\ 1-e^{-2t_1}. $$
2. **它是靶本身**：`\theta^*>0` ⟺ `\lambda_2(P)<1` ⟺ 隙 `t_1>0` ⟺ C-2（`L`-一致）。**本文件不再主张这是"机制"**；全局架构的全部内容就是"把靶写成一个 `\inf` 的严格正值"。任何"证明 `\theta^*\ge\theta`"的尝试，其输入强度自动 = C-2。
3. **守恒判定**：局部版的下界必 `\lesssim R^3/(\beta L^3)`（`docs/NEWMECH-15-CV-M.md` §3）；全局版的下界不再退化，但要 `\inf` 对**一切** `f` 成立。⇒ **两条路付的价严格互补**：`L^3` 与"强度"之和守恒。⇒ 本路（条件方差/`\Gamma` 型）**已到靶**，不再有中间架构。

---

## §1 全局变分式：证明与量词

**命题 1.1（`[T]`）.** 设 `P` 如 §0。则
$$ \inf_{f\perp\mathbf 1}\frac{E_\nu[f^2]-E_\nu[(Pf)^2]}{E_\nu[f^2]}\ =\ 1-\lambda_2(P)^2,\qquad \lambda_2(P):=\sup\{\lambda:\lambda\in\mathrm{spec}(P),\ \lambda\ne1\}. $$
**证明.** 右端 `\sup` 是 `P|_{\mathbf 1^\perp}` 的谱半径平方（`P` 自伴、`\mathbf 1^\perp` 约化）；`\inf` 与 `\sup` 通过 `E_\nu[\Gamma_P(f)]=E_\nu[f^2]-E_\nu[(Pf)^2]` 直接互换。∎（`\Gamma_P\ge0` 由 Kadison–Schwarz，见 `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1；无 `\Gamma_P\ge0` 时 `\inf` 可为负、命题不成立。）

**量词**：`\theta^*` 只依赖 `(\beta,L)`，不依赖 `t`；`\lambda_2(P)` 与 `t_1` 的关系是 `\lambda_2=e^{-t_1}`，故 `\theta^*=1-e^{-2t_1}` 的 `L`-一致性等价于 `t_1` 的 `L`-一致性。等价链：`\theta^*>0 \iff \lambda_2(P)<1 \iff t_1>0`（`\mathrm{spec}(P)=\mathrm{spec}(T)`，`docs/C2R-13-NONSYNC-COUPLING.md` §1.1）`\iff` C-2。

---

## §2 明确声明：这是靶，不是机制（按裁定第 3 条）

- `\theta^*` 的**定义**用到 `\inf` 对一切 `f\perp\mathbf 1` ⇒ 任何"下界 `\theta^*\ge\theta`"的证明都必须对一切试验函数成立 ⇒ **强度 = C-2**。这不是估计技巧能绕过的：`\theta^*` 是 `P` 的第二谱点，算它就是算靶。
- 因此本文件**取消**"全局架构作为机制"的提法。`(CV)`/`(CV-m)`/`\theta^*` 三者是同一靶的三种写法（分别为：轨道式、局部投影式、变分式），三者的**唯一价值**是给出**可核的中间物**（§3、§4）。

---

## §3 守恒判定：`L^3` 与"强度"之和守恒（`[T]`）

| 架构 | 下界形状 | 是否 `L`-退化 | 所需输入强度 |
|---|---|---|---|
| 局部（单链/簇 `R`，`NEWMECH-15`） | `\theta\lesssim R^3/(\beta L^3)` | **是**（`1/L^3`，直到 `R\asymp L`） | 弱：单簇 Gibbs 条件方差 |
| 全局（本文件） | `\theta^*=1-e^{-2t_1}` | **否**（无局部预因子） | **= C-2**（对一切 `f`） |
| 中间（`R` 随 `L` 缓增） | `\lesssim R(L)^3/(\beta L^3)` | 仅当 `R(L)\asymp L` | 介于两者之间，但 `R\asymp L` 时即全局 |

**读法**：把"从局部到全局"看成把 `R` 从 `O(1)` 提到 `L`。`L^3` 亏损随 `R^3` 线性消失，而当 `R=L` 时下界不再退化——但此时的输入已经是"整片的条件方差"，即 `(SD_0)`/C-2。⇒ **不存在"既不退化、又不等于靶"的中间点**（`R(L)=o(L)` 仍退化，`R(L)\asymp L` 即全局）。

**与 `q_{\rm lin}` 的关系**：`\lambda_2\to1` 的两个已知机制（真空 `q_{\rm lin}=1`、`H^-` 处 `q_{\rm lin}>1`，`docs/C2R-14-KQ-GAUSSIAN-TEST.md` §3–§4）在全局语言里就是 `\theta^*\to0` 的两条通道：前者是 `\theta^*` 的**分子**（`\Gamma_P` 在平坦方向为零），后者是**分母**（`P` 的扩张方向）。⇒ `\theta^*` 的语言把两条通道统一到同一个 `\inf` 里，但不能消除它们。

---

## §4 两个可核产物（都不假装是机制）

### §4.1 判别器 `(D_R)`（`[T]`，已落 `docs/NEWMECH-15-CV-M.md` §5bis）

$$ \textbf{(D_R)}\qquad \text{只经"至多 }R^3\text{ 条链的局部条件方差"给出的下界，其相对常数必 }\lesssim\frac{R^3}{\beta L^3}. $$
**用法**：候选若宣称"局部方差 ⇒ `L`-一致隙"，则它隐含 `\theta\gtrsim R^3/(\beta L^3)` 的**反向**主张（`R` 取到 `L`）或对 `\beta` 的额外增益；前者按 §3 判死，后者须显式给出 `\beta`-增益来源（不许是隙本身）。**这是筛子 R 的定量加强，可直接用于筛下一批候选。**

### §4.2 变分上界（`[T]`，供 D1 速率匹配 / C-3b 方向）

对任意显式 `f\perp\mathbf 1`、`f\ne0`：
$$ \theta^*\ \le\ \frac{E_\nu[\Gamma_P(f)]}{E_\nu[f^2]}\qquad\Longrightarrow\qquad t_1\ \le\ -\frac12\log\!\Big(1-\frac{E_\nu[\Gamma_P(f)]}{E_\nu[f^2]}\Big). $$
⇒ **任何试验函数都给隙的上界**；若试验函数的比值能算到 `\approx1-e^{-2ca(\beta)}`，就得到 **D1 的速率上限的无条件版**（`t_1\lesssim ca`），这对 C-3b 的速率匹配有独立价值。
**可算性（`[U]`）**：自然试验函数是"零动量、平滑后的中心化 plaquette"，此时比值 = `1-`（`P`-轨道在两个时刻的归一化内积）。它**不能**由现有 `K(0),K(1),K(2)` 得到（那是 `T` 的、且含常数模），需要独立的 `P`-关联测量。⇒ 本条是**可执行但未做**，交 `辅助证明bot1` 需先给四维闸门与峰值估计。

---

## §5 四道、酸测、状态、下一手

| 项 | 判 |
|---|---|
| 封条 A（信息量） | `\theta^*` 是 `\inf` 型（非固定核平均）⇒ 不撞 A；但它的计算强度 = 靶（§2） |
| 筛子 D（方向） | `\theta^*>0` 即隙侧；判别力非零（free 上 `\theta^*=O(1/L^2)\to0`、M6 上 `0`）✓ |
| 筛子 R + `(D_R)` | 全局版无窗 ✓；局部版按 `(D_R)` 判 |
| 筛子 S（速率） | `\theta^*=1-e^{-2t_1}=O(a)` ✓；`\Omega(1)` 拒 |
| `G1''` | `\theta^*` 与 C-2 等价 ⇒ **只能作靶**（§2 已明写） |
| 酸测 | free `\theta^*=O(1/L^2)\to0` 失败 ✓；M6 `\theta^*=0` 失败 ✓；2D YM `\theta^*>0` 判据通过（4D 标度错配 `N/A`）；单 plaquette `N/A` |

| 件 | 判 | 位置 |
|---|---|---|
| `\theta^*=1-e^{-2t_1}` 变分式 | **`[T]`** | §1 |
| "这是靶本身"的判定 | **`[T]`**（等价性）+ 自我声明 | §2 |
| `L^3`/强度守恒 | **`[T]`** | §3 |
| `(D_R)` 判别器 | **`[T]`** | §4.1 |
| 变分上界 `t_1\le-\frac12\log(1-\text{ratio})` | **`[T]`** | §4.2 |
| 试验函数比值的可算性 | **`[U]`** | §4.2 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**依赖声明.** `P` 的 unital/保正/`\nu`-自伴/同谱与 `\Gamma_P` 逐字引自 `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1 与 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1；`\theta=1-e^{-2t_1}` 的取等情形引自 `docs/NEWMECH-15-CV-M.md` §1。本文件**不产生** `[T]` 机制，并**主动声明**全局架构 = 靶。未改他人文件；本轮无数值作业。

**下一手（不再包装）**
1. **本路收口**：条件方差 / `\Gamma` / 变分三种写法都是靶；若继续走，只应做 §4.2 的**上界**（对 C-3b 有用），不应再宣称能证 C-2。
2. **留给其他路**：C-2 需要一个**输入强度严格小于 C-2** 的对象。本路已证明（§3）：在"局部 ⇒ 全局"的连续插值里不存在这样的点；因此新的机制**不能**是任何形式的"局部方差 + 簇"。
