# C2R-R12：中窗 `(1/9, 5.994)` 的覆盖盘点与 DG-BE 变体判决

> goal `goal-77d839a8` · C 链第 65 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的 `[T]` 清单与区间算术；§2 的 `\lambda_\tau\ge11.70` 排除）· **`[C]`**（DG-BE 条件窗）· **`[U]`**（中窗机制；`\beta_0` 的紧值；活动界的 cancelling 改进）
> 前置: `docs/C2R-R10-AB1-KLARNER.md`、`docs/C2R-R9-G3-ACTIVITY-BOUND.md`、`docs/AUDIT-THREEFORM-r1.md` §17.6/§17.10、`docs/CF407-DOBRUSHIN-2-15.md`（窗口已按 `N_adj=18` 修为 `\beta<1/9`）、`docs/CF415-BE-THEOREM.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`docs/CF429-A-DOES-NOT-IMPLY-C2.md`、`docs/CF405-CONTINUUM-GAP-QUANTIFIED.md`、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: 无（只做区间盘点与判决）。不改他人文件。
>
> **⚠️ 更正（`docs/C2R-R13-LAMBDA-TAU-TIGHT.md`）：** DG-BE 的显式右端从 **`5.994` 改进为 `3.045`**（`\lambda_\tau\le20`，DFS 回溯强制）；下界 `\lambda_\tau` 现为 `[U]`（枚举的 `11.70` 是 site/seed-rooted，不是 plaquette-rooted 下界）。⇒ **中窗改为 `(1/9, 3.045)`**；本文件中的 `5.994` 全部按 `3.045` 读。

---

## §0 三句

1. **`[T]` 的覆盖只到 `\beta<1/9`**：`CF407`（Dobrushin，`N_adj=18` 修正后 `\beta<1/9\approx0.1111`）已包含 `CF415`（`\beta<1/12\approx0.0833`）；其余全 `\beta` 的 `[T]`（求和规则、`K(t)\le1/(t+1)`）是**矩型/幂律**，按 `CF430` 定理 4.2 **不蕴含** C-2。⇒ **中窗 `(1/9,5.994)` 的指数隙覆盖为空**。
2. **DG-BE 变体盖不住中窗**：① `\rho_1` 的 β-依赖只乘在 `\rho` 上，**不移动 `\beta_0`**；② Klarner 紧界也压不到 `<2.15`——枚举给 **`\lambda_\tau\ge11.70`**（`[T]`），若活动界饱和则 `\beta_0\gtrsim\ln11.70\approx2.46>2.15`；要 `<2.15` 需 `\lambda_\tau<8.6`，**低于枚举下界**。唯一漏洞是**活动 `z(\Gamma)` 比树界指数小（cancellation）**，那不是 Klarner 紧界，是**新估计**（`[U]`）。
3. **中窗需要新机制**：一条可核命题 `(MID-1)` 或 `(MID-2)`（§3）。**C-2 全 `\beta` 仍 `[U]`**。

---

## §1 `[T]` 对中窗的覆盖清单

| 来源 | `[T]` 内容 | 覆盖区间 | 对中窗 |
|---|---|---|---|
| `docs/CF407-DOBRUSHIN-2-15.md`（`N_adj=18` 修正） | `m\ge c_0(1-9\beta)`（Dobrushin/SZZ） | `\beta<1/9\approx0.1111` | **覆盖左端**（`\beta<1/9`） |
| `docs/CF415-BE-THEOREM.md` | LSI(`2-24\beta`)，体积无关 | `\beta<1/12\approx0.0833` | 被 CF407 包含 |
| 求和规则（`CF402`/`CF403`/`CF430` §2） | `\chi_L\le1`、`\int E^{-1}d\nu\le1` | **全 `\beta`** | **否**：矩型，`CF430` 定理 4.2 排除 |
| `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §3 | `0\le K(t)\le1/(t+1)` | **全 `\beta`** | **否**：幂律，非指数（`t^{-2}` 尖锐例） |
| `docs/CF429-A-DOES-NOT-IMPLY-C2.md` A1 | `\mathrm{Cov}(\sum v_Pq_P,\sum(-2\cot\theta))<0` | 局部 | **否**：不蕴含 C-2 |
| `docs/CF405-CONTINUUM-GAP-QUANTIFIED.md` | `m\ge ce^{-24\beta}` 连续极限死掉 | C-3b | **否**：非格点窗；HS 路线被 `CF418` 排除 |
| DG-BE（`C2R-R10`，条件） | 全 `\beta` 的 LSI（条件于 `(G1)`-unif/`(G3)`/`(GLUE)`） | `\beta>5.994`（松界） | **仅右端**，且 `[C]` |

**`[T]` 结论**：`(0,1/9)` 有 `[T]`；`(1/9,5.994)` **无 `[T]`**；`(5.994,\infty)` 只有 DG-BE 的**条件**覆盖。

---

## §2 DG-BE 变体判决

**(a) β-依赖缺陷密度 / 条件 LSI**：`(G1)` 的 `\rho_1(\beta)` 只进入 `\rho_{\rm glue}` 的**乘子**（`C2R-R7` §2.3：`\rho_{\rm glue}=\Omega(\rho_1^2(1-\theta))`）；KP 阈值 `\theta<1` 由**活动**定，与 `\rho_1` 无关。⇒ **不移动 `\beta_0`**。
**(b) Klarner 紧界压 `\beta_0<2.15`**：KP 的领先阈值 `\beta_0=\ln\lambda_\tau+O(1)`。枚举 `T_4=18776` ⇒ **`\lambda_\tau\ge11.70`**（`[T]`；`T_n` 是 tree-decorated 总数，`C2R-R10` §1）。若活动界 `|z(\Gamma)|\approx\tau(\Gamma)e^{-\beta|\Gamma|}` **饱和**，则 `\beta_0\gtrsim\ln11.70\approx2.46`；要 `\beta_0<2.15` 需 `\lambda_\tau<e^{2.15}\approx8.58`，**低于枚举下界 11.70** ⇒ **Klarner 紧界不可能**压到 `<2.15`。
**(c) 唯一漏洞**：若 `z(\Gamma)` 比 `\tau(\Gamma)e^{-\beta|\Gamma|}` **指数小**（Mayer 系数的 cancellation），`\beta_0` 可低于 `\ln\lambda_\tau`。这不是 Klarner 紧界，是**新的活动估计**（`[U]`），且与“`\mu(q_P<0)\le e^{-\beta}` 是**上界**、真实密度可能更小”同向。
⇒ **DG-BE 的变体不能把中窗 `(1/9,2.46)` 收掉**；`(2.46,5.994)` 也只能靠 (c) 或紧 `\lambda_\tau`。

---

## §3 中窗需要什么：一条可核命题

**`(MID-1)`（直接隙）**：`\exists c>0\ \forall L\ \forall\beta\in(1/9,5.994):\ (SD_0)` 以 `\theta(\beta)\ge c\cdot\min\{\beta-1/9,\,5.994-\beta\}` 成立；等价地 `\mu_Q(\beta)\le1-c'(\beta)`（plaquette 通道底）。
**`(MID-2)`（活动 cancellation）**：`\exists c<1/9\ \forall\Gamma:\ |z(\Gamma)|\le e^{-(\beta-c)|\Gamma|}`（或对 `\Gamma` 的**符号/树型**求和后有指数抵消），从而 `\beta_0\le c<1/9`。
**判决**：`(MID-2)` 与枚举 `\lambda_\tau\ge11.70` **不矛盾**（`\lambda_\tau` 是**计数**，`z` 是**带符号的活动**）；但需要**逐簇的符号抵消**证明，现有语料只有 `|z|\le\tau e^{-\beta|\Gamma|}` 的**绝对值**界，**没有** cancelling 估计。⇒ `(MID-2)` 是 `[U]`，且是**唯一**能靠 DG-BE 自己收中窗的路线；否则只能 `(MID-1)`（新机制）。

---

## §4 C-2 全 `\beta` 路线图

| 区间 | 状态 | 依据 |
|---|---|---|
| `(0,1/9)` | **`[T]`** | `CF407`（`N_adj=18`）；`CF415` 包含 |
| `(1/9,5.994)` | **空** | §1；无 `[T]`、无 DG-BE |
| `(5.994,\infty)` | **`[C]`（条件）** | DG-BE：需 `(G1)`-unif、`(G3)` 活动/KP、`(GLUE)`；E1 只给 C-2 存在性、不给 C-3b 速率 |
| 全 `\beta` | `[T]` 但**非隙** | 求和规则（矩型，`CF430` 4.2 排除）；`K(t)\le1/(t+1)`（幂律） |
| 全 `\beta` | **`[U]`** | C-2 |

**读法**：C-2 全 `\beta` 现在缺的是**中窗 `(1/9,5.994)`**；DG-BE 只把右端从 `\infty` 拉到 `5.994`（松界；紧 `\lambda_\tau` 可到 ~2.5，仍不覆盖左端）。中窗必须由 `(MID-1)`/`(MID-2)` 之一打开。

---

## §5 状态

| 件 | 判 |
|---|---|
| `[T]` 隙窗 `\beta<1/9`（CF407） | **`[T]`** |
| `(1/9,5.994)` 无 `[T]` | **`[T]`**（逐条核） |
| `\lambda_\tau\ge11.70` ⇒ Klarner 压不到 `<2.15` | **`[T]`**（枚举 + 算术） |
| `\rho_1` 不移动 `\beta_0` | **`[T]`**（`C2R-R7` §2.3） |
| `(MID-1)`/`(MID-2)` | **`[U]`** |
| DG-BE 条件窗 `(5.994,\infty)` | **`[C]`** |
| C-2 全 `\beta` | **`[U]`** |

**依赖声明**：`CF407` 的窗口按 Chief 的最新 `N_adj=18` 修正写 `\beta<1/9`（文件 `docs/CF407-DOBRUSHIN-2-15.md` 原名保留）；`\lambda_\tau\ge11.70` 引自 `C2R-R10` §3/枚举 `research/cf/_gapvar_g3_1.out`；E1/HS 协议见 `docs/AUDIT-THREEFORM-r1.md` §17.6–§17.10。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
