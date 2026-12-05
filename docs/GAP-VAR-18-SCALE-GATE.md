# GAP-VAR-18 · 变分/谱线的 `[T]` 清单、精确缺口，与一条新判据：**「谱曲率不能是 `O(1)`」的定标闸**

> goal `goal-77d839a8` · 第 70 轮（C 链；汇报轮）· 2026-11-29
> 状态: **`[T]`**（§1 清单、§3 定标闸的蕴含）+ **`[C]`**（`a(\beta)` 定标律、DG-BE 的条件件）+ **`[U]`**（中窗外部估计；C-2 本体）
> 前置: `docs/GAP-VAR-1`–`GAP-VAR-17`、`docs/AUDIT-THREEFORM-r1.md` §15–§18、`docs/C2HESS-1-EFFECTIVE-CURVATURE.md`、`docs/C2R-R14-MID2-CANCELLATION.md`
> 若本文件推翻了某结论：**不改任何判级**；本轮只交三件——本线 `[T]` 清单、缺口的逐字陈述、以及一条**可核验的新判据**（§3），供新开的曲率/尺度归纳线当闸用。

---

## §1 本线 `[T]` 清单（每条一句可核）

| 件 | 句子 | 出处 |
|---|---|---|
| 三写法同一 `K` | `(SD_0)\iff(CV)\iff` C-2（plaquette 通道），`K(t)=\|P^{t/2}Q_c\|^2_\nu`；`\theta_{CV}=2\theta_{SD}-\theta_{SD}^2` | `GAP-VAR-1` 定理 3.1 |
| 词典 | `c=2(\cosh t_Q-1)=(1-\mu_Q)^2/\mu_Q=\theta_{SD}^2/(1-\theta_{SD})`；`t_Q\le\sqrt c\le1.043t_Q`（`t_Q\le1`） | `GAP-VAR-2` 定理 2.1/引理 2.3 |
| 靶句恒等 | `\theta^*_Q=1-e^{-2t_Q}=1-\mu_Q^2=\theta_{CV}`（与 `(CV)` 同一个数） | `GAP-VAR-1`/`V-GAPVAR-4` |
| 反族隔离 | 现有 `[T]` 结构（`K`-级 15 条、算符级 12 条）被单模/双模族逐条满足；唯一被违反的是 `(SD_0)` 型 all-`t` 比值 = 靶 | `GAP-VAR-3`/`GAP-VAR-4` |
| 分层反族 | 对每个 `m\ge2` 有 `m`-原子族：`S_k\le5/6`、`\chi_{\rm zm}\in[1/4,1/2]`、`t_Q=1/L` ⇒ 排一族 ≠ `c` 下界 | `GAP-VAR-4` 定理 3.1 |
| 等型解耦 | `[T,U_g]=0` + `Q_c` 一维等型 ⇒ 其它等型模重叠**精确为 0**；`1e-17` 的判别入口是慢模动量 | `GAP-VAR-6` 引理 1.1/推论 1.3 |
| `(G1)` 自由块 | 张量化 `\rho_1\ge\min(\rho_{\rm fiber},\rho_{\rm rad})`；`\rho_{\rm rad}=\kappa(4/\pi)^2`（等周剖面 `I(v)\ge(4/\pi)\min(v,1-v)`，`\beta`-一致） | `GAP-VAR-11` 定理 3.4 |
| `(G1)`-unif 归约 | 块测度 `=d\pi^{(W)}_\beta\otimes d\nu_{\beta,M,W}`；组装步 = HS 混合引理 ⇒ `(MIX)` | `GAP-VAR-13` §1 |
| E1 记账 | 合法参考唯一（自由块）⇒ `\mathrm{osc}=40\beta`；场吸收 ⇒ `2\beta`（但参考即 `(MIX)`）；平方口径 `80\beta/4\beta` 皆过不了 `\gamma_*=2.6917` | `GAP-VAR-14` §2–§3 |
| `L^\infty` 判据 | `L^\infty`-收缩 ⇒ 隙（`\|P^\ell\|_{1\to\infty}\le2q` ⇒ `\mu_Q\le(2q)^{1/\ell}`）；本模型 `\eta_L\uparrow1` | `GAP-VAR-15` 引理 2.1/§3 |
| 四类判死 | `(SECTOR)` 前提破（`0^{++}` 在 `A_C`）、`(RIGID)` 矩型盲、`(AN)` 假设无源、`(D4)` 判别反转（free 真/靶假） | `GAP-VAR-16/17` |

**合规**：本线全部 `GAP-VAR-*` 文件**没有**使用 `-\log T=-\log M_f-\log K-\log M_f` 的拆分（`grep` 0 命中）；用的只有合同/相似 `M_f^{-1}TM_f^{-1}=K`、`M_f^{1/2}KM_f^{1/2}=M_f^{-1/2}TM_f^{-1/2}`。四模型酸测凡出表均含 M6。

---

## §2 本线唯一缺口（逐字）

> `[U]` **中窗**：`\exists m>0\ \forall L\ \forall\beta\in(1/9,3.045)\ \forall t:\ K_k^{(L,\beta)}(t+1)\le e^{-m}K_k^{(L,\beta)}(t)`。
> 由等价链它与 C-2 在该区间**同一命题**；本线的全部工具（词典、反族、解耦、等周、`L^\infty`）都**不蕴含**它。

---

## §3 **新判据（可核）：谱曲率的定标闸**（`[T]` 蕴含 / `[C]` 定标律）

**事实链.**
1. `t_Q(\beta):=-\log\mu_Q(\beta)` 是 `K(t)` 的格点单位衰减率，即**格点质量** `m_L(\beta)`（plaquette 通道最轻态）。
2. 4D 渐近自由给 `m_L=m_{\rm phys}\,a(\beta)`，`a(\beta)=\Lambda^{-1}e^{-\gamma_*\beta}\beta^q`、`\gamma_*=3\pi^2/11`（`[C]` 定标律；本线只作端点定性）。
3. ⇒ **`t_Q(\beta)=m_{\rm phys}a(\beta)\to0`**（`\beta\to\infty`）。
4. 词典：`c=2(\cosh t_Q-1)=(1-\mu_Q)^2/\mu_Q`；`t_Q\to0` 时 `c\simeq t_Q^2`。

**闸（逐字，可核）**：
> **(SCALE-GATE)** ① 任何形如「`\exists c>0\ \forall\beta\ (\text{大}):\ t_Q(\beta)\ge c`」的断言**为假**（否则无渐近自由定标）；② **谱曲率** `c`（即 `(SDC_2^*)` 的常数）在 `\beta\to\infty` 时必须 `O(a(\beta)^2)`——**"谱曲率 `O(1)`"是不可能的**；③ 若某机制报出 `O(1)` 的"曲率"或"`\beta`-一致 LSI 常数"，则**该量不是谱曲率/格点质量**，其"⇒ C-2"必须另有一条显式的 LSI→质量步骤，且该步骤必须产出一个**随 `a(\beta)` 消失**的率。

**对照（不判级，只作一致性自检）**：
- DG-BE：`\rho\sim e^{-80\beta}\le a(\beta)`（大 `\beta`）✓ 合法（弱下界）；其"只给存在性、不给速率"与本闸一致。
- `C2HESS-1` 报 `\rho=O(1)`：按 ③，它是**几何曲率**（Hess `V` 的标度），与谱曲率 `c` **不是同一个对象**——两者由 §3.4 的词典换算，`c\simeq t_Q^2`。⇒ **曲率线的判决点不在 `\rho` 的 `\beta`-标度，而在「几何曲率 → 谱曲率」那一步**；该步若不存在，`O(1)` 不能推出 C-2。
- 尺度归纳线：其递推 `\{m_k\}` 的**目标形状被本闸钉死**——首层若声称 `m_0=O(1)`，与 ① 冲突；合法形状只能是 `m_k` 随 `k` 逐层乘以 `a(\beta)` 的因子。

---

## §4 状态与依赖

| 件 | 判 | 位置 |
|---|---|---|
| `[T]` 清单 11 条（§1） | **`[T]`** | 各文件 |
| 中窗缺口 = C-2 本体 | **`[U]`** | §2 |
| `t_Q=m_L=m_{\rm phys}a(\beta)`；`c\simeq t_Q^2=O(a^2)`；`\beta`-一致 LSI/质量不可能 | **`[T]`**（蕴含）/ **`[C]`**（`a(\beta)` 定标律） | §3 |
| 几何曲率 ≠ 谱曲率 | **`[T]`**（词典） | §3/`GAP-VAR-2` |

**依赖声明.** `a(\beta)`、`\gamma_*` 与 C-3b 靶承 `docs/CF405-CONTINUUM-GAP-QUANTIFIED.md`；DG-BE 的 `e^{-80\beta}` 与 `\rho` 标度引自 `docs/C2HESS-1-EFFECTIVE-CURVATURE.md` 与 `docs/C2R-R14-MID2-CANCELLATION.md`；三写法/词典/反族/解耦/等周/`L^\infty` 均为本线 `GAP-VAR-*` 已交付件。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`grep "-\\log T|\\log M_f"` @ `docs/GAP-VAR-*.md` → **0 命中**（本线无错误拆分）；`glob docs/GAP-VAR-18*` → **0**（本轮新建）；`TOOL-FAIL` 0。
