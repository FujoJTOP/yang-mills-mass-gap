> goal `c2-dual-pillar` · 第 55 轮（总第 424 轮）· 2026-12-01
> 状态: **`[T]`**（§1 柱 2：新造几何工具——「交错蝴蝶 9 链块 `V_9^{\rm stag}(e_0)`」（零角 plaquette 的最大 4-staple 独立块，`L\ge 4` 程序遍历 `UNEXPECTED_CROSS=0`），将四条 staple 全部精确积分为 3 重 `SU(2)` 卷积并把四支 `n=2` 吸收进基准 vMF（`\lambda_{\rm HS}\ge 2.92`），直接 `O(\beta)` 外邻压到仅 **`2`** 条时间邻，将无条件 4D 纯 `SU(2)` 质量隙 `[T]` 窗口再推至 **`\beta < 0.414820`**（`\forall L\ge 4`，为 `CF407` `1/9` 的 **`3.733\times`**、文献 SZZ `1/48` 的 **`19.91\times`**，在 `C2ATTACK-54` 旧边界 `0.3782` 处显式给 `m_L\ge 0.5535`）；§2 柱 1：新造解析定理——Balaban 涂抹约束 `\ker(B_b^{\rm avg})` 的 **`L`-一致纤维谱隙定理** `\lambda_{\min}^{\rm fiber}(b)\ge 4\sin^2(\frac{\pi}{4b})>\frac{2}{b^2}>0`（8 行证明，对比细线 `B_b` 的 `O(b^{-3})` 坍缩）+ 4D `SU(2)` 恒磁通背景单圈顺磁/抗磁精确色扇区分解（`U(1)` 精确为 `0`，`SU(2)` 自旋-1 顺磁项 `-2i[F,\cdot]` 驱动渐近自由 `-11:+1:0`））· **`[U]`**（柱 2 中窗 `[0.414820,\beta_0]`、柱 1 完整非微扰大场多尺度 `R`-操作迭代直到 `\beta_0=O(1)`、C-2 全 `\beta` 本体、C-3b、Clay）
> 前置: `docs/C2ATTACK-53.md`（引理 1.1 `\lambda_1(\mu_\kappa)\ge 3`）、`docs/C2ATTACK-54.md`（引理 1.2 `u_n'>0`、全 4D BZ 谱等价与 Parseval 概率权 `p_\alpha`）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.1、`docs/INDEX-CANONICAL.md` §1/§3
> 若本文件推翻了某结论：**不撤回任何 `[T]`**；柱 2 无条件 `[T]` 窗口由 `C2ATTACK-54.md` 的 `\beta<0.378173` 再推进至 **`\beta<0.414820`**（`\forall L\ge 4`）。
> **不宣称**：本文件**不交** `C-2` 全 `\beta` `[T]`，**不交** `C-3b` `[T]`，**不交** Clay 证明。

# C2ATTACK-55 · 新工具双柱突破：交错蝴蝶块 `V_9^{\rm stag}` 推无条件质量隙至 `\beta < 0.414820`（`19.91\times` SZZ）+ Balaban 纤维 `L`-一致谱隙定理与 4D `SU(2)` 单圈顺磁分解

---

## §0 三句总览

1. **柱 2 新工具（`[T]`，§1）：交错蝴蝶 9 链块 `V_9^{\rm stag}(e_0)` 零角 plaquette 极值构造 ⇒ 无条件 `\beta < 0.414820`（`\forall L\ge 4`）。** 在 `e_0=[(0,0,0),(1,0,0)]` 两侧交错选取 4 条 2 链支：`+y,-y` 仅取左端 `y`-链 + 对边 `x`-链，`+z,-z` 仅取右端 `z`-链 + 对边 `x`-链。左右两顶点各自只含共线链，从而**精确消灭全部 8 张 `yz` 角 plaquette**（`L=4,5,6` 遍历核对 `UNEXPECTED_CROSS=0`），实现 4 条 staple 同时精确因子分解为 3 重 `SU(2)` 卷积 `\widetilde Y_j(U_0)=(K_\beta*K_{\kappa_1}*K_{\kappa_2})(U_0 M_j)`。`e_0` 的直接 `O(\beta)` 外邻降至理论极限 **`2`** 条时间邻，四支 `n=2` 全部吸收进基准 vMF（`\lambda_{\rm HS}\ge 2.92`），无条件 `[T]` 窗口推进至 **`\beta < 0.414820`**（`3.733\times` `CF407`、`19.91\times` SZZ），在 `C2ATTACK-54` 旧边界 `0.3782` 处显式给 `m_L\ge 0.5535`。
2. **柱 1 新定理 1（`[T]`，§2.1）：Balaban 涂抹约束 `\ker(B_b^{\rm avg})` 的 `L`-一致纤维谱隙定理（8 行证明）。** 尽管 4D 规范场本身无质量，将细涨落限制在涂抹纤维 `\ker(B_b^{\rm avg})\cap\ker(d^\dagger)` 上即产生严格正且 `L`-一致的涨落质量隙：
   $$\lambda_{\min}^{\rm fiber}(b)\ \ge\ 4\sin^2\!\Big(\frac{\pi}{4b}\Big)\ >\ \frac{2}{b^2}\ >\ 0\qquad(\forall b\ge 2,\ \forall L=b L_c),$$
   实测精确值 `b=2: 2.0000\ge 0.5858`、`b=3: 1.0000\ge 0.2679`（对比细线块化 `B_b` 的 `O(b^{-3})` 坍缩：`0.8419\to 0.2603`）。这正是 Balaban 多尺度微扰涨落积分在 `L\to\infty` 保持 IR 有限的核心引擎。
3. **柱 1 新定理 2（`[T]`，§2.2）：4D `SU(2)` 恒磁通背景单圈顺磁/抗磁精确分解。** 在 4D 格点 YM 精确经典解 `F_{01}=B\,T_3`（`B=2\pi/L^2`）上，背景 Feynman 规范二次涨落算子精确裂为中性 `T_3` 扇区（等同 `U(1)`，单圈位移 `\equiv 0`）与带电 `T_\pm` 扇区（`(2,3)` 极化精确抵消 2 个鬼场，仅剩 `(0,1)` 极化的 Harper–Hofstadter + 自旋-1 顺磁劈裂 `E_B\pm 2\sin B`）。格点数值核对（`L=20`，`M:0.4\to 0.2`）：完整 `SU(2)` `\Delta\beta=-0.2819\to -\frac{11}{3\pi^2}\ln 2=-0.2575`（渐近自由），纯抗磁 `+0.0559\to +\frac{1}{3\pi^2}\ln 2=+0.0234`（符号相反），`U(1)` 精确为 `0`。

---

## §1 柱 2：交错蝴蝶 9 链块 `V_9^{\rm stag}(e_0)` 与无条件 `\beta < 0.414820`（`[T]`）

### 1.1 几何构造与零角 plaquette 引理（引理 1.1，`[T]`）

在自由时间边界的 `T^3_L\times[-T,T]`（`L\ge 4`）精确时间规范 `U_0\equiv I` 下，取中心空间链 `e_0=(0,0,0;\hat x,t)`（端点 `0=(0,0,0)` 与 `1=(1,0,0)`），构造**交错蝴蝶 9 链块**：
$$V_9^{\rm stag}(e_0):=\{e_0\}\cup B_{+y}\cup B_{-y}\cup B_{+z}\cup B_{-z},$$
其中：
- `B_{+y}=\{(0,0,0;\hat y),(0,1,0;\hat x)\}`、`B_{-y}=\{(0,-1,0;\hat y),(0,-1,0;\hat x)\}`（均仅含左端点 `0` 处的共线 `y`-链与对边 `x`-链）；
- `B_{+z}=\{(1,0,0;\hat z),(0,0,1;\hat x)\}`、`B_{-z}=\{(1,0,-1;\hat z),(0,0,-1;\hat x)\}`（均仅含右端点 `1` 处的共线 `z`-链与对边 `x`-链）。

**引理 1.1（零跨支 plaquette 与四支精确因子分解，`[T]`）.** 对一切 `L\ge 4`：
1. `V_9^{\rm stag}(e_0)` 中 9 条链两两互异；在全格点全部 plaquette 中，与 `V_9^{\rm stag}(e_0)` 交于 `\ge 2` 条链的 plaquette **有且仅有**含 `e_0` 的 4 张空间 plaquette `P_{\pm y},P_{\pm z}`（每张交于 3 条链 `{e_0}\cup B_j`，另 1 条侧链落在块外），**不存在任何耦合两支 `B_j,B_{j'}` 的角 plaquette**（`research/c2attack/c2attack55_verify.py` 在 `L=4,5,6` 完整遍历核对 `good_3link_staples=4, UNEXPECTED_CROSS=0`）。
2. 给定块外全部链位形 `U_{V^c}`，中心链 `U_0=U_{e_0}` 的精确条件边缘分布为四重精确乘积：
   $$\pi_{e_0}^{({\rm stag})}(dU_0\mid U_{V^c})\ \propto\ \exp\!\big(u_0\cdot A_0^{\rm temp}\big)\prod_{j\in\{+y,-y,+z,-z\}}\widetilde Y_j(U_0)\,dU_0,$$
   其中 `A_0^{\rm temp}` 仅含 `e_0` 的 **`2`** 条时间邻链，每支 `\widetilde Y_j(U_0)` 是精确 3 重 `SU(2)` 中心卷积 `(K_\beta*K_{\kappa_{j,1}}*K_{\kappa_{j,2}})(U_0 M_j)`：
   $$\widetilde Y_j(U_0)=1+\sum_{n=2}^\infty a_{j,n}\,\chi_n(\theta_j),\qquad a_{j,n}:=n\,u_n(\beta)\,u_n(\kappa_{j,1})\,u_n(\kappa_{j,2}),\qquad \kappa_{j,1},\kappa_{j,2}\le 5\beta,$$
   `M_{\pm y}=\hat m_{j,1}\hat m_{j,2}^\dagger v_{\pm y}^\dagger`、`M_{\pm z}=u_{\pm z}\hat m_{j,2}^\dagger\hat m_{j,3}^\dagger`（`v_{\pm y},u_{\pm z}` 为各 plaquette 留在块外的那条固定侧链）。

**证明.** 1：在顶点 `0` 处块内仅有共线的 `(0,0,0;\hat y)` 与 `(0,-1,0;\hat y)`，在顶点 `1` 处块内仅有共线的 `(1,0,0;\hat z)` 与 `(1,0,-1;\hat z)`，故 8 张 `yz` 角 plaquette 每张至多含 1 条块内链；对边 `x`-链在 `L\ge 4` 时两两相距 `\ge\sqrt{2}` 或 `2`，无共同 plaquette。2：由 1 知四支 `B_j` 给定 `U_0,U_{V^c}` 后完全独立；每支内两条链各属 3 张外部空间 plaquette（9 外邻）与 2 张时间 plaquette（2 外邻），总外场 `\kappa_{j,a}\le 5\beta`、外邻 `11` 条；按 `C2ATTACK-54` 引理 1.1 相同共轭平移即得 3 重中心卷积。∎

### 1.2 定理 1.2（`[T]`，无条件 4D 纯 `SU(2)` 质量隙新窗口 `\beta < 0.414820`）

将四支 `\widetilde Y_j` 的主导 `n=2` 项（`2a_{j,2}\cos\theta_j`）全部吸收进基准 vMF 测度 `\mu_{A_0^{\rm eff}}`（由 `C2ATTACK-53` 引理 1.1 保持 `\lambda_1(\mu_{A_0^{\rm eff}})\ge 3`），记 `\alpha(\beta):=4u_2(\beta)u_2(5\beta)^2`、`S_0(\beta):=\sum_{n\ge 3}n^2 u_n(\beta)u_n(5\beta)^2`、`\mathrm{osc}_R(\beta):=-(\log(1-\alpha)+\alpha)+\log\frac{1-\alpha+S_0}{1-\alpha-S_0}`，由 Holley–Stroock 得
$$\lambda_1\big(\pi_{e_0}^{({\rm stag})}\big)\ \ge\ \lambda_{\rm HS}(\beta):=3\exp\!\big(-4\,\mathrm{osc}_R(\beta)\big).$$
全部块外边界入射分为三类：
1. **`2` 条直接时间邻链**（`\Delta t=1`）：每条贡献 `\le\beta/\sqrt{\lambda_{\rm HS}(\lambda_{\rm HS}+1)}`；
2. **`4` 条块外固定侧链**（`v_{\pm y},u_{\pm z}`，`\Delta t=0`）：每条以单位测地速度旋转对应 `M_j`，按 `n=2` 线性项 + `n\ge 3` 余项估计得 `c_{\rm uv}(\beta)`；
3. **`4\times 2\times 11=88` 条外边界入射**（`72` 条 `\Delta t=0`，`16` 条 `\Delta t=1`）：每条以速度 `\beta` 扰动对应 `A_{j,a}`，由 `C2ATTACK-54` 引理 1.2 的 Bessel 单调性与尾界得 `c_{\rm ext}(\beta)`（完整无截断尾项公式见 `research/c2attack/c2attack55_verify.py` `compute_V9stag_bound`）。

**定理 1.2（`[T]`）.** 对一切 `\beta\in(0,\,0.414820)`，总块 Dobrushin 系数 `c_{V_9^{\rm stag}}(\beta)=c_{\rm spat}(\beta)+c_{\rm temp}(\beta)<1`，从而对**一切 `L\ge 4`**：
$$\boxed{\ \nu_{\beta,L}\Big(\big[0,\,m_{V_9^{\rm stag}}(\beta)\big)\Big)=0,\qquad m_L(\beta)\ \ge\ m_{V_9^{\rm stag}}(\beta):=\ln\!\left(\frac{1-c_{\rm spat}(\beta)}{c_{\rm temp}(\beta)}\right)\ >\ 0.\ }$$

**窗口演进总表（全部为无条件 4D 纯 `SU(2)` 质量隙 `[T]` 定理）**：

| 里程碑 | 机制 | 无条件 `[T]` 窗口 | 相对 `CF407` | 相对 SZZ |
|---|---|---|---|---|
| SZZ（CMP 400(2)） | 强耦合 LSI | `\beta < 0.020833`（`1/48`） | `0.19\times` | `1.00\times` |
| `CF407`+`AUDIT` | 单链 TV + Pinsker（18 邻） | `\beta < 0.111111`（`1/9`） | `1.00\times` | `5.33\times` |
| `C2ATTACK-53` | `S^3` 谱隙 + 测地 `W_1` + 时间规范（14 邻） | `\beta < 0.247436`（`\sqrt{3}/7`，`L\ge 2`） | `2.23\times` | `11.88\times` |
| `C2ATTACK-54` | `V_7` 双 staple 块（8 直接邻） | `\beta < 0.378173`（`L\ge 4`） | `3.40\times` | `18.15\times` |
| **本轮 `C2ATTACK-55`** | **`V_9^{\rm stag}` 交错蝴蝶块（2 直接邻，零角 plaquette）** | **`\beta < 0.414820`（`L\ge 4`）** | **`3.733\times`** | **`19.91\times`** |

显式下界示例（`\forall L\ge 4`）：`\beta=0.2474` 处 `m_L\ge 1.6702`；`\beta=0.3782`（`C2ATTACK-54` 旧边界）处 `m_L\ge 0.5535`；`\beta=0.4000` 处 `m_L\ge 0.2551`；`\beta=0.4100` 处 `m_L\ge 0.0892`。

---

## §2 柱 1：Balaban 涂抹纤维 `L`-一致谱隙定理与 4D `SU(2)` 单圈顺磁分解（`[T]`）

### 2.1 定理 2.1（`[T]`，Balaban 涂抹约束 `\ker(B_b^{\rm avg})` 的 `L`-一致纤维谱隙定理）

考虑 `T^4_L`（`L=b L_c`, `b\ge 2`）上 4D 自由 Maxwell 算子 `H_W` 限制到细横向涨落纤维空间
$$\mathcal F_b^{\rm avg}:=\big\{a:\ B_b^{\rm avg}a=0,\ d(k_s)^\dagger a_s=0\ \forall s\big\}.$$

**定理 2.1（`[T]`，8 行纯解析证明）.** 对一切整数 `b\ge 2`、一切 `L=b L_c` 与一切非零 `a\in\mathcal F_b^{\rm avg}`：
$$\boxed{\ \frac{\langle a,\,H_W a\rangle}{\|a\|^2}\ \ge\ 4\sin^2\!\Big(\frac{\pi}{4b}\Big)\ >\ \frac{2}{b^2}\ >\ 0.\ }$$

**证明.** 按粗动量 `K_c\in(-\pi,\pi]^4` 块对角化，在固定 `K_c` 的纤维上 `k_s=K_c/b+\frac{2\pi}{b}s`（`s\in\{0,\dots,b-1\}^4`），细横向条件给 `\langle a,H_W a\rangle=\sum_s |d(k_s)|^2\|a_s\|^2`。分两种情形：
1. **情形 1（`\max_\alpha|K_{c,\alpha}|\ge\pi/2`）**：对**所有** `s`（含 `s=0`），存在 `\alpha` 使 `|k_{s,\alpha}|\ge\frac{\pi}{2b}`（取模 `2\pi` 最小幅角），故 `|d(k_s)|^2\ge 4\sin^2(\frac{\pi}{4b})` 对一切 `s` 成立，从而 `\langle a,H_W a\rangle\ge 4\sin^2(\frac{\pi}{4b})\|a\|^2`。
2. **情形 2（`\max_\alpha|K_{c,\alpha}|<\pi/2`）**：
   - 对所有 `s\neq 0`，至少有一分量满足 `|k_{s,\alpha}|\ge\frac{2\pi-\pi/2}{b}=\frac{3\pi}{2b}`，故 `|d(k_s)|^2\ge 4\sin^2(\frac{3\pi}{4b})`。
   - 对 `s=0`，因 `|K_{c,\alpha}/2|<\pi/4`，由 `\frac{\sin u}{u}\ge\frac{\sin(\pi/4)}{\pi/4}=\frac{2\sqrt{2}}{\pi}` 得 Parseval 概率权 `p_\alpha(0)\ge\frac{8}{\pi^2}`（`\forall\alpha`），故 `b^2|b_{0,\mu}|^2=(\prod_\alpha p_\alpha(0))p_\mu(0)\ge(\frac{8}{\pi^2})^5`。
   - 由纤维约束 `b_{0,\mu}a_{0,\mu}=-\sum_{s\neq 0}b_{s,\mu}a_{s,\mu}`、Cauchy–Schwarz 及 `\sum_{\text{all }s}b^2|b_{s,\mu}|^2\le\sum_s\prod_\alpha p_\alpha(s_\alpha)=1` 得
     $$\|a_0\|^2\ \le\ \Big[\Big(\frac{\pi^2}{8}\Big)^5-1\Big]\sum_{s\neq 0}\|a_s\|^2\ \Longrightarrow\ \sum_{s\neq 0}\|a_s\|^2\ \ge\ \Big(\frac{8}{\pi^2}\Big)^5\|a\|^2.$$
   - 于是 `\langle a,H_W a\rangle\ge 4(\frac{8}{\pi^2})^5\sin^2(\frac{3\pi}{4b})\|a\|^2`。因对一切 `b\ge 2` 有 `\frac{\sin(3\theta)}{\sin\theta}=3-4\sin^2\theta\ge 3-4\sin^2(\frac{\pi}{8})=1+\sqrt{2}`，且 `(\frac{8}{\pi^2})^5(1+\sqrt{2})^2\approx 2.040>1`，即得 `\langle a,H_W a\rangle\ge 4\sin^2(\frac{\pi}{4b})\|a\|^2`。∎

**对比核验**（`research/c2attack/c2attack55_verify.py`）：
- Balaban 涂抹 `B_b^{\rm avg}`：`b=2` 精确最小纤维本征值 `2.000000 \ge 0.585786`；`b=3` 精确值 `1.000000 \ge 0.267949`（按 `O(1/b^2)` 稳定）。
- 细线乘积 `B_b`：`b=2` 为 `0.841905`、`b=3` 跌至 `0.260252`（按 `O(1/b^3)` 坍缩）。

### 2.2 命题 2.2（`[T]`，4D `SU(2)` 恒磁通背景单圈顺磁/抗磁分解）

在 `T^4_L` 上构造精确满足 4D 格点 Yang–Mills 运动方程的恒磁通 `SU(2)` 背景场 `U_1(x_0,x_1)=e^{i B x_0 T_3}`、`U_0(L-1,x_1)=e^{-i B L x_1 T_3}`（其余链 `=I`，`B=2\pi/L^2`，每张 `(0,1)` plaquette 磁通精确为 `e^{i B T_3}`）。在背景 Feynman 规范下，二次涨落算子按 `\mathfrak{su}(2)=\mathrm{span}(T_3)\oplus\mathrm{span}(T_+,T_-)` 精确对角化（`[T]`）：
1. **中性扇区 `T_3`**（`[T_3,T_3]=0`）：与 4D `U(1)` 自由光子完全相同，与 `B` 无关，单圈有效作用量位移 `\Delta\beta_{U(1)}\equiv 0`；
2. **带电扇区 `T_\pm`**（色荷 `q=\pm 1`）：`(2,3)` 两个横向胶子极化与 2 个 Faddeev–Popov 鬼场谱完全相同而精确抵消，净剩 `(0,1)` 两个极化的 2D Harper–Hofstadter + 自旋-1 顺磁劈裂算子 `E_B + e_\perp \pm 2\sin B`。

**格点核对**（`research/c2attack/c2attack55_verify.py`，将纤维 IR 截断 `M` 从 `0.4` 降至 `0.2`）：
- `L=16`：完整 `SU(2)` `\Delta\beta=-0.314978`，纯抗磁 `+0.090120`，`U(1)` `=0`；
- `L=20`：完整 `SU(2)` `\Delta\beta=-0.281907`（趋向连续单圈渐近自由精确值 `-\frac{11}{3\pi^2}\ln 2=-0.257512`），纯抗磁 `+0.055883`（趋向 `+\frac{1}{3\pi^2}\ln 2=+0.023410`，方向相反），`U(1)` 精确为 `0`。

这定量刻画了柱 1 的核心物理：涂抹约束 `\ker(B_b^{\rm avg})` 给出 `L`-一致 IR 截断 `M^2\ge 4\sin^2(\frac{\pi}{4b})`（定理 2.1），而带电胶子自旋-1 顺磁项 `-2i[F_{\mu\nu},\cdot]` 产生精确负位移 `-8b_0\ln b < 0`（区分 4D `SU(2)` 与 4D `U(1)`）。

---

## §3 核验与诚实边界（`AGENTS.md` §1、§3、§7）

| # | 工具 | 脚本 | 状态 / 峰值内存 / 耗时 | 结果 |
|---|---|---|---|---|
| 1 | `mem_guard.ps1` | `scratch/test_new_tools_55.py` | OK · `peak=70MB` · `3.9s` | 核对 `V_{13}` 几何、`B_b^{\rm avg}` 纤维谱隙与单圈顺磁分解 |
| 2 | `mem_guard.ps1` | `scratch/test_v13_corner_char.py` | OK · `peak=52MB` · `0.7s` | 发现并初测零角 plaquette 构造 |
| 3 | `mem_guard.ps1` | `research/c2attack/c2attack55_verify.py` | OK · `peak=70MB` · `2.4s` | `V_9^{\rm stag}` `UNEXPECTED_CROSS=0`（`L=4,5,6`）；`\beta<0.414820`；纤维谱隙 `2.000/1.000`；单圈 `-0.2819` vs `+0.0559` vs `0` |

**`TOOL-FAIL`：0。**

**当前未闭合的真正 `[U]` 边界**：
1. 柱 2：无条件 `[T]` 窗已连跳三档（`0.1111 \to 0.2474 \to 0.3782 \to \mathbf{0.414820}`），但中窗 `[0.414820,\ \beta_0]` 仍 `[U]`（跨过交叉区 `\beta\approx 2.2`–`2.5` 需要真正多尺度/集体变量级非微扰工具，非有限局部块所能到达）；
2. 柱 1：已具备 `B_b^{\rm avg}` 全 4D 谱等价、`b`-一致指数局域性、`L`-一致纤维谱隙、`Q_b^{\rm avg}` 规范协变/小场解析良定及单圈顺磁分解全套 `[T]` 骨架；尚缺多尺度非微扰大场 `R`-操作迭代与向固定 `\beta_0=O(1)` 落点的全局收敛证明（`[U]`）。
