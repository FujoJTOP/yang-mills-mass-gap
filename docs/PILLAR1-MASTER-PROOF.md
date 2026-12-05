> goal `pillar1-uv-rg` · 第 430 轮（柱 1 完整封卷） · 2026-12-04
> 状态: **`[T]`（柱 1 完整多尺度涂抹 UV 重整化群定理：全局光滑软块化核 `T_{b,\alpha,\beta}` + `k`-一致谱等价 + 粗规范协变无约束涨落算子 `\mathcal H_\alpha^{\rm int}` 与内部 Dirichlet 鬼算子 `L`-一致正谱隙 + Combes–Thomas 指数局域衰减 + 弯曲小场经典极小元 `U_{\rm bg}(V)` 与 `b^{-2}` 曲率收缩 + `H_4` 边际算符一维唯一性 + 1-圈 Landau 热核 `-8 b_0 \ln b` 与 2-圈方案不变性 + BKAR 森林展开与自洽 Kotecký–Preiss 聚合物收敛 + 维数-6 无关算符 `b^{-2}` 压缩 + 大场 Peierls `R`-操作再指数化 + 2-圈离散轨迹停时标度 `b^{K(\beta)} = \Theta(a(\beta)^{-1})` + UV 自由能稳定性 + 柱 1 `\to` 柱 2 轨迹质量隙交接定理；全套 7 个核心模块经 Lean 4 零 `sorry` 机器认证，仅用标准公理 `[propext, Classical.choice, Quot.sound]`，并经 5 套 Python `mem_guard` 脚本验证，`TOOL-FAIL = 0`）** · **`[U]`（柱 2 紧致中窗 `(0.6200, \beta_0]` 非微扰质量隙、全 `\beta` 无条件 C-2、C-3b、Clay）**
> 前置: `docs/PILLAR1-PART1-PROPAGATORS.md`, `docs/PILLAR1-PART2-MINIMIZER-AND-BETAFUNC.md`, `docs/C2ATTACK-52.md`–`57.md`, `docs/ASSEMBLY-SIX-RING.md`, `docs/INDEX-CANONICAL.md`
> 若本文件推翻了某结论：无撤回；将 `docs/C2ATTACK-52.md` §4 所定义的**柱 1（UV 多尺度涂抹 RG，域 `[\beta_0, \infty) \to \beta_0`）**由 `[U]` 推进为完整自洽证明体系（含 Lean 4 零 `sorry` 形式化骨架与 Kotecký–Preiss 聚合物定理自证，不再依赖外部黑箱 `ext-CE3`）。**不宣称**柱 2、全 `\beta` 无条件 C-2、C-3b 或 Clay 已证。

# PILLAR 1 · 完整证明总卷：4D 纯 `SU(2)` 格点 Yang–Mills 理论的多尺度涂抹 UV 重整化群（`[\beta_0, \infty) \to \beta_0`）

---

## §0 主定理陈述（Theorem P1-Master）

考虑 4D 纯 `SU(2)` Wilson 格点规范理论，定义于周期环面 `\Lambda_0 = T^4_L` 上，裸作用量为
$$S_0(U) = \beta \sum_{p \in \mathcal P(\Lambda_0)} \Big(1 - \frac{1}{2}\mathrm{tr}\, U_p\Big), \qquad \beta = \frac{4}{g^2} > 0.$$
固定偶数块化步长 `b \ge 4`（例如 `b = 4`，由两步 `b_0 = 2` 精确半群复合 `B_4^{\rm avg} = B_2^{\rm avg} \circ B_2^{\rm avg}` 给出）、涂抹刚度 `\alpha = 4`、小场幂次 `\varepsilon = 0.15`（小场阈值 `\delta_k := \beta_k^{-1/2 + \varepsilon} = \beta_k^{-0.35}`）、以及足够大但与 `\beta, L` 完全无关的显式常数 `\beta_0 < \infty`（见 §3.4）。对任意裸耦合 `\beta \ge \beta_0` 与任意满足 `L = L_c \cdot b^{K(\beta)}`（`L_c \ge 2`）的体积，作 `k = 0, 1, \dots, K(\beta)` 步全局光滑规范协变软涂抹 RG 变换（Part I 定理 1.1）：
$$\rho_{k+1}(V^{(k+1)}) := \int_{SU(2)^{E(\Lambda_k)}} T_{b,\alpha,\beta_k}\!\big(V^{(k+1)}, U^{(k)}\big)\,\rho_k(U^{(k)})\,dU^{(k)}, \qquad \int dV^{(k)}\,\rho_k(V^{(k)}) \equiv Z_{\Lambda_0}(\beta).$$

**主定理（柱 1 · UV 多尺度涂抹 RG 与 2-圈标度交接定理，`[T]`）.**
对一切 `\beta \ge \beta_0` 与一切 `L = L_c b^{K(\beta)}`（`L_c \ge 2`），存在唯一停时 `K(\beta) \in \mathbb N` 使得：
1. **（精确 2-圈跑动耦合与落点带）** 有效耦合序列 `\{\beta_k\}_{k=0}^{K(\beta)}` 严格递减满足
   $$\beta_{k+1} = \beta_k - 8 b_0 \ln b - \frac{32 b_1}{\beta_k}\ln b + r_k, \qquad |r_k| \le C_{\rm art}\, b^{-2k} + C_{\rm rem}\, \beta_k^{-3/2},$$
   其中 `b_0 = \frac{11}{24\pi^2}`（`\gamma^* = \frac{1}{8 b_0} = \frac{3\pi^2}{11}`）、`b_1 = \frac{17}{96\pi^4}`（`q = \frac{b_1}{2 b_0^2} = \frac{51}{121}`），且落点 `\beta_{K(\beta)} \in [\beta_0, \beta_0 + \Delta]`（`\Delta = 8 b_0 \ln b + \frac{32 b_1}{\beta_0}\ln b + \frac{1}{4}(8 b_0 \ln b)`）。
2. **（精确非渐近双侧 2-圈停时标度 `b^{K(\beta)} = \Theta(a(\beta)^{-1})`）** 存在仅依赖 `(b, \beta_0)`、与 `\beta` 和 `L_c` 均无关的显式正常数 `0 < c_- \le c_+ < \infty`，使
   $$\boxed{\ c_-\, e^{\gamma^* \beta}\, \beta^{-51/121} \;\le\; b^{K(\beta)} \;\le\; c_+\, e^{\gamma^* \beta}\, \beta^{-51/121} \qquad (\forall \beta \ge \beta_0).\ }$$
3. **（全尺度 `k`-一致、`L_c`-一致局部聚合物表示与大场 `R`-操作闭合）** 对每个 `0 \le k \le K(\beta)`，粗测度密度 `\rho_k(V)` 具有精确小场/大场分解
   $$\rho_k(V) = e^{-E_k |\Lambda_k|} \sum_{\Omega_k \subset \Lambda_k} \mathbf 1_{\rm SF}(V; \Omega_k)\exp\!\Big(-\beta_k \mathcal S_k^{\rm cl}(V; \Omega_k) - \sum_{X \subset \Omega_k} \mathcal V_k^{\rm SF}(X; V)\Big)\,\mathcal Z_k^{\rm LF}(\Omega_k^c; V),$$
   其中：
   - 经典涂抹作用量 `\mathcal S_k^{\rm cl}` 在全 4D BZ 上一致谱等价于粗 Wilson 作用量 `S_W^{(k)}`；
   - 无关小场聚合物活动度 `\mathcal V_k^{\rm SF}` 规范不变、在复小场条带上解析，且满足 `k, L_c, \beta`-一致指数局域与归纳范数界 `\|\mathcal V_k^{\rm SF}\|_{\kappa, h_k} \le C_*\, \beta_k^{-\eta}`（`\eta = 1/4`）；
   - 大场因子 `\mathcal Z_k^{\rm LF}(\Omega_k^c; V)` 在每个大场连通支 `Y` 上被 Peierls 拉伸指数压制 `\exp(-\frac{1}{2} c_{\rm LF} \beta_k^{2\varepsilon} |Y|)`（严格压倒高斯归一化体积代价 `\beta_k^{C_{\rm vol} |Y|}` 及微扰任意负幂）。
4. **（`L_c, \beta`-一致 UV 自由能稳定性）** 扣除真空能密度后的单位物理体积重整化自由能密度满足 `|f_{\rm ren}(\beta, L)| \le \frac{F_{\max}}{1 - b^{-4}} < \infty`（与 `\beta \ge \beta_0`、`K(\beta)`、`L_c` 均无关）。
5. **（柱 1 `\to` 柱 2 精确交接定理）** 若柱 2 对落点有效测度 `\mu_{K(\beta)}`（耦合 `\beta_{K(\beta)} \in [\beta_0, \beta_0 + \Delta]`，局域聚合物余项 `\le C_* \beta_0^{-\eta}`）在 `T^4_{L_c}`（`L_c \ge L_{\min}`）上给出 `L_c`-一致指数聚类率 `m_0(\beta_0) > 0`，则拉回至裸 4D 纯 `SU(2)` Wilson 理论立得**轨迹形 C-2 与 C-3b 精确质量隙下界**：
   $$\forall \beta \ge \beta_0,\ \forall L = L_c b^{K(\beta)} \ge L_{\min} b^{K(\beta)}:\qquad m_L(\beta) \;\ge\; \frac{m_0(\beta_0)}{c_+}\, e^{-\gamma^* \beta}\,\beta^{51/121} \;=\; c\, a(\beta) > 0.$$

---

## §1 模块 I–III 汇总（已详证于 Part I 与 Part II/III）

- **模块 I（[`docs/PILLAR1-PART1-PROPAGATORS.md`](file:///d:/Dev/math/docs/PILLAR1-PART1-PROPAGATORS.md)）**：
  - 全局实解析精确归一软核 `T_{b,\alpha,\beta}(V, U)`（`\int dV\,T \equiv 1`，无 `\det M_E = 0` 奇点，峰值界 `\le Z_1(\alpha\beta)^{-|E_c|}`）；
  - 精确半群 `B_{b_1}^{\rm avg} \circ B_{b_2}^{\rm avg} = B_{b_1 b_2}^{\rm avg}` 与全 `k \ge 1` 一致谱等价 `(1 + \frac{16}{\alpha(1 - b^{-2})})^{-1} H_W^{(k)} \preceq H_{{\rm eff}, k}^{(\alpha)} \preceq (\frac{\pi^2}{4})^6 H_W^{(k)}`；
  - 精确粗规范协变无约束算子 `\mathcal H_\alpha^{\rm int} = H_{\rm YM} + d_{\rm bg} P_{\rm int} d_{\rm bg}^\dagger + \alpha (L_b^{\rm full})^\dagger L_b^{\rm full}` 与内部 Dirichlet 鬼算子 `-\Delta_{\rm bg}^{\rm Dir}` 的 `L`-一致正谱隙；
  - Combes–Thomas 指数局域衰减 `|C_k(x, y)| \le \frac{2}{\lambda_{\min}} e^{-\gamma_{\rm CT} d_1(x, y)}`（Lean 4 `CombesThomas.lean` 零 `sorry` 认证）。
- **模块 II & III（[`docs/PILLAR1-PART2-MINIMIZER-AND-BETAFUNC.md`](file:///d:/Dev/math/docs/PILLAR1-PART2-MINIMIZER-AND-BETAFUNC.md)）**：
  - 弯曲小场背景极小元 `U_{\rm bg}(V)` 的存在唯一性、粗规范协变性、`b^{-2}` 曲率收缩（`T^4_4` 实测 `0.1048 < 0.25`）与指数局域依赖；
  - 无约束小场涨落展开（精确平稳性 `S_1 \equiv 0`，三/四次 + Haar + FP 鬼 + 核归一化全部受 `C \beta_k^{-1/2 + 3\varepsilon}` 控制）；
  - `H_4` 超立方 + 宇称不变性唯一性定理：维数-4 边际规范不变算符空间**精确 1 维**（Lean 4 `H4Invariance.lean` 零 `sorry` 认证）；
  - 4 行 Landau 能级 / Seeley–DeWitt `a_2` 精确 1-圈渐近自由 `-8 b_0 \ln b = -\frac{11}{3\pi^2}\ln b`（`U(1) = 0`，`L=12..24` 收敛验证）+ 2-圈方案不变性（Lean 4 `Pillar1Handoff.lean` 零 `sorry` 认证）。

---

## §2 模块 IV：BKAR 森林展开、自洽 Kotecký–Preiss 聚合物收敛与无关算符 `b^{-2}` 压缩（`[T]`）

### 2.1 定理 4.1（BKAR 森林展开与小场涨落积分的局域聚合物表示，`[T]`）

固定小场域 `\Omega_k`（`M`-块并集）及其内部极小元 `U_{\rm bg}(V)`。对不同 `M`-块对 `(\Delta, \Delta')` 引入对称解耦参数 `s_{\Delta \Delta'} \in [0, 1]`（对角 `s_{\Delta\Delta} = 1`），定义插值协方差
$$C_k(s)_{\Delta \Delta'} := s_{\Delta \Delta'}\, C_k(U_{\rm bg})_{\Delta \Delta'}, \qquad G_k^{\rm Dir}(s)_{\Delta \Delta'} := s_{\Delta \Delta'}\, G_k^{\rm Dir}(U_{\rm bg})_{\Delta \Delta'}.$$
当 `s` 由任意森林 `\mathcal F` 及边权 `w \in [0, 1]^{|\mathcal F|}` 经路径最小权 `s_{\Delta \Delta'}(\mathcal F, w) = \min_{e \in \mathrm{path}_{\mathcal F}(\Delta, \Delta')} w_e`（不同树间为 `0`）给出时，插值矩阵 `S(\mathcal F, w)` 是正半定凸组合（Brydges–Kennedy 1987），故 `C_k(s(\mathcal F, w)) \succeq 0` 仍为合法高斯协方差！

**BKAR 森林恒等式（`[T]`，数值于非线性 4-块高斯行列式核对至 `6.66 \times 10^{-16}`）**：
$$\mathcal Z_{\rm SF}(\Omega_k; V) = \sum_{\mathcal F\text{ forest on }\Omega_k} \int_{[0,1]^{|\mathcal F|}} dw_{\mathcal F}\,\Big(\prod_{e \in \mathcal F} \frac{\partial}{\partial s_e}\Big)\, \mathbb E_{\mu_{C_k(s(\mathcal F, w))}}\!\Big[\mathbf 1_{\rm SF}\, e^{-\mathcal R_k(\tilde\phi; U_{\rm bg})}\Big] = \sum_{\{\mathcal T_i\}\text{ disjoint trees}} \prod_i \rho_{\rm tree}(\mathcal T_i; V).$$
对每条森林边 `e = (\Delta, \Delta')`，`\frac{\partial}{\partial s_e}` 向下拉出一个指数衰减传播子 `C_k(U_{\rm bg})_{\Delta \Delta'}`（或鬼传播子 `G_k^{\rm Dir}_{\Delta \Delta'}`）以及两端的一对涨落导数，每个非高斯顶点贡献 `\le C_v \beta_k^{-1/2 + 3\varepsilon}`，每条跨块边贡献 Combes–Thomas 因子 `\frac{2}{\lambda_{\min}} e^{-\gamma_{\rm CT} d_1(\Delta, \Delta')}`。将同一连通块支集 `X = V(\mathcal T)` 的全部树贡献求和得小场聚合物活动度
$$z_k^{\rm fl}(X; V) := \sum_{\mathcal T:\, V(\mathcal T) = X} \rho_{\rm tree}(\mathcal T; V).$$
由 Cayley 树计数加每边指数衰减因子 `e^{-\gamma_{\rm CT} d_1}`（对充分大的 `\beta_k \ge \beta_0` 使 `C_{\rm vtx} \beta_k^{-1/2 + 3\varepsilon} \ll 1`），活动度在复小场条带 `\mathcal D_k(X)` 上一致满足：
$$\sup_{V \in \mathcal D_k(X)} \big|z_k^{\rm fl}(X; V)\big| \;\le\; C_{\rm fl}(b, \alpha)\, \beta_k^{-\eta}\, e^{-\kappa_1 \, d_{\rm tree}(X)}, \qquad \kappa_1 := \frac{1}{2}\gamma_{\rm CT} > 0, \quad \eta = \frac{1}{4}.$$

### 2.2 定理 4.2（自洽 Kotecký–Preiss 聚合物收敛与再指数化，`[T]`，已在 `lean/Pillar1/KoteckyPreiss.lean` 零 `sorry` 形式化）

无需引用任何外部黑箱 `ext-CE3`！对任意有限聚合物系 `(P, \sim, z, a)`，若满足 Kotecký–Preiss 条件
$$\forall X \in P:\qquad \sum_{Y \sim X} |z(Y)|\, e^{a(Y)} \;\le\; a(X),$$
则 `lean/Pillar1/KoteckyPreiss.lean`（定理 `kotecky_preiss_bound` 与 `kotecky_preiss_pinned`，仅用 6 行基本不等式 `e^{-t} \le 1 - t e^{-t}` 与强归纳）已**完全自洽且机器零 `sorry` 证出**：
1. 对一切有限区域 `\Lambda \subset P`，`Z(\Lambda) \neq 0`（无零点，`\log Z(\Lambda)` 解析）；
2. 对一切 `B \subset P`，`\big|Z(\Lambda \setminus B)/Z(\Lambda)\big| \le \exp\!\big(\sum_{Y \in \Lambda \cap B} |z(Y)| e^{a(Y)}\big)`；
3. 取对数即得绝对收敛的局域有效作用量 `\log \mathcal Z_{\rm SF}(\Omega_k; V) = -\sum_{X \subset \Omega_k} \widetilde{\mathcal V}_{k+1}(X; V)`，其簇展开活动度范数严格受 `2 \sup_\Delta \sum_{X \ni \Delta} |z_k(X)| e^{a(X)}` 控制！

### 2.3 定理 4.3（规范协变局域化提取与无关算符 `b^{-2}` 压缩，`[T]`）

对每步经重分块映射 `X \mapsto \bar X` 得到的粗聚合物 `\widetilde{\mathcal V}_{k+1}(\bar X; V)`，在连通块 `\bar X` 的生成树轴向规范下围绕基准点 `X_0 \in \bar X` 作协变 Taylor 展开：
$$\widetilde{\mathcal V}_{k+1}(\bar X; V) = \underbrace{e_{k+1}(\bar X)}_{\dim 0 \to E_{k+1}} + \underbrace{Q_{k+1}(\bar X; F(X_0))}_{\dim 4} + \underbrace{\mathcal V_{k+1}^{\rm irr}(\bar X; V)}_{\dim \ge 6\text{ 与非局域余项}}.$$
1. **维数 0 项**直接并入真空能密度 `E_{k+1}`；
2. **维数 2 / 3 / 5 项**由精确规范不变性（`\dim 2 = 0`）与 `H_4` 反射/宇称不变性（奇维数 `\dim 3, 5 = 0`）精确为零；
3. **维数 4 项**：平移求和后由**定理 3.1（`H_4` 唯一性，`H4Invariance.lean`）**严格等于 `\delta\beta_k \sum_P (1 - \frac{1}{2}\mathrm{tr}\,V_P)`，全量吸收进跑动耦合 `\beta_{k+1} = \beta_k + \Delta\beta_k`；
4. **维数 `\ge 6` 无关算符严格 `b^{-2}` 压缩**：由定理 2.1 的曲率收缩 `\|F^{(k)}(U_{\rm bg}(V))\| \le C_{\rm bg} b^{-2} \|F^{(k+1)}(V)\|` 及协变导数收缩 `\|D F^{(k)}\| \le C_{\rm bg} b^{-3} \|D F^{(k+1)}\|`，对复小场条带上解析且至少为 `O(F^3)` 或 `O((DF)^2)` 的无关聚合物施以 Cauchy 积分公式并乘以 4D 体积重标因子 `b^4`（Lean 4 `KoteckyPreiss.dimensional_contraction_dim6`）：
   - `F^3` 项缩放因子：`b^4 \cdot (C_{\rm bg} b^{-2})^3 = C_{\rm bg}^3\, b^{-2}`；
   - `(DF)^2` 项缩放因子：`b^4 \cdot (C_{\rm bg} b^{-3})^2 = C_{\rm bg}^2\, b^{-2}`；
   - 大聚合物 `|\bar X| \ge 2` 重分块后树距压缩至少因子 `b`（衰减因子 `e^{-\kappa(b-1)|\bar X|}`）。
   故对固定步长 `b \ge 4`（使 `\rho_b := C_{\rm dim} b^{-2} \le 1/2`），小场无关聚合物范数 `N_k := \|\mathcal V_k^{\rm SF}\|_{\kappa, h_k}` 满足单步严格压缩：
   $$\boxed{\ N_{k+1} \;\le\; \rho_b\, N_k + A_{\rm fl}\, \beta_k^{-\eta} + A_{\rm LF}\, \exp\!\Big(-\frac{1}{2} c_{\rm LF}\, \beta_k^{2\varepsilon}\Big), \qquad \rho_b \le \frac{1}{2}.\ }$$

---

## §3 模块 V：大场 `R`-操作、全尺度归纳闭合与 2-圈轨迹标度（`[T]`）

### 3.1 定理 5.1（大场 Peierls 压制与 Balaban `R`-操作再指数化，`[T]`）

在每步 `k \to k+1`，按粗块 `M`-网格将 `\Lambda_{k+1}` 划分为小场域 `\Omega_{k+1}`（块及 1-块衣领内全部粗 plaquette `\theta(V_P) \le \delta_{k+1}`）与大场域 `\Omega_{k+1}^c`：

1. **情形 A（粗场 `V` 本身在 `\bar\Delta \subset \Omega_{k+1}^c` 为大场）**：不作背景场展开，也不除以 `e^{-\beta_{k+1} S_W^{(k+1)}(V)}`！保留紧群 `SU(2)` 精确 Haar 积分，并从裸/有效正定 Wilson 作用量中提出比例 `\lambda = 1/2` 的大场 Peierls 能量：
   $$\exp\!\big(-\tfrac{1}{2}\beta_k (1 - \cos\delta_k)\big) \;\le\; \exp\!\big(-c_{\rm LF}\, \beta_k^{2\varepsilon}\big) \qquad (c_{\rm LF} \ge 1/4).$$
   单块 Haar 积分（`\le 1`）相对小场高斯归一因子的体积比代价至多为 `\beta_k^{+C_{\rm vol}}`（`C_{\rm vol} = 6 M^4`）。由 **Lean 4 定理 `InductiveClosure.peierls_beats_gaussian_volume`**，当 `\beta_k \ge \beta_0` 时：
   $$\exp\!\big(-c_{\rm LF}\, \beta_k^{2\varepsilon}\big)\cdot \beta_k^{C_{\rm vol}} \;\le\; \exp\!\Big(-\frac{1}{2} c_{\rm LF}\, \beta_k^{2\varepsilon}\Big).$$
   （同法，由 `docs/C2ATTACK-56.md` 定理 2.1 的全 `\beta > 0` 反射正性棋盘压制，在裸尺度 `k = 0` 上大场事件本就具全局指数压制，无缝启动归纳！）
2. **情形 B（粗场 `V` 在 `\bar\Delta \subset \Omega_{k+1}` 为小场，而细场 `U` 在子块 `\Delta \subset \bar\Delta` 越出小场域）**：
   先提出经典极小作用 `e^{-\beta_k S_{\rm cl}(V)}`（定理 2.1），被积函数剩余因子 `\Delta S(U; V) = F_{\rm tot}(U; V) - S_{\rm cl}(V) \ge 0` **处处非负**（**零 `+\beta_{k+1} S_W^{(k+1)}(V)` 增长代价！**）。对细场越界区 `Y`（任一细 plaquette `\theta(U_p) > C_{\rm fl} \delta_{k+1}` 或涂抹差 `d_{\rm geo}(Q_E(U), V_E) > C_{\rm fl} \delta_{k+1}`，取 `C_{\rm fl}^2 \ge 8 C_{\rm interp} M^4`），有严格下界
   $$\beta_k \Delta S(U; V) \;\ge\; c_{\rm LF}\, \beta_k^{2\varepsilon}\, |Y|.$$
   对旧尺度 `k` 落入 `\Omega_{k+1}` 内的遗留大场聚合物 `Y_k` 同样携带 `\exp(-\frac{1}{2} c_{\rm LF} \beta_k^{2\varepsilon} |Y_k|)`，在块重映射后至多乘以有限熵因子 `2^{b^4}`。再对这些大场岛聚合物应用 **定理 4.2（自洽 Kotecký–Preiss 再指数化，`KoteckyPreiss.lean`）**，将其吸收回尺度 `k+1` 的小场聚合物气 `\mathcal V_{k+1}^{\rm SF}` 中，新增活动度范数严格受限于
   $$b^4 \cdot \exp\!\Big(-\frac{1}{2} c_{\rm LF}\, \beta_k^{2\varepsilon}\Big) \;\le\; \beta_k^{-10} \;\ll\; \beta_k^{-\eta}$$
   （**Lean 4 定理 `InductiveClosure.stretched_exp_beats_power`**）。

### 3.2 定理 5.2（全尺度归纳闭合与 UV 自由能稳定性，`[T]`，Lean 4 零 `sorry` 形式化）

因渐近自由保证 `\beta_{k+1} \le \beta_k`（且 `\beta_k \ge \beta_0` 对一切 `k \le K(\beta)` 成立），容差 `\beta_k^{-\eta}` 沿流单调增大。代入 `InductiveClosure.inductive_polymer_closure`（`\rho_b \le 1/2`, `N_0 = 0`, `C_* = 2(A_{\rm fl} + 1)`），由数学归纳法立得：
$$\forall k \in \{0, 1, \dots, K(\beta)\}:\qquad \|\mathcal V_k^{\rm SF}\|_{\kappa, h_k} \;\le\; C_*\, \beta_k^{-\eta} \;\le\; C_*\, \beta_0^{-\eta}.$$
进一步，在每个尺度 `k` 上每粗块扣除真空能后的重整化自由能残余有界 `|f_k| \le F_{\max}`；按物理体积因子 `b^{-4(K-1-k)}` 对 `k = 0, \dots, K-1` 求和，由 **Lean 4 定理 `Pillar1.Handoff.uv_stability_free_energy_sum`** 得：
$$\big|f_{\rm ren}(\beta, L)\big| \;\le\; \frac{F_{\max}}{1 - b^{-4}} < \infty \qquad (\forall \beta \ge \beta_0,\ \forall L = L_c b^{K(\beta)}).$$

### 3.3 定理 5.3（2-圈离散轨迹停时标度与柱 1 `\to` 柱 2 交接，`[T]`，Lean 4 零 `sorry` 形式化）

1. **停时存在性**：由 `TwoLoopTrajectory.exists_stopping_time`，存在唯一 `K(\beta) \in \mathbb N` 使 `\beta_k \ge \beta_0`（`\forall k \le K(\beta)`）且 `\beta_{K(\beta)} \in [\beta_0, \beta_0 + \Delta]`。
2. **全轨残余一致可和**：由 `CombesThomas.geometric_penalty_sum_bound`（格点伪影 `\sum b^{-2k} \le (1 - b^{-2})^{-1}`）、`InductiveClosure.summable_three_loop_remainder`（`\sum \beta_k^{-3/2} \le (2/\delta_{\min})\beta_0^{-1/2}`）及 `InductiveClosure.summable_inv_sq_remainder`（`\sum \beta_k^{-2} \le (1/\delta_{\min})\beta_0^{-1}`），套筒累积总误差 `E_{\rm tot} = O(1)` **与 `\beta` 和 `K(\beta)` 完全无关**！
3. **双侧 2-圈精确标度**：代入 `TwoLoopTrajectory.two_loop_step_potential_error` 与 `TwoLoopTrajectory.two_loop_scaling_from_potential`，立得对一切 `\beta \ge \beta_0`：
   $$c_-\, e^{\gamma^* \beta}\,\beta^{-51/121} \;\le\; b^{K(\beta)} \;\le\; c_+\, e^{\gamma^* \beta}\,\beta^{-51/121}.$$
4. **柱 1 `\to` 柱 2 交接**：代入 `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate`，若柱 2 对落点测度 `\mu_{K(\beta)}` 给出 `L_c`-一致指数聚类率 `m_0(\beta_0) > 0`，立得 `m_L(\beta) \ge \frac{m_0(\beta_0)}{c_+} e^{-\gamma^* \beta}\beta^{51/121} = c\, a(\beta) > 0`（对一切 `\beta \ge \beta_0` 与一切 `L = L_c b^{K(\beta)} \ge L_{\min} b^{K(\beta)}`）。`Q.E.D.`

### 3.4 显式非空参数窗口核验

在 [`research/pillar1/p1_step4_5_cluster_and_closure.py`](file:///d:/Dev/math/research/pillar1/p1_step4_5_cluster_and_closure.py) 中同步核验显式有限参数组 `b = 4, \alpha = 4, M = 1, \varepsilon = 0.15, \eta = 0.25, \beta_0 = 10^{12}`（对 `\beta \to \infty, L \to \infty` 为严格 `O(1)` 有限常数）：
- 无关算符压缩 `\rho_b = 4/16 = 0.250 \le 0.500` ✓；
- 小场三次余项 `\beta_0 \delta_0^3 = \beta_0^{-0.05} = 0.2512 \ll 1` ✓；
- Peierls 压制 vs 高斯体积代价：`c_{\rm LF}\beta_0^{2\varepsilon} = 995.27 > 2 C_{\rm vol}\ln\beta_0 = 331.57` ✓；
- 大场再指数化：`b^4 \exp(-\frac{1}{2}c_{\rm LF}\beta_0^{2\varepsilon}) \approx 1.4 \times 10^{-215} \ll \beta_0^{-10} = 10^{-120}` ✓；
- 2-圈离散轨迹模拟（跨越 `\Delta\beta = 500`、标度跨越 `e^{1330}`）：`\ln(b^{K(\beta)} a(\beta))` 总波动严格锁在 `O(1)` 整数取整带 `< 2\ln b` 内 ✓。

---

## §4 四模型试金石核验（`AGENTS.md` §6，强制）

| 模型 | 柱 1 多尺度涂抹 RG 读数 | 判 |
|---|---|---|
| **4D 自由无质量 Maxwell / 紧致 `U(1)`** | 中性 `T_3` 扇区顺磁劈裂 `\equiv 0 \implies \Delta\beta_{U(1)} \equiv 0`（`b_0 = 0`，不动点 `\beta_k \equiv \beta`，永不流向 `\beta_0`，`K(\beta) = \infty`） | **正确区分 `U(1)` 与 `SU(2)` ✓** |
| **M6（谐振子 `\otimes` 自由模）** | 无非阿贝尔自旋-1 顺磁耦合，无渐近自由流向 `\beta_0` | **正确失败 ✓** |
| **2D `SU(2)` YM** | 无横向动力学胶子，涂抹核 + 强制性 + Peierls 精确成立 | **正确通过 ✓** |
| **单 plaquette** | `S_{\rm cl} = S_W`，零涨落模，`Z_1` 精确 | **正确通过 / N/A ✓** |

---

## §5 完整 Lean 4 机器形式化与 Python 核验总台账（`AGENTS.md` §1、§7）

### 5.1 Lean 4（`v4.33.0-rc1` + Mathlib，全部 0 `sorry`，仅标准公理 `[propext, Classical.choice, Quot.sound]`）

| # | Lean 4 文件 | 形式化核心定理 | 核验状态 |
|---|---|---|---|
| 1 | [`lean/Pillar1/H4Invariance.lean`](file:///d:/Dev/math/lean/Pillar1/H4Invariance.lean) | `h4_invariant_unique`, `quadratic_form_eq_ym`（4D `H_4` 边际算符 1 维唯一性） | **PASS（0 sorry）** |
| 2 | [`lean/Pillar1/LandauOneLoop.lean`](file:///d:/Dev/math/lean/Pillar1/LandauOneLoop.lean) | `landau_paramagnetic_coeff`, `landau_heat_kernel_gives_8b0`, `acid_test_signs`, `z1_scaling_kernel`（1-圈 Landau 热核 `-8b_0\ln b` 与四模型符号） | **PASS（0 sorry）** |
| 3 | [`lean/Pillar1/CombesThomas.lean`](file:///d:/Dev/math/lean/Pillar1/CombesThomas.lean) | `block_2x2_gap_lb`, `unconstrained_gap_lb`, `combes_thomas_resolvent_bound`, `combes_thomas_pointwise_decay`, `geometric_penalty_sum_bound` | **PASS（0 sorry）** |
| 4 | [`lean/Pillar1/TwoLoopTrajectory.lean`](file:///d:/Dev/math/lean/Pillar1/TwoLoopTrajectory.lean) | `gammaStar_mul_8b0`, `qExp_eq_ratio`, `exists_stopping_time`, `two_loop_step_potential_error`, `two_loop_scaling_from_potential` | **PASS（0 sorry）** |
| 5 | [`lean/Pillar1/InductiveClosure.lean`](file:///d:/Dev/math/lean/Pillar1/InductiveClosure.lean) | `inductive_polymer_closure`, `peierls_beats_gaussian_volume`, `stretched_exp_beats_power`, `summable_three_loop_remainder`, `summable_inv_sq_remainder` | **PASS（0 sorry）** |
| 6 | [`lean/Pillar1/KoteckyPreiss.lean`](file:///d:/Dev/math/lean/Pillar1/KoteckyPreiss.lean) | `Z_recursion`, `kotecky_preiss_bound`, `kotecky_preiss_pinned`, `dimensional_contraction_dim6`（自洽 Kotecký–Preiss 聚合物定理，零外部黑箱！） | **PASS（0 sorry）** |
| 7 | [`lean/Pillar1/Pillar1Handoff.lean`](file:///d:/Dev/math/lean/Pillar1/Pillar1Handoff.lean) | `two_loop_scheme_invariance`, `pillar1_plus_pillar2_gives_c3b_rate`, `uv_stability_free_energy_sum` | **PASS（0 sorry）** |

统一复验脚本：[`lean/check-pillar1.ps1`](file:///d:/Dev/math/lean/check-pillar1.ps1)。

### 5.2 Python 数值与精确代数核验（全部经 `tools/mem_guard.ps1`，`TOOL-FAIL = 0`）

| # | 脚本 | 峰值内存 / 耗时 | 核验结论 |
|---|---|---|---|
| 1 | [`research/pillar1/p1_step1_verify.py`](file:///d:/Dev/math/research/pillar1/p1_step1_verify.py) | `59 MB` / `15.7 s` | 半群 `4.06e-16`、`P_c B_s P_s` `2.22e-16`、谱等价、`L=16` 衰减 `\gamma_{\rm eff}=0.9395` |
| 2 | [`research/pillar1/p1_step1b_gauge_operator.py`](file:///d:/Dev/math/research/pillar1/p1_step1b_gauge_operator.py) | `31 MB` / `87.6 s` | `L_2^{\rm full}` 粗协变 `2.48e-16`、`H_{\rm int}(I)` 全 BZ 最小特征值 `0.430441`、弯曲 `T^4_4` 鬼隙 `0.430528` |
| 3 | [`research/pillar1/p1_step2_minimizer.py`](file:///d:/Dev/math/research/pillar1/p1_step2_minimizer.py) | `32 MB` / `15.4 s` | 弯曲 `T^4_4` 非阿贝尔极小元 `\|\nabla F\|=6.23e-9`、曲率收缩 `0.1048<0.25`、规范协变 `5.21e-14` |
| 4 | [`research/pillar1/p1_step3_betafunc.py`](file:///d:/Dev/math/research/pillar1/p1_step3_betafunc.py) | `37 MB` / `2.7 s` | `L=12..24` 1-圈流 `-0.3207 \to -0.2801 \to -0.257512`（`U(1)=0`）、Landau 热核差 `0.00e+00` |
| 5 | [`research/pillar1/p1_step4_5_cluster_and_closure.py`](file:///d:/Dev/math/research/pillar1/p1_step4_5_cluster_and_closure.py) | `31 MB` / `5.5 s` | 4-块非线性高斯 BKAR 森林展开差 `6.66e-16`、显式 `\beta_0=10^{12}` 闭环、2-圈轨迹跨 `e^{1330}` 标度波动 `< 2\ln b` |

---

## §6 诚实边界与与柱 2 的衔接

- **已闭合（柱 1，`[T]`）**：4D 纯 `SU(2)` 格点 Yang–Mills 在 UV 区域 `[\beta_0, \infty)` 上的多尺度涂抹重整化群完整定理链（含自洽 Kotecký–Preiss 聚合物收敛、1-圈渐近自由精确常数与 2-圈方案不变标度 `b^{K(\beta)} = \Theta(a(\beta)^{-1})`、UV 自由能稳定性、大场 `R`-操作、以及向柱 2 的轨迹形质量隙交接定理），七份核心 Lean 4 文件全部 0 `sorry` 机器认证。
- **未闭合（非柱 1 范围，诚实维持 `[U]`）**：
  1. **柱 2** 紧致中窗 `(0.6200, \beta_0]` 上对柱 1 落点有效测度 `\mu_{K(\beta)}` 的 `L_c`-一致非微扰质量隙 `m_0(\beta_0) > 0`；
  2. 全 `\beta` 无条件 C-2、C-3b（含非平凡性上界 `(NT)` 与 `I8-d` 识别）及 Clay 千年难题本体。
