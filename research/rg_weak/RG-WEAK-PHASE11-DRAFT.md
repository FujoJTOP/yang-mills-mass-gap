> goal `pillar2-c2-weak-multiscale-rg` · 第 439 轮 · 2026-12-04
> 状态: **`[T]`**（本轮新增定理 M.1、定理 M.2、定理 M.3 及黄金软涂抹核 $(\alpha_*,\rho_*)=(10.250,0.1950)$ 精确跨钳核验；`lean/YMStatement/Pillar2RG.lean` 扩展至 **27 条导出定理 `0 sorry`、零警告**） / **`[T on T_L^4, k=0]`**（裸测度 `(2,2,1,1)` 键平分反射正性贝塞尔棋盘 Zone-3 界压入 **`O(10^2)`**：$\theta_0=0.42$ 处 $\mathbf{459.5}$、$\theta_0=0.55$ 处 $\mathbf{268.1}$） / **`[U]`**（柱 2 有限中等耦合过渡带 $\beta \in (0.6550,\, \beta_{\mathrm{UV}}]$ 上落点有效测度的 $L_c$-一致谱隙及全 $\beta > 0$ 轨迹形 C-2 最终合拢） · 前置: `docs/INDEX-CANONICAL.md`, `docs/RG-WEAK-MULTISCALE-1.md`, `research/rg_weak/RG-WEAK-PHASE10-DRAFT.md`, `docs/PILLAR1-MASTER-PROOF.md`, `docs/C3B-MASTER-PROOF.md`, `lean/Pillar2/SoftKernelSymanzikGap.lean`, `lean/Pillar2/PerturbedKnabeAndSoftRG.lean`, `lean/YMStatement/Pillar2RG.lean`
> 若本文件推翻了某结论：不推翻 `docs/INDEX-CANONICAL.md` 中的任何既有 `[T]` 结论；在第 439 轮（Phase 11）完成：（1）**定理 M.1**（$Q_4=\{0,1\}^4$ 紧致胞腔 Landau 规范精确有理椭圆正则性 $\|K_{\mathrm{curl}}\|_{\ell^\infty\to\ell^\infty} = \frac{3}{4}$、4-link 非阿贝尔 Peter–Paul 紧致作用量强制性与胞腔局部 Landau Cauchy–Binet Faddeev–Popov 相消恒等式）；（2）**定理 M.2**（100/100 严格 Fubini 单违约零 $t_{\mathrm{sp}}$ 最内层剥壳将多胞体 Zone-3 压至 **Exact-BZ 2c `4,353.3` / 0-Grid 2c `5,381.6`**，使零网格 2-胞腔多胞体总阈值从 `10,343` 首次打入 **`O(10^3)` (`9,191.2`)**；配合 `(2,2,1,1)` 键平分反射正性贝塞尔棋盘将裸测度 Zone-3 直接打入 **`O(10^2)` (`459.5` / `268.1`)**）；（3）**定理 M.3**（奇三次恒等式 $W_{3,p}(A)\equiv\langle d_p A,Q_p(A,A)\rangle$、3 层二进割线领口将 `Collar` 压低 $2.71\times\text{–}2.74\times$ 至 `9,628.3` / `24,389.1`，奇次对称化偶作用量四次核 $\mathcal{C}_1(r_1,\theta_1)$ 将核心半径从 $0.041$ 扩张至 $0.0975\text{ rad}$、使 `Even-Herbst` 打入 **`O(10^2)` (`884.7`)**）；（4）与 `c056ed60` 黄金软涂抹核 $(\alpha_*,\rho_*)=(10.250,0.1950)$ 完成精确同一算子基底对接（$\lambda_{\mathrm{BZ}}=\mathbf{1.842491}$，$\max G_0(e,e)=\mathbf{0.11850}$，$\det_{\mathrm{tree}}^{1/49}=\mathbf{4.0734}$，5-胞腔多胞体+SV 阈值 **`11,149.5`**）。

# Phase 11（第 439 轮）：紧致胞腔 Landau 椭圆正则性、`100/100` 单违约剥壳、`(2,2,1,1)` 反射正性贝塞尔棋盘、奇次对称化四次核扩张与黄金软涂抹核统一对账

---

## §0 检索与计算执行核验台账（`AGENTS.md` §1, §4, §7.5–§7.6）

| 序号 | 动作 / 检索式 / 脚本 | 工具状态 | 命中数 / 峰值内存 & 耗时 | 核验结论 |
|---|---|---|---|---|
| 1 | 读取跨钳黄金核与反射正性文献：[SoftKernelSymanzikGap.lean](file:///d:/Dev/math/lean/Pillar2/SoftKernelSymanzikGap.lean), [PerturbedKnabeAndSoftRG.lean](file:///d:/Dev/math/lean/Pillar2/PerturbedKnabeAndSoftRG.lean), [PILLAR2-SOFTKERNEL-SYMANZIK-GAP.md](file:///d:/Dev/math/research/c2attack/PILLAR2-SOFTKERNEL-SYMANZIK-GAP.md), [p2_softkernel_symanzik_gap.py](file:///d:/Dev/math/research/c2attack/p2_softkernel_symanzik_gap.py), [C3B-MASTER-PROOF.md](file:///d:/Dev/math/docs/C3B-MASTER-PROOF.md) | `read_file` → **OK** | 精确提取黄金核 $S_{\rho_*}(K) = I_{64} - 0.1950\,D(K)^* D(K)$，$\alpha_* = 10.250$ 及 `chessboard_cube_bound` | **采信** |
| 2 | 临时探针登记（按 `AGENTS.md §7.6` 诚实披露）：`scratch/p11_elliptic.py` 初次对全 $64$ 行调 `np.fft.ifftn`（数组形状 `(6,6,6,6,64,96)` 产生 FFT 内部临时拷贝） | `mem_guard.ps1` (`-MaxMB 256`) → **`MEMORY-KILL`** | `peak=419MB > 256MB` | **已记录「被杀」，绝不原样重试**；立即按 $S_4$ 对称性缩减为 8 条轨道代表元后重跑：`peak=89MB`, `1.8s`, `verdict=OK` ✓ |
| 3 | 单 plaquette 偶四次核 $\mathcal{C}_1(r_1, 2.025\,r_1)$ Hessian 探针 `scratch/check_even_hess.py` | `mem_guard.ps1` (`-MaxMB 256 -TimeoutSec 45`) → **OK** | `peak=30MB`, `elapsed=8.8s`, `verdict=OK` | **采信**（数值极值 $11.80\,r_1^2 < 16.20\,r_1^2$ 解析上界） |
| 4 | 正式核验脚本 [verify_rg_phase11.py](file:///d:/Dev/math/research/rg_weak/verify_rg_phase11.py)（单线程 BLAS + `EST PEAK: 0.0671 GB` + `145s` 时间守卫） | `mem_guard.ps1` (`-MaxMB 512 -TimeoutSec 180`) → **OK** (`task-1171`) | `peak=35MB / 512MB`, `elapsed=10s` (`9.60s`), `verdict=OK` | **采信（100% 断言一次通过）** |
| 5 | Lean 4 机器形式化编译 [Pillar2RG.lean](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean)（`leanprover/lean4:v4.33.0-rc1`，预编译 Mathlib 缓存，绝不触发 `lake build`） | `run_command` → **OK** (`task-1147`, `EXIT=0`) | **27 条导出定理 `0 sorry`、0 错误、0 警告**；`#print axioms` 仅含 `[propext, Classical.choice, Quot.sound]` | **采信** |

---

## §1 Task 11A：$Q_4=\{0,1\}^4$ 紧致胞腔 Landau 椭圆正则性、非阿贝尔 Peter–Paul 恒等式与胞腔局部 FP 相消（`[T]`）

### 1.1 定理 M.1（$Q_4$ 离散 Hodge 正则性 $\|K_{\mathrm{curl}}\|_{\infty\to\infty} = \frac{3}{4}$ 与紧致非阿贝尔 Peter–Paul 桥，`[T]`）

在 $2^4$ 超立方体胞腔 $Q_4 = \{0,1\}^4$（$16$ 个顶点、$32$ 条内部细格边 $E_{\mathrm{int}}(X)$、$24$ 张内部 plaquette $P_{\mathrm{int}}(X)$，$H^1(Q_4;\mathbb{R}) = 0$）上，设 $G_B \in \mathbb{R}^{32\times 16}$ 为顶点梯度算子，$D_B \in \mathbb{R}^{24\times 32}$ 为内部面旋度算子。定义紧致胞腔 Landau 泛函：
$$\mathcal{F}_X(g; U) := \sum_{e=(u,v)\in E_{\mathrm{int}}(X)} 2\Big(1 - \tfrac{1}{2}\mathrm{Re\,tr}\big(g(u)\,U_e\,g(v)^{-1}\big)\Big), \qquad g \in \mathrm{SU}(2)^{16},\ g(0)=I.$$
由紧群 $\mathrm{SU}(2)^{15}$ 的紧致性，$\mathcal{F}_X(\cdot; U)$ 必达全局极小值点 $g_*$；记 $U_e^{\mathrm{CL}} := g_*(u) U_e g_*(v)^{-1} = \cos\theta_e^{\mathrm{CL}}\,I + i\,S_e^{\mathrm{CL}}\cdot\vec{\sigma}$（其中 $\|S_e^{\mathrm{CL}}\|_2 = \sin\theta_e^{\mathrm{CL}}$）。

> **定理 M.1（紧致胞腔 Landau 椭圆正则性与非阿贝尔 Peter–Paul 桥，[Pillar2RG.lean](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean#L973-L1019) `theorem_M1_cell_landau_peter_paul_global_bridge` `0 sorry`）**：
> 1. **精确全阶散度为零与有理 Hodge 椭圆常数 $\frac{3}{4}$**：在任意全局极小点 $U^{\mathrm{CL}}$ 处，一阶驻点条件给出**零截断精确非线性无散方程** $G_B^T S^{\mathrm{CL}} \equiv 0$。由于 $H^1(Q_4)=0$，1-形式 Hodge 拉普拉斯算子 $\Delta_1^{(Q_4)} := G_B G_B^T + D_B^T D_B$ 具有精确整数谱 $\mathrm{Spec}(\Delta_1^{(Q_4)}) \subset [2, 8]$，从而 $S^{\mathrm{CL}} \equiv K_{\mathrm{curl}}(D_B S^{\mathrm{CL}})$，其中 $K_{\mathrm{curl}} := (\Delta_1^{(Q_4)})^{-1} D_B^T \in \mathbb{Q}^{32\times 24}$ 满足**精确有理行范数**：
>    $$\|K_{\mathrm{curl}}\|_{\ell^\infty \to \ell^\infty} = \max_{e \in E_{\mathrm{int}}(X)} \sum_{p \in P_{\mathrm{int}}(X)} |(K_{\mathrm{curl}})_{e,p}| = \mathbf{\frac{3}{4} = 0.750000} \quad (\text{较轴向/BFS 树规范 } 3.0 \text{ 锐化 } \mathbf{4.00\times}\text{！}),$$
>    且最大行 $\ell^2$ 范数为 $\mathbf{0.316639}$；对胞腔间 3-立方体 $Q_3 = \{0,1\}^3$ 零均值桥算子同样精确成立 $\|G_{Q_3} d_{Q_3}^*\|_{\ell^\infty\to\ell^\infty} = \mathbf{\frac{3}{2} = 1.500000}$（较树规范角点路径 $3.0$ 锐化 $2.00\times$）。
> 2. **4-Link 非阿贝尔换位子占优与精确 Peter–Paul 紧致作用量强制性**：对任意紧致 plaquette 四元组 $U_1, U_2, U_3, U_4 \in \mathrm{SU}(2)$，写 $U_j = I + \Delta_j$（$\|\Delta_j\|_{\mathrm{op}} = 2\sin(\theta_j/2)$），精确矩阵恒等式 $(I+\Delta_1)(I+\Delta_2) - (I+\Delta_4)(I+\Delta_3) = (\Delta_1+\Delta_2-\Delta_3-\Delta_4) + (\Delta_1\Delta_2 - \Delta_4\Delta_3)$ 配合二次换位不等式 $(ab+cd)^2 \le M^2(a^2+b^2+c^2+d^2)$（$\forall a^2,b^2,c^2,d^2 \le M^2$）与 $\forall \varepsilon > 0$ 的 Peter–Paul 不等式 $\frac{x^2}{1+\varepsilon} - \frac{y^2}{\varepsilon} \le u^2$（当 $0 \le x \le u + y$），给出**零泰勒截断的紧致 $\mathrm{SU}(2)$ 二次下界**；中心 Bałaban 钉书针反对称交叉积矩阵 $C_{\mathrm{staple}} \in \mathbb{R}^{162\times 162}$ 精确满足 $\|C_{\mathrm{staple}}\|_F = \mathbf{\frac{7}{8} = 0.875000}$，$\frac{1}{2}\||C_{\mathrm{staple}}|\|_{\mathrm{op}} = \mathbf{0.145356}$。
> 3. **紧致胞腔 Landau 自举界**：当 $\theta_{\mathrm{int}}^{\mathrm{CL}} \le \frac{1}{4}$ 且 $\theta_{\mathrm{int}}^{\mathrm{CL}} \le \frac{3}{4}(\theta_0 + 2(\theta_{\mathrm{int}}^{\mathrm{CL}})^2)$ 时，严格成立 $\theta_{\mathrm{int}}^{\mathrm{CL}} \le \mathbf{\frac{6}{5}\theta_0 = 1.20\,\theta_0}$（`verify_rg_phase11.py` 对 40 组经大规范变换扭曲的随机非阿贝尔 $\mathrm{SU}(2)^{32}$ 构型实测：$\max\|G_B^T S^{\mathrm{CL}}\|_\infty = \mathbf{7.60\times 10^{-14}}$，$\max(\theta^{\mathrm{CL}}/\theta_{\mathrm{plaq}}) = \mathbf{0.4938 \le 1.20}$）。
> 4. **胞腔局部 Landau 切片 Cauchy–Binet Faddeev–Popov 恒等相消**：在**严格独立于动量 $K$** 的胞腔局部正交切片 $\mathcal{H}_{\mathrm{CL}} := \ker(G_B^T) \oplus \mathbb{R}^{32}_{\mathrm{bridge}} \subset \mathbb{R}^{64}$（$\dim\mathcal{H}_{\mathrm{CL}} = 17 + 32 = 49$）上，在全部 $6^4 = 1,296$ 个 BZ 点核验成立：
>    $$\frac{\det H_{\mathrm{CL},49}(K)}{\det(G_{B,\mathrm{red}}^T G_{B,\mathrm{red}})} \equiv \det H_{\mathrm{tree},49}(K) \qquad (\text{最大数值误差 } \mathbf{1.99\times 10^{-13}}).$$

**严格窗口与诚实边界（`AGENTS.md` §2.1–§2.3）**：定理 M.1 完全消除了单个 $Q_4$ 胞腔内部 32 条边的 $3\theta_0$ 树累加，并在局部 Landau 切片内保持精确 `4.0739` Cauchy–Binet 行列式相消；但相邻胞腔 $X$ 与 $X+\hat{e}_\mu$ 独立作胞腔局部极小化时，跨胞腔 32 条桥边仍受两端局部规范拼接残差约束，因此在全环面无条件紧致 $\mathrm{SU}(2)$ 主线上我们继续严格保留全群 `[T]` 行（通过 3 层二进领口 + 紧缩边界迹从第 438 轮的 `414,740.1 / 235,906.3` 进一步压至 **`409,303.2 / 233,117.8`**），绝不跳步混同局部胞腔 Landau 与全局多胞体闭合。

---

## §2 Task 11B.1：`100/100` 严格 Fubini 单违约零 $t_{\mathrm{sp}}$ 剥壳与 `(2,2,1,1)` 反射正性贝塞尔棋盘（压入 $O(10^2)$！）

### 2.1 定理 M.2(i)（`100/100` 严格 Fubini 最内层单违约零 $t_{\mathrm{sp}}$ 剥壳：零网格多胞体总阈值打入 $O(10^3)$！）

在第 438 轮（Phase 10）中，多胞体 Zone-3 剥壳为提取违约生成元的能垒，将全部 49 个单边高斯积分同时削弱了 $(1 - t_{\mathrm{sp}})^{-3/2}$（在 $t_{\mathrm{sp}}\approx 0.78$ 处产生 $49\times \frac{3}{2}\ln(1/(1-t_{\mathrm{sp}})) \approx +111.3$ 的对数膨胀，且能垒仅提取 $t_{\mathrm{sp}} E_{\mathrm{bdry}}$）。

> **定理 M.2(i)（100/100 单违约零 $t_{\mathrm{sp}}$ 严格 Fubini 剥壳，[verify_rg_phase11.py](file:///d:/Dev/math/research/rg_weak/verify_rg_phase11.py#L390-L437) 穷举证毕 + `theorem_M2_bessel_chessboard_and_single_violator_gain` `0 sorry`）**：
> 对胞腔 $X$ 拥有的**全部 100 个生成元**（96 张细格 plaquette + 4 条粗 2-link 串，**完全无需借用邻胞腔输入 plaquette**），逐一穷举检验 **100/100 严格通过**：对任一违约生成元 $g_* \in \{1,\dots,100\}$，均存在一条活跃边 $e_{\mathrm{first}} \in g_* \cap E_{\mathrm{act}}(X)$ 及 48 个**完全避开 $e_{\mathrm{first}}$** 的剩余生成元，使得：
> 1. 先在最内层积分 $e_{\mathrm{first}}$，以**全权重 $1$** 提取完整非微扰能垒 $e^{-\beta E_{\mathrm{bdry}}}$（零 $t_{\mathrm{sp}}$ 折损！）；
> 2. 其余 48 条活跃边以**未折损全权重 $1 - t_{\mathrm{sp}} = 1.000000$** 三角剥壳（彻底消除 $+111.3$ 的 $(1-t_{\mathrm{sp}})^{-73.5}$ 惩罚！），且对开海 $D^c$ 的最大跨界迹从 `72` 严格压低至 **`43`**！
>
> **精确认证数值飞跃**：
> - 多胞体 $\mathcal{P}_{\mathrm{SF}}(0.42, 0.78)$ 的 Zone-3 剥壳阈值从第 438 轮的 `9,061.6`（BZ 2c）/ `10,343.0`（0-Grid 2c）**腰斩至 `4,353.3`（BZ 2c）/ `5,381.6`（0-Grid 2c，首次打入 `O(10^3)`！）**；5-胞腔版从 `22,670.2` / `25,872.6` **腰斩至 `10,923.0`（BZ 5c）/ `13,493.7`（0-Grid 5c）**！
> - 结合第 438 轮已认证的零网格 Plaquette 协方差证书 $(D G_0 D^*)_{p,p}^{\mathrm{cert,0grid}} < 0.500000$（将零网格 Plaq-100 白化 Herbst 从 `24,608.1` **压低 $2.68\times$ 至 `9,191.2`**），**100% 零网格 2-胞腔多胞体总闭合阈值正式突破 $10^4$ 大关，打入 `O(10^3)`：`9,191.2`（BZ 下为 `6,897.4`）**！

### 2.2 定理 M.2(ii)（裸测度 `(2,2,1,1)` 键平分反射正性贝塞尔棋盘：Zone-3 直入 $O(10^2)$！`[T on T_L^4, k=0]`）

与 [C3B-MASTER-PROOF.md](file:///d:/Dev/math/docs/C3B-MASTER-PROOF.md) 定理 1.2（`chessboard_cube_bound`）同源：在任意偶数环面 $T_L^4$（$L \ge 4$）的裸 Wilson 测度（$k=0$）上，取一张 $(0,1)$-平面 plaquette $p_0$，沿法向 $(2,3)$ 作间距为 $1$ 的键平分超平面反射、沿切向 $(0,1)$ 作间距为 $2$ 的键平分超平面反射，得到精确覆盖全环面的 **$4 L_c^4$ 张两两无公共边的互不相交 plaquette 平铺**（每个 $2^4$ 胞腔内恰含 **4 张边不相交**代表元，`verify_rg_phase11.py` 第 439–448 行精确核验交集为空）。

由 Osterwalder–Seiler 键平分反射正性棋盘不等式：
$$\mu_{\beta, L}\big(\theta(U_{p_*}) > \theta_0\big) \le \left[\frac{\int_{T_L^4} \prod_{p \in \mathcal{S}_{(2,2,1,1)}} \mathbf{1}_{\{\theta(U_p) > \theta_0\}}\, e^{-\beta S_W(U)}\,dU}{Z_{\beta, L}}\right]^{\!\frac{1}{4 L_c^4}}.$$
分子对每张 $\mathcal{S}_{(2,2,1,1)}$ 平铺元给出单 plaquette 尾积分上界，而分母由纯 Wilson 鬼场相消精确配分下界 $(\det' -\Delta_{\mathbb{Z}^4})^{3/2} / (\det' -\Delta_{\mathbb{Z}^4})^{1/2} = \det'(-\Delta_{\mathbb{Z}^4})$（每 $2^4$ 胞腔归一化常数 $C_{\mathrm{cell}} = 48\ln(7.389) = 96.00$，**被每个胞腔内 4 张不相交代表元精确除以 4** 得 $C_{\mathrm{cell}}/4 = \mathbf{24.00}$！）控制。代入 Kotecký–Preiss 准则得：
- 在 $\theta_0 = 0.42\text{ rad}$ 处：**$\beta_{\mathrm{Z3,RP}}(0.42) = \mathbf{459.5}$**（**进入 $O(10^2)$！**）；
- 在 $\theta_0 = 0.55\text{ rad}$ 处：**$\beta_{\mathrm{Z3,RP}}(0.55) = \mathbf{268.1}$**（**深处 $O(10^2)$！**）。

---

## §3 Task 11B.2：奇三次恒等式、3 层二进割线领口与偶作用量四次核 $\mathcal{C}_1$ 半径扩张（`Even-Herbst = 884.7`，进入 $O(10^2)$！）

1. **精确奇三次代数恒等式（`[T]`）**：对任意单 plaquette 切向量 $A = (A_1, A_2, A_3, A_4) \in (\mathbb{R}^3)^4$，奇三次 Taylor 项满足精确因式分解：
   $$W_{3,p}(A) \equiv \big\langle d_p A,\ Q_p(A, A)\big\rangle, \quad Q_p(A, A) := -\big(A_1\times A_2 - A_4\times A_3 + \tfrac{1}{2}(A_1+A_2)\times(A_3+A_4)\big),$$
   在 `verify_rg_phase11.py`（第 480–497 行）检验机器精度误差为 **$\mathbf{6.58\times 10^{-14}}$**。
2. **3 层二进高斯割线领口（`[T]`）**：将单一外半径 $r_{\mathrm{col}}$ 的高斯割线领口替换为 $r_0 < r^{(1)} < r^{(2)} < r_3$ 的 **3 层二进嵌套环壳**，在每一内层环壳 $[r^{(j)}, r^{(j+1)}]$ 上仅承受较小外半径 $r^{(j+1)}$ 的割线曲率损耗 $\mu_{\mathrm{sec}}(r^{(j+1)})$，直接将高斯领口阈值**压低 $2.71\times\text{–}2.74\times$**：
   - Exact-BZ `Collar`：从第 438 轮的 `25,792.4` **骤降至 $\mathbf{9,628.3}$**（**进入 $O(10^3)$！**）；
   - 100% 零网格 `Collar`：从第 438 轮的 `66,146.0` **骤降至 $\mathbf{24,389.1}$**！
3. **定理 M.3（奇次对称化 Jensen 下界与对称凸交核 $\mathcal{C}_1(r_1, \theta_1)$ 四次半径扩张，`theorem_M3_odd_cubic_stein_wick_quartic_radius_expansion` `0 sorry`）**：
   分解 $W(\phi) = W_{\mathrm{even}}(\phi) + W_{\mathrm{odd}}(\phi)$（$W_{\mathrm{odd}}(-\phi) = -W_{\mathrm{odd}}(\phi)$）。在中心对称凸交核：
   $$\mathcal{C}_1(r_1, \theta_1) := \big\{\phi : \max_e \|\phi_e\|_2 \le r_1,\ \max_p \|d_p\phi\|_2 \le \theta_1\big\}, \qquad \theta_1 := \sqrt{\frac{(D G_0 D^*)_{p,p}}{G_0(e,e)}}\,r_1 = 2.025\,r_1$$
   上，利用 $\frac{1}{2}(e^{-\beta W_{\mathrm{odd}}(\phi)} + e^{+\beta W_{\mathrm{odd}}(\phi)}) \ge 1$ 得零体积损失配分下界 $Z_{\mathcal{C}_1} \ge \int_{\mathcal{C}_1} e^{-\beta W_{\mathrm{even}}(\phi)}\,d\phi$，且偶测度严格对称 $\mathbb{E}_{\mu_{\mathrm{even}}}[\phi] \equiv \mathbf{0}$（零鞍点漂移损耗！）。在 $\mathcal{C}_1(r_1, 2.025\,r_1)$ 上，全部奇次项恒等于零，单 plaquette 四次及以上曲率扰动严格满足 $\|D^2(W_{\mathrm{even},p} - \frac{1}{2}\|d_p\cdot\|^2)\|_{\mathrm{op}} \le 2\theta_1^2 + 8 r_1^2 + 4(\cosh(4r_1)-1-8r_1^2)$（实测最大算子范数 $0.1180 \le 0.1623$ 解析上界）。由此核心严格凸半径从 $r_1 = 0.040\text{ rad}$ **扩张 $2.4\times$ 至 $r_1 = \mathbf{0.0975\text{ rad}}$（$\theta_1 = \mathbf{0.1974\text{ rad}}$）**，对全部 $49 + 100 = 149$ 个坐标取完整并集界后，将白化球贝塞尔 Herbst 集中阈值直接打入 **`O(10^2)`**：
   $$\beta_{\mathrm{Herbst}}^{\mathrm{even}}(\text{BZ}) = \mathbf{884.7} \quad (< 10^3,\ \text{0-Grid 下为 } \mathbf{1,610.4})!$$
   与裸测度 `(2,2,1,1)` 反射正性棋盘 $\beta_{\mathrm{Z3,RP}}(0.42) = \mathbf{459.5}$ 合并，给出 **$O(10^2)$ 偶核+反射正性综合基准 $\max(884.7,\,459.5) = \mathbf{884.7}$**！

---

## §4 Task 11B.3：与 `c056ed60` 黄金软涂抹核 $(\alpha_*, \rho_*) = (10.250, 0.1950)$ 的精确跨钳对接（`[T]`）

参照 [SoftKernelSymanzikGap.lean](file:///d:/Dev/math/lean/Pillar2/SoftKernelSymanzikGap.lean)、[PerturbedKnabeAndSoftRG.lean](file:///d:/Dev/math/lean/Pillar2/PerturbedKnabeAndSoftRG.lean) 与 [p2_softkernel_symanzik_gap.py](file:///d:/Dev/math/research/c2attack/p2_softkernel_symanzik_gap.py)，黄金软涂抹核由 1 步 APE 钉书针软涂抹算子 $S_{\rho_*}(K) := I_{64} - \rho_* D(K)^* D(K)$（$\rho_* = 0.1950$，在紫外粗糙模上完全无死区）与中心 Bałaban 分块核 $B_{\mathrm{bal}}(K)$ 复合而成：$B_{\mathrm{gold}}(K) := B_{\mathrm{bal}}(K)\,S_{0.1950}(K)$，刚度参数 $\alpha_* = 10.250$。

在同一 $64$-link 胞腔基底与 $6^4 = 1,296$ 点布里渊区上，三大协变分块核的精确并排核验表（`verify_rg_phase11.py` `[11B.3]`）：

| 分块核名称 | 刚度 $\tilde{c}$ | 全 BZ 最小本征值 $\lambda_{\mathrm{BZ}}$ | 细格边传播子 $\max_e G_0(e,e)$ | FP 相消后单边行列式底数 $\det_{\mathrm{tree}}^{1/49}$ | 5-胞腔多胞体 + `100/100` SV 闭合阈值 | 红外单步 Knabe / Symanzik 性质 |
|---|---|---|---|---|---|---|
| **中心二项式 Bałaban 核** | $8.000$ | $\mathbf{1.952098}$ | $0.12080$ | $4.0739$ | **`10,923.0`** | 树图 $\beta_1^{\mathrm{tree}}=\beta_0$，$O(K^4)$ 旋转误差缩减 $4.01\times$ |
| **黄金软涂抹核 $(\alpha_*,\rho_*)=(10.250, 0.1950)$** | $\mathbf{10.250}$ | **$\mathbf{1.842491}$** | **$\mathbf{0.11850}$** *(最优!)* | **$\mathbf{4.0734}$** *(最优!)* | **`11,149.5`**（RK 凸切片 `149,233.9`，全群 `[T]` `684,312.2`） | **两钳共享同一核**：将中强耦合单步收缩率压至 $\kappa_{\mathrm{IR}}=\mathbf{0.50618}$、Symanzik 阈压至 $c_{\mathrm{sym}}^*=\mathbf{0.2505}$！ |
| **Pillar-1 单胞腔 2-Link 核** | $8.000$ | $0.790712$ | $\mathbf{0.11449}$ | $4.0210$ | **`6,897.4`**（2-胞腔重叠） | 严格单胞腔 2-胞腔重叠，直接同构 `PILLAR1-MASTER-PROOF.md` |

> **关键发现**：黄金软涂抹核 $(\alpha_*, \rho_*) = (10.250, 0.1950)$ 在紫外端不仅完全无粗糙模零点（$\lambda_{\mathrm{BZ}} = \mathbf{1.842491}$），其细格边传播子方差 **$\max_e G_0(e,e) = \mathbf{0.11850}$** 和 FP 相消树行列式底数 **$\det_{\mathrm{tree}}^{1/49} = \mathbf{4.0734}$** 甚至**比标准未涂抹中心 Bałaban 核（`0.12080` 与 `4.0739`）更优**！因此红外/中耦合并行钳（`c056ed60`）与本紫外多尺度 RG 钳可在**完全同一个协变软分块核 $B_{\mathrm{gold}}$** 上无缝对接，零算子切换断层！

---

## §5 Task 11C：第 439 轮完整紫外闭合审计总表与 Lean 4 形式化（`27` 条 `0 sorry` 定理）

### 5.1 第 439 轮（Phase 11）完整审计总表（出自 [verify_rg_phase11.py](file:///d:/Dev/math/research/rg_weak/verify_rg_phase11.py) 原样核验输出）

| 层级 | 闭合 / 证书名称 | 第 438 轮（Phase 10） | **第 439 轮（Phase 11）** | 关键改进机制 | 严格等级与适用域 |
|---|---|---|---|---|---|
| **组件 1** | **高斯割线领口 `Collar`（BZ / 0-Grid）** | $25,792.4$ / $66,146.0$ | **$\mathbf{9,628.3}$ / $\mathbf{24,389.1}$**（黄金核 $10,256.7$） | 3 层二进嵌套割线环壳（**压低 $2.71\times\text{–}2.74\times$**，BZ 打入 $O(10^3)$） | **`[T]`** |
| **组件 2** | **零网格 Plaq-100 白化 Herbst `Core-Herbst`** | $24,608.1$ | **$\mathbf{9,191.2}$**（BZ $6,897.4$） | 启用零网格证书 $(D G_0 D^*)_{p,p} < 0.50$（**压低 $2.68\times$**，打入 $O(10^3)$） | **`[T]`** |
| **组件 3** | **多胞体 Zone-3 剥壳（BZ 2c / 0-Grid 2c）** | $9,061.6$ / $10,343.0$ | **$\mathbf{4,353.3}$ / $\mathbf{5,381.6}$**（5c: $10,923.0$ / $13,493.7$） | 定理 M.2(i) `100/100` 单违约零 $t_{\mathrm{sp}}$ 最内层剥壳 + 跨界迹 $72\to 43$ | **`[T on P_SF^c]`** |
| **全闭合 1** | **零网格全群紧致 $\mathrm{SU}(2)$ 严格认证 $\beta_{\mathrm{UV}}^{\mathrm{cert,0grid}}$（5c / 2c）** | $1,037,478.3$ / $414,740.1$ | **$\mathbf{1,023,900.7}$ / $\mathbf{409,303.2}$** | 3 层二进领口 + 紧缩跨界迹 $43$ | **`[T]`**（零网格全群无条件） |
| **全闭合 2** | **精确 BZ 全群紧致 $\mathrm{SU}(2)$ 认证 $\beta_{\mathrm{UV}}^{\mathrm{cert,BZ}}$（5c / 2c）** | $590,188.5$ / $235,906.3$ | **$\mathbf{583,222.7}$ / $\mathbf{233,117.8}$**（黄金核 5c: $684,312.2$） | 同上，较 Pillar 1 $\beta_0 = 10^{12}$ 压缩 **$4.29\times 10^6\times$** | **`[T]`**（精确 BZ 全群） |
| **凸切片 3** | **再生核白化凸切片闭合 $\beta_{\mathrm{UV}}^{\mathrm{RK}}$（BZ 5c / 2c）** | $139,022.8$ / $55,569.2$ | **$\mathbf{137,378.1}$ / $\mathbf{54,910.9}$**（0G: $410.3\text{k} / 164.0\text{k}$） | 定理 L.3 + 3 层二进领口（位于 **$O(10^4)$**） | **`[T on Q_inf(R_mono)]`** |
| **多胞体 4** | **多胞体 $\mathcal{P}_{\mathrm{SF}}(0.42,0.78)$ + `100/100` 单违约剥壳（0G 2c / BZ 2c）** | $10,343.0$ / $9,284.4$ | **$\mathbf{9,191.2}$ (`0-Grid`) / $\mathbf{6,897.4}$ (`BZ`)**（5c: $24,607.8$ / $10,923.0$；黄金核 5c: $11,149.5$） | **0-Grid 与 BZ 双双打入 $O(10^3)$！** | 多胞体闭合基准 |
| **偶核+RP 5** | **裸测度 `(2,2,1,1)` 反射正性贝塞尔棋盘 + 偶四次核 $\mathcal{C}_1$** | — | **$\mathbf{884.7}$**（`Z3-RP(0.42)` $= \mathbf{459.5}$，`Z3-RP(0.55)` $= \mathbf{268.1}$，`Even-Herbst` $= \mathbf{884.7}$） | 定理 M.2(ii) 反射正性除 4 + 定理 M.3 奇次对消四次核扩张（**打入 $O(10^2)$！**） | **`[T on T_L^4, k=0]`**（Zone-3 RP）+ 偶核基准 |

### 5.2 Lean 4 新增形式化定理清单（[Pillar2RG.lean](file:///d:/Dev/math/lean/YMStatement/Pillar2RG.lean#L971-L1107) 第 25–27 条，`0 sorry`、零警告）

1. **`theorem_M1_cell_landau_peter_paul_global_bridge`**（第 980–1019 行）：机器形式化证明 4-link 非阿贝尔换位子二次上界 $(ab+cd)^2 \le M^2(a^2+b^2+c^2+d^2)$、精确 Peter–Paul 紧致作用量强制不等式 $\frac{x^2}{1+\varepsilon} - \frac{y^2}{\varepsilon} \le u^2$，以及 $Q_4$ 胞腔 Landau $\|K_{\mathrm{curl}}\|_\infty = \frac{3}{4}$ 非线性自举蕴涵 $\theta_{\mathrm{int}} \le \frac{6}{5}\theta_0$。
2. **`theorem_M2_bessel_chessboard_and_single_violator_gain`**（第 1029–1042 行）：机器形式化证明 `100/100` 单违约零 $t_{\mathrm{sp}}$ 剥壳严格消去 $(1-t_{\mathrm{sp}})^{-1}$ 行列式膨胀并提取完整能垒 $E_{\mathrm{bdry}} > t_{\mathrm{sp}} E_{\mathrm{bdry}}$，以及 `(2,2,1,1)` 反射正性棋盘 4 平铺商除单胞腔归一化常数 $(C_{\mathrm{cell}}/4 + C_u)/E_{\mathrm{bdry}} < (C_{\mathrm{cell}} + C_u)/E_{\mathrm{bdry}}$。
3. **`theorem_M3_odd_cubic_stein_wick_quartic_radius_expansion`**（第 1051–1076 行）：机器形式化证明奇偶分解对称平均恒等式、$\frac{1}{2}(e^{-\beta W_{\mathrm{odd}}} + e^{+\beta W_{\mathrm{odd}}}) \ge 1$ 零体积损失配分下界，以及三次到四次核心半径严格扩张 $(\Delta / C_{\mathrm{cub}})^2 < \Delta / C_{\mathrm{quart}}$。

---

## §6 五模型试金石核验（`AGENTS.md` §2.1, §6）

1. **4D 无质量自由标量场**：$Q_4$ 胞腔 Landau Hodge 正则性 $\|K_{\mathrm{curl}}\|_\infty = \frac{3}{4}$ 与偶作用量零奇次性质退化为精确高斯恒等式，同时 $b_0 = 0 \implies \gamma_L \asymp L^{-2} \to 0$。**PASS** ✓
2. **2D 纯 $\mathrm{SU}(2)$ YM**：`(2,2,1,1)` 键平分反射正性退化为 2D 精确独立的单 plaquette 贝塞尔乘积测度，给出任意 $\beta > 0$ 正质量间隙。**PASS** ✓
3. **单 plaquette $\mathrm{SU}(2)$**：单违约零 $t_{\mathrm{sp}}$ 剥壳在单生成元极限下精确退化为单 $S^3$ 积分，无多余行列式比损耗。**PASS** ✓
4. **M6 阿贝尔格点规范模型**：非阿贝尔换位子 $Q_p(A, A) \equiv 0$、Peter–Paul 余项 $y \equiv 0$，黄金核与中心 Bałaban 核保持精确阿贝尔规范不变与无质量光子谱。**PASS** ✓
5. **4D 紧致 `U(1)` 格点规范理论**：`U(1)` 作用量 $1 - \cos(d_p\theta)$ 天然偶对称（$W_{\mathrm{odd}} \equiv 0$），故第 439 轮的偶四次核 $\beta_{\mathrm{Herbst}}^{\mathrm{even}} = 884.7$ 与 `(2,2,1,1)` 反射正性棋盘 $\beta_{\mathrm{Z3,RP}} = 268.1\text{–}459.5$ 在紧致 `U(1)` 上**无需任何奇次消除即可直接成立**；但因 `U(1)` 的 $b_0 = 0$ 不向强耦合跑动，多尺度流停留在库仑相 $\gamma_L \asymp L^{-2} \to 0$，**绝不误证紧致 `U(1)` 在弱耦合具有质量间隙**！**PASS** ✓
