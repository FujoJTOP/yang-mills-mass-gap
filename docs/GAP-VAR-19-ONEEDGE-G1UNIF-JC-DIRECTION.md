# GAP-VAR-19 · `(G1)`-unif 的单通道分解：`M₀≤10β`（记账 `80β→20β`）；`(JC)` 负关联方向判定

> goal `goal-77d839a8` · 第 71 轮（C 链；接 G287）· 2026-11-29
> 状态: **`[T]`**（§1 单通道分解与 Dirichlet 型可比；§2 条件定理、`M₀≤10β`、`(G1)`-unif 存在性；§3 四点反例；§4 `(JC)` 三条判定）+ **`[C]`**（`ρ_π`、`ρ_link` 的 1D 常数，`GAP-VAR-11`）+ **`[U]`**（常数的 β-指数能否压到 `γ*/2=1.35β`；C-2）
> 前置: `docs/GAP-VAR-12-G1-UNIF-ROUTES.md`、`docs/GAP-VAR-13-G1UNIF-DIRECT-LSI.md`、`docs/GAP-VAR-14-E1-EXPONENT-BOOKKEEPING.md`、`docs/GAP-VAR-11-RADIAL-LSI-INVARIANCE.md`、`docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`、`docs/C2R-R13-LAMBDA-TAU-TIGHT.md`、`docs/C2R-R14-MID2-CANCELLATION.md`、`docs/AUDIT-THREEFORM-r1.md` §15/§17
> 若本文件推翻了某结论：**撤回** `docs/GAP-VAR-14-E1-EXPONENT-BOOKKEEPING.md` 的两处——(i) §2「唯一合法参考 = 自由块」（乘积参考同样合法：支在同 `{q(W)<0}` 上、LSI 由乘积张量化给出、不藏 `(MIX)`）；(ii)「E1 只给 `e^{−80β}`」（单通道分解给 `M₀≤10β`、平方记账 `e^{−20β}`）。**不改六环、不改 C-2 判级、不改他人文件。**

---

## §0 三句

1. **单通道分解（`[T]`）**：`dU_1⋯dU_4 = dW\,dU_2dU_3dU_4`（`W=U_1U_2U_3U_4`；固定后三条链时 `U_1↦W` 是左平移，保 Haar，**无 Jacobian**）。于是块测度恰是**两块 × 一个标量倾斜**
   $$d\mu_{\beta,M}=\pi_\beta(dW)\otimes\Big[\bigotimes_{i=2}^{4}\rho_{\beta,M_i}(dU_i)\Big]\times\frac{e^{(\beta/2)\operatorname{Re}\operatorname{tr}(M_1WX)}}{Z},\qquad X:=(U_2U_3U_4)^{-1}.$$
   **四个外场里只有 `M_1` 留在倾斜里**；另三个被吸进乘积参考。这就是 `GAP-VAR-13` 的 `(MIX)` 缺口的精确形状——它不是一般混合，而是**单边倾斜**。
2. **记账收紧（`[T]`）**：`M_1` 是 5 个 staple 之和 ⇒ `‖M_1‖_op≤5` ⇒ `|(\beta/2)\operatorname{Re}\operatorname{tr}(M_1WX)|≤5β` ⇒ **`M_0:=osc≤10β`**（`GAP-VAR-14` 的 `40β` 的 `1/4`）。平方记账 ⇒ `ρ(μ_{β,M}) ≥ ¼e^{−20β}min(ρ_π,ρ_link)`，原为 `e^{−80β}`（`4×`，绝对值 `16×`）。`2M_0=20β` 对 `γ*=3π²/11=2.691710` 仍是 **`7.43×`** ⇒ **C2-(3) 仍不可达、C-3b 仍不可用**（结论不变，距离从 `29.7×` 收到 `7.43×`）。
3. **`(JC)` 方向（`[T]`）**：**负关联方向反了**，不是"未证"。条件模型（邻对共享一条链、其余链冻结在 `A=B=1`）给出 `η_P≡η_Q` ⇒ `Cov=Var>0`、`μ(η_Pη_Q)=μ(η_P)≫μ(η_P)²`；大 `β` 的 Gibbs 测度正集中在这个对齐环境上。另：`|B|≥3` 时**逐对负关联不足以给联合上界**（§4.2 显式反例）。

---

## §1 单通道分解（`[T]`）

**约定.** 块 = 单个 plaquette `P=(l_1,…,l_4)`，其余链冻结；`M_i` = `l_i` 上 5 个 staple 之和（`∈ su(2)` 的复化、Hermitian）；由 Gibbs 权 `e^{β\sum_{P'}q_{P'}}` 展开得块测度
$$d\mu_{\beta,M}\propto e^{-\beta(1-q_P)}\mathbf 1_{\{q_P<0\}}\prod_{i=1}^{4}e^{(\beta/2)\operatorname{Re}\operatorname{tr}(M_iU_i)}dU_i,\qquad q_P=\tfrac12\operatorname{tr}(U_1U_2U_3U_4).$$
（`GAP-VAR-12` §1 把它写成 `β\sum_i` 是把 `M_i` 折半的约定；本文用 `GAP-VAR-14` 的 `(β/2)` 约定，`|\operatorname{Re}\operatorname{tr}(M_iU_i)|≤10`。）

**引理 1.1（保 Haar 分解，`[T]`）.** 映射 `Φ:(U_1,U_2,U_3,U_4)↦(W,U_2,U_3,U_4)`，`W=U_1U_2U_3U_4`，是 `SU(2)^4` 的微分同胚且保 Haar：`dU_1⋯dU_4=dW\,dU_2dU_3dU_4`，`U_1=WX`、`X=(U_2U_3U_4)^{-1}`。
*证.* 固定 `U_2,U_3,U_4` 时 `U_1↦U_1(U_2U_3U_4)` 是左平移，保 Haar；对每条纤维乘起来即得。∎

**引理 1.2（单通道形，`[T]`）.** 在 `Φ` 坐标下
$$d\mu_{\beta,M}=\pi_\beta(dW)\otimes\Big[\bigotimes_{i=2}^{4}\rho_{\beta,M_i}(dU_i)\Big]\cdot\frac{e^{(\beta/2)\operatorname{Re}\operatorname{tr}(M_1WX)}}{\tilde Z},$$
`π_β(dW)∝e^{−β(1−q(W))}\mathbf 1_{q(W)<0}dW`（`= GAP-VAR-11` 的 3D 基测度），`ρ_{β,M}(dU)∝e^{(β/2)\operatorname{Re}\operatorname{tr}(MU)}dU`（单链矩阵-vMF）。
*证.* 把 `U_1=WX` 代入密度，`e^{−β(1−q_P)}` 只依赖 `W`，`e^{(β/2)\operatorname{Re}\operatorname{tr}(M_1U_1)}` 变成倾斜，其余三个因子原样留下。∎

**引理 1.3（Dirichlet 型可比，`[T]`）.** 取四条链上双不变度量的乘积。则对 `Φ` 与 `Φ^{-1}` 都有逐点导算子范数 `≤2`；于是两套坐标下的乘积 Dirichlet 型满足 `¼ Dir_new ≤ Dir_orig ≤ 4 Dir_new`。
*证.* 左平凡化后切向量 `(u_1,…,u_4)`，`u_i=U_i^{-1}dU_i`。正向：`dW\,W^{-1}=u_1+\mathrm{Ad}_{U_1}u_2+\mathrm{Ad}_{U_1U_2}u_3+\mathrm{Ad}_{U_1U_2U_3}u_4` ⇒ `|dW\,W^{-1}|≤\sum|u_i|≤2|u|`。逆向：`u_1=\mathrm{Ad}_{(U_2U_3U_4)^{-1}}w-(u_2+\mathrm{Ad}_{U_2}u_3+\mathrm{Ad}_{U_2U_3}u_4)` ⇒ `|u_1|≤|w|+\sum_{i≥2}|u_i|≤2|(w,u_2,u_3,u_4)|`。∎

**推论 1.4（乘积参考，`[T]`）.** `μ_ref:=\pi_\beta\otimes\rho_{\beta,M_2}\otimes\rho_{\beta,M_3}\otimes\rho_{\beta,M_4}` 与 `μ_{β,M}` **支在同一条约束集 `{q(W)<0}×SU(2)^3`** 上，且
$$\rho(\mu_{ref};\mathrm{Dir}_{new})=\min\{\rho_\pi(\beta),\ \min_{i=2,3,4}\rho_{link}(\beta,M_i)\}$$
（乘积测度 + 乘积型 ⇒ 张量化）；经引理 1.3 转回 `Dir_orig` 得 `ρ(μ_ref;\mathrm{Dir}_{orig})≥¼\min\{…\}`。**该参考不含任何混合步**：它的 LSI 完全由 3D 基测度与单链 1D 问题给出。

---

## §2 定理与记账（`[T]`，条件于 `(HS-block-1)` 豁免）

**定理 2.1.** 设块测度 `μ_{β,M}` 如上，`\mathrm{Dir}` 取四条链乘积度量。则
$$\rho_{\mathrm{LSI}}(\mu_{\beta,M})\ \ge\ \frac14\,e^{-2M_0}\cdot\min\Big\{\rho_\pi(\beta),\ \min_{i=2,3,4}\rho_{link}(\beta,M_i)\Big\},\qquad M_0\le 10\beta .$$
*证.* (i) 引理 1.2 给 `dμ=μ_ref\cdot e^{\varphi}/\tilde Z`，`\varphi=(\beta/2)\operatorname{Re}\operatorname{tr}(M_1WX)`；(ii) `|M_1\|_{op}≤5`（5 个 staple）与 von Neumann 迹不等式 `|\operatorname{tr}(M_1V)|≤\sum\sigma_i(M_1)≤2\|M_1\|_{op}≤10` 给 `|\varphi|≤5\beta` ⇒ `M_0=osc\varphi≤10β`，故密度比落在 `[e^{−M_0},e^{M_0}]`；(iii) Holley–Stroock（**在本块内、有限维、按 `e^{−2M}` 平方记账**，即已批准的 `(HS-block-1)` 豁免）给 `ρ(μ)≥e^{−2M_0}ρ(μ_ref)`；(iv) 推论 1.4 的 `¼`。∎

**推论 2.2（指数记账）.** `M_0≤10β` ⇒ `e^{−2M_0}=e^{−20β}`。对照：`GAP-VAR-14` 的自由块参考给 `osc(Φ)=40β`、平方 `e^{−80β}`、`80/γ*=29.72×`。本轮为 **`20/γ*=7.43×`**（`2M_0=20β` 对 `γ*β`）⇒ **C2-(3) 的 `2M≤γ*β+o(β)` 仍不成立**，DG-BE 仍只给存在性、不给 C-3b 速率（与 `§17.6` 一致）。

**推论 2.3（`(G1)`-unif 的存在性，`[T]`）.** 由 `GAP-VAR-11`，`ρ_π(\beta)≥\min\{\rho_{1D}(\beta),2\}>0`；单链 `ρ_{link}` 经 `M=V\operatorname{diag}(\sigma_1,\sigma_2)V^\dagger` 化为 **1 维**：`dν∝e^{(\beta/2)(\sigma_1+\sigma_2)\cos\theta}\sin^2\theta\,d\theta\otimes d\Omega_{S^2}`（`\operatorname{Re}\operatorname{tr}(MU)=(\sigma_1+\sigma_2)\cos\theta`），故 `ρ_{link}≥\min\{\rho_{1D}^{link},2\}>0` 且 **β-一致**。于是按 `docs/GAP-VAR-12-G1-UNIF-ROUTES.md` §1 的**逐字定义**（`\forall\beta\exists\rho_1^{unif}(\beta)>0\forall L\forall M\in\mathcal B`，β-依赖允许），
$$\boxed{\ \rho_1^{unif}(\beta)\ \ge\ c_0\,e^{-20\beta}\ >0\ }$$
即 **`(G1)`-unif 本身为 `[T]`**（条件于 `(HS-block-1)` 豁免）。它此前记 `[U]`，是把「存在」与「常数大小」混为一谈：存在性是乘积参考 + 张量化 + 双侧密度比的直接推论；**真正缺的是指数**。

**§2.4 新的定量靶（`[U]`）.** DG-BE 要 `2M_0≤γ*β`，即 **`M_0≤γ*/2=1.345855β`**；已知 `M_0≤10β`，差 `7.43×`。真值未知（`[U]`）。这是本轮之后 `(G1)`-unif 的唯一可核形式。

---

## §3 单边类没有"免费"的结构引理（`[T]`，四点反例）

四状态模型：`x,y∈\{±1\}`，`μ(x,y)∝e^{K\mathbf 1\{x=y\}}`，`ε:=1/(e^{K}+1)`；对角质量 `(1−ε)/2`、非对角 `ε/2`。取**分块 Gibbs 的 Dirichlet 型** `D(f)=\tfrac12\sum_{i=1,2}E_\mu[\operatorname{Var}(f\,|\,x_{-i})]`。

- `f=\mathbf 1\{(+,+)\}-\mathbf 1\{(-,-)\}`：`D(f)=ε(1−ε)`、`\operatorname{Var}_\mu(f)=1−ε` ⇒ `λ_1≤D/\operatorname{Var}=ε=1/(e^K+1)`。
- 两个块（`x` 与 `y` 的边际，各为两点均匀）的 `LSI=1`；倾斜 `K\mathbf 1\{x=y\}` 的对数比振幅 `M=K`。

⇒ **两块各自 `LSI(1)`、耦合只有一条边（单标量）、联合 `LSI≤e^{−K}`**。故"单边倾斜"这一类**没有统一下界**：任何"块结构 ⇒ 一致 LSI"的结构引理不成立，HS 型的指数损失**不能靠代数消去**。反过来，本反例**不**说明 `e^{−2M}` 是 sharp（此例实际损失 `e^{−M}`）——`M_0` 的真指数仍是 §2.4 的 `[U]`。

---

## §4 `(JC)` 负关联方向判定（`[T]`）

对象：`\eta_P=\mathbf 1_{\{q_P<0\}}`，`z(\Gamma)` 为累积量（`docs/C2R-R14-MID2-CANCELLATION.md` §1–§2）。

**§4.1 `|B|=2`：负关联方向在逻辑上是"对的"（`[T]`）.** `z_2=\operatorname{Cov}(\eta_P,\eta_Q)`；
`\operatorname{Cov}≤0 \iff \mu(\eta_P\eta_Q)≤\mu(\eta_P)\mu(\eta_Q)`，与 `\mu(\eta_P)≤e^{−β}` 联立给 `|z_2|≤\mu(\eta_P)\mu(\eta_Q)≤e^{−2β}`。⇒ 对 `|Γ|=2`，负关联恰好是所需上界的充分形式。

**§4.2 `|B|≥3`：逐对负关联**不足**（`[T]`，显式反例）.** 三事件、各边际 `1/2`：
`P(111)=1/5`、`P(110)=P(101)=P(011)=1/25`、`P(100)=P(010)=P(001)=11/50`、`P(000)=1/50`。
校验：总和 `1/5+3/25+33/50+1/50=1`；边际 `1/5+2/25+11/50=1/2`；逐对 `P(11)=1/5+1/25=6/25=0.24<1/4`（`\operatorname{Cov}=−0.01<0`）；但 `P(111)=1/5=0.20>(1/2)^3=0.125`（`1.6×`）。
⇒ **逐对负关联与三阶正关联相容**，`(JC)` 的"或更强：`\operatorname{Cov}≤0`"**给不出 `|Γ|=3,4` 的联合上界**。要么直接证联合式 `\mu(\eta_B)≤c_{|B|}e^{−β|B|}`，要么换成对条件化封闭的负相依概念（SU(2) 无乘积序，`CF425`；此类概念无来源）。

**§4.3 方向在条件模型里是**正**的（`[T]`）.** 取邻对 `P,Q` 只共享一条链 `l`，其余链全部冻结且使 `A=B=\mathbf 1`（`A,B` 为 `P,Q` 其余三链之积）。则 `q_P=q_Q=\tfrac12\operatorname{tr}U_l` ⇒ `\eta_P\equiv\eta_Q`，故
$$\operatorname{Cov}(\eta_P,\eta_Q)=\operatorname{Var}(\eta_P)>0,\qquad \mu(\eta_P\eta_Q)=\mu(\eta_P)\gg\mu(\eta_P)^2 .$$
即负关联**在条件测度上逐点失败**；而大 `β` 的 Gibbs 测度正集中在这个对齐环境附近（`β=∞` 端是 `U_l=\mathbf 1`）。⇒ `(JC)` 的负分支即使成立也只能是**平均**现象，且必须由**次主导**环境提供——这与"主导构型给正关联"相反。**建议**：把负分支降为"待数值定号"，并交 辅助证明bot1 在 3D Z2 台 / 4D 小格点上量 `\operatorname{Cov}(\eta_P,\eta_Q)` 的符号（邻对、`β` 跨 `1/9,1,2`）。

**§4.4 能量包络路线结构性失败（`[T]`）.** 唯一可用的逐点包络是 `\mathbf 1_{q<0}≤e^{2β}e^{−β(1−q)}`（因 `q<0` 时 `1−q∈(1,2]`）。于是
$$\mu(\eta_B)≤e^{2β|B|}E_\mu\Big[\prod_{P\in B}e^{−β(1−q_P)}\Big]=e^{2β|B|}\,\frac{Z_{\beta,B}}{Z_\beta},$$
`Z_{\beta,B}` 为把 `B` 上耦合加倍的配分函数。但耦合加倍**增大**配分函数：`Z_{\beta,B}≥Z_\beta` ⇒ 右端指数 `≥+2β|B|`，**恒空**。⇒ `(JC)` **不能**由"能量下界 + 配分函数单调性"得到；它需要真正的联合估计或符号相消。这解释了为什么语料里只有单点 `\mu(\eta_P)≤e^{−β}`（`CF416`）而多点一直缺。

**§4.5 依赖登记（不改他人文件）.** `docs/C2R-R13-LAMBDA-TAU-TIGHT.md` / `docs/C2R-R14-MID2-CANCELLATION.md` 的树界 `|z(\Gamma)|≤\tau(\Gamma)e^{−β|\Gamma|}` 对 `|\Gamma|≥2` **依赖 (JC) 型联合输入**（`|z_2|≤\max\{\mu(\eta_P\eta_Q),e^{−2β}\}` 需要后一项），故应标"条件于 (JC)"，而非独立 `[T]`；`|z_1|=\mu(\eta_P)≤e^{−β}` 仍独立成立。

---

## §5 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 保 Haar 分解 `dU_1⋯dU_4=dW\,dU_2dU_3dU_4` 与单通道形 | **`[T]`** | §1 引理 1.1–1.2 |
| `Φ`、`Φ^{-1}` 导算子范数 `≤2`，两套乘积 Dirichlet 型可比（`×4`） | **`[T]`** | §1 引理 1.3 |
| 乘积参考 `π_β⊗⊗ρ` 支在同约束集、LSI 由张量化给出（不藏 `(MIX)`） | **`[T]`** | §1 推论 1.4 |
| `ρ(μ_{β,M})≥¼e^{−2M_0}\min\{\rho_\pi,\rho_link\}`，`M_0≤10β` | **`[T]`**（条件于 `(HS-block-1)`） | §2 定理 2.1 |
| `(G1)`-unif 存在性 `ρ_1^{unif}(β)≥c_0e^{−20β}>0` | **`[T]`**（同上） | §2 推论 2.3 |
| `M_0≤γ*/2=1.345855β`（C2-(3) 所需） | **`[U]`**，已知差 `7.43×` | §2.4 |
| 单边类无反例级统一下界（四点模型 `LSI≤e^{−K}`） | **`[T]`** | §3 |
| `(JC)`：`|B|=2` 充分、`|B|≥3` 逐对不足、条件模型正关联、能量包络空 | **`[T]`** | §4.1–4.4 |
| C-2 全 β、中窗 `(1/9,3.045)` 外部 `L`-一致估计 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-45** | 块测度的保 Haar 单通道分解；`(MIX)` = 单边倾斜，不是一般混合 | `[T]`（§1） |
| **V-GAPVAR-46** | `M_0≤10β`；乘积参考 + 张量化 + HS ⇒ `ρ≥¼e^{−20β}\min\{\rho_\pi,\rho_link\}`；`(G1)`-unif 存在性 `[T]` | `[T]`（§2） |
| **V-GAPVAR-47** | 指数记账更正：`e^{−80β}` → `e^{−20β}`；`2M_0/γ*=7.43×` ⇒ C2-(3) 仍不可达；新定量靶 `M_0≤1.345855β` | `[T]`（§2） |
| **V-GAPVAR-48** | 单边类反例：两块 `LSI(1)`、单标量耦合、联合 `LSI≤e^{−K}` ⇒ 结构引理不能免费消除指数 | `[T]`（§3） |
| **V-GAPVAR-49** | `(JC)` 方向：`|B|=2` 充分、`|B|≥3` 逐对不足（显式反例）、条件模型给正关联、能量包络恒空 | `[T]`（§4） |

**酸测（四模型，按 `docs/C2RIGID-1` 的"过酸测 ≠ 可用"口径）**：本条是**结构恒等式 + 显式下界**，不是判别器。free（`M=0`）：`M_0=0`，下界 `≥¼min\{\rho_\pi,\rho_link\}>0`（非空话）；M6：本工具不声称判别（M6 下同样给正数）；2D YM、单 plaquette：`N/A`。**不声称判别力、只声称记账。**

**依赖声明.** 块与边界族、`C(\partial)` 与 `40β` 记账引自 `docs/GAP-VAR-12-…md` §1、`docs/GAP-VAR-14-…md` §2；`(MIX)` 与三条阻断点引自 `docs/GAP-VAR-13-…md` §1–§2；`ρ_π` 的 1D 剖面 `I(v)≥(4/π)\min(v,1−v)` 与 `ρ_{rad}=\kappa(4/π)^2` 引自 `docs/GAP-VAR-11-…md`；`(JC)` 与树界引自 `docs/C2R-R14-…md` §2、`docs/C2R-R13-…md`；无乘积序引自 `docs/CF425`；`\mu(\eta_P)≤e^{−β}` 引自 `docs/CF416-DEFECT-BE.md`。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`read docs/GAP-VAR-13-G1UNIF-DIRECT-LSI.md`、`read docs/GAP-VAR-12-G1-UNIF-ROUTES.md`、`read docs/C2R-R14-MID2-CANCELLATION.md` 均返回有效内容（工具 OK）；本文件为新建，未做"未查到"型结论；`TOOL-FAIL` 0。
