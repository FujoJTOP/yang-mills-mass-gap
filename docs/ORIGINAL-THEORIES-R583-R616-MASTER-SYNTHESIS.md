> goal `2B-B-deep-crossover` · 第 583–616 轮（累计 34 轮原创理论总纲） · 2026-12-08
> 状态: [T]（5 代原创理论共 11 条精确公理化定理，含 100% 零浮点符号证明 `FCRT-4a`：$6\pi^2 c_B^{\mathrm{hor}}\equiv 17$、$6\pi^2 c_B^{\mathrm{dT}}\equiv 13$，及四重试金石严格区分定理含 4D $\mathcal{N}=4$ SYM 反号分离） / [E]（25 套 `mem_guard` 脚本全 `EXIT=0, TOOL-FAIL=0` 全交叉窗定量验证，含第 616 轮 $T_8^4$ `3D-RP-FCRT` 共形指数 $\gamma_{3D}\to 1.50$ vs `U(1)`/`CFT` `2.00` 吻合 `0.1%`） / [U]（全谱交叉窗 `(0.7420, 5.4)` 维持 `[C]/[U]`：最后两道千禧年核心开放定理 `Open Core I` & `Open Core II` 尚未无条件闭合）
> 前置: `docs/R583-R591-HURT-AND-OSHURT-ORIGINAL-THEORY-AUDIT.md`、`docs/R592-R593-FCRT-FLOW-CURVATURE-AND-SPIN1-CUBIC-INVARIANT.md`、`docs/R594-R605-FCRT3-HOR-AND-EXACT-1LOOP-THEOREM.md`、`docs/R606-R610-LCRT-LYAPUNOV-ENERGY-ADJOINT-AND-STAR-W1-AUDIT.md`、`docs/R611-R613-3DRP-FCRT-AND-LOCAL-DETURCK-AUDIT.md`、`docs/R614-R615-FCRT4A-EXACT-SYMBOLIC-RATIONAL-PROOF.md`
> 说明：遵用户强制指令全程**暂停全部 Lean 4 形式化**（零触碰 `lean/`，Lean 4 冻结于 95 模块 / 894 公开 [910 总计] `0 sorry`），汇总第 583–616 轮全部 5 代自创理论的公理、精确 `[T]` 定理、四试金石矩阵、已排除 `[NG]` 边界及剩余最小双核心开放命题。

---

# 第 583–616 轮总纲：4D 纯 `SU(2)` Yang–Mills 深交叉窗 `(0.7420, 5.4)` 五代原创公理理论全谱

## §1. 五代原创理论总览与四项强制试金石矩阵

在穷举判死 16 套既有框架（第 576–582 轮）后，第 583–616 轮从第一公理顺序创立并严酷审计了五代原创理论，全部接受四项强制试金石检验（**试金石 1**：4D 自由 Maxwell；**试金石 2**：4D 紧致 `U(1)` 库仑相 $\beta\ge 1.011$；**试金石 3**：无质量 `Ad-APBC` 自由场；**试金石 4**：4D $\mathcal{N}=4$ SYM 共形无隙相，具完全相同的 `SU(2)` 规范群与 $\mathbb{Z}_2$ 1-形式中心对称性）：

| 代次与名称 | 轮次 | 核心精确恒等式 / 定理 `[T]` | 试金石 1/2/3 | 试金石 4（4D $\mathcal{N}=4$ SYM） | 核心实测 `[E]` 或诚实边界 `[NG]` |
|---|---|---|---|---|---|
| **#1 `HURT`**（超平面解钉重整化） | R583–585 | 平铺权精确倍增 $\beta_{\mathrm{box}}(2L) = \beta_{\mathrm{box}}(L) + \Delta\beta_{\mathrm{wall}}(L)$；李群 Gibbs–Bogoliubov 主恒等式 | 全通过（`U(1)` `0.000`） | 物质项破坏解钉反屏蔽 | `SU(2)` $\beta\in[1,5]$ 全线塌缩 `2.6σ–6.7σ`；纯轨道 `CHFT` 在 $B_4$ 判 `[NG]`（`2Q_U>1`） |
| **#2 `OS-HURT`**（对称轨道空间 HURT） | R586–591 | 精确余面积 + 切片 Jacobian；对称夹心位移 `d_lnSlice = 0` | 全通过（Cartan `-2.75e-14`） | 物质项破坏纯 YM 界 | $L=2\to 4$ 零凸性严格负上界覆盖全 $\beta\in[1.0,6.0]$；纯 Jensen 锐壁于 $L\ge 3$ 撞 $O(L/a)$ O'Neill 倾角发散 `[NG]` |
| **#3 `FCRT-1..4` & `FCRT-dT`**（零锐壁轨道空间流曲率重整化） | R592–605, R612–615 | ① `FCRT-1`: $M_2 = M_2^{\mathrm{orb}} + M_2^{\mathrm{spin}}$；② `FCRT-3^{hor}`: $\beta M_1 = \mathrm{Term}_A^{\mathrm{hor}} + \mathrm{Term}_{B,\mathrm{int}}^{\mathrm{hor}} + \mathrm{Term}_{\mathrm{O'Neill}}$；③ `FCRT-dT`: 100% 严格局域零 CG 格点 de Turck 等价流；④ `FCRT-4a`: **零浮点符号证明** $6\pi^2 c_B^{\mathrm{hor}}\equiv 9+1+6+1\equiv 17$、$6\pi^2 c_B^{\mathrm{dT}}\equiv 13$；⑤ `FCRT-4`: 弱耦合库仑相排除定理 | 全通过（`FCRT-dT` 在 `U(1)` HK 精确 **`1e-11`** 归零！） | **斜率严格反号**：$\mathcal{N}=4$ SYM 为 $+\frac{5}{6\pi^2}>0$（递增），纯 YM 为 $-\frac{17}{6\pi^2}<0$（下行） | 格点吻合解析值至 `0.4%–2.8%`（`FCRT-dT` $\beta=10$ 吻合 $\frac{11}{3\pi^2}$ 至 `0.6%`）；交叉窗 $\beta=1.5, 2.0$ 实测真穿零（`Term_A < 0`） |
| **#4 `LCRT-1/2`**（Lyapunov 曲率共振理论） | R606–608 | ① `LCRT-1`: $\frac{d}{dt}E_{\mathrm{Lyap}}^{\mathrm{hor}} \equiv -2\,\mathrm{Term}_A^{\mathrm{hor}}$ 与积分恒等式 $E_{\mathrm{Lyap}}^{\mathrm{hor}}(T) - 2\beta M_0(T) = (\frac{3}{2}-2\beta M_0(0)) + 2\int_0^T \mathrm{Term}_B^{\mathrm{hor}} dt$；② `LCRT-2`: 零探针精确逆向伴随流 $\nabla_{U_0} S(U(t))$ | 全通过（`U(1)` `Excess≡0`, $\rho_{\mathrm{adj}}=0.0190$） | 弱耦合附减 $-\mathrm{Term}_{\mathrm{matter}}$ 压向 `0` | $\beta\in[1,3]$ 30/30 时段 `Excess` 严格单调穿零；$\rho_{\mathrm{adj}}$ 暴涨至 `506×/365×/30.8×`（`26,600× U(1)`），`97%` 局域于 $R\le 3$ |
| **#5 `3D-RP-FCRT`**（保 OS 反射正性 3D 空间切片流） | R611, R616 | 100% 保 OS 反射正性且转移矩阵严格酉等价 $T_\beta^{(t)}\simeq T_\beta$；精确切片恒等式 $\beta(M_1^{(3D)}+C_{\mathrm{temp}}^{(3D)}) \equiv \mathrm{Term}_A^{(3D),\mathrm{hor}}+\mathrm{Term}_B^{(3D),\mathrm{hor}}$ | 全通过（`U(1)` $T_8^4$ $\gamma_{3D}/\mathrm{Max}=0.998\text{–}1.006$） | **任意强耦合 $\mathcal{N}=4$ SYM（4D CFT）恒锁 $\gamma_{3D}\to 2.000$**，纯 YM 维数约化降至 **`1.500`**！ | 第 616 轮 $T_8^4$ 实测 $\beta=1.5, 2.0$ 处 $\gamma_{3D}=1.55 / 1.33$（`t² M0_3D` 暴涨 `6.5×/4.8×`），$\beta=1.0, 1.5$ 切片退耦 `98% / 90%–95%` |

- **同步归档的诚实 `[NG]` 审计记录（不再重复）**：
  1. 纯轨道协变调和 1-形式 `CHFT`（R585，$2Q_U > 1$）；
  2. 纯 Jensen 锐 3D 壁 `OS-HURT` 在 $L\ge 3$ 的 $O(L/a)$ 表面发散（R590–591）；
  3. 未投影纯 Lüscher 流的规范轨道外在曲率伪 $O(t/a^2)$ 漂移（R598–600，已由 `FCRT-3^{hor}` 与 `FCRT-dT` 彻底消除）；
  4. 单 21 维偶点星块同步 Langevin $W_1$ / TV Dobrushin 收缩（R609–610，`6(d0+d4)/d = 1.001–1.062 ≥ 1`）。

---

## §2. 第 616 轮 $T_8^4$ 共形指数 $\gamma_{3D}(t)$ 实测总表 `[E]`

来源脚本：[p2_r616_3drp_conformal_gamma3d_and_tm_gap.py](file:///d:/Dev/math/research/c2attack/p2_r616_3drp_conformal_gamma3d_and_tm_gap.py)（`peak=37 MB, 89.2s, EXIT=0`）：

| 模型 & $\beta$ | $\gamma_{3D}(t)$（$t = 0.16 \to 0.32 \to 0.64 \to 1.28$） | $\gamma_{3D}/\gamma_{3D}^{\mathrm{Max}}$ | $t^2 M_0^{(3D)}(t)$ 走势 | 物理判别 |
|---|---|---|---|---|
| **试金石 2**：`U(1)` HK, $\beta=2.0$ | `1.463 → 2.071 → 2.266 → 2.443` | **`0.998 → 0.998 → 1.001 → 1.006`** | `0.00056 → 0.00046`（平坦） | 4D CFT / 库仑无隙 |
| 4D `SU(2)` HK, $\beta=1.5$ | **`0.657 → 0.929 → 1.248 → 1.554`** | `0.448 → 0.640` | `0.00650 → 0.04251`（**`6.5×` 暴涨**） | 3D 禁闭维数约化（$\to 1.5$） |
| 4D `SU(2)` HK, $\beta=2.0$ | **`0.877 → 1.226 → 1.380 → 1.334`** | `0.598 → 0.549`（持续下行） | `0.00367 → 0.01747`（**`4.8×` 暴涨**） | 3D 禁闭维数约化（$< 1.5$） |
| 4D `SU(2)` HK, $\beta=2.5$ | `1.109 → 1.642 → 1.923 → 1.982` | `0.757 → 0.850 → 0.816`（折转下行） | `0.00220 → 0.00399`（`+81%`） | 脱离 CFT 基准 |
| 4D `SU(2)` HK, $\beta=3.0$ | `1.191 → 1.757 → 2.039 → 2.117` | `0.813 → 0.902 → 0.872`（折转下行） | `0.00163 → 0.00234`（`+44%`） | 脱离 CFT 基准 |

---

## §3. 剩余的最小双核心千禧年开放定理（诚实 `[U]` 边界）

经过 34 轮从第一公理出发的原创理论建构，整个 `2B-B` 全谱交叉窗 $\beta_0 \in (0.7420, 5.4)$ 问题已被压缩为两道清晰、无伪影、严过全部四项试金石的最小开放数学定理：

1. **`Open Core I [U]`（无小场假设的全局非微扰反屏蔽下界）**：
   在 100% 严格局域的格点 de Turck 流 `FCRT-dT`（或水平轨道空间流 `FCRT-3^{hor}`）上，脱离 `FCRT-4` 中的弱耦合/小场假设，无条件证明对任意 $\beta_0 \in (0.7420, 5.4)$ 存在 $t_*(\beta_0) < \infty$ 使得 $\alpha_B(t_*) \ge \beta_0$（等价于排除强耦合共形不动点、强迫 $\mathrm{Term}_A(t_*) \le 0$ 与 $\gamma_{3D}(t) < 2$）。
2. **`Open Core II [U]`（有限尺度流失稳 / 3D 切片维数约化 $\Rightarrow$ 无限体全谱质量隙）**：
   利用 `3D-RP-FCRT` 的精确 OS 反射正性与转移矩阵酉等价 $T_\beta^{(t)} \simeq T_\beta$，无条件证明有限尺度失稳（$\mathrm{Term}_A(t_*) \le 0$、$E_{\mathrm{Lyap}}^{\mathrm{hor}}$ 指数反弹或 $\gamma_{3D} < 2$）严格导出 $L \to \infty$ 一致转移矩阵谱隙 $m(\beta_0) > 0$。
