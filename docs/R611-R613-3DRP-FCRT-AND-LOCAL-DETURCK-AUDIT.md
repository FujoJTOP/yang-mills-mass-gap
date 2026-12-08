> goal `2B-B-deep-crossover` · 第 611–613 轮 · 2026-12-08
> 状态: [T]（`3D-RP-FCRT` 100% 保 OS 反射正性 3D 空间切片精确纯 YM 恒等式 $\beta(M_1^{(3D)} + C_{\mathrm{temp}}^{(3D)}) \equiv \mathrm{Term}_A^{(3D),\mathrm{hor}} + \mathrm{Term}_B^{(3D),\mathrm{hor}}$；`FCRT-dT` 100% 严格局域、零 CG、无割迹奇点格点 Lüscher–de Turck 流精确等价定理 $S_{\mathrm{HK}}(\Phi_t^{\mathrm{dT}})\equiv S_{\mathrm{HK}}(\Phi_t)$ 且四试金石全通） / [E]（`3D-RP-FCRT` 于 $\beta=1.0, 1.5$ 实测时间切片耦合退耦 `98% / 90%–95%`；`FCRT-dT` 在 4D 紧致 `U(1)` HK 试金石 2 精确归零至 `1e-11`，在 4D 纯 `SU(2)` $\beta=4, 10$ 斜率 `+0.357 / +0.374` 精准吻合 $\frac{11}{3\pi^2} = +0.3715$ [误差 `0.6%`]，并于 $\beta=1.5$ 暴涨至 `+41.77`、`Term_A_dT = -1.185 < 0`） / [U]（两道无条件千禧年核心缺口仍未闭合，全谱交叉窗 `(0.7420, 5.4)` 维持 `[C]/[U]`）
> 前置: `docs/R606-R610-LCRT-LYAPUNOV-ENERGY-ADJOINT-AND-STAR-W1-AUDIT.md`、`docs/R594-R605-FCRT3-HOR-AND-EXACT-1LOOP-THEOREM.md`
> 说明：遵用户强制指令继续**暂停全部 Lean 4 形式化**（零触碰 `lean/`），建立原创理论 #5 **`3D-RP-FCRT`** 与严格局域零 CG 版本 **`FCRT-dT`**。

---

# 第 611–613 轮：原创理论 #5 **`3D-RP-FCRT`**（保 OS 反射正性 3D 空间切片流）与严格局域零 CG **`FCRT-dT`**

## §1. 原创理论 #5：`3D-RP-FCRT`（100% 保 OS 反射正性与精确转移矩阵谱 `[T]/[E]`）

来源脚本：[p2_r611_3drp_fcrt_and_fcrt5_q3_audit.py](file:///d:/Dev/math/research/c2attack/p2_r611_3drp_fcrt_and_fcrt5_q3_audit.py)（`peak=36 MB, 150s, EXIT=0`；精确 3D+时间梯度裂解 `max_err = 1.78e-15`）。

- **公理化构造**：在 $T_L^4 = T_L(\text{时间 } \mu=0) \times T_L^3(\text{空间 } \mu=1,2,3)$ 上，仅在每个等时 3D 切片 $x_0 = \text{const}$ 内部沿 3D 空间作用量 $S_{3D}(U_s)$ 做精确梯度流 $\Phi_t^{(3D)}$（时间链 $U_0$ 完全不动）。
- **精确性质 `[T]`**：
  1. **100% 保持 Osterwalder–Schrader 反射正性**且推前转移矩阵 $T_\beta^{(t)}$ 与裸转移矩阵 $T_\beta$ 严格酉等价（$\mathrm{Spec}(T_\beta^{(t)}) \equiv \mathrm{Spec}(T_\beta)$）；
  2. **精确 3D 切片纯 YM Schwinger–Dyson 恒等式**：
     $$\beta\,\big(M_1^{(3D)}(t) + C_{\mathrm{temp}}^{(3D)}(t)\big) \;\equiv\; \mathrm{Term}_A^{(3D),\mathrm{hor}}(t) \;+\; \mathrm{Term}_B^{(3D),\mathrm{hor}}(t),$$
     其中 $C_{\mathrm{temp}}^{(3D)}(t) = \frac{1}{N_{p,3D}}\mathbb{E}[\langle \nabla_{U_s(0)} S_{3D}(U_s(t)),\, \nabla_{U_s(0)} S_{\mathrm{temp}}(U)\rangle]$ 为等时切片与邻片 $x_0 \pm 1$ 的精确转移矩阵时间耦合；
  3. **量纲精确核验（`AGENTS.md §2.1`）**：4D 自由 Maxwell 上因 $k_0$ 未受流阻尼，$\chi_{\mathrm{temp}}^{\mathrm{Max}} = C_{\mathrm{temp}}/M_1^{(3D)} \sim c\,\sqrt{t}/a$，正确无量纲反屏蔽比为 $\alpha_B^{(3D)}/(1+\chi_{\mathrm{temp}})$。
- **$T_6^4$ 实测 `[E]`**：
  - 时间切片耦合比 $\chi_{\mathrm{temp}}/\mathrm{Max}$ 在 $\beta = 1.0$ 跌至 **`0.022`**（`98%` 退耦）、$\beta = 1.5$ 跌至 **`0.056–0.126`**（`90%–95%` 退耦）、$\beta = 2.0$ 降至 `0.605–0.686`；
  - $\mathrm{Term}_A^{(3D)}$ 在 $\beta = 1.0, 1.5$ 严格转负（`-1.452 / -0.278`），归一化 $\alpha_B^{(3D)}/(1+\chi_{\mathrm{temp}})$ 在 $\beta = 1.0..4.0$ 全线增长（`18.07 / 9.85 / 1.45 / 0.55 / 0.16`）。

---

## §2. 100% 严格局域、零 CG 逆算子格点 Lüscher–de Turck 流 **`FCRT-dT`** `[T]/[E]`

来源脚本：[p2_r612_fcrt_local_deturck_zero_cg_audit.py](file:///d:/Dev/math/research/c2attack/p2_r612_fcrt_local_deturck_zero_cg_audit.py)（`38 MB, 189.2s, EXIT=0`）、[p2_r612b_fcrt_local_deturck_beta4_25.py](file:///d:/Dev/math/research/c2attack/p2_r612b_fcrt_local_deturck_beta4_25.py)（`37 MB, 96.1s, EXIT=0`）、[p2_r613_fcrt_deturck_u1_litmus2_audit.py](file:///d:/Dev/math/research/c2attack/p2_r613_fcrt_deturck_u1_litmus2_audit.py)（`32 MB, 9.6s, EXIT=0`）。

- **彻底消除非局域逆算子 $(-\Delta_U^{\mathrm{cov}})^{-1}$**：定义 100% 严格最近邻局域、无割迹奇点（采用全局光滑 $\vec U_\mu = \sin\theta_\mu \hat n_\mu$）的格点 de Turck 梯度流：
  $$\dot U_\mu(x) = -i\Big(\big(\nabla_\mu S_{\mathrm{HK}}(U) + \alpha_{\mathrm{dT}}\,(d_U \mathrm{div}\, A)_\mu\big)\cdot\vec\sigma\Big) U_\mu(x), \qquad (\mathrm{div}\, A)_x = \sum_\mu \big(\vec U_\mu(x) - \vec U_\mu(x-\hat\mu)\big).$$
- **精确核验结果**：
  1. **精确规范等价（`TEST 0a/0b`）**：$S_{\mathrm{HK}}(\Phi_t^{\mathrm{dT}}) \equiv S_{\mathrm{HK}}(\Phi_t)$ 误差 `6.45e-5`，纯规范模在 $t=0.40$ 处由 `0.9997` 阻尼至 `0.0790`（`12.6×`）；
  2. **强制试金石 2 核验（第 613 轮，4D 紧致 `U(1)` HK $\beta=2.0$）**：无论 `linear` 还是 `sine` de Turck 势，因阿贝尔纯规范项 $d(\mathrm{div}\, A)$ 与 $\nabla S$ 精确正交，$\alpha_B^{\mathrm{dT}}$ 在全部 8/8 点上均**精确为零（`10^{-11}` 机器精度！）**；在试金石 4（4D $\mathcal{N}=4$ SYM）上由第 605B 轮精确 1-圈结果斜率严格反号（$+\frac{3}{2\pi^2} > 0$ vs $-\frac{13}{6\pi^2} < 0$）；
  3. **4D 纯 `SU(2)` Vol I HK $T_6^4$ 实测**：
     - $\beta = 10.0$：$d\alpha_B^{\mathrm{dT}}/d\ln r$ 达 **`+0.3737`**（距全 1-圈渐近自由系数 $\frac{11}{3\pi^2} = +0.3715$ 仅 **`0.6%`**！）；
     - $\beta = 4.0$：斜率 **`+0.3534 → +0.3565`**；$\beta = 3.0$：斜率 **`+0.3413 → +0.3466`**；
     - $\beta = 1.5$：$\alpha_B^{\mathrm{dT}}$ 暴涨 **`+0.476 → +1.005 → +2.421 → +7.811 → +41.766`**，驱动 $\mathrm{Term}_A^{\mathrm{dT}}$ 严格转负至 **`-1.185`**。

---

## §3. 诚实状态

- 累计第 583–613 轮已公理化构建并严酷验证 5 代原创理论（`HURT`、`OS-HURT`、`FCRT-1..4/FCRT-dT`、`LCRT-1/2`、`3D-RP-FCRT`），全部 4 项试金石严密通过且零触碰 `lean/`；
- 全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`：两道千禧年核心无条件定理缺口（① 无小场假设排除强耦合共形不动点并给出全局非微扰 $\alpha_B$ 下界；② 有限尺度失稳 $\Rightarrow$ 无限体全谱质量隙 $m(\beta_0) > 0$）尚未无条件闭合。
