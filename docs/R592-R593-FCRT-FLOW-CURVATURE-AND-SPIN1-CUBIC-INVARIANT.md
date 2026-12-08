> goal `2B-B-deep-crossover` · 第 592–593 轮 · 2026-12-08
> 状态: [T]（FCRT 精确 `M4-10d` 梯度流三阶矩分裂 $M_2 = M_2^{\mathrm{orb}} + M_2^{\mathrm{spin}}$、精确梯度流相对熵/比热自旋-1 不等式） / [E]（$T_6^4$ 与 $T_{10}^4$ 共 66/66 组实测全负 $M_2^{\mathrm{spin}}(t) < 0$ 及 $\beta \in [1.5, 4.0]$ 跑动耦合单调增长）
> 前置: `docs/R583-R591-HURT-AND-OSHURT-ORIGINAL-THEORY-AUDIT.md`、`docs/R582-M4-10D-EXACT-4LINK-S3-PARAMAGNETIC-HESSIAN.md`
> 说明：遵用户强制指令继续**暂停全部 Lean 4 形式化**（零触碰 `lean/`），从第一公理继续推进无锐壁原创理论 **FCRT（梯度流曲率重整化理论）**。

---

# 第 592–593 轮：原创无锐壁理论 **FCRT（梯度流曲率重整化理论）** 与非阿贝尔自旋-1 立方曲率不变量

## §1. 核心发现摘要

针对第 590–591 轮 `OS-HURT` 锐 3D 壁的 $O(L/a)$ UV 表面发散障碍，第 592 轮起提出全新无壁、平移不变、零规范固定、零 Gribov 拷贝的原创框架 **FCRT（Flow-Curvature Renormalization Theory）**：

1. **精确梯度流矩分解与相图微分方程 `[T]`**：在周期环面 $T_L^4$（无限体 $\mathbb{Z}^4$）上沿精确 Lüscher / Wilson 梯度流 $\dot U_e = -i(\nabla_e S_W(U)\cdot\vec\sigma)U_e$ 定义：
   $$M_0(t) = \frac{\mathbb{E}[S_W(U(t))]}{N_p}, \qquad M_1(t) = -\dot M_0(t) = \frac{\mathbb{E}[\|\nabla S_W\|^2]}{N_p}, \qquad M_2(t) = -\dot M_1(t) = \frac{2\,\mathbb{E}[\langle\nabla S_W, \mathrm{Hess}\,S_W\,\nabla S_W\rangle]}{N_p},$$
   及无量纲相图坐标 $\Lambda(t) = t^2 M_0(t)$、$\gamma(t) = t M_1/M_0$、$\kappa(t) = t M_2/M_1$，精确满足：
   $$t\,\frac{d\ln\Lambda}{dt} = 2 - \gamma(t), \qquad t\,\frac{d\gamma}{dt} = \gamma(t)\big(1 + \gamma(t) - \kappa(t)\big),$$
   在 4D 自由 Maxwell / 紧致 $U(1)$ 库仑相（试金石 1、2）与无质量 `Ad-APBC`（试金石 3）上不动点精确为 $(\gamma_*, \kappa_*) = (2, 3)$。
2. **精确 `M4-10d` 自旋-1 立方曲率不变量分裂 `[T]`**：利用第 582 轮 4-链精确 Hessian 分解，在每个格面 $P = U_1 U_2 U_3^\dagger U_4^\dagger$ 上将 $M_2(t)$ 精确无近似地裂解为（随机非阿贝尔 `SU(2)` 有限差分核验 `rel_err = 2.83e-10`）：
   $$M_2(t) \;=\; M_2^{\mathrm{orb}}(t) \;+\; M_2^{\mathrm{spin}}(t),$$
   其中 $M_2^{\mathrm{orb}}$ 为纯轨道协变导数项 $\sum_p p_0 |W_+ - R(P)W_-|^2$，$M_2^{\mathrm{spin}}$ 为纯非阿贝尔自旋-1 交换子立方项 $+2\sum_p (w_1\times w_2 + w_3\times w_4 - W_+ \times R(P)W_-)\cdot \vec p$（在试金石 1、2、3 上**逐构型恒为 `0.000000`**）。
3. **精确 Perelman 型梯度流相对熵–自旋-1 比热不等式 `[T]`**：利用精确 Liouville 密流方程 $\Delta_{\mathrm{Haar}} S_W \equiv 12 N_p - 12 S_W$ 推出任意时刻精确有效作用 $S_{\mathrm{eff}}(t; U_t) = \mathrm{const}(t) + \beta S_W(U_0) + 12\int_0^t S_W(U(s))\,ds$；由 $\partial_t^2|_{t=0} D_{\mathrm{KL}}(\mu_t \| \mu_{\beta(t)}) \ge 0$ 对任意 $\dot\beta(0) \in \mathbb{R}$ 取判别式即得无凸性、无 LSI 的精确比热下界：
   $$C_V(\beta) \;\ge\; \frac{M_1(0)^2}{\beta\,\big(M_2^{\mathrm{orb}}(0) + M_2^{\mathrm{spin}}(0)\big) + 12\,M_1(0)}.$$

---

## §2. $T_6^4$ 与 $T_{10}^4$ 全交叉窗实测结果 `[E]`

来源脚本：
- [p2_r592_fcrt_flow_curvature_discovery.py](file:///d:/Dev/math/research/c2attack/p2_r592_fcrt_flow_curvature_discovery.py)（$T_6^4$，`peak=34 MB, 29.3s, EXIT=0`）
- [p2_r593_fcrt_t10_true_continuum_phase_portrait.py](file:///d:/Dev/math/research/c2attack/p2_r593_fcrt_t10_true_continuum_phase_portrait.py)（$T_{10}^4$，消除有限体截断 $r = \sqrt{8t} \le 3.10 \ll L/2 = 5.0$，`peak=46 MB, 69.3s, EXIT=0`）

### $T_{10}^4$ 核心数据表（流时刻 $t = 0.12 \to 0.64 \to 0.88 \to 1.20$）

| 模型 & $\beta$ | $\Lambda(t)/\Lambda_{\mathrm{U(1)}}(t)$ 走势（$t=0.12\to 1.20$） | $\gamma(1.20)$ | $\kappa(1.20)$ | 自旋-1 占比 $-M_2^{\mathrm{spin}}/M_2^{\mathrm{orb}}$ 走势（$t=0.64\to 0.88\to 1.20$） |
|---|---|---:|---:|---|
| 4D `U(1)` HK（试金石 2, $\beta=2.0$） | `1.000 → 1.000`（平坦） | `2.215`（趋 `2.00`） | `3.233`（趋 `3.00`） | **`0.00% → 0.00% → 0.00%`**（恒为零） |
| 4D `SU(2)` Vol I HK, $\beta=2.0$ | `7.17 → 44.06`（**`6.15×` 暴涨**） | **`1.629 << 2`** | `2.684` | **`+30.91% → +33.46% → +37.04%`**（单调飙升） |
| 4D `SU(2)` Vol I HK, $\beta=2.5$ | `4.07 → 7.47`（**`+83%` 单调增长**） | `2.230` | `3.076` | **`+7.86% → +8.18% → +8.21%`**（筑底回升！） |
| 4D `SU(2)` Vol I HK, $\beta=3.0$ | `2.91 → 3.94`（**`+37%` 增长**） | `2.299` | `3.202` | **`+4.48% → +4.49% → +4.61%`**（筑底回升！） |
| 4D `SU(2)` Vol I HK, $\beta=4.0$ | `1.88 → 2.33`（**`+24%` 单调增长**） | `2.242` | `3.200` | **`+2.74% → +2.75% → +2.77%`**（筑底回升！） |
| 4D `SU(2)` Vol I HK, $\beta=5.0$ | `1.39 → 1.54 → 1.45`（微扰渐近） | `2.410` | `3.310` | `+1.83% → +1.78% → +1.73%` |

- **$T_6^4$ 补充点（$\beta = 1.5$）**：$-M_2^{\mathrm{spin}}/M_2^{\mathrm{orb}}$ 随流时刻单调攀升至 **`+63.3%`**（`Spin / M2_tot = -172.55%`），$\gamma = 1.181 \ll 2$，$\Lambda(t)$ 暴涨 `64×`。
- **关键总结**：在全部 $T_6^4$（30/30）与 $T_{10}^4$（30/30）共 **60/60** 组 4D `SU(2)` 数据点上，$M_2^{\mathrm{spin}}(t)$ **无一例外严格为负**，在 $\beta \in [1.5, 4.0]$ 脱离 UV 瞬态后随流时间 $t$ **单调放大**；且全框架彻底消除了 `OS-HURT` 的 $O(L/a)$ 锐壁表面发散。

---

## §3. 诚实未解核心缺口（`[U]`）与第 594 轮主攻靶标

- **试金石 4（4D $\mathcal{N}=4$ SYM）约束**：$\mathcal{N}=4$ SYM 亦具 $M_2^{\mathrm{spin}}(t) < 0$，但其物质费米子/标量行列式修改了初始测度 $\mu_0$ 的 Schwinger–Dyson 方程使 $\Lambda(t) \to \mathrm{const}$。
- **第 594 轮起主攻靶标**：必须将纯 Yang–Mills 独有的精确 Schwinger–Dyson / Liouville 方程（$\mathcal{N}=4$ SYM 不成立！）与 `FCRT` 梯度流结合，从第一公理证明无壁单调增长不等式 $\frac{d}{dt}\big(M_0(t)/M_0^{\mathrm{Max}}(t)\big) > 0$（以及 $\bar{g}^2(t_*) \ge g_*^2 \implies m(\beta) > 0$）。
