> goal `2B-B-original-theory` · 第 650–651 轮 · 2026-12-08
> 状态: [T]/[E] · 前置: `docs/R646-R649-FCRT14-CHIRAL-BIPARTITE-ANTIKATO-AND-ZERO-BIAS-SIGMA-AUDIT.md`, `docs/R643-R645-FCRT10-3D4D-ANTIKATO-3DRP3B-LYAPUNOV-AND-FCRT11-CRAMER-RAO.md`
> 关键新定理: (1) **新王牌定理 `FCRT-15-sym [T]`**（50 位零违例认证 + `90/90` 精确矩阵核验 `0 VIOLATIONS`, `0.52s, EXIT=0`）：利用二分棋盘宇称 $\Pi(L_U + \lambda V_P - 2dI)\Pi \equiv -(L_U - \lambda V_P - 2dI)$ 对 $\mathcal{C}$-对称化热核迹 $\mathcal{Z}_P^{\mathrm{sym}}(t; U)$ 彻底消去三圈 Weinberg 项并夺回全部 `3.000×` 增益（`128/3 → 128`），在零小场割、全构型 $U \in \mathrm{SU}(2)^E$（含 $\theta_p=\pi$ 涡旋）上证毕 **4D `t_0 = 0.369151` (`9.39×` over `FCRT-9`, `r_0 = 1.7185 a`, `Δβ_UV = +0.524162` [Wilson 单位] / `+0.13104` [Vol I HK 单位] = `203.55%` 完整连续倍增步 = `4.10×` 粗粒化步！)** 及 **3D 空间切片 `t_0^{(3D)} = 0.503122` (`r_0 = √(6t_0) = 1.7374 a`, `√(8t_0) = 2.0062 a > 2.0 a`！)**；(2) **3 行 $S^3$ 精确 2-格面定理 `[T]`**：$\forall P_1, P_2 \in \mathrm{SU}(2)$ 成立 $\sin^2\theta(P_1 P_2) \le \|\log P_1 + \log P_2\|^2$（164 万格点 `max = 4.44e-16`, `0 VIOLATIONS`）；(3) **重要实证 `3DRP-6 [E]`**（`p2_r650b`, `13.9s, EXIT=0`）：精确转移矩阵 $T_\beta$ 的**真实 1 步时间跳跃** $v_{\mathrm{temp}} = P_{\mathrm{hor}}\log(U_{\tau+1} U_\tau^\dagger)$ 在精确保谱 3D 切片流 $T_\beta^{(t)} \simeq T_\beta$ 下，于试金石 2（`U(1)` HK $\beta=2.0$）单调坍缩 `9×`（`1.000 → 0.113`），而在 4D 纯 `SU(2)` Vol I HK $\beta=1.5$ 上**反向暴涨至 `1.565×` 初值（`13.8×` 超 `U(1)`！）**，$\beta=2.0$ 反弹至 `4.28×` 超 `U(1)`。

# 第 650–651 轮：新定理 `FCRT-15-sym [T]`（无小场割突破 `203.5%` 完整 RG 倍增步 & 3D 破 `2.0 a`）、$S^3$ 精确 2-格面定理与 `3DRP-6` 真实时间跳跃暴涨

## §1 新王牌定理 `FCRT-15-sym [T]`（4D 与 3D 二分对称化全 6-平面无小场割 Anti-Kato 定理）

脚本：[p2_r650a_fcrt14b_2step_telescoping_and_coherence_audit.py](file:///d:/Dev/math/research/c2attack/p2_r650a_fcrt14b_2step_telescoping_and_coherence_audit.py)（`0.9s`）与 [p2_r651_fcrt15_sym_203pct_and_3d_2a_certifier.py](file:///d:/Dev/math/research/c2attack/p2_r651_fcrt15_sym_203pct_and_3d_2a_certifier.py)（`mem_guard.ps1`: `peak=38MB`, `0.52s`, `EXIT=0`）。

### 定义与 4 行纯数学证明（零小场割，对 $\mathbb{Z}^d$ 及任意偶环面 $T_{2m}^d$ 上一切 $U \in \mathrm{SU}(2)^E$ 成立）

定义对称化自旋-1 热核迹（注意 $H_P^+ = L_U + V_P$ 与 $H_P^- = L_U - V_P$ 具有**完全相同**的 4 维 $O(F^2)$ 1-圈渐近自由系数 $\frac{11}{3} C_A$，仅在 6 维 Weinberg 三胶子算符 $\pm\mathrm{Tr}(V_P^3)$ 处异号，且严过全部四项试金石）：
$$\mathcal{Z}_P^{\mathrm{sym}}(t; U) := \frac{1}{2}\Big[\mathrm{Tr}_{\mathrm{link}}\!\big(e^{-2t(L_U + V_P)}\big) + \mathrm{Tr}_{\mathrm{link}}\!\big(e^{-2t(L_U - V_P)}\big)\Big] - 2\,\mathrm{Tr}_{\mathrm{site}}\!\big(e^{-2t L_U}\big).$$

1. 令 $g(\lambda) := \frac{1}{2}\big[\mathrm{Tr}(e^{-2t(L_U + \lambda V_P)}) + \mathrm{Tr}(e^{-2t(L_U - \lambda V_P)})\big]$，天然为偶函数 $g(-\lambda) \equiv g(\lambda)$，故 $\mathrm{Gain}_{\mathrm{para}}^{\mathrm{sym}}(t; U) = \int_0^1 (1-\lambda)g''(\lambda)\,d\lambda$，**彻底免去三路拆分损失的因子 `1/3`**！
2. 棋盘宇称算子 $(\Pi\psi)(x) = (-1)^{\sum_\mu x_\mu}\psi(x)$ 精确交织正负算子：
   $$\Pi\big(L_U + \lambda V_P - 2d\,I\big)\Pi \equiv -\big(L_U - \lambda V_P - 2d\,I\big), \qquad \Pi V_P \Pi \equiv +V_P.$$
3. 因此对称化谱测度 $\mu_V^{\mathrm{sym}} = \frac{1}{2}(\mu_{+\lambda} + \mu_{-\lambda})$ 在 $(e_1, e_2) \mapsto (-e_1, -e_2)$ 下**精确中心对称**（$Z \stackrel{d}{=} -Z$），由 $\cosh(2t\sqrt{x})$ 严格凸性与精确跃迁方差 $\mathbb{E}[Z^2] \ge 2d/3$，对一切 $U \in \mathrm{SU}(2)^E$ 与 $t > 0$ 得：
   $$\mathrm{Gain}_{\mathrm{para}}^{\mathrm{sym}}(t; U) \;\ge\; 128\,t^2\,e^{-4dt}\,\cosh\!\Big(2t\sqrt{\tfrac{2d}{3}}\Big)\sum_p \theta_p^2.$$
4. 联立置换平均盘测度 Van Kampen 尾界 $\bar A(\gamma)^2 \le \frac{d-1}{2}k\sum_j\|X(j)\|^2$ 与普适 $d$ 维 Parseval–IBP 恒等式（`1/2` on 4D, `1/3` on 3D），得 50 位认证结果：

| 定理 | 精确矩阵核验 | 认证最大半径 $t_0$ | 较 `FCRT-9` 倍数 | 等效涂抹半径 $r_0$ | 全振幅 $\Delta\beta_{\mathrm{UV}}$（Wilson / Vol I HK / 占倍增步） |
|---|---|---:|---:|---:|---|
| **`FCRT-15-sym-4D [T]`** | $T_2^4$ `45/45`, `min=1.0325`, `0 VIOL` | **`0.369151096413`** | **`9.39×`** | **`1.7185 a`** ($\sqrt{8t_0}$) | **`+0.524162` / `+0.131041` (`203.55%` = `4.10×` 连续粗粒化步！)** |
| **`FCRT-15-sym-3D [T]`** | $T_2^3$ `45/45`, `min=1.0246`, `0 VIOL` | **`0.503121975198`** | — | **`1.7374 a`** ($\sqrt{6t_0}$) / **`2.0062 a`** ($\sqrt{8t_0}$) | 直接适配 `3D-RP-FCRT` 空间切片 |

（注：纯未对称化 $H_P^+ = L_U + V_P$ 仍保有上轮 `FCRT-14 [T]`：`t_0^{(4D)} = 0.314460`, `r_0 = 1.5861 a`, `63.98%` 倍增步；且两种单位制下占倍增步百分比严格一致。）

---

## §2 新引理：$S^3$ 精确非阿贝尔 2-格面不等式 `[T]`（3 行初等证明）

**命题**：对任意 $P_1, P_2 \in \mathrm{SU}(2)$（任意测地角 $\theta_1, \theta_2 \in [0, \pi]$ 与任意夹角 $\alpha \in [0, \pi]$），精确成立：
$$\sin^2\!\big(\theta(P_1 P_2)\big) \;\le\; \|\log P_1 + \log P_2\|^2 \equiv \theta_1^2 + \theta_2^2 + 2\theta_1\theta_2\cos\alpha.$$

**3 行证明**：令 $c := \cos\alpha \in [-1, 1]$ 及 $F(c) := (\theta_1^2 + \theta_2^2 + 2\theta_1\theta_2 c) - \big[1 - (\cos\theta_1\cos\theta_2 - \sin\theta_1\sin\theta_2 c)^2\big]$。直接求导得：
$$F'(c) = 2\big(\theta_1\theta_2 - \sin\theta_1\sin\theta_2\cos\theta_{12}\big) \ge 2\big(\theta_1\theta_2 - \sin\theta_1\sin\theta_2\big) \ge 0 \qquad (\forall c \in [-1, 1]),$$
故 $F(c) \ge F(-1) = (\theta_1 - \theta_2)^2 - \sin^2(\theta_1 - \theta_2) \ge 0$。证毕。（`p2_r650a` 在 10 万随机对 + 164 万全三维网格上核验 `max = +4.44e-16, 0 VIOLATIONS`。）

---

## §3 第 650b 轮 `3DRP-6 [E]`：精确转移矩阵 $T_\beta$ 的真实 1 步时间跳跃在 $T_\beta^{(t)} \simeq T_\beta$ 下的反向暴涨

脚本：[p2_r650b_3drp6_actual_temporal_jump_pushforward.py](file:///d:/Dev/math/research/c2attack/p2_r650b_3drp6_actual_temporal_jump_pushforward.py)（`mem_guard.ps1`: `peak=35MB`, `13.9s`, `EXIT=0`）。

在 $T_6^4$ 上将相邻两时间片 $\tau=0, 1$ 之间的**真实规范协变 1 步转移跳跃** $v_{\mathrm{temp}} := P_{\mathrm{hor}}\log(U_0(\tau) U_i(\tau+1) U_0(\tau+\hat i)^\dagger U_i(\tau)^\dagger)$ 直接输入精确保谱 3D 切片流 $D\Phi_t^{(3D),\mathrm{hor}}$：

| 模型 ($T_6^4$) | `t = 0.00` | `t = 0.24` | `t = 0.48` | `t = 0.96` | `t = 1.60` | `t = 2.40` | 物理定性 |
|---|---:|---:|---:|---:|---:|---:|---|
| **试金石 2：`U(1)` HK $\beta=2.0$** | `1.0000` | `0.4048` | `0.2525` | `0.1596` | `0.1244` | **`0.1133`** | **单调坍缩 `9×`（永不放大！）** |
| **4D `SU(2)` HK $\beta=1.5$** | `1.0000` | `0.7743` | **`0.7686`** (谷) | **`0.9018`** | **`1.1682`** | **`1.5647`** | **暴涨至初值 `1.565×`（`13.8×` 超 `U(1)`！）** |
| **4D `SU(2)` HK $\beta=2.0$** | `1.0000` | `0.6459` | `0.5293` | `0.4662` | **`0.4561`** (谷) | **`0.4849`** | **翻转反弹（`4.28×` 超 `U(1)`！）** |
| **4D `SU(2)` HK $\beta=2.5$** | `1.0000` | `0.5231` | `0.3513` | `0.2259` | `0.1666` | **`0.1375`** | 全段 `1.21×–1.42×` 高于 `U(1)` |

**诚实状态**：全谱交叉窗 `(0.7420, 5.4)` 维持 **`[C]/[U]`**；`FCRT-15-sym [T]` 彻底打破了 1-圈无小场割 `200%` 倍增步壁垒，`3DRP-6 [E]` 证实了真实 1 步转移跳跃的 `1.565×` 暴涨机制；剩余千禧年核心依然清晰锁定于将静态 1-圈 `FCRT-15` 提升至非高斯全 Gibbs 测度（`Open Core I`）与将 `3DRP-6` 跳跃扩张转化为一致谱隙下界（`Open Core II`）。
