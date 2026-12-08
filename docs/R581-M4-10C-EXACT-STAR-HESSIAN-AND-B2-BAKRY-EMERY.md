> goal `2B-B-UNCONDITIONAL-CLOSURE` · 第 581 轮 · 2026-12-08
> 状态: **`[T]` 新精确闭式定理 `M4-10c`（$(S^3)^8/S^3$ 21 维钉扎 $2^4$ 星块精确协变图 Laplacian 减去对角 $\tan(\theta_p/2)$ 黎曼 Hessian 分解恒等式，`220` 随机三元组误差 `2.78e-9`、全 `21×21` 星块矩阵误差 `2.35e-9`、`0 VIOLATIONS`）** + **`[E]` 真实 4D 热化 $T_4^4$ Vol I HK 星块 `100%` Bakry–Émery 对数凹相界下压至 $\beta \ge 2.5$（含 `M4-8a` `Ric_eff = +5/2`；`β = 2.0` 仍 `87.5%`）与 135 维 Landau 规范 $b=2$ 纤维 `Ric=+2` 对数凹相界 $\beta \ge 4.0$（`100%`）** + **`[NG]` Litmus 1 诚实限定（4D Free Maxwell 单星块亦满足 `BE_star = 6β > 0`，故星块局部对数凹性不能经 Otto–Reznikoff 单独推出全局质量隙）** · 前置: `docs/R579-LANDAU-B2-CONVEXITY-BOUNDARY-AND-PINNED-STAR-M410A.md`, `docs/R580-B2-SMEARED-EFFECTIVE-ACTION-SD-PERFECT-TRAJECTORY.md`
> 撤回声明: 无撤回（遵令全程暂停 Lean 4 形式化，零触碰 `lean/`；核心交叉窗 `2B-B` `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）。

# 第 581 轮：`M4-10c [T]` 21 维钉扎 $2^4$ 星块精确协变 Laplacian 黎曼 Hessian 分解定理与 4D 真实热化 Bakry–Émery 对数凹相界

---

## §1 新定理 `M4-10c [T]`：两链 $S^3$ 格面精确协变图 Laplacian 分解恒等式

设 $P = U_1 B U_2^\dagger = (\cos\theta, \sin\theta\,\hat{n}) \in S^3$（$\theta \in (0, \pi)$）为钉扎 $2^4$ 星块上任一两动态链格面（$B \in S^3$ 为边界角固定乘积），$V(\theta) = -\ln K_{2/\beta}(\theta)$ 为 Vol I Heat-Kernel 势，$\phi(\theta) := V'(\theta)/\sin\theta > 0$。在左乘切空间 $U_k \mapsto \exp(t w_k) U_k$（$w_k = w_k^\parallel \hat{n} + w_k^\perp \in \mathbb{R}^3$）下，精确成立如下**零近似、闭式黎曼 Hessian 分解**：
$$\boxed{\;\mathrm{Hess}_{S^3 \times S^3} V\!\big(d_{S^3}(U_1 B, U_2)\big)[w_1, w_2] \;=\; \underbrace{V''(\theta)\,(w_1^\parallel - w_2^\parallel)^2 + \phi(\theta)\,\big|w_1^\perp - R_{+\theta}\, w_2^\perp\big|^2}_{\text{半正定协变 Laplacian } A_6 \succeq 0 \text{（当 } V''(\theta) \ge 0\text{）}} \;-\; \underbrace{V'(\theta)\tan\!\left(\frac{\theta}{2}\right)\,\big(|w_1^\perp|^2 + |w_2^\perp|^2\big)}_{\text{纯对角负项 } D_6}\;}$$
其中 $R_{+\theta}$ 为绕轴 $\hat{n}$ 旋转 $+\theta$ 角的 $SO(3)$ 矩阵。

**推论（21 维钉扎 $2^4$ 星块商空间 $(S^3)^8 / S^3$ 精确 Bakry–Émery 分解，`[T]`）**：
对 24 张星块格面求和并联立 `M4-8a [T]`（$\mathrm{Ric}_{\rm eff} \equiv \frac{5}{2} I_{21}$），得精确 21×21 算子分解：
$$\mathrm{Ric}_{\rm eff} + \mathrm{Hess}_{\mathcal{H}} V_{\rm HK} \;=\; \frac{5}{2} I_{21} \;+\; \Delta_{\rm cov}^{K_{2,2,2,2}}(U, B) \;-\; \mathrm{Diag}_{k=0}^7\!\left(\sum_{p \ni k} V'_{\rm HK}(\theta_p)\tan\!\left(\frac{\theta_p}{2}\right) P_p^\perp\right).$$
- **一阶物理解析估算（解释为何对数凹一直活到 $\beta = 2.5$）**：负对角项按每链 6 张格面求和约 $\sum_{p\ni k} \frac{1}{2}\beta \theta_p^2 \approx 3\beta \cdot \frac{3}{2\beta} = \mathbf{4.5}$（与 $\beta$ 无关的常数！），而正部平直能隙为 $6(\beta - \frac{1}{3}) + \frac{5}{2} = 6\beta + 0.5$，故在 $\beta \ge 2.5$ 时正部大幅压倒负项！
- **机器精度认证**（[p2_r581c_m410c_exact_star_hessian_identity_cert.py](file:///d:/Dev/math/research/c2attack/p2_r581c_m410c_exact_star_hessian_identity_cert.py)，`30 MB, 0.5s, EXIT=0`，零相消 Poisson 热核 + 4 阶 Richardson）：
  - `TEST 1`（220 组随机 $S^3$ 三元组，$\beta \in \{1.0, 2.0, 3.0, 5.4\}$）：`max_rel_err = 2.778e-09`，在全部 $V'' \ge 0$ 点处 $A_6 \succeq 0$ 零违例；
  - `TEST 2`（12 组完整 21×21 星块商矩阵）：`max_rel_err = 2.345e-09`。

---

## §2 真实 4D 热化 Vol I HK 格点上的 Bakry–Émery 对数凹相界实测（`[E]`）

1. **21 维钉扎 $2^4$ 星块（含 `M4-8a` `Ric_eff = +5/2`，从真实热化 4D $T_4^4$ 提取 32 颗星块/$\beta$）**（[p2_r581_star_bakry_emery_and_uv_b2_convex_audit.py](file:///d:/Dev/math/research/c2attack/p2_r581_star_bakry_emery_and_uv_b2_convex_audit.py)，`33 MB, 9.2s, EXIT=0`）：
   - **$\beta \in [2.5, 5.4]$ 全区间 `100.0%`（192/192 颗！）严格对数凹**：`β = 2.5` 处 `min(BE_min) = +2.884, mean = +7.244`；`β = 3.0` 处 `min = +8.154`；`β = 4.0` 处 `min = +12.852`；`β = 5.4` 处 `min = +20.397`；
   - **`β = 2.0`（深交叉峰值）仍 `87.5%` 严格对数凹**（`mean = +2.907`）；`β = 1.5` 为 `59.4%`。
   - 此外在 $\mathbb{Z}^4$ 上存在密度 $1/8$（$L^4/8$ 颗，每 $2^4$ 胞腔 `2` 颗：`(0,0,0,0)` 与 `(1,1,1,1)`）两两严格不共享任何连键或格面的星块，覆盖全格 **`50.0%`** 格面！
2. **135 维 Landau 规范 $b=2$ 纤维（计入 `Ric_{S^3} = +2` 保守下界）**（[p2_r581b_star_decimation_and_b2_be_audit.py](file:///d:/Dev/math/research/c2attack/p2_r581b_star_decimation_and_b2_be_audit.py)，`34 MB, 75.9s, EXIT=0`）：
   - **$\beta \in \{4.0, 4.5, 5.0\}$ 达 `100.0%`（36/36）严格 Bakry–Émery 对数凹**（`β = 4.0` 处 `min(BE_min) = +0.985, mean = +3.359`；`β = 4.5` 处 `min = +2.301`；`β = 5.0` 处 `min = +2.674`），相对未计 `Ric = +2` 的 `β_cvx ≈ 4.6–4.8` 再下压至 **`β_BE^{(b=2)} ≈ 3.8–4.0`**！
   - 单格面 Vol I HK 精确 $V''(\theta) > 0$ 一直维持至 $\theta_0 = 2.28\text{–}2.70\text{ rad}$。

---

## §3 诚实限定（试金石 1 与 Otto–Reznikoff 墙）

- **试金石 1 强制检验**：在 4D 无质量自由 Maxwell 场上，单颗钉扎 $2^4$ 星块同样具有严格正 Bakry–Émery 曲率 `BE_star ≡ 6β > 0`，但全局 $T_L^4$ 谱隙仍为 $O(\beta/L^2) \to 0$（且星块间 Otto–Reznikoff 耦合亦为 $\sim 6\beta$）。因此 `M4-10c` 的价值在于作为**零-MC 控制单步 $2^4$ 星块消元 / 上走廊 $\beta \ge 4.0$ $b=2$ 凸纤维 RG 积分的精确黎曼工具**，而非单独跳过多尺度 RG 直接证出全局质量隙。
- 核心全谱交叉窗 `2B-B` `(0.7420, 5.4)` 诚实维持 **`[C]/[U]`**（Lean 4 维持暂停）。
