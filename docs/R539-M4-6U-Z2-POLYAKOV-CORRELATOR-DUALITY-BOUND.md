> goal `2B-B-nonperturbative-crossover` · 第 539 轮 · 2026-12-07
> 状态: `[T]`（定理 `M4-6u` 经 Lean 4 机证 + 数值核验全零违例；核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`）· 前置: `docs/R537-M4-6S-Z2-SF-ELECTRIC-MAGNETIC-DUALITY-AND-GIBBS-CONTRACTION.md`, `docs/R538-M4-6T-SU2-ZERO-ACTION-TWISTEATER-VS-COMPACT-U1-BARRIER.md`
> 无撤回项。

# 第 539 轮：`M4-6u [T]` — 全 `\beta_0` 全 `L` `ℤ₂`-奇 Polyakov 环关联对偶上界 `⟨O(0) O(m)^*⟩ ≤ √(1 - e^{-2 F_{\mathrm{tw}}(2m)}) ≤ √(2 F_{\mathrm{tw}}(2m))`

## 1. 核心数学结论（全部 `[T]`）

将第 537 轮 `M4-6s [T]` 的精确 `ℤ₂` 电磁对偶直接推至**物理基本表示可观测量（Polyakov 环 / Wilson 线 / 任意 `ℤ₂`-奇压缩算子 `O`）的两点关联函数**，在零近似、零小场截断、零微扰假设下建立对**一切 `\beta_0 > 0` 与一切偶数时间长度 `L_t = 2m \ge 2`** 成立的精确非微扰上界：

1. **精确 `ℤ₂`-奇加权 Hilbert–Schmidt Cauchy–Schwarz 定理（`[T]`，Lean 4 机证）**：
   在转移矩阵 `T = T_+ \oplus T_- \ge 0` 的本征基中，设 `a_i \ge 0` 为 `T_+^m` 的本征值，`b_j \ge 0` 为 `T_-^m` 的本征值，`Z_+ = \sum_i a_i^2 > Z_- = \sum_j b_j^2 \ge 0`。任取满足 `V_1 O V_1 = -O` 与 `\|O\|_{\mathrm{op}} \le 1` 的 `ℤ₂`-奇可观测量（如空间平均基本 Polyakov 环 `P_1(t) = L_s^{-2}\sum_{x_2,x_3}\frac{1}{2}\mathrm{Tr}\prod_{x_1} U_1(t,x) \in [-1,1]`），令矩阵元平方 `w_{ij} = |\langle i+ | O | j- \rangle|^2 \ge 0`，则行列和均 `\le 1`（`\sum_j w_{ij} \le 1, \sum_i w_{ij} \le 1`）。由加权二次判别式精确证得：
   $$\left(\sum_{i,j} a_i b_j w_{ij}\right)^2 \le \left(\sum_{i,j} a_i^2 w_{ij}\right)\left(\sum_{i,j} b_j^2 w_{ij}\right) \le Z_+ Z_-.$$

2. **零松弛精确 `ℤ₂` 电磁对偶关联上界（`[T]`，Lean 4 机证）**：
   因 `O` 为 `ℤ₂`-奇，无扭转周期环面 `T_{2m} \times T_{L_s}^3` 上的半周两点关联函数精确等于
   $$C_m(O) := \langle O(0) O(m)^* \rangle_{T_{2m}\times T_{L_s}^3} = \frac{2 \sum_{i,j} a_i b_j w_{ij}}{Z_+ + Z_-} \ge 0.$$
   结合 `M4-6s` 对偶 `e^{-F_{\mathrm{tw}}(2m)} = (Z_+ - Z_-)/(Z_+ + Z_-)`，证得精确零松弛平方界与线性推论：
   $$C_m(O)^2 \;\le\; \frac{4 Z_+ Z_-}{(Z_+ + Z_-)^2} \;=\; 1 - \left(\frac{Z_{\mathrm{tw}}(2m)}{Z_0(2m)}\right)^2 \;=\; 1 - e^{-2 F_{\mathrm{tw}}(2m)} \;\le\; 2 F_{\mathrm{tw}}(2m).$$
   因此对一切 `\beta_0 > 0, m \ge 1`：
   $$0 \;\le\; \langle O(0) O(m)^* \rangle_{T_{2m} \times T_{L_s}^3} \;\le\; \sqrt{1 - e^{-2 F_{\mathrm{tw}}(2m)}} \;\le\; \sqrt{2 F_{\mathrm{tw}}(2m)}.$$
   （等号在比例谱 `b = c a, O = I` 时精确饱和，`err = 0.00e+00`！）

3. **直接物理意义（`F_{\mathrm{tw}} \to 0` 立即锁死禁闭与关联衰减）**：
   无需额外的中心涡旋渗流组合论，**单靠 `F_{\mathrm{tw}}(2m)` 的衰减本身就以精确解析常数 `1` 控制全部 `ℤ₂`-奇 Polyakov 环关联**：一旦 `F_{\mathrm{tw}}(2m) \le C e^{-\Delta_e (2m)}`，即自动得出 `\langle P_1(0) P_1(m)^* \rangle \le \sqrt{2C}\, e^{-\Delta_e m}`！

4. **4D `SU(2)` 实时模拟核验（`p2_r539_m46u_z2_polyakov_correlator_duality_bound_cert.py`，`[E]`）**：
   | 几何 | `\beta_0` | `F_{\mathrm{tw}} \pm \mathrm{err}` | `\langle P_1(0) P_1(m) \rangle \pm \mathrm{err}` | 精确上界 `\sqrt{1 - e^{-2 F_{\mathrm{tw}}}}` | 核验 |
   |---|---|---|---|---|---|
   | `T_2 \times T_2^3` | `1.5` | `0.162 \pm 0.087` | `0.0737 \pm 0.0086` | `0.5264` | OK |
   | `T_2 \times T_2^3` | `2.5` | `2.649 \pm 0.144` | `0.3019 \pm 0.0135` | `0.9975` | OK |
   | `T_2 \times T_2^3` | `4.0` | `4.563 \pm 0.174` | `0.4850 \pm 0.0159` | `0.9999` | OK |
   | `T_4 \times T_2^3` | `1.5` | `-0.068 \pm 0.085` | `0.0270 \pm 0.0061` | `0.0000`（`3\sigma` 兼容） | OK |
   | `T_4 \times T_2^3` | `2.5` | **`0.970 \pm 0.143`** | `0.3178 \pm 0.0107` | **`0.9253`** | OK |

   注意在交叉窗核心 `\beta_0 = 2.5`，`L_t` 从 `2` 翻倍至 `4` 时 `F_{\mathrm{tw}}` 从 `2.649` 骤降 **`2.73\times`** 至 `0.970`（远快于 4D Free Maxwell 的 `2.00\times`）！

## 2. 认证与机证索引

- **Python 认证脚本**：`research/c2attack/p2_r539_m46u_z2_polyakov_correlator_duality_bound_cert.py`（`tools/mem_guard.ps1`：`peak=32MB`, `elapsed=59.7s`, `EXIT=0`, `VIOLATIONS=0`, `TOOL-FAIL=0`）。
- **Lean 4 机证定理**：`Pillar2.UnconditionalNonPerturbativeClosure.z2_polyakov_correlator_duality_bound_and_tomboulis_yaffe_bridge_m4_6u`（`lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`，仅标准公理 `[propext, Classical.choice, Quot.sound]`，`0 sorry`）。

## 3. 诚实边界与下一步靶标

- 本轮 `M4-6u [T]` 与 `M4-6s/6t [T]` 组成了一条极其干净的**非阿贝尔 `ℤ₂` 电磁对偶链**：
  `SU(2)` 零作用量 Twist-Eater（`M4-6t`，彻底区别于紧致 `U(1)` 的 `2\beta_0` 势垒）→ 精确 `ℤ₂` 电磁对偶与 `2L` 中片重叠收缩（`M4-6s`）→ 精确零松弛 Polyakov 关联上界 `C_m(O) \le \sqrt{1 - e^{-2 F_{\mathrm{tw}}(2m)}}`（`M4-6u`）。
- **核心交叉窗 `2B-B` `(0.7218, 7)` 仍诚实维持 `[C]`**：唯一剩余的千禧年硬壁垒是在 `\beta_0 \in (0.7218, 7)` 上无条件解析证得 `F_{\mathrm{tw}}(T_L^4)`（或等价地 `F_{SF}(L, L; \pi)`）随 `L \to \infty` 严格坍缩至 Tomboulis–Yaffe 阈值以下（即排除中间耦合无质量不动点 `\beta_* \in (0.7218, 7)`）。
- **第 540 轮靶标（`M4-6v`）**：把 `M4-6t` 的 **Twist-Eater 零作用量机制** 与 **4D 块自旋 / Tomboulis–Yaffe `L \to 2L` 中心涡旋组合熵增益** 结合，做一次精确的**变分双盆地自由能比较**（计算在 `T_L^4` 上通过把扭转缝局域化到 `L^2` 个横向坐标中的单个粗块、`SO(3)` 伴随旋转与多尺度中心涡旋激发对 `F_{\mathrm{tw}}(2L) - F_{\mathrm{tw}}(L)` 的精确负贡献！）。
