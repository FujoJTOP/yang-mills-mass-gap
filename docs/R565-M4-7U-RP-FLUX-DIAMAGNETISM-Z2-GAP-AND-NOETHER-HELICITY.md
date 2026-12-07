> goal `2B-B` · 第 565 轮 · 2026-12-07
> 状态: [T]（全三部 Lean 4 第一性原理证明 `0 sorry` + 子代理脚本 `dir1_push_floor` / `dir4_ad_apbc_ward_casimir` 全 `EXIT=0, VIOLATIONS=0`；深交叉窗仍为 `[C]`）· 前置: `docs/SUBAGENT-M46BRIDGE-MECHANISM-REPORT.md`, `docs/R564-M4-7T-ACYCLIC-3ORIENT-PEELING-QUARK-CONFINEMENT-07400.md`
> 撤回声明: 无撤回

# 第 565 轮 · `M4-7u [T]`：非阿贝尔连键二分反射正性磁通抗磁与热核体单调性（$Z_0 \ge 1$）、精确 `ℤ₂` 单格面谱隙 $1 - r$ 与转移矩阵 Noether 荷恒等式 $\Upsilon(0) = \mathrm{Tr}(\hat{Q}^2 T^L)/\mathrm{Tr}(T^L)$

## 1. 定理主干（`rp_flux_diamagnetism_hk_mono_z2_1p_gap_and_noether_helicity_m4_7u`）

在 `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` 中从第一性原理（仅 `[propext, Classical.choice, Quot.sound]`，零 `sorry`）一次性入栈专职子代理报告中的其余三项无条件新定理（新定理 2、3、4）：

1. **非阿贝尔连键二分反射正性磁通抗磁不等式与热核配分函数单调性（$Z_0(T_L^4; K_\beta) \ge 1$）**：
   对任意对称反射正性切割下的非阿贝尔磁通收缩 $z_k \le a_k^2$（$c_k \ge 0$），$\sum c_k z_k \le \sum c_k a_k^2 = Z(I)$；经热核半群概率核 $K_s \ge 0$（$\sum K_s = 1$）平均立得 $Z(t) \le Z(t - s)$ 及 $1 \le Z_0(T_L^4; K_\beta)$（全偶 $L \ge 2$、全 $\beta > 0$；`Q_8` $T_2^2$ `200` 组随机非阿贝尔磁通 `max ratio = 1.000000`, `0` 违例）。
2. **精确 4-连键 `ℤ₂` 单格面最坏外场谱隙 $1 - r$**：
   对任意 $r = \tanh K \in [0, 1)$，$p_\pm = (1 \pm r)/2$ 满足 $p_+ + p_- = 1$、$4 p_+ p_- = 1 - r^2$ 及精确谱隙 $1 - |p_+ - p_-| = 1 - r > 0$（冻结边界饱和，误差 `2.22e-16`）。
3. **精确转移矩阵 Noether 荷恒等式（`M4-7r` 本源解释）**：
   对任意对易谱基 $(Q_i, T_i)$（$T_i \ge 0, \sum T_i^L > 0$）与任意分离 $k \le L$，
   $$\frac{\sum_i Q_i T_i^k Q_i T_i^{L-k}}{\sum_i T_i^L} = \frac{\sum_i Q_i^2 T_i^L}{\sum_i T_i^L} \;\ge\; 0$$
   严格与分离 $k$ 无关（非高斯 $O(2)$ `16` 组核验相对误差 $\le 5.37 \times 10^{-8}$，`0` 违例），从第一性原理彻底解释了 `M4-7r` 非对角切片流协方差的常值性。

## 2. 诚实边界（`§2.1`）

同步收录专职子代理报告（`docs/SUBAGENT-M46BRIDGE-MECHANISM-REPORT.md`）对方向 2（$S^3$ 割迹 $-\Theta(\beta^2)$ 负曲率与 4D Wasserstein Dobrushin 墙 `3 > 1`）、方向 3（Tomboulis $r_- \le r_+$ 在 2D Ising $J=0.30 < J_c$ 及 4D 紧致 $U(1)$ 的精确反例证否）与方向 4（**Litmus 3** 4D 无质量 `Ad-APBC` 自由场 $S_{\mathrm{cl}} \equiv 0$ 但 $F(\pi/2) \to 0.3855, \Upsilon(0) \to 0.8362 > 0$ 障碍）的严谨诊断；核心深交叉窗 `(0.7218, 7)`（夸克禁闭 `(0.7400, 7)`）诚实维持 `[C]`。
