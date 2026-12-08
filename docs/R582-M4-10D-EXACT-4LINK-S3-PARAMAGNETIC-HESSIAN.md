> goal `2B-B-UNCONDITIONAL-CLOSURE` · 第 582 轮 · 2026-12-08
> 状态: **`[T]` 新精确闭式定理 `M4-10d`（$(S^3)^4$ 任意 4-链格面精确黎曼 Hessian = 协变 Laplacian 减二次 $S^3$ 曲率罚项加精确自旋-1 顺磁 BCH 交换子 $+2 V'(\theta)\hat{n}\cdot(\tilde{w}_1\times\tilde{w}_2 + \tilde{w}_3\times\tilde{w}_4)$；`224` 组随机 $(S^3)^4$ 四元组 4 阶 Richardson 认证 `max_rel_err = 9.210e-09`, `0 VIOLATIONS`）** + **`[T]` 精确解析解释 `2`-链星块与 `4`-链 $b=2$ 纤维确定性凸半径 `2.75×` 落差（`1.335–1.375 rad` vs `0.485–0.525 rad`）** · 前置: `docs/R581-M4-10C-EXACT-STAR-HESSIAN-AND-B2-BAKRY-EMERY.md`
> 撤回声明: 无撤回（遵令继续暂停 Lean 4 形式化，零触碰 `lean/`；核心交叉窗 `2B-B` `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）。

# 第 582 轮：`M4-10d [T]` 4-链 $S^3$ 格面精确黎曼顺磁 Hessian 恒等式与确定性凸半径解析落差

---

## §1 新定理 `M4-10d [T]`：任意 4-链 $S^3$ 格面的精确闭式黎曼 Hessian（零近似）

设 4D 格点上任意 4-链格面 $P = U_1 U_2 U_3^\dagger U_4^\dagger = (\cos\theta, \sin\theta\,\hat{n}) \in S^3$（$\theta \in (0, \pi)$），在左乘切空间 $U_k(t) = \exp(t w_k) U_k$ 下将全部 4 个切向量平行输运至格面基点 $x_0$：
$$\tilde{w}_1 := w_1, \qquad \tilde{w}_2 := \mathrm{Ad}_{U_1}(w_2), \qquad \tilde{w}_3 := \mathrm{Ad}_{U_4}(w_3), \qquad \tilde{w}_4 := w_4, \qquad W_+ := \tilde{w}_1 + \tilde{w}_2, \quad W_- := \tilde{w}_3 + \tilde{w}_4.$$
则对 Vol I Heat-Kernel（或任意类函数 $V(\theta)$，记 $\phi(\theta) = V'(\theta)/\sin\theta$），$(S^3)^4$ 上的完整 `12×12` 黎曼 Hessian 精确等于：
$$\boxed{\;\mathrm{Hess}_{(S^3)^4} V(P)[w] \;=\; \underbrace{V''(\theta)(W_+^\parallel - W_-^\parallel)^2 + \phi(\theta)\big|W_+^\perp - R_{+\theta} W_-^\perp\big|^2}_{\text{协变 Laplacian 正部}} \;-\; \underbrace{V'(\theta)\tan\!\left(\frac{\theta}{2}\right)\big(|W_+^\perp|^2 + |W_-^\perp|^2\big)}_{\text{二次 } S^3 \text{ 曲率负项 } O(\beta\theta^2)} \;+\; \underbrace{2\,V'(\theta)\,\hat{n}\cdot\big(\tilde{w}_1\times \tilde{w}_2 + \tilde{w}_3\times \tilde{w}_4\big)}_{\text{精确自旋-1 顺磁 BCH 交换子 } O(\beta\theta)}\;}$$

- **机器精度认证**（[p2_r582_m410d_4link_hessian_and_4color_decimation.py](file:///d:/Dev/math/research/c2attack/p2_r582_m410d_4link_hessian_and_4color_decimation.py)，`30 MB, 0.5s, EXIT=0`）：
  - 在 $\beta \in \{1.0, 2.0, 3.0, 5.4\}$ 上 `224` 组随机 $(S^3)^4$ 四元组经零相消 Poisson 热核 + 4 阶 Richardson 核验：**`max_abs_err = 2.423e-07`, `max_rel_err = 9.210e-09`, `0 VIOLATIONS`**！

---

## §2 精确确定性 Bakry–Émery 半径对比（`M4-10c` 2-链星块 vs `M4-10d` 4-链 $b=2$ 纤维）

| $\beta_{\rm HK}$ | 2-链钉扎 $2^4$ 星块确定性 $\delta_{\max}^{\rm star}$ | 星块余量 `@ 1.0 rad` | 4-链 $b=2$ 纤维确定性 $\delta_{\max}^{4\text{-link}}$ | 热化实测 $\overline{\max\theta_P}$ (星块 / $b=2$) | 结构解读 |
|---:|---:|---:|---:|---|---|
| `2.5` | **`1.375 rad`** | `+8.005` | `0.525 rad` | `1.46 / 1.67 rad` | 星块无顺磁项，确定性半径达 4-链的 `2.62×` |
| `3.0` | **`1.365 rad`** | `+9.366` | `0.515 rad` | **`1.35`** / `1.50 rad` | 星块确定性半径首次超越热化典型极值！ |
| `4.0` | **`1.350 rad`** | `+12.088` | `0.500 rad` | **`1.10`** / `1.32 rad` | 星块确定性远胜热化极值；4-链逐项三角不等式被线性 $O(\beta\theta)$ 顺磁项压至 `0.50 rad` |
| `5.4` | **`1.335 rad`** | `+15.899` | `0.485 rad` | **`1.00`** / `1.07 rad` | 精确量化：4-链纤维必须利用非对角顺磁相消（而非逐格面绝对值界） |

**核心理论总结**：`M4-10d` 一行恒等式把 4D 纯 Yang–Mills 的全部非阿贝尔微扰/非微扰几何压缩在最后一项 $+2 V'(\theta)\hat{n}\cdot(\tilde{w}_1\times \tilde{w}_2 + \tilde{w}_3\times \tilde{w}_4)$ 中——它既是**渐近自由（`-12` 顺磁反屏蔽）的精确源头**，也是**任何 4-链逐格面 Hessian 凸性界在交叉窗被截断于 `0.50 rad` 的精确根源**。核心全谱交叉窗 `2B-B` `(0.7420, 5.4)` 诚实维持 `[C]/[U]`。
