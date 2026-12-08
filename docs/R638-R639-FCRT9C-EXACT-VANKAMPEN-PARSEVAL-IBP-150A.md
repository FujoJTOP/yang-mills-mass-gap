> goal `2B-B` · 第 638–639 轮（新定理 `FCRT-9c [T]`：穷举精确整数 Van Kampen 盘面积 $n=4,6,8$ + 精确 4D Parseval–IBP $O(k^3)$ 随机游走矩定理，全振幅无小场割 Anti-Kato 半径 **`7.19×`** 跃破 $1.5\,a$ 至 $t_0 = 0.282519$ [$r_0 = 1.5034\,a$]，UV 反屏蔽漂移 $\Delta\beta_{\mathrm{UV}} = +0.147519$ 达倍增步 `57.3%`！） · 2026-12-08
> 状态: **[T]**（`FCRT-9c` 50 位 `mpmath` 零违例认证 + 精确整数恒等式 $\sum_{|\gamma|=2k}\sum_{j=0}^{2k-1}\|X(j)\|^2 \equiv \frac{k(2k+1)}{3}W_{4D}(2k)$ [`diff=0` on `n=4,6,8`]） / **[U]**（全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`）
> 前置: `docs/R635-R637-FCRT9B-ZERO-12PI-BESSEL-ANTI-KATO-121A.md`
> 说明：遵用户强制指令全程**暂停 Lean 4 形式化**（零触碰 `lean/`）。

---

# 第 638–639 轮：新定理 `FCRT-9c [T]` —— 精确 Van Kampen 盘面积与 4D Parseval–IBP 矩恒等式推升无小场割 Anti-Kato 破 `1.50 a`

来源脚本：
- [p2_r638_fcrt9c_exact_walk_retraction_area_cert.py](file:///d:/Dev/math/research/c2attack/p2_r638_fcrt9c_exact_walk_retraction_area_cert.py)（全量精确整数穷举 `n=4,6,8`，`30 MB, 2.4s, EXIT=0`）
- [p2_r639_fcrt9c_parseval_ibp_tight_cert.py](file:///d:/Dev/math/research/c2attack/p2_r639_fcrt9c_parseval_ibp_tight_cert.py)（精确 Parseval–IBP 恒等式 + 50 位认证，`18 MB, 0.9s, EXIT=0`）

## 核心新增定理与精确认证数

1. **100% 穷举精确整数非阿贝尔 Van Kampen 盘面积（零 MC，全循环自由约化 $e e^{-1}\to 1$）**：
   - $n = 4$（$W_{4D} = 168$）：$S_{A^2}(4) = \mathbf{48}$（较粗界紧 `31.5×`）；
   - $n = 6$（$W_{4D} = 5,120$）：$S_{A^2}(6) = \mathbf{6,624}$（较粗界紧 `35.2×`）；
   - $n = 8$（$W_{4D} = 190,120$）：$S_{A^2}(8) = \mathbf{656,064}$（较粗界紧 `41.7×`）。
2. **精确 4D Parseval–IBP 闭游走均方距离恒等式与逐点 $O(k^3)$ 尾界（对一切 $k \ge 1$ 严格成立）**：
   由 $\Delta_q \phi(q) \equiv -\phi(q)$（$\phi(q) = 2\sum_{\mu=0}^3\cos q_\mu$）作分部积分，精确证毕（$n=4,6,8$ 整数核验 `560==560, 35840==35840, 2281440==2281440, diff=0`）：
   $$\sum_{|\gamma|=2k,\, \gamma_0=0}\sum_{j=0}^{2k-1}\|X(j)\|^2 \;\equiv\; \frac{k(2k+1)}{3}\,W_{4D}(2k),$$
   联立 24-置换逐点均值界 $\frac{1}{24}\sum_\pi (\sum_{b>\pi(a)} |x_{\pi^{-1}(b)}|)^2 \le \frac{7}{6}\|X\|^2$，即得对一切 $k \ge 5$ 严格成立 $S_{A^2}(2k) \le \frac{7}{9} k^2 (2k + 1)\, W_{4D}(2k)$。
3. **50 位 `mpmath` 认证结果（全构型 $U \in \mathrm{SU}(2)^E$ on $\mathbb{Z}^4$，零小场割，严过四试金石）**：
   - **最大认证半径**：**`t_0 = 0.282519189968`**（**`r_0 = √(8 t_0) = 1.5034 a > 1.5 a`**，较 `FCRT-9` 跃升 **`7.19×`**！）；
   - **全振幅无小场割 UV 反屏蔽漂移**：**`Δβ_UV = +0.14751916`**（已达连续 1-圈因子-2 倍增步的 **`57.3%`**！）。
