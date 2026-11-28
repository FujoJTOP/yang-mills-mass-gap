# `ymstriv` —— 单点 4D 格点 `V_G` 顶部谱工具（`S_4`-trivial 降维）

> 归属：**主对话**（`session-61acbbbf`）。按 `CLAUDE.md §6.1`，`V_G` 顶部谱的**数值**由主对话负责。
> **⚠️ 本工具的 `v` 模式不可信**（见 §3）。判简并/本征值请用 `dump` + `scipy eigsh`。

---

## 1. 数学内容

**最小 4D 格点 `L=(1,1,1,1)`（1 站点、4 链、6 个 plaquette），规范不变扇区 `Σm=Σn=0`。**

**`V_G = Σ_{6 pairs} P_{μν}` 还 commute 于 `S_4`（方向置换群）。在 `S_4`-trivial 表示上：**

$$\boxed{\ V_G\big|_{\rm triv}\ =\ 6\,P_{(01)}\big|_{\rm triv}\ }$$

**⇒ 只需 2-链算符 `P_{(01)}` 在**轨道和基**上的矩阵；轨道 = `S_4`-轨道（`4`-元组的排序规范形）。**

$$\dim(\text{trivial rep})\ =\ \#{\rm orbits}\ \approx\ \frac{\dim G(jm)}{23}$$

| `jm` | `dimG` | `#orbits` |
|---|---|---|
| 4 | 124,325 | 5,574 |
| 5 | 652,473 | 28,393 |
| 6 | 2,708,920 | 116,073 |
| 7 | 9,425,224 | 400,261 |
| 8 | ~3e7 | 1,206,691 |
| 9 | ~9e7 | 3,438,803 |

**⇒ 相对全空间约 `23×` 降维。这是本工具的全部价值。**

---

## 2. 用法

**先准备数据（`_export.py`，`JM` 环境变量选 `jm`）：**
```powershell
$env:JM="6"; pwsh -NoProfile -File tools\mem_guard.ps1 -Script research\unconditional\w7\_export.py -MaxMB 1600 -TimeoutSec 300
$env:JM=""
```
**得到 `research/unconditional/w7/_data_jm6/`（`indptr.i32`, `indices.i32`, `data.f64`, `B.i32`, `tj.f64`）。**

**然后：**
```powershell
# 构建后二进制：tools/ymstriv/target/release/ymstriv.exe
ymstriv <data_dir> <beta_s> <kv> <beta_t> <kexp> [v|dump] [t]
```

| 模式 | 命令 | 输出 | 可信度 |
|---|---|---|---|
**`striv`（默认，算 `ma`）** | `ymstriv DIR 2.0 12 2.0` | `t1 t2 r ma` | **可用**（见 §3 注） |
**`v`（顶部 Ritz 值）** | `ymstriv DIR 2.0 24 2.0 36 v` | 顶部 8 个 + 简并度 | **❌ 不可信** |
**`dump`（导出 `M`）** | `ymstriv DIR 2.0 8 2.0 36 dump` | `M_indptr.i32`/`M_indices.i32`/`M_data.f64` | **✅ 权威** |
**`dump` + 双耦合 `t`** | `ymstriv DIR 2.0 8 2.0 36 dump 0.1` | 导出 `V + tV²` 的 `M` | 未验证，别用 |

**`dump` 之后用 `scipy` 算权威值：**
```powershell
$env:DDIR="research/unconditional/w7/_data_jm6"
pwsh -NoProfile -File tools\mem_guard.ps1 -Script research\unconditional\w7\_eigsh_fromdump.py -MaxMB 2600 -TimeoutSec 280
$env:DDIR=""
```
**（`_eigsh_fromdump.py`: `eigsh(k=24, ncv=90, tol=1e-11)`；`jm=9` 用 `_eigsh_big.py`（`k=12, ncv=40`）以省内存。）**

---

## 3. ⚠️ 已确认的缺陷（必读）

### 3.1 `v` 模式会漏掉简并伙伴

**内部 Lanczos（`kv=24`）在 2 重简并的顶簇上**只返回一个伙伴** ⇒ 它报的简并度 `d` 全是错的。**
**我据它报过 `d=1`（`jm=5..9`），后经 `eigsh` 证明是 `d=2` —— 已作废。**

### 3.2 `v` 模式的本征值也**不收敛**

**`jm=5`：`ymstriv v` 给 `λ₁ = 4.795870`；`eigsh` 给 `4.8000000000`。差 `4.1e-3`（`0.086%`）。**
**⇒ 2 重简并簇使 Lanczos 收敛变慢；`kv=24` 不够。**

### 3.3 `striv` 模式（`ma`）的注

**`striv` 路径已与 `tools/ymcargo`（全空间）交叉验证到 `10^{-10}`，但那**也是 Lanczos 对 Lanczos**；在简并簇密集的区（大 `β`）仍可能有 `~0.1%` 级误差。**
**⇒ 若某结论对 `ma` 的 `0.1%` 敏感，须另找精确路径核对。**

---

## 4. 权威表（`eigsh`，`S_4`-trivial 内，`β`-无关）

| `jm` | `W_max = λ₁` | `d` | `λ₃` | `Δ = λ₁−λ₃` |
|---|---|---|---|---|
| 1 | `3.0000000000` | 1 | `1.1250000000` | `1.875` |
| 2 | `3.3333333333` | 2 | `3.1671122338` | `0.16622110` |
| 3 | `4.0000000000` | 2 | `3.8690169359` | `0.13098306` |
| 4 | `4.4278775383` | 2 | `4.3890942623` | `0.03878328` |
| 5 | **`4.8000000000`** | 2 | `4.7546854544` | `0.04531455` |
| 6 | `5.0311184047` | 2 | `5.0207533253` | `0.01036508` |
| 7 | `5.2246672414` | 2 | `5.2085556377` | `0.01611160` |
| 8 | `5.3538803172` | 2 | `5.3503716378` | `0.00350868` |
| 9 | `5.4735220370` | 2 | `5.4721959006` | `0.00132614` |

**详见 `docs/ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md`。**

---

## 5. `jm=10` 的可行性（已估，不可行）

**`jm=10`：`nO ≈ 9.05e6`、`nnz ≈ 1.4e8`。**

| 项 | 内存 |
|---|---|
`ci`（`i32`） | `0.56` GB |
`cd`（`f64`） | `1.12` GB |
`eigsh` 基底（`ncv=24`） | `1.74` GB |
**合计** | **`\ge 3.4` GB** |

$$\boxed{\ jm=10\ \textbf{超出 } 3\ \text{GB 预算} \Longrightarrow \textbf{需先换算法（分块/更低 }ncv\textbf{/单精度）才可行}\ }$$

---

## 6. 可复现脚本

| 脚本 | 用途 |
|---|---|
`research/unconditional/w7/_export.py` | 导出 `P2` CSR、`B`、`tj` |
`research/unconditional/w7/_degcheck.py` | 纯 Python 建 `M` + `eigsh`（小 `jm`，`nO\le8000` 自动走稠密） |
`research/unconditional/w7/_eigsh_fromdump.py` | 读 `dump` 的 `M` + `eigsh`（`k=24,ncv=90`） |
`research/unconditional/w7/_eigsh_big.py` | 同上，`k/ncv` 可调（`jm=9` 用） |

### 5.1 补充：时间上也不可行（实测外推）

**`jm=9` 的 `dump` 实测 `547.5 s`（`nnz=5.06e7`）⇒ 吞吐 `\approx 9.24\times10^4$` nnz/s。**

**`jm=10` 预计 `nnz\approx1.4\times10^8$` ⇒ `dump` 时间 `\approx 1\,515$ s`。**

$$\boxed{\ jm=10:\quad \textbf{dump} \approx 1515\ \text{s}\ (\gt 600\ \text{s 上限}),\qquad \textbf{内存} \approx 3.13\ \text{GB}\ (\gt 3\ \text{GB}) \Longrightarrow \textbf{时间与内存双重不可行}\ }$$

**⇒ 若确需 `jm=10$`：必须先改算法（分块 matvec、`f32` 存储、或不做 `dump` 而直接在 Rust 里跑 `eigsh` 的等价迭代）。**

### 5.2 冒烟测试（`tools/ymstriv` 当前状态：可用）

**`jm=5`、`\\beta_s=\\beta_t=1`、`kv=12`、`striv` 模式：**

$$\texttt{ma}=2.6661001479\qquad(\textbf{与已知参考值一致})$$
