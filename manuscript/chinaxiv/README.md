# ChinaXiv 上传材料

ChinaXiv（https://chinaxiv.org）是中国科学院科技论文预发布平台。注册即可投稿，无需背书，经格式审核后发布。

## 上传文件

- 全文：`manuscript/paper_zh.pdf`
- 如果平台要求提供源文件：`manuscript/paper_zh.tex` 加 `manuscript/figs/` 文件夹（用 XeLaTeX 编译）

## 表单内容

| 字段 | 填写内容 |
|---|---|
| 学科分类 | 数学 → 计算数学 |
| 中文题名 | 二维空间分数阶复 Ginzburg–Landau 方程的线性化四阶紧致 BDF2-θ ADI 格式及 Toeplitz 快速直接解法 |
| 英文题名 | A linearized fourth-order compact BDF2-θ ADI scheme with a fast Toeplitz direct solver for the two-dimensional space-fractional complex Ginzburg–Landau equation |
| 作者 | 王国彦，刘洋 |
| 单位 | 内蒙古大学数学科学学院 |
| 中文关键词 | 空间分数阶 Ginzburg–Landau 方程；BDF2-θ 格式；紧致差分；ADI 方法；Gohberg–Semencul 公式；收敛性 |
| 英文关键词 | space-fractional Ginzburg–Landau equation; BDF2-θ scheme; compact finite difference; ADI method; Gohberg–Semencul formula; convergence |
| 代码与数据 | https://github.com/YanK1n9/fourth-order-compact-scheme-for-fractional-Ginzburg-Landau |

### 中文摘要

本文研究带 Riesz 空间分数阶导数（1<α,β≤2）的二维复 Ginzburg–Landau 方程的线性化有限差分方法。时间方向采用两步 BDF2-θ 格式族（θ=0 即标准 BDF2），三次非线性项用外推线性化，空间方向采用分数阶中心差分结合四阶紧致算子。我们证明了格式的唯一可解性、关于初值的稳定性以及离散 L² 范数下 O(τ²+h⁴) 阶收敛。分析基于 BDF2-θ 算子的一个新的能量恒等式，并且显式处理了复扩散系数 ν+iη，由此得到充分条件 θ≤ν/(ν+|ν+iη|)。为了高效求解，我们采用多步紧致 ADI 分裂，并证明所得 ADI 格式在对 θ 的相同条件下稳定且同阶收敛。每个一维方程组都是稠密的复对称 Toeplitz 方程组，我们用 Gohberg–Semencul 公式直接求解：只需做一次 Levinson 递推，之后每次求解仅需 6 次 FFT，因此每个时间步的计算量为 O(M²log M)，算子只需 O(M) 存储。数值实验分别测量了空间阶和时间阶，结果分别为 4 和 2。θ 增大可使时间误差常数最多减小 36%。单核条件下，当每个方向有 M=4095 个未知量时，快速解法比稠密 LU 分解快 2.5 倍。一个 Benjamin–Feir 不稳定算例展示了分数阶对胞状斑图的影响。此外我们指出：紧致算子作用于源项时必须包含源项的边界值，否则实测空间阶会降到 2 以下。

### 英文摘要

We study a linearized finite difference method for the two-dimensional complex Ginzburg-Landau equation with Riesz space-fractional derivatives of orders 1<α,β≤ 2. Time is discretized by the two-step BDF2-θ family, which contains the standard BDF2 method (θ=0); the cubic term is linearized by extrapolation and space is discretized by fractional centered differences combined with a fourth-order compact operator. We prove unique solvability, stability with respect to the initial data and convergence of order O(τ²+h⁴) in the discrete L² norm. The analysis is based on a new energy identity for the BDF2-θ operator, and it treats the complex diffusion coefficient ν+iη explicitly, which leads to the sufficient condition θ≤ ν/(ν+|ν+iη|). For an efficient implementation we use a multistep compact ADI factorization, and we prove that the resulting ADI scheme is stable and convergent of the same order under the same condition on θ. Each one-dimensional system is a dense complex symmetric Toeplitz system, which we solve directly with the Gohberg-Semencul formula: after a single Levinson recursion, a solve costs six FFTs, so one time step costs O(M²log M) operations and the operators need O(M) memory. Numerical experiments measure the spatial and temporal orders separately and confirm 4 and 2. Larger θ reduces the time error constant by up to 36%. On a single core the fast solver is up to 2.5 times faster than dense LU factorization for M=4095 unknowns per direction. A Benjamin-Feir unstable example shows how the fractional order changes the cellular patterns. We also point out that the compact operator must be applied to the source term including its boundary values: dropping them reduces the observed spatial order to below two.

## 提示

- 通讯作者一般填指导老师，请和刘洋老师确认。
- 发布后会得到 ChinaXiv 编号（形如 chinaxiv:2026xx.xxxxx），把编号告诉我，我会把它写进 README。
