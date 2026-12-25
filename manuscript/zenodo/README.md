# Zenodo 上传材料

Zenodo 上建议建两条记录：一条归档代码（自动），一条放论文预印本（手动）。两条互相链接。

## 记录一：代码归档（GitHub 自动）

仓库根目录的 `.zenodo.json` 已经写好了标题、作者、单位、摘要、关键词和 MIT 许可证，Zenodo 会直接读取。

1. 用 GitHub 账号登录 https://zenodo.org。
2. 右上角头像 → **GitHub**，在仓库列表里把 `fourth-order-compact-scheme-for-fractional-Ginzburg-Landau` 的开关打开。
3. 回到 GitHub 仓库 → **Releases** → **Draft a new release**，标签填 `v1.0`，标题填 `v1.0`，点 **Publish release**。
4. 几分钟后 Zenodo 自动生成记录和 DOI。

**状态：已完成。** v1.0.1 已归档，DOI：10.5281/zenodo.25333555（https://doi.org/10.5281/zenodo.25333555）。

## 记录二：论文预印本（手动上传）

在 https://zenodo.org/uploads/new 新建记录，按下表填写：

| 字段 | 填写内容 |
|---|---|
| 文件 | `manuscript/paper_en.pdf`（可同时上传 `paper_zh.pdf`） |
| Resource type | Publication → Preprint |
| Title | A linearized fourth-order compact BDF2-θ ADI scheme with a fast Toeplitz direct solver for the two-dimensional space-fractional complex Ginzburg–Landau equation |
| Creators | Wang, Guoyan（School of Mathematical Sciences, Inner Mongolia University）；Liu, Yang（同上） |
| Description | 见下方英文摘要 |
| Licenses | Creative Commons Attribution 4.0 International |
| Keywords | space-fractional Ginzburg-Landau equation; BDF2-theta; compact finite difference; ADI method; Gohberg-Semencul formula; Toeplitz |
| Languages | English |
| Related works | Is supplemented by → URL → https://github.com/YanK1n9/fourth-order-compact-scheme-for-fractional-Ginzburg-Landau（记录一生成 DOI 后，改填该 DOI） |

### Description（英文摘要，可直接粘贴）

We study a linearized finite difference method for the two-dimensional complex Ginzburg-Landau equation with Riesz space-fractional derivatives of orders 1<α,β≤ 2. Time is discretized by the two-step BDF2-θ family, which contains the standard BDF2 method (θ=0); the cubic term is linearized by extrapolation and space is discretized by fractional centered differences combined with a fourth-order compact operator. We prove unique solvability, stability with respect to the initial data and convergence of order O(τ²+h⁴) in the discrete L² norm. The analysis is based on a new energy identity for the BDF2-θ operator, and it treats the complex diffusion coefficient ν+iη explicitly, which leads to the sufficient condition θ≤ ν/(ν+|ν+iη|). For an efficient implementation we use a multistep compact ADI factorization, and we prove that the resulting ADI scheme is stable and convergent of the same order under the same condition on θ. Each one-dimensional system is a dense complex symmetric Toeplitz system, which we solve directly with the Gohberg-Semencul formula: after a single Levinson recursion, a solve costs six FFTs, so one time step costs O(M²log M) operations and the operators need O(M) memory. Numerical experiments measure the spatial and temporal orders separately and confirm 4 and 2. Larger θ reduces the time error constant by up to 36%. On a single core the fast solver is up to 2.5 times faster than dense LU factorization for M=4095 unknowns per direction. A Benjamin-Feir unstable example shows how the fractional order changes the cellular patterns. We also point out that the compact operator must be applied to the source term including its boundary values: dropping them reduces the observed spatial order to below two.

## 发布之后

- 把预印本的 DOI 告诉我，我会把它写进 `CITATION.cff` 和 README，并在 README 顶部加上 DOI 徽章。
- Zenodo 记录发布后，文件不能删除，只能发新版本，上传前请确认 PDF 是最终版。
