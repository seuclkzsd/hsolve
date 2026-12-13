# results/showcase

展示页面（`docs/showcase/`）与 README 图片背后的全部数据。原始记录由集群上的运行写出，汇总与表格由脚本
生成，不手工修改。生成方式见 `tools/showcase/__init__.py` 与 `tools/showcase/run_all.sh`。

| 文件 | 内容 | 写出者 |
|---|---|---|
| `raw/<场景>.json` | 一个困难场景的全部运行：每次运行的求解器、重复序号、耗时、内存、评测结果（缺失的特征值、伪特征值、后向误差）、hsolve 的证书与配置、SLEPc 的配置来源、参考谱在目标附近的各个能级及其重数；未通过的运行另存 stderr / stdout 末尾 | `tools/showcase/campaign.py` |
| `raw/slepc-probe.json` | 直接调用 SLEPc 求复厄密问题区间内全部特征值时库本身的报错 | `tools/showcase/slepc_probe.py` |
| `tuning/<场景>.json` | 本次为没有逐例配置的场景补做的每次调优的完整记录（调优程序的 `tune.json`）：每次试验的配置、求解时间、各阶段时间、评测结论与原因，确认阶段的统计 | `tools/bench/tune_slepc.py`（经 `campaign.py tune`） |
| `slepc_tuned_showcase.json` | 由上述记录得到的逐例配置（每个调优找到有效配置的场景一条） | `tools/showcase/campaign.py profiles` |
| `slepc_tuned_profiles.json` | 「逐例调优」用的 SLEPc 配置（16 核），由各轮调优结果按来源合并 | `tools/showcase/campaign.py profiles` |
| `slepc_tuning.json` / `slepc_tuning.md` | 调优记录的汇总：每个场景试了多少种配置、多少次运行、有效几次、每次试验的配置与结论、默认与最佳配置的时间；调优程序自己的报告 | `run_all.sh tuning-report` |
| `scenarios.json` / `scenarios.md` | 每个场景、每个求解器的结论（正确 / 未通过类别）、时间、内存、精度 | `tools/showcase/tables.py` |
| `physics/cavity.json` | 矩形谐振腔：hsolve 频率对离散精确值与解析解 | `tools/showcase/physics.py` |
| `physics/waveguide.json` | 方波导 n ≈ 1e5 / 1e6：传播常数对分族参考与解析解 | `tools/showcase/physics.py` |
| `physics/*_modes.npz` | 模式场采样（中截面 / 横截面的像素网格），作图用 | `tools/showcase/physics.py` |
| `recheck-1.1/`、`recheck-1.1-base/`、`recheck-1.1.md` / `.json` | 1.1（残差修正）与 `main` 的 A/B 重测：同一节点、同样 16 核，18 个场景各 3 次，两者按 A B B A A B 交错各跑一遍（`recheck-1.1-ab.sh`，合并 `recheck-1.1-merge.py`）；比较由 `recheck.py --new recheck-1.1 --base recheck-1.1-base` 写出，报告中的 committed 一侧即 `main` | `tools/showcase/campaign.py`、`tools/showcase/recheck.py` |

`python -m tools.showcase.tables --check` 检查汇总、页面与本文件中的生成区块是否与原始记录一致（测试套件
`tests/py/test_showcase_tables.py` 每次都运行这项检查）。
记录中的路径以 `~/` 表示集群节点上的用户主目录；`source_commit` 是构建所测 `hsolve` 的源码所在提交。

## README 引用摘要

下面的数字与表格由 `tools/showcase/tables.py` 从 `raw/*.json` 生成，供仓库首页与作品材料直接引用；
引用时连同「测试条件」一起给出。

<!-- BEGIN GENERATED: readme-facts -->
- **主图说明**：左，hsolve 求出的金属谐振腔与方波导的模式场；右，18 个困难场景中每次重复都通过独立评测的场景数：hsolve 18/18，SLEPc 常规用法 6/18，SLEPc 逐例调优 12/18。
- **一句话**：18 个困难场景（重特征值、近奇异位移、零附近密集谱 / 低频击穿、不定 B 的广义问题、区间内全部特征值、复厄密（Bloch 周期）、SuiteSparse 实际矩阵、百万阶）共 162 次运行，全部由与求解器无关的评测程序判定：hsolve 54/54 次有效；同样 16 核下 SLEPc（Krylov-Schur + 位移反演 + MUMPS）按常规用法只有 6/18 个场景每次都正确，逐例调优后为 12/18（其中 4 个场景没有针对它的有效调优配置，见页面「说明与局限」）。
- **具体例子**：PEC 立方腔（n = 92,256）求 σ 附近 21 个特征值，目标集含 3/6/12 重的简并级。SLEPc 常规用法（默认参数，1 进程 × 16 线程）3 次运行每次都返回 21 个特征对，却漏掉其中 7 个（漏解 7 个、残差超限（最大 2.0e-08））；逐例调优（`4x4 eps_krylovschur_restart=0.3 eps_nev=3k`）找全了这些特征值，但 3 次中 1 次有特征对的后向误差超过容差（最大 3.5e-09，SLEPc 自己也报告不成功），同一配置在调优中运行 21 次全部有效。hsolve 3/3 次全部找到，Sylvester 惯性计数 21 个 = 找到 21 个，中位时间 2.55 s。
- **静默错误**：SLEPc 有 4 次常规用法运行（PEC 长方腔 n = 1027733（广义问题）、方波导 n = 998001（不定 B））报告成功，结果却漏掉了目标集里的特征值，只有完备性计数或对照参考谱才能发现；hsolve 的每次运行都通过独立评测。
- **低频（σ = 0）**：要的是 PEC 腔最低的 10 个物理谐振。SLEPc 按字面求 σ = 0 最近的 10 个特征对，返回的是梯度零空间（35475 维）的精确零特征对；要排除它们需要额外输入（离散梯度矩阵作收缩空间，或给出区间）。hsolve 用 Sylvester 惯性数出零空间维数并排除（`zero_filter_tol`），3/3 次返回最低的 10 个物理谐振，中位时间 19.4 s。
- **速度**：两者都正确的 12 个场景中，逐例调优 SLEPc 与 hsolve 的中位求解时间之比为 0.63–3.30（hsolve 更慢的场景：零附近 1e4 个特征值挤在 [−1e−5, 1e−5] 0.92×、Bloch 周期单元（复厄密）σ 附近 10 个 0.90×、Bloch 周期单元（复厄密，n ≈ 1e5） 0.65×、TEM27623（Nédélec 旋度-旋度/质量，GHEP） 0.63×、TEM152078（Nédélec 旋度-旋度/质量，n = 152078） 0.75×；相差不到 3% 的场景：2cubes_sphere（电磁有限元，n = 101492） 1.00×）；对常规用法（6 个场景）为 1.37–4.29。hsolve 的时间含完备性证书。
- **规模**：十万阶三维广义问题（`yee-pec-box-1e5`，n = 109,744）2.29 s、峰值内存 0.75 GiB；百万阶三维广义问题（`yee-pec-box-1e6`，n = 1,027,733）65.7 s、峰值内存 11.5 GiB；百万阶不定 B 波导（`wg-square-1e6`，n = 998,001）5.31 s、峰值内存 1.91 GiB（16 核，含证书）。
- **精度**：hsolve 全部 54 次运行中最大的后向误差 7.5e-11（容差 1e-10，评测程序以保守的 2-范数估计重算）。
- **测试条件**：硬件：c005, gpu02（Intel(R) Xeon(R) Silver 4314 CPU @ 2.40GHz，2 × 16 核，251 GB），每次运行绑定一个 socket 的 16 个物理核 `16-31`、内存上限 32 GiB，同一时刻只有一个计时运行（`tools/run/guard.py --exclusive`）。 版本：hsolve 源码提交 b9aadc4（`build/release/hsolve`，md5 8d69a98bc60e），SLEPc/PETSc 3.26.0（MUMPS 5.8.2）；日期 2026-10-23。 重复：每个场景 3 次，三个求解器交错运行（每次轮换先后顺序），表中时间为中位数。 时间口径：hsolve 为报告中的 `time_total_s`（含范数估计、分析、分解、迭代、完备性证书）；SLEPc 为 `-log_view` 的 setup + solve + 特征向量计算（含 MUMPS 分析与分解）。两者都不含进程启动和读写文件。内存为求解阶段的峰值（hsolve `peak_rss_bytes`，SLEPc 各 rank VmHWM 之和）。
- **原始数据与脚本**：`results/showcase/raw/`（每次运行一条，失败的保留原因与 stderr），汇总 `results/showcase/scenarios.json` / `scenarios.md`，生成脚本 `tools/showcase/`，页面 `docs/showcase/困难场景对比.md`。
<!-- END GENERATED: readme-facts -->

<!-- BEGIN GENERATED: readme-table -->
| 场景 | 算例 | hsolve | SLEPc 常规用法 | SLEPc 逐例调优 |
|---|---|---|---|---|
| 重特征值：PEC 立方腔：目标集含 3、6、12 重特征值 | n = 92,256，HEP | 正确 3/3，2.55 s | **错误** 0/3：漏解 7 个、残差超限（最大 2.0e-08） | **错误** 2/3：残差超限（最大 3.5e-09） |
| 近奇异位移：位移 σ 恰为特征值（K = A − σB 奇异） | n = 109,744，GHEP | 正确 3/3，2.84 s | **错误** 0/3：漏解 1 个、残差超限（最大 1.8e-03） | **错误** 0/3：残差超限（最大 3.6e-06） |
| 零附近密集谱 / 低频击穿：PEC 腔 σ = 0：最低 k 个物理谐振（梯度零空间 35475 维） | n = 109,744，GHEP | 正确 3/3，19.4 s | **错误** 0/3：返回零空间模 10 个 | **错误** 0/3：返回零空间模 10 个、报错退出 |
| 不定 B 的广义问题：方波导 10 × 10 mm、50 GHz：18 个传播模 | n = 99,225，GHIEP | 正确 3/3，0.442 s | 正确 3/3，1.81 s | **错误** 2/3：漏解 3 个 |
| 区间内全部特征值：PEC 长方腔区间 [40, 200] 内全部特征值（约 500 个，二重） | n = 109,744，GHEP | 正确 3/3，3.14 s | 正确 3/3，13.5 s | 正确 3/3，10.4 s |
| 复厄密（Bloch 周期）：Bloch 周期单元：区间内全部特征值（复厄密） | n = 10,080，HEP，复数 | 正确 3/3，1.2 s | **不支持**（PETSc 报错） | **不支持**（PETSc 报错） |
| SuiteSparse 实际矩阵：2cubes_sphere（电磁有限元，n = 101492） | n = 101,492，HEP | 正确 3/3，2.14 s | **错误** 0/3：残差超限（最大 1.3e-05） | 正确 3/3，2.15 s |
| 百万阶：PEC 长方腔 n = 1027733（广义问题） | n = 1,027,733，GHEP | 正确 3/3，65.7 s | **错误** 0/3：漏解 1 个 | 正确 3/3，79.3 s |
<!-- END GENERATED: readme-table -->

完整的对比表、方法与未通过运行的原因见 [`docs/showcase/困难场景对比.md`](../../docs/showcase/困难场景对比.md)，
物理量（GHz、传播常数）与解析解的比较见 [`docs/showcase/物理场景.md`](../../docs/showcase/物理场景.md)。

### English

<!-- BEGIN GENERATED: readme-facts-en -->
- **Hero caption**: left, mode fields of a PEC cavity and a square waveguide computed by hsolve; right, hard scenarios solved correctly in every repetition: hsolve 18/18, SLEPc default use 6/18, SLEPc tuned per case 12/18.
- **One sentence**: on 18 hard eigenproblem scenarios (162 runs judged by an independent evaluator) every hsolve run was valid (54/54); SLEPc (Krylov-Schur + shift-and-invert + MUMPS) on the same 16 cores was correct in every repetition on 6/18 scenarios with its defaults and on 12/18 when tuned per case (4 of them have no valid configuration tuned for the scenario).
- **Silent failures**: 4 SLEPc runs (default: PEC box n=1.03e6 (GHEP), square waveguide n=1.0e6) reported success while missing eigenvalues of the target set; only the completeness count or a reference spectrum reveals it.
- **Low frequency (sigma = 0)**: asked for the 10 eigenpairs nearest 0, SLEPc returns exact zero eigenpairs of the gradient null space, as the query literally asks; excluding them takes extra input (a deflation basis or an interval). hsolve counts the null space by inertia and returns the lowest physical resonances (zero_filter_tol).
- **Speed**: where both are correct (12 scenarios) the ratio of median times (tuned SLEPc / hsolve) is 0.63-3.30; hsolve is slower on: 1e4 eigenvalues in [-1e-5, 1e-5] 0.92x, Bloch cell, complex Hermitian 0.90x, Bloch cell n=1e5, complex Hermitian 0.65x, SuiteSparse TEM27623 (GHEP) 0.63x, SuiteSparse TEM152078 (GHEP) 0.75x; within 3% on: SuiteSparse 2cubes_sphere 1.00x; hsolve's times include its completeness certificate.
- **Conditions**: 16 cores of one socket (2 x Xeon Silver 4314 nodes), 32 GiB per run, median of the interleaved repetitions; data in `results/showcase/raw/`, tables generated by `tools/showcase/tables.py`.
<!-- END GENERATED: readme-facts-en -->
