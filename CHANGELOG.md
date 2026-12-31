# 更新日志

本文件记录 hsolve 每个版本中用户可见的变化，格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，
版本号遵循[语义化版本](https://semver.org/lang/zh-CN/)。

0.1.0 至 0.9.0 是按开发阶段（P0–P29）回溯整理的里程碑：当时没有打 tag，日期取自 git 历史中该阶段合并的日期，
细节见[设计文档](docs/DESIGN.md)的修订记录与路线图，以及 `results/` 中带日期的研发记录（索引见
[研发记录](docs/guide/history.md)）。1.0.0 起每个版本都有 tag 与 GitHub Release。

## [未发布]

### 新增

- 参数扫描 `hsolve.sweep(参数, matrices, ...)` 与 `hsolve.Sweep`（C++：`hs::Sweep`，`include/hsolve/sweep.hpp`）：一串模式
  相同、数值不同的问题只做一次符号分析，前一点的特征向量混入后一点的起始块；每个点仍有完整的残差检查与自己的证书，失败的点
  从头完整地重解一次。`sigma` 目标且 k ≤ 12 时还由前一点预测证书的窗口，每点两次分解而不是三次。`processes`、`threads` 可以
  给定，或由 `processes="auto"` 选择。`report.json` 相应增加对象 `sweep`（仅在扫描中出现）。用法、限制与实测见
  [docs/SWEEP.md](docs/SWEEP.md)。
- `track=True`、`SweepResult.bands()` 与 `hsolve.follow_modes`：用 B 内积下的重叠跟踪各个模，回答场型相同、正在交换而分不清或
  新出现；不影响结果与证书。例子：`examples/bands.py`，光子晶体的能带图。
- 让 AI 智能体使用 hsolve：MCP 服务器 `python -m hsolve.mcp_server`（工具 `inspect_matrix`、`solve`、`explain_report`、
  `check_certificate`，也可以从命令行逐个调用）与技能文件 `skills/hsolve/SKILL.md`，说明见 `docs/guide/agents.md`。
  答案写明说的是哪些矩阵文件、证明了什么、没有证明什么；`solve` 也接受一端不限的区间（`[null, 0]`：全部负特征值）；求解器没有改动。
- `tools/eval/agent/`：23 个特征值问题、精确的参考答案与自动评判，用来比较有与没有 hsolve 的智能体。
- 每个特征值的已证明误差 `pairs[].value_error`，和对结果的判定 `verdict`（状态、不能证明的理由、实际略去的零带）。配置键 `value_tol`
  （默认 1e-6）是特征值允许的误差，以它自己的大小为单位。与零分不开的值（零模）只要求误差不超过 `verdict.zero_unit`（1e-12 乘 A 的多数行的
  大小；A 的元素的末位就能使它变成零的，连同值不超过它的 100 倍），有几个写在 `verdict.zero_values`。见 [FORMATS §3](docs/FORMATS.md#3-求解结果目录hsolve---out-dirscipy-基线同格式)。
- 文档 [`passed` 与 `success` 说明什么](docs/VERDICT.md)。
- `report.json` 写明所求的目标（`target`）。

### 变更

- **B 正定时，`success` 与 `certificate.passed` 由一个独立于搜索过程的函数决定**，它只看返回的对、残差和全部计数。规则比以前严：每个值
  须证明准到 `value_tol`，每个计数的舍入误差都计入，B 的下界须有证明，零带比所求的宽而够得到答案时不算成功。以前报告成功而结果错误的
  已知情形（罚项、悬殊的系数、几乎奇异的 B）现在得到正确的结果，或 `success = false`；
  例外是与零分不开的值（计入 `verdict.zero_values`）：它们仍可能不准，几个这样的值中也可能漏掉更近的一个，而报告成功
  （[含义](docs/VERDICT.md)）。
- 结果不能证明时，求解器先按理由补做：重新正交化、修正、在缺的地方补找、在说得清的点再计数、换一种搜索，次数有限（合计至多约 80 次
  分解）。仍不能证明时返回第一次的结果与 `success = false`，告警 `no success: …` 写明理由。通常的问题一次通过，没有多出的分解。
- `success = false` 可能只因为有值不够准（理由 `ACC`）；够用时放宽 `value_tol`。
- `problem = auto` 而舍入误差之内看不出 B 是否正定时（条件数约 1e10 以上），仍按 B 不定求解，但 `success = false`，并建议指明 `problem`。
- `certificate` 的 `lower`、`upper` 与个数在补做之后是结论所用的窗口，不一定是搜索的窗口。`export_certificate` 写出的就是这个窗口；返回的
  对有的可能在它之外，`note` 写明个数。`success = false` 而证书对较窄的窗口成立时也写。
- 随机检验（`certificate = randomized` / `auto`）的半径减去 σ 处分解的误差；误差比它还大时（谱中有极大的特征值）改用计数。以前这时可能
  漏掉一个更近的特征值而报告通过。
- 返回的特征值是其特征向量的 Rayleigh 商，以双倍双精度计算；与以前之差在舍入量级，谱中有极大特征值时更准。
- 区间目标不再返回肯定在 [lower, upper] 之外的特征值：窗口的端点为避开特征值外移时，以前会多返回外移部分的几个。
  计数的误差大于端点处的容差时，端点也外移（至多区间宽的 1e-3）。证书仍说明整个窗口。
- 残差的界表明某个特征值的误差可能超过它的 1e-7 时（谱中有极大的特征值、B 很病态），用仍在手的因子再作一次反迭代，然后才选最近的
  k 个；只有已证明的界因此落到 `value_tol` 之内才保留。通常的问题不触发。
- `problem = auto` 而便宜的检验看不出 B 是否正定时，改为对 B − μ·diag(B) 计数，它同时给出 B 的下界；分解次数相同（B 几乎奇异或不定
  时多一到两次）。
- `nearest` 的精确证书少做一些分解，证明的内容不变：σ 在谱的最低（最高）几个特征值旁时，一端之外没有特征值，只数另一端；补算缺失
  的特征对之后，仍然适用的窗口不再重数；σ 在稠密的簇内时，每端分解一次并用同一个分解核对。子空间夹角的界对复数问题也用全部线程。
  事件日志的 `certificate` 增加 `nu_shift`、`not_counted`、`counted_before`。
- 事件日志去掉 `count_check_pairs`（由 `verdict` 代替），新增 `verdict`、`settle`、`settle_polish`、`find_missing`、`bordered_count`
  等。

## [1.2.0] - 2026-12-25

特征值多的窗口、零带旁的最近 k 个与复厄密问题更快；证书可以导出，由不含 hsolve 代码的程序检验；修复 1.1.0 及更早版本在谱中
有极大特征值时的错误结果。**问题里有罚项或悬殊系数的，以及 A 奇异而把 `zero_filter_tol` 设为 0 或小于约 1e-11 的，请升级，
并重新核对以前的结果。**

改变数值结果的修复（都在下文「修复」中）：

- 谱中有极大的特征值时，`smallest` / `largest`、`nearest` 与区间目标可能返回错误的特征值而证书通过；
- 返回的特征向量可能不是 B-正交归一的而没有告警；
- `success = false` 而 `passed = true` 时，证书的陈述可能不成立；
- 很窄的区间、过窄的零带、恰在重特征值上的位移：端点、滤掉的特征值或重跑不对；A 奇异而零带过窄时，`smallest` 会返回零空间中
  的值而证书通过。

因此有些 1.1.0 报告成功的求解现在给出不同的特征值，或以 `success = false` 与告警结束。其余问题的特征值与 1.1.0 之差在残差
容差之内（常规测例中为舍入量级），不再逐位相同。证书的条件、残差验收与输入检查没有放宽，其中几处加严。
仍未解决的：罚项达到 |σ| 的约 1e14 倍时，`nearest` 仍可能把第 k 近与稍远的一个特征值弄反而报告成功（4500 个随机小问题中
68 个，1.1.0 为 84 个）；这一条与其它限制见 [README](README.md#局限与后续工作)。

命令行选项、配置键与报告字段没有删除或改名：新增选项 `--export-certificate`，`report.json` 与事件日志新增的字段见「新增」与
「变更」；默认线程数与个别已有字段的含义有变，见「变更」与「修复」。路线图中列在 1.2 的三项（PyPI 与 conda-forge、更多平台、
降低证书的代价）不在本版；原列在 1.3 的原生复厄密 LDLᴴ 已在本版。

### 新增

- 导出证书供独立检验：`--export-certificate DIR`（配置键与 Python 参数 `export_certificate`，默认关闭）把通过的精确证书写成
  一个目录——窗口、窗口两端 A − sB 的双精度分解（实数问题为 LDLᵀ，复厄密问题为 n 阶 LDLᴴ）、窗口内的全部特征对——不含
  hsolve 代码的程序可以据此验证「没有漏掉特征值」。格式、写出的条件与失败的处理见 `docs/FORMATS.md` §6。零带落在窗口中间时
  写成 `window1`、`window2` 两个目录。只用于 B 正定的问题与单进程求解；B 不定、`hsolve-mpi` 多进程、关闭了的证书、
  `HS_MUMPS=env` 的构建在求解之前拒绝。使用时证书固定为 exact，且 A、B 须逐位厄密。
- `report.json` 增加对象 `certificate_export`（仅在使用此选项时出现）；事件日志增加 `certificate_export_memory`、
  `certificate_export_factors`、`certificate_export`。命令行退出码 1 现在也表示要求了导出而没有写成（求解结果不受影响）。
- `python -m tools.eval.check_claim DIR A.npz [B.npz] [--tol T]`：读取并核对导出的目录（格式、负主元数、分解与 A − sB 的一致
  性、窗口内特征对的个数、残差与 B-正交性）；用于发现写错的文件，不是证明。
- 复厄密问题（HEP、GHEP）改用 n 阶原生 LDLᴴ 分解，不再经 2n 阶实对称嵌入（MUMPS 补丁
  `patches/mumps-5.8.2-hermitian.patch`，CeCILL-C）。14 个复数测例（n = 1e4–1e5，16 线程，自动排序）的几何平均：总时间
  降低 38%，因子条目降低 41%，分解所用内存降低 51%，进程峰值降低 28%；yee-bloch-1e5 为 21.78 → 10.42 s。特征值与证书同
  1.1.0 一致（[hermitian_ldlh.md](results/hermitian_ldlh.md)）。
- 每个进程第一次分解复数矩阵前，用三个小矩阵检验所链接的 zmumps（4–6 ms）。未打补丁的 MUMPS 会把厄密矩阵当复对称矩阵
  分解而不报错；检验不通过时用实嵌入。
- `report.json` 的 `factor_stats` 新增 `complex_form`（`hermitian` 或 `real_embedding`）与 `complex_form_reason`（用实嵌入的
  原因）；C++ 接口新增 `FactorOptions::complex_form`。
- 事件日志新增 `null_space_probe`、`edge_run`、`radius_search`、`count_inferred`（零带旁的 nearest）与 `threads`（自动线程数
  被限为 8 时）。
- `bench_heevd_orders`：按阶数与线程数比较投影特征问题的 QL 与分治法。
- MUMPS 增加补丁 `patches/mumps-5.8.2-factor-view.patch`：只提供读取因子的入口，分解与回代的代码不变。不导出时求解的步骤
  不变；实测与 1.1.0 之差在波动之内（`results/certificate_export.md`）。

### 变更

- 零带（`zero_filter_tol`）旁的 nearest 目标大幅减少惯性计数：窗口半径不再从 4 倍带宽逐次加倍，而是由零带边界处短运行的
  Ritz 值给出，必要时在 log r 上扩大或缩小；能由两侧相等的已知计数推得的计数不再分解。yee-pec-box-1e5（σ = 0、k = 10、
  `zero_filter_tol` 1e-8，16 线程）由 40 次分解、20.1 s 降到 3 次、3.21 s；另外 22 组输入的时间比（1.1.0 / 现在）为
  0.85–6.06，中位数 2.77。较慢的两组是不定的 A、σ 紧邻零带之外（0.73 → 0.86 s、0.78 → 0.87 s）。证书的陈述不变；认证的
  窗口通常较小，`count_inertia` 因此可能与 1.1.0 不同；推得的窗口端点在 `certificate.note` 中写明。见
  `results/nearest_zero_band.md`。
- σ 在零带内时不再做必然被放弃的普通运行；σ 距零点不超过 100 个带宽时，先用一次粗略运行判断近旁是否为零空间。
- 一片里特征值多的窗口目标（区间、最小 / 最大 k 个）与要求很多对的 nearest 目标更快。对照 1.1.0（双路 Xeon Silver 4314，
  交替运行取中位数）：18 个窗口（每个 37–217 对，n = 2e3–1.1e5）在 14 线程下总时间快 1.06–2.12 倍，其中 8 个窗口在安静的
  16 线程上快 1.11–2.05 倍；nearest 的 100 对快 1.2–2.0 倍；7–18 对的测例目标不变。见 `results/slices_small_windows.md`。
  三处改动：
  - Krylov 过程的投影特征问题在 32 阶以上改用分治法（`?syevd` / `?heevd`，个别矩阵上不收敛时改用 QL 重算）；Rayleigh-Ritz 步仍用 QL，罚项很大时它准得多；
  - 块 Lanczos 跳过还不可能收敛、而代价与一个块步相当的收敛探测；至多多做 3 个块步，每轮末尾总要探测；
  - 期望 24 对以上的谱切片在步代价模型判定划算时用块宽 8（原来一律为 4），内存放不下时不告警地退回 4；显式的 `block_size`
    照旧优先。内存计划现在计入投影问题的矩阵与工作区，预算很紧时切片大小的上限会有几对的变化。
- 自动线程数在小问题（n < 30000，复数 n < 10000）上至多为 8。只在没有给 `--threads` / `threads`、没有设
  `OMP_NUM_THREADS`、调用者也没有改过 OpenMP 线程数时生效；多进程运行不变。安静的 16 核上，8 线程的速度是 16 线程的
  0.98–1.20 倍；有别的进程占核时差距更大。
- 单精度、BLR、`--gpu on` 与未打补丁的 MUMPS 仍用实嵌入；`--gpu auto` 时复数问题用 LDLᴴ，不卸载到 GPU。
- 报告中的因子条目与浮点运算量仍以实数计（LDLᴴ 的一个复数条目计 2 个实数），可与 1.1.0 直接比较；复数问题的数值低于 1.1.0，
  是因为 LDLᴴ 的因子与运算量确实更小（较大的测例约为实嵌入的一半，[hermitian_ldlh.md](results/hermitian_ldlh.md) §7）。用 LDLᴴ
  时 `factor_stats` 的 `null_pivots` 与 `delayed_pivots` 计的是 n 阶矩阵的主元，1.1.0 计的是 2n 阶实嵌入的。
- BLAS hook 也把窄的 `zgemm` 按线程切分，别的程序占用部分核时，复厄密 LDLᴴ 的回代不会因此成倍变慢。Python 模块不带 hook，
  除非预载 `libhsolve_blashook.so`，否则仍会变慢（[hermitian_ldlh.md](results/hermitian_ldlh.md) §6）。
- `smallest` / `largest` 的第 k 个特征值落在一簇内时不再总是求出整簇，`certificate.count_inertia` 可能比 1.1.0 小；零空间
  的副本作为一簇返回时，告警与 `note` 中证实的区间窄得多（lowfreq-null-space 上由
  ±5.6e-6 到 ±4.5e-11）。有极大特征值的问题通常快得多，少数
  小规模的分级谱工作量增加到数倍。
- `report.json` 的 `slices` 按下端点排序。事件日志新增 `cluster_check`、`cluster_split`、`cluster_part_failed`、`purify`、
  `pairs_inside`、`interval_by_scale`、`orthonormalize`、`nearest_by_windows`、`zero_band_widened`、`count_check`、
  `count_check_pairs`、`count_check_failed`。
- 证书的计数在舍入可能改变它时另作核对（见「修复」）。9 个常规矩阵的 82 个目标中 78 个的分解次数不变，4 个多
  2–3 次（区间很窄，或端点处只好关掉零主元检测）；有极大特征值的随机小问题上，分解的总次数按问题的种类多 7%–30%。围着一个重
  特征值的极窄区间最费时（n = 9.7e4、相对宽 2e-7 的一例 7.4 → 27.9 s，机器不空闲）。见 `results/count_check.md`。
- nearest 不能由普通运行证实时按窗口再解，个别分级谱的算子作用因此增加到十几倍（见过 136 → 2197 次，
  `results/graded_spectra.md`）。

### 修复

- **错误结果**：`smallest` / `largest`。谱中有几个极大的特征值（罚项、悬殊的系数）时，1.1.0 可能返回错误的几个特征值而证书
  通过：它以谱尺度的 1e-8 判断一群特征值「数值相等」，其中任取几个。例：80 个 0、0.31–3.30 的 300 个特征值加四个
  1e9–3e9 的特征值（同在一个对角块），求最小的 5 个返回 3.26–3.30。现在由分解在这些向量上的实际分辨率判断；分得开的在簇内
  找切点或整簇求解，分不开的在告警与证书 `note` 中给出计数证实的区间。3360 次随机分级谱求解中，证书通过而结果错误的由
  112 次降到 1 次（该次特征值选对，误差 9.8e-9）。见 `results/graded_spectra.md`。
- **错误结果**：`nearest`。同样的谱上，1.1.0 的证书可能通过而漏掉特征值：残差在 tol·scale 之内的向量不一定属于窗口内的
  特征值，个数却照样相符。例：scale = 1.7e11、σ = 53.469、k = 5 时返回 54.856（不是特征值），漏掉 53.647。B 不是对角
  矩阵而谱尺度达 3e10 时最常见（一组 1728 次求解中有 161 次，现在没有）。现在证书另要求每个对的残差证实它属于窗口内的
  特征值；普通运行不能证实时按窗口再解一次（σ 往往正是一个特征值，位移改放在它旁边），仍不能则 `passed` 为 false 并告警；
  下结论前还以最后的值检查窗口在 σ 两侧都伸到第 k 个对的距离，不够时同样处理。
  极大的特征值达 1e12 时，同一组的 576 次中证书通过且结果正确的由 415 次增加到 543 次，证书不通过的由 39 次减少到 1 次。
- **特征向量不正交**：`success = true` 时返回的特征向量可能不是 B-正交归一的，没有告警：每个对的残差都达标，但沿极大特征值
  方向的误差把相邻的向量混在一起。15302 个随机铅笔中，1.1.0 有 176 次成功的求解 max|XᴴBX − I| 超过 1e-8（最大 2.4e-3）。
  现在返回之前按精度的次序重新正交化，再检验残差、个数与各对的位置；`success = true` 保证以双精度算出的 max|XᴴBX − I| ≤ 1e-8，
  做不到时 `success = false` 并告警。同样的铅笔上没有一次超过。B 按对角缩放后的条件数超过约 1e8 时，以更高精度重算的值可以略大
  （见过 2e-7）。
- **错误结果**：区间与 nearest 的端点计数。谱中有极大的特征值而 B 又病态时，零主元检测在每个端点都报奇异，计数只好关掉检测；
  分解的舍入这时能把一个特征值算到端点的另一侧，恰好遮住一个漏掉的特征值，证书仍然通过。现在测出舍入误差的大小，计数可疑的
  端点以镶边的矩阵重新计数并改正，仍没有定论时 `passed = false` 并告警。`smallest` / `largest`
  停在一大簇里时，求解中途在簇内选的切点同样核对；零带的两端也核对，从谱的一端到最后一个窗口之间按改正后的计数还有特征值时
  证书不通过。见 `results/count_check.md`。
- **证书的陈述可能不成立**：`success = false` 而 `passed = true` 时，计入的对可能残差不达标，或是同一个向量两次，窗口内缺一
  个特征值。现在 `passed` 只数残差达标、彼此无关的对，`certificate.count_found` 也是；这样的结果也不再导出证书。
- 有重特征值落在切片的切点旁时，切片以邻片的副本凑足个数，去重之后证书失败。现在切点之外的对只有残差够得到切点才算本片的。
- 窗口目标（interval / smallest / largest）的证书有同样的要求。个别输入因此由未经证实的通过变为不通过：谱尺度很大，或窗口端点
  落在相距约 1e-9·scale 以内的特征值之间时。
- 窄区间（宽度小于谱尺度的 1e-4）：端点与位移的移动以区间宽为准，不再把很远的特征值算进来；这样求解未通过时按谱的尺度再解
  一次，并告警说明实际证实的区间。
- `zero_filter_tol` 小于约 1e-11 时，零带两个边界的计数点可能越过零点：smallest 会返回零空间的副本而证书仍然通过，interval
  与 nearest 则证书失败或迟迟不能完成。现在计数点每次至多向带内移动带宽的 1/10；`zero_filter_tol = 0` 且 A 奇异时，零带放宽
  到计数能分辨的约 ±1e-11·scale，并给出告警；有极大的特征值时这个宽度内可能有并非零的小特征值，那时证书不通过、
  `success = false`，告警说明滤掉几个、其中几个与零分不开。例外：离零不到 16 倍分解分辨率的与零分不开，仍报告成功，只有告警
  （[FORMATS](docs/FORMATS.md) §2）。给定宽度的零带，边界处 K 奇异时不再移过零点（那样滤掉的是别的
  特征值，零反而留下），改为移到带外并告警。
- 位移恰在多重特征值上、又需要收缩重跑时，重跑可能再次给出已求出的特征对，求解以 `success = false` 结束（实数问题同样
  如此）。现在丢弃这次重跑，在微扰后的位移处重做一次，并给出告警；只有原本会失败的求解改变。少数这样的求解仍会以
  `success = false` 结束（随机铅笔、强制重跑：400 次中 4 次，1.1.0 为 53 次）。
- σ 恰在重特征值上、k 多于重数时，收缩重跑可能去求上万个特征值，求解迟迟不能结束。现在先补不足的几个再检查窗口。这样的 σ 仍比
  稍偏的 σ 费时（算子作用约 2–4 倍）。
- 正常的问题偶尔以 `InvalidInputError`「a random vector lost its M-norm …」结束：收缩重跑用了与第一次运行
  相同的随机向量，它们几乎全在已求出的向量张成的空间里。现在每次重跑用不同的随机向量，并在需要时重取。
- 数值相等的一簇，告警与 `note` 中的中心值只印 6 位，与给出的误差范围不符；现在印足位数，范围向上舍入。

## [1.1.0] - 2026-12-14

路线图 1.1：极端压力输入上的残差修正。本版唯一改变数值结果的修复是下文「修复」的第一条：它只改变 B 正定问题
（HEP、GHEP）中残差修正与收缩重跑的做法，触发这两步的求解返回的特征向量、后向误差与重跑次数可能与 1.0.0 不同。
命令行选项、`config.json` 的键、`report.json` 的字段与 Python 接口没有变化；事件日志新增的事件与字段见下。

### 新增

- 事件日志的 `problem` 事件记录诊断各部分的耗时：`input_s`（A、B 的输入检查）、`norm_a_s`、`norm_b_s`（两次范数
  估计），首次分解之前的时间因此可以逐项归因。
- 文档「从 SLEPc 迁移」（`docs/guide/from-slepc.md`）：适用范围，SLEPc 的求解目标与常用选项在命令行、
  `config.json` 与 Python 接口中的对应，PETSc 二进制矩阵文件的转换，验收标准、完备性、问题类型、零空间与复厄密
  谱切片上的行为差异，以及 slepc4py 与 hsolve 的代码对照。
- `tools/bench/stress_rescue.py`：重新生成 P33 / P34 的 60 个残差修正压力输入（重根、2⁻²²–2⁻³² 的近位移间隔、
  2^±16 的尺度），并逐文件核对 P34 记录的 SHA-256。
- 扩展性测量工具（`tools/bench/`）：`thread_scaling.py` 可只在指定线程数上运行测例的默认配置
  （`--variant default@T`），并以同样核数上的 SLEPc 常规用法与逐例调优作对照，表中给出分解速率；
  `mpi_layouts.py` 增加单线程布局 `1x1` 与只替换某个布局配置的 `--set`；`gpu_e2e.py` 的阶段表把分解阶段与
  其余部分分开，可按固定间隔采样 nvidia-smi；`tools/gen` 增加测例预设 `yee-pec-box-3e5`、`yee-pec-box-5e5`、
  `yee-pec-box-1p5e6` 与 `syn-mem27-108`。

### 修复

- 最近 k 个目标在接近重特征值时的残差修正（路线图 1.1，合入 P34 原型的改进）：修正量先 B-正交地投影到已求出
  向量张成的子空间之外，每一步只在该对的后向误差下降时接受，至多三轮；未达标的选中对也触发收缩重跑，重跑改用
  修正后的选中对、只收缩其中达标的，未达标的计入缺数重算；窗口缺数远超 k 时先在收窄的窗口上重做该轮认证。
  P34 的 60 个压力输入全部通过（此前 28/60，失败时 hsolve 都报告了未成功），见 `results/stress-rescue.md`；数据根
  目录的 42 个测例全部通过独立评测；困难场景对比的 18 个场景结论不变，与此前版本在同一节点上交错测量的中位时间
  之比为 0.954–1.011（`results/showcase/recheck-1.1.md`）。事件日志新增 `certificate_window_tightened`、
  `rerun_deflation`，`rescue` 事件每轮一条。
- GitHub Release 的发布说明中，CHANGELOG 的相对链接改为指向该版本 tag 下的文件（此前在发布页上按
  `.../releases/tag/` 解析而失效）。

### 变更

- 版权人与作者署名由 GitHub 账号名 seuclkzsd 改为 Lin Zihan：`LICENSE`、`NOTICE`、源文件的 SPDX 头、
  `CITATION.cff`、README 中的 BibTeX、文档站页脚、`MAINTAINERS.md` 与 `GOVERNANCE.md`。仓库地址、容器镜像与
  `CODEOWNERS` 仍使用账号名。

## [1.0.0] - 2026-10-23

首个正式版本：在 0.9.0 的求解器之上整理为开源项目。

### 新增

- Apache-2.0 许可证（`LICENSE`）与 `NOTICE`；第三方组件的版权声明与许可证全文仍在 `THIRD_PARTY_NOTICES`。
- 治理文件：`CONTRIBUTING.md`、`CODE_OF_CONDUCT.md`（贡献者公约 2.1 中文版）、`SECURITY.md`（含数据处理声明与
  运行时接口和权限表）、`GOVERNANCE.md`、`MAINTAINERS.md`、`.github/CODEOWNERS`、Issue 表单（问题报告、功能建议、
  贡献电磁测试矩阵）与 PR 模板、`ROADMAP.md`、`CITATION.cff`、`.editorconfig`。
- 文档站（MkDocs Material，GitHub Pages）：快速开始、用户指南（命令行、Python 接口、配置与输出格式、结果解读与诊断）、
  算法原理、并行方案、评测与对比、设计文档、开发者指南、研发记录、路线图与本更新日志。
- SLEPc 对照基线的环境：发布的对比所用的精确包列表（`env/slepc-baseline-real.explicit.txt`、
  `env/slepc-baseline-complex.explicit.txt`）与在其它机器上求解同样版本的 `env/slepc-baseline.yml`。
- 特征向量子空间夹角的后验上界（Davis–Kahan sinΘ）：HEP/GHEP 的证书通过时，报告 `subspace` 与
  `pairs[].subspace_sin_bound` 给出每个返回特征对所在簇的上界（配置 `subspace_bound`、`--subspace-bound`，
  [FORMATS](docs/FORMATS.md) §2–3；实测松紧见 `results/subspace_bound.md`）。
- 数据保护模式 `--secure`（配置 `"secure": true`）：报告与事件日志不含文件路径，输入按形状、非零元数与 SHA-256
  记录，输出文件以 0600 权限创建；[FORMATS](docs/FORMATS.md) §5 列出读写的文件、启动的进程、读取的环境变量，
  不联网。
- 持续集成 `.github/workflows/ci.yml`：运行 `tools/dev/ci.sh`（`-Werror` 可移植构建、指令集检查、AVX-512 与模拟
  AVX2 两种 CPU 下的 ctest、pytest、示例演示与打包），本地可原样复跑。
- 发布流水线 `.github/workflows/release.yml`（`v*` tag）：容器镜像 `ghcr.io/seuclkzsd/hsolve`、可重定位的二进制包
  `hsolve-<版本>-linux-x86_64.tar.gz`（glibc ≥ 2.17，发布前在 CentOS 7、Debian 12、Ubuntu 24.04 的干净容器中检查）
  与 `SHA256SUMS`；`Dockerfile`、`tools/release/`。
- `examples/`：6 个带参考谱的示例（重特征值、σ 贴近特征值、低频零空间、50 GHz 方波导、复厄密 Bloch 胞元、区间
  切片），`scripts/demo.sh` 逐个求解并用独立评测器复核；`docs/INSTALL.md`：三种安装方式、自检与实测的资源需求。
- 困难场景对比：18 个场景、162 次运行，hsolve 与 SLEPc（常规用法与逐例调优）同条件对比，全部由独立评测器判定；
  物理场景页（谐振腔频率、方波导传播常数与解析解对照，模式场图）。原始记录在 `results/showcase/`，表格与图由
  `tools/showcase/` 生成。

### 变更

- 默认构建改为可移植的 x86-64 基线（SIMD 内核运行时按 CPUID 选择），实测与 `-march=native` 构建的时间之比为
  1.000（走通用路径的 5 个 10⁵ 阶算例的几何平均，`results/portable-vs-native/`）；`native` 预设改为可选。
- 结构识别快速路径（0.9.0 引入的可分离笛卡尔与 Bloch 周期 curl-curl 候选，`src/eigen/separable_*`）保留，但默认关闭；
  README 与文档引用的性能数字都不依赖它（可移植构建对比中测量时走了这条路径的 yee-pec-box-1e5 一行不计入引用的
  比值）。开启：配置 `"structure_candidates": "auto"` 或 `--structure-candidates auto`
  （[FORMATS](docs/FORMATS.md) §2），开启后最终残差与完备性证书照常执行。
- README 改写为面向用户的首页（中文，另有英文版 `README.en.md`）；仓库地址改为 <https://github.com/seuclkzsd/hsolve>。

### 修复

- 完备性证书：恰好落在目标窗口端点附近（窗口外）的特征对，只有在端点 ±2δ 处的惯性计数与端点计数一致时才计入，
  窗口外的真特征值不会再顶替窗口内漏掉的那个（[DESIGN](docs/DESIGN.md) §3.6-8b，[FORMATS](docs/FORMATS.md) §3）。
- 可移植构建下的 4 个测试失败（窗口端点上的特征对按惯性计数归属，平台相关的逐位参考与舍入假设）。

## [0.9.0] - 2026-10-16

P11–P29 的集成线（源码于 2026-10-22 入库）。

### 新增

- 两个 MUMPS 补丁：`mumps-5.8.2-pivot-extrema.patch` 先原子读取、只在需要时写入共享的主元极值（P13）；
  `mumps-5.8.2-local-scatter.patch` 在单个工作进程拥有全部主元行时并行整理本地右端向量（P14）。
- AVX-512 三角回代：八右端（P18）、单右端与双右端（P19）、3–16 行的转置回代（P20）。
- `hsolve-mpirun --interleave-leader`：可选地把 leader 的内存交错分配到其 CPU 所在的各 NUMA 节点（P18）。
- 结构识别候选：从实际矩阵验证可分离笛卡尔 curl-curl 结构（P25、P26）与 Bloch 周期 curl-curl 结构（P29）后直接构造
  候选向量，最终残差与精确完备性证书照常执行；`report.json` 新增 `candidate_source`。1.0.0 起默认关闭。
- 至少 32768 行的实数矩阵的双列 SpMM 直接路径（P27）。
- 原生 complex128 的 PETSc / SLEPc 对比基线（P28），复厄密测例因此可以与 SLEPc 直接对比。

### 变更

- nearest 的首次块运行按原问题的实际残差提前停止迭代；B 的正定性先试加权对角占优证明，成功时省去不完全
  Cholesky 证明或分解（P10）。
- 证书的精确计数复用主分析、计数后丢弃因子（P12）。
- 稠密工作区按大页边界并行初始化（P15）。

## [0.8.0] - 2026-10-15

### 新增

- GPU 卸载（P10，`src/gpu`）：运行时加载 CUDA runtime 与 cuBLAS，把 MUMPS 分解（含证书计数）中按主机流量模型判为划算的
  大 dgemm 以 FP64 卸载到一张 GPU。`hsolve --gpu off|auto|on` 或环境变量 `HS_GPU`，默认 `off`；没有 GPU 或 CUDA 库时
  自动走 CPU 路径并在报告中说明。构建不依赖 CUDA。`report.json` 新增 `gpu` 对象。
- 多进程模式 `hsolve-mpi` 与启动脚本 `hsolve-mpirun`（P10，`src/parallel`、`src/mpi`）：leader 占全部核运行与单进程相同
  的求解，每个 NUMA 节点一个 helper 进程，同时做 nearest 证书的两次计数、承担窗口目标的谱切片；只有一个 NUMA 节点时
  直接运行普通 `hsolve`。CMake 选项 `HSOLVE_WITH_MPI=AUTO`；`report.json` 新增 `parallel` 对象。

## [0.7.0] - 2026-10-14

### 新增

- 自研并行嵌套剖分成为三维问题的首选排序（P9）：图压缩、分隔子的流精修（带内最小顶点割）、大图的并发收缩与切分；
  排序代价模型按新剖分重新拟合。
- MUMPS 块参数与补丁 `patches/mumps-5.8.2-l0-blocking.patch`（P9）；仓库附带 MUMPS 5.8.2 官方源码包
  （`third_party/mumps/`，sha256 校验），默认构建由它编译打过补丁的 MUMPS 并按构建输入缓存。
  `HS_MUMPS=env` 改用环境中的 conda-forge MUMPS，运行时 `HS_MUMPS_BLOCKING=mumps` 恢复 MUMPS 自己的块参数。

### 变更

- `hsolve --version` 与 Python 的 `hsolve.build_info()` 写出所用的 MUMPS。
- 没有主机配置文件的机器上，资源看门狗绑定本机可用的全部 CPU。

## [0.6.0] - 2026-10-14

### 变更

- 证书的计数失败不再终止求解（P8）：一个计数来源失败时改用另一个，分析超出上限时重新分析；都不能计数时，nearest
  目标返回已收敛的对并标注「证书未完成」，窗口目标只放弃失败的切片。
- 一般 HPD 矩阵 B 的条件数与最小特征值由不完全 Cholesky + Gershgorin 严格证明，随机排除检验与单精度计数因此也适用于
  一般 B（只影响 `certificate = auto | randomized`，默认仍为 `exact`）。

## [0.5.0] - 2026-10-14

### 新增

- 内存预算默认 `auto`（P7）：由 cgroup、`HSOLVE_MEMORY_LIMIT_GB`、ulimit 与物理内存中最小的上限推出；分析后按实际
  常驻增量重新规划，内存失败改用外存分解重试。
- `factor_precision = auto`：只在双精度因子放不进内存而单精度放得进时使用单精度；单精度与 BLR 因子的每次作用都受检查，
  未达标时以双精度、同一主元顺序重解。`report.json` 新增 `memory` 与 `precision` 对象。

## [0.4.0] - 2026-10-14

### 新增

- 完备性检验方法 `certificate = exact | randomized | auto | off`（P5c）：随机排除检验给出严格的失败概率上界
  （默认不超过 1e-12），单精度计数带 10 倍余量并经双精度复核，`auto` 按实测代价选择。
- B 正定性的检验链：分析之前的廉价检验，以及不完全 Cholesky + Gershgorin 的严格证明。
- 自适应排序的代价模型（在 AMD、自研嵌套剖分、SCOTCH、METIS、PORD 中选择，确定性），`ordering = 10` 直接指定
  自研嵌套剖分。
- 块宽规则 `recommended_block_size` 与块正交化的单投影快路径。
- BLAS hook（`src/blas`）：MUMPS 回代中的窄 BLAS 调用改用 AVX-512 / AVX2 窄核或并行切分，其余转发 OpenBLAS；默认链入
  `hsolve`，`HS_BLAS_ROUTE=off` 关闭。

## [0.3.0] - 2026-10-12

### 新增

- 稀疏核的运行时分派（参考 / 可移植 / AVX-512）与融合的修正残差（P4）。
- 自研并行嵌套剖分（factor 层）；完备性检验构件 `src/verify`（随机排除检验、单精度计数规则、代价模型）。
- 一般 Krylov-Schur 的块模式；driver 默认使用块 Krylov，证书改用只计惯性的 `InertiaCounter`，新增第五个计时阶段
  `time_certificate_s`。
- SLEPc 调优器与公平对比工具（`tools/bench/tune_slepc.py`、`compare.py`）。

### 变更

- 百万阶 GHIEP 的后处理只保留 Schur 基、分块投影、精修前释放分解，降低峰值内存。

## [0.2.0] - 2026-10-11

### 新增

- 低内存的输入装配与不带散射映射的位移铅笔（P3）；确定性的正交化核（融合 CGS2、DGKS、块 CGS2）。
- 块 Krylov-Schur、LOBPCG 与 Jacobi-Davidson（`eigen_iterative.hpp`）。
- 谱切片的区间目标，惯性搜索的代数最小 / 最大目标，零模排除 `zero_filter_tol`，GHIEP 零簇的单边位移放置。
- 五个互斥阶段的计时；进程内 Python 接口（`hsolve.solve`，SciPy 稀疏矩阵进、NumPy 数组出）。
- 独立评测工具 `tools/eval`：由原矩阵与返回的向量重算残差、误差、子空间夹角与完备性。

## [0.1.0] - 2026-10-11

### 新增

- 项目骨架、公共接口与设计文档，资源看门狗 `tools/run/guard.py`（P0）。
- io、factor（MUMPS 对称不定 LDLᵀ 与惯性）、ops、eigen（厄密 Krylov-Schur 与一般 Krylov-Schur）模块与单元测试（P1）。
- 测例生成器：波导（Lee–Sun–Cendes 混合公式）、Yee 网格谐振腔、合成谱、SuiteSparse 下载。
- driver 与命令行 `hsolve`：σ 附近最近 k 个、B 正定时的 Sylvester 惯性证书与收缩重跑、`report.json`（P2）。

[未发布]: https://github.com/seuclkzsd/hsolve/compare/v1.2.0...HEAD
[1.2.0]: https://github.com/seuclkzsd/hsolve/releases/tag/v1.2.0
[1.1.0]: https://github.com/seuclkzsd/hsolve/releases/tag/v1.1.0
[1.0.0]: https://github.com/seuclkzsd/hsolve/releases/tag/v1.0.0
[0.9.0]: docs/guide/history.md
[0.8.0]: docs/guide/history.md
[0.7.0]: docs/guide/history.md
[0.6.0]: docs/guide/history.md
[0.5.0]: docs/guide/history.md
[0.4.0]: docs/guide/history.md
[0.3.0]: docs/guide/history.md
[0.2.0]: docs/guide/history.md
[0.1.0]: docs/guide/history.md
