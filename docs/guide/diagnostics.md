# 结果解读与诊断

每次求解都写出 `report.json`；用 `--log FILE` 还会得到逐事件的 JSON-lines 日志。这一页说明先看什么、证书的各种
状态是什么意思、遇到常见现象时怎么处置。字段的完整定义见[配置与输出格式 §3](../FORMATS.md#3-求解结果目录hsolve---out-dirscipy-基线同格式)。

## 先看三件事

1. **退出码或 `success`**：0 / `true` 表示每个特征对都合格，且（B 正定时）证明了所求的都已返回；确切含义见
   [`passed` 与 `success` 说明什么](../VERDICT.md)。1 / `false` 表示求解完成，但有未达标或不能证明之处，结果文件照常写出；
   `warnings` 中以 `no success:` 开头的一条写明理由（下文「`success = false` 的理由」）。2 表示错误，见标准错误中的错误码。
2. **`certificate`**：结果是否被证明完整，以及用什么方法证明（下一节）。
3. **`pairs[].backward_error`**：每个特征对的后向误差 η，`accepted` 表示是否达标。

```bash
python - <<'EOF'
import json
r = json.load(open("out/report.json"))
c = r["certificate"]
print("success:", r["success"], " problem:", r["problem"], " n =", r["n"])
print("max backward error:", max(p["backward_error"] for p in r["pairs"]))
print("certificate:", c["method"], "passed" if c["passed"] else "NOT passed",
      "rigorous" if c["rigorous"] else "", "P(fail) <=", c["failure_probability"])
print(c["statement"])
for w in r["warnings"]:
    print("warning:", w)
EOF
```

## 证书的各种状态

| `method` | `passed` | 含义 | 该怎么做 |
|---|---|---|---|
| `exact` | true | 双精度 Sylvester 计数与找到的个数相符，每个值与每个计数的误差都已计入：窗口内的特征值**一个不漏**（`failure_probability` = 0） | 无 |
| `exact_single` | true | 单精度计数在单精度 LDLᵀ 后向误差界的假定下证明完整（规则带 10 倍余量；计数与 σ 处的精确计数矛盾时先以双精度复核） | 无；需要只依赖双精度假定的证明时用 `--certificate exact` |
| `randomized` | true | 随机排除检验通过：漏掉声称半径内特征值的概率不超过 `failure_probability`（默认 ≤ 1e-12） | 无；需要确定性证明时用 `--certificate exact` |
| `none` | false | 未做检验：B 不定（GHIEP，Sylvester 惯性不能计数，`note` 写明「证书不可用」），或配置关闭了证书 | GHIEP 无法认证；关闭时 `success` 只代表残差达标 |
| 任意 | false，`note` 以 `not completed` 开头 | 证书的计数分解失败（通常是内存不足），已收敛的对照常返回但**未经认证**，`success = false` | 提高 `--memory-budget-gb`，或改用 `--certificate auto`；`statement` 写明原因 |
| `exact` | false | 不能证明窗口内没有遗漏，补做之后仍不能 | 看下一节的理由 |

## `success = false` 的理由

`verdict.reasons` 列出代码，`warnings` 中以 `no success:` 开头的一条给出同样的话。求解器在给出它们之前已经补做过（再计数、修正、补找，
`docs/VERDICT.md`）。结果不一定是错的，只是没有证明。

| 理由 | 含义 | 该怎么做 |
|---|---|---|
| `ACC` | 有值的误差界超过 `value_tol` × 它的大小（与零分不开的值：超过 `verdict.zero_unit`，见[含义](../VERDICT.md#与零分不开的值)） | 看 `pairs[].value_error`；够用时放宽 `value_tol`，否则缩小罚项或悬殊的系数；A 有零模而元素只写了 10 到 14 位数字时，写成 17 位，或用零旁边的 σ 求最近的 k 个 |
| `TIE`、`COUNT`、`PLACE` | 第 k 个与下一个特征值分不开，或舍入可能改变了那里的计数 | 换一个 k，使它不落在密集的簇中；interval 的端点移到谱隙里 |
| `CLUSTER`、`NUMBER` | 计数表明还有特征值没有找到 | 加大 k 或 `max_restarts`；σ 移开重特征值；缺的个数见事件 `verdict` 的 `missing` |
| `SHORT`、`NOCOUNT` | 计数没有覆盖到所求的范围，或没有做成 | 多为内存不足：提高 `--memory-budget-gb` |
| `BAND` | 零带比所求的宽而够得到答案 | 加大 `zero_filter_tol`，或关闭它（< 0） |
| `WEIGHT`、`BSIGN` | B 的下界不能证明；看不出 B 正定还是不定 | B 几乎奇异：改善网格、单位；确知正定时写 `"problem": "generalized_definite"`，`BSIGN` 即不再出现 |
| `RESIDUAL`、`ORTH`、`DEPENDENT` | 有对的后向误差超过 `tol`；向量不能正交归一到 1e-8 | 放宽 `tol`；B 很病态时同上 |
| `EXCESS`、`NAN` | 找到的对多于数出的特征值；有非有限数 | 请按 Bug 模板报告 |
| `LEFTOUT`、`EXTRA` | 有值离区间的端点太近，不能确定在哪一侧 | 移动端点 |

区间与两端目标的证书由每一片的计数组成，`slices[]` 中逐片列出窗口、位移、要求数 `count_inertia`、找到数
`count_found` 与是否通过。

## 时间花在哪里

报告中五个互斥阶段的时间之和等于 `time_total_s`（只计求解，不含读矩阵与写结果）：

| 字段 | 内容 | 偏大时 |
|---|---|---|
| `time_setup_s` | 输入检查、范数估计、问题类型判定、规划 | 罕见；看 `warnings` |
| `time_factor_s` | 全部符号分析（含排序）与数值分解 | 三维大问题的常态；对比 `factor_stats` 中的排序与 flops，多核与多 socket 会有帮助 |
| `time_iterate_s` | Krylov 迭代：回代、正交化、重启 | 需求 k 很大、谱很密；尝试更合适的 σ 或区间目标 |
| `time_verify_s` | Rayleigh–Ritz、残差、修正、选择 | 有特征对需要残差修正；看 `pairs` |
| `time_certificate_s` | 完备性检验（计数分解或随机检验） | 约为一到两次分解的时间；`--certificate auto` 会在能认证的方法中选最便宜的 |

`peak_rss_bytes` 是峰值常驻内存；`memory` 对象记录本次的内存预算及其来源，`factor_options.out_of_core` 表示因子
是否放在外存。

## 常见现象与处置

| 现象 | 原因 | 处置 |
|---|---|---|
| 返回一串接近 0 的特征值 | 非物理零模：curl-curl 离散的梯度零空间、低频击穿 | `--zero-filter-tol 1e-8`（按需调整）由惯性计数切掉零带；波导（GHIEP）的节点零空间自动排除，不需要设置 |
| `success = true`，而 `verdict.zero_values` 比预料的零模多 | 多出来的值与零分不开，数字不可靠：谱的尺度比它们大 1e12 倍以上，例如多数单元在一层极薄的网格里，或有几个极硬的连接 | 看 `pairs[].value_error`；缩小系数或网格尺寸的悬殊（[含义](../VERDICT.md)） |
| σ 恰好落在谐振频率上 | K(σ) 奇异 | 自动处理：σ 微扰一次；σ 落在密集簇中时在原位分解。`warnings` 中有记录 |
| 罚项达到 \|σ\| 的约 1e14 倍，用 nearest 求解 | 罚项本身的舍入与特征值到 σ 的距离相当：求解器要多做几次分解才能证明第 k 近的是哪一个，有时不能证明（`TIE`、`ACC`） | 直接消去被约束的自由度，或减小罚项 |
| 区间内特征值很多、内存紧张 | 输出 n × m 与工作集 | 谱切片自动分片；`--slice-size` 可以压低每片个数 |
| 错误 `out_of_memory_budget` | 预测的分解内存超过预算（尚未分配） | 提高 `--memory-budget-gb`，或 `--precision auto`；报错信息给出估计值 |
| 错误 `not_hermitian` | 矩阵不厄密（例如复对称的 PML） | 检查装配；hsolve 不求解非厄密问题（见[路线图](../../ROADMAP.md)的「不做什么」） |
| 错误 `unsupported` | B 不定时请求了区间或两端目标 | 改用若干个 σ 的「最近 k 个」目标 |
| B 正定，却按 B 不定求解（报告的 `problem` 为 `generalized_indefinite`，没有证书），`success = false`，理由 `BSIGN` | B 按对角缩放后的条件数超过约 1e10 时，舍入误差之内看不出它是否正定 | 在配置中写 `"problem": "generalized_definite"`（B 的下界仍须证明，否则理由为 `WEIGHT`）；或改善网格、单位，使 B 不那么病态 |
| 设了 `zero_filter_tol = 0`，告警说零带被放宽 | A 奇异，零带放宽到约 ±1e-11·scale；谱中有极大特征值时，里面可能有很小而非零的特征值 | 看告警中的个数；需要它们时关闭零带（< 0），或缩小极大的特征值（[FORMATS](../FORMATS.md) §2） |
| σ 恰在重特征值上，求解比 σ 稍偏时慢 | 在那里分解只分得出这几个副本，其余的对要由收缩重跑补上：k 多于重数时算子作用约为 2–4 倍，分解多约 4 次 | 把 σ 移开与邻近特征值间距的百分之几 |
| 证书多次收缩重跑、迭代时间长 | 目标窗口边缘有重特征值或密集簇 | 正常现象：证书正在补齐副本；`slices[].reruns` 与日志的 `certificate` 事件记录了每一轮 |

## 事件日志

`--log events.jsonl` 每行一个 JSON 对象：事件名、自开始以来的秒数 `t`、当时与峰值的常驻内存（`rss_mb`、`peak_rss_mb`）及事件自己的字段。定位问题时常看的事件：

| 事件 | 内容 |
|---|---|
| `problem`、`b_inertia`、`b_proof` | 问题类型、B 的正定性如何判定；`problem` 另记诊断各步的耗时（`input_s`、`norm_a_s`、`norm_b_s`） |
| `ordering`、`analysis`、`factorization` | 排序决策、符号分析与每次数值分解的统计 |
| `memory_plan`、`memory_replan`、`precision_choice` | 内存规划与精度选择 |
| `krylov_schur`、`lanczos`、`block_size_fit` | 每次 Krylov 运行的块宽、重启与收敛 |
| `certificate_choice`、`certificate`、`count`、`randomized_check` | 证书方法的选择、每一轮的计数与结论；`certificate` 的 `not_counted` 是没有计数的一端（那一端之外没有特征值），`counted_before` 表示沿用上一轮的计数，`nu_shift` 是 σ 处的分解给出的 σ 以下特征值个数（−1：没有） |
| `certificate_window_tightened`、`rerun_deflation` | 窗口缺数远超 k 时收窄窗口重做该轮；收缩重跑所用的基（列数、选中的对数、其中达标而被收缩的对数） |
| `slicing_model`、`slice`、`slices` | 谱切片的规划与每一片 |
| `null_space_probe`、`edge_run`、`radius_search`、`count_inferred` | 零带旁的 nearest：σ 近旁有无零空间的试探、零带边界处的短运行、窗口半径的搜索（首个半径、计数的半径个数、窗口内的个数）、由两侧相等的计数推得的计数 |
| `cluster_check`、`cluster_split`、`cluster_part_failed` | smallest / largest 的第 k 个特征值落在一簇内：求得的特征值的散布与分解的分辨率（`width` 以内算相等）、簇内切点的搜索（计数次数、切点）、切出的片失败而改为整簇求解 |
| `purify`、`pairs_inside`、`interval_by_scale` | 端点附近的对：以一次算子作用消去沿极大特征值方向的分量（前后与所需精度之比）、残差是否证实各对在窗口内、窄区间按谱的尺度重解 |
| `orthonormalize`、`nearest_by_windows`、`zero_band_widened` | 找到的向量重新正交化（之前与之后的损失、去掉的重复向量数）、nearest 的对什么也不能证明时按窗口再解一次、放宽的零带滤掉的特征值中有几个与零分不开 |
| `count_check`、`count_check_failed` | 舍入可能改变的端点计数的核对：改正前后的计数、有无定论、离奇异矩阵的距离是舍入误差的多少倍（`margin`）、镶边的列数；核对没有做成的原因 |
| `verdict` | 对结果的判定：状态、理由、窗口、零带、误差 |
| `settle`、`settle_polish`、`find_missing`、`bordered_count` | 判定拒绝之后补做的每一步：为什么、做了什么、有没有改变、累计多做的分解；修正前后的误差；补找到的对数；紧靠特征值处的计数 |
| `rescue`、`singular_shift`、`zero_cluster` | 残差修正（每轮一条：修正的对数、接受与拒绝的步数、本轮前后的最大后向误差）、奇异位移与零簇处理 |

## 独立复核

hsolve 的结论可以不依赖求解器自己的报告来复核。最简单的是用 SciPy 重算残差：

```python
import numpy as np, scipy.sparse as sp
A = sp.load_npz("A.npz"); B = sp.load_npz("B.npz")
lam = np.load("out/eigenvalues.npy"); X = np.load("out/eigenvectors.npy")
R = A @ X - (B @ X) * lam
print(np.linalg.norm(R, axis=0) / (np.abs(lam) * np.linalg.norm(B @ X, axis=0)))   # 相对残差
```

仓库中的独立评测器 `tools/eval` 做得更完整：由原矩阵与返回的向量重算后向误差、特征值误差、与参考解的子空间
夹角，并按参考谱判断有没有漏解或虚报成功，见[评测方法](evaluation.md)。
