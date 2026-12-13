# 残差修正压力输入的重测（1.1）

路线图 2026Q4 的 1.1 一项要求合入 P34 原型的残差修正改进，衡量标准之一是「P34 的 60 个压力输入全部通过」。本记录
给出合入后的结果：**60/60 通过**；合入前的 `main` 在同样的输入、同样的条件下通过 28/60。

## 输入

60 个输入由 `tools/bench/stress_rescue.py prepare` 重新生成：生成逻辑逐行取自 P33 / P34 的原型脚本
（`results/p33_prototype/accepted_contracts.py`，`results/p34_prototype/prepare_{holdouts,fresh,validation}.py`），
`verify` 把每个文件与 P34 记录的 SHA-256（`results/p34_measurements.json` 的 `input_hashes`）比对：330/330 个文件
（矩阵、参考谱、目标配置与元数据）逐字节一致，所以这里测的就是 P34 的那 60 个输入。

| 组 | 个数 | 来源 | 内容 |
|---|---:|---|---|
| original | 4 | P33 | n = 4096，8 个精确的复 2 × 2 块（二重特征值相距 2⁻²⁸），HEP / GHEP，尺度 2^±12 |
| holdout | 16 | P34 | n = 2048–6144，4–16 对，相距 2⁻²⁶ / 2⁻³⁰，精确块或随机耦合，实 / 复，HEP / GHEP，2^±12 |
| fresh | 32 | P34 | n = 8192–16384，3–24 对，相距 2⁻²² / 2⁻³²，2^±16 |
| validation | 8 | P34（候选定型之后生成） | 随机耦合，n = 3072–9216，5–25 对，位移 0.15 / −0.2，k = 重数 + 6 |

## 条件

- 节点 gpu02，2026-12-13；构建 `tools/dev/ci.sh build`（release 预设，可移植 x86-64，`-Werror`）。
- 对照：`main` 7ef6562（1.0.0 之后只有文档、工具与诊断计时的改动，残差修正与 1.0.0 相同）与本分支 0b89ddb。
  分支随后变基到 `main` 3a0cd30（其间 `main` 只更新了文档工具链的锁定版本），测量时的 381cb09 / 0b89ddb 即变基后的
  6ae3a88 / a4f9cf9，源码相同；`showcase/recheck-1.1*` 与 `regress-*` 的原始记录中的提交号也是变基前的。
- `tools/bench/compare.py --solvers hsolve --reps 1 --timeout 120`，构建/测试道（核 8–15、12 GiB、非独占），默认配置
  （证书 exact），每个结果由 `tools/eval` 独立判定：后向误差（保守的 2-范数估计）与对照完整参考谱的完备性。
- 构建/测试道上的时间只作诊断，不作速度结论（[研发记录](../docs/guide/history.md)的约定）。速度的结论见
  [困难场景的 A/B 重测](showcase/recheck-1.1.md)。

## 结果

| 组 | `main` | 1.1 |
|---|---:|---:|
| original | 0/4 | **4/4** |
| holdout | 7/16 | **16/16** |
| fresh | 20/32 | **32/32** |
| validation | 1/8 | **8/8** |
| 合计 | 28/60 | **60/60** |

- 1.1 的 60 次运行中最大的后向误差 9.98e-11（容差 1e-10），最长的一次 3.7 s，全部在 P34 后期使用的 30 s 时限之内。
- `main` 的 32 次失败都不是超时，也都不是静默错误：hsolve 自己报告未成功（`success = false`，退出码 1），评测判定
  返回的对数不足（31 次）或有对的后向误差超过容差。例如 holdout-00（n = 2048，实 HEP，k = 8）只返回 4 个对，4 个都
  超过容差。P34 对 0.9.0 记录的是 27/60；`main` 多通过的一个是 fresh-13，见下。（`stress-rescue-base.json` 的
  `errors` 字段里 guard 摘要的截断路径前缀已换成 `.../`。）
- fresh-13（n = 12288，复 HEP，k = 11）两者都通过，但 `main` 用了 113 s，接近 120 s 的时限：认证窗口框进了上千个
  不需要的特征值，追加求解按此申请 Ritz 对。1.1 先在收窄的窗口上重数，再只补算未达标的对，用 1.59 s
  （分解 8 次、回代 720 个右端，与 P34 对其候选的记录相同；`main` 为 6 次、2472 个）。
- 两者都通过的 28 个输入上，1.1 与 `main` 的求解时间之比中位数 0.98；比值最大的是 fresh-12（n = 12288，复 HEP）：
  分解次数相同（6 次），回代 348 → 510 个右端，0.71 → 0.92 s。

## 标准测例与困难场景

按 [GOVERNANCE.md](../GOVERNANCE.md#决策规则) 对证书与正确性改动的要求，另做了两项回归：

- **数据根目录的全部 42 个测例**（gpu02 测量槽，16 核、32 GiB，默认配置，各 1 次）：`tools/eval/sweep.py` 的独立评测
  1.1 为 42 pass / 0 fail，`main` 同为 42 pass / 0 fail；两者都没有自称成功而评测不通过的运行。求解时间之比中位数
  1.00（单次运行，只作诊断）。汇总：[`eval_regress-1.1.md`](eval_regress-1.1.md)、[`eval_regress-main.md`](eval_regress-main.md)，
  逐次记录 [`regress-1.1.json`](regress-1.1.json) / [`regress-main.json`](regress-main.json)（`tools/bench/compare.py --keep-vectors`）。
- **困难场景对比的 18 个场景**（gpu01 测量槽，与 `main` 按 A B B A A B 交错各 3 次）：1.1 每次都通过评测（54/54），
  证书结论全部不变，中位时间之比 0.954–1.011（中位 1.000），没有慢 5% 以上的场景，最大后向误差 7.4e-11：
  [`showcase/recheck-1.1.md`](showcase/recheck-1.1.md)。

## 与 P34 候选的差别

合入的版本以 P34 的 accepted 候选（`results/p34_candidate.patch`）为基础，去掉了实验日志与编译开关，并按代码
审阅改了两处补算规则（设计文档 §3.6-8「轮次」）：

- 候选在补算前把**全部**后向误差高于 tol 的对移出收缩基，其中包括没有选中、η 在 (tol, 10·tol] 之间的对；它们
  已计入窗口的找到数，又不在缺数里，重跑可能把名额花在重算它们上。合入的版本只把未达标的**选中**对移出，
  未选中的已收敛对照旧收缩（η ≤ 10·tol，与随机检验相同）。
- 移出的未达标选中对计入缺数：缺数 = max(窗口缺数 + 未达标的选中对数, k − 达标数)，候选为
  max(窗口缺数, k − 达标数)。
- 收窄窗口只看窗口缺数；重做的一轮不再留下「deflated rerun」的告警。

候选版（本分支 381cb09）在同样的条件下也是 60/60；两版分解次数不同的 6 个输入里，合入的版本 4 个更少、2 个
多一次（validation-00，n = 3072：0.06 → 0.06 s；validation-02，n = 9216：0.20 → 0.22 s）。fresh-12 上候选多一次收缩重跑（分解 9 次、1.19 s），
合入的版本没有。

原始数据：[`stress-rescue-base.json`](stress-rescue-base.json) / [`.md`](stress-rescue-base.md)（`main`）与
[`stress-rescue-new.json`](stress-rescue-new.json) / [`.md`](stress-rescue-new.md)（1.1），由 `tools/bench/compare.py` 写出。

## 复现

```bash
python tools/bench/stress_rescue.py prepare --root DIR
python tools/bench/stress_rescue.py verify --root DIR        # 330/330 files match the P34 record
python3 tools/run/guard.py --cores 8-15 --mem-gb 12 --timeout 9000 -- \
    python3 tools/bench/compare.py --root DIR --solvers hsolve --reps 1 --timeout 120 --cores 8-15 --mem-gb 12 \
        --tag stress-rescue-new --out-dir OUT $(python tools/bench/stress_rescue.py list --root DIR)
```

回归测试 `tests/py/test_stress_rescue.py` 在每次测试中重新生成 holdout-00 并求解，要求返回全部 8 个对且都达标
（`main` 上这项测试失败：只找到 4 个对）。
