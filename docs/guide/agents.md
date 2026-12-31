# 让 AI 智能体使用 hsolve

hsolve 带一个 MCP（Model Context Protocol）服务器，让 Claude Code 之类的智能体直接看矩阵、求解、读结果；不支持
MCP 的智能体可以用同样的命令行。它的首要要求是**不让智能体把没有证明的东西说成已证明**：每个答案的第一句写明
证明了什么，没有证明的情形（B 不定、证书关闭或未完成、退出码 1、罚项过大、所问的超出计数的窗口）各有固定的说法。

## 四个工具

| 工具 | 作用 | 会不会写文件 |
|---|---|---|
| `inspect_matrix` | 阶数、非零元、是否 Hermitian、是否只存一个三角、对角元的符号、数值的跨度（罚项）、特征值的范围、零空间的估计、B 是否像是正定、选目标的提示 | 不 |
| `solve` | 求解：`sigma` + `k`、`interval`（一端可以是 `null`，即不限）、`smallest`、`largest`，或 `frequency_ghz` + `length_unit`。选项与[命令行](cli.md)同名，另有时间与内存上限 | 写入一个新目录 |
| `explain_report` | 读一个已有的结果目录（也可以是命令行的）：对所问的目标证明了什么、没有证明什么、下一步试什么 | 不 |
| `check_certificate` | 用不含 hsolve 代码的程序检查导出的证书，并说明是哪个程序、它的结论说明什么 | 不 |

`solve` 的答案（节选）：

```json
{
 "answer": "Proved: the 9 listed values are the 9 eigenvalues nearest to 0 outside the zero band, counted with multiplicity. Each value is within 4.4e-14 of an eigenvalue.",
 "success": true,
 "completeness": "proved",
 "A": "/work/K.npz",
 "B": "/work/M.npz",
 "finished": "2026-12-30T10:15:07",
 "eigenvalues": [0.029788, 0.062453, "..."],
 "eigenvalue_errors": [4.4e-14, 4.4e-14, "..."],
 "remarks": ["Eigenvalues in the zero band (-7.4e-08, 7.4e-08) are not part of the answer: ... left out, because zero_filter_tol was set."],
 "window": [-0.139, 0.139],
 "folder": "/work/hsolve-runs/20261230-101500"
}
```

`completeness` 只有五个值：

| 值 | 含义 |
|---|---|
| `proved` | 列出的就是所问目标的全部，由计数证明 |
| `probable` | 同上，但随机检验有写明的失败概率，不超过 1e-6 |
| `conditional` | 同上，前提是 B 正定，而报告里没有它的证明（`verdict.b_bound`；1.2.0 的报告都没有） |
| `window_only` | 某个窗口内的个数有证明，但没有完整回答所问的目标 |
| `not_proved` | 可能有漏的 |

判断规则在 `python/hsolve/agent_report.py`：只有报告里每一项需要的事实都在，才给 `proved`；字段缺失、证书的备注不认识或报告
来自 1.2.0 以前的版本时一律降级。它比命令行的 `success` 更严，`success` 为真时也可能降级。

**目标与窗口。** 证书只对它计数的窗口有效。规则从报告求出「其中每个特征值都已列出」的区间，所问的目标不需要区间以外的
东西时才算已证明。命令行得到的结果，用 `explain_report` 时要写上，可以是任何一个：σ 附近的 5 个不能证明
「最小的 5 个」，而 [0.9, 1.3] 的结果能证明 [1.0, 1.1] 内有哪些。`solve` 的目录记录了目标，与它不同的目标被拒绝。
「最近的 k 个」最多只能超出这个区间一点点：数值的误差加上位移的舍入，与 σ 的大小无关。

**哪个矩阵。** 每个答案都写明 `A`、`B` 和求完的时间 `finished`。`solve` 在 `run.json` 里记下结果文件的 SHA-256 与矩阵文件的大小和
修改时间。结果文件不是那次求解写的（例如命令行又求了另一个矩阵，写进同一个目录），`explain_report` 就拒绝；矩阵文件后来改过或
不在了，答案和 `remarks` 会说明。命令行的结果目录不记录矩阵文件，`A` 是 `not recorded`，答案只对写下这份报告的那次求解成立。

**降级的情形：**

- 列出的数值的误差界超过其大小的 1e-4：只有个数是确定的，给 `window_only`；
- 窗口里还有没列出的特征值，而报告不能说明它不比列出的最后一个更近：可能近的量超过距离的千分之一（`smallest`、`largest`：
  它所在的一组不是误差之内的重特征值），或误差界超过 σ（或这个距离，取大的）的 1e-6，给 `not_proved`，`next` 写明把它也列出来的 k；
- 最大特征值超过 σ 与这个距离的 1e11 倍（罚项）时的「最近 k 个」：1.2.0 在这个范围里可能把第 k 近与稍远的一个弄反而
  报告成功，所以这些工具一律给 `not_proved`；hsolve 自己的判定看 `report.json` 的 `verdict`；
- 文件里的矩阵与它的 Hermitian 部分相对相差 1e-10 以上（`hermitian_tol` 被调大）：解的是另一个矩阵，给 `not_proved`；
- 随机检验的失败概率超过 1e-6：给 `not_proved`；
- B 不是单位阵，而报告里没有 B 的已证明下界（1.2.0 的报告）：给 `conditional`。

**只作说明的情形**（写在 `remarks` 里）：去掉了零带、取了 Hermitian 部分、只存一个三角、区间被放宽、k 切断了一组重特征值、
σ 另一侧可能有同样近的特征值、某些数值是零（零模）或不到 4 位有效数字。没列出的特征值可能稍近（不到距离的千分之一）时仍给 `proved`，但答案的
第一句写明「差别小于多少的距离视为相等」，这个数也在 `ties_within`；只有不到距离的 1e-9（或几倍误差）时才不写。每个数值的误差界在 `eigenvalue_errors`；λmin(B) 只有估计时，
这一项叫 `eigenvalue_errors_estimate`。

**一端不限的区间。** 求解器没有这种目标，`solve` 用 `smallest`（或 `largest`）从 16 个起逐步增加个数，直到有一个越过另一端
或全部求完，结果由最后一次的计数证明。每次尝试记在 `run.json` 的 `attempts` 里，时间上限对全部尝试一起算。

## 安装

服务器只用 Python 标准库（3.9 以上）。`inspect_matrix` 与 `check_certificate` 另需 NumPy 与 SciPy。求解器只能在 Linux 上运行，
服务器要与它在同一台机器上。

先试一次命令行，确认能用（`HSOLVE_HOME` 是解开的二进制包）：

```bash
python3 $HSOLVE_HOME/python/hsolve/mcp_server.py --root ~/work call inspect_matrix '{"A": "A.npz"}'
python3 $HSOLVE_HOME/python/hsolve/mcp_server.py --root ~/work call solve '{"A": "A.npz", "sigma": 0.5, "k": 10}'
```

也可以写成 `python -m hsolve.mcp_server`，这时要设 `PYTHONPATH`，并用与扩展模块相同版本的 Python（见[Python 接口](../PYTHON.md)）；
从源码构建时 `PYTHONPATH=build/release/python`。求解器依次在 `$HSOLVE`、包或构建目录、`PATH` 中找。

### 智能体与 hsolve 在同一台机器

Claude Code：

```bash
claude mcp add --transport stdio hsolve -- python3 $HSOLVE_HOME/python/hsolve/mcp_server.py --root ~/work
```

其它客户端大多用这样的配置：

```json
{
  "mcpServers": {
    "hsolve": {
      "command": "python3",
      "args": ["/opt/hsolve/python/hsolve/mcp_server.py", "--root", "/home/me/work"]
    }
  }
}
```

### 智能体在自己的电脑上，hsolve 在服务器上

协议走标准输入输出，所以可以直接经过 ssh，不需要开端口：

```json
{
  "mcpServers": {
    "hsolve": {
      "command": "ssh",
      "args": ["-T", "-o", "BatchMode=yes", "my-server",
               "exec python3 /opt/hsolve/python/hsolve/mcp_server.py --root /home/me/work --threads 16 --memory-gb 64"]
    }
  }
}
```

- 登录不能要求输入密码（用密钥），服务器的 shell 启动文件不能在标准输出上打印文字：它们会混进协议。
- 矩阵与结果都在服务器上，工具只传文件名。先把矩阵拷到 `--root` 目录里。
- 连接断开时服务器立即结束正在运行的求解。
- 求解要排队的集群：不要把服务器放在登录节点上；在作业里用命令行的形式 `... call solve '{...}'`。

### 技能文件

`skills/hsolve/SKILL.md` 告诉智能体何时用 hsolve、怎样选目标、每种答案允许说什么。Claude Code 从
`~/.claude/skills/hsolve/SKILL.md`（个人）或项目的 `.claude/skills/hsolve/SKILL.md` 读取：

```bash
mkdir -p ~/.claude/skills && cp -r $HSOLVE_HOME/skills/hsolve ~/.claude/skills/
```

没有技能机制的智能体，把这个文件的内容放进它的系统提示或项目说明即可。

## 服务器的选项

| 选项 | 含义 |
|---|---|
| `--root DIR` | 允许读写的目录，可以写多个；作服务器时必须给。`call` 不给时用当前目录 |
| `--jobs N` | 同时求解的个数，默认 1，其余排队 |
| `--threads N` | 一次求解最多用的线程数 |
| `--memory-gb G` | 一次求解的内存上限（GiB）。`inspect_matrix` 与 `check_certificate` 要读入整个矩阵，不受它限制；要硬性上限用容器或 `ulimit` |
| `--max-seconds S` | 一次调用可以要求的最长时间（默认 86400）；`solve` 不写 `time_limit_s` 时为 600 秒 |

| 环境变量 | 含义 |
|---|---|
| `HSOLVE` | 求解器程序的路径 |
| `HSOLVE_HSCHECK` | 更强的证书检验程序 `hscheck` 的路径（目前没有公开；可以按 [FORMATS](../FORMATS.md) §6 的格式另写一个）；没有时 `check_certificate` 用 `tools/eval/check_claim.py`，它只能发现损坏的文件，不是证明 |

命令行形式 `call TOOL '{json}'` 的退出码：0 有答案（答案可能是「没有证明」），1 没有达到目标或检查未通过，2 没有结果。
参数写 `-` 时从标准输入读。`mcp_server.py tools` 列出全部工具与参数。

## 文件与进程

- 文件名含控制字符（例如换行）的一律拒绝。
- 路径先解析（包括 `..` 与符号链接）再检查，不在 `--root` 之内的一律拒绝。这防止智能体读写别处的文件，但不能防住
  同时在改动这些目录的恶意程序；需要隔离时请用容器或专门的用户。
- 每次求解写入一个新目录（默认 `<第一个 root>/hsolve-runs/<时间>`），不覆盖已有文件；一个目录只能由一次求解占用，
  同时用同一个 `out` 的第二个调用被拒绝，放在另一次求解的目录之内的 `out` 也被拒绝。目录里除了
  [结果文件](../FORMATS.md#3-求解结果目录hsolve---out-dirscipy-基线同格式)，还有 `run.json`（所问的目标、命令、怎样结束、属于它的文件）、
  `config.json`、`events.jsonl` 与 `solver.txt`（求解器的输出）。旧目录不会自动删除。
- 求解器在单独的进程里运行：崩溃、超时、取消都不影响服务器；服务器结束时求解器也结束。
- 矩阵的内容不经过协议，但文件名、特征值与报错信息会到达智能体，也就会到达它背后的模型服务。

## 协议

支持 MCP 2026-07-28（每个请求自带版本）、2025-11-25 与 2025-06-18（`initialize` 握手），传输方式为 stdio。支持取消与进度通知。
没有使用官方 SDK：它会带来十几个依赖包，而这里只需要其中很小一部分。

客户端可能给工具调用设时间上限；长时间的求解请把它调大（Claude Code 是环境变量 `MCP_TOOL_TIMEOUT` 或服务器配置中的 `timeout`，毫秒）。
`solve` 每 5 秒发一次进度通知（客户端要求时）。

## 比较有与没有 hsolve 的智能体

`tools/eval/agent/` 有 23 个问题、精确的参考答案与自动评判，说明见该目录的 `README.md`。
