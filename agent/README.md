# 轻量单 Agent 框架

## 设计目标

`lightweight_agent.py` 是面向 OpenAI-compatible Chat Completions API 的单 Agent 循环。它不把
赛题流程写死在 Python 中，而是从 YAML 读取目标和参考文档，由模型根据工具返回的真实证据决定
下一步。

主要能力：

- 每轮都发送完整且一致的工具 schema；
- 读文件/PDF、列目录、`rg` 搜索、网页搜索与网页/PDF 抓取；
- 写文件、精确替换、前台 Bash；
- 后台实验启动、状态读取、日志尾部和终止；
- `nvidia-smi` GPU 查询；
- Task-2 `result.csv` 和最小提交 ZIP 验证；
- `events.jsonl` 完整记录 API/工具事件，`state.json` 支持断点恢复；
- 上下文过长时做确定性摘要，同时保留原始 JSONL 证据；
- 通过 `finish` 显式声明成功或阻塞，并验证成功产物确实存在。

旧的 `run_preliminary_research_agent.py` 保留为历史最小审计原型，新任务使用本框架。

赛题 2 的首要知识入口是 `docs/agent_context_task2.md`。它将官方要求、当前最高分基线、已经
确认的 7K7O/JH2 事实、最新候选、可执行脚本顺序和完成条件放在一个文件中；
`docs/official_task2_requirements.md` 单独保存官方约束，避免研究笔记中的推断被误当成规则。

## 启动代理日志服务

按照比赛提供的代理启动日志服务，例如：

```bash
python task_log_sample/openai-log/proxy.py \
  --port 8080 \
  --target https://api.deepseek.com \
  --log-dir ./logs
```

加载密钥时不要打印 `.env`：

```bash
set -a
source .env
set +a
```

## 配置检查

不访问 API，只验证 YAML、路径和工具清单：

```bash
.venv/bin/python agent/lightweight_agent.py \
  --task agent/task2.yaml \
  --repository . \
  --workspace runs/agent_task2_v1 \
  --check
```

## 正式运行

```bash
.venv/bin/python agent/lightweight_agent.py \
  --task agent/task2.yaml \
  --repository . \
  --workspace runs/agent_task2_v1 \
  --url http://127.0.0.1:8080/v1/chat/completions
```

首次接入新的模型或代理地址时，可先运行只读 smoke：

```bash
.venv/bin/python agent/lightweight_agent.py \
  --task agent/smoke.yaml \
  --repository . \
  --workspace runs/agent_smoke_v1 \
  --url http://127.0.0.1:8080/v1/chat/completions
```

中断后继续：

```bash
.venv/bin/python agent/lightweight_agent.py \
  --task agent/task2.yaml \
  --repository . \
  --workspace runs/agent_task2_v1 \
  --url http://127.0.0.1:8080/v1/chat/completions \
  --resume
```

## 运行目录

```text
runs/agent_task2_v1/
├── events.jsonl           # API、工具调用、工具输出和错误的追加日志
├── state.json             # 可恢复的当前消息与轮次
├── task_snapshot.yaml     # 本轮不可漂移的任务配置快照
└── jobs/
    └── <job-id>/
        ├── job.json       # 命令、PID、工作目录和启动时间
        ├── runner.sh      # Agent 生成命令的实际执行载体
        ├── job.log        # stdout/stderr
        └── exit_code      # 终态退出码
```

`start_job` 生成的 `runner.sh` 来自 Agent 当轮提出的命令，不是固定科学 pipeline。框架只负责
执行前的路径、工作目录和危险命令预检，以及执行后的 PID、日志和退出码持久化。

## 安全边界

- 写文件工具只能访问仓库或本轮 workspace；
- 任务 YAML 可以声明额外的只读资料根目录；赛题 2 只开放 `../competition` 和 `../datasets`；
- Bash 工作目录必须位于上述范围；
- 明确拒绝 `rm -rf`、`git reset --hard`、`git clean -f`、`sudo`、`mkfs` 等破坏性命令；
- 长实验应使用 `start_job`，避免一次 API 工具调用无限阻塞；
- `stop_job` 只能按本框架记录的 job id 终止对应进程组；
- API key 只从环境变量读取，不写入 state 或 events。
- Bash/后台作业默认移除名称含 key/token/secret/password/credential 的环境变量；

这里的命令预检是降低误操作风险，不是操作系统级沙箱。Agent 仍以启动它的用户权限执行 Bash；
在不可信模型或共享生产主机上，应额外使用容器、低权限账户或系统沙箱。
