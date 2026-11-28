# tools/ — 运行期安全工具

## mem_guard.ps1 — 内存/时间看门狗（§7.6 强制）

```powershell
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research\unconditional\w7\_foo.py -MaxMB 2048 -TimeoutSec 280
```

- 轮询 python 进程 `WorkingSet64`（200 ms）
- 超 `-MaxMB` ⇒ 强杀，verdict=`MEMORY-KILL`，exit 9
- 超 `-TimeoutSec` ⇒ 强杀，verdict=`TIMEOUT-KILL`，exit 9
- 打印 `peak / limit / elapsed / verdict`

## python_path.txt

`py -3.12 -c "import sys; print(sys.executable)"` 的输出。
**必须用直连 `python.exe`**，不能用 `py` 启动器（否则读到的内存是启动器的，恒为 0）。
