# qcat: decoder study for the qutrit-catalysed factory

Unpacked at C:\qcat by start_worker.bat. root/ mirrors the cloud layout (home/claude/work/protosim, the pass
simulator and its decoders, and tmp/claude-0/scratch, the production drivers), with every absolute path rewritten
to C:/qcat/root by install.py. win/protosim.exe is the engine built for Windows (static, AVX2).
worker.py runs the job files that appear in jobs/queue on 15 threads and writes logs to jobs/logs.
Create jobs/STOP to stop the worker after its running jobs.
