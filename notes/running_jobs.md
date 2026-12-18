# Running long jobs in this environment

Recorded because three runs were lost to the same cause before it was
identified, and the failure mode is silent.

## The host is short on memory, and jobs get reaped

**This is the dominant cause and it was initially misdiagnosed.** Two leak runs
were stopped by the harness's own memory-pressure reaper, which kills
background shells when the *Windows host* runs critically low on memory. That
is not a fault in the command and leaves nothing to debug in it.

An earlier version of this note claimed `nohup`/`setsid` "do not survive here"
because WSL shuts the VM down when no session is attached. That was asserted
too strongly. Two of the deaths are now known to be the reaper, and the
foreground-attached pattern it recommended was killed too — so the
recommendation did not fix the real problem. The detachment explanation remains
*plausible* for the zero-byte-log runs launched from a `wsl.exe` call that
returned immediately (those were not harness-tracked, so the reaper would not
have touched them), but it is unproven and was never the main cause.

**What is actually established:** long model jobs here are killed by memory
pressure on the host, not only inside WSL. Scientific failure and
infrastructure failure look identical from a truncated log, so neither should
be inferred without a traceback.

## Do not run two model jobs at once

7 GB of RAM. Launching a third Python process while two model jobs ran put WSL
into `Wsl/Service/E_UNEXPECTED`, where even `echo` failed, and required
`wsl.exe --shutdown` to recover. Files on `/mnt/c` and the venv in `/root`
both survive a shutdown; only running processes are lost.

**Run one model job at a time.**

## Pipes truncate, they do not fail

`timeout N wsl.exe ... | tail` returns the exit status of `tail`, so a run the
timeout killed reports **exit code 0** with partial output. Two runs were read
as complete when they had been cut off at assay 5 of 28 and 9 of 70. Write to a
log file and read the log; do not infer completion from an exit code at the end
of a pipe.

## Write results incrementally

A completed TMV leak measurement was lost because the script saved only at the
end and a later system died. Long jobs now write after each system and wrap
each in `try/except` with a traceback, so one failure costs one system.

## Quoting

Multi-line commands with `&`, `$!` and `$((...))` inside `bash -lc '...'` get
mangled — in one case `$!` and the loop variable both came back empty and the
process never launched. Put anything non-trivial in a script file under
`scripts/` and invoke that. This cost several cycles across the session.
