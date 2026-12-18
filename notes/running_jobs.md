# Running long jobs in this environment

Recorded because three runs were lost to the same cause before it was
identified, and the failure mode is silent.

## WSL kills detached processes when no session is attached

`nohup` and `setsid` do **not** survive here. When the last attached session in
a WSL distro exits, WSL shuts the VM down and takes every background process
with it. The symptom is a process that launches, reports a PID, and is gone
minutes later with a **zero-byte log and no traceback** — which looks exactly
like a crash in the science and is not.

Confirmed by contrast: the same script, launched the same way, survived while a
liveness-polling loop happened to hold the session open, and died as soon as
the launcher returned immediately.

**Use instead:** a foreground `wsl.exe -d Ubuntu -- bash -lc '<python>'` call
and let the harness move it to the background. The `wsl.exe` process stays
attached for the lifetime of that shell, so the distro stays up. Both completed
benchmark runs used this pattern.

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
