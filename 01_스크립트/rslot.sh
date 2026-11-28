#!/bin/bash
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
# One command per issue; global admission is serialized across all factory workers.
# Every R/INLA launch must enter this wrapper, not just check a process count.
exec python3 - "$@" <<'PY'
import fcntl, json, math, os, signal, subprocess, sys, time
from pathlib import Path

cmd=sys.argv[1:]
ho=os.environ.get("HW_HO", "")
if not cmd or not ho.isdigit():
    sys.exit("rslot: HW_HO and command required")
cap=int(os.environ.get("HW_GLOBAL_R_CAP", "12"))
if not 1 <= cap <= 12:
    sys.exit("rslot: global cap must be 1..12")
load_max=float(os.environ.get("HW_LOAD_MAX", "30"))
if not math.isfinite(load_max) or load_max <= 0:
    sys.exit("rslot: HW_LOAD_MAX must be positive and finite")
# Shared by every issue. Runtime locks/state only, never research output.
root=Path(os.environ.get("HW_GLOBAL_RSLOT_DIR", os.path.join(os.environ.get("TMPDIR", "."), "rslots")))
root.mkdir(mode=0o700, parents=True, exist_ok=True)
lock=(root/"admission.lock").open("a+")
state=root/"owners.json"
child=None
owner=str(os.getpid())

def processes():
    p=subprocess.run(["ps","-axo","pid=,ppid=,comm="],capture_output=True,text=True)
    if p.returncode:
        raise RuntimeError("system process list unavailable; R launch prohibited")
    rows={}
    for line in p.stdout.splitlines():
        a=line.strip().split(None,2)
        if len(a)==3 and a[0].isdigit() and a[1].isdigit():
            rows[int(a[0])]=(int(a[1]),a[2])
    if os.getpid() not in rows:
        raise RuntimeError("incomplete process list; R launch prohibited")
    return rows

def read_state(rows):
    d=json.loads(state.read_text()) if state.exists() else {}
    # Stale reservations are removed only using a successfully read process list.
    return {k:v for k,v in d.items() if int(k) in rows}

def save(d):
    temp=root/("owners."+owner+".tmp")
    temp.write_text(json.dumps(d,sort_keys=True))
    os.replace(temp,state)

def managed(pid, owners, rows):
    seen=set()
    while pid in rows and pid not in seen:
        if str(pid) in owners:return True
        seen.add(pid);pid=rows[pid][0]
    return False

def release():
    fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        d=json.loads(state.read_text()) if state.exists() else {}
        d.pop(owner,None);save(d)
    finally:fcntl.flock(lock,fcntl.LOCK_UN)

interrupted=0

def stop(signum, frame):
    # Never call Popen.wait from a signal handler (its internal lock may be held).
    global interrupted
    interrupted=signum

signal.signal(signal.SIGTERM,stop);signal.signal(signal.SIGINT,stop)
try:
    while True:
        if interrupted:sys.exit(128+interrupted)
        fcntl.flock(lock,fcntl.LOCK_EX)
        try:
            rows=processes();d=read_state(rows)
            load1=os.getloadavg()[0]  # Failure aborts before reservation or launch.
            if not math.isfinite(load1) or load1 < 0:
                raise RuntimeError("invalid system load; R launch prohibited")
            rpids=[pid for pid,(_,comm) in rows.items() if comm.rsplit("/",1)[-1] in ("R", "Rscript")]
            external=sum(not managed(pid,d,rows) for pid in rpids)
            if load1 <= load_max and not any(v["ho"]==ho for v in d.values()) and len(d)+external < cap:
                d[owner]={"ho":ho};save(d)
                env=os.environ.copy()
                env.update(ST_THREADS="1",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",HW_RSLOT_CAP="1")
                child=subprocess.Popen(["nice","-n","10"]+cmd,env=env,start_new_session=True)
                break
            save(d)
        finally:fcntl.flock(lock,fcntl.LOCK_UN)
        time.sleep(5)
    while child.poll() is None:
        if interrupted:
            try:os.killpg(child.pid,signal.SIGTERM)
            except PermissionError:child.terminate()
            try:child.wait(timeout=10)
            except subprocess.TimeoutExpired:
                try:os.killpg(child.pid,signal.SIGKILL)
                except PermissionError:child.kill()
                child.wait()
            break
        time.sleep(0.1)
    rc=128+interrupted if interrupted else child.returncode
except Exception as e:
    print("rslot: "+str(e),file=sys.stderr);rc=1
finally:
    release()
sys.exit(rc if rc>=0 else 128-rc)
PY
