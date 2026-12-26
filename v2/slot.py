"""At most N heavy jobs at once on this box (16 GB limit, 8 cores; two geometry jobs at most). with slot('geo'): ...   kinds: geo, check, render, look (see LIM)
Command line: python tools/slot.py render CMD...   waits for a place, then runs CMD. SHOT_BIG=1 takes both render places.
First come, first served. SLOT_PRIO=1 (the lead's whole-engine builds) goes to the front."""
import fcntl, os, time, sys, contextlib
ONE = not os.environ.get("FARM_CPUS")      # on the shared computer one heavy job at a time for the whole crew, whatever its kind; on the farm the job's own limits
LIM = dict(geo=3, check=2, render=1, look=2, one=1)      # geo: CAD builds, one processor each. check: sweeps, proofs, solvers on finished meshes, up to 3 processors each; they no longer keep builds waiting
MEM_START = 11.0e9      # bytes in use above which no new job starts
def memory():
    try: return next(int(l.split()[1]) for l in open("/sys/fs/cgroup/memory.stat") if l.startswith("anon "))
    except Exception: return 0
def _waiting(d, kind):
    out = []
    for f in os.listdir(d):
        if not f.startswith(kind + ".t."): continue
        try: os.kill(int(f.rsplit(".", 1)[1]), 0); out.append(f)
        except ProcessLookupError:
            try: os.remove(f"{d}/{f}")
            except OSError: pass
        except (PermissionError, ValueError): out.append(f)
    return sorted(out)
@contextlib.contextmanager
def slot(kind="geo"):
    if os.environ.get("SLOT_HELD"): yield; return
    if ONE: kind = "one"
    d = os.path.expanduser("~/v2/slots"); os.makedirs(d, exist_ok=True); t = time.time()
    me = f"{kind}.t.{'0' if os.environ.get('SLOT_PRIO') else '1'}.{t:017.3f}.{os.getpid()}"; open(f"{d}/{me}", "w").close(); got = None
    try:
        while got is None:
            q = _waiting(d, kind)
            if (me not in q or q.index(me) == 0) and (memory() < MEM_START or time.time() - t > 1800):      # only the first in line tries, and only when memory is free
                for i in range(LIM[kind]):
                    f = open(f"{d}/{kind}{i}", "a+")
                    try: fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB); got = f; break
                    except OSError: f.close()
            if got is None: time.sleep(.3)
    finally:
        try: os.remove(f"{d}/{me}")
        except OSError: pass
    if time.time() - t > 5: print(f"[slot] waited {time.time()-t:.0f}s for {kind}", file=sys.stderr)
    try: yield
    finally: got.close()

if __name__ == "__main__":
    import subprocess
    kind, cmd = sys.argv[1], sys.argv[2:]
    with slot(kind):
        big = None
        if kind == "render" and os.environ.get("SHOT_BIG") and not ONE:               # final pictures: also wait for the second place, still first in line
            big = []; d = os.path.expanduser("~/v2/slots")
            for i in range(LIM[kind]):
                f = open(f"{d}/{kind}{i}", "a+")
                try: fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except OSError:
                    if any(os.path.samefile(f"/proc/self/fd/{q}", f.name) for q in os.listdir("/proc/self/fd") if q != str(f.fileno()) and os.path.exists(f"/proc/self/fd/{q}")): f.close(); continue
                    fcntl.flock(f, fcntl.LOCK_EX)
                big.append(f)
        sys.exit(subprocess.call(cmd, env=dict(os.environ, SLOT_HELD="1")))
