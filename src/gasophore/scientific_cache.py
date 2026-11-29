"""Cache validated measurements by procedure, scientific parameters and input bytes."""
from contextlib import closing, contextmanager
import errno
from hashlib import sha256
import json
import os
from pathlib import Path
import sqlite3
import time


def encoded(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode()


def fingerprint(raw):
    return sha256(raw).hexdigest()


@contextmanager
def computation_lock(cache, key):
    """The OS releases this identity's lock when the handle closes or the process exits."""
    directory = cache.with_name(cache.name + ".locks")
    directory.mkdir(exist_ok=True)
    # Keep the file after release: every waiter must continue to address the same inode.
    with (directory / key).open("a+b") as lock:
        if os.name == "nt":
            import msvcrt
            lock.seek(0)
            while True:
                try:
                    msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
                    break
                except OSError as error:
                    if error.errno not in (errno.EACCES, errno.EAGAIN, errno.EDEADLK):
                        raise
                    time.sleep(0.05)
        else:
            import fcntl
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        yield


def stored(db, key, identity):
    row = db.execute("SELECT payload, checksum FROM measurements WHERE key=?", (key,)).fetchone()
    if row is None:
        return None
    raw, checksum = row
    if fingerprint(raw) != checksum:
        raise ValueError("Scientific cache entry failed its checksum")
    data = json.loads(raw)
    if data["identity"] != identity:
        raise ValueError("Scientific cache entry has a different identity")
    return data


def obtain(path, identity, calculate, *, timing=None):
    started = time.perf_counter()
    key = fingerprint(encoded(identity))
    cache = Path(path).resolve()
    cache.parent.mkdir(parents=True, exist_ok=True)
    status = "hit"
    with closing(sqlite3.connect(cache, timeout=60)) as db:
        db.execute("CREATE TABLE IF NOT EXISTS measurements (key TEXT PRIMARY KEY, payload BLOB NOT NULL, checksum TEXT NOT NULL)")
        db.execute("CREATE TABLE IF NOT EXISTS failures (key TEXT PRIMARY KEY, error_class TEXT NOT NULL, reason TEXT NOT NULL, attempts INTEGER NOT NULL)")
        db.commit()
        result = stored(db, key, identity)
        if result is None:
            with computation_lock(cache, key):
                result = stored(db, key, identity)
                if result is None:
                    try:
                        invoked = time.perf_counter()
                        measurement = calculate()
                        result = {"identity": identity, "measurement": measurement,
                                  "calculation_wall_seconds": time.perf_counter() - invoked}
                        raw = encoded(result)
                    except (KeyError, TypeError, ValueError, ArithmeticError) as error:
                        with db:
                            db.execute("INSERT INTO failures VALUES (?,?,?,1) ON CONFLICT(key) DO UPDATE SET "
                                       "attempts=attempts+1, error_class=excluded.error_class, reason=excluded.reason",
                                       (key, type(error).__name__, str(error)[:500]))
                        raise
                    with db:
                        inserted = db.execute("INSERT INTO measurements VALUES (?,?,?) ON CONFLICT(key) DO NOTHING",
                                              (key, raw, fingerprint(raw))).rowcount
                    if inserted:
                        status = "computed"
                    else:
                        result = stored(db, key, identity)
    if timing is not None:
        timing.update(action_wall_seconds=time.perf_counter() - started,
                      original_calculation_wall_seconds=result.get("calculation_wall_seconds"),
                      new_calculations=int(status == "computed"))
    return result["measurement"], {"status": status, "key": key, "model_version": identity["model_version"]}
