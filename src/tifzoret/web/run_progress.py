"""Read Snakemake's step counters without loading an entire workflow log into memory."""

import re
from functools import lru_cache

STEP = re.compile(rb"^(\d+) of (\d+) steps\b", re.MULTILINE)
NEW_DAG = b"Building DAG of jobs"


def progress(path, start=0):
    try:
        stat = path.stat()
    except FileNotFoundError:
        return None
    return _last_steps(path, start, stat.st_size, stat.st_mtime_ns)


@lru_cache(maxsize=128)
def _last_steps(path, start, end, modified):
    # Read backward to the last counter or the beginning of the current plan.
    fragment = b""
    with path.open("rb") as stream:
        while end > start:
            pos = max(start, end - 65536)
            stream.seek(pos)
            data = stream.read(end - pos) + fragment
            end = pos
            if pos > start:
                fragment, _, data = data.partition(b"\n")
                fragment = fragment[:128]
            boundary = data.rfind(NEW_DAG)
            last = None
            for match in STEP.finditer(data, max(0, boundary)):
                last = match
            if last:
                done, total = map(int, last.groups())
                return {"done": done, "total": total} if 0 <= done <= total and total else None
            if boundary >= 0:
                break
    return None
