#!/usr/bin/env python3
"""Split a FASTQ stream on stdin across N parallel worker commands.

Usage: fastq_fanout.py [--workers N] [--block-mb 64] -- COMMAND [ARGS...]

Each worker is COMMAND started with every "{}" in its arguments replaced by the worker index
(0..N-1) and receives whole FASTQ records (blocks are cut on 4-line boundaries) on its stdin,
handed out round-robin. Use it when a tool reads stdin on one thread and the combined output can
be merged afterwards (e.g. sourmash sketches). Exits non-zero if any worker fails.

Only the Python standard library is used. Blocks are bytes: nothing is parsed per read, so the
splitter keeps up with fast decompression.
"""
import argparse
import queue
import subprocess
import sys
import threading


def main():
    argv = sys.argv[1:]
    if "--" not in argv:
        sys.exit("fastq_fanout.py: put the worker command after '--'")
    split = argv.index("--")
    opts = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    opts.add_argument("--workers", type=int, default=4)
    opts.add_argument("--block-mb", type=float, default=64.0)
    args = opts.parse_args(argv[:split])
    cmd = argv[split + 1:]
    if not cmd or args.workers < 1:
        sys.exit("fastq_fanout.py: need a worker command and --workers >= 1")

    n = args.workers
    block = max(1, int(args.block_mb * 1024 * 1024))
    procs = [
        None
        for i in range(n)
    ]
    queues = [queue.Queue(maxsize=4) for _ in range(n)]
    failed = threading.Event()

    def feed(i):
        proc, q, broken = None, queues[i], False
        while True:
            data = q.get()
            if data is None:
                break
            if broken:
                continue  # worker died: keep draining so the reader never blocks
            try:
                # Start the processes only when we get data for them, so that
                # we don't end up sending an empty file which causes sourmash
                # to fail
                if not proc:
                    proc = procs[i] = subprocess.Popen([a.replace("{}", str(i)) for a in cmd], stdin=subprocess.PIPE)
                proc.stdin.write(data)
            except BrokenPipeError:
                broken = True
                failed.set()
        try:
            if proc:
                proc.stdin.close()
        except BrokenPipeError:
            failed.set()

    threads = [threading.Thread(target=feed, args=(i,), daemon=True) for i in range(n)]
    for t in threads:
        t.start()

    stdin = sys.stdin.buffer
    carry, nxt = b"", 0

    def dispatch(data):
        nonlocal nxt
        queues[nxt].put(data)
        nxt = (nxt + 1) % n

    while True:
        chunk = stdin.read(block)
        if not chunk:
            break
        data = carry + chunk
        lines = data.count(b"\n")
        if lines < 4:
            carry = data
            continue
        cut = data.rfind(b"\n") + 1          # drop a trailing partial line
        for _ in range(lines % 4):           # drop trailing lines of an incomplete record
            cut = data.rfind(b"\n", 0, cut - 1) + 1
        if cut == 0:
            carry = data
            continue
        dispatch(data[:cut])
        carry = data[cut:]
    if carry:
        dispatch(carry)

    for q in queues:
        q.put(None)
    for t in threads:
        t.join()
    rc = 0
    for proc in procs:
        if proc:
            rc = max(rc, proc.wait())
    sys.exit(1 if (rc or failed.is_set()) else 0)


main()
