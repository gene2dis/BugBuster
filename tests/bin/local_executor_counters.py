#!/usr/bin/env python3
"""Free CPU / memory counters of Nextflow's local executor, read from a heap dump.

    jcmd <nextflow pid> GC.heap_dump -gz=1 "$PWD/nextflow.hprof.gz"
    local_executor_counters.py nextflow.hprof.gz

For the CI diagnostics of a hung nf-test run (roadmap Phase 38d, RW20). Before
Nextflow 26.10.0 a lost update can leave the counters wrong
(nextflow-io/nextflow#7816): with no task running, availCpus / availMemory
below maxCpus / maxMemory show it. The dump gives them without tracing every
test. From 26.10.0 the counters live in another class: "not found" is printed.
Standard library only; reads the .hprof format of the JDK (64-bit JVM).
"""
import gzip
import struct
import sys

CLASS = "nextflow/processor/LocalPollingMonitor"
# HPROF basic types: size and struct format (2 = object reference)
SIZE = {2: 8, 4: 1, 5: 2, 6: 4, 7: 8, 8: 1, 9: 2, 10: 4, 11: 8}
FORMAT = {4: ">b", 5: ">H", 6: ">f", 7: ">d", 8: ">b", 9: ">h", 10: ">i", 11: ">q"}
# GC root records: bytes after the tag
ROOT = {0xFF: 8, 0x01: 16, 0x02: 16, 0x03: 16, 0x04: 12, 0x05: 8, 0x06: 12, 0x07: 8, 0x08: 16}


def counters(path):
    """The primitive fields of each LocalPollingMonitor instance, as dicts."""
    with (gzip.open if path.endswith(".gz") else open)(path, "rb") as handle:
        data = handle.read()

    def number(fmt, at):
        return struct.unpack_from(fmt, data, at)[0]

    start = data.index(b"\0") + 1
    if number(">I", start) != 8:
        raise SystemExit("ERROR: not the heap dump of a 64-bit JVM")
    strings, class_name, segments = {}, {}, []
    at = start + 12
    while at < len(data):
        tag, length, body = data[at], number(">I", at + 5), at + 9
        if tag == 0x01:
            strings[number(">Q", body)] = data[body + 8:body + length]
        elif tag == 0x02:
            class_name[number(">Q", body + 4)] = number(">Q", body + 16)
        elif tag in (0x0C, 0x1C):
            segments.append((body, body + length))
        at = body + length
    wanted = {c for c, name in class_name.items() if strings.get(name, b"").decode(errors="replace") == CLASS}
    fields, instances = {}, []
    for at, end in segments:
        while at < end:
            tag = data[at]
            at += 1
            if tag in ROOT:
                at += ROOT[tag]
            elif tag == 0x20:  # class dump
                class_id = number(">Q", at)
                at += 64
                for skip in (2, 8):  # constant pool, static fields
                    count = number(">H", at)
                    at += 2
                    for _ in range(count):
                        at += skip
                        at += 1 + SIZE[data[at]]
                count = number(">H", at)
                at += 2
                fields[class_id] = [(number(">Q", at + 9 * i), data[at + 9 * i + 8]) for i in range(count)]
                at += 9 * count
            elif tag == 0x21:  # instance dump
                if number(">Q", at + 12) in wanted:
                    instances.append((number(">Q", at + 12), at + 24))
                at += 24 + number(">I", at + 20)
            elif tag == 0x22:  # object array
                at += 24 + 8 * number(">I", at + 12)
            elif tag == 0x23:  # primitive array
                at += 17 + SIZE[data[at + 16]] * number(">I", at + 12)
            else:
                raise SystemExit(f"ERROR: unknown heap dump record {tag:#x}")
    found = []
    for class_id, at in instances:
        values = {}
        for name, kind in fields[class_id]:
            if kind in FORMAT:
                values[strings[name].decode()] = number(FORMAT[kind], at)
            at += SIZE[kind]
        found.append(values)
    return found


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {sys.argv[0]} <heap dump, .hprof or .hprof.gz>")
    monitors = counters(sys.argv[1])
    if not monitors:
        print(f"{CLASS}: not found (no local task was run, or Nextflow 26.10.0 or later)")
    for values in monitors:
        print(" ".join(f"{name}={values[name]}" for name in sorted(values)))
