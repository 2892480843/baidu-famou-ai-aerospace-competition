"""可复现性核对: 两次从零运行的候选设计逐位比较. 用法: python scripts/check_repro.py <运行目录 A> <运行目录 B>

比较两次运行得到的全部候选 (以及差分进化、容差估值) 的设计向量与载荷; 任一分量不逐位相等即判不一致.
"""
import json
import pathlib
import sys


def load(run):
    run = pathlib.Path(run)
    out = {"candidates": {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted((run / "candidates").glob("*.json"))}}
    for name in ("de_check", "tolerance_corners"):
        if (run / ("%s.json" % name)).exists():
            out[name] = json.loads((run / ("%s.json" % name)).read_text(encoding="utf-8"))
    return out


def vec(c):
    return c["vector"]


def main():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    rows, n_bad = [], 0
    for tag in sorted(set(a["candidates"]) | set(b["candidates"])):
        ca, cb = a["candidates"].get(tag), b["candidates"].get(tag)
        if ca is None or cb is None:
            rows.append((tag, "只在一侧出现"))
            n_bad += 1
            continue
        same = vec(ca) == vec(cb) and ca["payload_fine"] == cb["payload_fine"] and ca["feasible"] == cb["feasible"]
        n_bad += not same
        worst = max((abs(vec(ca)[k] - vec(cb)[k]) for k in vec(ca)), default=0.0)
        rows.append((tag, "逐位一致" if same else "不一致 (最大分量差 %.3e)" % worst))
    for name in ("de_check", "tolerance_corners"):
        if name in a and name in b:
            same = json.dumps(a[name]["vector"] if name == "de_check" else a[name], sort_keys=True) == json.dumps(
                b[name]["vector"] if name == "de_check" else b[name], sort_keys=True)
            n_bad += not same
            rows.append((name, "逐位一致" if same else "不一致"))
    for tag, msg in rows:
        print("  %-22s %s" % (tag, msg))
    print("共 %d 项, 不一致 %d 项: %s" % (len(rows), n_bad, "两次运行逐位一致" if not n_bad else "两次运行存在差异"))
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())
