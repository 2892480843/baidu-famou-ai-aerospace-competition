"""诊断: 随机设计向量的单条弹道耗时分布 (找出拖慢批量评估的弹道类型).

用法: python scripts/diag_speed.py <数据包目录> <布局> <起点 json> <样本数>
"""
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402


def main():
    pack, layout, start, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    x0, _ = evaluate.load_design(start)
    names, _ = optimize.choose_trim(_Serial(pack, layout), x0)
    outer = [k for k in range(design.N) if design.NAMES[k] not in names]
    lo = np.array([design.SPEC[i][1] for i in outer]); hi = np.array([design.SPEC[i][2] for i in outer])
    rng = np.random.default_rng(1)
    ev = _Serial(pack, layout)
    rows = []
    for k in range(n):
        x = x0.copy()
        x[outer] = rng.uniform(lo, hi)
        t0 = time.perf_counter()
        d = ev.run([x])[0]
        rows.append((time.perf_counter() - t0, d.get("ok"), d.get("reason", ""), x[design.INDEX["tcoast"]], x[design.INDEX["tb1"]]))
    rows.sort(reverse=True)
    tot = sum(r[0] for r in rows)
    print("%d 条随机弹道共 %.2fs, 平均 %.1f ms, 中位 %.1f ms, 最慢 %.1f ms" % (n, tot, 1e3 * tot / n, 1e3 * sorted(r[0] for r in rows)[n // 2], 1e3 * rows[0][0]))
    for r in rows[:12]:
        print("  %.1f ms ok=%s %s 滑行=%.0f tb1=%.1f" % (1e3 * r[0], r[1], r[2][:40], r[3], r[4]))
    ok = [r for r in rows if r[1]]
    print("完整的 %d 条: 平均 %.1f ms; 不完整的 %d 条: 平均 %.1f ms" % (len(ok), 1e3 * sum(r[0] for r in ok) / max(1, len(ok)), n - len(ok), 1e3 * sum(r[0] for r in rows if not r[1]) / max(1, n - len(ok))))


class _Serial:
    def __init__(self, pack, layout):
        self.pack, self.layout = pack, layout
        design.use_layout(layout)
        evaluate.get_simulator(pack, layout)

    def run(self, xs, **kw):
        return [evaluate._fly_and_digest(evaluate._SIM, x, kw) for x in xs]


if __name__ == "__main__":
    main()
