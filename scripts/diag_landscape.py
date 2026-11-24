"""诊断: 固定部分设计分量, 在两个分量组成的网格上逐点积分, 打印一次关机 / 二次点火 / 终端的状态, 看解的分布.

用法: python scripts/diag_landscape.py <数据包目录> <起点 json> <布局> <分量:值,分量:值,...> <分量1:起:止:步> <分量2:起:止:步>
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate  # noqa: E402


def grid(s):
    _, a, b, c = s.split(":")
    a, b, c = float(a), float(b), float(c)
    return np.arange(a, b + 0.5 * c, c)


def gamma(y):
    r, v = np.asarray(y[:3]), np.asarray(y[3:6])
    return float(np.degrees(np.arcsin(np.dot(r, v) / (np.linalg.norm(r) * np.linalg.norm(v)))))


def main():
    pack, start, layout = sys.argv[1], sys.argv[2], sys.argv[3]
    x0, _ = evaluate.load_design(start)
    for kv in sys.argv[4].split(","):
        k, v = kv.split(":")
        x0[design.INDEX[k]] = float(v)
    k1, k2 = sys.argv[5].split(":")[0], sys.argv[6].split(":")[0]
    g1, g2 = grid(sys.argv[5]), grid(sys.argv[6])
    ev = evaluate.Evaluator(pack, layout=layout, workers=1)
    re = ev.fly(x0).re
    for a in g1:
        print("== %s=%.4g  (行: %s | 一次关机 h km / V / gamma | 二次点火 h km / V / gamma | 终端 dh m / dv / dgamma / dinc)" % (k1, a, k2))
        for b in g2:
            x = x0.copy()
            x[design.INDEX[k1]], x[design.INDEX[k2]] = a, b
            res = ev.fly(x)
            if not res.ok:
                print("   %8.3f  不完整: %s" % (b, res.reason))
                continue
            e = {r["name"]: r for r in res.events}
            s1, rs, tf = e["二级一次关机"], e["二级二次点火"], res.final
            r, v = np.asarray(tf[:3]), np.asarray(tf[3:6])
            h, vel = np.linalg.norm(r) - re, np.linalg.norm(v)
            print("   %8.3f  %7.2f / %7.1f / %+6.2f | %7.2f / %7.1f / %+6.2f | dh=%+9.1f dv=%+8.2f dg=%+7.3f di=%+7.4f  载荷 %.1f" % (
                b, np.linalg.norm(s1["y"][:3]) - re, np.linalg.norm(s1["y"][3:6]), gamma(s1["y"]),
                np.linalg.norm(rs["y"][:3]) - re, np.linalg.norm(rs["y"][3:6]), gamma(rs["y"]),
                h - 500e3, vel - 7612.6, gamma(tf), res.endpoint()[3] - 55.0, x[0]), flush=True)
    ev.close()


if __name__ == "__main__":
    main()
