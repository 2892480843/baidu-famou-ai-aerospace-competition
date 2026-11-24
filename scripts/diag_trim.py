"""诊断牛顿配平: 逐步打印残差、步长、峰值. 用法: python scripts/diag_trim.py <数据包> <起点 json>"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize


def RES(o):
    return optimize.residuals(o["endpoint"], evaluate.TARGET) if o.get("ok") else np.full(4, 1e3)


def main():
    x, _ = evaluate.load_design(sys.argv[2])
    ev = evaluate.Evaluator(sys.argv[1], layout=design.LAYOUT["name"])
    try:
        names = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ("mpl", "az", "tcoast", "p_end1")
        idx = [design.INDEX[n] for n in names]
        steps = np.array([design.SPEC[i][3] for i in idx]) * 5.0
        lo = np.array([design.SPEC[i][1] for i in idx])
        hi = np.array([design.SPEC[i][2] for i in idx])
        z = np.clip(x[idx].copy(), lo, hi)
        for it in range(8):
            pts = [z]
            for i in range(len(idx)):
                zp, zm = z.copy(), z.copy(); zp[i] += steps[i]; zm[i] -= steps[i]; pts += [zp, zm]
            outs = []
            for zz in pts:
                xx = x.copy(); xx[idx] = zz; outs.append(ev.run([xx], dt=0.5, dt_coast=5.0)[0])
            r = RES(outs[0]) if outs[0]["ok"] else np.full(4, 1e3)
            m = outs[0].get("met", {})
            print("it=%d z=%s 残差=%s %s" % (it, np.array2string(z, precision=4), np.array2string(r, precision=3), "" if outs[0]["ok"] else outs[0]["reason"]))
            print("      峰值 q=%.2f alp=%.2f alptr=%.2f nx1=%.3f rate=%.2f  tf=%.1f" % (m.get("qmax", 0) / 1e3, m.get("alp_max", 0), m.get("alp_tr", 0), m.get("nx1", 0), m.get("alp_rate", 0), outs[0]["tl"].get("tf", 0)))
            if np.max(np.abs(r)) < 1e-3:
                break
            R = np.array([RES(o) if o["ok"] else np.full(4, 1e3) for o in outs])
            J = np.array([(R[2 * i + 1] - R[2 * i + 2]) / (2 * steps[i]) for i in range(len(idx))]).T
            print("      雅可比 (行=h,V,gam,inc; 列=%s):" % (names,), np.array2string(J, precision=3, suppress_small=True), " 条件数 %.1e" % np.linalg.cond(J))
            dz = np.linalg.solve(J, -r)
            print("      牛顿步:", np.array2string(dz, precision=4))
            lam = 1.0
            while lam > 1e-3:
                zt = np.clip(z + lam * dz, lo, hi)
                xx = x.copy(); xx[idx] = zt; o = ev.run([xx], dt=0.5, dt_coast=5.0)[0]
                rn = RES(o) if o["ok"] else np.full(4, 1e3)
                if np.max(np.abs(rn)) < np.max(np.abs(r)):
                    break
                print("        lam=%.3f 残差=%s %s" % (lam, np.array2string(rn, precision=3), "" if o["ok"] else o["reason"]))
                lam *= 0.5
            z, r = zt, rn
    finally:
        ev.close()


if __name__ == "__main__":
    main()
