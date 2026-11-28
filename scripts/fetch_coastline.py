"""生成随代码附带的海岸线数据 assets/coastline_east_asia.csv (只在需要重新生成时运行, 运行与出报告都不需要本脚本, 也不需要联网).

数据来源: Natural Earth (naturalearthdata.com) 的陆地多边形 ne_<比例尺>_land, 公有领域 (public domain), 允许再分发.
做法: 下载 GeoJSON, 把落在 (或跨过) 指定经纬度范围的每个闭合环 (陆地的外轮廓与湖泊的内轮廓) 用 Sutherland-Hodgman 算法裁剪到这个矩形,
按 "环号, 经度, 纬度" 写成 CSV. 裁剪只用到 Python 标准库.

用法: python scripts/fetch_coastline.py [GeoJSON 文件或下载地址] [输出 CSV]
"""
import json
import pathlib
import sys
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
URL = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_10m_land.geojson"
BBOX = (115.0, 133.0, 33.0, 46.0)                      # 经度下限、上限, 纬度下限、上限 (度): 覆盖发射点、落点与两者之间的弹下点


def clip(pts, keep, cross):
    """把闭合多边形裁到半平面内: keep(p) 判断点是否保留, cross(a, b) 给出线段 ab 与边界的交点."""
    out = []
    for a, b in zip(pts, pts[1:] + pts[:1]):
        ka, kb = keep(a), keep(b)
        if ka:
            out.append(a)
        if ka != kb:
            out.append(cross(a, b))
    return out


def clip_bbox(pts, box):
    x0, x1, y0, y1 = box

    def cut(a, b, vertical, value):
        t = (value - (a[0] if vertical else a[1])) / ((b[0] - a[0]) if vertical else (b[1] - a[1]))
        return (value, a[1] + t * (b[1] - a[1])) if vertical else (a[0] + t * (b[0] - a[0]), value)

    for keep, cross in ((lambda p: p[0] >= x0, lambda a, b: cut(a, b, True, x0)), (lambda p: p[0] <= x1, lambda a, b: cut(a, b, True, x1)),
                        (lambda p: p[1] >= y0, lambda a, b: cut(a, b, False, y0)), (lambda p: p[1] <= y1, lambda a, b: cut(a, b, False, y1))):
        pts = clip(pts, keep, cross)
        if len(pts) < 3:
            return []
    return pts


def rings_of(geometry):
    """GeoJSON 的 Polygon / MultiPolygon -> 各闭合环的点列表."""
    if geometry["type"] == "Polygon":
        return list(geometry["coordinates"])
    if geometry["type"] == "MultiPolygon":
        return [ring for polygon in geometry["coordinates"] for ring in polygon]
    return []


def main():
    src = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith("http") else None
    out = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "assets" / "coastline_east_asia.csv"
    raw = src.read_bytes() if src else urllib.request.urlopen(sys.argv[1] if len(sys.argv) > 1 else URL, timeout=120).read()
    data = json.loads(raw)
    box = BBOX if src is None or len(sys.argv) < 4 else tuple(float(v) for v in sys.argv[3:7])
    rows, n_in = [], 0
    for feature in data["features"]:
        for ring in rings_of(feature["geometry"]):
            pts = [(float(p[0]), float(p[1])) for p in ring]
            if max(p[0] for p in pts) < box[0] or min(p[0] for p in pts) > box[1] or max(p[1] for p in pts) < box[2] or min(p[1] for p in pts) > box[3]:
                continue                                       # 整个环都在范围之外
            n_in += 1
            cut = clip_bbox(pts, box)
            if len(cut) >= 3:
                rows.append(cut)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="") as f:
        f.write("ring,lon,lat\n")
        for k, cut in enumerate(rows):
            for lon, lat in cut:
                f.write("%d,%.5f,%.5f\n" % (k, lon, lat))
    print("范围 %s: 与范围相交的环 %d 个, 裁剪后 %d 个, 共 %d 个点 -> %s (%.0f KB)" % (
        box, n_in, len(rows), sum(len(c) for c in rows), out, out.stat().st_size / 1024))


if __name__ == "__main__":
    main()
