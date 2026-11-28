"""逐页量报告的留白 (压页数时用): 每页最后一行正文 (页脚之上) 在什么位置, 底部空出多少英寸, 哪些页空得多.

用 pdftoppm (poppler) 把每页渲染成低分辨率图片再看哪一行有墨迹; 没有这个工具时报错.
用法: python devtools/page_fill.py <报告 PDF>
"""
import glob, os, subprocess, sys
import numpy as np
import matplotlib.image as mpimg
pdf = sys.argv[1]
d = "/tmp/round3/pg_fill"
subprocess.run(["rm", "-rf", d]); os.makedirs(d)
subprocess.run(["pdftoppm", "-r", "50", "-png", pdf, d + "/p"], check=True)
A4_H_PT, MB = 841.9, 0.72 * 72          # 下边距 (pt)
tot_gap = 0.0
for f in sorted(glob.glob(d + "/p-*.png")):
    a = mpimg.imread(f)[:, :, :3].mean(axis=2)
    h, w = a.shape
    ink = np.where((a < 0.80).any(axis=1))[0]
    body = ink[ink < int(h * (1.0 - 55.0 / 841.9))]          # 页脚 (页底 0.40 inch 处的那一行) 不算
    last = body.max() / h * A4_H_PT if len(body) else 0.0
    gap = (A4_H_PT - MB - last) / 72.0                      # 页面正文区的底部留白 (inch)
    tot_gap += max(gap - 0.05, 0.0)                          # 每页正常的段后余量约 0.05 inch 不计
    print("第 %2d 页: 最后一行在 %.0f pt (页高 842), 底部留白 %.2f inch%s" % (int(f.split("-")[-1][:2]), last, gap, "  <-- 空得多" if gap > 1.5 else ""))
print("底部留白合计 %.1f inch (一页正文区约 10.2 inch)" % tot_gap)
