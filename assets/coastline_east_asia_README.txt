coastline_east_asia.csv —— 东亚一带的陆地轮廓, 供拓展模块"分离体落点"画落点图、判断落点在海里还是陆地上.

来源: Natural Earth (naturalearthdata.com) 的 1:10m 陆地多边形 ne_10m_land, 公有领域 (public domain), 允许再分发.
处理: 取与东经 115~133 度、北纬 33~46 度这一矩形相交的全部闭合环 (陆地的外轮廓与湖泊的内轮廓), 裁剪到矩形内.
      生成脚本是 scripts/fetch_coastline.py, 只用到 Python 标准库; 运行代码与出报告只需要这个 CSV, 不需要联网.
格式: 每行 "环号, 经度, 纬度", 经纬度为 WGS84 大地坐标 (度), 保留 5 位小数 (约 1 米). 同一环号的点首尾相接构成一个闭合环.
