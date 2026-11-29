# 17 顶点余体：两份大 DRAT 原证书

此处补充 [原归档缺件表](../guide/06-record-gaps.md) 第 3 条列出的两份 17 点非负秩下界证明对象。该旧表中提到两件过大未纳入主目录，现在收在这里，有独立字节与 SHA-256 清单。

每一子目录只对应**一件**具名证明对象（不是把研究目录压成 ZIP）。分片是原始 `.drat.gz` 字节的 Base64 表示。读取后每片和整件均按 [manifest.json](manifest.json) 核对认证；不用手工合并 URL 或猜顺序。还原不会自动启动求解器或覆盖不同内容。

~~~sh
python3 restore.py
python3 restore.py --out ../replay/ico_astra
~~~

还原后按 [复现指南](../guide/05-replay.md) 生成相应精确 CNF，并对照原 17 点数学归约。字节核对不是 DRAT 本身的数学验收；下界仍以正确 CNF 和证书检查为准。
