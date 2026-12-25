# PhytoFlow v1.0.0 · 离线使用 / Offline use

## 第一次运行

1. 核对随包的 SHA-256，完整解压。Windows x64 运行 `PhytoFlow.exe`，保留同级目录，需安装 WebView2。Linux x64 使用 `tar -xzf` 保留权限和软链接，再运行 `./PhytoFlow/PhytoFlow`。原生窗口依赖 GTK 3 和 WebKitGTK。窗口不可用时可在本机以 `--web` 运行。
2. 正式版默认使用稳定版数据目录。并行试用请在启动前将 `PHYTOFLOW_DATA_DIR` 指向新建的可写目录，避免在原项目上测试。旧预览目录不会自动导入。
3. 先用[输入格式与工作流索引](../README.md)核对表头、物种、基因 ID 和坐标。工具缺失时先停止并核对版本。桌面包不含所有外部程序和数据库。请在分享前清查样本、序列、路径与日志。
4. [组装与注释](ASSEMBLY_PIPELINE.md)可导出离线脚本。使用[泛基因组准备](PAN_PREP.md)中的 MMseqs2 时，工作目录需要支持软链接的 Linux 文件系统。运行[双组装比较](SYRI_PAIR.md)时按两侧总碱基核对内存。不把未独立过滤事件当作已验证变异。
5. [多因素比较](RNA_ANALYSIS.md)与 WGCNA 的 Windows WSL 选项默认调用 `/usr/bin/Rscript`。自定义环境请填写可信的可执行绝对路径。缺包时不会改用其他模型。
6. 在[绘图工坊](PANEL_COMPOSER.md)中重开配方，检查原图、标签和页面尺寸。请分别留存可编辑文件、数据与 ZIP 配方。更换字体或编辑器后重新检查中英文基线和裁切。

## Quick start

Verify SHA-256 and extract the entire desktop folder. Use WebView2 on Windows or GTK 3 and WebKitGTK on Linux. Preserve symlinks and executable permissions when unpacking Linux archives. Use `--web` to run locally without the embedded window. Set `PHYTOFLOW_DATA_DIR` to a fresh writable folder before a trial to isolate existing work.

Check input schemas and external dependencies before computing. MMseqs2 working files require a Linux filesystem with symlink support. Pairwise assembly checks use the combined base count. Keep unassessed variants distinct from accepted events. On Windows the default WSL R path is `/usr/bin/Rscript`. Custom interpreters must be trusted Linux executables. Missing dependencies stop the selected model. Reopen composition ZIPs at print scale and verify fonts and clipping before publication.
