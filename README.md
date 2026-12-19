# SeqAnalyzer Pro

面向 Sanger 测序突变筛选的本地批量分析工具。软件可将 `.ab1`、`.seq`、FASTA 和纯文本序列与用户在本机建立的参考模板库进行比对，输出氨基酸/核苷酸突变结果、质量提示和可导出的对齐报告。

> 隐私设计：所有分析均在用户电脑本地完成。本公开仓库不包含任何原始酶序列、真实模板库或真实测序文件。

## 主要功能

- **常规比对**：支持全酶库、指定酶库或指定基因模板的批量分析。
- **快速比对**：可粘贴临时 DNA/AA 参考序列和待比较序列，也可选用本地基因模板。
- **搜索比对**：记住本地测序目录，按文件名筛选并只分析用户勾选的文件。
- **酶库管理**：在本机新增、修改、删除和搜索基因模板；支持多工作表 XLSX 批量导入多个酶库（列：id、type、sequence）和按全部/指定酶库导出 XLSX，同名 DNA/AA 模板优先使用 DNA。
- **关键突变体记录**：记录关键突变体的所属酶库、基因模板、氨基酸突变位点及可选突变密码子，并可在测序结果中通过星标关联一个或多个测序结果文件。
- **关键突变体 XLSX**：支持多工作表 XLSX 导入/导出（每个工作表代表一个酶库分类；列：`id`、`template`、`type`、`mutations`、`aa_sequence`，突变示例 `K2R(CGC); G4W(TGG)`），提供导入模板下载，并可按全部或指定酶库导出，逻辑与酶库模板管理一致。
- **三代测序比对**：在浏览器本地加载质粒 / 三代测序序列（FASTA、纯文本序列或简易 GenBank），生成可缩放的环状/线性图谱，并在图谱上直接标注自动注释的常见质粒元件（AmpR、f1/M13 ori、pBR322/pUC ori 等，支持按 pET-22b(+) 等质粒类型优化筛选），悬停图谱可展开光标附近的核苷酸序列、注释及与酶库模板的比对，不上传序列数据。
- **质粒-模板比对**：在图谱右侧选择本地酶库中的 DNA 或 AA 基因模板进行比对，下方展示核苷酸/氨基酸对比图，并在图谱上生成“目的基因”特征及插入/缺失/截短标记。
- **六读码框扫描**：兼容正向和反向引物测序，自动处理反向互补序列及质量数组。
- **测序质量控制**：突变位点结合相邻有效氨基酸质量，以最低 Q 值判定低质量错配。
- **结果导出**：支持 CSV 汇总和包含完整 NT/AA 对齐信息的离线 HTML 报告。
- **页面风格选择器**：内置原始默认风格和 67 种网页风格；特别内置 **P5R 幻影风格**（女神异闻录5 皇家版风格），包含斜切侧边菜单、启动画面、转场动画、红黑视觉、星形鼠标指针、合成音效和本地音乐播放器。
- **本地音乐曲库**：P5R 风格下自动轮播程序目录 `music/` 文件夹中的全部音乐，底部播放条支持上一首/播放暂停/下一首，`☰ 点播` 可按曲名、专辑或文件名搜索并点播目录下全部音乐（支持 `.mp3 / .wav / .ogg / .m4a / .flac / .aac / .opus`）。

## 数据安全说明

本仓库刻意不提供内置酶库。程序运行时使用 EXE 同级目录（或源码根目录）下的 `templates.json` 和 `key_mutants.json`，这些文件只存在于用户自己的电脑中，并已被 `.gitignore` 排除。P5R 风格使用的音乐由用户自行放入程序目录的 `music/` 文件夹，该目录同样已被 `.gitignore` 忽略，不随公开仓库分发。

以下内容禁止提交到本仓库：

- 原始或未获授权的酶 DNA/AA 序列；
- 真实 `.ab1`、`.abi`、`.seq`、`.fasta`、`.fa`、`.fas` 或 `.fna` 文件；
- 能识别实验、客户、样本或项目的信息；
- 本地 `templates.json`、`key_mutants.json`、`music/` 中的版权音频、构建目录、历史备份和 EXE。

仓库中的示例序列均为人工构造，仅用于验证程序流程，不代表任何真实蛋白或酶。`feature-library.json` 为从 PlasmidPop 整理、记录 NCBI 公共编号的常见载体元件库（见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)），不包含用户酶库或测序数据。

## 环境要求

- Windows 10/11（独立 EXE 或源码运行）
- macOS 11+（源码运行或本地 `.app` 启动器）
- Python 3.12（源码运行及打包）
- 现代浏览器（Chrome / Edge / Safari / Firefox）

## 源码运行

**macOS / Linux：**

```bash
cd /path/to/SangerAnalyser20261102
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python main.py
```

**Windows：**

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python main.py
```

程序会打开一个仅监听 `127.0.0.1` 的本地网页。首次运行没有模板时，可以在“酶库管理”中创建自己的本地模板。使用 P5R 风格时，把本地音乐放入程序根目录的 `music/` 文件夹即可在播放器中自动轮播和点播。

## 构建安装包

**Windows 单文件 EXE：**

```powershell
python -m PyInstaller --noconfirm --clean SeqAnalyzer_Pro.spec
```

生成文件位于 `dist/SeqAnalyzer_Pro.exe`。正式发布时应将 EXE 放入 GitHub Releases，而不是提交进 Git 历史。将 `templates.json`、`key_mutants.json` 和可选的 `music/` 文件夹放在 EXE 同级目录即可。

**macOS `.app` 启动器：**

```bash
bash build/macos/build.sh
```

生成 `SeqAnalyzer Pro.app`（位于仓库根目录，已被 Git 忽略）；启动器会调用项目根目录 `.venv/bin/python main.py`，`templates.json`、`key_mutants.json` 与 `music/` 同样位于仓库根目录。需要安装 Xcode Command Line Tools（`sips`、`iconutil`、`clang`）。

## 人工测试数据

`examples/` 中只有人工构造的参考和查询序列。可将其粘贴到“快速比对”中进行基础验证。

运行自动测试：

```powershell
python -m unittest discover -s tests -v
python scripts/validate_public_repo.py
```

## 技术栈

- 后端：FastAPI、Uvicorn、Biopython、multiprocessing
- 前端：HTML、CSS、原生 JavaScript、Fetch API、流式响应
- 打包：PyInstaller 单文件 Windows EXE

## 版本管理

项目采用语义化版本号：

- `v1.0.1`：缺陷修复；
- `v1.1.0`：向后兼容的新功能；
- `v2.0.0`：存在不兼容变化的重大版本。

详细更新记录见 [CHANGELOG.md](CHANGELOG.md)。

## 许可状态

当前仓库暂未授予开源许可证，保留所有权利。在许可证确定前，请勿复制、修改或重新发布源码及软件。

## English summary

SeqAnalyzer Pro is a local desktop-style web application for Windows and macOS for batch Sanger sequencing comparison and mutation screening. It supports DNA/AA references, six-frame scanning, chromatogram quality-aware mutation reporting, streaming batch progress, key-mutant XLSX import/export, plasmid analysis, offline exports, a P5R special UI skin, and a local music playlist. No original enzyme library, real sequencing data, or copyrighted audio is included in this public repository.
