# 贡献指南

## 数据合规要求

提交 Issue、Pull Request、日志或截图前，必须移除真实酶序列、测序数据、样本编号、客户信息和内部项目名称。

仅允许提交完全人工构造的数据。不得把经过简单改名但仍来源于真实实验的数据称为“脱敏数据”。

## 开发流程

1. 从 `main` 创建 `feature/...`、`fix/...` 或 `docs/...` 分支。
2. 保持每次提交只处理一个明确问题。
3. 运行测试和公开仓库检查。
4. 通过 Pull Request 合并到 `main`。

推荐提交信息：

```text
feat: 增加新功能
fix: 修复分析或交互问题
ui: 调整界面与交互
docs: 更新说明文档
build: 更新打包流程
test: 增加人工数据回归测试
```

## 提交前检查

```powershell
python -m unittest discover -s tests -v
python scripts/validate_public_repo.py
```
