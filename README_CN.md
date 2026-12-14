# ReacSpace

ReacSpace 是一个用于分析 LAMMPS 和 ReaxFF 力场生成的分子动力学模拟轨迹中化学反应的 Python 包。它处理轨迹数据以识别和表征复杂系统中发生的化学反应。

## 功能特性

- **数据整理**: 自动处理 LAMMPS 轨迹文件（model、bonds、dump）并将其组织成标准化格式
- **自动文件分割**: 大型轨迹文件自动分割成 500MB 或更小的块进行高效处理，保持帧的完整性
- **模块化处理**: 支持单独执行数据整理、反应分析和逆反应去除步骤
- **反应空间分析**: 从轨迹数据中识别和表征化学反应
- **物种追踪**: 追踪化学物种随时间的演变
- **逆反应去除**: 可选择性地去除指定时间范围内的逆反应
- **并行处理**: 利用多进程加速分析
- **SMILES 生成**: 将分子结构转换为 SMILES 符号便于处理

## 安装

1. 克隆或下载此仓库：
```bash
git clone https://github.com/你的用户名/reacspace.git
```

2. 安装所需的依赖：
```bash
pip install -r requirements.txt
```

## 配置

在运行分析之前，使用 `config/parameters.txt` 配置您的特定路径和参数：

```txt
# 读取和写入文件的文件夹路径
readpath = F:/your/path/input/
outpath = F:/your/path/output/

# 要加载的 Model、bonds、dump 文件，支持 *
model = *.data.anm
bonds = bonds.reax.bof
dump = dump.trj

# 模拟的时间步长 (fs)
timestep = 0.25

# 元素质量字典 (质量:符号映射) - 在此添加新元素
weightatoms = {1:'H', 12:'C', 14:'N', 16:'O', 19:'F', 27:'Al', 28:'Si', 32:'S',56:'Fe', 64:'Cu'}

# 键级阈值 (默认 0.3)
cutoff={
'bonds':['CC','CN','CO','CH','NN','NO','NH','OO','OH','HH',
	'NC','OC','HC','ON','HN','HO','AlC','AlH','AlN','AlO',
	'CAl','HAl','NAl','OAl','AlAl',
	'C','N','O','H','Al'],
'bocutoff':[0.55,0.30,0.65,0.40,0.55,0.40,0.55,0.65,0.40,0.55,
	0.30,0.65,0.40,0.40,0.55,0.40,0.30,0.30,0.30,0.30,0.30,
	0.30,0.30,0.30,0.30,
	0,0,0,0,0]
}

# 按以下元素顺序重置分子式
elementorder = {'Al':0,'C':1,'H':2,'N':3,'O':4}

# 各元素的最大键数
bondslimit = {'Al':6,'C':4,'H':1,'N':3,'O':2}

# 生成 SMILES 的物种原子数限制
smilimit = 500

# 在指定时间范围 (ps) 内去除逆反应，目标反应类型 (reaction, reactionsmile)
rmreverse = yes
rmtimerange = 1
rmtype = reaction
```

## 使用方法

运行完整的分析流程：

```bash
python main.py --mode all
```

使用特定模式运行：

```bash
# 完整工作流程
python main.py --mode all
# 或使用数字快捷方式：
python main.py --mode 4

# 仅运行数据整理步骤
python main.py --mode arrange
# 或使用数字快捷方式：
python main.py --mode 1

# 仅运行反应空间分析步骤（需要预先生成的文件）
python main.py --mode reacspace
# 或使用数字快捷方式：
python main.py --mode 2

# 仅运行逆反应去除步骤
python main.py --mode rmreverse
# 或使用数字快捷方式：
python main.py --mode 3
```

使用自定义参数文件运行：

```bash
python main.py --mode all --param my_params.txt
```

主要工作流程包括：

1. **Arrange**: 将原始轨迹文件处理成标准化数据格式 (`dataofbonds.csv`, `dataofdump.csv`)
2. **ReacSpace**: 分析反应并生成反应数据 (`dataofreacspecies.csv`, `dataofreacspace.csv`)
3. **RMReverse**: (可选) 根据配置去除逆反应

## 模式选项

ReacSpace 现在支持以下模式的模块化执行：

- **`--mode arrange`** 或 **`--mode 1`**: 仅运行数据整理步骤
- **`--mode reacspace`** 或 **`--mode 2`**: 仅运行反应空间分析（需要预先生成的文件）
- **`--mode rmreverse`** 或 **`--mode 3`**: 仅运行逆反应去除步骤
- **`--mode all`** 或 **`--mode 4`**: 运行完整工作流程（默认）

不带参数运行 `python main.py` 将显示使用信息而不执行任何分析。

## 图形用户界面 (GUI)

ReacSpace 提供图形用户界面以便于配置和执行：

```bash
# 启动 GUI
python -m reacspace.reacspacegui
# 或
python reacspace/reacspacegui.py
```

GUI 功能特点：
- **文件路径选项卡**: 配置输入/输出目录和文件模式
- **模拟参数选项卡**: 设置时间步长、元素质量映射和元素顺序
- **分析参数选项卡**: 配置键限制和 SMILES 生成设置
- **逆反应去除选项卡**: 启用和配置逆反应过滤
- **加载/保存参数**: 将配置保存到 `config/parameters.txt` 供以后使用
- **运行模式**: 执行单个步骤（Arrange、ReacSpace、RMReverse）或完整工作流程

## 输出文件

分析在指定输出目录中生成以下输出文件：

- `dataofbonds.csv`: 化学键信息
- `dataofdump.csv`: 每个时间步的原子位置和属性
- `dataofreacspecies.csv`: 识别的化学物种及其属性
- `dataofreacspace.csv`: 化学反应，包括反应物、产物和反应详情

如果启用了逆反应去除，将生成带有 `_rmrev_*` 后缀的附加文件。

## 模块说明

- `arrange.py`: 处理输入文件并整理数据
- `reacspace.py`: 核心反应分析功能
- `rmreverse.py`: 逆反应去除算法
- `utils.py`: 工具函数和辅助功能
- `main.py`: 主入口点和工作流程协调

## 示例数据

`sample/` 目录中提供了示例输入文件，以演示预期的输入格式。

## 依赖

- pandas
- numpy
- rdkit
- openbabel
- networkx
- scipy
- matplotlib
- seaborn

有关确切的版本，请参阅 `requirements.txt`。

## 引用

如果您在研究中使用 ReacSpace，请引用：

> Ren S, Wang T, Gan Q, et al. **ReacSpace**: A novel methodology for large-scale reaction and species recognition in energetic materials[J]. *Journal of Physical Chemistry A*, 2026, 130(34): 6685–6698.

DOI: [10.1021/acs.jpca.6c02231](https://doi.org/10.1021/acs.jpca.6c02231)

```bibtex
@article{Ren2026ReacSpace,
  author  = {Ren, Shuang and Wang, Tao and Gan, Qiang and others},
  title   = {ReacSpace: A Novel Methodology for Large-Scale Reaction and Species Recognition in Energetic Materials},
  journal = {Journal of Physical Chemistry A},
  year    = {2026},
  volume  = {130},
  number  = {34},
  pages   = {6685--6698},
  doi     = {10.1021/acs.jpca.6c02231}
}
```

## 许可证

GNU GENERAL PUBLIC LICENSE Version 3

## 作者

Qiang Gan  ganqiang@bit.edu.cn
