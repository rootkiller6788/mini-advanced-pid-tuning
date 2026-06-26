# Mini Advanced PID Tuning（迷你高级 PID 整定）

**从零开始、零依赖的 C 语言实现**，涵盖 PID 控制器高级整定与优化方法。每个模块对应 MIT 及其他顶尖大学的课程，将教科书中的算法转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-internal-model-control-imc](mini-internal-model-control-imc/) | 内模控制（IMC），FOPDT/SOPDT 模型分解，H2/H-infinity 滤波器设计，Lambda 整定规则，鲁棒性分析，等效 PID 变换 | MIT 2.171, Stanford ENGR205 |
| [mini-iterative-feedback-tuning](mini-iterative-feedback-tuning/) | 迭代反馈整定（IFT），闭环实验梯度估计，数据驱动代价函数最小化，收敛性分析，频域判据 | MIT 6.302, Stanford ENGR205 |
| [mini-lambda-tuning-first-order](mini-lambda-tuning-first-order/) | 一阶过程 Lambda 整定，ISA/并联/串联 PID 三种形式，抗积分饱和，无扰切换，二自由度设定值加权，微分滤波 | MIT 2.171, Purdue ME575 |
| [mini-model-free-pid-optimization](mini-model-free-pid-optimization/) | Nelder-Mead 单纯形法、模式搜索、粒子群优化、模拟退火、贝叶斯优化——无梯度 PID 参数优化 | MIT 6.302, Stanford ENGR205, CMU 24-677 |
| [mini-multi-loop-pid-decoupling](mini-multi-loop-pid-decoupling/) | MIMO 解耦策略，相对增益矩阵（RGA）分析，Niederlinski 定理，静态/动态解耦，反馈/前馈解耦，奇异值分析 | MIT 6.302, Stanford ENGR205 |
| [mini-relay-feedback-auto-tuning](mini-relay-feedback-auto-tuning/) | Astrom-Hagglund 继电反馈法，极限环检测，描述函数分析，自动 PID 切换，抗积分饱和，噪声鲁棒辨识 | MIT 2.171, Stanford ENGR205 |
| [mini-skogestad-simc-method](mini-skogestad-simc-method/) | Skogestad SIMC 整定规则，FOPDT/SOPDT/积分型过程处理，模型降阶，鲁棒性裕度，多种方法对比 | MIT 2.171, Stanford ENGR205, Purdue ME575 |
| [mini-vrmft-data-driven-pid](mini-vrmft-data-driven-pid/) | 虚拟参考反馈整定（VRFT），一次性数据驱动 PID 设计，辅助变量预滤波，递归 VRFT，验证 | MIT 6.302, Stanford ENGR205 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明与知识层级标注（L1-L6）
- **实用演示程序** — 闭环仿真、自动整定序列、优化基准测试、方法对比研究

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-internal-model-control-imc
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-advanced-pid-tuning/
├── mini-internal-model-control-imc/   # 基于 IMC 的 PID 设计与 Lambda 整定及鲁棒性分析
├── mini-iterative-feedback-tuning/    # 数据驱动的 IFT 梯度优化 PID 整定
├── mini-lambda-tuning-first-order/    # 一阶过程模型的 Lambda 整定规则
├── mini-model-free-pid-optimization/  # Nelder-Mead、PSO、SA 等无梯度 PID 参数搜索
├── mini-multi-loop-pid-decoupling/    # MIMO PID 解耦与 RGA、Niederlinski 方法
├── mini-relay-feedback-auto-tuning/   # Astrom-Hagglund 继电反馈自动整定及描述函数
├── mini-skogestad-simc-method/        # Skogestad SIMC 解析 PID 整定规则
└── mini-vrmft-data-driven-pid/        # VRFT 一次性数据驱动 PID 整定
```

## 许可证

MIT
