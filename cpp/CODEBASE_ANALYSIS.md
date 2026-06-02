# TOPPRA C++ 源码深度解析

> 版本：0.6.2 | 标准：C++11 | 核心依赖：Eigen3

## 目录

1. [项目概述与核心思想](#1-项目概述与核心思想)
2. [整体架构](#2-整体架构)
3. [目录结构](#3-目录结构)
4. [核心数学原理](#4-核心数学原理)
   - [变量代换](#41-变量代换)
   - [约束标准形式](#42-约束标准形式)
   - [可达性分析双遍扫描](#43-可达性分析双遍扫描)
5. [模块一：基础类型层](#5-模块一基础类型层-topprahpp)
6. [模块二：几何路径层](#6-模块二几何路径层)
   - [GeometricPath 抽象基类](#61-geometricpath-抽象基类)
   - [PiecewisePolyPath 分段多项式路径](#62-piecewisepolypath-分段多项式路径)
7. [模块三：约束层](#7-模块三约束层)
   - [LinearConstraint 抽象基类](#71-linearconstraint-抽象基类)
   - [离散化方案：Collocation vs Interpolation](#72-离散化方案collocation-vs-interpolation)
   - [LinearJointVelocity 关节速度约束](#73-linearjointvelocity-关节速度约束)
   - [LinearJointAcceleration 关节加速度约束](#74-linearjointacceleration-关节加速度约束)
   - [JointTorque 关节力矩约束](#75-jointtorque-关节力矩约束)
   - [CartesianVelocityNorm 笛卡尔速度范数约束](#76-cartesianvelocitynorm-笛卡尔速度范数约束)
8. [模块四：求解器层](#8-模块四求解器层)
   - [Solver 基类与工厂方法](#81-solver-基类与工厂方法)
   - [Seidel 2D LP 求解器](#82-seidel-2d-lp-求解器详解)
9. [模块五：算法层](#9-模块五算法层)
   - [初始化流程](#91-初始化流程)
   - [后向传播：可控集计算](#92-后向传播可控集计算)
   - [前向传播：TOPPRA 前向扫描](#93-前向传播toppra-前向扫描)
10. [模块六：参数化输出层](#10-模块六参数化输出层)
    - [ConstAccel 常加速度参数化器](#101-constaccel-常加速度参数化器)
    - [Spline 样条参数化器](#102-spline-样条参数化器)
11. [完整数据流与调用链](#11-完整数据流与调用链)
12. [构建配置与可选依赖](#12-构建配置与可选依赖)

---

## 1. 项目概述与核心思想

TOPPRA（**T**ime-**O**ptimal **P**ath **P**arametrization based on **R**eachability **A**nalysis）是一个机器人运动规划库，解决如下问题：

> **给定一条几何路径 $q(s)$（与时间无关的空间曲线）和一组物理约束（关节速度/加速度/力矩上下界），求最优时间函数 $s(t)$，使机器人沿该路径运动的总时间最短。**

### 为什么不直接对时间优化？

直接对时间域积分（数值积分法）存在两个问题：
1. 在路径速度接近零时数值发散
2. 非凸，可能陷入局部最优

TOPPRA 的关键洞察：通过变量代换将问题转化为**路径域**的**凸线性规划序列**，利用可达性分析（Reachability Analysis）确保在多项式时间内找到**全局最优解**。

---

## 2. 整体架构

```
┌─────────────────────────────────────────────────────────────────────────┐
│                           用户接口层                                      │
│                    algorithm::TOPPRA                                      │
│              computePathParametrization(vel_start, vel_end)               │
└───────────────────────────┬─────────────────────────────────────────────┘
                            │ 依赖注入
         ┌──────────────────┼──────────────────┐
         │                  │                  │
         ▼                  ▼                  ▼
┌─────────────────┐ ┌──────────────────┐ ┌────────────────────┐
│  GeometricPath  │ │ LinearConstraint │ │      Solver        │
│  几何路径（形状）│ │  约束（物理限制）│ │  LP/QP 求解器      │
│─────────────────│ │──────────────────│ │────────────────────│
│ PiecewisePoly   │ │ JointVelocity    │ │ Seidel（内置）     │
│ Path            │ │ JointAcceleration│ │ qpOASES（可选）    │
│                 │ │ JointTorque      │ │ GLPK（可选）       │
│                 │ │ CartesianVelNorm │ │                    │
└─────────────────┘ └──────────────────┘ └────────────────────┘
                            │ 输出 ParametrizationData
                            ▼
               ┌────────────────────────┐
               │      Parametrizer      │
               │  轨迹生成器（时间域）   │
               │────────────────────────│
               │  ConstAccel（常加速度）│
               │  Spline（样条插值）    │
               └────────────────────────┘
```

**分层职责**：

| 层 | 职责 | 输入 | 输出 |
|---|---|---|---|
| 路径层 | 描述曲线形状（与时间无关） | 控制点、边界条件 | $q(s), q'(s), q''(s)$ |
| 约束层 | 将物理限制转化为标准 LP 形式 | 路径 + 物理限制参数 | $a_i, b_i, c_i, F_i, g_i$ |
| 求解器层 | 在每个节点求解小规模 LP/QP | 约束参数 | 每步最优 $(u^*, x^*)$ |
| 算法层 | 组织双遍扫描，计算最优路径速度 | 路径 + 约束 + 求解器 | $x_i^* = \dot{s}_i^{*2}$ |
| 参数化层 | 将路径速度序列转化为时间域轨迹 | 路径 + 网格点 + 速度序列 | $q(t), \dot{q}(t), \ddot{q}(t)$ |

---

## 3. 目录结构

```
cpp/
├── CMakeLists.txt                     # 主构建文件（C++11，版本 0.6.2）
├── cmake/
│   ├── Config.cmake.in                # CMake 包导出模板
│   ├── FindqpOASES.cmake              # 查找 qpOASES 的 Find 模块
│   └── FindGLPK.cmake                 # 查找 GLPK 的 Find 模块
├── bindings/                          # Python 绑定（pybind11）
│   ├── bindings.cpp/hpp               # 绑定主入口
│   ├── paths.cpp                      # 路径类绑定
│   ├── constraints.cpp                # 约束类绑定
│   └── toppra_int.cpp                 # 算法类绑定
├── src/toppra/
│   ├── toppra.hpp                     # ① 全局类型定义（所有模块的基础）
│   ├── geometric_path.hpp/cpp         # ② 抽象路径接口
│   ├── geometric_path/
│   │   └── piecewise_poly_path.hpp/cpp # 分段多项式路径（唯一内置路径实现）
│   ├── constraint.hpp/cpp             # ③ 抽象约束接口
│   ├── constraint/
│   │   ├── linear_joint_velocity.hpp/cpp     # 关节速度约束
│   │   ├── linear_joint_acceleration.hpp/cpp # 关节加速度约束
│   │   ├── joint_torque.hpp/cpp              # 关节力矩约束（需逆动力学）
│   │   ├── cartesian_velocity_norm.hpp/cpp   # 笛卡尔速度范数约束
│   │   ├── joint_torque/pinocchio.hpp        # Pinocchio 力矩约束实现
│   │   └── cartesian_velocity_norm/pinocchio.hpp # Pinocchio 笛卡尔速度实现
│   ├── solver.hpp/cpp                 # ④ 抽象求解器接口 + 工厂方法
│   ├── solver/
│   │   ├── seidel.hpp/cpp             # Seidel 2D LP（内置，无外部依赖）
│   │   ├── seidel-internal.hpp        # 1D/2D LP 核心算法
│   │   ├── qpOASES-wrapper.hpp/cpp    # qpOASES QP 求解器封装
│   │   └── glpk-wrapper.hpp/cpp       # GLPK LP 求解器封装
│   ├── algorithm.hpp/cpp              # ⑤ 算法基类（初始化 + 后向传播）
│   ├── algorithm/
│   │   └── toppra.hpp/cpp             # TOPPRA 前向传播实现
│   ├── parametrizer.hpp/cpp           # ⑥ 抽象参数化器接口
│   └── parametrizer/
│       ├── const_accel.hpp/cpp        # 常加速度参数化器
│       └── spline.hpp/cpp             # 样条参数化器
└── tests/                             # Google Test 单元测试
```

---

## 4. 核心数学原理

### 4.1 变量代换

路径参数 $s \in [0, 1]$ 描述路径形状，$t$ 是时间。通过链式法则：

$$\dot{q} = \frac{dq}{dt} = \frac{dq}{ds}\frac{ds}{dt} = q'(s) \cdot \dot{s}$$

$$\ddot{q} = \frac{d^2q}{dt^2} = q''(s)\dot{s}^2 + q'(s)\ddot{s}$$

引入**状态变量**（以消去平方根，将问题线性化）：

$$x_i = \dot{s}_i^2 \quad \text{（路径速度的平方，在第 } i \text{ 个网格点处）}$$
$$u_i = \ddot{s}_i \quad \text{（路径加速度，即控制输入）}$$

则**离散状态转移方程**为：

$$\boxed{x_{i+1} = x_i + 2\Delta_i u_i}$$

其中 $\Delta_i = s_{i+1} - s_i$ 是相邻网格点的间距（**关键**：这是一个线性方程！）

### 4.2 约束标准形式

所有物理约束都被统一转化为如下标准线性形式：

$$\underbrace{\mathbf{a}_i}_{\text{路径1阶导}} u + \underbrace{\mathbf{b}_i}_{\text{路径2阶导}} x + \underbrace{\mathbf{c}_i}_{\text{常数项}} = v_i \quad \text{（辅助变量）}$$

$$\mathbf{F}_i v_i \leq \mathbf{g}_i \quad \text{（线性不等式）}$$

$$x_i^{lb} \leq x \leq x_i^{ub}, \quad u_i^{lb} \leq u \leq u_i^{ub} \quad \text{（盒约束）}$$

**各约束类型对应关系**：

| 约束类型 | $\mathbf{a}_i$ | $\mathbf{b}_i$ | $\mathbf{c}_i$ | $v$ 的含义 |
|---------|--------------|--------------|--------------|----------|
| 关节加速度 | $q'(s_i)$ | $q''(s_i)$ | $\mathbf{0}$ | $\ddot{q}$ |
| 关节速度 | — | — | — | 转化为 $x$ 的盒约束 |
| 关节力矩 | $M(q)q'(s_i)$ | $M(q)q''(s_i)+...$ | 重力+摩擦 | $\tau$ |
| 笛卡尔速度 | $\mathbf{0}$ | $v^T S v$ | $\mathbf{0}$ | $\|v\|_S^2$ |

### 4.3 可达性分析双遍扫描

**可控集**定义：$K_i = [x_i^{min}, x_i^{max}]$ 是在第 $i$ 点处"**可以到达终点**"的 $x_i$ 取值范围。

```
后向传播（Backward Pass）：从终点 → 起点
────────────────────────────────────────
K_N = [vel_end², vel_end²]    // 终点速度约束
for i = N-1 downto 0:
    K_i = {x_i ≥ 0 | ∃u_i 使得:
           ① x_{i+1} = x_i + 2Δ_i u_i ∈ K_{i+1}
           ② (u_i, x_i) 满足所有约束}
    // 通过求解两个 2D LP 得到 K_i 的上下界

前向传播（Forward Pass）：从起点 → 终点
────────────────────────────────────────
x_0 = vel_start²
for i = 0 to N-1:
    x_{i+1}* = max{x_i + 2Δ_i u_i | (u_i, x_i) 可行, x_{i+1} ∈ K_{i+1}}
    // 贪心最大化每步速度 = 最小化总时间
```

**时间最优性保证**：在可控集内最大化每步速度等价于全局最小化总时间（因为问题在 $x$ 域是凸的）。

---

## 5. 模块一：基础类型层 (toppra.hpp)

**文件**：[src/toppra/toppra.hpp](src/toppra/toppra.hpp)

```cpp
namespace toppra {

// ─── 标量类型 ─────────────────────────────────────────────────────────────────
typedef double value_type;                    // 全项目统一使用 double
constexpr value_type infty = std::numeric_limits<value_type>::infinity();

// ─── 向量/矩阵类型（动态大小，基于 Eigen）────────────────────────────────────
typedef Eigen::Matrix<value_type, Eigen::Dynamic, 1>       Vector;    // N×1 列向量
typedef Eigen::Matrix<value_type, Eigen::Dynamic, Dynamic> Matrix;    // M×N 矩阵
typedef Eigen::Matrix<value_type, 1, 2>                    Bound;     // [下界, 上界]

// std::vector 存储 Eigen 类型需要对齐分配器（避免未定义行为）
typedef std::vector<Vector, Eigen::aligned_allocator<Vector>> Vectors;   // 向量的数组
typedef std::vector<Matrix, Eigen::aligned_allocator<Matrix>> Matrices;  // 矩阵的数组
typedef std::vector<Bound,  Eigen::aligned_allocator<Bound>>  Bounds;    // Bound 的数组

// ─── 数值阈值常量 ─────────────────────────────────────────────────────────────
// 判断某个量是否"接近于零"（用于区分路径导数为零的特殊情况）
#define TOPPRA_NEARLY_ZERO 1e-8
// 相对容差（用于约束可行性判断）
#define TOPPRA_REL_TOL     1e-6
// 绝对容差（用于约束可行性判断）
#define TOPPRA_ABS_TOL     1e-8

// ─── 日志宏（编译期开关，零运行时开销）──────────────────────────────────────
// 定义 TOPPRA_DEBUG_ON 时启用 DEBUG 输出；定义 TOPPRA_WARN_ON 时启用 WARN 输出
#ifdef TOPPRA_DEBUG_ON
#define TOPPRA_LOG_DEBUG(X) std::cout << "[DEBUG]: " << X << std::endl
#else
#define TOPPRA_LOG_DEBUG(X) ((void)0)  // 完全无开销的空操作
#endif

// ─── 前向声明（避免循环包含）────────────────────────────────────────────────
class LinearConstraint;
typedef std::shared_ptr<LinearConstraint>              LinearConstraintPtr;
typedef std::vector<LinearConstraintPtr>               LinearConstraintPtrs;

class Solver;
typedef std::shared_ptr<Solver>                        SolverPtr;

class GeometricPath;
typedef std::shared_ptr<GeometricPath>                 GeometricPathPtr;

} // namespace toppra
```

**设计要点**：
- 使用 `typedef` 而非 `using`（C++11 兼容）
- 所有与 Eigen 混合的 `std::vector` 必须使用 `Eigen::aligned_allocator`，否则在某些平台上会因内存未对齐导致段错误
- `Bound` 用 `1×2` 行向量表示区间 $[lb, ub]$，可直接用 `bound[0]` / `bound[1]` 访问

---

## 6. 模块二：几何路径层

### 6.1 GeometricPath 抽象基类

**文件**：[src/toppra/geometric_path.hpp](src/toppra/geometric_path.hpp)，[src/toppra/geometric_path.cpp](src/toppra/geometric_path.cpp)

```cpp
class GeometricPath {
public:
  // ─── 核心接口（子类必须实现）────────────────────────────────────────────────

  // 在路径参数 s 处计算第 order 阶导数
  //   order=0: 位置 q(s)
  //   order=1: 一阶导 q'(s)  = dq/ds
  //   order=2: 二阶导 q''(s) = d²q/ds²
  virtual Vector eval_single(value_type s, int order = 0) const = 0;

  // 路径有效范围 [s_start, s_end]，通常为 [0, T] 或 [0, 1]
  virtual Bound pathInterval() const = 0;

  // ─── 默认实现（子类可重写以优化性能）────────────────────────────────────────

  // 批量求值：对 positions 中每个参数值 s 调用 eval_single
  // 默认实现是简单循环，子类可利用 SIMD 等优化
  virtual Vectors eval(const Vector& positions, int order = 0) const;

  // 自适应网格点生成（见下方详解）
  Vector proposeGridpoints(double maxErrThreshold = 1e-4,
                           int    maxIteration    = 100,
                           double maxSegLength    = 0.05,
                           int    minNbPoints     = 100,
                           Vector initialGridpoints = Vector()) const;

protected:
  int m_configSize; // 配置空间维度（如 SE(3) 时为 7，欧氏空间时等于 m_dof）
  int m_dof;        // 速度/加速度的维度（关节自由度数）
  // 注：对于欧氏空间 m_configSize == m_dof；对于 SO(3) 等流形 m_configSize > m_dof
};
```

#### `proposeGridpoints` 自适应网格生成

**文件**：[src/toppra/geometric_path.cpp:18](src/toppra/geometric_path.cpp#L18)

核心思想：在路径曲率大的地方加密网格，在曲率小的地方稀疏网格。

```cpp
Vector GeometricPath::proposeGridpoints(...) const {
  // 使用 std::list 而非 vector，因为需要频繁在中间插入元素
  std::list<value_type> gridpoints;
  
  // 初始化：从路径端点开始，或使用用户提供的初始网格
  if (initialGridpoints.size() == 0) {
    gridpoints = {I[0], I[1]};  // 只有起点和终点
  } else {
    // 验证：初始网格必须严格递增，且与路径区间端点对齐
    for (int i = N; i >= 0; --i)
      gridpoints.push_front(initialGridpoints[i]);
  }

  // ─── 第一阶段：基于误差阈值细化 ─────────────────────────────────────────
  for (int iter = 0; iter < max_iteration; iter++) {
    bool add_new_points = false;
    for (auto point = gridpoints.begin(); next(point) != end; ++point) {
      auto next = std::next(point, 1);
      value_type p_mid = 0.5 * (*point + *next);
      auto dist = *next - *point;

      // 策略1：线段过长，直接二分（保证采样密度）
      if (dist > max_seg_length) {
        gridpoints.emplace(next, p_mid);  // 在 next 前插入中点
        add_new_points = true;
        continue;
      }

      // 策略2：估计插值误差 err ≈ 0.5 * max|q''(s_mid)| * Δs²
      // 这是泰勒展开的二阶截断误差估计：q(s_mid) ≈ q(s) + q'(s)*Δs/2 + q''(s)*(Δs/2)²/2
      auto max_err = (0.5 * eval_single(p_mid, 2) * dist * dist).cwiseAbs().maxCoeff();
      if (max_err > max_err_threshold) {
        gridpoints.emplace(next, p_mid);
        add_new_points = true;
        continue;
      }
    }
    if (!add_new_points) break;  // 所有线段都满足要求，提前退出
  }

  // ─── 第二阶段：保证最小点数 ──────────────────────────────────────────────
  // 以步长 2 遍历（每隔一个点插入一个中点），逐步加倍点数直到满足 minNbPoints
  while (gridpoints.size() < min_nb_points) {
    for (auto point = begin; next(point) != end; std::advance(point, 2)) {
      auto next = std::next(point, 1);
      gridpoints.emplace(next, 0.5 * (*point + *next));
    }
  }

  // 转换为 Eigen Vector 返回
  std::vector<value_type> result(gridpoints.begin(), gridpoints.end());
  return Eigen::Map<toppra::Vector>(result.data(), result.size());
}
```

**误差估计公式的推导**：

对 $q(s)$ 在 $s_i$ 处做 Taylor 展开至中点 $s_{mid} = s_i + \Delta s/2$：

$$q(s_{mid}) \approx q(s_i) + q'(s_i)\frac{\Delta s}{2} + \frac{1}{2}q''(s_i)\left(\frac{\Delta s}{2}\right)^2$$

线性插值给出的估计为 $q(s_i) + q'(s_i)\frac{\Delta s}{2}$，因此插值误差约为 $\frac{1}{8}|q''(s_i)|\Delta s^2$，代码中用 $\frac{1}{2}|q''|\Delta s^2$ 作为保守估计。

---

### 6.2 PiecewisePolyPath 分段多项式路径

**文件**：[src/toppra/geometric_path/piecewise_poly_path.hpp](src/toppra/geometric_path/piecewise_poly_path.hpp)，[src/toppra/geometric_path/piecewise_poly_path.cpp](src/toppra/geometric_path/piecewise_poly_path.cpp)

#### 数据表示

```cpp
class PiecewisePolyPath : public GeometricPath {
  Matrices m_coefficients;    // 原始多项式系数，每段一个 (P×D) 矩阵
  Matrices m_coefficients_1;  // 一阶导数系数（构造时预计算）
  Matrices m_coefficients_2;  // 二阶导数系数（构造时预计算）
  std::vector<value_type> m_breakpoints; // 分段点 [s_0, s_1, ..., s_N]
  int m_degree;               // 多项式阶数（三次样条为 3）
};
```

**系数矩阵布局**：对于 $D$ 个自由度的三次多项式，每段的系数矩阵形状为 `(4, D)`：

```
第 i 段在 [s_i, s_{i+1}] 内，令 dt = s - s_i，则：
  q_j(s) = c[0,j]*dt³ + c[1,j]*dt² + c[2,j]*dt + c[3,j]
           ^^^^^^^^     ^^^^^^^^     ^^^^^^^^     ^^^^^^^^
           最高次项     二次项       一次项        常数项
```

#### 求值：Horner 方法

**文件**：[src/toppra/geometric_path/piecewise_poly_path.cpp:219](src/toppra/geometric_path/piecewise_poly_path.cpp#L219)

```cpp
Vector PiecewisePolyPath::eval_single(value_type pos, int order) const {
  // 1. 二分查找所在线段（O(log N)）
  size_t seg_index = findSegmentIndex(pos);

  // 2. 取预计算的对应阶导数系数矩阵
  //    order=0 → m_coefficients，order=1 → m_coefficients_1，order=2 → m_coefficients_2
  auto coeff = getCoefficient(seg_index, order);

  // 3. Horner 方法求多项式值（对所有 D 个自由度同时计算）
  //    对于三次多项式：c[0]*dt³ + c[1]*dt² + c[2]*dt + c[3]
  //    逐幂求和（power 从 0 到 m_degree，对应 dt^(degree-power)）
  Vector v(m_dof);
  v.setZero();
  for (int power = 0; power < m_degree + 1; power++) {
    // coeff.row(power) 是 (1×D) 行向量，代表第 power 项所有自由度的系数
    v += coeff.row(power) * pow(pos - m_breakpoints[seg_index], m_degree - power);
    //                      ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
    //                      dt^(degree-power)：power=0 时 dt^3，power=3 时 dt^0
  }
  return v;
}
```

#### 导数系数预计算

**文件**：[src/toppra/geometric_path/piecewise_poly_path.cpp:275](src/toppra/geometric_path/piecewise_poly_path.cpp#L275)

```cpp
// 多项式求导：[a₀, a₁, a₂, a₃] → 微分后 [3a₀, 2a₁, a₂, 0]
// 即：d/ds [a₀*dt³ + a₁*dt² + a₂*dt + a₃] = 3a₀*dt² + 2a₁*dt + a₂
Matrix differentiateCoefficients(const Matrix& coefficients) {
  Matrix deriv(coefficients.rows(), coefficients.cols());
  deriv.setZero();
  // deriv.row(i) = coefficients.row(i-1) * (degree - i + 1)
  // 即：第 i 行 = 原来第 i-1 行 × 该项的次数
  for (Eigen::Index i = 1; i < coefficients.rows(); i++)
    deriv.row(i) = coefficients.row(i - 1) * (coefficients.rows() - i);
  // 最后一行始终为 0（常数项微分为 0）
  return deriv;
}

void PiecewisePolyPath::computeDerivativesCoefficients() {
  // 一阶导数：对每段的原始系数矩阵求导
  for (size_t seg = 0; seg < m_coefficients.size(); seg++) {
    m_coefficients_1.push_back(differentiateCoefficients(m_coefficients[seg]));
    // 二阶导数：对一阶导数系数再求导
    m_coefficients_2.push_back(differentiateCoefficients(m_coefficients_1[seg]));
  }
}
```

#### 三次样条构造（`CubicSpline`）

**文件**：[src/toppra/geometric_path/piecewise_poly_path.cpp:105](src/toppra/geometric_path/piecewise_poly_path.cpp#L105)

通过求解三对角线性方程组确保 **C² 连续性**（位置、速度、加速度均连续）。

**数学推导**：

设第 $i$ 段三次多项式在两端点处的一阶导数（切线）为 $m_i$，则由连续性条件得到：

$$h_{i-1} m_{i-1} + 2(h_{i-1}+h_i)m_i + h_i m_{i+1} = 3\left(\frac{q_{i+1}-q_i}{h_i} - \frac{q_i-q_{i-1}}{h_{i-1}}\right)$$

其中 $h_i = t_{i+1} - t_i$，写成矩阵形式 $\mathbf{A}\mathbf{m} = \mathbf{B}$ 并求解。

```cpp
void computePPolyCoefficients(const Vectors& positions, const Vector& times,
                              const BoundaryCondFull& bc_type, Matrices& coefficients) {
  // h[i] = times[i+1] - times[i]（各段长度）
  Vector h(times.rows() - 1);
  for (auto i = 0u; i < h.rows(); i++) h(i) = times(i+1) - times(i);

  // ─── 构造三对角矩阵 A ──────────────────────────────────────────────────
  // 内部节点（1 到 N-1）的方程：h[i-1]*m[i-1] + 2(h[i-1]+h[i])*m[i] + h[i]*m[i+1] = B[i]
  Matrix A = Matrix::Zero(times.rows(), times.rows());
  for (auto i = 1u; i < A.rows() - 1; i++)
    A.row(i).segment(i-1, 3) << h(i-1), 2*(h(i-1)+h(i)), h(i);

  // ─── 构造右端向量 B（对每个自由度分别构造）────────────────────────────
  // B[j][i] = 3*(q[i+1,j] - q[i,j])/h[i] - 3*(q[i,j] - q[i-1,j])/h[i-1]
  // 这是 C² 连续性条件（两侧曲率相等）的离散形式
  Vectors B(positions.at(0).rows());
  for (auto i = 0u; i < B.size(); i++) {
    B[i].resize(times.rows());
    for (auto j = 1u; j < A.rows() - 1; j++)
      B[i](j) = 3*(positions[j+1](i) - positions[j](i))/h(j)
              - 3*(positions[j  ](i) - positions[j-1](i))/h(j-1);
  }

  // ─── 边界条件处理 ────────────────────────────────────────────────────────
  // 一阶边界（Clamped）：已知端点切线速度
  if (bc_type[0].order == 1) {
    A.row(0).segment(0, 2) << 2*h(0), h(0);
    // B[j][0] = 3*(q[1,j] - q[0,j])/h[0] - 3*bc.values[j]
    for (auto i = 0u; i < B.size(); i++)
      B[i](0) = 3*(positions[1](i) - positions[0](i))/h(0) - 3*bc_type[0].values(i);
  }
  // 二阶边界（Natural）：端点处加速度为零，即 m'(s₀) = 0 → A[0,0] = 2, B[0] = 0
  else if (bc_type[0].order == 2) {
    A(0, 0) = 2;
    for (auto i = 0u; i < B.size(); i++) B[i](0) = bc_type[0].values(i);
  }
  // bc_type[1]（末端）同理...

  // ─── 求解线性方程组 A*X = B ────────────────────────────────────────────
  // 对每个自由度 j 独立求解：A*m_j = B_j
  // colPivHouseholderQr()：列主元 QR 分解，数值稳定性好
  Vectors X(positions[0].rows());
  for (auto i = 0u; i < X.size(); i++)
    X[i] = A.colPivHouseholderQr().solve(B[i]);

  // ─── 由切线 m 计算三次多项式系数 ─────────────────────────────────────
  // 由 Hermite 插值公式：
  //   q(t) = c₀*(t-tᵢ)³ + c₁*(t-tᵢ)² + c₂*(t-tᵢ) + c₃
  // 联立端点条件 q(tᵢ)=pᵢ, q(tᵢ₊₁)=pᵢ₊₁, q'(tᵢ)=mᵢ, q'(tᵢ₊₁)=mᵢ₊₁ 解出：
  for (auto i = 0u; i < coefficients.size(); i++) {
    coefficients[i].resize(4, positions[0].rows());
    for (auto j = 0u; j < coefficients[i].cols(); j++) {
      coefficients[i](0,j) = (X[j](i+1) - X[j](i)) / (3*h(i));        // c₀ = (m_{i+1} - mᵢ)/(3h)
      coefficients[i](1,j) = X[j](i);                                   // c₁ = mᵢ
      coefficients[i](2,j) = (positions[i+1](j) - positions[i](j))/h(i)
                           - h(i)/3*(2*X[j](i) + X[j](i+1));           // c₂ = (p_{i+1}-pᵢ)/h - h/3*(2mᵢ+m_{i+1})
      coefficients[i](3,j) = positions[i](j);                           // c₃ = pᵢ
    }
  }
}
```

#### 三次 Hermite 样条构造（`CubicHermiteSpline`）

**文件**：[src/toppra/geometric_path/piecewise_poly_path.cpp:357](src/toppra/geometric_path/piecewise_poly_path.cpp#L357)

与 CubicSpline 的区别：用户**直接指定**每个节点处的速度（切线），不需要求解线性方程组，但**不保证 C² 连续性**（加速度可能不连续）。

```cpp
void PiecewisePolyPath::initAsHermite(const Vectors& positions,
                                       const Vectors& velocities,
                                       const std::vector<value_type> times) {
  for (std::size_t i = 0; i < times.size() - 1; i++) {
    Matrix c(4, m_dof);
    auto dt = times[i+1] - times[i];  // 段长

    // 由 Hermite 基函数计算系数（满足：q(0)=p_i, q(dt)=p_{i+1}, q'(0)=v_i, q'(dt)=v_{i+1}）
    c.row(3) = positions.at(i);         // 常数项 = p_i
    c.row(2) = velocities.at(i);        // 一次项 = v_i（即 q'(0) = v_i）

    // 由方程组（q(dt)=p_{i+1} 且 q'(dt)=v_{i+1}）解出高次项系数：
    // c₀ = (v_{i+1}*dt - 2*p_{i+1} + v_i*dt + 2*p_i) / dt³
    c.row(0) = (velocities.at(i+1).transpose() * dt
                - 2 * positions.at(i+1).transpose()
                + c.row(2) * dt
                + 2 * c.row(3)) / pow(dt, 3);

    // c₁ = (v_{i+1} - v_i - 3*c₀*dt²) / (2*dt)
    c.row(1) = (velocities.at(i+1).transpose()
                - c.row(2)
                - 3 * c.row(0) * dt * dt) / (2 * dt);

    m_coefficients.push_back(c);
  }
  computeDerivativesCoefficients();  // 预计算导数系数
}
```

---

## 7. 模块三：约束层

### 7.1 LinearConstraint 抽象基类

**文件**：[src/toppra/constraint.hpp](src/toppra/constraint.hpp)，[src/toppra/constraint.cpp](src/toppra/constraint.cpp)

```cpp
class LinearConstraint {
protected:
  Eigen::Index m_k;   // 不等式约束个数（g 向量的维度）
  Eigen::Index m_m;   // 辅助变量 v 的维度（= a, b, c 向量的维度）
  bool m_constantF;   // F、g 矩阵在所有网格点处是否相同
                      //   true  → F 和 g 只需存一份（加速度/力矩约束）
                      //   false → F 和 g 对每个点各不同（变化的限制）
  bool m_hasUbounds;  // 是否有对 u = ṡ̈ 的盒约束
  bool m_hasXbounds;  // 是否有对 x = ṡ² 的盒约束（速度约束使用此项）
  DiscretizationType m_discretizationType;  // Collocation 或 Interpolation（默认）

  // 子类必须实现：计算约束在各网格点处的系数
  virtual void computeParams_impl(const GeometricPath& path,
                                   const Vector& gridpoints,
                                   Vectors& a, Vectors& b, Vectors& c,
                                   Matrices& F, Vectors& g,
                                   Bounds& ubound, Bounds& xbound) = 0;
};
```

**`computeParams` 公共方法**（[src/toppra/constraint.cpp:187](src/toppra/constraint.cpp#L187)）：

```cpp
void LinearConstraint::computeParams(const GeometricPath& path, const Vector& gridpoints,
    Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g,
    Bounds& ubound, Bounds& xbound)
{
  allocateParams(gridpoints.size(), a, b, c, F, g, ubound, xbound);  // 分配内存

  if (m_discretizationType == Interpolation && hasLinearInequalities()) {
    // Interpolation 模式：先用 Collocation 计算，再做转换
    // 临时分配 Collocation 尺寸的数组（N+1 点，原始维度 m）
    Vectors a_col, b_col, c_col, g_col;
    Matrices F_col;
    allocateLinearPart(N, m_k, m_m, constantF(), a_col, b_col, c_col, F_col, g_col);
    computeParams_impl(path, gridpoints, a_col, b_col, c_col, F_col, g_col, ubound, xbound);
    // 转换：将每个节点的约束扩展为覆盖该节点前后两个端点（维度翻倍）
    collocationToInterpolate(gridpoints, constantF(),
        a_col, b_col, c_col, F_col, g_col,
        a, b, c, F, g);
  } else {
    // Collocation 模式：直接计算
    computeParams_impl(path, gridpoints, a, b, c, F, g, ubound, xbound);
  }
}
```

### 7.2 离散化方案：Collocation vs Interpolation

**文件**：[src/toppra/constraint.cpp:100](src/toppra/constraint.cpp#L100)

```
Collocation（配点法）：
  每个网格点 i 处只检查约束：F_i * (a_i*u + b_i*x + c_i) ≤ g_i
  变量维度：m（原始维度）
  优点：问题规模小，速度快
  缺点：约束仅在网格点处精确满足，区间内可能违反

Interpolation（插值法，默认）：
  每个节点 i 同时检查 i 和 i+1 两端的约束，维度翻倍为 2m
  扩展的 a, b, c：
    a_intp[i] = [a[i],  a[i+1] + 2*Δᵢ*b[i+1]]   ← 前半段用当前点，后半段用下一点并加入动态项
    b_intp[i] = [b[i],  b[i+1]              ]
    c_intp[i] = [c[i],  c[i+1]              ]
  
  扩展 F 矩阵（块对角形式）：
    F_intp = [[F,  0],
              [0,  F]]
  优点：更严格，数值精度更高
  缺点：变量维度翻倍，计算量略增
```

`collocationToInterpolate` 的关键扩展公式：

```cpp
// 后半部分的 a 系数需要加入动态修正项
// 原因：x_{i+1} = x_i + 2Δ_i u_i，所以在 i+1 处，等效的 a 系数要考虑到
//       a_intp[i].tail(m) = a[i+1] + 2*Δᵢ * b[i+1]
a_intp[i].head(m) = a_col[i];
if (i < N)
  a_intp[i].tail(m) = a_col[i+1] + 2 * deltas[i] * b_col[i+1];
else
  a_intp[N].tail(m) = a_col[N];  // 最后一点没有"下一点"
```

---

### 7.3 LinearJointVelocity 关节速度约束

**文件**：[src/toppra/constraint/linear_joint_velocity.cpp](src/toppra/constraint/linear_joint_velocity.cpp)

**数学推导**：

$$v_{lb} \leq \dot{q} = q'(s) \cdot \dot{s} \leq v_{ub}$$

对每个关节 $k$，除以 $q'_k(s)$（注意符号影响不等号方向）：

$$\dot{s} \in \left[\frac{v_{lb,k}}{q'_k(s)}, \frac{v_{ub,k}}{q'_k(s)}\right] \quad \text{（若 } q'_k > 0\text{）}$$

取所有关节约束的**交集**，再平方得 $x = \dot{s}^2$ 的上下界。

```cpp
void LinearJointVelocity::computeParams_impl(const GeometricPath& path,
    const Vector& gridpoints,
    Vectors&, Vectors&, Vectors&, Matrices&, Vectors&,  // a,b,c,F,g 不用（纯盒约束）
    Bounds&, Bounds& xbound)                             // 输出：x 的盒约束
{
  for (std::size_t i = 0; i < N_1; ++i) {
    computeVelocityLimits(gridpoints[i]);  // 可能更新 m_upper, m_lower（支持变化的限制）

    // 计算路径一阶导数 q'(s_i)
    Vector v = path.eval_single(gridpoints[i], 1);
    Vector v_inv = v.cwiseInverse();  // 逐元素取倒数

    // 初始化 ṡ 的上下界
    value_type sdmin = -m_maxsd;  // m_maxsd 是 ṡ 的最大绝对值（默认 ∞）
    value_type sdmax =  m_maxsd;

    for (Eigen::Index k = 0; k < ndofs; ++k) {
      if (v[k] > 0) {
        // q'_k > 0：不等号方向不变
        sdmax = std::min(m_upper[k] * v_inv[k], sdmax);  // ṡ ≤ v_ub / q'_k
        sdmin = std::max(m_lower[k] * v_inv[k], sdmin);  // ṡ ≥ v_lb / q'_k
      } else if (v[k] < 0) {
        // q'_k < 0：除以负数，不等号方向翻转
        sdmax = std::min(m_lower[k] * v_inv[k], sdmax);  // ṡ ≤ v_lb / q'_k（翻转后 lb 变上界）
        sdmin = std::max(m_upper[k] * v_inv[k], sdmin);  // ṡ ≥ v_ub / q'_k
      } else {
        // q'_k = 0：关节 k 在此处不运动
        // 若速度限制不包含 0，问题不可行
        if (m_upper[k] < 0 || m_lower[k] > 0)
          throw std::runtime_error("BoxConstraint is infeasible");
        // 否则此关节对 ṡ 没有约束，跳过
      }
    }

    // 将 ṡ 约束转化为 x = ṡ² 的约束
    xbound[i][0] = 0;
    if (sdmin > 0) xbound[i][0] = sdmin * sdmin;  // 若下界为正，x_lb = sdmin²
    xbound[i][1] = sdmax * sdmax;                  // x_ub = sdmax²
  }
}
```

---

### 7.4 LinearJointAcceleration 关节加速度约束

**文件**：[src/toppra/constraint/linear_joint_acceleration.cpp](src/toppra/constraint/linear_joint_acceleration.cpp)

**数学推导**：

$$a_{lb} \leq \ddot{q} = q'(s)u + q''(s)x \leq a_{ub}$$

写成标准形式 $\mathbf{a}_i u + \mathbf{b}_i x + \mathbf{c}_i = v = \ddot{q}$，然后 $Fv \leq g$：

$$F = \begin{bmatrix}I \\ -I\end{bmatrix} \in \mathbb{R}^{2n \times n}, \quad g = \begin{bmatrix}a_{ub} \\ -a_{lb}\end{bmatrix} \in \mathbb{R}^{2n}$$

等价于：$\ddot{q} \leq a_{ub}$ 且 $-\ddot{q} \leq -a_{lb}$，即 $a_{lb} \leq \ddot{q} \leq a_{ub}$。

```cpp
void LinearJointAcceleration::computeParams_impl(const GeometricPath& path,
    const Vector& times, Vectors& a, Vectors& b, Vectors& c,
    Matrices& F, Vectors& g, Bounds&, Bounds&)
{
  Eigen::Index ndofs(nbVariables());

  // ─── 构造常量矩阵 F 和 g（所有网格点共用，constantF=true）────────────────
  // F = [I ; -I]：上半部分是单位矩阵，下半部分是负单位矩阵
  Matrix& _F = F[0];
  _F.topRows(ndofs).setIdentity();        // 上半：I（对应 v ≤ a_ub）
  _F.bottomRows(ndofs).setZero();
  _F.bottomRows(ndofs).diagonal().setConstant(-1);  // 下半：-I（对应 -v ≤ -a_lb）

  // g = [a_ub ; -a_lb]
  Vector& _g = g[0];
  _g.head(ndofs) =  m_upper;   // 上半：a_ub
  _g.tail(ndofs) = -m_lower;   // 下半：-a_lb

  // ─── 对每个网格点计算路径导数 ────────────────────────────────────────────
  for (std::size_t i = 0; i < N_1; ++i) {
    a[i] = path.eval_single(times[i], 1);   // a_i = q'(s_i)，维度 (ndofs,)
    b[i] = path.eval_single(times[i], 2);   // b_i = q''(s_i)，维度 (ndofs,)
    c[i].setZero();                          // c_i = 0（无常数偏置）
    // 含义：在第 i 点，ddq = a[i]*u + b[i]*x + c[i] = q'(s)*u + q''(s)*x
  }
}
```

---

### 7.5 JointTorque 关节力矩约束

**文件**：[src/toppra/constraint/joint_torque.cpp](src/toppra/constraint/joint_torque.cpp)

**数学推导**：

由机器人动力学方程（牛顿-欧拉方程）：

$$\tau = M(q)\ddot{q} + C(q,\dot{q})\dot{q} + G(q) + f_c(q,\dot{q})$$

代入运动学关系 $\dot{q} = q'(s)\dot{s}$，$\ddot{q} = q'(s)\ddot{s} + q''(s)\dot{s}^2$：

$$\tau = \underbrace{M(q)q'(s)}_{\mathbf{a}_i}u + \underbrace{M(q)q''(s) + C(q, q'(s)\dot{s})q'(s)}_{\mathbf{b}_i}x + \underbrace{G(q) + f_c(q,0)}_{\mathbf{c}_i}$$

通过三次逆动力学调用提取各项：

```cpp
void JointTorque::computeParams_impl(const GeometricPath& path,
    const Vector& times, Vectors& a, Vectors& b, Vectors& c,
    Matrices& F, Vectors& g, Bounds&, Bounds&)
{
  // F = [I; -I], g = [tau_ub; -tau_lb]（与加速度约束相同结构）
  F[0].topRows(ndofs).setIdentity();
  F[0].bottomRows(ndofs).diagonal().setConstant(-1);
  g[0].head(ndofs) =  m_upper;
  g[0].tail(ndofs) = -m_lower;

  Vector zero = Vector::Zero(ndofs);
  for (std::size_t i = 0; i < N; ++i) {
    Vector cfg = path.eval_single(times[i], 0);   // q(s_i)：关节位置
    Vector vel = path.eval_single(times[i], 1);   // q'(s_i)：路径导数
    Vector acc = path.eval_single(times[i], 2);   // q''(s_i)：路径二阶导

    // 1. 提取常数项 c_i = tau(q, vel=0, acc=0) = G(q)（重力项）
    computeInverseDynamics(cfg, zero, zero, c[i]);

    // 2. 提取 a_i = tau(q, vel=0, acc=vel) - c_i = M(q)*q'(s)
    //    注意：传入 vel 作为 acc 参数，得到 M(q)*q'(s)（惯性矩阵×速度方向）
    computeInverseDynamics(cfg, zero, vel, a[i]);
    a[i] -= c[i];   // 减去重力项，只保留惯性项

    // 3. 提取 b_i = tau(q, vel, acc) - c_i = M(q)*q''(s)*ṡ² + C(q,ṡ*q')*q'*ṡ² ...
    //    （注意：这里 x=ṡ²=1 时的值，实际使用时乘以 x）
    computeInverseDynamics(cfg, vel, acc, b[i]);
    b[i] -= c[i];   // 减去重力项

    // 4. 加入摩擦力（如果有）：f_c = sign(q') * friction_coeff
    if (m_frictionCoeffs.size() > 0)
      c[i].array() += vel.array().sign() * m_frictionCoeffs.array();
  }
}
```

**Pinocchio 实现**（[src/toppra/constraint/joint_torque/pinocchio.hpp](src/toppra/constraint/joint_torque/pinocchio.hpp)）：

```cpp
template<typename Model>
class Pinocchio : public JointTorque {
  void computeInverseDynamics(const Vector& q, const Vector& v, const Vector& a,
                               Vector& tau) override {
    // 使用 pinocchio::rnea()（递归牛顿-欧拉算法）计算逆动力学
    tau = pinocchio::rnea(m_model, m_data, q, v, a);
  }
  pinocchio::Model m_model;
  pinocchio::Data  m_data;
};
```

---

### 7.6 CartesianVelocityNorm 笛卡尔速度范数约束

**文件**：[src/toppra/constraint/cartesian_velocity_norm.cpp](src/toppra/constraint/cartesian_velocity_norm.cpp)

**数学推导**：

末端执行器速度 $v_{ee} = J(q)\dot{q} = J(q)q'(s)\dot{s}$，约束其加权范数：

$$v_{ee}^T S v_{ee} = (Jq'(s)\dot{s})^T S (Jq'(s)\dot{s}) = \underbrace{(Jq'(s))^T S (Jq'(s))}_{\mathbf{b}_i} \cdot x \leq \text{limit}$$

因此 $\mathbf{a}_i = 0$，$\mathbf{b}_i$ 为标量，$\mathbf{c}_i = 0$，$F = 1$，$g = \text{limit}$。

```cpp
void CartesianVelocityNorm::computeParams_impl(const GeometricPath& path,
    const Vector& gridpoints, Vectors& a, Vectors& b, Vectors& c,
    Matrices& F, Vectors& g, Bounds&, Bounds&)
{
  // F = I（标量 1），g = limit
  if (constantF()) {
    F[0].setIdentity();
    g[0][0] = m_limit;
  }

  for (std::size_t i = 0; i < N_1; ++i) {
    computeVelocityLimit(gridpoints[i]);  // 可选：更新时变的速度限制

    // q：配置（如含四元数时维度可能与 qdot 不同）
    // qdot = q'(s_i)：路径一阶导数，维度 = 关节自由度数
    Vector q    = path.eval_single(gridpoints[i], 0);
    Vector qdot = path.eval_single(gridpoints[i], 1);

    // v：6D 末端速度（由 Pinocchio 子类计算：v = J(q)*qdot）
    Vector v(6), S_v(6);
    computeVelocity(q, qdot, v);

    // 计算加权范数系数：b_i = v^T * S * v = ||v||_S²
    // 当路径速度为 ṡ 时，实际速度 = v*ṡ，范数 = b_i * ṡ² = b_i * x
    S_v = m_S * v;                        // S_v = S * v（6×6 矩阵乘以 6D 向量）
    a[i].setZero();                        // u 的系数为 0
    b[i].noalias() = v.transpose() * S_v; // b_i = v^T * S * v（标量，存为 1D 向量）
    c[i].setZero();                        // 无常数偏置

    // 当速度限制随位置变化时，每点单独设置 F 和 g
    if (!constantF()) {
      F[i].setIdentity();
      g[i][0] = m_limit;
    }
  }
}
```

---

## 8. 模块四：求解器层

### 8.1 Solver 基类与工厂方法

**文件**：[src/toppra/solver.hpp](src/toppra/solver.hpp)，[src/toppra/solver.cpp](src/toppra/solver.cpp)

```cpp
// 工厂方法：按优先级（qpOASES > GLPK > Seidel）选择求解器
// 优先级依据：qpOASES 支持热启动，对序列 LP/QP 最高效；GLPK 次之；Seidel 内置
SolverPtr Solver::createDefault() {
#ifdef BUILD_WITH_qpOASES
  return std::make_shared<solver::qpOASESWrapper>();
#elif BUILD_WITH_GLPK
  return std::make_shared<solver::GLPKWrapper>();
#else
  return std::make_shared<solver::Seidel>();  // 总是可用的内置实现
#endif
}

// initialize()：遍历所有约束，计算并存储各网格点处的约束系数
void Solver::initialize(const LinearConstraintPtrs& constraints,
                         const GeometricPathPtr& path, const Vector& times)
{
  m_N = times.size() - 1;       // 阶段数 = 网格点数 - 1
  m_nV = 2;                      // 优化变量个数：只有 u 和 x（TOPPRA 核心假设）
  m_deltas = times.tail(m_N) - times.head(m_N);  // Δᵢ = sᵢ₊₁ - sᵢ

  for (std::size_t c = 0; c < constraints.size(); ++c) {
    LinearConstraint* lin = constraints[c].get();

    // 有线性不等式约束：存储 a, b, c, F, g
    if (lin->hasLinearInequalities()) {
      m_constraintsParams.lin.emplace_back();
      // 调用约束的 computeParams()，填入参数
      lin->computeParams(*path, times,
          lparam->a, lparam->b, lparam->c, lparam->F, lparam->g,
          bparam->u, bparam->x);
    }

    // 有盒约束：存储 u 的上下界和 x 的上下界
    if (lin->hasUbounds() || lin->hasXbounds()) {
      m_constraintsParams.box.emplace_back();
      // ...
    }
  }
}
```

**内部数据结构**：

```cpp
struct LinearConstraintParams {
  int cid;       // 约束在 m_constraints 中的索引
  Vectors a, b, c, g;  // 每个网格点处的向量（大小 N+1 或 1）
  Matrices F;          // 每个网格点处的矩阵（大小 N+1 或 1，取决于 constantF）
};

struct BoxConstraintParams {
  int cid;
  Bounds u;  // u 的 [lb, ub]，大小 N+1
  Bounds x;  // x 的 [lb, ub]，大小 N+1
};
```

---

### 8.2 Seidel 2D LP 求解器详解

**文件**：[src/toppra/solver/seidel.hpp](src/toppra/solver/seidel.hpp)，[src/toppra/solver/seidel.cpp](src/toppra/solver/seidel.cpp)，[src/toppra/solver/seidel-internal.hpp](src/toppra/solver/seidel-internal.hpp)

#### Seidel 类的成员变量

```cpp
class Seidel : public Solver {
  MatricesX3 m_A;         // m_A[i]：第 i 个节点的约束矩阵，形状 (nC, 3)
                           // 每行 [a_u, a_x, const]，约束 a_u*u + a_x*x + const ≤ 0
  MatrixX2 m_low, m_high; // m_low[i] = [u_min, x_min]，m_high[i] = [u_max, x_max]
                           // 形状均为 (N+1, 2)

  MatrixX3 m_A_ordered;   // 重排后的约束矩阵（热启动时活跃约束置前）
  MatrixX2 m_A_1d;        // 1D 子问题的约束矩阵（复用，避免每次分配）
  std::vector<int> m_index_map;         // 重排索引映射（用于追踪活跃约束原始编号）
  std::array<int, 2> m_active_c_up;    // 上界求解器的活跃约束（热启动缓存）
  std::array<int, 2> m_active_c_down;  // 下界求解器的活跃约束（热启动缓存）
};
```

#### Seidel::initialize()

**文件**：[src/toppra/solver/seidel.cpp:204](src/toppra/solver/seidel.cpp#L204)

将所有约束预转化为统一的 $A [u, x, 1]^T \leq 0$ 形式：

```cpp
void Seidel::initialize(const LinearConstraintPtrs& constraints,
                         const GeometricPathPtr& path, const Vector& times)
{
  Solver::initialize(constraints, path, times);
  assert(nbVars() == 2);  // Seidel 只支持 2 个优化变量（u 和 x）

  // 计算总约束行数 nC：2 个动态约束（状态转移） + 各线性约束的行数
  // 2 行动态约束：-2Δu - x + x_next_min ≤ 0 和 2Δu + x - x_next_max ≤ 0
  int nC = 2;
  for (const auto& linParam : m_constraintsParams.lin)
    nC += linParam.F[0].rows();  // 每个线性约束的不等式个数

  // 初始化约束矩阵（每个节点 i 一个 nC×3 矩阵）
  m_A.assign(N+1, MatrixX3::Zero(nC, 3));

  // 初始化盒约束边界（默认无穷大/无穷小）
  m_low  = MatrixX2::Constant(N+1, 2, -seidel::infinity);
  m_high = MatrixX2::Constant(N+1, 2,  seidel::infinity);

  // ─── 填充线性约束系数 ─────────────────────────────────────────────────
  int cur_index = 2;  // 前 2 行保留给动态约束
  for (const auto& p : m_constraintsParams.lin) {
    auto nC_ = p.F[0].rows();
    const bool identical = (p.F.size() == 1);  // F 是否所有节点相同
    for (int i = 0; i < N+1; ++i) {
      int k = (identical ? 0 : i);  // constantF 时只用 F[0]
      // 将 F*(a*u + b*x + c) ≤ g 转化为 Fa*u + Fb*x + (Fc-g) ≤ 0
      m_A[i].middleRows(cur_index, nC_) <<
        p.F[k] * p.a[i],           // u 的系数：F * a[i]
        p.F[k] * p.b[i],           // x 的系数：F * b[i]
        p.F[k] * p.c[i] - p.g[k]; // 常数项：F * c[i] - g
    }
    cur_index += nC_;
  }

  // ─── 填充盒约束边界（取所有盒约束的交集）────────────────────────────
  for (const auto& p : m_constraintsParams.box) {
    for (int i = 0; i < N+1; ++i) {
      if (!p.u.empty()) {
        m_low (i, 0) = std::max(m_low (i, 0), p.u[i][0]);  // u 的下界取最大值（取交集）
        m_high(i, 0) = std::min(m_high(i, 0), p.u[i][1]);  // u 的上界取最小值
      }
      if (!p.x.empty()) {
        m_low (i, 1) = std::max(m_low (i, 1), p.x[i][0]);  // x 的下界
        m_high(i, 1) = std::min(m_high(i, 1), p.x[i][1]);  // x 的上界
      }
    }
  }

  // 预分配 1D LP 工作矩阵（大小固定，避免运行时重复分配）
  m_A_1d = MatrixX2::Zero(nC + 4, 2);  // +4 为 4 个盒约束的 1D 投影预留空间
  m_index_map.resize(nC, 0);

  // 热启动缓存初始化为无效（-1）
  m_active_c_up.fill(-1);
  m_active_c_down.fill(-1);
}
```

#### Seidel::solveStagewiseOptim()

**文件**：[src/toppra/solver/seidel.cpp:270](src/toppra/solver/seidel.cpp#L270)

```cpp
bool Seidel::solveStagewiseOptim(std::size_t i,
    const Matrix& H, const Vector& g,
    const Bound& x, const Bound& xNext, Vector& solution)
{
  if (H.size() > 0)
    throw std::invalid_argument("Seidel can only solve LPs.");  // 不支持二次规划

  // ─── 1. 设置变量盒约束 ─────────────────────────────────────────────────
  Vector2 low  (m_low.row(i));   // 从预计算的盒约束取本节点的下界
  Vector2 high (m_high.row(i));

  // 当前节点 x 的约束：max(预存下界, 外部传入 x_min)
  low[1]  = std::max(low[1],  x[0]);  // x 的盒约束下界
  high[1] = std::min(high[1], x[1]); // x 的盒约束上界

  // ─── 2. 设置动态约束（前 2 行）──────────────────────────────────────────
  if (i < N) {
    value_type delta = deltas()[i];  // Δᵢ = sᵢ₊₁ - sᵢ
    // 动态约束 1：x_next_min ≤ x + 2Δu，即 -2Δu - x + x_next_min ≤ 0
    // 写为 A[i][0] = [-2Δ, -1, x_next_min]：(-2Δ)*u + (-1)*x + x_next_min ≤ 0
    if (xNext[0] <= -seidel::infinity)
      m_A[i].row(0) << 0, 0, -1;   // 无下界：用 0 ≤ 1（永远成立的虚约束）
    else
      m_A[i].row(0) << -2*delta, -1, xNext[0];

    // 动态约束 2：x + 2Δu ≤ x_next_max，即 2Δu + x - x_next_max ≤ 0
    if (xNext[1] >= seidel::infinity)
      m_A[i].row(1) << 0, 0, -1;   // 无上界
    else
      m_A[i].row(1) << 2*delta, 1, -xNext[1];
  } else {
    // 最后一个节点（i = N），没有"下一个节点"，动态约束置为永远满足
    m_A[i].topLeftCorner<2,2>().setZero();
    m_A[i].topRightCorner<2,1>().setConstant(-1);  // [0,0,-1]：0*u + 0*x - 1 ≤ 0，恒成立
  }

  // ─── 3. 目标函数（Seidel 求最大，目标取负）────────────────────────────
  // Solver 接口是 min g^T [u,x]，Seidel 内部求 max v^T [u,x]
  // 所以 v = -g（取前 2 个分量，分别对应 u 和 x）
  RowVector2 v(-g.head<2>());

  // ─── 4. 热启动：将上次的活跃约束置于约束列表前部 ──────────────────────
  // 直觉：相邻节点的最优解通常有相同的活跃约束，预先排序可加速算法收敛
  // g[1] > 0 表示最小化 x（对应求可控集下界），否则最大化 x（对应求上界）
  bool upper = (g[1] > 0);
  auto& active_c = (upper ? m_active_c_up : m_active_c_down);

  if (active_c[0] != -1) {
    // 将缓存的活跃约束（2 个）移到 m_A_ordered 的前两行
    m_index_map[0] = active_c[1];
    m_index_map[1] = active_c[0];
    m_A_ordered.topRows<2>() << m_A[i].row(active_c[1]),
                                m_A[i].row(active_c[0]);
    // 其余约束按原顺序排列
    for (int k = 0, cur_row = 2; k < m_A[i].rows(); ++k)
      if (k != active_c[0] && k != active_c[1]) {
        m_index_map[cur_row] = k;
        m_A_ordered.row(cur_row++) = m_A[i].row(k);
      }
  } else {
    // 无热启动缓存，保持原顺序
    for (int k = 0; k < m_A[i].rows(); ++k) m_index_map[k] = k;
    m_A_ordered = m_A[i];
  }

  // ─── 5. 调用 2D LP 核心求解器 ───────────────────────────────────────────
  seidel::LpSol lpsol = seidel::solve_lp2d(v, m_A[i], low, high, m_A_1d);

  if (lpsol.feasible) {
    solution = lpsol.optvar;  // 最优解 [u*, x*]
    // 更新热启动缓存（记录本次活跃约束）
    if (lpsol.active_c[0] < 0 || lpsol.active_c[1] < 0)
      active_c = {-1, -1};   // 某个约束是无界的（盒约束），不缓存
    else
      for (int k = 0; k < 2; ++k)
        active_c[k] = m_index_map[lpsol.active_c[k]];  // 通过 index_map 还原原始索引
    return true;
  }
  return false;  // 不可行
}
```

#### 2D LP 核心算法：`solve_lp2d`

**文件**：[src/toppra/solver/seidel-internal.hpp](src/toppra/solver/seidel-internal.hpp)（声明）和 [src/toppra/solver/seidel.cpp:50](src/toppra/solver/seidel.cpp#L50)（实现）

**问题形式**：
$$\max_{u,x} \; v^T [u, x]^T \quad \text{s.t.} \quad A[u, x, 1]^T \leq 0, \; lb \leq [u,x] \leq ub$$

**算法（Seidel 增量法）**：

```cpp
LpSol solve_lp2d(const RowVector2& v, const MatrixX3& A,
    const Vector2& low, const Vector2& high, MatrixX2& A_1d)
{
  // ─── 处理退化情况：某个变量的盒约束上下界相等或矛盾 ────────────────────
  for (int i = 0; i < 2; ++i) {
    if (low[i] > high[i]) {
      if (/* 差值超出容差 */) return INFEASIBLE;
      // 变量 i 被固定为均值，降维为 1D LP
      int j = 1 - i;
      sol.optvar[i] = (low[i] + high[i]) / 2;
      // 将变量 i 代入所有约束，转化为关于变量 j 的 1D LP
      A_1d.topRows(nrows) << A.col(j), A.col(2) + sol.optvar[i] * A.col(i);
      LpSol1d sol_1d = solve_lp1d({v[j], 0.}, A_1d.topRows(nrows+2));
      // ...
    }
  }

  // ─── 初始解：仅基于盒约束的最优角点 ─────────────────────────────────────
  // 对每个维度，沿目标函数方向取极值（v[i]>0 取上界，否则取下界）
  for (int i = 0; i < 2; ++i) {
    cur_optvar[i]   = v[i] > 0 ? high[i] : low[i];
    sol.active_c[i] = v[i] > 0 ? HIGH(i) : LOW(i);
  }

  // ─── 逐一处理线性约束 ────────────────────────────────────────────────────
  for (int i = 0; i < nrows; ++i) {
    // 检查当前最优解是否满足第 i 个约束
    if (value(A.row(i), cur_optvar) < ABS_TOLERANCE)
      continue;  // 满足，跳过
    // 第 i 个约束被违反，新的最优解必须在约束边界上
    sol.active_c[0] = i;

    // ─── 将所有约束投影到第 i 个约束所定义的直线上 ──────────────────────
    // 第 i 个约束的边界是直线 A[i,0]*u + A[i,1]*x + A[i,2] = 0
    //
    // 求原点在直线上的投影 zero_prj（用于参数化直线上的点）：
    //   投影 = (1/(a²+b²)) * [-c*a, -c*b]
    Vector2 zero_prj(A.row(i).head<2>());
    zero_prj *= -A(i,2) / zero_prj.squaredNorm();

    // 直线的切线方向（垂直于法向量 [a, b]）
    Vector2 d_tan{-A(i,1), A(i,0)};  // [a,b]^⊥ = [-b, a]

    // 1D LP 的目标方向（将 2D 目标投影到切线方向）
    Vector2 v_1d{v * d_tan, 0};

    // 将前 i 个约束投影到 1D（用 project_linear_constraint）
    for (int j = 0; j < i; ++j)
      internal::project_linear_constraint(A.row(j), d_tan, zero_prj, A_1d.row(j));
    // 将 4 个盒约束也投影到 1D
    internal::project_linear_constraint({-1., 0., low[0]},   d_tan, zero_prj, A_1d.row(i));
    internal::project_linear_constraint({ 1., 0., -high[0]}, d_tan, zero_prj, A_1d.row(i+1));
    internal::project_linear_constraint({ 0.,-1., low[1]},   d_tan, zero_prj, A_1d.row(i+2));
    internal::project_linear_constraint({ 0., 1., -high[1]}, d_tan, zero_prj, A_1d.row(i+3));

    // 求解 1D LP
    LpSol1d sol_1d = solve_lp1d(v_1d, A_1d.topRows(4+i));
    if (!sol_1d.feasible) return INFEASIBLE;

    // 将 1D 最优解映射回 2D 空间：x* = zero_prj + t* * d_tan
    cur_optvar = zero_prj + sol_1d.optvar * d_tan;
  }

  sol.feasible = true;
  sol.optvar   = cur_optvar;
  sol.optval   = v * cur_optvar;
  return sol;
}
```

**约束投影** (`project_linear_constraint`)：

将 2D 约束 $a_j u + b_j x + c_j \leq 0$ 投影到参数化为 $[u,x] = \text{zero\_prj} + t \cdot d_{tan}$ 的 1D 空间：

$$\underbrace{[a_j, b_j] \cdot d_{tan}}_{1D \; a_{coeff}} \cdot t + \underbrace{[a_j, b_j] \cdot \text{zero\_prj} + c_j}_{1D \; b_{coeff}} \leq 0$$

```cpp
inline void project_linear_constraint(const Eigen::MatrixBase<Derived>& Aj,
    const Vector2& d_tan, const Vector2& zero_prj, ...)
{
  Aj_1d << Aj.template head<2>() * d_tan,   // 投影后的 a（t 的系数）
           value(Aj, zero_prj);              // 投影后的 b（常数项）
}
```

#### 1D LP 算法：`solve_lp1d`

**文件**：[src/toppra/solver/seidel-internal.hpp:76](src/toppra/solver/seidel-internal.hpp#L76)

```cpp
// 问题：max v[0]*x + v[1]，s.t. A*[x,1]^T ≤ 0
// 等价于：求满足所有约束的 x 中，使 v[0]*x 最大/最小的点
template<typename Derived>
LpSol1d solve_lp1d(const RowVector2& v, const Eigen::MatrixBase<Derived>& A)
{
  // 初始可行域：(-∞, +∞)
  value_type cur_min = -infinity, cur_max = infinity;

  for (int i = 0; i < A.rows(); ++i) {
    // 第 i 个约束：a[i]*x + b[i] ≤ 0
    value_type ai = A(i,0), bi = A(i,1);

    // 检查约束是否不可行（当 |a[i]| 极小但 b[i] > 0 时）
    // 判断条件：b[i] * REL_TOLERANCE > |a[i]|（即 b[i] >> |a[i]|，约束等价于 0 ≤ b[i]>0，不可行）
    if (bi * REL_TOLERANCE > std::abs(ai)) {
      if (std::abs(ai) == 0.0 && bi < ABS_TOLERANCE)
        continue;  // a=0, b 接近 0，视为满足（数值容差）
      return INFEASIBLE_1D;  // 明显不可行
    }

    if (ai > 0) {
      // a > 0：约束变为 x ≤ -b/a，更新上界
      if (ai * cur_max + bi > 0)  // 当前上界不满足约束时才更新
        cur_max = std::min(-bi/ai, cur_max);
        active_c_max = i;
    } else if (ai < 0 && ai * cur_min + bi > 0) {
      // a < 0：约束变为 x ≥ -b/a（除以负数翻转），更新下界
      cur_min = std::max(-bi/ai, cur_min);
      active_c_min = i;
    }
    // ai = 0 且 bi ≤ 0：约束 0 ≤ bi ≤ 0，恒满足，跳过
  }

  // 数值容差处理：上下界极接近时认为区间非空
  if (cur_max < cur_min && cur_min - cur_max < 2 * ABS_TOLERANCE) {
    cur_min -= ABS_TOLERANCE;
    cur_max += ABS_TOLERANCE;
  }

  // 检查可行性
  if (cur_min > cur_max + max(...) * REL_TOLERANCE || ...) return INFEASIBLE_1D;

  // 返回最优解
  if (v[0] == 0) {
    // 目标函数无关 x，返回区间内任意合法点
    return { true, (cur_min+cur_max)/2, ... };
  }
  if (v[0] > 0) return { true, cur_max, active_c_max };  // 最大化：取上界
  else          return { true, cur_min, active_c_min };  // 最小化：取下界
}
```

---

## 9. 模块五：算法层

### 9.1 初始化流程

**文件**：[src/toppra/algorithm.cpp:138](src/toppra/algorithm.cpp#L138)

```cpp
void PathParametrizationAlgorithm::initialize() {
  m_errorStream = std::stringstream();  // 重置错误信息
  if (m_initialized) return;           // 避免重复初始化
  if (!m_solver) throw std::logic_error("You must set a solver first.");

  Bound I(m_path->pathInterval());  // 路径有效范围 [s_start, s_end]

  // ─── 网格点设置（三种来源）───────────────────────────────────────────────
  if (m_data.gridpoints.size() == 0) {
    if (m_N == 0) {
      // m_N=0：自动生成网格（调用路径的自适应算法）
      m_data.gridpoints = m_path->proposeGridpoints();
      m_N = m_data.gridpoints.size() - 1;
    } else {
      // 默认：N+1 个均匀分布的网格点
      m_data.gridpoints = Vector::LinSpaced(m_N + 1, I(0), I(1));
    }
  } else if (m_data.gridpoints.size() != m_N + 1) {
    throw std::invalid_argument("number of gridpoints does not match attribute N.");
  }

  // ─── 分配结果数组 ──────────────────────────────────────────────────────────
  auto s = m_data.gridpoints.size();
  m_data.parametrization.resize(s);         // 最优路径速度序列 x_i*
  m_data.controllable_sets.resize(s, 2);    // 可控集 [x_min, x_max]，(N+1) × 2
  m_data.feasible_sets.resize(s, 2);        // 可行集（按需计算）

  // ─── 求解器初始化（计算所有约束参数）────────────────────────────────────
  m_solver->initialize(m_constraints, m_path, m_data.gridpoints);
  m_initialized = true;
}
```

### 9.2 后向传播：可控集计算

**文件**：[src/toppra/algorithm.cpp:28](src/toppra/algorithm.cpp#L28)

```cpp
ReturnCode PathParametrizationAlgorithm::computeControllableSets(const Bound& vel_ends) {
  // g 向量的含义：min g^T [u, x] 中的线性系数
  // g_upper = [1e-9, -1]：目标 ≈ min(-x)，即 max(x)，求可控集上界
  // g_lower = [-1e-9, 1]：目标 ≈ min(x)，求可控集下界
  Vector g_upper{2}, g_lower{2}, solution;
  g_upper << 1e-9, -1;   // max x（求上界）
  g_lower << -1e-9, 1;   // min x（求下界）

  // 终点：速度约束直接来自 vel_ends 参数（vel_end²）
  m_data.controllable_sets.row(m_N) = vel_ends.cwiseAbs2();

  Matrix H;  // 空矩阵，表示 LP（非 QP）
  Bound x(m_initXBound);   // x 的初始约束（[0, 100]，防止数值问题）

  // 从 i = N-1 倒退到 0
  for (std::size_t i = m_N - 1; i != (std::size_t)-1; i--) {
    // x_next 的范围就是下一个节点的可控集（刚刚计算完）
    Bound x_next = m_data.controllable_sets.row(i + 1);

    // ─── 求可控集上界：max x_i s.t. x_{i+1} ∈ K_{i+1} ────────────────────
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_upper, x, x_next, solution);
    if (!solver_ret) {
      // 记录错误信息并返回失败状态
      m_errorStream << "Failed to compute controllable set, upper problem, at idx " << i << "\n";
      return ReturnCode::ERR_FAIL_CONTROLLABLE;
    }
    m_data.controllable_sets(i, 1) = solution[1];  // solution[1] = x 的最优值

    // ─── 求可控集下界：min x_i s.t. x_{i+1} ∈ K_{i+1} ────────────────────
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_lower, x, x_next, solution);
    if (!solver_ret) {
      m_errorStream << "Failed to compute controllable set, lower problem, at idx " << i << "\n";
      return ReturnCode::ERR_FAIL_CONTROLLABLE;
    }
    // 确保下界非负（x = ṡ² ≥ 0）
    m_data.controllable_sets(i, 0) = std::max(0.0, solution[1]);
  }
  return ReturnCode::OK;
}
```

**注意**：使用 `(std::size_t)-1` 作为循环结束条件（无符号整数溢出绕回），这是 C++ 中对无符号整数倒序循环的惯用写法。

### 9.3 前向传播：TOPPRA 前向扫描

**文件**：[src/toppra/algorithm/toppra.cpp:15](src/toppra/algorithm/toppra.cpp#L15)

```cpp
ReturnCode TOPPRA::computeForwardPass(value_type vel_start) {
  // 目标：min(-2Δᵢu - x)，即 max(2Δᵢu + x) = max(x_{i+1})（最大化下一步速度）
  // 写成 min g^T [u,x]，其中 g = [-2Δᵢ, -1]
  Vector g_upper{2}, solution{2};
  Matrix H;  // 空，表示 LP
  auto deltas = m_solver->deltas();  // Δᵢ 数组

  // 初始化起点速度
  m_data.parametrization(0) = vel_start;  // x_0 = vel_start² = ṡ_0²

  for (std::size_t i = 0; i < m_data.parametrization.size() - 1; i++) {
    // ─── 构造目标函数 g = [-2Δᵢ, -1] ─────────────────────────────────────
    // 等价于 max(2Δᵢu + x) = max(x + 2Δᵢu) = max(x_{i+1})
    g_upper << -2 * deltas(i), -1;

    // ─── 设置当前状态约束 ──────────────────────────────────────────────────
    x.setConstant(m_data.parametrization(i));  // x 被固定为当前已知值
    x_next = m_data.controllable_sets.row(i + 1);  // 下一步的可达范围

    // ─── 求解当前阶段的最优控制 ────────────────────────────────────────────
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_upper, x, x_next, solution);
    if (!solver_ret) {
      m_errorStream << "Forward pass failed at idx " << i << "\n";
      return ReturnCode::ERR_FAIL_FORWARD_PASS;
    }

    // ─── 计算下一步速度，并截断到可控集范围内 ────────────────────────────
    // 理论值：x_{i+1} = x_i + 2*Δᵢ*u*
    // 截断原因：数值误差可能使计算值略微超出可控集，clamp 保证后续可行性
    m_data.parametrization(i + 1) =
      std::min(m_data.controllable_sets(i+1, 1),   // 上界
        std::max(m_data.controllable_sets(i+1, 0),  // 下界
          m_data.parametrization(i) + 2 * deltas(i) * solution(0)));
          //                         ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
          //                         状态转移方程：x_{i+1} = x_i + 2Δu
  }
  return ReturnCode::OK;
}
```

---

## 10. 模块六：参数化输出层

### 10.1 ConstAccel 常加速度参数化器

**文件**：[src/toppra/parametrizer/const_accel.cpp](src/toppra/parametrizer/const_accel.cpp)

假设每个路径段内路径加速度 $u = \ddot{s}$ 为常数，由此解析计算时间-路径对应关系。

**构造阶段** (`process_internals`)：

```cpp
void ConstAccel::process_internals() {
  m_ts.resize(m_gridpoints.size());  // 时间戳数组
  m_us.resize(m_gridpoints.size() - 1);  // 每段加速度

  m_ts[0] = 0;  // 起始时间为 0

  for (std::size_t i = 0; i < m_gridpoints.size() - 1; i++) {
    value_type ds = m_gridpoints[i+1] - m_gridpoints[i];  // 段长 Δs
    value_type v0 = m_vs[i];   // 段起始速度 ṡᵢ
    value_type v1 = m_vs[i+1]; // 段结束速度 ṡᵢ₊₁

    // 常加速度：由 v₁² = v₀² + 2u*Δs 解出 u
    m_us[i] = 0.5 * (v1*v1 - v0*v0) / ds;

    // 时间增量：由 Δs = (v₀+v₁)/2 * Δt 解出 Δt（梯形公式）
    // 等价于使用 s = v₀*t + 0.5*u*t²（匀加速运动方程）的时间解
    m_ts[i+1] = m_ts[i] + 2 * ds / (v1 + v0);
  }
}
```

**批量求值** (`eval_impl`)：

```cpp
Vectors ConstAccel::eval_impl(const Vector& times, int order) const {
  Vector ss, vs, us;
  evalParams(times, ss, vs, us);  // 求每个时间点对应的 s, ṡ, ṡ̈

  switch (order) {
    case 0:
      return m_path->eval(ss, 0);  // 直接用路径求关节位置 q(s)

    case 1: {
      // 关节速度：dq/dt = (dq/ds)*(ds/dt) = q'(s)*ṡ
      auto ps = m_path->eval(ss, 1);  // q'(s)
      for (std::size_t i = 0; i < times.size(); i++)
        qd[i] = ps[i] * vs[i];  // 乘以当前路径速度 ṡ(t)
      return qd;
    }

    case 2: {
      // 关节加速度：d²q/dt² = q''(s)*ṡ² + q'(s)*ṡ̈
      auto ps  = m_path->eval(ss, 1);  // q'(s)
      auto pss = m_path->eval(ss, 2);  // q''(s)
      for (std::size_t i = 0; i < times.size(); i++)
        qdd[i] = pss[i] * vs[i]*vs[i] + ps[i] * us[i];
        //       ^^^^^^^^^^^^^^^^^^^^    ^^^^^^^^^^^^^^^^
        //       向心加速度项            切向加速度项
      return qdd;
    }
  }
}
```

**参数求值** (`evalParams`)：

```cpp
bool ConstAccel::evalParams(const Vector& ts, Vector& ss, Vector& vs, Vector& us) const {
  int k_grid = 0;
  for (std::size_t i = 0; i < ts.size(); i++) {
    // 二分查找：找到 ts[i] 所在的段 k_grid（使 m_ts[k_grid] ≤ ts[i] < m_ts[k_grid+1]）
    auto ptr = std::lower_bound(m_ts.data()+1, m_ts.data()+m_ts.size()-1, ts[i]);
    k_grid = ptr - m_ts.data() - 1;

    // 在段内使用匀加速运动方程外推
    value_type dt = ts[i] - m_ts[k_grid];         // 段内时间偏移
    us[i] = m_us[k_grid];                          // 段内恒定加速度
    vs[i] = m_vs[k_grid] + dt * us[i];             // ṡ(t) = ṡ_k + u_k * dt
    ss[i] = m_gridpoints[k_grid]
           + dt * m_vs[k_grid]
           + 0.5 * dt * dt * m_us[k_grid];         // s(t) = sₖ + ṡₖ*dt + 0.5*uₖ*dt²
  }
  return true;
}
```

### 10.2 Spline 样条参数化器

**文件**：[src/toppra/parametrizer/spline.cpp](src/toppra/parametrizer/spline.cpp)

与 `ConstAccel` 不同，`Spline` 重新用三次样条**拟合**时间域轨迹，确保关节速度连续（C² 连续）。

```cpp
Spline::Spline(GeometricPathPtr path, const Vector& gridpoints, const Vector& vsquared)
    : Parametrizer(path, gridpoints, vsquared)
{
  // ─── 1. 计算时间网格（与 ConstAccel 相同方法）────────────────────────────
  std::vector<value_type> t_grid(gridpoints.rows(), 0);
  std::vector<int> skip_ent;  // 记录需要跳过的点（Δt 极小的点）

  for (int i = 1; i < t_grid.size(); i++) {
    value_type sd_average = (m_vs[i-1] + m_vs[i]) / 2;  // 平均路径速度
    value_type delta_t = (sd_average > TOPPRA_NEARLY_ZERO)
        ? (gridpoints[i] - gridpoints[i-1]) / sd_average  // Δt = Δs / ṡ_avg
        : 5;  // 路径速度接近零时赋予一个合理的默认时间步长
    t_grid[i] = t_grid[i-1] + delta_t;
    if (delta_t < TOPPRA_NEARLY_ZERO)
      skip_ent.push_back(i);  // 时间步长过小，跳过该点（避免数值奇异）
  }

  // 删除时间步长极小的点（倒序删除，避免索引错乱）
  for (int i = skip_ent.size()-1; i > -1; i--) {
    t_grid.erase(t_grid.begin() + skip_ent[i]);
    copied_gridpoints.erase(copied_gridpoints.begin() + skip_ent[i]);
  }

  // ─── 2. 在时间网格上采样关节位置 ────────────────────────────────────────
  Vectors q_grid = path->eval(Eigen::Map<Vector>(copied_gridpoints.data(), ...));

  // ─── 3. 用三次样条在时间域上插值，构造 q(t) ──────────────────────────────
  // 边界条件：两端速度已知（由路径速度乘以路径导数得到）
  Bound path_interval = m_path->pathInterval();
  BoundaryCond init_bc {1, m_path->eval_single(path_interval[0], 1) * m_vs[0]};
  //                    ^  ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^   ^^^^^^^
  //                    阶数=1  路径一阶导（关节方向）                  路径速度（标量）
  BoundaryCond final_bc{1, m_path->eval_single(path_interval[1], 1) * m_vs[m_vs.rows()-1]};

  // 用端点速度已知的三次样条拟合（Clamped 边界条件）
  m_path = std::make_shared<PiecewisePolyPath>(
      PiecewisePolyPath::CubicSpline(q_grid, m_ts, {init_bc, final_bc}));
  // 注意：m_path 被替换为新的时间域样条（覆盖了原来的路径域 path）
}

// eval_impl 直接委托给新的时间域样条 m_path->eval(times)
Vectors Spline::eval_impl(const Vector& times, int order) const {
  return m_path->eval(times, order);
}
```

**ConstAccel vs Spline 对比**：

| 特性 | ConstAccel | Spline |
|-----|-----------|--------|
| 段内加速度 | 恒定 | 平滑变化（C² 连续） |
| 关节速度连续性 | 连续 | C² 连续 |
| 关节加速度连续性 | 通常不连续（段间跳变） | 连续 |
| 计算复杂度 | $O(N)$ 查表 | $O(N)$ 样条插值 |
| 适用场景 | 快速、一般精度 | 高精度、平滑轨迹 |

---

## 11. 完整数据流与调用链

### 用户代码示例

```cpp
#include <toppra/algorithm/toppra.hpp>
#include <toppra/constraint/linear_joint_velocity.hpp>
#include <toppra/constraint/linear_joint_acceleration.hpp>
#include <toppra/geometric_path/piecewise_poly_path.hpp>
#include <toppra/parametrizer/const_accel.hpp>

// ─── Step 1: 构造几何路径 ──────────────────────────────────────────────────
Vectors positions = {q0, q1, q2, q3};        // 关节位置序列
Vector  times     = {0, 1, 2, 3};             // 路径参数（时间戳或归一化参数）
auto path = std::make_shared<toppra::PiecewisePolyPath>(
    toppra::PiecewisePolyPath::CubicSpline(
        positions, times,
        {toppra::BoundaryCond("clamped"), toppra::BoundaryCond("clamped")}));

// ─── Step 2: 定义物理约束 ──────────────────────────────────────────────────
Vector v_lower = -5 * Vector::Ones(6);  // 关节速度下界 [rad/s]
Vector v_upper =  5 * Vector::Ones(6);  // 关节速度上界
auto vc = std::make_shared<toppra::constraint::LinearJointVelocity>(v_lower, v_upper);

Vector a_lower = -10 * Vector::Ones(6);  // 关节加速度下界 [rad/s²]
Vector a_upper =  10 * Vector::Ones(6);
auto ac = std::make_shared<toppra::constraint::LinearJointAcceleration>(a_lower, a_upper);

// ─── Step 3: 构造算法实例 ──────────────────────────────────────────────────
toppra::algorithm::TOPPRA algo({vc, ac}, path);
algo.setN(100);  // 100 段离散化（或 setGridpoints 使用自定义网格）

// ─── Step 4: 运行时间最优参数化 ────────────────────────────────────────────
toppra::ReturnCode ret = algo.computePathParametrization(0, 0);  // 起止速度均为 0
assert(ret == toppra::ReturnCode::OK);
toppra::ParametrizationData data = algo.getParameterizationData();

// ─── Step 5: 生成时间域轨迹 ────────────────────────────────────────────────
auto traj = std::make_shared<toppra::parametrizer::ConstAccel>(
    path, data.gridpoints, data.parametrization);

double T = traj->getTimes()[traj->getTimes().size()-1];  // 总时间
Vector time_samples = Vector::LinSpaced(200, 0, T);      // 200 个采样点

toppra::Vectors q_traj   = traj->eval(time_samples, 0);  // 关节位置
toppra::Vectors qd_traj  = traj->eval(time_samples, 1);  // 关节速度
toppra::Vectors qdd_traj = traj->eval(time_samples, 2);  // 关节加速度
```

### 内部调用链（展开）

```
algo.computePathParametrization(0, 0)
│
├─ PathParametrizationAlgorithm::initialize()
│   ├─ m_data.gridpoints = Vector::LinSpaced(101, s_start, s_end)   // 101 个等距点
│   ├─ m_solver = Solver::createDefault()  // 创建 Seidel 求解器（无外部依赖时）
│   └─ m_solver->initialize(constraints, path, gridpoints)
│       ├─ m_deltas = gridpoints.tail(100) - gridpoints.head(100)   // Δᵢ
│       ├─ vc->computeParams(path, gridpoints, ...)
│       │   └─ computeParams_impl(): 计算每点处的 xbound[i]（速度→x 盒约束）
│       └─ ac->computeParams(path, gridpoints, ...)
│           ├─ computeParams_impl(): 计算 a[i]=q'(sᵢ), b[i]=q''(sᵢ), c[i]=0
│           │                        F=[I;-I], g=[a_ub;-a_lb]
│           └─ collocationToInterpolate(): 将配点法参数扩展为插值法（维度×2）
│
├─ Seidel::initialize()
│   ├─ 构建 m_A[i]（每个节点的约束矩阵 nC×3）
│   │   前 2 行：动态约束占位符（solveStagewiseOptim 时填入）
│   │   后续行：F*a, F*b, F*c-g（各线性约束）
│   ├─ m_low, m_high：各节点的盒约束（取所有 BoxConstraintParams 的交集）
│   └─ m_A_1d, m_index_map, m_active_c_up/down 初始化
│
├─ computeControllableSets({0, 0})   // 后向传播
│   ├─ K[100] = {0², 0²} = {0, 0}   // 终点速度为 0
│   └─ for i=99 downto 0:
│       ├─ m_A[i].row(0) = [-2Δᵢ, -1, K[i+1][0]]   // 填入动态约束下界
│       ├─ m_A[i].row(1) = [ 2Δᵢ,  1,-K[i+1][1]]   // 填入动态约束上界
│       ├─ solve_lp2d(v=[ε,-1], m_A[i], low[i], high[i], ...)  → 求 K[i] 上界
│       │   ├─ 初始解：角点 (u_max, x_max)
│       │   ├─ 逐一检查 nC 个约束
│       │   │   └─ 若违反：投影到约束直线，求 1D LP
│       │   └─ 返回最优 [u*, x*]，取 x* 为 K[i] 上界
│       └─ solve_lp2d(v=[-ε,1], m_A[i], ...)  → 求 K[i] 下界（max(-x) = min x）
│
└─ TOPPRA::computeForwardPass(0)   // 前向传播
    ├─ x[0] = 0
    └─ for i=0 to 99:
        ├─ g = [-2Δᵢ, -1]（max x_{i+1}）
        ├─ x = {x[i], x[i]}（固定当前速度）
        ├─ x_next = K[i+1]（可控集）
        ├─ solve_lp2d(...) → [u*, x*]
        └─ x[i+1] = clamp(x[i] + 2Δᵢu*, K[i+1][0], K[i+1][1])
```

---

## 12. 构建配置与可选依赖

### 必要依赖

| 依赖 | 用途 |
|------|------|
| CMake ≥ 3.0 | 构建系统 |
| C++11 编译器 | 代码编译（GCC/Clang/MSVC） |
| Eigen3（任意版本）| 所有矩阵运算的基础 |

### 可选依赖

| 依赖 | CMake 选项 | 功能增益 |
|------|-----------|---------|
| qpOASES | `BUILD_WITH_qpOASES=ON` | 支持 QP（二次目标），热启动序列 LP，通常比 Seidel 更快 |
| GLPK | `BUILD_WITH_GLPK=ON` | 大规模 LP 的稳健求解（但无热启动） |
| Pinocchio | `BUILD_WITH_PINOCCHIO=ON` | 逆动力学（`JointTorque::Pinocchio` 和 `CartesianVelocityNorm::Pinocchio`） |
| pybind11 | `PYTHON_BINDINGS=ON` | Python 调用接口 |
| msgpack-c | 自动检测 | `PiecewisePolyPath` 序列化/反序列化 |

### 求解器选择建议

```
有 qpOASES → 首选：支持 QP 目标，热启动效率高
有 GLPK    → 次选：适合超大规模问题（nC > 100），开源
无任何外部求解器 → Seidel：内置，无依赖，对 TOPPRA 的 2D 结构高度优化
                   （实践中通常与 qpOASES 速度相当）
```

### 典型构建命令

```bash
cd cpp && mkdir build && cd build

# 最简构建（仅 Seidel，无外部依赖）
cmake .. -DBUILD_TESTS=ON

# 完整构建（含 Pinocchio、qpOASES、Python 绑定）
cmake .. \
  -DBUILD_WITH_PINOCCHIO=ON \
  -DBUILD_WITH_qpOASES=ON \
  -DPYTHON_BINDINGS=ON \
  -DBUILD_TESTS=ON

make -j$(nproc)
ctest --output-on-failure
```

### CMake 集成（作为子项目）

```cmake
find_package(toppra REQUIRED)
target_link_libraries(my_target PRIVATE toppra::toppra)
```
